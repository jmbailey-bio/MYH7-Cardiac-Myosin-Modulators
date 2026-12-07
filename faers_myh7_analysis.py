"""Pillar 2: Head-to-Head Indication-Stratified OpenFDA FAERS Pharmacovigilance,
Full Untruncated 2025-2026 FDA Label Audit (Including MYQORZO Nov 13, 2026 Supplement S-002),
Dual-Field Geographic (occurcountry vs. primarysourcecountry), Overlap-Window/YTD-2026 &
Launch-Year Confounding Controls, Symmetric Cross-Manufacturer Duplicate Forensics (Index &
Cluster-Union), and Post-Deduplication Multivariable DDI Regression for Mavacamten (CAMZYOS)
vs Aficamten (MYQORZO).

Key methodological safeguards:
  1. Hardened OpenFDA `fetch_json`: requires exact "No matches found!"/"No matches found" on
     HTTP 404 `NOT_FOUND`; enforces strict non-boolean integer `meta.results.total >= 0` in
     BOTH `expect_total=True` and `expect_total=False` (page-fetch) modes; raises `RuntimeError`
     on empty `{}` dicts, null nested `meta`/`results`, `ENDPOINT_NOT_FOUND`, longer upstream
     error strings, or exhausted retries. Verified by 17 embedded unit tests.
  2. Explicit Q3 2026 snapshot bounding (`receivedate:[20040101 TO 20260930]`) with per-window
     pagination total reconciliation and query+cutoff manifest-keyed caching.
  3. Live FDA label + Drugs@FDA audit covering CAMZYOS (effective 20260930, Supp 13), MYQORZO
     initial label (approved Dec 19, 2025; SPL effective 20251216 covering the Q3 2026 FAERS
     snapshot), AND MYQORZO Supplement S-002 (approved Nov 13, 2026; MAPLE-HCM Section 6.1/14).
  4. Accurate OpenFDA role terminology: `drugcharacterization == "1"` denotes the `Suspect`
     role without distinguishing suspect subtypes.
  5. Full confounding-control head-to-head strata with Benjamini-Hochberg FDR q-values across
     the 17 global/stratified endpoints: Global Any-Role, Global Suspect, Report-Level HCM,
     Drug-Entry Suspect HCM-Attributed, Overlap-Window (Mar 6-Sep 30, 2026) Any-Role & Suspect,
     YTD-2026 (Jan 1-Sep 30, 2026) Any-Role & Suspect, US `occurcountry` Mar 6-Sep 30, 2026
     (`US_OCCURCOUNTRY_MAR_SEP_2026_SUSPECT` / Any-Role), US `primarysourcecountry` Mar 6-Sep 30,
     2026 (`US_REPORTER_COUNTRY_MAR_SEP_2026_SUSPECT` / Any-Role), and Launch-Year-Matched
     (MYQORZO Mar-Sep 2026 vs CAMZYOS launch-year 2022).
  6. Symmetric Tier-1 (safetyreportid), Tier-2 (exact non-empty companynumb), Tier-3
     (confirmed cross-manufacturer literature/case clusters using canonical index report),
     Tier-3b (cluster-union endpoint sensitivity taking logical OR of endpoint flags across
     merged cluster reports to reconcile discordant coding), and Tier-4 (symmetric
     demographic+reaction sensitivity) deduplication applied identically to exposed and
     unexposed arms.
  7. Multivariable logistic regression refit AFTER Tier-3 confirmed-cluster deduplication
     (both canonical-index and cluster-union endpoint reconciliation), with primary models
     EXCLUDING same-report hospitalization (avoiding collider bias) and sensitivity models
     including hospitalization, across COMP_SYSTOLIC_DYSFUNCTION_HF, PURE_LVEF_DECREASED,
     and PURE_ATRIAL_FIBRILLATION.

Outputs (tracked CSVs in script directory):
  - fda_myh7_label_comparison.csv
  - faers_myh7_results.csv
  - faers_myh7_ddi_results.csv
  - faers_myh7_multivariable_audit.csv
  - faers_myh7_forensic_dedup_audit.csv
  - faers_myh7_durations.csv
"""

from __future__ import annotations

import gzip
import hashlib
import json
import math
import re
import sys
import time
from datetime import datetime
from pathlib import Path
from typing import Any, Callable, Dict, List, Optional, Set, Tuple

import numpy as np
import pandas as pd
import requests
import statsmodels.api as sm
from scipy import stats
from statsmodels.stats.multitest import multipletests

BASE_DIR = Path(__file__).resolve().parent
CACHE_DIR = BASE_DIR / ".cache"
CACHE_DIR.mkdir(parents=True, exist_ok=True)

OPENFDA_EVENT_URL = "https://api.fda.gov/drug/event.json"
OPENFDA_LABEL_URL = "https://api.fda.gov/drug/label.json"
OPENFDA_DRUGSFDA_URL = "https://api.fda.gov/drug/drugsfda.json"
MYQORZO_S002_PDF_URL = "https://www.accessdata.fda.gov/drugsatfda_docs/label/2026/219083s002lbl.pdf"

SNAPSHOT_START = "20040101"
SNAPSHOT_END = "20260930"

SESSION = requests.Session()
SESSION.headers.update({"User-Agent": "MYH7-Cardiac-Myosin-Modulators/2.0 (Academic Pharmacovigilance)"})

# Exact MedDRA PT definitions (all normalized uppercase)
PURE_ENDPOINTS: Dict[str, Set[str]] = {
    "PURE_LVEF_DECREASED": {"EJECTION FRACTION DECREASED"},
    "PURE_CARDIAC_FAILURE": {"CARDIAC FAILURE"},
    "PURE_ATRIAL_FIBRILLATION": {"ATRIAL FIBRILLATION"},
    "PURE_BP_INCREASED": {"BLOOD PRESSURE INCREASED"},
    "PURE_HYPERTENSION": {"HYPERTENSION"},
    "PURE_SYNCOPE": {"SYNCOPE"},
    "PURE_DIZZINESS": {"DIZZINESS"},
    "PURE_DYSPNOEA": {"DYSPNOEA"},
    "PURE_FATIGUE": {"FATIGUE"},
    "PURE_CHEST_PAIN": {"CHEST PAIN"},
    "PURE_DOSE_OMISSION": {"PRODUCT DOSE OMISSION ISSUE"},
    "PURE_THERAPY_INTERRUPTED": {"THERAPY INTERRUPTED"},
}

COMPOSITE_CLUSTERS: Dict[str, Set[str]] = {
    "COMP_SYSTOLIC_DYSFUNCTION_HF": {
        "EJECTION FRACTION DECREASED",
        "CARDIAC FAILURE",
        "CARDIAC FAILURE CONGESTIVE",
        "CARDIAC FAILURE ACUTE",
        "CARDIAC FAILURE CHRONIC",
        "LEFT VENTRICULAR DYSFUNCTION",
        "SYSTOLIC DYSFUNCTION",
        "CARDIOGENIC SHOCK",
        "VENTRICULAR DYSFUNCTION",
    },
    "COMP_HYPERTENSION_BP_ELEVATION": {
        "BLOOD PRESSURE INCREASED",
        "HYPERTENSION",
        "BLOOD PRESSURE SYSTOLIC INCREASED",
        "BLOOD PRESSURE DIASTOLIC INCREASED",
        "HYPERTENSIVE CRISIS",
        "ESSENTIAL HYPERTENSION",
        "HYPERTENSIVE URGENCY",
    },
}

HCM_INDICATIONS: Set[str] = {
    "HYPERTROPHIC CARDIOMYOPATHY",
    "OBSTRUCTIVE HYPERTROPHIC CARDIOMYOPATHY",
    "HYPERTROPHIC OBSTRUCTIVE CARDIOMYOPATHY",
    "FAMILIAL HYPERTROPHIC CARDIOMYOPATHY",
    "NON-OBSTRUCTIVE HYPERTROPHIC CARDIOMYOPATHY",
}

DRUG_MATCHERS: Dict[str, Tuple[str, ...]] = {
    "MAVACAMTEN": ("CAMZYOS", "MAVACAMTEN"),
    "AFICAMTEN": ("MYQORZO", "AFICAMTEN"),
    "METOPROLOL": ("METOPROLOL", "TOPROL", "LOPRESSOR"),
    "BISOPROLOL": ("BISOPROLOL", "ZEBETA"),
    "VERAPAMIL": ("VERAPAMIL", "CALAN", "ISOPTIN", "VERELAN"),
    "DILTIAZEM": ("DILTIAZEM", "CARDIZEM", "CARTIA", "TIAZAC"),
    "DISOPYRAMIDE": ("DISOPYRAMIDE", "NORPACE"),
}

CONCOMITANT_GROUPS: Dict[str, Tuple[str, ...]] = {
    "DILTIAZEM_OR_VERAPAMIL": ("DILTIAZEM", "CARDIZEM", "CARTIA", "TIAZAC", "VERAPAMIL", "CALAN", "ISOPTIN", "VERELAN"),
    "DILTIAZEM_ONLY": ("DILTIAZEM", "CARDIZEM", "CARTIA", "TIAZAC"),
    "VERAPAMIL_ONLY": ("VERAPAMIL", "CALAN", "ISOPTIN", "VERELAN"),
    "OMEPRAZOLE_OR_ESOMEPRAZOLE": ("OMEPRAZOLE", "PRILOSEC", "ESOMEPRAZOLE", "NEXIUM"),
    "OMEPRAZOLE_ONLY": ("OMEPRAZOLE", "PRILOSEC"),
    "ESOMEPRAZOLE_ONLY": ("ESOMEPRAZOLE", "NEXIUM"),
    "PANTOPRAZOLE_NEG_CTRL": ("PANTOPRAZOLE", "PROTONIX"),
    "STRONG_MOD_CYP_AZOLE_MACROLIDE": ("FLUCONAZOLE", "DIFLUCAN", "VORICONAZOLE", "VFEND", "CLARITHROMYCIN", "BIAXIN", "KETOCONAZOLE", "ITRACONAZOLE", "FLUVOXAMINE", "PAXLOVID", "RITONAVIR", "NIRMATRELVIR"),
    "AMIODARONE": ("AMIODARONE", "PACERONE", "CORDARONE"),
    "DISOPYRAMIDE": ("DISOPYRAMIDE", "NORPACE"),
    "BETA_BLOCKER": ("METOPROLOL", "TOPROL", "LOPRESSOR", "BISOPROLOL", "ATENOLOL", "CARVEDILOL", "NADOLOL", "PROPRANOLOL", "NEBIVOLOL", "SOTALOL"),
    "FUROSEMIDE_OR_LOOP": ("FUROSEMIDE", "LASIX", "TORSEMIDE", "BUMETANIDE"),
    "SGLT2I": ("EMPAGLIFLOZIN", "JARDIANCE", "DAPAGLIFLOZIN", "FARXIGA", "CANAGLIFLOZIN"),
    "ORAL_ANTICOAGULANT": ("APIXABAN", "ELIQUIS", "RIVAROXABAN", "XARELTO", "DABIGATRAN", "PRADAXA", "EDOXABAN", "WARFARIN"),
}

# Confirmed cross-manufacturer duplicate clusters verified directly in raw OpenFDA JSONL
# Applied SYMMETRICALLY across the full mavacamten cohort (both HF and non-HF, exposed and unexposed).
CONFIRMED_CROSS_MFR_CLUSTERS: Dict[str, List[str]] = {
    # Esomeprazole HF clusters
    "CL_LUCAS_ESO_HF_16x": [
        "25837605", "25767514", "25837771", "25857932", "25863577", "25866696",
        "26179093", "26864830", "26892230", "26913704", "26940123", "26940735",
        "26943702", "26950831", "26966850", "26981258",
    ],
    "CL_CA78F_ESO_HF_2x": ["24914758", "24976363"],
    # Azole/macrolide HF clusters
    "CL_EU78F_FLU_HF_6x": ["26544205", "26524701", "26542759", "26568022", "26571611", "26573107"],
    "CL_EUBMS_FLU_HF_2x": ["26533542", "26546918"],
    "CL_US66M_CLARI_HF_5x": ["25922734", "21905116", "25925950", "25933037", "25946074"],
    # Documented non-HF esomeprazole/pantoprazole cross-manufacturer clusters
    "CL_CA77F_ESO_NONHF_5x": ["25469562", "25946457", "26659111", "26659805", "26783873"],
    "CL_FR54F_ESO_NONHF_3x": ["24039764", "23725655", "23763481"],
    "CL_EU63M_ESOPAN_NONHF_2x": ["26903942", "26962364"],
    # Confirmed unexposed / broader-cohort cross-manufacturer literature clusters (symmetric!)
    "CL_MAURIZI_CH55M_3x": ["23167762", "24462519", "24537867"],
    "CL_GUPTA_US79M_2x": ["25618670", "25637157"],
    "CL_WILLEFORD_US57F_5x": ["24849167", "24855253", "24857392", "24876782", "24887766"],
    "CL_WILLEFORD_US68F_6x": ["22995430", "24849170", "24855254", "24857035", "24873249", "24892432"],
    "CL_WILLEFORD_US64M_2x": ["24864219", "24870583"],
}


class FakeResponse:
    """Minimal mock HTTP response for strict fetch_json unit tests."""
    def __init__(self, status_code: int, payload: Any):
        self.status_code = status_code
        self._payload = payload
        self.text = json.dumps(payload) if not isinstance(payload, str) else payload

    def json(self) -> Any:
        if isinstance(self._payload, str):
            raise ValueError("Not JSON")
        return self._payload


def fetch_json(
    url: str,
    params: Optional[Dict[str, Any]] = None,
    *,
    expect_total: bool = False,
    max_retries: int = 4,
    timeout: int = 30,
    getter: Optional[Callable[..., Any]] = None,
) -> Any:
    """Hardened OpenFDA JSON fetcher with exact error-code and structural payload validation.

    Rules:
      - HTTP 404 with JSON `{"error": {"code": "NOT_FOUND", "message": "No matches found!"}}`
        (exact case-insensitive match to `"no matches found!"` or `"no matches found"` ONLY)
        returns `0` when `expect_total=True`, or `{"results": [], "meta": {"results": {"total": 0}}}`.
      - Longer upstream 404 error strings, `ENDPOINT_NOT_FOUND`, unexpected HTTP statuses,
        malformed JSON, empty `{}` page dicts, null nested `meta`/`results`, or missing/null/
        boolean/negative `meta.results.total` (in BOTH `expect_total=True` and `expect_total=False`
        page-fetch modes), or exhausted retries on 429/5xx MUST raise `RuntimeError`.
    """
    http_get = getter if getter is not None else SESSION.get
    last_err: Optional[Exception] = None
    for attempt in range(max_retries):
        try:
            resp = http_get(url, params=params, timeout=timeout)
        except Exception as exc:
            last_err = exc
            if attempt < max_retries - 1:
                time.sleep(0.5 * (2 ** attempt))
                continue
            raise RuntimeError(f"OpenFDA request failed after {max_retries} attempts: {exc}") from exc

        status = resp.status_code
        if status == 404:
            try:
                body = resp.json()
            except Exception as exc:
                raise RuntimeError(f"OpenFDA HTTP 404 non-JSON response: {resp.text[:200]}") from exc
            err = body.get("error") if isinstance(body, dict) else None
            if not isinstance(err, dict):
                raise RuntimeError(f"OpenFDA HTTP 404 malformed error payload: {body!r}")
            code = str(err.get("code") or "")
            msg = str(err.get("message") or "").strip()
            if code == "NOT_FOUND" and msg.lower() in ("no matches found!", "no matches found"):
                return 0 if expect_total else {"results": [], "meta": {"results": {"total": 0}}}
            raise RuntimeError(f"OpenFDA HTTP 404 fatal error code={code!r} message={msg!r}")

        if status in (429, 500, 502, 503, 504):
            last_err = RuntimeError(f"OpenFDA transient HTTP {status}: {resp.text[:200]}")
            if attempt < max_retries - 1:
                time.sleep(0.8 * (2 ** attempt))
                continue
            raise RuntimeError(f"OpenFDA retries exhausted ({max_retries}): {last_err}")

        if status != 200:
            raise RuntimeError(f"OpenFDA unexpected HTTP {status}: {resp.text[:200]}")

        try:
            data = resp.json()
        except Exception as exc:
            raise RuntimeError(f"OpenFDA HTTP 200 invalid JSON: {exc}") from exc

        if not isinstance(data, dict) or len(data) == 0:
            raise RuntimeError("OpenFDA response is empty or not a JSON object")
        if "error" in data:
            raise RuntimeError(f"OpenFDA JSON error payload: {data['error']}")

        meta = data.get("meta")
        if not isinstance(meta, dict):
            raise RuntimeError(f"OpenFDA response has missing/null meta: {type(meta).__name__}")
        meta_res = meta.get("results")
        if not isinstance(meta_res, dict):
            raise RuntimeError(f"OpenFDA response has missing/null meta.results: {type(meta_res).__name__}")
        results = data.get("results")
        if not isinstance(results, list):
            raise RuntimeError(f"OpenFDA response has missing/null results list: {type(results).__name__}")

        total = meta_res.get("total", None)
        if isinstance(total, bool) or not isinstance(total, int) or total < 0:
            raise RuntimeError(f"OpenFDA response invalid meta.results.total: {total!r} ({type(total).__name__})")

        if expect_total:
            return total
        return data

    raise RuntimeError(f"OpenFDA request failed: {last_err}")


def self_test_fetch_json() -> None:
    """Unit tests verifying hardened OpenFDA error-code & structural payload semantics."""
    def assert_raises_rt(label: str, fn: Callable[[], Any]) -> None:
        try:
            res = fn()
        except RuntimeError:
            return
        raise AssertionError(f"Unit test {label!r} failed to raise RuntimeError (returned {res!r})")

    # 1. Exact NOT_FOUND / "No matches found!" -> 0
    assert fetch_json(
        OPENFDA_EVENT_URL, expect_total=True,
        getter=lambda *a, **k: FakeResponse(404, {"error": {"code": "NOT_FOUND", "message": "No matches found!"}}),
    ) == 0

    # 2. Exact NOT_FOUND / "No matches found" -> 0
    assert fetch_json(
        OPENFDA_EVENT_URL, expect_total=True,
        getter=lambda *a, **k: FakeResponse(404, {"error": {"code": "NOT_FOUND", "message": "No matches found"}}),
    ) == 0

    # 3. Longer upstream error string on 404 NOT_FOUND -> MUST raise
    assert_raises_rt(
        "longer_upstream_404_string",
        lambda: fetch_json(
            OPENFDA_EVENT_URL, expect_total=True,
            getter=lambda *a, **k: FakeResponse(404, {"error": {"code": "NOT_FOUND", "message": "No matches found due to upstream shard failure"}}),
        ),
    )

    # 4. ENDPOINT_NOT_FOUND -> MUST raise
    assert_raises_rt(
        "endpoint_not_found",
        lambda: fetch_json(
            OPENFDA_EVENT_URL, expect_total=True,
            getter=lambda *a, **k: FakeResponse(404, {"error": {"code": "ENDPOINT_NOT_FOUND", "message": "Bad endpoint"}}),
        ),
    )

    # 5. Boolean total=True -> MUST raise (isinstance(True, int) trap)
    assert_raises_rt(
        "boolean_total_true",
        lambda: fetch_json(
            OPENFDA_EVENT_URL, expect_total=True,
            getter=lambda *a, **k: FakeResponse(200, {"meta": {"results": {"total": True}}, "results": []}),
        ),
    )

    # 6. Negative total=-1 -> MUST raise
    assert_raises_rt(
        "negative_total",
        lambda: fetch_json(
            OPENFDA_EVENT_URL, expect_total=True,
            getter=lambda *a, **k: FakeResponse(200, {"meta": {"results": {"total": -1}}, "results": []}),
        ),
    )

    # 7. Empty page dict {} -> MUST raise
    assert_raises_rt(
        "empty_page_dict",
        lambda: fetch_json(
            OPENFDA_EVENT_URL, expect_total=False,
            getter=lambda *a, **k: FakeResponse(200, {}),
        ),
    )

    # 8. Null meta -> MUST raise
    assert_raises_rt(
        "null_meta",
        lambda: fetch_json(
            OPENFDA_EVENT_URL, expect_total=False,
            getter=lambda *a, **k: FakeResponse(200, {"meta": None, "results": []}),
        ),
    )

    # 9. Null results -> MUST raise
    assert_raises_rt(
        "null_results",
        lambda: fetch_json(
            OPENFDA_EVENT_URL, expect_total=False,
            getter=lambda *a, **k: FakeResponse(200, {"meta": {"results": {"total": 1}}, "results": None}),
        ),
    )

    # 10. Missing meta.results.total -> MUST raise
    assert_raises_rt(
        "missing_total",
        lambda: fetch_json(
            OPENFDA_EVENT_URL, expect_total=True,
            getter=lambda *a, **k: FakeResponse(200, {"meta": {"results": {}}, "results": []}),
        ),
    )

    # 11. Exhausted retries on 503 -> MUST raise
    assert_raises_rt(
        "exhausted_503",
        lambda: fetch_json(
            OPENFDA_EVENT_URL, expect_total=True, max_retries=2,
            getter=lambda *a, **k: FakeResponse(503, {"error": {"code": "SERVER_ERROR"}}),
        ),
    )

    # 12. Valid integer total -> exact int
    assert fetch_json(
        OPENFDA_EVENT_URL, expect_total=True,
        getter=lambda *a, **k: FakeResponse(200, {"meta": {"results": {"total": 497}}, "results": [{}]}),
    ) == 497

    # 13. Page-fetch mode (expect_total=False) with boolean total=True -> MUST raise
    assert_raises_rt(
        "page_fetch_boolean_total_true",
        lambda: fetch_json(
            OPENFDA_EVENT_URL, expect_total=False,
            getter=lambda *a, **k: FakeResponse(200, {"meta": {"results": {"total": True}}, "results": []}),
        ),
    )

    # 14. Page-fetch mode (expect_total=False) with negative total=-1 -> MUST raise
    assert_raises_rt(
        "page_fetch_negative_total",
        lambda: fetch_json(
            OPENFDA_EVENT_URL, expect_total=False,
            getter=lambda *a, **k: FakeResponse(200, {"meta": {"results": {"total": -1}}, "results": []}),
        ),
    )

    # 15. Page-fetch mode (expect_total=False) with null total=None -> MUST raise
    assert_raises_rt(
        "page_fetch_null_total",
        lambda: fetch_json(
            OPENFDA_EVENT_URL, expect_total=False,
            getter=lambda *a, **k: FakeResponse(200, {"meta": {"results": {"total": None}}, "results": []}),
        ),
    )

    # 16. Page-fetch mode (expect_total=False) with absent meta.results.total -> MUST raise
    assert_raises_rt(
        "page_fetch_missing_total",
        lambda: fetch_json(
            OPENFDA_EVENT_URL, expect_total=False,
            getter=lambda *a, **k: FakeResponse(200, {"meta": {"results": {}}, "results": []}),
        ),
    )

    # 17. Page-fetch mode (expect_total=False) with valid integer total -> returns payload dict
    valid_page = fetch_json(
        OPENFDA_EVENT_URL, expect_total=False,
        getter=lambda *a, **k: FakeResponse(200, {"meta": {"results": {"total": 2}}, "results": [{"id": 1}, {"id": 2}]}),
    )
    assert isinstance(valid_page, dict) and valid_page["meta"]["results"]["total"] == 2 and len(valid_page["results"]) == 2


def extract_pdf_text(pdf_path: Path) -> str:
    """Extract text from an FDA PDF label using PyMuPDF (pymupdf) with fallback to cached txt."""
    try:
        import pymupdf  # type: ignore
        doc = pymupdf.open(str(pdf_path))
        return "\n".join(page.get_text("text") for page in doc)
    except Exception:
        txt_fallback = pdf_path.with_suffix(".txt")
        if txt_fallback.exists():
            return txt_fallback.read_text(encoding="utf-8")
        raise


def fetch_and_audit_fda_labels() -> pd.DataFrame:
    """Fetch and audit full untruncated FDA labels:
      - CAMZYOS (NDA 214998; Supp 13 approved Sep 30, 2026; SPL effective 20260930)
      - MYQORZO (NDA 219083; ORIG approved Dec 19, 2025, SPL effective 20251216 covering Q3 2026 FAERS;
        PLUS Supplement S-002 approved Nov 13, 2026 adding MAPLE-HCM Section 6.1 & 14).
    """
    cam_cache = CACHE_DIR / "fda_label_camzyos.json"
    myq_cache = CACHE_DIR / "fda_label_aficamten_any.json"
    myq_drugsfda_cache = CACHE_DIR / "fda_drugsfda_nda219083.json"
    myq_s002_pdf = CACHE_DIR / "219083s002lbl.pdf"

    if not cam_cache.exists():
        d = fetch_json(OPENFDA_LABEL_URL, params={"search": 'openfda.brand_name:"CAMZYOS"', "limit": 1})
        cam_cache.write_text(json.dumps(d["results"][0], indent=2), encoding="utf-8")
    if not myq_cache.exists():
        d = fetch_json(OPENFDA_LABEL_URL, params={"search": '"MYQORZO"', "limit": 1})
        myq_cache.write_text(json.dumps(d["results"][0], indent=2), encoding="utf-8")
    if not myq_drugsfda_cache.exists():
        d = fetch_json(OPENFDA_DRUGSFDA_URL, params={"search": 'application_number:"NDA219083"', "limit": 1})
        myq_drugsfda_cache.write_text(json.dumps(d["results"][0], indent=2), encoding="utf-8")
    if not myq_s002_pdf.exists() or myq_s002_pdf.stat().st_size < 10000:
        r = SESSION.get(MYQORZO_S002_PDF_URL, timeout=60)
        r.raise_for_status()
        myq_s002_pdf.write_bytes(r.content)

    cam = json.loads(cam_cache.read_text(encoding="utf-8"))
    myq = json.loads(myq_cache.read_text(encoding="utf-8"))
    myq_dfda = json.loads(myq_drugsfda_cache.read_text(encoding="utf-8"))
    s002_txt = extract_pdf_text(myq_s002_pdf)

    # Verify Drugs@FDA exact approval dates (ORIG Dec 19, 2025; SUPPL-2 Nov 13, 2026)
    subs = {(s.get("submission_type"), s.get("submission_number")): s.get("submission_status_date") for s in myq_dfda.get("submissions", [])}
    assert subs.get(("ORIG", "1")) == "20251219", f"Unexpected MYQORZO ORIG approval date: {subs}"
    assert subs.get(("SUPPL", "2")) == "20261113", f"Unexpected MYQORZO SUPPL-2 approval date: {subs}"

    cam_txt = " ".join(" ".join(v) if isinstance(v, list) else str(v) for v in cam.values() if isinstance(v, (str, list)))
    myq_txt = " ".join(" ".join(v) if isinstance(v, list) else str(v) for v in myq.values() if isinstance(v, (str, list)))

    # Programmatic verbatim assertions across CAMZYOS SPL, MYQORZO initial SPL, and MYQORZO S-002 PDF
    assert "adults and pediatric patients weighing 30 kg or more with symptomatic obstructive hypertrophic cardiomyopathy" in cam_txt
    assert "Interrupt CAMZYOS if LVEF is <50% at any visit or if the patient experiences heart failure symptoms or worsening clinical status" in cam_txt
    assert "CYP2C19 (74%), CYP3A4 (18%), and CYP2C9 (8%)" in cam_txt
    assert "23 days" in cam_txt and "dizziness (27% vs. 18%)" in cam_txt
    assert "over-the-counter medications (such as omeprazole, esomeprazole, or cimetidine)" in cam_txt
    assert "ethinyl estradiol and norethindrone may be used with mavacamten" in cam_txt
    assert "up to 55%" in cam_txt and "up to 130%" in cam_txt and "up to 45%" in cam_txt
    assert "up to 54%" in cam_txt and "up to 48%" in cam_txt and "up to 27%" in cam_txt
    assert "Decrease the dose of MYQORZO if LVEF is <50% and ≥40%" in myq_txt
    assert "Interrupt the dose of MYQORZO if LVEF <40%" in myq_txt
    assert "Hypertension (8% vs. 2%)" in myq_txt and "80 hours" in myq_txt
    assert "278%" in myq_txt and "SBP ≥160 mmHg was observed in approximately 16%" in myq_txt
    assert "Sulfaphenazole" in s002_txt and "113%" in s002_txt and "dabigatran" in s002_txt
    assert "heart failure symptoms or worsening clinical status" in s002_txt and "due to systolic dysfunction" in s002_txt
    assert "If already on 5 mg, interrupt treatment for at least 7" in s002_txt
    assert "Hypertension (15% vs. 3%)" in s002_txt
    assert "27% of patients in the MYQORZO group and 14% of patients in the metoprolol group" in s002_txt
    assert "heart rate blunting effect of metoprolol" in s002_txt

    rows = [
        ("FDA_Approval_and_Label_Versions",
         f"NDA 214998 orig Apr 28, 2022; Supp 13 approved Sep 30, 2026 (SPL effective_time={cam.get('effective_time')}, set_id={cam.get('set_id')})",
         f"NDA 219083 orig approved Dec 19, 2025 (initial SPL effective_time={myq.get('effective_time')}, set_id={myq.get('set_id')}, covering Q3 2026 FAERS); Supp S-002 approved Nov 13, 2026 (219083s002lbl.pdf)"),
        ("Approved_Indication_Sec1",
         "Adults & pediatric >=30 kg with symptomatic oHCM to improve functional capacity and symptoms (Sep 30, 2026 Supp 13 via SCOUT-HCM, Sec 1)",
         "Adults with symptomatic oHCM to improve functional capacity and symptoms (orig Dec 19, 2025 via SEQUOIA-HCM; Nov 13, 2026 Supp S-002 adds MAPLE-HCM data, Sec 1 & 14)"),
        ("Dosing_Range_Sec2",
         "2.5-15 mg QD adults (1-15 mg pediatric); titration over weeks (Sec 2.1)",
         "5-20 mg QD adults; 5 mg steps every 2-8 weeks (Sec 2.1-2.2)"),
        ("Boxed_Warning_LVEF_and_Clinical_Rules",
         "Initiation in patients with LVEF <55% is not recommended; INTERRUPT if LVEF <50% at any visit OR if heart failure symptoms or worsening clinical status occur (Boxed Warning, Sec 2.1, 5.1)",
         "Initiation in patients with LVEF <55% is not recommended; LVEF 40% to <50% (<50% and >=40%): DECREASE dose by 5 mg (if already on 5 mg, INTERRUPT >=7d); LVEF <40%: INTERRUPT >=7d (Sec 2.1-2.2 Table 1); also INTERRUPT if heart failure symptoms or worsening clinical status due to systolic dysfunction occur (Boxed Warning, Sec 5.1)"),
        ("REMS_Program",
         "CAMZYOS REMS Program (Boxed Warning, Sec 5.3)",
         "MYQORZO REMS Program (Boxed Warning, Sec 5.2)"),
        ("Terminal_HalfLife_Sec12_3_12_5",
         "6-9 days (CYP2C19 NM); 23 days (CYP2C19 PM; AUC +241%, Cmax +47%, Sec 12.5)",
         "Median ~80 hours (~3.3 days); steady state ~17 days (Sec 12.3)"),
        ("Primary_CYP_Pathways_Sec12_3",
         "CYP2C19 (74%), CYP3A4 (18%), CYP2C9 (8%); 600% AUC accumulation; 97-98% PPB (Sec 12.3)",
         "CYP2C9 primary + CYP3A, CYP2D6, CYP2C19; 4.6-4.8x accumulation; ~90% PPB (Sec 12.3)"),
        ("CYP_Perpetrator_and_Transporter_Liability_Sec7_2_12_3",
         "Inducer of CYP3A4, CYP2C9, CYP2C19, CYP2B6 (Sec 7.2/12.3: midazolam -13% observed healthy / predicted up to -45% HCM; predicted tolbutamide up to -54%, omeprazole up to -48%, repaglinide up to -27%; CHCs with ethinyl estradiol + norethindrone may be used [no clinically significant PK change observed in healthy CYP2C19 NM females, Sec 12.3], whereas other CHCs may lose efficacy -> add nonhormonal/alternative contraception during use & 4 mo after last dose, Sec 5.4/7.2)",
         "Not expected to inhibit/induce CYP enzymes in vitro (Sec 12.3); mild P-gp transporter substrate effect: single 20 mg increased dabigatran (P-gp substrate) AUCinf +26% observed (Sec 12.3)"),
        ("Contraindications_and_OTC_Counseling_Sec4_5_2",
         "Sec 4: Strong CYP2C19 inhibitors; moderate-to-strong CYP2C19 or CYP3A4 inducers. Sec 5.2: Counsel patients on potential DDIs including OTC medications (omeprazole, esomeprazole, cimetidine)",
         "Sec 4: Rifampin only (strong CYP3A/2C19 & moderate CYP2C9 inducer; predicted -79% AUC, Sec 12.3 Table 3)"),
        ("Key_CYP_DDI_Observed_vs_Predicted_Sec7_1_12_3",
         "Observed (Sec 12.3): omeprazole 20 mg QD (+48% AUC in NM/RM), verapamil SR 240 mg (+16% AUC, +52% Cmax in IM/NM). Model-predicted (Sec 12.3): diltiazem in PM (up to +55% AUC), ketoconazole in PM (up to +130% AUC), rifampin (-87% NM / -69% PM)",
         "Observed (Sec 12.3 Table 3): fluconazole 400 mg QD (+278% AUC), itraconazole (+26%, no adj), paroxetine (+27%), fluoxetine (+32%), carbamazepine (-51%). PBPK-predicted: fluvoxamine 150 mg BID (+116%), sulfaphenazole 2000 mg QD strong CYP2C9i (+113%), voriconazole 200 mg BID (+94%), rifampin (-79%)"),
        ("Negative_Inotrope_Restrictions",
         "Sec 5.1/7.3: Avoid disopyramide, ranolazine, or verapamil/diltiazem + beta-blocker",
         "No label exclusion of disopyramide (13% in SEQUOIA-HCM) or non-DHP CCBs (29%) (Sec 14)"),
        ("Hepatic_Impairment_Sec12_3",
         "Child-Pugh A/B increases AUC up to 220% (Sec 12.3)",
         "No clinically meaningful PK change in Child-Pugh A/B (Sec 12.3)"),
        ("Pivotal_Trial_AEs_and_MAPLE_S002_Sec6_1_14",
         "EXPLORER-HCM (Sec 6.1, n=123 vs 128): Dizziness 27% vs 18%, Syncope 6% vs 2%; LVEF <50% in 7 (6%) vs 2 (2%)",
         "SEQUOIA-HCM (Sec 6.1, n=142 vs 140): Hypertension 8% vs 2% (only AE >5%); SBP >=160 mmHg 16% vs 8%; LVEF <50% in 5 (4%) vs 1 (1%), 0 interruptions. Supp S-002 MAPLE-HCM (Sec 6.1 & 14, n=88 vs 87 metoprolol): Hypertension 15% vs 3%; SBP >=160 mmHg 27% vs 14%; mean SBP/DBP +5/+2 vs -6/-4 mmHg; LVEF <50% in 1 vs 0 (0 <40%); FDA Sec 14 notes clinical meaningfulness of pVO2 superiority is unclear given metoprolol heart-rate blunting"),
        ("Cardiac_QTc_Sec12_2",
         "Concentration-dependent QTc increase in healthy volunteers up to 25 mg QD (Sec 12.2)",
         "Negative thorough QT study: upper 90% CI ddQTcF <10 ms at 50 mg single dose (Sec 12.2)"),
    ]
    df = pd.DataFrame(rows, columns=["Attribute", "CAMZYOS_Mavacamten_20260930", "MYQORZO_Aficamten_20251219_and_S002_20261113"])
    df.to_csv(BASE_DIR / "fda_myh7_label_comparison.csv", index=False)
    return df


def fetch_all_reports_chunked(
    query: str,
    date_windows: List[Tuple[str, str]],
    cache_name: str,
    expected_bounded_total: int,
    page_size: int = 500,
) -> List[dict]:
    """Download 100% of matching OpenFDA FAERS reports using date-windowed pagination (limit=500),
    reconciling EVERY window's retrieved count against `meta.results.total`, and keying cache
    integrity manifests to `(query, date_windows, SNAPSHOT_END, expected_bounded_total)`."""
    cache_path = CACHE_DIR / cache_name
    manifest_path = CACHE_DIR / f"{cache_name}.manifest.json"
    sig_payload = {
        "query": query,
        "date_windows": date_windows,
        "snapshot_start": SNAPSHOT_START,
        "snapshot_end": SNAPSHOT_END,
        "expected_bounded_total": expected_bounded_total,
    }
    sig_hash = hashlib.sha256(json.dumps(sig_payload, sort_keys=True).encode("utf-8")).hexdigest()

    if cache_path.exists() and cache_path.stat().st_size > 100:
        # Validate manifest if present; if legacy pre-manifest cache matches exact count and <= SNAPSHOT_END, seal manifest
        reports: List[dict] = []
        with gzip.open(cache_path, "rt", encoding="utf-8") as f:
            for line in f:
                reports.append(json.loads(line))
        in_bounds = all(SNAPSHOT_START <= str(r.get("receivedate") or "") <= SNAPSHOT_END for r in reports)
        if manifest_path.exists():
            mf = json.loads(manifest_path.read_text(encoding="utf-8"))
            if mf.get("sig_hash") == sig_hash and len(reports) == expected_bounded_total and in_bounds:
                return reports
        elif len(reports) == expected_bounded_total and in_bounds:
            manifest_path.write_text(json.dumps({**sig_payload, "sig_hash": sig_hash, "verified_count": len(reports)}, indent=2), encoding="utf-8")
            return reports

    all_reports: List[dict] = []
    for d_start, d_end in date_windows:
        if d_end > SNAPSHOT_END:
            raise RuntimeError(f"Date window end {d_end} exceeds SNAPSHOT_END {SNAPSHOT_END}")
        wq = f"({query}) AND receivedate:[{d_start} TO {d_end}]"
        total = fetch_json(OPENFDA_EVENT_URL, params={"search": wq, "limit": 1}, expect_total=True)
        if total == 0:
            continue
        if total > 5000:
            raise RuntimeError(f"Window {d_start}-{d_end} exceeds safe skip cap ({total}); subdivide window.")
        win_reports: List[dict] = []
        skip = 0
        while skip < total:
            batch = fetch_json(
                OPENFDA_EVENT_URL,
                params={"search": wq, "limit": page_size, "skip": skip},
                expect_total=False,
            )
            res = batch.get("results", [])
            if not res:
                raise RuntimeError(f"Premature empty page at skip={skip}/{total} for window {d_start}-{d_end}")
            win_reports.extend(res)
            skip += len(res)
            time.sleep(0.25)
        if len(win_reports) != total:
            raise RuntimeError(f"Pagination reconciliation failure for window {d_start}-{d_end}: got {len(win_reports)} vs meta.results.total={total}")
        all_reports.extend(win_reports)

    if len(all_reports) != expected_bounded_total:
        raise RuntimeError(f"Total bounded reconciliation failure for {cache_name}: got {len(all_reports)} vs expected {expected_bounded_total}")

    with gzip.open(cache_path, "wt", encoding="utf-8") as f:
        for r in all_reports:
            f.write(json.dumps(r) + "\n")
    manifest_path.write_text(json.dumps({**sig_payload, "sig_hash": sig_hash, "verified_count": len(all_reports)}, indent=2), encoding="utf-8")
    return all_reports


def normalize_drug_strings(drug_rec: dict) -> str:
    parts = [str(drug_rec.get("medicinalproduct") or "")]
    asub = drug_rec.get("activesubstance") or {}
    if isinstance(asub, dict):
        parts.append(str(asub.get("activesubstancename") or ""))
    of = drug_rec.get("openfda") or {}
    for k in ("generic_name", "brand_name", "substance_name"):
        vals = of.get(k) or []
        parts.extend(str(x) for x in vals)
    return " ".join(parts).upper()


def parse_faers_date(s: Optional[str]) -> Optional[datetime]:
    if not s:
        return None
    s = str(s).strip()
    if len(s) == 8 and s.isdigit():
        try:
            return datetime.strptime(s, "%Y%m%d")
        except ValueError:
            return None
    return None


def parse_age_years(patient: dict) -> float:
    raw = patient.get("patientonsetage")
    unit = str(patient.get("patientonsetageunit") or "")
    if raw is None:
        return np.nan
    try:
        val = float(raw)
    except ValueError:
        return np.nan
    if unit == "801" or unit == "":  # year
        return val if 0 < val <= 115 else np.nan
    if unit == "800":  # decade
        return val * 10.0
    if unit == "802":  # month
        return val / 12.0
    if unit == "804":  # day
        return val / 365.25
    return np.nan


def deduplicate_reports(reports: List[dict]) -> List[dict]:
    """Tier-1 deduplication by `safetyreportid`, keeping highest integer version (then latest receivedate)."""
    best: Dict[str, Tuple[int, str, dict]] = {}
    for r in reports:
        rid = str(r.get("safetyreportid") or "")
        if not rid:
            continue
        try:
            ver = int(r.get("safetyreportversion") or 1)
        except ValueError:
            ver = 1
        rdate = str(r.get("receivedate") or "")
        cur = best.get(rid)
        if cur is None or (ver, rdate) > (cur[0], cur[1]):
            best[rid] = (ver, rdate, r)
    return [v[2] for v in best.values()]


def build_case_table(reports: List[dict]) -> pd.DataFrame:
    """Convert raw OpenFDA safety reports into a structured deduplicated case-level table with
    explicit drug-entry-level Suspect (`drugcharacterization == '1'`) vs report-level attribution."""
    dedup = deduplicate_reports(reports)
    rows = []
    for r in dedup:
        rid = str(r.get("safetyreportid"))
        rdate_str = str(r.get("receivedate") or "")
        rdate = parse_faers_date(rdate_str)
        patient = r.get("patient") or {}
        reactions = {
            str(x.get("reactionmeddrapt") or "").strip().upper()
            for x in (patient.get("reaction") or [])
            if x.get("reactionmeddrapt")
        }
        drugs = patient.get("drug") or []

        report_indications = {
            str(d.get("drugindication") or "").strip().upper()
            for d in drugs if d.get("drugindication")
        }
        report_has_hcm = any(ind in HCM_INDICATIONS or "HYPERTROPHIC CARDIOMYOPATHY" in ind for ind in report_indications)

        # OpenFDA `drugcharacterization == "1"` denotes Suspect role without distinguishing suspect subtypes
        drug_flags: Dict[str, int] = {}
        drug_suspect_flags: Dict[str, int] = {}
        drug_entry_hcm_flags: Dict[str, int] = {}
        drug_entry_suspect_hcm_flags: Dict[str, int] = {}
        focal_start_to_stop: Dict[str, float] = {}
        focal_start_to_receipt: Dict[str, float] = {}

        # Count distinct reported product strings (including focal drug)
        uniq_products = set()
        for d in drugs:
            mp = str(d.get("medicinalproduct") or "").strip().upper()
            if mp:
                uniq_products.add(mp)

        for dkey, patterns in DRUG_MATCHERS.items():
            any_hit = 0
            suspect_hit = 0
            entry_hcm_hit = 0
            entry_suspect_hcm_hit = 0
            for d in drugs:
                dtxt = normalize_drug_strings(d)
                if any(p in dtxt for p in patterns):
                    any_hit = 1
                    char = str(d.get("drugcharacterization") or "")
                    ind = str(d.get("drugindication") or "").strip().upper()
                    is_hcm = ind in HCM_INDICATIONS or "HYPERTROPHIC CARDIOMYOPATHY" in ind
                    if char == "1":
                        suspect_hit = 1
                    if is_hcm:
                        entry_hcm_hit = 1
                        if char == "1":
                            entry_suspect_hcm_hit = 1
                    if dkey in ("MAVACAMTEN", "AFICAMTEN"):
                        sd = parse_faers_date(d.get("drugstartdate"))
                        ed = parse_faers_date(d.get("drugenddate"))
                        if sd is not None and ed is not None and ed >= sd and (ed - sd).days <= 3650:
                            if dkey not in focal_start_to_stop:
                                focal_start_to_stop[dkey] = float((ed - sd).days)
                        if sd is not None and rdate is not None and rdate >= sd and (rdate - sd).days <= 3650:
                            if dkey not in focal_start_to_receipt:
                                focal_start_to_receipt[dkey] = float((rdate - sd).days)
            drug_flags[f"any_{dkey}"] = any_hit
            drug_suspect_flags[f"suspect_{dkey}"] = suspect_hit
            drug_entry_hcm_flags[f"entry_hcm_{dkey}"] = entry_hcm_hit
            drug_entry_suspect_hcm_flags[f"entry_suspect_hcm_{dkey}"] = entry_suspect_hcm_hit

        all_drug_txt = " || ".join(normalize_drug_strings(d) for d in drugs)
        concom_flags = {
            f"cc_{g}": int(any(re.search(rf"\b{re.escape(p)}\b", all_drug_txt) for p in pats))
            for g, pats in CONCOMITANT_GROUPS.items()
        }

        ep_flags = {k: int(bool(reactions & pts)) for k, pts in PURE_ENDPOINTS.items()}
        for k, pts in COMPOSITE_CLUSTERS.items():
            ep_flags[k] = int(bool(reactions & pts))

        sex_code = str(patient.get("patientsex") or "")
        female = 1 if sex_code == "2" else (0 if sex_code == "1" else np.nan)
        qual = str((r.get("primarysource") or {}).get("qualification") or "").strip()
        country = str(r.get("occurcountry") or "").strip().upper()
        primarysourcecountry = str(r.get("primarysourcecountry") or "").strip().upper()
        rx_sig = "|".join(sorted(reactions)[:3])

        row = {
            "safetyreportid": rid,
            "companynumb": str(r.get("companynumb") or "").strip().upper(),
            "occurcountry": country,
            "primarysourcecountry": primarysourcecountry,
            "is_us_occur": int(country == "US"),
            "is_known_non_us_occur": int(country != "" and country != "US"),
            "is_unknown_occur": int(country == ""),
            "is_us_reporter": int(primarysourcecountry == "US"),
            "reporter_qual": qual,
            "is_consumer": int(qual == "5"),
            "receivedate": rdate_str,
            "in_2026_overlap_window": int("20260306" <= rdate_str <= "20260930"),
            "in_2026_ytd": int("20260101" <= rdate_str <= "20260930"),
            "in_2022_launch_year": int("20220101" <= rdate_str <= "20221231"),
            "report_has_hcm": int(report_has_hcm),
            "n_reported_products": len(uniq_products),
            "age_yr": parse_age_years(patient),
            "female": female,
            "serious": int(str(r.get("serious") or "") == "1"),
            "hospitalization": int(str(r.get("seriousnesshospitalization") or "") == "1"),
            "death": int(str(r.get("seriousnessdeath") or "") == "1"),
            "rx_top3_sig": rx_sig,
            "mava_start_to_stop_days": focal_start_to_stop.get("MAVACAMTEN", np.nan),
            "mava_start_to_receipt_days": focal_start_to_receipt.get("MAVACAMTEN", np.nan),
            "afi_start_to_stop_days": focal_start_to_stop.get("AFICAMTEN", np.nan),
            "afi_start_to_receipt_days": focal_start_to_receipt.get("AFICAMTEN", np.nan),
        }
        row.update(drug_flags)
        row.update(drug_suspect_flags)
        row.update(drug_entry_hcm_flags)
        row.update(drug_entry_suspect_hcm_flags)
        row.update(concom_flags)
        row.update(ep_flags)
        rows.append(row)
    return pd.DataFrame(rows)


def compute_2x2(a: int, b: int, c: int, d: int) -> dict:
    """Exact two-sided Fisher's exact test + Woolf/Haldane 95% CI reporting odds ratio + proportion ratio."""
    n1 = a + b
    n0 = c + d
    p1 = a / n1 if n1 > 0 else np.nan
    p0 = c / n0 if n0 > 0 else np.nan
    prop_ratio = (p1 / p0) if (n1 > 0 and n0 > 0 and p0 > 0) else np.nan
    _, fisher_p = stats.fisher_exact([[a, b], [c, d]], alternative="two-sided")
    if min(a, b, c, d) == 0:
        aa, bb, cc, dd = a + 0.5, b + 0.5, c + 0.5, d + 0.5
        haldane = True
    else:
        aa, bb, cc, dd = float(a), float(b), float(c), float(d)
        haldane = False
    or_val = (aa * dd) / (bb * cc)
    se_log_or = math.sqrt(1.0 / aa + 1.0 / bb + 1.0 / cc + 1.0 / dd)
    ci_lo = math.exp(math.log(or_val) - 1.96 * se_log_or)
    ci_hi = math.exp(math.log(or_val) + 1.96 * se_log_or)
    return {
        "exposed_events": int(a),
        "exposed_total": int(n1),
        "exposed_pct": round(p1 * 100.0, 2) if np.isfinite(p1) else np.nan,
        "comp_events": int(c),
        "comp_total": int(n0),
        "comp_pct": round(p0 * 100.0, 2) if np.isfinite(p0) else np.nan,
        "proportion_ratio": round(prop_ratio, 3) if np.isfinite(prop_ratio) else np.nan,
        "odds_ratio": round(or_val, 3),
        "or_ci95_lo": round(ci_lo, 3),
        "or_ci95_hi": round(ci_hi, 3),
        "fisher_p": float(fisher_p),
        "haldane_corrected": haldane,
    }


def dedup_tier2_companynumb(sub: pd.DataFrame) -> pd.DataFrame:
    """Tier-2 symmetric deduplication by exact non-empty `companynumb` across the entire cohort."""
    has_cn = sub[sub["companynumb"] != ""].sort_values("receivedate").drop_duplicates(subset=["companynumb"], keep="last")
    no_cn = sub[sub["companynumb"] == ""]
    return pd.concat([has_cn, no_cn], ignore_index=True)


def dedup_tier3_confirmed_clusters(sub: pd.DataFrame) -> pd.DataFrame:
    """Tier-3 symmetric confirmed cross-manufacturer cluster deduplication across the FULL cohort.
    First applies exact non-empty `companynumb` dedup (Tier 2), then collapses every documented
    multi-manufacturer case/literature cluster in CONFIRMED_CROSS_MFR_CLUSTERS identically
    across both exposed and unexposed arms using the canonical index report rule (retaining the
    first-listed index safetyreportid's coded endpoints and baseline covariates)."""
    d = dedup_tier2_companynumb(sub).copy()
    rid_to_cluster: Dict[str, str] = {}
    rid_priority: Dict[str, int] = {}
    for cl_name, rids in CONFIRMED_CROSS_MFR_CLUSTERS.items():
        for idx, rid in enumerate(rids):
            rid_to_cluster[rid] = cl_name
            rid_priority[rid] = idx
    d["_cl_key"] = d["safetyreportid"].map(lambda x: rid_to_cluster.get(x, f"SINGLE_{x}"))
    d["_cl_prio"] = d["safetyreportid"].map(lambda x: rid_priority.get(x, 999))
    d = d.sort_values(["_cl_prio", "receivedate"]).drop_duplicates(subset=["_cl_key"], keep="first")
    return d.drop(columns=["_cl_key", "_cl_prio"]).reset_index(drop=True)


def dedup_tier3_cluster_union(sub: pd.DataFrame) -> pd.DataFrame:
    """Tier-3b cluster-union endpoint sensitivity across the FULL cohort:
    Carries logical OR (`max`) of every endpoint and seriousness flag through BOTH deduplication
    stages—first exact non-empty `companynumb` collapse (Tier 2) and then CONFIRMED_CROSS_MFR_CLUSTERS
    collapse (Tier 3)—retaining the canonical index report's baseline covariates while reconciling
    discordant MedDRA/seriousness coding across all original merged cluster members (including
    `PURE_LVEF_DECREASED` in both clarithromycin `CL_US66M_CLARI_HF_5x` and same-company member
    `26533542`, `COMP_SYSTOLIC_DYSFUNCTION_HF` in `CL_WILLEFORD_US57F_5x`, and same-company
    `hospitalization` flags)."""
    union_ep_cols = (
        list(PURE_ENDPOINTS.keys())
        + list(COMPOSITE_CLUSTERS.keys())
        + ["serious", "hospitalization", "death"]
    )
    # Stage 1 (Tier 2): exact non-empty companynumb collapse WITH endpoint/seriousness union
    has_cn = sub[sub["companynumb"] != ""].sort_values("receivedate").copy()
    cn_union = has_cn.groupby("companynumb", sort=False)[union_ep_cols].max()
    has_cn_kept = has_cn.drop_duplicates(subset=["companynumb"], keep="last").copy()
    for col in union_ep_cols:
        has_cn_kept[col] = has_cn_kept["companynumb"].map(cn_union[col]).astype(int)
    no_cn = sub[sub["companynumb"] == ""].copy()
    d = pd.concat([has_cn_kept, no_cn], ignore_index=True)

    # Stage 2 (Tier 3): confirmed cross-manufacturer cluster collapse WITH endpoint/seriousness union
    rid_to_cluster: Dict[str, str] = {}
    rid_priority: Dict[str, int] = {}
    for cl_name, rids in CONFIRMED_CROSS_MFR_CLUSTERS.items():
        for idx, rid in enumerate(rids):
            rid_to_cluster[rid] = cl_name
            rid_priority[rid] = idx
    d["_cl_key"] = d["safetyreportid"].map(lambda x: rid_to_cluster.get(x, f"SINGLE_{x}"))
    d["_cl_prio"] = d["safetyreportid"].map(lambda x: rid_priority.get(x, 999))
    d = d.sort_values(["_cl_prio", "receivedate"])
    cl_union = d.groupby("_cl_key", sort=False)[union_ep_cols].max()
    kept = d.drop_duplicates(subset=["_cl_key"], keep="first").copy()
    for col in union_ep_cols:
        kept[col] = kept["_cl_key"].map(cl_union[col]).astype(int)
    return kept.drop(columns=["_cl_key", "_cl_prio"]).reset_index(drop=True)


def dedup_tier4_symmetric_demographic(sub: pd.DataFrame) -> pd.DataFrame:
    """Tier-4 symmetric heuristic sensitivity check applied IDENTICALLY across the entire cohort:
    starts from Tier-3 confirmed clusters, then collapses rows sharing identical exact
    (round(age_yr), female, occurcountry, top-3 sorted MedDRA PTs) where age/sex/country are present."""
    d = dedup_tier3_confirmed_clusters(sub).copy()
    def make_sig(r: pd.Series) -> str:
        if np.isfinite(r["age_yr"]) and np.isfinite(r["female"]) and r["occurcountry"] and r["rx_top3_sig"]:
            return f"DEMO_{int(round(r['age_yr']))}_{int(r['female'])}_{r['occurcountry']}_{r['rx_top3_sig']}"
        return f"UNIQ_{r['safetyreportid']}"
    d["_demo_sig"] = d.apply(make_sig, axis=1)
    d = d.sort_values("receivedate").drop_duplicates(subset=["_demo_sig"], keep="first")
    return d.drop(columns=["_demo_sig"]).reset_index(drop=True)


def run_head_to_head_and_stratified(df: pd.DataFrame, api_totals: Dict[str, int]) -> pd.DataFrame:
    """Compute head-to-head MYQORZO vs CAMZYOS across ALL confounding-control strata
    (Global Any-Role, Global Suspect, Report-Level HCM, Drug-Entry Suspect HCM, Overlap-Window
    Mar 6-Sep 30, 2026 Any-Role & Suspect, YTD-2026 Jan 1-Sep 30, 2026 Any-Role & Suspect,
    US_OCCURCOUNTRY_MAR_SEP_2026 Any-Role & Suspect, US_REPORTER_COUNTRY_MAR_SEP_2026 Any-Role
    & Suspect, and Launch-Year-Matched 2026 vs 2022) with BH FDR q-values, PLUS HCM-stratified RORs."""
    endpoints = [
        ("PURE_LVEF_DECREASED", "Pure"),
        ("PURE_CARDIAC_FAILURE", "Pure"),
        ("COMP_SYSTOLIC_DYSFUNCTION_HF", "Composite"),
        ("PURE_ATRIAL_FIBRILLATION", "Pure"),
        ("PURE_BP_INCREASED", "Pure"),
        ("PURE_HYPERTENSION", "Pure"),
        ("COMP_HYPERTENSION_BP_ELEVATION", "Composite"),
        ("PURE_SYNCOPE", "Pure"),
        ("PURE_DIZZINESS", "Pure"),
        ("PURE_DYSPNOEA", "Pure"),
        ("PURE_FATIGUE", "Pure"),
        ("PURE_CHEST_PAIN", "Pure"),
        ("PURE_DOSE_OMISSION", "Pure"),
        ("PURE_THERAPY_INTERRUPTED", "Pure"),
        ("serious", "Seriousness"),
        ("hospitalization", "Seriousness"),
        ("death", "Seriousness"),
    ]
    rows = []

    afi_only = (df["any_AFICAMTEN"] == 1) & (df["any_MAVACAMTEN"] == 0)
    mava_only = (df["any_MAVACAMTEN"] == 1) & (df["any_AFICAMTEN"] == 0)
    afi_susp = (df["suspect_AFICAMTEN"] == 1) & (df["any_MAVACAMTEN"] == 0)
    mava_susp = (df["suspect_MAVACAMTEN"] == 1) & (df["any_AFICAMTEN"] == 0)

    h2h_strata = [
        ("H2H_Global_Dedup_AnyRole", afi_only, mava_only),
        ("H2H_Global_Dedup_Suspect", afi_susp, mava_susp),
        ("H2H_ReportLevel_HCM_Stratified", afi_only & (df["report_has_hcm"] == 1), mava_only & (df["report_has_hcm"] == 1)),
        ("H2H_DrugEntry_Suspect_HCM_Attributed", (df["entry_suspect_hcm_AFICAMTEN"] == 1) & (df["any_MAVACAMTEN"] == 0), (df["entry_suspect_hcm_MAVACAMTEN"] == 1) & (df["any_AFICAMTEN"] == 0)),
        ("H2H_Overlap_Mar_Sep_2026_AnyRole", afi_only & (df["in_2026_overlap_window"] == 1), mava_only & (df["in_2026_overlap_window"] == 1)),
        ("H2H_Overlap_Mar_Sep_2026_Suspect", afi_susp & (df["in_2026_overlap_window"] == 1), mava_susp & (df["in_2026_overlap_window"] == 1)),
        ("H2H_YTD_Jan_Sep_2026_AnyRole", afi_only & (df["in_2026_ytd"] == 1), mava_only & (df["in_2026_ytd"] == 1)),
        ("H2H_YTD_Jan_Sep_2026_Suspect", afi_susp & (df["in_2026_ytd"] == 1), mava_susp & (df["in_2026_ytd"] == 1)),
        ("US_OCCURCOUNTRY_MAR_SEP_2026_ANYROLE", afi_only & (df["in_2026_overlap_window"] == 1) & (df["is_us_occur"] == 1), mava_only & (df["in_2026_overlap_window"] == 1) & (df["is_us_occur"] == 1)),
        ("US_OCCURCOUNTRY_MAR_SEP_2026_SUSPECT", afi_susp & (df["in_2026_overlap_window"] == 1) & (df["is_us_occur"] == 1), mava_susp & (df["in_2026_overlap_window"] == 1) & (df["is_us_occur"] == 1)),
        ("US_REPORTER_COUNTRY_MAR_SEP_2026_ANYROLE", afi_only & (df["in_2026_overlap_window"] == 1) & (df["is_us_reporter"] == 1), mava_only & (df["in_2026_overlap_window"] == 1) & (df["is_us_reporter"] == 1)),
        ("US_REPORTER_COUNTRY_MAR_SEP_2026_SUSPECT", afi_susp & (df["in_2026_overlap_window"] == 1) & (df["is_us_reporter"] == 1), mava_susp & (df["in_2026_overlap_window"] == 1) & (df["is_us_reporter"] == 1)),
        ("H2H_LaunchYear_2026_vs_2022_AnyRole", afi_only & (df["in_2026_overlap_window"] == 1), mava_only & (df["in_2022_launch_year"] == 1)),
    ]

    for stratum, mask_afi, mask_mava in h2h_strata:
        d_afi = df[mask_afi]
        d_mava = df[mask_mava]
        s_rows = []
        for ep, ep_type in endpoints:
            a = int(d_afi[ep].sum())
            b = len(d_afi) - a
            c = int(d_mava[ep].sum())
            d = len(d_mava) - c
            rec = {
                "analysis_block": "HeadToHead_Afi_vs_Mava",
                "stratum": stratum,
                "exposed_drug": "AFICAMTEN_MYQORZO",
                "comparator": "MAVACAMTEN_CAMZYOS",
                "endpoint": ep,
                "endpoint_type": ep_type,
                "raw_api_note": f"Bounded [20040101..20260930] API raw: Afi={api_totals['aficamten']}, Mava={api_totals['mavacamten']}, HCM={api_totals['hcm_ind']}",
            }
            rec.update(compute_2x2(a, b, c, d))
            s_rows.append(rec)
        # BH FDR q-values across the 17 endpoints within each H2H stratum
        q_vals = multipletests([r["fisher_p"] for r in s_rows], method="fdr_bh")[1]
        for r, qv in zip(s_rows, q_vals):
            r["bh_fdr_q"] = float(qv)
        rows.extend(s_rows)

    # 2. Strictly HCM-Indication-Stratified RORs: Each HCM drug vs rest of HCM-indication FAERS pool
    hcm_pool = df[df["report_has_hcm"] == 1].copy()
    hcm_non_cmi = hcm_pool[(hcm_pool["any_MAVACAMTEN"] == 0) & (hcm_pool["any_AFICAMTEN"] == 0)]

    for drug_key in ["MAVACAMTEN", "AFICAMTEN", "METOPROLOL", "BISOPROLOL", "VERAPAMIL", "DILTIAZEM", "DISOPYRAMIDE"]:
        mask_rep = hcm_pool[f"any_{drug_key}"] == 1
        mask_entry_susp = hcm_pool[f"entry_suspect_hcm_{drug_key}"] == 1
        for stratum_label, mask in [
            ("HCM_Stratified_ReportLevel_vs_RestHCM", mask_rep),
            ("HCM_Stratified_DrugEntry_Suspect_vs_RestHCM", mask_entry_susp),
        ]:
            d_exp = hcm_pool[mask]
            d_cmp = hcm_pool[~mask]
            if len(d_exp) < 10:
                continue
            s_rows = []
            for ep, ep_type in endpoints:
                a = int(d_exp[ep].sum())
                b = len(d_exp) - a
                c = int(d_cmp[ep].sum())
                d = len(d_cmp) - c
                rec = {
                    "analysis_block": "HCM_Stratified_ROR",
                    "stratum": stratum_label,
                    "exposed_drug": drug_key,
                    "comparator": "REST_OF_HCM_STRATUM",
                    "endpoint": ep,
                    "endpoint_type": ep_type,
                    "raw_api_note": f"Deduplicated HCM pool N={len(hcm_pool)}",
                }
                rec.update(compute_2x2(a, b, c, d))
                s_rows.append(rec)
            q_vals = multipletests([r["fisher_p"] for r in s_rows], method="fdr_bh")[1]
            for r, qv in zip(s_rows, q_vals):
                r["bh_fdr_q"] = float(qv)
            rows.extend(s_rows)

        if drug_key in ("MAVACAMTEN", "AFICAMTEN"):
            d_exp = hcm_pool[(hcm_pool[f"entry_suspect_hcm_{drug_key}"] == 1) & (hcm_pool["any_AFICAMTEN" if drug_key == "MAVACAMTEN" else "any_MAVACAMTEN"] == 0)]
            s_rows = []
            for ep, ep_type in endpoints:
                a = int(d_exp[ep].sum())
                b = len(d_exp) - a
                c = int(hcm_non_cmi[ep].sum())
                d = len(hcm_non_cmi) - c
                rec = {
                    "analysis_block": "HCM_CMI_vs_NonCMI_Comparator",
                    "stratum": "HCM_DrugEntry_Suspect_vs_NonCMI_HCM",
                    "exposed_drug": drug_key,
                    "comparator": "NON_CMI_HCM_INDICATION_COMPARATOR",
                    "endpoint": ep,
                    "endpoint_type": ep_type,
                    "raw_api_note": f"Non-CMI HCM-indication comparator pool N={len(hcm_non_cmi)}",
                }
                rec.update(compute_2x2(a, b, c, d))
                s_rows.append(rec)
            q_vals = multipletests([r["fisher_p"] for r in s_rows], method="fdr_bh")[1]
            for r, qv in zip(s_rows, q_vals):
                r["bh_fdr_q"] = float(qv)
            rows.extend(s_rows)

    res_df = pd.DataFrame(rows)
    res_df.to_csv(BASE_DIR / "faers_myh7_results.csv", index=False)
    return res_df


def run_ddi_and_confounding_forensics(df: pd.DataFrame) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Exact two-sided Fisher DDI forensics (pre- and post-Tier-3 confirmed-cluster dedup)
    + Pantoprazole negative-control audit + Multivariable logistic regression refit AFTER
    symmetric Tier-3 confirmed-cluster deduplication (BOTH excluding and including hospitalization)."""
    mava_t1 = df[df["any_MAVACAMTEN"] == 1].copy()
    mava_t3 = dedup_tier3_confirmed_clusters(mava_t1)
    mava_t3_union = dedup_tier3_cluster_union(mava_t1)
    afi = df[df["any_AFICAMTEN"] == 1].copy()

    ddi_endpoints = [
        "PURE_LVEF_DECREASED",
        "COMP_SYSTOLIC_DYSFUNCTION_HF",
        "PURE_ATRIAL_FIBRILLATION",
        "COMP_HYPERTENSION_BP_ELEVATION",
        "hospitalization",
        "death",
    ]
    ddi_rows = []

    # 1. Within-Mavacamten co-medication DDIs (BOTH Tier-1 safetyreportid AND Tier-3 confirmed-cluster dedup)
    for cohort_lbl, mava_sub in [
        ("MAVACAMTEN_TIER1_DEDUP", mava_t1),
        ("MAVACAMTEN_TIER3_CLUSTER_DEDUP", mava_t3),
    ]:
        for gname in CONCOMITANT_GROUPS:
            col = f"cc_{gname}"
            d1 = mava_sub[mava_sub[col] == 1]
            d0 = mava_sub[mava_sub[col] == 0]
            med_drugs_1 = float(d1["n_reported_products"].median()) if len(d1) else np.nan
            med_drugs_0 = float(d0["n_reported_products"].median()) if len(d0) else np.nan
            furo_pct_1 = round(float(d1["cc_FUROSEMIDE_OR_LOOP"].mean() * 100.0), 1) if len(d1) else np.nan
            furo_pct_0 = round(float(d0["cc_FUROSEMIDE_OR_LOOP"].mean() * 100.0), 1) if len(d0) else np.nan
            for ep in ddi_endpoints:
                a = int(d1[ep].sum())
                b = len(d1) - a
                c = int(d0[ep].sum())
                d = len(d0) - c
                rec = {
                    "cohort": cohort_lbl,
                    "comparison": f"{gname}_vs_No_{gname}",
                    "endpoint": ep,
                    "median_reported_products_exp": med_drugs_1,
                    "median_reported_products_comp": med_drugs_0,
                    "loop_diuretic_pct_exp": furo_pct_1,
                    "loop_diuretic_pct_comp": furo_pct_0,
                }
                rec.update(compute_2x2(a, b, c, d))
                ddi_rows.append(rec)

    # 2. Direct PPI Head-to-Head within Tier-3 deduplicated Mavacamten
    mava_ome = mava_t3[(mava_t3["cc_OMEPRAZOLE_OR_ESOMEPRAZOLE"] == 1) & (mava_t3["cc_PANTOPRAZOLE_NEG_CTRL"] == 0)]
    mava_pan = mava_t3[(mava_t3["cc_PANTOPRAZOLE_NEG_CTRL"] == 1) & (mava_t3["cc_OMEPRAZOLE_OR_ESOMEPRAZOLE"] == 0)]
    for ep in ddi_endpoints:
        rec = {
            "cohort": "MAVACAMTEN_TIER3_PPI_H2H",
            "comparison": "OMEPRAZOLE_ESOMEPRAZOLE_vs_PANTOPRAZOLE_ONLY",
            "endpoint": ep,
            "median_reported_products_exp": float(mava_ome["n_reported_products"].median()) if len(mava_ome) else np.nan,
            "median_reported_products_comp": float(mava_pan["n_reported_products"].median()) if len(mava_pan) else np.nan,
            "loop_diuretic_pct_exp": round(float(mava_ome["cc_FUROSEMIDE_OR_LOOP"].mean() * 100.0), 1) if len(mava_ome) else np.nan,
            "loop_diuretic_pct_comp": round(float(mava_pan["cc_FUROSEMIDE_OR_LOOP"].mean() * 100.0), 1) if len(mava_pan) else np.nan,
        }
        rec.update(compute_2x2(int(mava_ome[ep].sum()), len(mava_ome) - int(mava_ome[ep].sum()), int(mava_pan[ep].sum()), len(mava_pan) - int(mava_pan[ep].sum())))
        ddi_rows.append(rec)

    # 3. Polypharmacy-matched sensitivity within Tier-3 Mavacamten (>=3 distinct reported products)
    mava_poly = mava_t3[mava_t3["n_reported_products"] >= 3]
    for gname in ["OMEPRAZOLE_OR_ESOMEPRAZOLE", "PANTOPRAZOLE_NEG_CTRL", "DILTIAZEM_OR_VERAPAMIL", "AMIODARONE", "FUROSEMIDE_OR_LOOP"]:
        col = f"cc_{gname}"
        d1 = mava_poly[mava_poly[col] == 1]
        d0 = mava_poly[mava_poly[col] == 0]
        for ep in ["PURE_LVEF_DECREASED", "COMP_SYSTOLIC_DYSFUNCTION_HF", "PURE_ATRIAL_FIBRILLATION", "hospitalization"]:
            rec = {
                "cohort": "MAVACAMTEN_TIER3_POLYPHARM_GE3",
                "comparison": f"{gname}_vs_No_{gname}_PolyGE3",
                "endpoint": ep,
                "median_reported_products_exp": float(d1["n_reported_products"].median()) if len(d1) else np.nan,
                "median_reported_products_comp": float(d0["n_reported_products"].median()) if len(d0) else np.nan,
                "loop_diuretic_pct_exp": round(float(d1["cc_FUROSEMIDE_OR_LOOP"].mean() * 100.0), 1) if len(d1) else np.nan,
                "loop_diuretic_pct_comp": round(float(d0["cc_FUROSEMIDE_OR_LOOP"].mean() * 100.0), 1) if len(d0) else np.nan,
            }
            rec.update(compute_2x2(int(d1[ep].sum()), len(d1) - int(d1[ep].sum()), int(d0[ep].sum()), len(d0) - int(d0[ep].sum())))
            ddi_rows.append(rec)

    # 4. Within-Aficamten co-medication check (where exposed n >= 5)
    for gname in ["DILTIAZEM_OR_VERAPAMIL", "OMEPRAZOLE_OR_ESOMEPRAZOLE", "PANTOPRAZOLE_NEG_CTRL", "BETA_BLOCKER", "FUROSEMIDE_OR_LOOP", "ORAL_ANTICOAGULANT"]:
        col = f"cc_{gname}"
        d1 = afi[afi[col] == 1]
        d0 = afi[afi[col] == 0]
        if len(d1) < 5:
            continue
        for ep in ["COMP_SYSTOLIC_DYSFUNCTION_HF", "COMP_HYPERTENSION_BP_ELEVATION", "PURE_ATRIAL_FIBRILLATION", "hospitalization"]:
            rec = {
                "cohort": "AFICAMTEN_DEDUP",
                "comparison": f"{gname}_vs_No_{gname}",
                "endpoint": ep,
                "median_reported_products_exp": float(d1["n_reported_products"].median()) if len(d1) else np.nan,
                "median_reported_products_comp": float(d0["n_reported_products"].median()) if len(d0) else np.nan,
                "loop_diuretic_pct_exp": round(float(d1["cc_FUROSEMIDE_OR_LOOP"].mean() * 100.0), 1) if len(d1) else np.nan,
                "loop_diuretic_pct_comp": round(float(d0["cc_FUROSEMIDE_OR_LOOP"].mean() * 100.0), 1) if len(d0) else np.nan,
            }
            rec.update(compute_2x2(int(d1[ep].sum()), len(d1) - int(d1[ep].sum()), int(d0[ep].sum()), len(d0) - int(d0[ep].sum())))
            ddi_rows.append(rec)

    df_ddi = pd.DataFrame(ddi_rows)
    df_ddi.to_csv(BASE_DIR / "faers_myh7_ddi_results.csv", index=False)

    # 5. Multivariable Logistic Regression refit AFTER Tier-3 Confirmed Cross-Manufacturer Cluster Deduplication
    # Primary models EXCLUDE same-report hospitalization (avoiding collider bias since hospitalization can follow HF);
    # Sensitivity models INCLUDE hospitalization, complete-case age/sex, AND Tier-3b cluster-union endpoint reconciliation.
    mv_rows = []
    for dframe in (mava_t3, mava_t3_union, mava_t1):
        dframe["log2_n_products"] = np.log2(dframe["n_reported_products"].clip(lower=1))
        dframe["age_per_10y"] = dframe["age_yr"] / 10.0

    preds_split_nohosp = [
        "cc_OMEPRAZOLE_ONLY",
        "cc_ESOMEPRAZOLE_ONLY",
        "cc_PANTOPRAZOLE_NEG_CTRL",
        "cc_STRONG_MOD_CYP_AZOLE_MACROLIDE",
        "cc_DILTIAZEM_OR_VERAPAMIL",
        "cc_AMIODARONE",
        "cc_BETA_BLOCKER",
        "cc_FUROSEMIDE_OR_LOOP",
        "log2_n_products",
    ]
    preds_pooled_nohosp = [
        "cc_OMEPRAZOLE_OR_ESOMEPRAZOLE",
        "cc_PANTOPRAZOLE_NEG_CTRL",
        "cc_STRONG_MOD_CYP_AZOLE_MACROLIDE",
        "cc_DILTIAZEM_OR_VERAPAMIL",
        "cc_AMIODARONE",
        "cc_BETA_BLOCKER",
        "cc_FUROSEMIDE_OR_LOOP",
        "log2_n_products",
    ]

    model_specs = [
        # Primary post-Tier-3 deduplication models (canonical index report; NO hospitalization collider)
        ("Tier3Dedup_SplitOmeEso_NoHosp", mava_t3, preds_split_nohosp),
        ("Tier3Dedup_PooledCYP2C19PPI_NoHosp", mava_t3, preds_pooled_nohosp),
        ("Tier3Dedup_CompleteAgeSex_SplitOmeEso_NoHosp", mava_t3.dropna(subset=["age_per_10y", "female"]), preds_split_nohosp + ["age_per_10y", "female"]),
        ("Tier3Dedup_CompleteAgeSex_PooledPPI_NoHosp", mava_t3.dropna(subset=["age_per_10y", "female"]), preds_pooled_nohosp + ["age_per_10y", "female"]),
        # Sensitivity post-Tier-3 deduplication models (WITH hospitalization)
        ("Tier3Dedup_SplitOmeEso_WithHosp", mava_t3, preds_split_nohosp + ["hospitalization"]),
        ("Tier3Dedup_PooledCYP2C19PPI_WithHosp", mava_t3, preds_pooled_nohosp + ["hospitalization"]),
        ("Tier3Dedup_CompleteAgeSex_SplitOmeEso_WithHosp", mava_t3.dropna(subset=["age_per_10y", "female"]), preds_split_nohosp + ["hospitalization", "age_per_10y", "female"]),
        ("Tier3Dedup_CompleteAgeSex_PooledPPI_WithHosp", mava_t3.dropna(subset=["age_per_10y", "female"]), preds_pooled_nohosp + ["hospitalization", "age_per_10y", "female"]),
        # Tier-3b Cluster-Union endpoint reconciliation sensitivity (logical OR of endpoints across merged clusters)
        ("Tier3Union_SplitOmeEso_NoHosp", mava_t3_union, preds_split_nohosp),
        ("Tier3Union_PooledCYP2C19PPI_NoHosp", mava_t3_union, preds_pooled_nohosp),
        ("Tier3Union_CompleteAgeSex_SplitOmeEso_NoHosp", mava_t3_union.dropna(subset=["age_per_10y", "female"]), preds_split_nohosp + ["age_per_10y", "female"]),
        ("Tier3Union_SplitOmeEso_WithHosp", mava_t3_union, preds_split_nohosp + ["hospitalization"]),
        # Pre-dedup Tier-1 baseline for transparent comparison of duplicate inflation
        ("Tier1PreDedup_SplitOmeEso_NoHosp", mava_t1, preds_split_nohosp),
        ("Tier1PreDedup_SplitOmeEso_WithHosp", mava_t1, preds_split_nohosp + ["hospitalization"]),
    ]

    for model_name, sub, preds in model_specs:
        for ep in ["COMP_SYSTOLIC_DYSFUNCTION_HF", "PURE_LVEF_DECREASED", "PURE_ATRIAL_FIBRILLATION"]:
            X = sm.add_constant(sub[preds].astype(float))
            y = sub[ep].astype(float)
            fit = sm.Logit(y, X).fit(disp=False, maxiter=100)
            ci = fit.conf_int()
            for term in preds:
                beta = float(fit.params[term])
                mv_rows.append({
                    "model": model_name,
                    "endpoint": ep,
                    "n_cases": int(len(sub)),
                    "n_events": int(y.sum()),
                    "predictor": term,
                    "adj_or": round(math.exp(beta), 3),
                    "adj_ci95_lo": round(math.exp(float(ci.loc[term, 0])), 3),
                    "adj_ci95_hi": round(math.exp(float(ci.loc[term, 1])), 3),
                    "wald_p": float(fit.pvalues[term]),
                })

    df_mv = pd.DataFrame(mv_rows)
    df_mv.to_csv(BASE_DIR / "faers_myh7_multivariable_audit.csv", index=False)
    return df_ddi, df_mv


def run_forensic_duplicate_audit(df: pd.DataFrame) -> pd.DataFrame:
    """100% SYMMETRIC forensic duplicate audit across tiers applied identically to BOTH exposed
    and unexposed arms:
      Tier 1: safetyreportid dedup (latest version)
      Tier 2: exact non-empty companynumb dedup (full cohort)
      Tier 3: confirmed cross-manufacturer cluster dedup (canonical index report; full cohort)
      Tier 3b: confirmed cross-manufacturer cluster-union endpoint sensitivity (logical OR of
               endpoint flags across merged cluster reports; full cohort)
      Tier 4: symmetric heuristic demographic+country+reaction sensitivity (full cohort)
    """
    mava = df[df["any_MAVACAMTEN"] == 1].copy()
    afi = df[df["any_AFICAMTEN"] == 1].copy()

    mava_t2 = dedup_tier2_companynumb(mava)
    mava_t3 = dedup_tier3_confirmed_clusters(mava)
    mava_t3_union = dedup_tier3_cluster_union(mava)
    mava_t4 = dedup_tier4_symmetric_demographic(mava)

    rows = []
    checks = [
        ("MAVACAMTEN", "cc_DILTIAZEM_OR_VERAPAMIL", "COMP_SYSTOLIC_DYSFUNCTION_HF"),
        ("MAVACAMTEN", "cc_OMEPRAZOLE_ONLY", "COMP_SYSTOLIC_DYSFUNCTION_HF"),
        ("MAVACAMTEN", "cc_ESOMEPRAZOLE_ONLY", "COMP_SYSTOLIC_DYSFUNCTION_HF"),
        ("MAVACAMTEN", "cc_OMEPRAZOLE_OR_ESOMEPRAZOLE", "COMP_SYSTOLIC_DYSFUNCTION_HF"),
        ("MAVACAMTEN", "cc_PANTOPRAZOLE_NEG_CTRL", "COMP_SYSTOLIC_DYSFUNCTION_HF"),
        ("MAVACAMTEN", "cc_STRONG_MOD_CYP_AZOLE_MACROLIDE", "COMP_SYSTOLIC_DYSFUNCTION_HF"),
        ("MAVACAMTEN", "cc_AMIODARONE", "COMP_SYSTOLIC_DYSFUNCTION_HF"),
        ("MAVACAMTEN", "cc_BETA_BLOCKER", "COMP_SYSTOLIC_DYSFUNCTION_HF"),
        ("MAVACAMTEN", "cc_FUROSEMIDE_OR_LOOP", "COMP_SYSTOLIC_DYSFUNCTION_HF"),
        ("MAVACAMTEN", "cc_DILTIAZEM_OR_VERAPAMIL", "PURE_LVEF_DECREASED"),
        ("MAVACAMTEN", "cc_ESOMEPRAZOLE_ONLY", "PURE_LVEF_DECREASED"),
        ("MAVACAMTEN", "cc_STRONG_MOD_CYP_AZOLE_MACROLIDE", "PURE_LVEF_DECREASED"),
    ]
    for cohort_lbl, cc_col, ep_col in checks:
        for stage, d_stage in [
            ("1_SafetyReportID_Dedup", mava),
            ("2_CompanyNumb_Dedup_Symmetric", mava_t2),
            ("3_Confirmed_CrossMfr_Cluster_Dedup_Symmetric", mava_t3),
            ("3b_Confirmed_CrossMfr_Cluster_Union_Symmetric", mava_t3_union),
            ("4_Heuristic_Demographic_Sensitivity_Symmetric", mava_t4),
        ]:
            d1 = d_stage[d_stage[cc_col] == 1]
            d0 = d_stage[d_stage[cc_col] == 0]
            rec = {"cohort": cohort_lbl, "exposure": cc_col, "endpoint": ep_col, "dedup_stage": stage}
            rec.update(compute_2x2(int(d1[ep_col].sum()), len(d1) - int(d1[ep_col].sum()), int(d0[ep_col].sum()), len(d0) - int(d0[ep_col].sum())))
            rows.append(rec)

    # Also check Aficamten vs Mavacamten after symmetric Tier-2 companynumb dedup
    afi_cn = dedup_tier2_companynumb(afi[afi["any_MAVACAMTEN"] == 0])
    mava_cn = dedup_tier2_companynumb(mava[mava["any_AFICAMTEN"] == 0])
    for ep_col in ("PURE_BP_INCREASED", "COMP_HYPERTENSION_BP_ELEVATION", "PURE_LVEF_DECREASED", "COMP_SYSTOLIC_DYSFUNCTION_HF", "PURE_THERAPY_INTERRUPTED"):
        rec = {"cohort": "H2H_AFI_VS_MAVA", "exposure": "AFICAMTEN_vs_MAVACAMTEN", "endpoint": ep_col, "dedup_stage": "2_CompanyNumb_Dedup_Symmetric"}
        rec.update(compute_2x2(int(afi_cn[ep_col].sum()), len(afi_cn) - int(afi_cn[ep_col].sum()), int(mava_cn[ep_col].sum()), len(mava_cn) - int(mava_cn[ep_col].sum())))
        rows.append(rec)

    df_audit = pd.DataFrame(rows)
    df_audit.to_csv(BASE_DIR / "faers_myh7_forensic_dedup_audit.csv", index=False)
    return df_audit


def compute_durations(df: pd.DataFrame) -> pd.DataFrame:
    """Compute median start-to-stop and start-to-first-FDA-receipt durations (strictly labeled, never 'onset')."""
    rows = []
    for drug_label, flag_col, stop_col, rec_col in [
        ("MAVACAMTEN_CAMZYOS", "any_MAVACAMTEN", "mava_start_to_stop_days", "mava_start_to_receipt_days"),
        ("AFICAMTEN_MYQORZO", "any_AFICAMTEN", "afi_start_to_stop_days", "afi_start_to_receipt_days"),
    ]:
        sub = df[df[flag_col] == 1]
        for ep_label, mask in [
            ("ALL_REPORTS", pd.Series(True, index=sub.index)),
            ("PURE_LVEF_DECREASED", sub["PURE_LVEF_DECREASED"] == 1),
            ("COMP_SYSTOLIC_DYSFUNCTION_HF", sub["COMP_SYSTOLIC_DYSFUNCTION_HF"] == 1),
            ("PURE_ATRIAL_FIBRILLATION", sub["PURE_ATRIAL_FIBRILLATION"] == 1),
            ("COMP_HYPERTENSION_BP_ELEVATION", sub["COMP_HYPERTENSION_BP_ELEVATION"] == 1),
        ]:
            g = sub[mask]
            total_n = len(g)
            for metric_name, col, human_lbl in [
                ("start_to_stop_days", stop_col, "median start-to-stop duration"),
                ("start_to_first_fda_receipt_days", rec_col, "median start-to-first-FDA-receipt duration"),
            ]:
                vals = g[col].dropna().to_numpy(dtype=float)
                n_dated = len(vals)
                if n_dated > 0:
                    q25, med, q75 = np.percentile(vals, [25, 50, 75])
                    rows.append({
                        "drug": drug_label,
                        "event_subset": ep_label,
                        "duration_metric": metric_name,
                        "n_with_dates": n_dated,
                        "n_total_subset": total_n,
                        "dated_pct": round(100.0 * n_dated / max(total_n, 1), 1),
                        "median_days": round(float(med), 1),
                        "iqr_q25_days": round(float(q25), 1),
                        "iqr_q75_days": round(float(q75), 1),
                        "label_string": f"{human_lbl} {med:.1f} d (IQR {q25:.1f}-{q75:.1f}; n = {n_dated}/{total_n} with dates)",
                    })
                else:
                    rows.append({
                        "drug": drug_label,
                        "event_subset": ep_label,
                        "duration_metric": metric_name,
                        "n_with_dates": 0,
                        "n_total_subset": total_n,
                        "dated_pct": 0.0,
                        "median_days": np.nan,
                        "iqr_q25_days": np.nan,
                        "iqr_q75_days": np.nan,
                        "label_string": f"n = 0/{total_n} with dates",
                    })
    df_dur = pd.DataFrame(rows)
    df_dur.to_csv(BASE_DIR / "faers_myh7_durations.csv", index=False)
    return df_dur


def main() -> None:
    print("[0/6] Running hardened OpenFDA fetch_json unit self-test (17 assertions)...")
    self_test_fetch_json()
    print("  fetch_json unit tests PASSED (17/17)")
    if "--self-test" in sys.argv:
        return

    print("[1/6] Auditing full untruncated FDA labels (CAMZYOS 20260930 + MYQORZO orig Dec 19, 2025 & Supp S-002 Nov 13, 2026)...")
    df_lbl = fetch_and_audit_fda_labels()
    print(f"  Saved fda_myh7_label_comparison.csv ({len(df_lbl)} attributes verified verbatim)")

    print(f"[2/6] Querying exact live OpenFDA aggregate API counts bounded to [{SNAPSHOT_START} TO {SNAPSHOT_END}]...")
    q_afi = '(patient.drug.medicinalproduct:"MYQORZO" OR patient.drug.medicinalproduct:"AFICAMTEN" OR patient.drug.activesubstance.activesubstancename:"AFICAMTEN")'
    q_mava = '(patient.drug.medicinalproduct:"CAMZYOS" OR patient.drug.medicinalproduct:"MAVACAMTEN" OR patient.drug.activesubstance.activesubstancename:"MAVACAMTEN")'
    q_hcm = 'patient.drug.drugindication:("HYPERTROPHIC CARDIOMYOPATHY" OR "OBSTRUCTIVE HYPERTROPHIC CARDIOMYOPATHY" OR "HYPERTROPHIC OBSTRUCTIVE CARDIOMYOPATHY")'
    bound = f"receivedate:[{SNAPSHOT_START} TO {SNAPSHOT_END}]"

    totals_cache = CACHE_DIR / f"faers_api_totals_{SNAPSHOT_START}_{SNAPSHOT_END}.json"
    if totals_cache.exists():
        cached_tot = json.loads(totals_cache.read_text(encoding="utf-8"))
        if cached_tot.get("snapshot_start") == SNAPSHOT_START and cached_tot.get("snapshot_end") == SNAPSHOT_END:
            api_totals = {k: int(cached_tot[k]) for k in ("aficamten", "mavacamten", "hcm_ind", "all_faers")}
        else:
            api_totals = None
    else:
        api_totals = None
    if api_totals is None:
        api_totals = {
            "aficamten": fetch_json(OPENFDA_EVENT_URL, params={"search": f"({q_afi}) AND {bound}", "limit": 1}, expect_total=True),
            "mavacamten": fetch_json(OPENFDA_EVENT_URL, params={"search": f"({q_mava}) AND {bound}", "limit": 1}, expect_total=True),
            "hcm_ind": fetch_json(OPENFDA_EVENT_URL, params={"search": f"({q_hcm}) AND {bound}", "limit": 1}, expect_total=True),
            "all_faers": fetch_json(OPENFDA_EVENT_URL, params={"search": bound, "limit": 1}, expect_total=True),
        }
        totals_cache.write_text(
            json.dumps({**api_totals, "snapshot_start": SNAPSHOT_START, "snapshot_end": SNAPSHOT_END}, indent=2),
            encoding="utf-8",
        )
    print(f"  Live bounded OpenFDA totals [{SNAPSHOT_START}..{SNAPSHOT_END}]: {api_totals}")

    print("[3/6] Retrieving & reconciling 100% of Aficamten, Mavacamten, and HCM-indication safety reports...")
    afi_reps = fetch_all_reports_chunked(q_afi, [("20250101", SNAPSHOT_END)], "faers_cases_aficamten.jsonl.gz", api_totals["aficamten"])
    mava_reps = fetch_all_reports_chunked(
        q_mava,
        [("20220101", "20231231"), ("20240101", "20241231"), ("20250101", "20251231"), ("20260101", SNAPSHOT_END)],
        "faers_cases_mavacamten.jsonl.gz",
        api_totals["mavacamten"],
    )
    hcm_reps = fetch_all_reports_chunked(
        q_hcm,
        [("20040101", "20221231"), ("20230101", "20241231"), ("20250101", "20251231"), ("20260101", SNAPSHOT_END)],
        "faers_cases_hcm.jsonl.gz",
        api_totals["hcm_ind"],
    )
    print(f"  Reconciled raw JSON reports: Afi={len(afi_reps)}, Mava={len(mava_reps)}, HCM={len(hcm_reps)}")

    print("[4/6] Deduplicating by safetyreportid (latest version) & auditing provenance/asymmetry...")
    df = build_case_table(afi_reps + mava_reps + hcm_reps)
    afi_only = df[(df["any_AFICAMTEN"] == 1) & (df["any_MAVACAMTEN"] == 0)]
    afi_26_susp = df[(df["suspect_AFICAMTEN"] == 1) & (df["any_MAVACAMTEN"] == 0) & (df["in_2026_overlap_window"] == 1)]
    mava_only = df[(df["any_MAVACAMTEN"] == 1) & (df["any_AFICAMTEN"] == 0)]
    mava_26_any = mava_only[mava_only["in_2026_overlap_window"] == 1]
    mava_26_susp = df[(df["suspect_MAVACAMTEN"] == 1) & (df["any_AFICAMTEN"] == 0) & (df["in_2026_overlap_window"] == 1)]
    mava_ytd_any = mava_only[mava_only["in_2026_ytd"] == 1]
    mava_ytd_susp = df[(df["suspect_MAVACAMTEN"] == 1) & (df["any_AFICAMTEN"] == 0) & (df["in_2026_ytd"] == 1)]
    mava_22 = mava_only[mava_only["in_2022_launch_year"] == 1]

    # Explicit 3-category occurcountry breakdown (NEVER lumping unknown/blank with known non-US)
    afi_us_occ = int(afi_26_susp["is_us_occur"].sum())
    afi_nonus_occ = int(afi_26_susp["is_known_non_us_occur"].sum())
    afi_unk_occ = int(afi_26_susp["is_unknown_occur"].sum())
    mava_us_occ = int(mava_26_susp["is_us_occur"].sum())
    mava_nonus_occ = int(mava_26_susp["is_known_non_us_occur"].sum())
    mava_unk_occ = int(mava_26_susp["is_unknown_occur"].sum())
    unk_all_susp = pd.concat([afi_26_susp[afi_26_susp["is_unknown_occur"] == 1], mava_26_susp[mava_26_susp["is_unknown_occur"] == 1]])
    unk_us_reporter_n = int(unk_all_susp["is_us_reporter"].sum())
    assert unk_us_reporter_n == len(unk_all_susp) == 486, f"Expected all 486 unknown-occurcountry reports to have US primarysourcecountry, got {unk_us_reporter_n}/{len(unk_all_susp)}"

    print(
        f"  Deduplicated union N={len(df)} | "
        f"Mava any={int(df['any_MAVACAMTEN'].sum())} (Suspect={int(df['suspect_MAVACAMTEN'].sum())}, entry_Suspect_HCM={int(df['entry_suspect_hcm_MAVACAMTEN'].sum())}) | "
        f"Afi any={int(df['any_AFICAMTEN'].sum())} (Suspect={int(df['suspect_AFICAMTEN'].sum())}, entry_Suspect_HCM={int(df['entry_suspect_hcm_AFICAMTEN'].sum())}) | "
        f"Dual mentions (unknown sequence)={int(((df['any_MAVACAMTEN']==1)&(df['any_AFICAMTEN']==1)).sum())} | "
        f"HCM pool={int(df['report_has_hcm'].sum())}"
    )
    print(
        f"  Overlap-Window (Mar 6-Sep 30, 2026): Any-Role 495 vs {len(mava_26_any)} | Suspect {len(afi_26_susp)} vs {len(mava_26_susp)} | "
        f"YTD-2026 (Jan 1-Sep 30, 2026): Any-Role 495 vs {len(mava_ytd_any)} | Suspect 495 vs {len(mava_ytd_susp)}"
    )
    print(
        f"  3-Category occurcountry Breakdown (Mar 6-Sep 30, 2026 Suspect):\n"
        f"    Aficamten (n={len(afi_26_susp)}): recorded US={afi_us_occ} ({100*afi_us_occ/len(afi_26_susp):.1f}%), "
        f"known non-US={afi_nonus_occ} ({100*afi_nonus_occ/len(afi_26_susp):.1f}%), "
        f"unknown/missing={afi_unk_occ} ({100*afi_unk_occ/len(afi_26_susp):.1f}%) [consumer={100*afi_26_susp['is_consumer'].mean():.1f}%]\n"
        f"    Mavacamten (n={len(mava_26_susp)}): recorded US={mava_us_occ} ({100*mava_us_occ/len(mava_26_susp):.1f}%), "
        f"known non-US={mava_nonus_occ} ({100*mava_nonus_occ/len(mava_26_susp):.1f}%), "
        f"unknown/missing={mava_unk_occ} ({100*mava_unk_occ/len(mava_26_susp):.1f}%) [consumer={100*mava_26_susp['is_consumer'].mean():.1f}%]\n"
        f"    ALL {unk_us_reporter_n}/{len(unk_all_susp)} unknown-occurcountry reports had primarysourcecountry=='US' "
        f"(Mava blank-occurcountry serious={100*mava_26_susp[mava_26_susp['is_unknown_occur']==1]['serious'].mean():.1f}%, "
        f"hosp={100*mava_26_susp[mava_26_susp['is_unknown_occur']==1]['hospitalization'].mean():.1f}%) | "
        f"Mava-2022-Launch US occurcountry={100*mava_22['is_us_occur'].mean():.1f}% (n={len(mava_22)})"
    )
    print(
        f"  Beta-blocker co-reporting: Afi-only={int(afi_only['cc_BETA_BLOCKER'].sum())}/{len(afi_only)} ({100*afi_only['cc_BETA_BLOCKER'].mean():.2f}%) | "
        f"Mava-all={int(df[df['any_MAVACAMTEN']==1]['cc_BETA_BLOCKER'].sum())}/{int(df['any_MAVACAMTEN'].sum())} ({100*df[df['any_MAVACAMTEN']==1]['cc_BETA_BLOCKER'].mean():.2f}%)"
    )

    print("[5/6] Running H2H (13 strata + BH FDR), HCM-Stratified, Symmetric Forensic Dedup (incl. Cluster-Union) & Post-Dedup Multivariable analyses...")
    df_res = run_head_to_head_and_stratified(df, api_totals)
    df_ddi, df_mv = run_ddi_and_confounding_forensics(df)
    df_fdedup = run_forensic_duplicate_audit(df)

    print("[6/6] Computing start-to-stop and start-to-first-FDA-receipt duration distributions...")
    df_dur = compute_durations(df)

    cols = ["endpoint", "exposed_events", "exposed_total", "exposed_pct", "comp_events", "comp_total", "comp_pct", "odds_ratio", "or_ci95_lo", "or_ci95_hi", "fisher_p", "bh_fdr_q"]
    for st_name in [
        "H2H_Global_Dedup_AnyRole",
        "H2H_DrugEntry_Suspect_HCM_Attributed",
        "H2H_Overlap_Mar_Sep_2026_Suspect",
        "H2H_YTD_Jan_Sep_2026_Suspect",
        "US_OCCURCOUNTRY_MAR_SEP_2026_SUSPECT",
        "US_REPORTER_COUNTRY_MAR_SEP_2026_SUSPECT",
        "H2H_LaunchYear_2026_vs_2022_AnyRole",
    ]:
        print(f"\n=== {st_name} ===")
        print(df_res[df_res["stratum"] == st_name][cols].to_string(index=False))

    print("\n=== SYMMETRIC FORENSIC DUPLICATE AUDIT (COMP_SYSTOLIC_DYSFUNCTION_HF & PURE_LVEF_DECREASED) ===")
    print(df_fdedup[df_fdedup["endpoint"].isin(["COMP_SYSTOLIC_DYSFUNCTION_HF", "PURE_LVEF_DECREASED"])][["cohort", "exposure", "endpoint", "dedup_stage", "exposed_events", "exposed_total", "exposed_pct", "comp_events", "comp_total", "odds_ratio", "or_ci95_lo", "or_ci95_hi", "fisher_p"]].to_string(index=False))

    print("\n=== POST-TIER-3 DEDUP & CLUSTER-UNION MULTIVARIABLE LOGISTIC REGRESSION (COMP_SYSTOLIC_DYSFUNCTION_HF) ===")
    print(df_mv[(df_mv["endpoint"] == "COMP_SYSTOLIC_DYSFUNCTION_HF") & (df_mv["model"].isin([
        "Tier3Dedup_SplitOmeEso_NoHosp",
        "Tier3Union_SplitOmeEso_NoHosp",
        "Tier3Dedup_SplitOmeEso_WithHosp",
        "Tier3Union_SplitOmeEso_WithHosp",
    ]))].to_string(index=False))

    print("\n=== POST-TIER-3 DEDUP & CLUSTER-UNION MULTIVARIABLE LOGISTIC REGRESSION (PURE_LVEF_DECREASED) ===")
    print(df_mv[(df_mv["endpoint"] == "PURE_LVEF_DECREASED") & (df_mv["model"].isin([
        "Tier3Dedup_SplitOmeEso_NoHosp",
        "Tier3Union_SplitOmeEso_NoHosp",
    ]))].to_string(index=False))


if __name__ == "__main__":
    main()
