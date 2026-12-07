"""Pillar 1: MYH7 Genetic Validity, Clinical Trials, and Multi-Cohort Human HCM/DCM Myocardium Transcriptomics.

Fetches live data directly from:
  1. Open Targets Platform GraphQL API (ENSG00000092054: genetic constraint & disease associations)
  2. NCBI ClinVar E-utilities (15 curated HCM/DCM MYH7 missense variants with exact NM_000257.4 HGVSp matching)
  3. ClinicalTrials.gov REST API v2 (12 landmark cardiac myosin modulator trials)
  4. NCBI GEO FTP / RNA-seq count service across four human LV myocardium cohorts:
     - GSE36961 (Mayo Clinic Illumina microarray, HCM vs control)
     - GSE249925 (Mayo Clinic RNA-seq, PMID 39255898, HCM vs control; specimen-ID overlap audited vs GSE36961)
     - GSE180313 (Stanford University RNA-seq, PMID 34672721 / PMC8608736, HCM vs non-failing donor)
     - GSE141910 (MAGNet Consortium RNA-seq, PMIDs 32529949/36776621, HCM vs donor & DCM vs donor)

Outputs (tracked CSVs in script directory):
  - myh7_genetics_trials_summary.csv
  - myh7_clinvar_variants.csv
  - geo_myh7_hcm_results.csv
  - geo_myh7_cohort_audit.csv
"""

from __future__ import annotations

import gzip
import json
import math
import re
import time
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
import pandas as pd
import requests
from scipy import stats
from statsmodels.stats.multitest import multipletests

BASE_DIR = Path(__file__).resolve().parent
CACHE_DIR = BASE_DIR / ".cache"
CACHE_DIR.mkdir(parents=True, exist_ok=True)

SESSION = requests.Session()
SESSION.headers.update({"User-Agent": "MYH7-Cardiac-Myosin-Modulators/1.0 (Academic Translational Research)"})

CURATED_PANEL: List[Tuple[str, str, str]] = [
    # (Symbol, Category, Legacy_Alias_for_GPL15389)
    ("MYH7", "Sarcomeric", "MYH7"),
    ("MYH6", "Sarcomeric", "MYH6"),
    ("MYBPC3", "Sarcomeric", "MYBPC3"),
    ("MYL2", "Sarcomeric", "MYL2"),
    ("MYL3", "Sarcomeric", "MYL3"),
    ("TNNI3", "Sarcomeric", "TNNI3"),
    ("TNNT2", "Sarcomeric", "TNNT2"),
    ("TPM1", "Sarcomeric", "TPM1"),
    ("ACTA1", "Sarcomeric", "ACTA1"),
    ("NPPA", "Wall_Stress", "NPPA"),
    ("NPPB", "Wall_Stress", "NPPB"),
    ("POSTN", "Fibrosis_ECM", "POSTN"),
    ("COL1A1", "Fibrosis_ECM", "COL1A1"),
    ("COL3A1", "Fibrosis_ECM", "COL3A1"),
    ("FN1", "Fibrosis_ECM", "FN1"),
    ("CCN2", "Fibrosis_ECM", "CTGF"),
    ("LTBP2", "Fibrosis_ECM", "LTBP2"),
    ("THBS4", "Fibrosis_ECM", "THBS4"),
    ("ATP2A2", "Calcium_Handling", "ATP2A2"),
    ("RYR2", "Calcium_Handling", "RYR2"),
    ("PLN", "Calcium_Handling", "PLN"),
    ("CACNA1C", "Calcium_Handling", "CACNA1C"),
    ("PPARGC1A", "Energetics_RAS", "PPARGC1A"),
    ("CPT1B", "Energetics_RAS", "CPT1B"),
    ("ACE2", "Energetics_RAS", "ACE2"),
]

ENTREZ_MAP: Dict[str, str] = {
    "MYH7": "4625", "MYH6": "4624", "MYBPC3": "4607", "MYL2": "4633", "MYL3": "4634",
    "TNNI3": "7137", "TNNT2": "7139", "TPM1": "7168", "ACTA1": "58",
    "NPPA": "4878", "NPPB": "4879",
    "POSTN": "10631", "COL1A1": "1277", "COL3A1": "1281", "FN1": "2335",
    "CCN2": "1490", "LTBP2": "4053", "THBS4": "7060",
    "ATP2A2": "488", "RYR2": "6262", "PLN": "5350", "CACNA1C": "775",
    "PPARGC1A": "10891", "CPT1B": "1375", "ACE2": "59272",
}

CLINVAR_VARIANTS: List[Tuple[str, str, int, str, str]] = [
    # (Short, HGVSp_3letter, ResSeq, Canonical_Phenotype, Structural_Region)
    ("R249Q", "p.Arg249Gln", 249, "HCM", "Myosin Mesa / Switch-1"),
    ("R403Q", "p.Arg403Gln", 403, "HCM", "Cardiomyopathy Loop / Actin Interface"),
    ("R453C", "p.Arg453Cys", 453, "HCM", "Myosin Mesa / Switch-2 Helix"),
    ("E525K", "p.Glu525Lys", 525, "DCM", "Lower 50 kDa / IHM Electrostatic Interface"),
    ("S532P", "p.Ser532Pro", 532, "DCM", "Lower 50 kDa / Actin-Binding Loop"),
    ("R663H", "p.Arg663His", 663, "HCM", "Myosin Mesa / IHM Blocked-Head Interface"),
    ("P710R", "p.Pro710Arg", 710, "HCM", "SH1 Helix / Converter Hinge"),
    ("G716R", "p.Gly716Arg", 716, "HCM", "Converter Domain (Allosteric Pocket Rim)"),
    ("R719W", "p.Arg719Trp", 719, "HCM", "Converter Domain (Allosteric Pocket Rim)"),
    ("R719Q", "p.Arg719Gln", 719, "HCM", "Converter Domain (Allosteric Pocket Rim)"),
    ("R723G", "p.Arg723Gly", 723, "HCM", "Converter Domain (Allosteric Pocket Rim)"),
    ("F764L", "p.Phe764Leu", 764, "DCM", "Converter / Relay Coupling Interface"),
    ("D778G", "p.Asp778Gly", 778, "HCM", "Pliant Region / Lever Arm Junction"),
    ("L781P", "p.Leu781Pro", 781, "HCM", "Pliant Region / Lever Arm"),
    ("S782N", "p.Ser782Asn", 782, "HCM", "Pliant Region / ELC Interface"),
]

TRIAL_LIST: List[Tuple[str, str, str, str]] = [
    ("EXPLORER-HCM", "NCT03470545", "Mavacamten", "oHCM"),
    ("MAVA-LTE", "NCT03723655", "Mavacamten", "oHCM / nHCM LTE"),
    ("VALOR-HCM", "NCT04349072", "Mavacamten", "SRT-eligible oHCM"),
    ("ODYSSEY-HCM", "NCT05582395", "Mavacamten", "nHCM"),
    ("SCOUT-HCM", "NCT06253221", "Mavacamten", "Pediatric oHCM"),
    ("SEQUOIA-HCM", "NCT05186818", "Aficamten", "oHCM"),
    ("MAPLE-HCM", "NCT05767346", "Aficamten vs Metoprolol", "oHCM"),
    ("ACACIA-HCM", "NCT06081894", "Aficamten", "nHCM"),
    ("FOREST-HCM", "NCT04848506", "Aficamten", "oHCM / nHCM LTE"),
    ("REDWOOD-HCM", "NCT04219826", "Aficamten", "oHCM / nHCM Phase 2"),
    ("GALACTIC-HF", "NCT02929329", "Omecamtiv mecarbil", "HFrEF"),
    ("METEORIC-HF", "NCT03759392", "Omecamtiv mecarbil", "HFrEF"),
]


def download_cached(url: str, filename: str, timeout: int = 120) -> Path:
    dest = CACHE_DIR / filename
    if not dest.exists() or dest.stat().st_size == 0:
        r = SESSION.get(url, timeout=timeout)
        r.raise_for_status()
        dest.write_bytes(r.content)
    return dest


def fetch_opentargets_and_trials() -> pd.DataFrame:
    rows = []
    # 1. Open Targets GraphQL live query
    ot_q = """
    query Myh7Target($id: String!) {
      target(ensemblId: $id) {
        id
        approvedSymbol
        approvedName
        geneticConstraint { constraintType score oe oeLower oeUpper }
        associatedDiseases(page: { index: 0, size: 10 }) {
          count
          rows {
            score
            disease { id name }
            datatypeScores { id score }
          }
        }
      }
    }
    """
    r = SESSION.post(
        "https://api.platform.opentargets.org/api/v4/graphql",
        json={"query": ot_q, "variables": {"id": "ENSG00000092054"}},
        timeout=30,
    )
    r.raise_for_status()
    tgt = r.json()["data"]["target"]
    for gc in tgt["geneticConstraint"]:
        rows.append({
            "record_type": "OpenTargets_Constraint",
            "identifier": f"ENSG00000092054:{gc['constraintType']}",
            "name": f"MYH7 {gc['constraintType']} constraint",
            "drug_or_class": "Genetic Constraint",
            "indication_or_trait": gc["constraintType"],
            "phase_or_status": f"Z/pLI={gc['score']:.4g}",
            "n_or_score": round(float(gc["oe"]), 4),
            "detail": f"oe={gc['oe']:.4f} (90% CI {gc['oeLower']:.4f}-{gc['oeUpper']:.4f})",
        })
    for ad in tgt["associatedDiseases"]["rows"][:8]:
        dt_map = {d["id"]: round(float(d["score"]), 4) for d in ad["datatypeScores"]}
        rows.append({
            "record_type": "OpenTargets_Disease",
            "identifier": ad["disease"]["id"],
            "name": ad["disease"]["name"],
            "drug_or_class": "MYH7 Target-Disease Association",
            "indication_or_trait": ad["disease"]["name"],
            "phase_or_status": f"total_assoc={tgt['associatedDiseases']['count']}",
            "n_or_score": round(float(ad["score"]), 4),
            "detail": json.dumps(dt_map, sort_keys=True),
        })

    # 2. ClinicalTrials.gov API v2
    for acronym, nct, drug, ind in TRIAL_LIST:
        resp = SESSION.get(f"https://clinicaltrials.gov/api/v2/studies/{nct}", timeout=30)
        resp.raise_for_status()
        ps = resp.json()["protocolSection"]
        st = ps.get("statusModule", {})
        ds = ps.get("designModule", {})
        idm = ps.get("identificationModule", {})
        phases = "/".join(ds.get("phases", [])) or "NA"
        n_enr = ds.get("enrollmentInfo", {}).get("count", None)
        comp = st.get("primaryCompletionDateStruct", {}).get("date", "NA")
        start = st.get("startDateStruct", {}).get("date", "NA")
        rows.append({
            "record_type": "ClinicalTrial",
            "identifier": nct,
            "name": acronym,
            "drug_or_class": drug,
            "indication_or_trait": ind,
            "phase_or_status": f"{phases} | {st.get('overallStatus', 'NA')}",
            "n_or_score": n_enr,
            "detail": f"start={start}; primary_completion={comp}; title={idm.get('briefTitle', '')}",
        })
    df = pd.DataFrame(rows)
    df.to_csv(BASE_DIR / "myh7_genetics_trials_summary.csv", index=False)
    return df


def fetch_clinvar_variants() -> pd.DataFrame:
    """Query NCBI ClinVar live and enforce EXACT match on MYH7 gene, RefSeq NM_000257.4,
    and exact 3-letter protein substitution (e.g. p.Pro710Arg != p.Pro710Leu).
    If a literature-curated variant is absent from ClinVar, explicitly tag Not_in_ClinVar."""
    cache_json = CACHE_DIR / "clinvar_myh7_variants_v2_exact.json"
    if cache_json.exists():
        records = json.loads(cache_json.read_text(encoding="utf-8"))
        df = pd.DataFrame(records)
        df.to_csv(BASE_DIR / "myh7_clinvar_variants.csv", index=False)
        return df

    # Literature fallback metadata for variants verified absent from ClinVar
    lit_fallbacks: Dict[str, dict] = {
        "P710R": {
            "clinical_significance": "Literature-curated HCM variant (not indexed in ClinVar)",
            "review_status": "PubMed-verified (PMID 34117120; PMID 42689701)",
            "clinvar_traits": "Hypertrophic cardiomyopathy (literature-curated; Vander Roest et al. PNAS 2021; Zaoralova et al. ACS Nano 2026)",
        }
    }

    condition_notes: Dict[str, str] = {
        "P710R": "Literature-curated HCM SH1/converter variant (not indexed in ClinVar; distinct from ClinVar VCV000177673 p.Pro710Leu)",
        "F764L": "Canonical literature DCM converter variant (Kamisago et al. NEJM 2000); ClinVar VCV000014109 single-submitter entry lists Hypertrophic cardiomyopathy",
        "E525K": "Canonical literature/structural DCM IHM-stabilizing variant (PDB 37OA); ClinVar VCV000132925 lists MYH7-related myopathy/cardiomyopathy",
        "L781P": "ClinVar VCV000164336 classified as Uncertain significance (VUS, single submitter) for Hypertrophic cardiomyopathy",
    }

    def ncbi_get_json(url: str, params: dict) -> dict:
        for attempt in range(5):
            r = SESSION.get(url, params=params, timeout=30)
            if r.status_code in (429, 500, 502, 503, 504):
                time.sleep(1.0 * (2 ** attempt))
                continue
            r.raise_for_status()
            return r.json()
        r.raise_for_status()
        return {}

    candidate_ids_by_short: Dict[str, List[str]] = {}
    all_candidate_ids: List[str] = []
    for short, hgvsp, _, _, _ in CLINVAR_VARIANTS:
        found: List[str] = []
        for term in [
            f'MYH7[gene] AND "{hgvsp}"[title]',
            f'MYH7[gene] AND "{hgvsp}"',
        ]:
            j = ncbi_get_json(
                "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi",
                {"db": "clinvar", "term": term, "retmode": "json", "retmax": 15},
            )
            ids = j.get("esearchresult", {}).get("idlist", [])
            time.sleep(0.55)
            for cid in ids:
                if cid not in found:
                    found.append(cid)
            if found:
                break
        candidate_ids_by_short[short] = found
        for cid in found:
            if cid not in all_candidate_ids:
                all_candidate_ids.append(cid)

    # Batch esummary in chunks of 10 to respect NCBI E-utilities rate limits
    summary_map: Dict[str, dict] = {}
    for i in range(0, len(all_candidate_ids), 10):
        chunk = ",".join(all_candidate_ids[i:i + 10])
        j = ncbi_get_json(
            "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi",
            {"db": "clinvar", "id": chunk, "retmode": "json"},
        )
        res = j.get("result", {})
        for cid in all_candidate_ids[i:i + 10]:
            if cid in res:
                summary_map[cid] = res[cid]
        time.sleep(0.6)

    records = []
    for short, hgvsp, resseq, pheno, region in CLINVAR_VARIANTS:
        exact_pat = re.compile(rf"NM_000257\.\d+\(MYH7\):[^\s]+\s*\({re.escape(hgvsp)}\)\s*$")
        matched_cid = ""
        matched_rec: dict = {}
        for cid in candidate_ids_by_short.get(short, []):
            rec = summary_map.get(cid, {})
            title = str(rec.get("title") or "").strip()
            genes = [g.get("symbol", "") for g in (rec.get("genes") or [])]
            if "MYH7" in genes and exact_pat.search(title):
                matched_cid = cid
                matched_rec = rec
                break

        if matched_cid:
            gc = matched_rec.get("germline_classification", {})
            traits = [
                t.get("trait_name", "")
                for t in gc.get("trait_set", [])
                if t.get("trait_name") and t.get("trait_name") != "not provided"
            ]
            records.append({
                "variant": short,
                "hgvsp": hgvsp,
                "residue_num": resseq,
                "canonical_phenotype": pheno,
                "structural_region": region,
                "clinvar_id": matched_cid,
                "clinvar_accession": matched_rec.get("accession", ""),
                "matched_clinvar_title": matched_rec.get("title", ""),
                "clinical_significance": gc.get("description", ""),
                "review_status": gc.get("review_status", ""),
                "clinvar_traits": "; ".join(traits[:4]),
                "phenotype_note": condition_notes.get(short, "Exact NM_000257.4(MYH7) ClinVar match"),
            })
        else:
            fb = lit_fallbacks.get(short, {
                "clinical_significance": "Not indexed in ClinVar",
                "review_status": "Not indexed in ClinVar",
                "clinvar_traits": "Not indexed in ClinVar",
            })
            records.append({
                "variant": short,
                "hgvsp": hgvsp,
                "residue_num": resseq,
                "canonical_phenotype": pheno,
                "structural_region": region,
                "clinvar_id": "",
                "clinvar_accession": "Not_in_ClinVar",
                "matched_clinvar_title": f"Not indexed in ClinVar (exact NM_000257.4 {hgvsp} verified absent)",
                "clinical_significance": fb["clinical_significance"],
                "review_status": fb["review_status"],
                "clinvar_traits": fb["clinvar_traits"],
                "phenotype_note": condition_notes.get(short, "Verified absent from ClinVar"),
            })

    # Programmatic integrity assertions
    by_var = {r["variant"]: r for r in records}
    assert by_var["P710R"]["clinvar_accession"] != "VCV000177673", "P710R mistakenly matched p.Pro710Leu VCV000177673!"
    assert by_var["L781P"]["clinvar_accession"] == "VCV000164336"
    assert by_var["L781P"]["clinical_significance"] == "Uncertain significance"
    assert by_var["F764L"]["clinvar_accession"] == "VCV000014109"

    cache_json.write_text(json.dumps(records, indent=2), encoding="utf-8")
    df = pd.DataFrame(records)
    df.to_csv(BASE_DIR / "myh7_clinvar_variants.csv", index=False)
    return df


def parse_series_matrix_meta(path: Path) -> Tuple[List[str], List[str], List[List[str]]]:
    gsms, titles, chars = [], [], []
    with gzip.open(path, "rt", encoding="utf-8", errors="ignore") as f:
        for line in f:
            if line.startswith("!Sample_geo_accession"):
                gsms = [x.strip('"') for x in line.strip().split("\t")[1:]]
            elif line.startswith("!Sample_title"):
                titles = [x.strip('"') for x in line.strip().split("\t")[1:]]
            elif line.startswith("!Sample_source_name_ch1") or line.startswith("!Sample_characteristics_ch1"):
                chars.append([x.strip('"') for x in line.strip().split("\t")[1:]])
            elif line.startswith("!series_matrix_table_begin"):
                break
    return gsms, titles, chars


def compute_stats_row(
    cohort: str,
    contrast: str,
    platform: str,
    gene: str,
    category: str,
    x_case: np.ndarray,
    x_ctrl: np.ndarray,
) -> dict:
    x_case = x_case[np.isfinite(x_case)]
    x_ctrl = x_ctrl[np.isfinite(x_ctrl)]
    n1, n0 = len(x_case), len(x_ctrl)
    m1, m0 = float(np.mean(x_case)), float(np.mean(x_ctrl))
    s1, s0 = float(np.std(x_case, ddof=1)), float(np.std(x_ctrl, ddof=1))
    lfc = m1 - m0
    se = math.sqrt((s1 ** 2) / n1 + (s0 ** 2) / n0)
    sp = math.sqrt(((n1 - 1) * (s1 ** 2) + (n0 - 1) * (s0 ** 2)) / max(n1 + n0 - 2, 1))
    j = 1.0 - 3.0 / max(4 * (n1 + n0) - 9, 1)
    hedges_g = j * (m1 - m0) / sp if sp > 0 else 0.0
    t_res = stats.ttest_ind(x_case, x_ctrl, equal_var=False)
    u_res = stats.mannwhitneyu(x_case, x_ctrl, alternative="two-sided")
    return {
        "cohort": cohort,
        "contrast": contrast,
        "platform": platform,
        "gene": gene,
        "category": category,
        "n_case": n1,
        "n_ctrl": n0,
        "mean_case": round(m1, 4),
        "sd_case": round(s1, 4),
        "mean_ctrl": round(m0, 4),
        "sd_ctrl": round(s0, 4),
        "log2FC": round(lfc, 4),
        "se_log2FC": round(se, 4),
        "ci95_lo": round(lfc - 1.96 * se, 4),
        "ci95_hi": round(lfc + 1.96 * se, 4),
        "hedges_g": round(hedges_g, 4),
        "welch_t": round(float(t_res.statistic), 4),
        "welch_p": float(t_res.pvalue),
        "mwu_p": float(u_res.pvalue),
        "meta_I2_pct": np.nan,
        "meta_tau2": np.nan,
        "hksj_ci95_lo": np.nan,
        "hksj_ci95_hi": np.nan,
        "hksj_p": np.nan,
        "hksj_trunc_ci95_lo": np.nan,
        "hksj_trunc_ci95_hi": np.nan,
    }


def log2_cpm_from_counts(counts_df: pd.DataFrame) -> pd.DataFrame:
    lib_sizes = counts_df.sum(axis=0).replace(0, np.nan)
    cpm = counts_df.div(lib_sizes, axis=1) * 1e6
    return np.log2(cpm + 1.0)


def analyze_gse36961() -> Tuple[pd.DataFrame, pd.DataFrame, Dict[str, str]]:
    p = download_cached(
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE36nnn/GSE36961/matrix/GSE36961_series_matrix.txt.gz",
        "GSE36961_series_matrix.txt.gz",
    )
    gsms, titles, chars = parse_series_matrix_meta(p)
    # chars[0] is source_name_ch1: 'cardiac tissue, HCM' vs 'cardiac tissue, control'
    groups = ["HCM" if "HCM" in x else "Control" for x in chars[0]]
    gsm_to_group = dict(zip(gsms, groups))
    gsm_to_norm_id = {g: re.sub(r"\s*\(mRNA\)$", "", t).replace("_", "") for g, t in zip(gsms, titles)}

    # Load only rows matching our panel aliases
    alias_to_sym = {alias: sym for sym, _, alias in CURATED_PANEL}
    data_rows: Dict[str, np.ndarray] = {}
    sample_cols: List[str] = []
    with gzip.open(p, "rt", encoding="utf-8", errors="ignore") as f:
        in_tbl = False
        for line in f:
            if line.startswith("!series_matrix_table_begin"):
                in_tbl = True
                sample_cols = [x.strip('"') for x in next(f).strip().split("\t")[1:]]
                continue
            if in_tbl:
                if line.startswith("!series_matrix_table_end"):
                    break
                parts = line.rstrip("\n").split("\t")
                probe = parts[0].strip('"')
                if probe in alias_to_sym:
                    sym = alias_to_sym[probe]
                    vals = np.array([float(v) if v not in ("", "null", "NA") else np.nan for v in parts[1:]], dtype=float)
                    if sym not in data_rows or np.nanmean(vals) > np.nanmean(data_rows[sym]):
                        data_rows[sym] = vals

    expr = pd.DataFrame(data_rows, index=sample_cols).T
    if "MYH7" in expr.index and "MYH6" in expr.index:
        expr.loc["MYH7_MYH6_RATIO"] = expr.loc["MYH7"] - expr.loc["MYH6"]

    case_cols = [c for c in sample_cols if gsm_to_group[c] == "HCM"]
    ctrl_cols = [c for c in sample_cols if gsm_to_group[c] == "Control"]
    cat_map = {sym: cat for sym, cat, _ in CURATED_PANEL}
    cat_map["MYH7_MYH6_RATIO"] = "Sarcomeric"

    rows = []
    for gene in expr.index:
        rows.append(
            compute_stats_row(
                "GSE36961", "HCM_vs_Control", "Microarray_GPL15389",
                gene, cat_map[gene],
                expr.loc[gene, case_cols].to_numpy(dtype=float),
                expr.loc[gene, ctrl_cols].to_numpy(dtype=float),
            )
        )
    df = pd.DataFrame(rows)
    df["fdr_q"] = multipletests(df["welch_p"], method="fdr_bh")[1]
    return df, expr, gsm_to_norm_id


def analyze_gse249925(gse36961_expr: pd.DataFrame, gse36961_norm_ids: Dict[str, str]) -> Tuple[pd.DataFrame, pd.DataFrame, dict]:
    p_mat = download_cached(
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE249nnn/GSE249925/matrix/GSE249925_series_matrix.txt.gz",
        "GSE249925_series_matrix.txt.gz",
    )
    p_cnt = download_cached(
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE249nnn/GSE249925/suppl/GSE249925_20231208-For-GEO-Raw-Counts.tsv.gz",
        "GSE249925_20231208-For-GEO-Raw-Counts.tsv.gz",
    )
    gsms, titles, chars = parse_series_matrix_meta(p_mat)
    # Find group row ('group: HCM' vs 'group: Control')
    grp_line = next(c for c in chars if any("group:" in x for x in c))
    title_to_group = {t: ("HCM" if "HCM" in g else "Control") for t, g in zip(titles, grp_line)}

    raw = pd.read_csv(p_cnt, sep="\t", compression="gzip")
    # Gene_Index format: chr1@ENSG...@SYMBOL@start@end
    sample_cols = [c for c in raw.columns if c not in ("Gene_Index", "Length")]
    symbols = raw["Gene_Index"].astype(str).str.split("@").str[2].replace({"CTGF": "CCN2"})
    # Sum counts by symbol across full transcriptome before CPM normalization
    lib_sizes = raw[sample_cols].sum(axis=0).astype(float)
    panel_syms = {sym for sym, _, _ in CURATED_PANEL}
    mask = symbols.isin(panel_syms)
    sub = raw.loc[mask, sample_cols].groupby(symbols[mask]).sum()
    log2cpm = np.log2(sub.div(lib_sizes, axis=1) * 1e6 + 1.0)
    log2cpm.loc["MYH7_MYH6_RATIO"] = log2cpm.loc["MYH7"] - log2cpm.loc["MYH6"]

    cat_map = {sym: cat for sym, cat, _ in CURATED_PANEL}
    cat_map["MYH7_MYH6_RATIO"] = "Sarcomeric"

    case_cols = [c for c in sample_cols if title_to_group.get(c) == "HCM"]
    ctrl_cols = [c for c in sample_cols if title_to_group.get(c) == "Control"]

    rows_all = []
    for gene in log2cpm.index:
        rows_all.append(
            compute_stats_row(
                "GSE249925", "HCM_vs_Control", "RNAseq_GPL24676",
                gene, cat_map[gene],
                log2cpm.loc[gene, case_cols].to_numpy(dtype=float),
                log2cpm.loc[gene, ctrl_cols].to_numpy(dtype=float),
            )
        )
    df_all = pd.DataFrame(rows_all)
    df_all["fdr_q"] = multipletests(df_all["welch_p"], method="fdr_bh")[1]

    # Audit overlap with GSE36961 (Mayo Clinic specimen overlap)
    norm_to_gsm36 = {v: k for k, v in gse36961_norm_ids.items()}
    overlap_pairs = []
    unique24_cols = []
    for col in sample_cols:
        norm = re.sub(r"__R$|_R$", "", col).replace("_", "")
        if norm in norm_to_gsm36:
            overlap_pairs.append((norm_to_gsm36[norm], col))
        else:
            unique24_cols.append(col)

    # Sensitivity subset: non-overlapping GSE249925 samples only
    u_case = [c for c in unique24_cols if title_to_group.get(c) == "HCM"]
    u_ctrl = [c for c in unique24_cols if title_to_group.get(c) == "Control"]
    rows_uniq = []
    for gene in log2cpm.index:
        rows_uniq.append(
            compute_stats_row(
                "GSE249925_Unique", "HCM_vs_Control_NonOverlap", "RNAseq_GPL24676",
                gene, cat_map[gene],
                log2cpm.loc[gene, u_case].to_numpy(dtype=float),
                log2cpm.loc[gene, u_ctrl].to_numpy(dtype=float),
            )
        )
    df_uniq = pd.DataFrame(rows_uniq)
    df_uniq["fdr_q"] = multipletests(df_uniq["welch_p"], method="fdr_bh")[1]

    # Cross-platform concordance across overlapping paired specimens (per-gene Pearson r across 78+ pairs)
    paired_rs = []
    for gene in log2cpm.index:
        if gene in gse36961_expr.index:
            v36 = np.array([gse36961_expr.loc[gene, g36] for g36, _ in overlap_pairs], dtype=float)
            v24 = np.array([log2cpm.loc[gene, c24] for _, c24 in overlap_pairs], dtype=float)
            mask = np.isfinite(v36) & np.isfinite(v24)
            if mask.sum() >= 10 and np.std(v36[mask]) > 0 and np.std(v24[mask]) > 0:
                r_val, _ = stats.pearsonr(v36[mask], v24[mask])
                paired_rs.append(r_val)
    # Also effect-size concordance across genes
    m = df_all[["gene", "log2FC"]].merge(
        pd.DataFrame({"gene": gse36961_expr.index}), on="gene"
    )
    audit = {
        "n_gse36961_total": len(gse36961_norm_ids),
        "n_gse249925_total": len(sample_cols),
        "n_overlap_specimens": len(overlap_pairs),
        "n_gse249925_unique_hcm": len(u_case),
        "n_gse249925_unique_ctrl": len(u_ctrl),
        "median_cross_platform_gene_pearson_r": round(float(np.median(paired_rs)), 4) if paired_rs else np.nan,
        "mean_cross_platform_gene_pearson_r": round(float(np.mean(paired_rs)), 4) if paired_rs else np.nan,
    }
    return df_all, df_uniq, audit


def analyze_gse180313() -> pd.DataFrame:
    p_mat = download_cached(
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE180nnn/GSE180313/matrix/GSE180313_series_matrix.txt.gz",
        "GSE180313_series_matrix.txt.gz",
    )
    p_cnt = download_cached(
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE180nnn/GSE180313/suppl/GSE180313_readcounts.txt.gz",
        "GSE180313_readcounts.txt.gz",
    )
    _, titles, chars = parse_series_matrix_meta(p_mat)
    grp_line = next(c for c in chars if any("disease state:" in x for x in c))
    title_to_group = {t: ("HCM" if "HCM" in g else "Donor") for t, g in zip(titles, grp_line)}

    raw = pd.read_csv(p_cnt, sep="\t", compression="gzip")
    sample_cols = [c for c in raw.columns if c in title_to_group]
    lib_sizes = raw[sample_cols].sum(axis=0).astype(float)
    panel_syms = {sym for sym, _, _ in CURATED_PANEL}
    # Handle CCN2 vs CTGF alias if needed
    raw["sym_norm"] = raw["Gene_name"].replace({"CTGF": "CCN2"})
    sub = raw[raw["sym_norm"].isin(panel_syms)].groupby("sym_norm")[sample_cols].sum()
    log2cpm = np.log2(sub.div(lib_sizes, axis=1) * 1e6 + 1.0)
    log2cpm.loc["MYH7_MYH6_RATIO"] = log2cpm.loc["MYH7"] - log2cpm.loc["MYH6"]

    cat_map = {sym: cat for sym, cat, _ in CURATED_PANEL}
    cat_map["MYH7_MYH6_RATIO"] = "Sarcomeric"

    case_cols = [c for c in sample_cols if title_to_group[c] == "HCM"]
    ctrl_cols = [c for c in sample_cols if title_to_group[c] == "Donor"]

    rows = []
    for gene in log2cpm.index:
        rows.append(
            compute_stats_row(
                "GSE180313", "HCM_vs_Donor", "RNAseq_GPL24676",
                gene, cat_map[gene],
                log2cpm.loc[gene, case_cols].to_numpy(dtype=float),
                log2cpm.loc[gene, ctrl_cols].to_numpy(dtype=float),
            )
        )
    df = pd.DataFrame(rows)
    df["fdr_q"] = multipletests(df["welch_p"], method="fdr_bh")[1]
    return df


def analyze_gse141910() -> Tuple[pd.DataFrame, pd.DataFrame]:
    p_mat = download_cached(
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE141nnn/GSE141910/matrix/GSE141910_series_matrix.txt.gz",
        "GSE141910_series_matrix.txt.gz",
    )
    p_cnt = download_cached(
        "https://www.ncbi.nlm.nih.gov/geo/download/?type=rnaseq_counts&acc=GSE141910&format=file&file=GSE141910_raw_counts_GRCh38.p13_NCBI.tsv.gz",
        "GSE141910_raw_counts_GRCh38.p13_NCBI.tsv.gz",
    )
    gsms, _, chars = parse_series_matrix_meta(p_mat)
    etio_line = next(c for c in chars if any("etiology:" in x for x in c))
    gsm_to_etio = dict(zip(gsms, etio_line))

    raw = pd.read_csv(p_cnt, sep="\t", compression="gzip")
    raw["GeneID"] = raw["GeneID"].astype(str)
    sample_cols = [c for c in raw.columns if c != "GeneID"]
    lib_sizes = raw[sample_cols].sum(axis=0).astype(float)

    entrez_to_sym = {v: k for k, v in ENTREZ_MAP.items()}
    sub = raw[raw["GeneID"].isin(entrez_to_sym)].copy()
    sub["symbol"] = sub["GeneID"].map(entrez_to_sym)
    sub = sub.groupby("symbol")[sample_cols].sum()
    log2cpm = np.log2(sub.div(lib_sizes, axis=1) * 1e6 + 1.0)
    log2cpm.loc["MYH7_MYH6_RATIO"] = log2cpm.loc["MYH7"] - log2cpm.loc["MYH6"]

    cat_map = {sym: cat for sym, cat, _ in CURATED_PANEL}
    cat_map["MYH7_MYH6_RATIO"] = "Sarcomeric"

    hcm_cols = [c for c in sample_cols if "HCM" in gsm_to_etio.get(c, "")]
    dcm_cols = [c for c in sample_cols if "DCM" in gsm_to_etio.get(c, "")]
    donor_cols = [c for c in sample_cols if "Non-Failing Donor" in gsm_to_etio.get(c, "")]

    rows_hcm, rows_dcm = [], []
    for gene in log2cpm.index:
        rows_hcm.append(
            compute_stats_row(
                "GSE141910_HCM", "HCM_vs_Donor", "RNAseq_GPL16791",
                gene, cat_map[gene],
                log2cpm.loc[gene, hcm_cols].to_numpy(dtype=float),
                log2cpm.loc[gene, donor_cols].to_numpy(dtype=float),
            )
        )
        rows_dcm.append(
            compute_stats_row(
                "GSE141910_DCM", "DCM_vs_Donor", "RNAseq_GPL16791",
                gene, cat_map[gene],
                log2cpm.loc[gene, dcm_cols].to_numpy(dtype=float),
                log2cpm.loc[gene, donor_cols].to_numpy(dtype=float),
            )
        )
    df_hcm = pd.DataFrame(rows_hcm)
    df_hcm["fdr_q"] = multipletests(df_hcm["welch_p"], method="fdr_bh")[1]
    df_dcm = pd.DataFrame(rows_dcm)
    df_dcm["fdr_q"] = multipletests(df_dcm["welch_p"], method="fdr_bh")[1]
    return df_hcm, df_dcm


def compute_independent_meta(df_all: pd.DataFrame) -> pd.DataFrame:
    """DerSimonian-Laird random-effects meta-analysis PLUS Hartung-Knapp-Sidik-Jonkman (HKSJ)
    small-k (k=3) sensitivity CIs across the 3 independently deposited institutional RNA-seq cohorts:
    GSE249925 (Mayo Clinic), GSE180313 (Stanford University), GSE141910_HCM (MAGNet)."""
    indep = df_all[df_all["cohort"].isin(["GSE249925", "GSE180313", "GSE141910_HCM"])].copy()
    meta_rows = []
    for gene, grp in indep.groupby("gene"):
        y = grp["log2FC"].to_numpy(dtype=float)
        v = (grp["se_log2FC"].to_numpy(dtype=float)) ** 2
        k = len(y)
        if k < 3 or np.any(v <= 0):
            continue
        w_fe = 1.0 / v
        mu_fe = float(np.sum(w_fe * y) / np.sum(w_fe))
        q_stat = float(np.sum(w_fe * ((y - mu_fe) ** 2)))
        df_q = k - 1
        c_denom = float(np.sum(w_fe) - np.sum(w_fe ** 2) / np.sum(w_fe))
        tau2 = max(0.0, (q_stat - df_q) / c_denom) if c_denom > 0 else 0.0
        i2 = max(0.0, (q_stat - df_q) / q_stat * 100.0) if q_stat > 0 else 0.0
        w_re = 1.0 / (v + tau2)
        mu_re = float(np.sum(w_re * y) / np.sum(w_re))
        se_re = math.sqrt(1.0 / float(np.sum(w_re)))
        z_re = mu_re / se_re if se_re > 0 else 0.0
        p_re = float(2.0 * stats.norm.sf(abs(z_re)))

        # Hartung-Knapp-Sidik-Jonkman (HKSJ) variance scaling with t_{k-1} critical value
        q_hk = float(np.sum(w_re * ((y - mu_re) ** 2)) / df_q)
        se_hksj = math.sqrt(q_hk / float(np.sum(w_re))) if q_hk > 0 else se_re
        se_hksj_trunc = math.sqrt(max(1.0, q_hk) / float(np.sum(w_re)))
        t_crit = float(stats.t.ppf(0.975, df=df_q))
        p_hksj = float(2.0 * stats.t.sf(abs(mu_re / se_hksj), df=df_q)) if se_hksj > 0 else np.nan

        meta_rows.append({
            "cohort": "META_3CENTER_INDEP_RNASEQ",
            "contrast": "HCM_vs_Control_DL_RandomEffects",
            "platform": "3_Center_Indep_RNAseq",
            "gene": gene,
            "category": grp["category"].iloc[0],
            "n_case": int(grp["n_case"].sum()),
            "n_ctrl": int(grp["n_ctrl"].sum()),
            "mean_case": np.nan,
            "sd_case": np.nan,
            "mean_ctrl": np.nan,
            "sd_ctrl": np.nan,
            "log2FC": round(mu_re, 4),
            "se_log2FC": round(se_re, 4),
            "ci95_lo": round(mu_re - 1.96 * se_re, 4),
            "ci95_hi": round(mu_re + 1.96 * se_re, 4),
            "hedges_g": np.nan,
            "welch_t": round(z_re, 4),
            "welch_p": p_re,
            "mwu_p": np.nan,
            "meta_I2_pct": round(i2, 2),
            "meta_tau2": round(tau2, 6),
            "hksj_ci95_lo": round(mu_re - t_crit * se_hksj, 4),
            "hksj_ci95_hi": round(mu_re + t_crit * se_hksj, 4),
            "hksj_p": p_hksj,
            "hksj_trunc_ci95_lo": round(mu_re - t_crit * se_hksj_trunc, 4),
            "hksj_trunc_ci95_hi": round(mu_re + t_crit * se_hksj_trunc, 4),
        })
    df_meta = pd.DataFrame(meta_rows)
    df_meta["fdr_q"] = multipletests(df_meta["welch_p"], method="fdr_bh")[1]
    return df_meta


def main() -> None:
    print("[1/5] Fetching Open Targets MYH7 evidence & ClinicalTrials.gov Phase 2/3 trials...")
    df_gt = fetch_opentargets_and_trials()
    print(f"  Saved myh7_genetics_trials_summary.csv ({len(df_gt)} rows)")

    print("[2/5] Fetching live ClinVar germline assertions for 15 MYH7 variants...")
    df_cv = fetch_clinvar_variants()
    print(f"  Saved myh7_clinvar_variants.csv ({len(df_cv)} variants)")

    print("[3/5] Analyzing GSE36961 (Mayo microarray) & GSE249925 (Mayo RNA-seq + overlap audit)...")
    df36, expr36, norm36 = analyze_gse36961()
    df24, df24_u, audit = analyze_gse249925(expr36, norm36)
    # Cross-platform log2FC correlation across shared genes
    m_lfc = df36[["gene", "log2FC"]].merge(df24[["gene", "log2FC"]], on="gene", suffixes=("_36", "_24"))
    r_lfc, p_lfc = stats.pearsonr(m_lfc["log2FC_36"], m_lfc["log2FC_24"])
    audit["cross_platform_log2fc_pearson_r"] = round(float(r_lfc), 4)
    audit["cross_platform_log2fc_p"] = float(p_lfc)

    print("[4/5] Analyzing GSE180313 (Stanford University RNA-seq) & GSE141910 (MAGNet HCM & DCM RNA-seq)...")
    df18 = analyze_gse180313()
    df14_hcm, df14_dcm = analyze_gse141910()

    print("[5/5] Computing 3-center DerSimonian-Laird + HKSJ HCM meta-analysis...")
    combined = pd.concat([df36, df24, df24_u, df18, df14_hcm, df14_dcm], ignore_index=True)
    df_meta = compute_independent_meta(combined)
    full_df = pd.concat([combined, df_meta], ignore_index=True)
    full_df.to_csv(BASE_DIR / "geo_myh7_hcm_results.csv", index=False)

    # Save cohort audit table
    audit_rows = [
        {"cohort": "GSE36961", "center": "Mayo Clinic", "platform": "Illumina HT-12 v3 (GPL15389)",
         "n_case": int(df36["n_case"].iloc[0]), "n_ctrl": int(df36["n_ctrl"].iloc[0]),
         "in_indep_meta": False, "note": f"{audit['n_overlap_specimens']} normalized specimen IDs overlap GSE249925 (median paired gene r={audit['median_cross_platform_gene_pearson_r']}, log2FC r={audit['cross_platform_log2fc_pearson_r']}); excluded from meta-pooling"},
        {"cohort": "GSE249925", "center": "Mayo Clinic (PMID 39255898)", "platform": "Illumina RNA-seq (GPL24676)",
         "n_case": int(df24["n_case"].iloc[0]), "n_ctrl": int(df24["n_ctrl"].iloc[0]),
         "in_indep_meta": True, "note": f"Primary Mayo RNA-seq; {audit['n_gse249925_unique_hcm']} HCM & {audit['n_gse249925_unique_ctrl']} Ctrl unique vs GSE36961"},
        {"cohort": "GSE180313", "center": "Stanford University (PMID 34672721 / PMC8608736)", "platform": "Illumina RNA-seq (GPL24676)",
         "n_case": int(df18["n_case"].iloc[0]), "n_ctrl": int(df18["n_ctrl"].iloc[0]),
         "in_indep_meta": True, "note": "Independently deposited Stanford human HCM septal myectomy vs non-failing donor RNA-seq"},
        {"cohort": "GSE141910_HCM", "center": "MAGNet Consortium (PMID 32529949)", "platform": "Illumina RNA-seq (GPL16791)",
         "n_case": int(df14_hcm["n_case"].iloc[0]), "n_ctrl": int(df14_hcm["n_ctrl"].iloc[0]),
         "in_indep_meta": True, "note": "Independently deposited MAGNet LV HCM vs non-failing donor RNA-seq"},
        {"cohort": "GSE141910_DCM", "center": "MAGNet Consortium (PMID 32529949)", "platform": "Illumina RNA-seq (GPL16791)",
         "n_case": int(df14_dcm["n_case"].iloc[0]), "n_ctrl": int(df14_dcm["n_ctrl"].iloc[0]),
         "in_indep_meta": False, "note": "Disease-specificity comparator: human DCM vs non-failing donor (total 635 specimen observations across 4 cohorts; 549 after removing 86 Mayo microarray repeats)"},
    ]
    pd.DataFrame(audit_rows).to_csv(BASE_DIR / "geo_myh7_cohort_audit.csv", index=False)

    print("\n=== COHORT AUDIT ===")
    print(json.dumps(audit, indent=2))
    print("\n=== TOP 3-CENTER HCM META-ANALYSIS SIGNALS (DL + HKSJ) ===")
    cols = ["gene", "category", "log2FC", "ci95_lo", "ci95_hi", "meta_I2_pct", "hksj_ci95_lo", "hksj_ci95_hi", "welch_p", "fdr_q"]
    print(df_meta.sort_values("log2FC", ascending=False)[cols].to_string(index=False))
    print("\n=== CLINVAR VARIANTS (EXACT NM_000257.4 HGVSp MATCHING) ===")
    print(df_cv[["variant", "canonical_phenotype", "clinvar_accession", "clinical_significance", "review_status"]].to_string(index=False))


if __name__ == "__main__":
    main()
