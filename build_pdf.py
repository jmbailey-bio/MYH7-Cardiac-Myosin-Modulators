"""Compile MYH7_Cardiac_Myosin_Modulators_Preprint.md into a typeset 300-DPI preprint PDF via Chrome headless."""

from __future__ import annotations

import base64
import re
import shutil
import subprocess
import sys
from pathlib import Path

import markdown

BASE_DIR = Path(__file__).resolve().parent
MD_PATH = BASE_DIR / "MYH7_Cardiac_Myosin_Modulators_Preprint.md"
PDF_PATH = BASE_DIR / "MYH7_Cardiac_Myosin_Modulators_Preprint.pdf"
TMP_HTML = BASE_DIR / ".cache" / "manuscript_build.html"
TMP_HTML.parent.mkdir(parents=True, exist_ok=True)

CHROME_CANDIDATES = [
    "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome",
    "/Applications/Chromium.app/Contents/MacOS/Chromium",
    shutil.which("google-chrome"),
    shutil.which("chromium"),
    shutil.which("chromium-browser"),
]

FIGURE_CAPTIONS = {
    "figures/Figure1_MYH7_HCM_Transcriptomics.png": (
        "Figure 1. Multi-Cohort Human LV Myocardium Transcriptomics and Three-Center Institutional HCM Meta-Analysis. "
        "(A) Annotated log2FC heatmap across 18 core sarcomeric, wall-stress, fibrotic, calcium-handling, and energetic "
        "markers spanning four NCBI GEO human LV myocardium cohorts (Mayo microarray GSE36961 [106 vs 39], Mayo RNA-seq "
        "GSE249925 [97 vs 23], Stanford University GSE180313 [13 vs 7], MAGNet HCM [28 vs 161], and MAGNet DCM [161 vs 161]; "
        "BH FDR *q < 0.05, **q < 0.01, ***q < 0.001). Normalized specimen-ID auditing identified 86 shared Mayo specimens "
        "between GSE36961 and GSE249925 (cross-platform log2FC r = 0.908); GSE36961 was excluded from meta-pooling. "
        "(B) Three-center institutional DerSimonian–Laird random-effects RNA-seq meta-analysis (N = 329 LV specimens: "
        "138 HCM vs 191 controls) showing MYH7/MYH6 isoform shift (+2.94, q = 4.8e−06, I² = 85.4%; HKSJ +0.56 to +5.32), "
        "MYH6 collapse (−2.55, q = 1.6e−05, I² = 89.9%; HKSJ −5.11 to +0.01), universal ATP2A2/SERCA2a suppression "
        "(−1.09, q = 6.0e−31, I² = 0%), myofibrotic THBS4/POSTN/LTBP2 induction, and non-significant ACE2 (+0.92, q = 0.183)."
    ),
    "figures/Figure2_MYH7_HeadToHead_FAERS_and_DDIs.png": (
        "Figure 2. Confounding-Controlled Head-to-Head OpenFDA FAERS Comparison (MYQORZO vs CAMZYOS) and Symmetric Mavacamten DDI Forensics. "
        "(A) Deduplicated case-level OpenFDA FAERS reporting odds ratios (95% CI, log scale) comparing aficamten (MYQORZO) versus "
        "mavacamten (CAMZYOS) across Global Any-Role (G: 495 vs 6,048, circles), US occurcountry Mar 6–Sep 30, 2026 Suspect "
        "(Occ: 467 vs 1,219, teal diamonds), US primarysourcecountry Mar 6–Sep 30, 2026 Suspect (Rep: 485 vs 1,687, amber squares), "
        "and Launch-Year-Matched (LY: MYQORZO Mar–Sep 2026 vs CAMZYOS 2022, 495 vs 390, purple triangles; right-pointing arrow marks "
        "Launch-Year Therapy interrupted upper CI → 58.3). Pure Blood pressure increased (G 4.68, Occ 5.03, Rep 5.79, LY 3.02) and "
        "composite HTN/BP (G 2.44, Occ 2.57, Rep 2.83, LY 1.86) persist across all strata. Missing occurcountry coding in the overlap "
        "window (24.7% mavacamten [468/1,891] vs 3.6% aficamten [18/495], all 486 US-reported via primarysourcecountry) drives "
        "field-dependent inversion of Hospitalization (Global OR = 1.05, p = 0.68; Overlap-Window Suspect OR = 0.70, p = 0.0035; "
        "Rep 93/485 vs 429/1,687, OR = 0.70, p = 0.0046 vs Occ 91/467 vs 157/1,219, OR = 1.64, p = 9.2e−04) and Any serious "
        "(Rep OR = 0.54 vs Occ OR = 1.13), whereas Systolic dysf./HF, AF, and LVEF decreased are null under both US definitions. "
        "(B) Within-mavacamten composite Systolic dysfunction / HF reporting ORs contrasting Tier-1 pre-dedup crude Fisher OR (n = 6,050, circles), "
        "Tier-3 symmetric confirmed-cluster deduplicated OR (n = 5,996, open triangles), and post-Tier-3 multivariable adjOR excluding "
        "same-report hospitalization (squares), exposing pantoprazole attenuation (adjOR 1.16, p = 0.45) and duplicate-collapse attenuation "
        "of esomeprazole (5/17 deduplicated reports; adjOR 3.38, p = 0.029) and azole/macrolide CYP inhibitors (7/38 deduplicated reports; adjOR 1.90, p = 0.15 NS)."
    ),
    "figures/Figure3_MYH7_3D_Allosteric_Pocket_and_IHM_Ablation.png": (
        "Figure 3. Static 160-Point Shrake–Rupley Pocket Burial, Multi-Chain IHM Coordinate Ablation, Variant Mapping, and RDKit Space. "
        "(A) Strictly bounded 0–100% static ligand pocket burial across representative 2023–2026 MYH7 complexes showing deep Switch-2 "
        "burial of aficamten (9F6C 6I6, 96.7%, sole exit C16) versus the orthogonal converter/SH1 pocket (Jaccard = 0.00 vs 6I6) shared "
        "by mavacamten (8QYR/9YP9/9GZ1 XB2, 84.0–89.3%, exits C05/C15; intact 6-chain IHM partner ablation ΔSASA = 0.00 Å²) and "
        "human primed omecamtiv mecarbil (31GY 2OW, 90.2%, exit C01, Jaccard = 0.625 vs XB2). "
        "(B) Minimum heavy-atom distance of curated HCM/DCM variants to XB2 (8QYR) vs 6I6 (9F6C), distinguishing ClinVar Pathogenic/LP HCM "
        "(red circles), ClinVar VUS L781P (amber square), literature-curated P710R (crimson star, Not_in_ClinVar), and DCM variants "
        "(purple diamonds; *F764L literature DCM / ClinVar HCM), sized by 37OA E525K IHM partner-chain ΔSASA (E525K +25.8 Å² in 37OA "
        "vs 0.0 Å² in BOTH WT ligand-free IHM 8ACT and WT+XB2 IHM 9YP9). "
        "(C) RDKit in-silico Crippen cLogP vs TPSA optimization space with exact Wager CNS MPO scores (all six designed analogs: "
        "BasN = 0, PAINS = 0, Brenk = 0; MPO 4.34–5.50, all remaining ≥ 4.0)."
    ),
    "figures/Figure4_MYH7_Clinical_and_Optimized_2D_Structures.png": (
        "Figure 4. Clinical β-Cardiac Myosin Modulators (Exact RCSB CCD) and Six Stereospecifically Verified Oral Analogs. "
        "2D structures rendered at 300 DPI using rdCoordGen.AddCoords from tracked myh7_analog_candidates.csv. Row 1 shows "
        "canonical RCSB CCD clinical scaffolds with static 3D-verified solvent-exposed exit atoms highlighted (mavacamten XB2 C15 & "
        "C05/C06; aficamten 6I6 C16; omecamtiv mecarbil 2OW C01). Row 2 shows Series A Switch-2 analogs stereospecifically verified at "
        "6I6 C16 (MYH7-OPT-1..3); Row 3 shows Series B converter-pocket analogs verified at XB2 C15 (MYH7-OPT-4..5) and C05/C06 "
        "(MYH7-OPT-6, TPSA 85.4 Å²). All physicochemical values (including exact Wager MPO) are RDKit in-silico estimates."
    ),
}


def img_to_data_uri(rel_path: str) -> str:
    b64 = base64.b64encode((BASE_DIR / rel_path).read_bytes()).decode("ascii")
    return f"data:image/png;base64,{b64}"


def make_figure_html(rel_path: str, max_h_in: float) -> str:
    cap = FIGURE_CAPTIONS[rel_path]
    return (
        f'<figure class="pub-fig">\n'
        f'  <img src="{img_to_data_uri(rel_path)}" style="max-height:{max_h_in}in;" alt="{cap[:60]}" />\n'
        f'  <figcaption>{cap}</figcaption>\n'
        f'</figure>\n'
    )


def inject_figures(html: str) -> str:
    reps = [
        (
            r"<p><em>\(See <strong>Figure 1</strong>, <a[^>]*>Figure1_MYH7_HCM_Transcriptomics\.png</a>\.\)</em></p>",
            make_figure_html("figures/Figure1_MYH7_HCM_Transcriptomics.png", 3.15),
        ),
        (
            r"<p><em>\(See <strong>Figure 2</strong>, <a[^>]*>Figure2_MYH7_HeadToHead_FAERS_and_DDIs\.png</a>\.\)</em></p>",
            make_figure_html("figures/Figure2_MYH7_HeadToHead_FAERS_and_DDIs.png", 2.95),
        ),
        (
            r"<p><em>\(See <strong>Figure 3</strong>, <a[^>]*>Figure3_MYH7_3D_Allosteric_Pocket_and_IHM_Ablation\.png</a>\.\)</em></p>",
            make_figure_html("figures/Figure3_MYH7_3D_Allosteric_Pocket_and_IHM_Ablation.png", 3.55),
        ),
        (
            r"<p><em>\(See <strong>Figure 4</strong>, <a[^>]*>Figure4_MYH7_Clinical_and_Optimized_2D_Structures\.png</a>\.\)</em></p>",
            make_figure_html("figures/Figure4_MYH7_Clinical_and_Optimized_2D_Structures.png", 5.10),
        ),
    ]
    for pat, rep in reps:
        html, n = re.subn(pat, rep, html)
        assert n == 1, f"Expected 1 match for {pat}, got {n}"
    return html


def postprocess_html(html: str) -> str:
    # Tag Page 1 metadata header block cleanly
    html = re.sub(r"(</h1>\s*)<p>", r'\1<p class="meta-block">', html, count=1)

    # Tag table titles and footnotes
    html = re.sub(r"<p>(<strong>Table \d+\.)", r'<p class="table-title">\1', html)
    html = re.sub(r"<p><em>\*", r'<p class="table-footnote"><em>*', html)

    idx = [0]
    def repl_tbl(_):
        idx[0] += 1
        return f'<table class="tbl tbl-{idx[0]}">'
    html = re.sub(r"<table>", repl_tbl, html)

    # Keep short <code> stat expressions (<= 28 chars, EVEN WITH SPACES like 'q = 0.015', 'I² = 0%',
    # 'LVEF < 50%', 'adjOR = 3.38 [1.13–10.08]', 'N = 1,022', '3.2–3.3 Å', '50.08–75.55 Å²') non-wrapping!
    # Exclude long SMILES / long strings (> 28 chars) so Table 4 SMILES wrap cleanly inside their column.
    def wrap_short_code(m):
        inner = m.group(1)
        if len(inner) <= 28:
            return f'<code class="nowrap">{inner}</code>'
        return f"<code>{inner}</code>"

    html = re.sub(r"<code>([^<]+)</code>", wrap_short_code, html)

    # Wrap numeric (lo–hi) CIs, scientific exponents, and plain-text numeric ranges with units in white-space:nowrap
    # Process text outside HTML tags safely
    parts = re.split(r"(<[^>]+>)", html)
    in_code = False
    for i, tok in enumerate(parts):
        if tok.startswith("<code"):
            in_code = True
            continue
        if tok.startswith("</code"):
            in_code = False
            continue
        if tok.startswith("<") or in_code:
            continue
        tok = re.sub(
            r"\(([+\u2212\-]?\d+\.\d+[\u2013\-][+\u2212\-]?\d+\.\d+)\)",
            r'<span class="ci-nowrap">(\1)</span>',
            tok,
        )
        tok = re.sub(
            r"(\d+\.\d+e[\u2212\-]\d+)",
            r'<span class="ci-nowrap">\1</span>',
            tok,
        )
        tok = re.sub(
            r"(\b\d+(?:\.\d+)?[\u2013\-]\d+(?:\.\d+)?\s*(?:Å²?|mmHg|days?|mg|%))",
            r'<span class="ci-nowrap">\1</span>',
            tok,
        )
        parts[i] = tok
    return "".join(parts)


CSS = """
@page {
  size: letter;
  margin: 0.50in 0.52in 0.56in 0.52in;
  @bottom-center {
    content: counter(page);
    font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", Arial, sans-serif;
    font-size: 8pt;
    color: #64748b;
  }
}
* { box-sizing: border-box; }
body {
  font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", "Segoe UI", Arial, sans-serif;
  font-size: 8.65pt;
  line-height: 1.38;
  color: #111827;
  margin: 0;
  padding: 0;
}
h1 {
  font-size: 12.6pt;
  line-height: 1.24;
  color: #0f172a;
  margin: 0 0 6pt 0;
  padding-bottom: 5pt;
  border-bottom: 1.5pt solid #1d4ed8;
}
h2 {
  font-size: 10.4pt;
  color: #0f172a;
  margin: 9.5pt 0 4pt 0;
  padding-bottom: 2pt;
  border-bottom: 0.75pt solid #cbd5e1;
  break-after: avoid;
  page-break-after: avoid;
}
h3 {
  font-size: 9.2pt;
  color: #1e3a8a;
  margin: 7.5pt 0 3pt 0;
  break-after: avoid;
  page-break-after: avoid;
}
p { margin: 0 0 5pt 0; text-align: justify; hyphens: auto; }
p.meta-block { text-align: left; hyphens: none; line-height: 1.40; font-size: 8.15pt; }
p.table-title { margin: 6.5pt 0 2.5pt 0; break-after: avoid; page-break-after: avoid; text-align: left; hyphens: none; font-size: 8.0pt; }
p.table-footnote { font-size: 7.0pt; line-height: 1.28; color: #334155; text-align: left; hyphens: none; margin: -3.5pt 0 6.5pt 0; }
hr { border: none; border-top: 0.75pt solid #e2e8f0; margin: 6.5pt 0; }
ul, ol { margin: 2.5pt 0 5.5pt 0; padding-left: 15pt; }
li { margin-bottom: 2.4pt; text-align: left; hyphens: none; }
code {
  font-family: "SFMono-Regular", Menlo, Consolas, monospace;
  font-size: 7.0pt;
  background: #f1f5f9;
  padding: 0.35pt 1.6pt;
  border-radius: 2pt;
  color: #0f172a;
  overflow-wrap: anywhere;
  hyphens: none;
}
code.nowrap {
  white-space: nowrap;
  overflow-wrap: normal;
  hyphens: none;
}
span.ci-nowrap { white-space: nowrap; }
a { color: #1d4ed8; text-decoration: none; }

table.tbl {
  width: 100%;
  border-collapse: collapse;
  margin: 3.5pt 0 7pt 0;
  font-size: 6.45pt;
  line-height: 1.21;
  table-layout: fixed;
}
table.tbl th {
  background: #f1f5f9;
  color: #0f172a;
  font-weight: 700;
  text-align: left;
  padding: 2.6pt 2.8pt;
  border-top: 1.2pt solid #334155;
  border-bottom: 0.9pt solid #475569;
  vertical-align: bottom;
  overflow-wrap: break-word;
  hyphens: none;
}
table.tbl th code { white-space: normal; }
table.tbl td {
  padding: 2.2pt 2.8pt;
  border-bottom: 0.5pt solid #cbd5e1;
  vertical-align: top;
  overflow-wrap: break-word;
  hyphens: none;
}
table.tbl tr { break-inside: avoid; page-break-inside: avoid; }
table.tbl tbody tr:nth-child(even) { background: #f8fafc; }

/* Table 1: 8 columns (GEO) */
table.tbl-1 { font-size: 6.1pt; }
table.tbl-1 th:nth-child(1) { width: 15.5%; }
table.tbl-1 th:nth-child(2),
table.tbl-1 th:nth-child(3),
table.tbl-1 th:nth-child(4),
table.tbl-1 th:nth-child(5),
table.tbl-1 th:nth-child(8) { width: 9.0%; text-align: right; }
table.tbl-1 th:nth-child(6) { width: 21.5%; text-align: right; }
table.tbl-1 th:nth-child(7) { width: 18.0%; text-align: right; }
table.tbl-1 td:nth-child(n+2) { text-align: right; }

/* Table 2: 7 columns (FAERS Head-to-Head across 6 strata incl. dual US occurcountry vs primarysourcecountry) */
table.tbl-2 { font-size: 5.7pt; line-height: 1.16; }
table.tbl-2 th, table.tbl-2 td { padding: 1.9pt 2.1pt; }
table.tbl-2 th:nth-child(1) { width: 15.0%; }
table.tbl-2 th:nth-child(2) { width: 19.0%; text-align: right; }
table.tbl-2 th:nth-child(3) { width: 10.0%; text-align: right; }
table.tbl-2 th:nth-child(4) { width: 10.5%; text-align: right; }
table.tbl-2 th:nth-child(5) { width: 15.5%; text-align: right; }
table.tbl-2 th:nth-child(6) { width: 15.5%; text-align: right; }
table.tbl-2 th:nth-child(7) { width: 14.5%; text-align: right; }
table.tbl-2 td:nth-child(n+2) { text-align: right; }

/* Table 3: 9 columns (PDB SASA & IHM Ablation) */
table.tbl-3 { font-size: 6.0pt; line-height: 1.18; }
table.tbl-3 th, table.tbl-3 td { padding: 2.0pt 2.4pt; }
table.tbl-3 th:nth-child(1) { width: 11.2%; }
table.tbl-3 th:nth-child(2) { width: 10.2%; }
table.tbl-3 th:nth-child(3) { width: 11.0%; }
table.tbl-3 th:nth-child(4) { width: 13.0%; }
table.tbl-3 th:nth-child(5) { width: 11.5%; text-align: right; }
table.tbl-3 th:nth-child(6) { width: 7.2%; text-align: right; }
table.tbl-3 th:nth-child(7) { width: 6.8%; text-align: right; }
table.tbl-3 th:nth-child(8) { width: 7.3%; text-align: right; }
table.tbl-3 th:nth-child(9) { width: 21.8%; }
table.tbl-3 td:nth-child(5),
table.tbl-3 td:nth-child(6),
table.tbl-3 td:nth-child(7),
table.tbl-3 td:nth-child(8) { text-align: right; white-space: nowrap; }

/* Table 4: 11 columns (RDKit Analogs + SMILES) */
table.tbl-4 { font-size: 5.65pt; line-height: 1.16; }
table.tbl-4 th, table.tbl-4 td { padding: 2.0pt 2.1pt; }
table.tbl-4 code { font-size: 4.9pt; padding: 0.2pt 0.6pt; white-space: normal; overflow-wrap: anywhere; }
table.tbl-4 td:nth-child(3) code { word-break: break-all; }
table.tbl-4 th:nth-child(1) { width: 10.2%; }
table.tbl-4 th:nth-child(2) { width: 13.8%; }
table.tbl-4 th:nth-child(3) { width: 22.5%; }
table.tbl-4 th:nth-child(4) { width: 5.4%; text-align: right; }
table.tbl-4 th:nth-child(5) { width: 4.4%; text-align: right; }
table.tbl-4 th:nth-child(6) { width: 5.6%; text-align: right; }
table.tbl-4 th:nth-child(7) { width: 5.7%; text-align: right; }
table.tbl-4 th:nth-child(8) { width: 4.6%; text-align: right; }
table.tbl-4 th:nth-child(9) { width: 4.6%; text-align: right; }
table.tbl-4 th:nth-child(10) { width: 5.2%; text-align: right; }
table.tbl-4 th:nth-child(11) { width: 18.0%; }
table.tbl-4 td:nth-child(n+4):nth-child(-n+10) { text-align: right; white-space: nowrap; }

figure.pub-fig {
  margin: 5.5pt 0 7.5pt 0;
  padding: 4.5pt 5.5pt;
  border: 0.6pt solid #e2e8f0;
  border-radius: 3pt;
  background: #ffffff;
  text-align: center;
  break-inside: avoid;
  page-break-inside: avoid;
}
figure.pub-fig img { max-width: 100%; height: auto; display: block; margin: 0 auto 3.5pt auto; }
figure.pub-fig figcaption { font-size: 7.05pt; line-height: 1.29; color: #334155; text-align: left; hyphens: none; }
"""


def find_chrome() -> str:
    for c in CHROME_CANDIDATES:
        if c and Path(c).exists():
            return str(c)
    raise FileNotFoundError("Google Chrome / Chromium not found.")


def main() -> None:
    md_text = MD_PATH.read_text(encoding="utf-8")
    body = markdown.markdown(md_text, extensions=["tables", "fenced_code", "sane_lists"])
    body = inject_figures(body)
    body = postprocess_html(body)
    TMP_HTML.write_text(
        f'<!DOCTYPE html><html lang="en"><head><meta charset="utf-8" />'
        f"<title>MYH7 Cardiac Myosin Modulators Preprint</title><style>{CSS}</style></head>"
        f"<body>{body}</body></html>",
        encoding="utf-8",
    )
    cmd = [
        find_chrome(), "--headless=new", "--disable-gpu", "--no-sandbox",
        "--no-pdf-header-footer", f"--print-to-pdf={PDF_PATH}", TMP_HTML.as_uri(),
    ]
    res = subprocess.run(cmd, capture_output=True, text=True)
    if res.returncode != 0 or not PDF_PATH.exists():
        print(res.stdout, res.stderr, file=sys.stderr)
        sys.exit(1)
    print(f"Compiled PDF: {PDF_PATH.name} ({PDF_PATH.stat().st_size // 1024} KB)")


if __name__ == "__main__":
    main()
