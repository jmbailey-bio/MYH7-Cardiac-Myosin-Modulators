# MYH7 Cardiac Myosin Modulators

Not yet passed internal AI review.

**Orthogonal Allosteric Pockets, Confounding-Controlled OpenFDA Pharmacovigilance, and Structure-Guided Analog Design for Human β-Cardiac Myosin (`MYH7`) Modulators**

- **Author:** Jacob M. Bailey (`Independent Researcher`) · ORCID: [0009-0000-6433-5772](https://orcid.org/0009-0000-6433-5772)
- **Date:** December 6, 2026
- **Preprint PDF:** [MYH7_Cardiac_Myosin_Modulators_Preprint.pdf](MYH7_Cardiac_Myosin_Modulators_Preprint.pdf) · **Markdown:** [MYH7_Cardiac_Myosin_Modulators_Preprint.md](MYH7_Cardiac_Myosin_Modulators_Preprint.md)
- **Zenodo DOI:** [10.5281/zenodo.24915020](https://doi.org/10.5281/zenodo.24915020)
- **License:** MIT ([LICENSE](LICENSE))

---

## Key Empirical Findings (Live Primary Public Data)

1. **Multi-Cohort Human LV Myocardium Transcriptomics & Specimen-Overlap Audit (`geo_myh7_hcm_analysis.py`):**
   - Audited four human LV myocardium NCBI GEO cohorts (`GSE36961`, `GSE249925`, Stanford University `GSE180313`, `GSE141910` HCM & DCM; `635` total specimen observations, `549` after removing `86` shared Mayo Clinic specimens between `GSE36961` and `GSE249925`; cross-platform `log2FC r = 0.908`, `p = 3.80e−10`).
   - Three-center institutional HCM RNA-seq meta-analysis (`N = 329`: `138` HCM vs. `191` controls; DerSimonian–Laird + `k = 3` Hartung–Knapp–Sidik–Jonkman [HKSJ] sensitivity) confirms a `MYH7`/`MYH6` shift (`+2.94`, DL `+1.76 to +4.12`, `I² = 85.4%`, `q = 4.78e−06`; HKSJ `+0.56 to +5.32`), `MYH6` collapse (`−2.55`, `I² = 89.9%`, HKSJ `−5.11 to +0.01`), universal `ATP2A2` (SERCA2a) suppression (`−1.09`, `q = 6.03e−31`, `I² = 0%`), myofibrotic `THBS4`/`POSTN`/`LTBP2` induction, and non-significant meta-analytic `ACE2` (`+0.92`, `q = 0.183`, `I² = 95.5%`).
   - Exact `NM_000257.4(MYH7)` ClinVar verification distinguishes 14 exact ClinVar alleles (including `L781P` `VCV000164336` `Uncertain significance` [VUS] and `F764L` `VCV000014109` literature DCM / ClinVar HCM) from literature-curated `P710R` (`Not_in_ClinVar`, PubMed-verified `PMID 34117120`, `PMID 42689701`).

2. **Confounding-Controlled OpenFDA FAERS (`MYQORZO` vs. `CAMZYOS`) & 2025–2026 FDA Label Audit (`faers_myh7_analysis.py`):**
   - Cross-checked full untruncated FDA labels for `CAMZYOS` (`effective_time = 20260930`), `MYQORZO` original approval (December 19, 2025; initial SPL `20251216`), and `MYQORZO` Supplement S-002 (November 13, 2026, adding `MAPLE-HCM` Section 6.1 hypertension `15%` vs. `3%` and `SBP ≥160 mmHg` `27%` vs. `14%`) against 100% of bounded Q3 2026 (`2004-01-01` to `2026-09-30`) OpenFDA FAERS reports (`N = 7,567` deduplicated union; `495` aficamten vs. `6,048` mavacamten; `Suspect` role terminology throughout).
   - **Aficamten (`MYQORZO`)** exhibits elevated pure `Blood pressure increased` (`OR = 3.02` to `5.80`) across EVERY geographic, reporter-country, and launch-year stratum: Global Any-Role (`OR = 4.68`, BH `q = 1.18e−09`), Drug-Entry Suspect HCM (`OR = 4.22`), Overlap-Window (`Mar 6–Sep 30, 2026`) Suspect (`495` vs. `1,891`; `OR = 5.80`), full YTD-2026 (`Jan 1–Sep 30, 2026`) Suspect (`495` vs. `2,236`; `OR = 4.77`), **`US_OCCURCOUNTRY_MAR_SEP_2026_SUSPECT` (`467` vs. `1,219`; `OR = 5.03`, `p = 6.96e−08`)**, **`US_REPORTER_COUNTRY_MAR_SEP_2026_SUSPECT` (`primarysourcecountry == "US"`, `485` vs. `1,687`; `OR = 5.79`, `p = 5.67e−10`)**, and **Launch-Year Matched (`2026` vs. `2022`, `495` vs. `390`; `OR = 3.02`, `p = 0.0023`)**.
   - **3-Category Country Breakdown & Field-Dependent Seriousness/Hospitalization Inversion:** In the Mar 6–Sep 30, 2026 Suspect overlap window, aficamten has `467` recorded US (`94.3%`), `10` known non-US (`2.0%`), and `18` unknown/missing `occurcountry` (`3.6%`), versus mavacamten `1,219` recorded US (`64.5%`), `204` known non-US (`10.8%`), and `468` unknown/missing (`24.7%`)—with **all `486` unknown-`occurcountry` reports carrying `primarysourcecountry == "US"`**. Missing `occurcountry` coding (`90.6%` serious and `58.1%` hospitalized among the `468` blank-`occurcountry` mavacamten reports) drives field-dependent inversion of `Hospitalization` (`OR = 1.64`, `p = 9.2e−04` under `occurcountry == "US"` vs. `93/485` vs. `429/1,687`, `OR = 0.70`, `p = 0.0046` under `primarysourcecountry == "US"`; global `OR = 1.05`, `p = 0.68`) and `Any serious` (`OR = 1.13` vs. `0.54`), whereas `Systolic dysf./HF`, `AF`, `Death`, and `Pure LVEF decreased` are null under both US definitions.
   - **Symmetric Tier-3 Cluster Dedup, Cluster-Union Sensitivity & Post-Dedup Multivariable Models (`N = 5,996` deduplicated mavacamten reports):** Pantoprazole's crude HF signal (`OR = 2.54`) attenuates toward null (`adjOR = 1.16 [0.80–1.67]`, `p = 0.45`; age/sex `adjOR = 1.03`), while collapsing confirmed cross-manufacturer duplicates sharply shrinks esomeprazole (`5/17` deduplicated reports; `adjOR = 3.38 [1.13–10.08]`, cluster-union `3.36`) and azole/macrolide counts (`7/38` deduplicated reports; non-significant `adjOR = 1.90 [0.79–4.54]`, `p = 0.15`), diltiazem/verapamil shifts from borderline (`42/305`, `adjOR = 1.44`, `p = 0.061`) to `p = 0.041` (`43/305`, `adjOR = 1.49`) under cluster-union endpoint reconciliation, and zero CYP DDI terms are significant for `PURE_LVEF_DECREASED` under either canonical-index or cluster-union rules.

3. **Static 160-Point Shrake–Rupley SASA & Multi-Chain IHM Ablation Anchored by WT Apo `8ACT` (`pdb_myh7_structure_sasa.py`):**
   - Analyzed a curated representative 11-structure 2023–2026 panel (`8ACT`, `8QYR`, `8QYU`, `9F6C`, `9GZ1`, `9YP9`, `37OA`, `37PY`, `37QC`, `31GY`, `31GZ`).
   - Confirmed **zero residue overlap (`Jaccard = 0.000`)** between aficamten (`6I6` in `9F6C`, `96.66%` buried, sole exit `C16`) and the converter/SH1 pocket shared by mavacamten (`XB2`, `84.0–89.3%` buried, `ΔSASA = 0.00 Å²` against IHM partner chains) and human primed omecamtiv mecarbil (`31GY 2OW`, `90.24%` buried, `Jaccard = 0.625` vs. `XB2`, static coordinate RMSDs `35–700 = 0.730 Å` and `710–778 = 0.564 Å` consistent with rigid-body converter rotation vs. `31GZ`, exported in `myh7_pdb_sasa_summary.csv` and `myh7_pdb_variants_distance.csv`).
   - Adding WT ligand-free human IHM `8ACT` is consistent with a mutation-associated static contact at residue `525` (`0.00 Å²` Blocked-Head burial in both WT `8ACT` and `9YP9` versus `+25.82 Å²` in `E525K` `37OA`, `10.14 Å` from `6I6` vs. `26.08 Å` in `8QYR` / `25.74 Å` in `9YP9` from `XB2`).

4. **Stereospecifically CCD-Verified RDKit Analog Optimization (`validate_myh7_analogs_rdkit.py`):**
   - Six oral candidates (`MYH7-OPT-1..6`, all `BasN = 0`, `PAINS = 0`, `Brenk = 0`, `Ro5 = 0`, `useChirality=True` exact-set CCD verified) scored with exact Wager CNS MPO (`4.34–5.50`, all remaining above Wager's `≥ 4.0` threshold), highlighted by `MYH7-OPT-5` (`QED = 0.854`, `cLogP = 1.69`, `TPSA = 101.0 Å²`, `MPO = 5.13`) and `MYH7-OPT-2` (`cLogP = 1.96`, `TPSA = 120.0 Å²`, `HBD = 1`, `MPO = 4.34`). All RDKit metrics are in-silico physicochemical estimates.

---

## Reproducibility

All analysis scripts, 15 tracked CSV datasets, and 300-DPI figures are publicly archived at `https://github.com/jmbailey-bio/MYH7-Cardiac-Myosin-Modulators` (Zenodo DOI: `10.5281/zenodo.24915020`).

```bash
python3 -m pip install numpy pandas scipy statsmodels matplotlib biopython rdkit requests markdown pillow pymupdf
python3 geo_myh7_hcm_analysis.py
python3 faers_myh7_analysis.py          # includes 17 hardened OpenFDA fetch_json unit tests
python3 pdb_myh7_structure_sasa.py
python3 validate_myh7_analogs_rdkit.py  # includes 7 stereospecific CCD & Wager MPO unit tests
python3 make_myh7_figures.py            # reads exclusively from tracked CSVs
python3 build_pdf.py                    # compiles preprint PDF via Chrome headless
```

## Repository Contents

| File | Description |
|---|---|
| `geo_myh7_hcm_analysis.py` | Open Targets, exact `NM_000257.4` ClinVar, ClinicalTrials.gov, and 4-cohort GEO HCM/DCM + HKSJ analysis |
| `faers_myh7_analysis.py` | Untruncated FDA label audit (incl. `MYQORZO` Supp S-002) + bounded Q3 2026 FAERS, dual-field US/Overlap/YTD-2026/Launch strata, symmetric dedup (index + cluster-union) & post-dedup multivariable models |
| `pdb_myh7_structure_sasa.py` | Static 160-point Shrake–Rupley SASA, multi-chain IHM/ELC ablation (incl. WT apo `8ACT`), pocket contacts, and variant distances across 11 PDBs |
| `validate_myh7_analogs_rdkit.py` | Stereospecific (`useChirality=True`) exact-set RCSB CCD verifier and RDKit/exact Wager MPO profiling of `MYH7-OPT-1..6` |
| `make_myh7_figures.py` | Generates 300-DPI Figures 1–4 (`rdCoordGen.AddCoords`) strictly from tracked CSVs |
| `build_pdf.py` | Compiles `MYH7_Cardiac_Myosin_Modulators_Preprint.md` to `MYH7_Cardiac_Myosin_Modulators_Preprint.pdf` |
| `*.csv` | 15 tracked empirical output tables powering all manuscript tables and figures |
| `figures/Figure1..4.png` | 300-DPI publication figures |
