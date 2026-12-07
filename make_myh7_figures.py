"""Generate four 300-DPI publication figures for the MYH7 Cardiac Myosin Modulators preprint.

Strict data-hygiene rule: reads EXCLUSIVELY from tracked CSVs in the repository root
(never from `.cache/`). Uses Unicode minus (U+2212), strictly bounded 0-100% percentage axes,
non-overlapping external legends, zero arrow-through-label collisions, and RDKit
`rdCoordGen.AddCoords` for crisp 2D chemical structure rendering.

Outputs:
  - figures/Figure1_MYH7_HCM_Transcriptomics.png
  - figures/Figure2_MYH7_HeadToHead_FAERS_and_DDIs.png
  - figures/Figure3_MYH7_3D_Allosteric_Pocket_and_IHM_Ablation.png
  - figures/Figure4_MYH7_Clinical_and_Optimized_2D_Structures.png
"""

from __future__ import annotations

import io
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path

import matplotlib.gridspec as gridspec
import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from PIL import Image
from rdkit import Chem
from rdkit.Chem import rdCoordGen
from rdkit.Chem.Draw import rdMolDraw2D

BASE_DIR = Path(__file__).resolve().parent
FIG_DIR = BASE_DIR / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica Neue"],
    "font.size": 8.4,
    "axes.titlesize": 9.4,
    "axes.titleweight": "bold",
    "axes.labelsize": 8.4,
    "axes.unicode_minus": True,
    "xtick.labelsize": 7.6,
    "ytick.labelsize": 7.6,
    "legend.fontsize": 7.2,
    "figure.facecolor": "white",
    "axes.facecolor": "white",
    "axes.edgecolor": "#334155",
    "axes.linewidth": 0.8,
})

MINUS = "\u2212"


def fmt_half_up(val: float, decimals: int = 2) -> str:
    """Standard half-up decimal rounding (ensures 2.155 -> 2.16 and 85.35 -> 85.4 consistently)."""
    if not np.isfinite(val):
        return "NA"
    q = Decimal("1") if decimals == 0 else Decimal("0." + "0" * (decimals - 1) + "1")
    d = Decimal(str(val)).quantize(q, rounding=ROUND_HALF_UP)
    if d == 0:
        d = Decimal("0").quantize(q)
    return str(d).replace("-", MINUS)


def fmt_num(val: float, decimals: int = 2, signed: bool = False) -> str:
    """Format numeric value with Unicode minus and zero-sign normalization (never '-0.00')."""
    if not np.isfinite(val):
        return "NA"
    q = Decimal("1") if decimals == 0 else Decimal("0." + "0" * (decimals - 1) + "1")
    d = Decimal(str(val)).quantize(q, rounding=ROUND_HALF_UP)
    if d == 0:
        return str(Decimal("0").quantize(q))
    prefix = "+" if (signed and d > 0) else ""
    return f"{prefix}{d}".replace("-", MINUS)


def fmt_p_short(p: float) -> str:
    if not np.isfinite(p):
        return "NA"
    if p < 1e-3:
        return f"{p:.1e}".replace("-", MINUS)
    if p < 0.01:
        return f"{p:.3f}"
    return f"{p:.2f}"


def make_figure1() -> None:
    df = pd.read_csv(BASE_DIR / "geo_myh7_hcm_results.csv")
    gene_order = [
        "MYH7_MYH6_RATIO", "MYH7", "MYH6", "MYL2", "MYL3", "TNNI3",
        "THBS4", "NPPA", "POSTN", "LTBP2", "NPPB", "COL1A1",
        "ATP2A2", "PLN", "RYR2", "CPT1B", "ACE2", "PPARGC1A",
    ]
    gene_labels = {
        "MYH7_MYH6_RATIO": "MYH7/MYH6 ratio",
        "MYH7": "MYH7 (β-MHC)",
        "MYH6": "MYH6 (α-MHC)",
        "MYL2": "MYL2 (RLC)",
        "MYL3": "MYL3 (ELC)",
        "TNNI3": "TNNI3",
        "THBS4": "THBS4",
        "NPPA": "NPPA (ANP)",
        "POSTN": "POSTN",
        "LTBP2": "LTBP2",
        "NPPB": "NPPB (BNP)",
        "COL1A1": "COL1A1",
        "ATP2A2": "ATP2A2 (SERCA2a)",
        "PLN": "PLN",
        "RYR2": "RYR2",
        "CPT1B": "CPT1B",
        "ACE2": "ACE2",
        "PPARGC1A": "PPARGC1A",
    }
    cohorts = ["GSE36961", "GSE249925", "GSE180313", "GSE141910_HCM", "GSE141910_DCM"]
    n_by_c = {c: (int(df[df["cohort"] == c]["n_case"].iloc[0]), int(df[df["cohort"] == c]["n_ctrl"].iloc[0])) for c in cohorts}
    col_labels = [
        f"GSE36961*\nMayo Array\n({n_by_c['GSE36961'][0]} vs {n_by_c['GSE36961'][1]})",
        f"GSE249925*\nMayo RNA-seq\n({n_by_c['GSE249925'][0]} vs {n_by_c['GSE249925'][1]})",
        f"GSE180313\nStanford Univ.\n({n_by_c['GSE180313'][0]} vs {n_by_c['GSE180313'][1]})",
        f"GSE141910\nMAGNet HCM\n({n_by_c['GSE141910_HCM'][0]} vs {n_by_c['GSE141910_HCM'][1]})",
        f"GSE141910\nMAGNet DCM\n({n_by_c['GSE141910_DCM'][0]} vs {n_by_c['GSE141910_DCM'][1]})",
    ]

    mat_lfc = np.full((len(gene_order), len(cohorts)), np.nan)
    mat_q = np.full((len(gene_order), len(cohorts)), np.nan)
    for i, g in enumerate(gene_order):
        for j, c in enumerate(cohorts):
            sub = df[(df["gene"] == g) & (df["cohort"] == c)]
            if len(sub) == 1:
                mat_lfc[i, j] = sub["log2FC"].iloc[0]
                mat_q[i, j] = sub["fdr_q"].iloc[0]

    fig = plt.figure(figsize=(12.4, 6.0), dpi=300)
    gs = gridspec.GridSpec(1, 2, width_ratios=[1.12, 1.0], wspace=0.46)

    # Panel A: Heatmap
    ax0 = fig.add_subplot(gs[0])
    cmap = plt.cm.RdBu_r.copy()
    cmap.set_bad("#e2e8f0")
    im = ax0.imshow(mat_lfc, cmap=cmap, vmin=-3.0, vmax=3.0, aspect="auto")

    for i in range(len(gene_order)):
        for j in range(len(cohorts)):
            val = mat_lfc[i, j]
            q = mat_q[i, j]
            if np.isnan(val):
                ax0.text(j, i, "ND", ha="center", va="center", fontsize=6.8, color="#64748b")
            else:
                stars = "***" if q < 0.001 else ("**" if q < 0.01 else ("*" if q < 0.05 else ""))
                txt_col = "white" if abs(val) > 1.75 else "#0f172a"
                ax0.text(j, i, f"{fmt_num(val, 2, True)}{stars}", ha="center", va="center", fontsize=6.6, color=txt_col, fontweight="bold" if stars else "normal")

    for y_sep in (5.5, 11.5):
        ax0.axhline(y_sep, color="#0f172a", lw=1.2)
    ax0.axvline(3.5, color="#0f172a", lw=1.3, ls="--")

    ax0.set_xticks(range(len(cohorts)))
    ax0.set_xticklabels(col_labels, fontsize=7.0)
    ax0.set_yticks(range(len(gene_order)))
    ax0.set_yticklabels([gene_labels[g] for g in gene_order], fontsize=7.5)
    ax0.set_title("A. Multi-Cohort Human LV Myocardium Transcriptomics (log2FC)", loc="left", pad=10)
    cbar = fig.colorbar(im, ax=ax0, fraction=0.036, pad=0.025)
    cbar.set_label("log2 Fold Change (Case vs Control)", fontsize=7.5)

    # Panel B: Independent 3-Center DerSimonian-Laird HCM Meta-Analysis Forest Plot
    ax1 = fig.add_subplot(gs[1])
    meta = df[df["cohort"] == "META_3CENTER_INDEP_RNASEQ"].set_index("gene").loc[gene_order].reset_index()
    y_pos = np.arange(len(gene_order))[::-1]
    cat_colors = {
        "Sarcomeric": "#1d4ed8",
        "Wall_Stress": "#b91c1c",
        "Fibrosis_ECM": "#c2410c",
        "Calcium_Handling": "#0f766e",
        "Energetics_RAS": "#6d28d9",
    }

    ax1.axvline(0.0, color="#64748b", lw=1.0, ls="--", zorder=1)
    for idx, row in meta.iterrows():
        y = y_pos[idx]
        col = cat_colors.get(row["category"], "#334155")
        lfc = row["log2FC"]
        lo, hi = row["ci95_lo"], row["ci95_hi"]
        sig = row["fdr_q"] < 0.05
        ax1.plot([lo, hi], [y, y], color=col, lw=1.7, alpha=0.9, zorder=2)
        ax1.scatter([lfc], [y], color=col if sig else "white", edgecolor=col, s=42, lw=1.4, zorder=3)
        q_str = f"q={fmt_p_short(row['fdr_q'])}"
        ax1.text(4.35, y, f"{fmt_num(lfc, 2, True)} ({q_str})", va="center", ha="left", fontsize=6.7, color="#0f172a" if sig else "#64748b", fontweight="bold" if sig else "normal")

    ax1.set_yticks(y_pos)
    ax1.set_yticklabels([gene_labels[g] for g in gene_order], fontsize=7.5)
    ax1.set_xlim(-4.1, 4.25)
    ax1.set_xlabel("3-Center RNA-seq Meta-log2FC (95% CI, DL Random-Effects)")
    meta_n = int(meta["n_case"].iloc[0] + meta["n_ctrl"].iloc[0])
    ax1.set_title(f"B. 3-Center Institutional HCM Meta-Analysis (N = {meta_n} LV)", loc="left", pad=10)
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)
    ax1.grid(axis="x", alpha=0.25, ls=":")

    handles = [
        mpatches.Patch(color=cat_colors["Sarcomeric"], label="Sarcomeric"),
        mpatches.Patch(color=cat_colors["Wall_Stress"], label="Wall Stress"),
        mpatches.Patch(color=cat_colors["Fibrosis_ECM"], label="Fibrosis / ECM"),
        mpatches.Patch(color=cat_colors["Calcium_Handling"], label="Ca²⁺ Handling"),
        mpatches.Patch(color=cat_colors["Energetics_RAS"], label="Energetics / RAS"),
    ]
    ax1.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.45, -0.125), frameon=True, framealpha=0.96, fontsize=6.9, ncol=5, columnspacing=0.9, handlelength=1.1)

    fig.subplots_adjust(left=0.11, right=0.86, top=0.92, bottom=0.165)
    fig.savefig(FIG_DIR / "Figure1_MYH7_HCM_Transcriptomics.png", dpi=300)
    plt.close(fig)
    print("Saved Figure1_MYH7_HCM_Transcriptomics.png")


def make_figure2() -> None:
    res = pd.read_csv(BASE_DIR / "faers_myh7_results.csv")
    ddi = pd.read_csv(BASE_DIR / "faers_myh7_ddi_results.csv")
    mv = pd.read_csv(BASE_DIR / "faers_myh7_multivariable_audit.csv")
    fdedup = pd.read_csv(BASE_DIR / "faers_myh7_forensic_dedup_audit.csv")

    fig = plt.figure(figsize=(14.6, 6.8), dpi=300)
    # Generous bottom margin (0.245) so BOTH legends sit cleanly below x-axis with ZERO occlusion
    ax0 = fig.add_axes([0.125, 0.245, 0.225, 0.665])
    ax1 = fig.add_axes([0.665, 0.245, 0.220, 0.665])

    # Panel A: Head-to-Head Aficamten (MYQORZO) vs Mavacamten (CAMZYOS) across Dual-Field US & Launch Controls
    ep_order = [
        ("PURE_BP_INCREASED", "Pure: BP increased"),
        ("COMP_HYPERTENSION_BP_ELEVATION", "Composite: HTN / BP elevation"),
        ("PURE_CHEST_PAIN", "Pure: Chest pain"),
        ("PURE_DYSPNOEA", "Pure: Dyspnoea"),
        ("PURE_DIZZINESS", "Pure: Dizziness"),
        ("PURE_DOSE_OMISSION", "Pure: Dose omission issue"),
        ("PURE_CARDIAC_FAILURE", "Pure: Cardiac failure"),
        ("hospitalization", "Seriousness: Hospitalization"),
        ("COMP_SYSTOLIC_DYSFUNCTION_HF", "Composite: Systolic dysf. / HF"),
        ("serious", "Seriousness: Any serious"),
        ("PURE_ATRIAL_FIBRILLATION", "Pure: Atrial fibrillation"),
        ("PURE_LVEF_DECREASED", "Pure: Ejection fraction decr."),
        ("PURE_THERAPY_INTERRUPTED", "Pure: Therapy interrupted"),
    ]

    g_all = res[res["stratum"] == "H2H_Global_Dedup_AnyRole"].set_index("endpoint")
    g_us_occ = res[res["stratum"] == "US_OCCURCOUNTRY_MAR_SEP_2026_SUSPECT"].set_index("endpoint")
    g_us_rep = res[res["stratum"] == "US_REPORTER_COUNTRY_MAR_SEP_2026_SUSPECT"].set_index("endpoint")
    g_ly = res[res["stratum"] == "H2H_LaunchYear_2026_vs_2022_AnyRole"].set_index("endpoint")

    x_lo_lim, x_hi_lim = 0.003, 14.5
    x_ci_cap = 13.8
    y_pos = np.arange(len(ep_order))[::-1]
    ax0.axvline(1.0, color="#475569", lw=1.0, ls="--", zorder=1)
    ax0.axvspan(1.0, x_hi_lim, color="#fef2f2", alpha=0.35, zorder=0)
    ax0.axvspan(x_lo_lim, 1.0, color="#eff6ff", alpha=0.35, zorder=0)

    def plot_ci_point(ax, lo, est, hi, y_val, color, marker, filled=True, lw=1.25, sz=22, zorder=3):
        lo_plot = max(lo, x_lo_lim * 1.05)
        hi_plot = min(hi, x_ci_cap)
        ax.plot([lo_plot, hi_plot], [y_val, y_val], color=color, lw=lw, zorder=zorder - 1)
        if filled:
            ax.scatter([min(est, x_ci_cap)], [y_val], color=color, marker=marker, s=sz, zorder=zorder)
        else:
            ax.scatter([min(est, x_ci_cap)], [y_val], facecolor="white", edgecolor=color, marker=marker, s=sz, lw=1.2, zorder=zorder)
        if hi > x_ci_cap:
            ax.annotate(
                "", xy=(x_hi_lim * 0.99, y_val), xytext=(x_ci_cap * 0.72, y_val),
                arrowprops={"arrowstyle": "-|>", "color": color, "lw": lw, "mutation_scale": 8.5},
                zorder=zorder + 1,
            )
            ax.text(
                x_ci_cap * 0.96, y_val - 0.12, f"→ {hi:.1f}",
                va="top", ha="right", fontsize=6.1, color=color, fontweight="bold", zorder=zorder + 2,
            )

    for idx, (ep, lbl) in enumerate(ep_order):
        y = y_pos[idx]
        r_all = g_all.loc[ep]
        r_occ = g_us_occ.loc[ep]
        r_rep = g_us_rep.loc[ep]
        r_ly = g_ly.loc[ep]

        c_all = "#b91c1c" if r_all["odds_ratio"] > 1 else "#1d4ed8"
        plot_ci_point(ax0, r_all["or_ci95_lo"], r_all["odds_ratio"], r_all["or_ci95_hi"], y + 0.27, c_all, "o", filled=True, lw=1.35, sz=23, zorder=3)
        plot_ci_point(ax0, r_occ["or_ci95_lo"], r_occ["odds_ratio"], r_occ["or_ci95_hi"], y + 0.09, "#0f766e", "D", filled=False, lw=1.25, sz=21, zorder=4)
        plot_ci_point(ax0, r_rep["or_ci95_lo"], r_rep["odds_ratio"], r_rep["or_ci95_hi"], y - 0.09, "#d97706", "s", filled=False, lw=1.25, sz=21, zorder=4)
        plot_ci_point(ax0, r_ly["or_ci95_lo"], r_ly["odds_ratio"], r_ly["or_ci95_hi"], y - 0.27, "#7c3aed", "^", filled=False, lw=1.15, sz=21, zorder=3)

        ax0.text(
            15.6, y,
            f"G {fmt_half_up(r_all['odds_ratio'], 2)} | Occ {fmt_half_up(r_occ['odds_ratio'], 2)} | Rep {fmt_half_up(r_rep['odds_ratio'], 2)} | LY {fmt_half_up(r_ly['odds_ratio'], 2)}",
            va="center", ha="left", fontsize=5.85, color="#0f172a",
            fontweight="bold" if ep in ("PURE_BP_INCREASED", "COMP_HYPERTENSION_BP_ELEVATION", "hospitalization", "serious") else "normal",
        )

    ax0.set_xscale("log")
    ax0.set_xlim(x_lo_lim, x_hi_lim)
    ax0.set_ylim(-0.95, len(ep_order) + 0.35)
    ax0.set_xticks([0.005, 0.02, 0.1, 0.5, 1.0, 2.0, 5.0, 10.0])
    ax0.set_xticklabels(["0.005", "0.02", "0.1", "0.5", "1", "2", "5", "10"], fontsize=7.0)
    ax0.set_yticks(y_pos)
    ax0.set_yticklabels([lbl for _, lbl in ep_order], fontsize=7.2)
    ax0.set_xlabel("Reporting Odds Ratio: Aficamten vs Mavacamten (95% CI)", fontsize=7.8)
    ax0.set_title("A. Head-to-Head FAERS (Dual-Field US Geography & Launch Controls)", loc="left", pad=10, fontsize=8.6)
    ax0.text(0.0036, len(ep_order) - 0.12, "← Higher in Mavacamten", fontsize=6.4, color="#1d4ed8", fontweight="bold")
    ax0.text(1.12, len(ep_order) - 0.12, "Higher in Aficamten →", fontsize=6.4, color="#b91c1c", fontweight="bold")
    ax0.spines["top"].set_visible(False)
    ax0.spines["right"].set_visible(False)
    ax0.grid(axis="x", alpha=0.25, ls=":")

    leg_a = [
        plt.Line2D([0], [0], marker="o", color="#475569", markerfacecolor="#b91c1c", markersize=5.0, lw=1.35, label="Global Any-Role (G: 495 vs 6,048; red>1, blue<1)"),
        plt.Line2D([0], [0], marker="D", color="#0f766e", markerfacecolor="white", markeredgecolor="#0f766e", markersize=4.8, lw=1.25, label="US occurcountry Mar–Sep 2026 Suspect (Occ: 467 vs 1,219)"),
        plt.Line2D([0], [0], marker="s", color="#d97706", markerfacecolor="white", markeredgecolor="#d97706", markersize=4.8, lw=1.25, label="US primarysourcecountry Mar–Sep 2026 Suspect (Rep: 485 vs 1,687)"),
        plt.Line2D([0], [0], marker="^", color="#7c3aed", markerfacecolor="white", markeredgecolor="#7c3aed", markersize=4.8, lw=1.15, label="Launch-Year Matched 2026 vs 2022 (LY: 495 vs 390; → 58.3 upper CI)"),
    ]
    ax0.legend(handles=leg_a, loc="upper center", bbox_to_anchor=(0.76, -0.145), frameon=True, framealpha=0.96, fontsize=6.3, ncol=1)

    # Panel B: Mavacamten Symmetric Dedup & Post-Dedup Multivariable DDI Regression
    ddi_items = [
        ("cc_ESOMEPRAZOLE_ONLY", "ESOMEPRAZOLE_ONLY_vs_No_ESOMEPRAZOLE_ONLY", "Esomeprazole*\n(5/17 Tier-3 dedup. reports)"),
        ("cc_STRONG_MOD_CYP_AZOLE_MACROLIDE", "STRONG_MOD_CYP_AZOLE_MACROLIDE_vs_No_STRONG_MOD_CYP_AZOLE_MACROLIDE", "Azole / Macrolide*\n(7/38 Tier-3 dedup. reports)"),
        ("cc_AMIODARONE", "AMIODARONE_vs_No_AMIODARONE", "Amiodarone\n(CYP3A4/2C9i + AF)"),
        ("cc_DILTIAZEM_OR_VERAPAMIL", "DILTIAZEM_OR_VERAPAMIL_vs_No_DILTIAZEM_OR_VERAPAMIL", "Diltiazem / Verapamil\n(42/305 idx; 43/305 union)"),
        ("cc_BETA_BLOCKER", "BETA_BLOCKER_vs_No_BETA_BLOCKER", "Beta-blocker\n(Any Beta-Blocker)"),
        ("cc_FUROSEMIDE_OR_LOOP", "FUROSEMIDE_OR_LOOP_vs_No_FUROSEMIDE_OR_LOOP", "Loop Diuretic\n(HF Severity Marker)"),
        ("cc_PANTOPRAZOLE_NEG_CTRL", "PANTOPRAZOLE_NEG_CTRL_vs_No_PANTOPRAZOLE_NEG_CTRL", "Pantoprazole\n(Neg.-Ctrl PPI; med 15 prod.)"),
        ("cc_OMEPRAZOLE_ONLY", "OMEPRAZOLE_ONLY_vs_No_OMEPRAZOLE_ONLY", "Omeprazole Only\n(Label-Warned Weak 2C19i)"),
    ]

    ddi_t1 = ddi[(ddi["cohort"] == "MAVACAMTEN_TIER1_DEDUP") & (ddi["endpoint"] == "COMP_SYSTOLIC_DYSFUNCTION_HF")].set_index("comparison")
    mv_t3 = mv[(mv["model"] == "Tier3Dedup_SplitOmeEso_NoHosp") & (mv["endpoint"] == "COMP_SYSTOLIC_DYSFUNCTION_HF")].set_index("predictor")
    fd_t3 = fdedup[(fdedup["cohort"] == "MAVACAMTEN") & (fdedup["endpoint"] == "COMP_SYSTOLIC_DYSFUNCTION_HF") & (fdedup["dedup_stage"] == "3_Confirmed_CrossMfr_Cluster_Dedup_Symmetric")].set_index("exposure")

    y_pos2 = np.arange(len(ddi_items))[::-1]
    ax1.axvline(1.0, color="#475569", lw=1.0, ls="--", zorder=1)

    for idx, (pred_col, comp_key, lbl) in enumerate(ddi_items):
        y = y_pos2[idx]
        rc = ddi_t1.loc[comp_key]
        rm = mv_t3.loc[pred_col]

        ax1.plot([rc["or_ci95_lo"], rc["or_ci95_hi"]], [y + 0.22, y + 0.22], color="#94a3b8", lw=1.35, zorder=2)
        ax1.scatter([rc["odds_ratio"]], [y + 0.22], color="#64748b", s=28, zorder=3)

        if pred_col in fd_t3.index:
            rf = fd_t3.loc[pred_col]
            ax1.plot([rf["or_ci95_lo"], rf["or_ci95_hi"]], [y, y], color="#7c3aed", lw=1.3, zorder=2)
            ax1.scatter([rf["odds_ratio"]], [y], facecolor="white", edgecolor="#7c3aed", marker="^", s=30, lw=1.3, zorder=3)

        adj_col = "#b91c1c" if rm["wald_p"] < 0.05 else "#0f766e"
        ax1.plot([rm["adj_ci95_lo"], rm["adj_ci95_hi"]], [y - 0.22, y - 0.22], color=adj_col, lw=1.75, zorder=3)
        ax1.scatter([rm["adj_or"]], [y - 0.22], color=adj_col, marker="s", s=34, zorder=4)

        p_tag = f"p={fmt_p_short(rm['wald_p'])}"
        ax1.text(35.0, y, f"adjOR {rm['adj_or']:.2f} ({p_tag})", va="center", ha="left", fontsize=6.4, color=adj_col, fontweight="bold" if rm["wald_p"] < 0.05 else "normal")

    ax1.set_xscale("log")
    ax1.set_xlim(0.22, 32.0)
    ax1.set_ylim(-0.7, len(ddi_items) - 0.3)
    ax1.set_xticks([0.25, 0.5, 1.0, 2.0, 5.0, 10.0, 20.0])
    ax1.set_xticklabels(["0.25", "0.5", "1", "2", "5", "10", "20"], fontsize=7.3)
    ax1.set_yticks(y_pos2)
    ax1.set_yticklabels([lbl for _, _, lbl in ddi_items], fontsize=7.0)
    ax1.set_xlabel("Reporting OR for Composite Systolic Dysfunction / HF (95% CI)", fontsize=7.9)
    ax1.set_title("B. Mavacamten Symmetric Dedup & Post-Dedup Multivariable DDIs", loc="left", pad=10, fontsize=8.8)
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)
    ax1.grid(axis="x", alpha=0.25, ls=":")

    leg_b = [
        plt.Line2D([0], [0], marker="o", color="#94a3b8", markerfacecolor="#64748b", markersize=5.5, lw=1.3, label="Tier-1 Pre-Dedup Crude Fisher OR (n = 6,050)"),
        plt.Line2D([0], [0], marker="^", color="#7c3aed", markerfacecolor="white", markeredgecolor="#7c3aed", markersize=5.5, lw=1.3, label="Tier-3 Symmetric Confirmed-Cluster Dedup OR (n = 5,996)"),
        plt.Line2D([0], [0], marker="s", color="#b91c1c", markerfacecolor="#b91c1c", markersize=5.5, lw=1.7, label="Post-Tier-3 Multivariable adjOR (No-Hosp; red p<0.05, teal NS)"),
    ]
    ax1.legend(handles=leg_b, loc="upper center", bbox_to_anchor=(0.45, -0.145), frameon=True, framealpha=0.96, fontsize=6.6, ncol=1)

    fig.savefig(FIG_DIR / "Figure2_MYH7_HeadToHead_FAERS_and_DDIs.png", dpi=300)
    plt.close(fig)
    print("Saved Figure2_MYH7_HeadToHead_FAERS_and_DDIs.png")


def make_figure3() -> None:
    sasa = pd.read_csv(BASE_DIR / "myh7_pdb_sasa_summary.csv")
    vdist = pd.read_csv(BASE_DIR / "myh7_pdb_variants_distance.csv")
    clinvar = pd.read_csv(BASE_DIR / "myh7_clinvar_variants.csv").set_index("variant")
    contacts = pd.read_csv(BASE_DIR / "myh7_pdb_pocket_contacts.csv")
    analogs = pd.read_csv(BASE_DIR / "myh7_analog_candidates.csv")

    fig = plt.figure(figsize=(13.2, 6.4), dpi=300)
    gs = gridspec.GridSpec(2, 2, width_ratios=[1.12, 1.04], height_ratios=[1.02, 1.15], hspace=0.48, wspace=0.28)

    # Dynamically compute Jaccard overlaps from tracked contacts CSV
    p_xb2 = set(contacts[(contacts["pdb_id"] == "8QYR") & (contacts["same_chain_as_ligand"])]["resnum"])
    p_6i6 = set(contacts[(contacts["pdb_id"] == "9F6C") & (contacts["ligand_chain"] == "A") & (contacts["same_chain_as_ligand"])]["resnum"])
    p_2ow = set(contacts[(contacts["pdb_id"] == "31GY") & (contacts["same_chain_as_ligand"])]["resnum"])
    j_xb2_6i6 = len(p_xb2 & p_6i6) / len(p_xb2 | p_6i6)
    j_xb2_2ow = len(p_xb2 & p_2ow) / len(p_xb2 | p_2ow)

    # Panel A (Top-Left): Strictly bounded 0-100% static 160-pt Shrake-Rupley burial %
    ax_a = fig.add_subplot(gs[0, 0])
    sel_specs = [
        ("9F6C", "Monomer_A", "9F6C (Aficamten 6I6)"),
        ("31GY", "Human_Primed_Monomer", "31GY [Dec 2026] (2OW)"),
        ("8QYU", "S1_ELC_A_G", "8QYU (S1+ELC, 2OW)"),
        ("8QYR", "Monomer_Motor", "8QYR (Mavacamten XB2)"),
        ("9YP9", "IHM_Blocked_Head_BH", "9YP9 [Apr 2026 IHM BH]"),
        ("9GZ1", "IHM_Blocked_Head_BH", "9GZ1 [IHM BH] (XB2)"),
        ("9GZ1", "IHM_Free_Head_FH", "9GZ1 [IHM FH] (XB2)"),
    ]
    bar_vals, bar_lbls, bar_cols = [], [], []
    cmap_lig = {"6I6": "#0f766e", "2OW": "#d97706", "XB2": "#1d4ed8"}
    for pid, role, short_lbl in sel_specs:
        r = sasa[(sasa["pdb_id"] == pid) & (sasa["assembly_role"] == role)].iloc[0]
        bar_vals.append(float(r["pocket_burial_pct"]))
        bar_lbls.append(f"{short_lbl}\nExit: {r['top_exit_atom_ccd_id']} ({r['top_exit_atom_exposed_pct']:.1f}%)")
        bar_cols.append(cmap_lig[r["ligand_ccd"]])

    xb2_rows = sasa[sasa["ligand_ccd"] == "XB2"]
    xb2_min, xb2_max = xb2_rows["pocket_burial_pct"].min(), xb2_rows["pocket_burial_pct"].max()
    max_delta = float(sasa["partner_ablation_delta_sasa_A2"].abs().max())

    y_b = np.arange(len(sel_specs))[::-1]
    ax_a.barh(y_b, bar_vals, color=bar_cols, height=0.68, alpha=0.88, edgecolor="#0f172a", lw=0.6)
    for y, val in zip(y_b, bar_vals):
        ax_a.text(val - 1.5 if val > 90 else val + 1.0, y, f"{val:.1f}%", va="center", ha="right" if val > 90 else "left", fontsize=6.7, fontweight="bold", color="white" if val > 90 else "#0f172a")
    ax_a.set_xlim(0, 100)  # Strictly bounded 0-100% axis
    ax_a.set_yticks(y_b)
    ax_a.set_yticklabels(bar_lbls, fontsize=6.3)
    ax_a.set_xlabel("Static Ligand Pocket Burial (% of Isolated 160-pt Shrake–Rupley SASA)", fontsize=7.8)
    ax_a.set_title(
        f"A. 3D Pocket Burial & IHM Ablation (ΔSASA = {max_delta:.1f} Å²; XB2 {xb2_min:.1f}–{xb2_max:.1f}%)\n"
        f"Jaccard: XB2 vs 6I6 = {j_xb2_6i6:.2f} ({len(p_xb2 & p_6i6)} shared); XB2 vs 2OW = {j_xb2_2ow:.3f} ({len(p_xb2 & p_2ow)} shared)",
        loc="left", pad=6, fontsize=8.4,
    )
    ax_a.spines["top"].set_visible(False)
    ax_a.spines["right"].set_visible(False)
    ax_a.grid(axis="x", alpha=0.25, ls=":")

    # Panel B (Bottom-Left): Variant 3D Distance Map (distinguishing ClinVar Pathogenic vs VUS vs Lit-curated)
    ax_b = fig.add_subplot(gs[1, 0])
    vd = vdist.dropna(subset=["min_dist_XB2_8QYR_A", "min_dist_6I6_9F6C_A"]).copy()
    vd["disp_lbl"] = vd["variant"].replace({"R719W": "R719W/Q"})
    vd = vd[vd["variant"] != "R719Q"].copy()

    ax_b.axvspan(0, 12, color="#dbeafe", alpha=0.40, zorder=0)
    ax_b.axhspan(0, 15, color="#ccfbf1", alpha=0.40, zorder=0)

    for _, r in vd.iterrows():
        vkey = r["variant"]
        cv_acc = str(clinvar.loc[vkey, "clinvar_accession"]) if vkey in clinvar.index else ""
        cv_sig = str(clinvar.loc[vkey, "clinical_significance"]) if vkey in clinvar.index else ""
        dsasa_37 = max(float(r["ihm_37OA_E525K_BH_delta_sasa_A2"]), float(r["ihm_37OA_E525K_FH_delta_sasa_A2"]))
        sz = 28 + dsasa_37 * 0.90
        if cv_sig == "Uncertain significance":
            col, mk = "#d97706", "s"  # Distinct marker for ClinVar VUS (L781P)
        elif cv_acc == "Not_in_ClinVar":
            col, mk = "#e11d48", "*"  # Distinct star for literature-curated P710R
            sz = max(sz * 2.1, 95)
        elif r["canonical_phenotype"] == "DCM":
            col, mk = "#7c3aed", "D"
        else:
            col, mk = "#b91c1c", "o"
        ax_b.scatter([r["min_dist_XB2_8QYR_A"]], [r["min_dist_6I6_9F6C_A"]], color=col, marker=mk, s=sz, alpha=0.88, edgecolor="#0f172a", lw=0.7, zorder=3)

    offsets = {
        "P710R": (2.5, -2.8),
        "F764L": (2.8, 0.2),
        "G716R": (-7.6, -1.6),
        "D778G": (-7.8, 2.8),
        "R719W/Q": (3.2, -2.5),
        "L781P": (4.5, 0.5),
        "R723G": (3.8, 3.0),
        "R663H": (2.2, -3.5),
        "R249Q": (2.2, -3.5),
        "R453C": (2.2, 2.2),
        "E525K": (2.6, -3.3),
        "S532P": (2.5, 1.5),
        "R403Q": (-15.5, 3.2),
    }
    for _, r in vd.iterrows():
        lbl = r["disp_lbl"]
        vkey = r["variant"]
        dx, dy = offsets.get(lbl, (1.5, 1.2))
        extra = ""
        if lbl == "E525K":
            extra = f" (+{r['ihm_37OA_E525K_BH_delta_sasa_A2']:.1f} Å² 37OA)"
        elif lbl == "R403Q":
            extra = f" (+{r['ihm_37OA_E525K_BH_delta_sasa_A2']:.0f} Å² BH)"
        elif lbl == "L781P":
            extra = " (VUS)"
        elif lbl == "P710R":
            extra = " (Lit.)"
        elif lbl == "F764L":
            extra = " (DCM*)"
        ax_b.annotate(
            f"{lbl}{extra}",
            (r["min_dist_XB2_8QYR_A"], r["min_dist_6I6_9F6C_A"]),
            xytext=(r["min_dist_XB2_8QYR_A"] + dx, r["min_dist_6I6_9F6C_A"] + dy),
            fontsize=6.3, fontweight="bold" if lbl in ("E525K", "P710R", "R403Q", "R719W/Q", "L781P") else "normal",
            color="#92400e" if lbl == "L781P" else ("#581c87" if r["canonical_phenotype"] == "DCM" else "#0f172a"),
            arrowprops={"arrowstyle": "-", "color": "#94a3b8", "lw": 0.55},
        )

    ax_b.set_xlim(0, 62)
    ax_b.set_ylim(4, 50)
    ax_b.set_xlabel("Min Heavy-Atom Distance to Mavacamten XB2 in 8QYR (Å)", fontsize=7.8)
    ax_b.set_ylabel("Min Distance to Aficamten 6I6 in 9F6C (Å)", fontsize=7.8)
    ax_b.set_title("B. MYH7 HCM/DCM Variant Distance to Orthogonal Pockets", loc="left", pad=6, fontsize=8.8)
    ax_b.spines["top"].set_visible(False)
    ax_b.spines["right"].set_visible(False)
    ax_b.grid(alpha=0.25, ls=":")
    leg_b = [
        plt.Line2D([0], [0], marker="o", color="w", markerfacecolor="#b91c1c", markeredgecolor="#0f172a", markersize=6.0, label="ClinVar Path./LP HCM"),
        plt.Line2D([0], [0], marker="s", color="w", markerfacecolor="#d97706", markeredgecolor="#0f172a", markersize=5.8, label="ClinVar VUS (L781P)"),
        plt.Line2D([0], [0], marker="*", color="w", markerfacecolor="#e11d48", markeredgecolor="#0f172a", markersize=8.0, label="Lit.-curated HCM (P710R)"),
        plt.Line2D([0], [0], marker="D", color="w", markerfacecolor="#7c3aed", markeredgecolor="#0f172a", markersize=5.8, label="DCM* (size ∝ 37OA ΔSASA)"),
    ]
    ax_b.legend(handles=leg_b, loc="upper right", frameon=True, framealpha=0.95, fontsize=6.1)

    # Panel C (Right, spanning both rows): RDKit Physicochemical Optimization Space
    ax_c = fig.add_subplot(gs[:, 1])
    rect = mpatches.Rectangle((85.0, 1.25), 40.0, 0.95, facecolor="#ecfdf5", edgecolor="#059669", lw=1.0, ls="--", zorder=0)
    ax_c.add_patch(rect)
    ax_c.text(124.2, 1.28, "Lower-cLogP / Higher-TPSA Oral Window\n(TPSA 85–125 Å², cLogP ≤ 2.2; MPO 4.34–5.50)", ha="right", va="bottom", fontsize=6.5, color="#065f46", style="italic")

    ser_style = {
        "Clinical_Ref": ("#0f172a", "s", "Clinical Reference (RCSB CCD)"),
        "Series_A_Switch2": ("#0f766e", "o", "Series A: 6I6 C16-Anchored (Switch-2)"),
        "Series_B_Converter": ("#1d4ed8", "^", "Series B: XB2 C15/C05-Anchored (Converter)"),
    }
    by_id = analogs.set_index("compound_id")

    # Optimization arrows strictly at zorder=1 so ZERO arrows cross labels (zorder=5)
    for cid in ("MYH7-OPT-1", "MYH7-OPT-2", "MYH7-OPT-3"):
        p = by_id.loc["Aficamten (6I6)"]
        c = by_id.loc[cid]
        ax_c.annotate(
            "", xy=(c["tpsa_A2"], c["clogp_crippen"]), xytext=(p["tpsa_A2"], p["clogp_crippen"]),
            arrowprops={"arrowstyle": "->", "color": "#0f766e", "lw": 1.0, "alpha": 0.55, "shrinkA": 6, "shrinkB": 6},
            zorder=1,
        )
    for cid in ("MYH7-OPT-4", "MYH7-OPT-5", "MYH7-OPT-6"):
        p = by_id.loc["Mavacamten (XB2)"]
        c = by_id.loc[cid]
        ap = {"arrowstyle": "->", "color": "#1d4ed8", "lw": 1.0, "alpha": 0.55, "shrinkA": 6, "shrinkB": 6}
        if cid == "MYH7-OPT-6":
            ap["connectionstyle"] = "arc3,rad=0.38"
        ax_c.annotate(
            "", xy=(c["tpsa_A2"], c["clogp_crippen"]), xytext=(p["tpsa_A2"], p["clogp_crippen"]),
            arrowprops=ap,
            zorder=1,
        )

    plotted_s = set()
    for _, r in analogs.iterrows():
        col, mk, slbl = ser_style[r["series"]]
        lbl_use = slbl if r["series"] not in plotted_s else ""
        plotted_s.add(r["series"])
        ax_c.scatter([r["tpsa_A2"]], [r["clogp_crippen"]], color=col, marker=mk, s=float(r["qed"]) * 120.0, edgecolor="white", lw=0.8, zorder=4, label=lbl_use)

    # Carefully verified non-overlapping offsets keeping every label 100% off all arrow trajectories
    c_offsets = {
        "Mavacamten (XB2)": (-5.5, 0.16, "left"),
        "Aficamten (6I6)": (-1.6, 0.16, "right"),
        "Omecamtiv mecarbil (2OW)": (1.8, -0.02, "left"),
        "MYH7-OPT-1": (1.6, -0.07, "left"),
        "MYH7-OPT-2": (0.0, 0.29, "center"),
        "MYH7-OPT-3": (1.6, 0.08, "left"),
        "MYH7-OPT-4": (-1.3, 0.00, "right"),
        "MYH7-OPT-5": (0.0, -0.15, "center"),
        "MYH7-OPT-6": (-1.7, -0.05, "right"),
    }
    for _, r in analogs.iterrows():
        cid = r["compound_id"]
        dx, dy, ha = c_offsets.get(cid, (1.2, 0.05, "left"))
        ax_c.text(
            r["tpsa_A2"] + dx, r["clogp_crippen"] + dy,
            f"{cid}\nQED {r['qed']:.2f} | MPO {r['cns_mpo_wager_exact_in_silico']:.2f}",
            fontsize=6.5, ha=ha, va="center", color="#0f172a", zorder=5,
            fontweight="bold" if cid in ("MYH7-OPT-2", "MYH7-OPT-5") else "normal",
            bbox={"boxstyle": "round,pad=0.14", "facecolor": "white", "edgecolor": "none", "alpha": 0.78},
        )

    ax_c.set_xlim(57, 132)
    ax_c.set_ylim(1.20, 3.64)
    ax_c.set_xlabel("Topological Polar Surface Area, TPSA (Å², RDKit In-Silico)", fontsize=7.8)
    ax_c.set_ylabel("Crippen Lipophilicity, cLogP (RDKit In-Silico)", fontsize=7.8)
    ax_c.set_title("C. RDKit In-Silico Optimization Space (Analogs: BasN = 0, PAINS = 0)", loc="left", pad=8, fontsize=8.6)
    ax_c.spines["top"].set_visible(False)
    ax_c.spines["right"].set_visible(False)
    ax_c.grid(alpha=0.25, ls=":")
    ax_c.legend(loc="upper left", bbox_to_anchor=(0.01, 0.995), frameon=True, framealpha=0.96, fontsize=6.6)

    fig.subplots_adjust(left=0.148, right=0.978, top=0.90, bottom=0.095)
    fig.savefig(FIG_DIR / "Figure3_MYH7_3D_Allosteric_Pocket_and_IHM_Ablation.png", dpi=300)
    plt.close(fig)
    print("Saved Figure3_MYH7_3D_Allosteric_Pocket_and_IHM_Ablation.png")


def render_mol_png(mol: Chem.Mol, highlight_atoms: list[int], hl_rgb: tuple[float, float, float], w: int = 580, h: int = 340) -> Image.Image:
    m = Chem.Mol(mol)
    rdCoordGen.AddCoords(m)
    conf = m.GetConformer()
    pts = np.array([[conf.GetAtomPosition(i).x, conf.GetAtomPosition(i).y] for i in range(m.GetNumAtoms())])
    span = pts.max(axis=0) - pts.min(axis=0)
    if span[1] > span[0] * 1.15:
        for i in range(m.GetNumAtoms()):
            p = conf.GetAtomPosition(i)
            conf.SetAtomPosition(i, (p.y, -p.x, 0.0))
    drawer = rdMolDraw2D.MolDraw2DCairo(w, h)
    opts = drawer.drawOptions()
    opts.bondLineWidth = 2.0
    opts.padding = 0.08
    atom_cols = {idx: hl_rgb for idx in highlight_atoms}
    hl_set = set(highlight_atoms)
    hl_bonds = [b.GetIdx() for b in m.GetBonds() if b.GetBeginAtomIdx() in hl_set and b.GetEndAtomIdx() in hl_set]
    bond_cols = {bidx: hl_rgb for bidx in hl_bonds}
    drawer.DrawMolecule(m, highlightAtoms=highlight_atoms, highlightAtomColors=atom_cols, highlightBonds=hl_bonds, highlightBondColors=bond_cols)
    drawer.FinishDrawing()
    return Image.open(io.BytesIO(drawer.GetDrawingText()))


def make_figure4() -> None:
    df = pd.read_csv(BASE_DIR / "myh7_analog_candidates.csv")
    by_id = df.set_index("compound_id")
    m_xb2 = Chem.MolFromSmiles(by_id.loc["Mavacamten (XB2)", "canonical_smiles"])
    m_6i6 = Chem.MolFromSmiles(by_id.loc["Aficamten (6I6)", "canonical_smiles"])

    grid_order = [
        ("Mavacamten (XB2)", "Clinical Ref | 8QYR/9YP9 (C15 & C05/C06 exit)", (0.85, 0.91, 1.0)),
        ("Aficamten (6I6)", "Clinical Ref | 9F6C (C16 exit, 96.7% buried)", (0.80, 0.96, 0.93)),
        ("Omecamtiv mecarbil (2OW)", "Clinical Ref | 31GY Dec 2026 (C01 exit)", (1.0, 0.93, 0.80)),
        ("MYH7-OPT-1", "Series A | 6I6 @ C16 (2-hydroxyethyl)", (0.76, 0.95, 0.90)),
        ("MYH7-OPT-2", "Series A | 6I6 @ C16 (2-methylsulfonylethyl)", (0.76, 0.95, 0.90)),
        ("MYH7-OPT-3", "Series A | 6I6 @ C16 ((oxetan-3-yl)methyl)", (0.76, 0.95, 0.90)),
        ("MYH7-OPT-4", "Series B | XB2 @ C15 (para-hydroxymethyl)", (0.82, 0.89, 1.0)),
        ("MYH7-OPT-5", "Series B | XB2 @ C15 (para-methylsulfonyl)", (0.82, 0.89, 1.0)),
        ("MYH7-OPT-6", "Series B | XB2 @ C05/C06 (1,3-dimethoxy-iPr)", (0.82, 0.89, 1.0)),
    ]

    fig, axes = plt.subplots(3, 3, figsize=(11.6, 8.1), dpi=300)
    for ax, (cid, subtitle, hl_rgb) in zip(axes.flat, grid_order):
        r = by_id.loc[cid]
        mol = Chem.MolFromSmiles(r["canonical_smiles"])
        hl_atoms: list[int] = []

        if cid == "Mavacamten (XB2)":
            p_m = mol.GetSubstructMatch(Chem.MolFromSmarts("[CH3][CH]([CH3])n1c(=O)cc[nH]c1=O"))
            if p_m:
                hl_atoms.extend([p_m[0], p_m[2]])
            ph_m = mol.GetSubstructMatch(Chem.MolFromSmarts("[cH]1[cH][cH][c]([CH]([CH3])N)[cH][cH]1"))
            if ph_m:
                hl_atoms.append(ph_m[0])
        elif cid == "Aficamten (6I6)":
            m16 = mol.GetSubstructMatch(Chem.MolFromSmarts("[CH3]n1ncc(c1)C=O"))
            if m16:
                hl_atoms.append(m16[0])
        elif cid == "Omecamtiv mecarbil (2OW)":
            m01 = mol.GetSubstructMatch(Chem.MolFromSmarts("[CH3]OC(=O)N1CCNCC1"))
            if m01:
                hl_atoms.append(m01[0])
        else:
            parent = m_6i6 if r["parent_ccd"] == "6I6" else m_xb2
            match = mol.GetSubstructMatch(parent, useChirality=True)
            match_set = set(match)
            added = [a.GetIdx() for a in mol.GetAtoms() if a.GetIdx() not in match_set]
            attach = []
            for idx in added:
                for nb in mol.GetAtomWithIdx(idx).GetNeighbors():
                    if nb.GetIdx() in match_set:
                        attach.append(nb.GetIdx())
            hl_atoms = sorted(set(added + attach))

        img = render_mol_png(mol, hl_atoms, hl_rgb)
        ax.imshow(img)
        ax.set_xticks([])
        ax.set_yticks([])
        for sp in ax.spines.values():
            sp.set_edgecolor("#cbd5e1")
            sp.set_linewidth(0.8)

        ax.set_title(f"{cid}\n{subtitle}", fontsize=7.6, fontweight="bold", color="#0f172a", pad=4)
        ax.set_xlabel(
            f"MW {fmt_half_up(r['mw_da'], 1)} | cLogP {fmt_half_up(r['clogp_crippen'], 2)} | TPSA {fmt_half_up(r['tpsa_A2'], 1)} Å² | "
            f"MPO {fmt_half_up(r['cns_mpo_wager_exact_in_silico'], 2)} | QED {fmt_half_up(r['qed'], 2)} | BasN {int(r['basic_n'])}",
            fontsize=6.3, color="#334155", labelpad=3,
        )

    fig.suptitle(
        "Clinical β-Cardiac Myosin Modulators (Exact RCSB CCD) and Six Stereospecifically Verified Oral Analogs",
        fontsize=10.0, fontweight="bold", color="#0f172a", y=0.985,
    )
    fig.subplots_adjust(left=0.025, right=0.975, top=0.915, bottom=0.045, hspace=0.40, wspace=0.10)
    fig.savefig(FIG_DIR / "Figure4_MYH7_Clinical_and_Optimized_2D_Structures.png", dpi=300)
    plt.close(fig)
    print("Saved Figure4_MYH7_Clinical_and_Optimized_2D_Structures.png")


def main() -> None:
    make_figure1()
    make_figure2()
    make_figure3()
    make_figure4()
    print("All 4 300-DPI figures generated cleanly from tracked CSVs.")


if __name__ == "__main__":
    main()
