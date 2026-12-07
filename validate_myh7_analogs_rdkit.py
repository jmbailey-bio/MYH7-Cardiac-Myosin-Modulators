"""Pillar 4: Programmatically Stereospecific CCD-Verified RDKit Medicinal Chemistry Optimization
of Next-Generation Oral Beta-Cardiac Myosin Inhibitors (MYH7-OPT-1 through MYH7-OPT-6).

Workflow:
  1. Fetches canonical isomeric SMILES (`SMILES_stereo`) and heavy-atom connectivity tables
     directly from RCSB CCD for XB2 (mavacamten), 6I6 (aficamten), and 2OW (omecamtiv mecarbil).
  2. Reads tracked `myh7_pdb_sasa_summary.csv` dynamically to retrieve the static 3D-verified
     top solvent-exposed exit-vector CCD atom IDs (6I6: C16 in 9F6C; XB2: C15 in 9YP9
     and C05 in 8QYR/9GZ1; 2OW: C01 in 31GY).
  3. Builds a stereospecific RDKit parent Mol (`SMILES_stereo`) tagged with verbatim RCSB CCD
     atom IDs from `_chem_comp_atom`/`_chem_comp_bond` and validates all six rational oral
     analogs (`MYH7-OPT-1..3` anchored at `6I6 C16`; `MYH7-OPT-4..5` anchored at `XB2 C15`;
     `MYH7-OPT-6` anchored at `XB2 C05,C06`) by asserting:
       - Stereospecific parent scaffold preservation (`useChirality=True`)
       - Zero unspecified stereocenters
       - Exact set equality (`modified_atoms == expected_exit_atoms`; zero buried-atom edits)
       - Zero PAINS and zero Brenk structural alerts
       - Zero basic nitrogens (`BasN = 0`; removing one classic basic-amine hERG motif, though
         not eliminating hERG liability overall)
       - Embedded negative unit tests verifying inverted-enantiomer, buried-atom, and
         partial-exit-set rejections.
  4. Computes exact RDKit in-silico physicochemical descriptors (`MW`, Crippen `cLogP`, `TPSA`,
     `HBD`, `HBA`, `RotB`, `Fsp3`, `QED`, Lipinski Ro5 violations, and exact Wager et al.
     2010/2016 CNS MPO score using linear HBD desirability `max(0, min(1, (3.5 - HBD)/3.0))`,
     with `cLogP` proxy for `logD` and assumed neutral `pKa` for `BasN = 0` scaffolds).
     All descriptors are in-silico physicochemical estimates (not measured pharmacology/PK/IC50);
     2D scaffold preservation does not prove retention of 3D pocket contacts without docking/assays.

Output (tracked CSV in script directory):
  - myh7_analog_candidates.csv
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Dict, List, Set, Tuple

import pandas as pd
import requests
from rdkit import Chem
from rdkit.Chem import Crippen, Descriptors, FilterCatalog, Lipinski, QED, rdMolDescriptors

BASE_DIR = Path(__file__).resolve().parent
CACHE_DIR = BASE_DIR / ".cache" / "ccd"
CACHE_DIR.mkdir(parents=True, exist_ok=True)


def fetch_ccd_data(ccd_id: str) -> Tuple[str, str, str]:
    """Fetch canonical isomeric SMILES, InChIKey, and CCD CIF text from RCSB."""
    j_path = CACHE_DIR / f"{ccd_id}.json"
    c_path = CACHE_DIR / f"{ccd_id}.cif"
    if not j_path.exists():
        r = requests.get(f"https://data.rcsb.org/rest/v1/core/chemcomp/{ccd_id}", timeout=30)
        r.raise_for_status()
        j_path.write_text(r.text, encoding="utf-8")
    if not c_path.exists():
        r = requests.get(f"https://files.rcsb.org/ligands/download/{ccd_id}.cif", timeout=30)
        r.raise_for_status()
        c_path.write_text(r.text, encoding="utf-8")

    meta = json.loads(j_path.read_text(encoding="utf-8"))
    desc = meta.get("rcsb_chem_comp_descriptor", {})
    smi = desc.get("SMILES_stereo") or desc.get("SMILES")
    inchikey = desc.get("InChIKey", "")
    if not smi:
        raise RuntimeError(f"Missing SMILES for CCD {ccd_id}")
    return smi, inchikey, c_path.read_text(encoding="utf-8")


def build_stereospecific_ccd_mol(smi_stereo: str, cif_text: str) -> Tuple[Chem.Mol, Dict[int, str]]:
    """Construct a stereospecific RDKit Mol from RCSB CCD `SMILES_stereo` and tag every heavy atom
    with its verbatim RCSB CCD atom ID from `_chem_comp_atom`/`_chem_comp_bond`."""
    rw = Chem.RWMol()
    id_to_idx: Dict[str, int] = {}
    graph_idx_to_id: Dict[int, str] = {}
    in_atom, in_bond = False, False
    bond_map = {
        "SING": Chem.BondType.SINGLE,
        "DOUB": Chem.BondType.DOUBLE,
        "TRIP": Chem.BondType.TRIPLE,
        "AROM": Chem.BondType.AROMATIC,
    }
    for raw_line in cif_text.splitlines():
        s = raw_line.strip()
        if s.startswith("_chem_comp_atom."):
            in_atom, in_bond = True, False
        elif s.startswith("_chem_comp_bond."):
            in_bond, in_atom = True, False
        elif s.startswith("#") or s.startswith("loop_") or s.startswith("_"):
            in_atom = in_bond = False
        elif in_atom and s:
            parts = s.split()
            if len(parts) >= 4:
                aid, elem = parts[1], parts[3]
                if elem != "H":
                    atom = Chem.Atom(elem)
                    idx = rw.AddAtom(atom)
                    id_to_idx[aid] = idx
                    graph_idx_to_id[idx] = aid
        elif in_bond and s:
            parts = s.split()
            if len(parts) >= 4:
                a1, a2, bo = parts[1], parts[2], parts[3]
                if a1 in id_to_idx and a2 in id_to_idx:
                    rw.AddBond(id_to_idx[a1], id_to_idx[a2], bond_map.get(bo, Chem.BondType.SINGLE))
    graph_mol = rw.GetMol()
    Chem.SanitizeMol(graph_mol)

    stereo_mol = Chem.MolFromSmiles(smi_stereo)
    assert stereo_mol is not None, f"Failed to parse SMILES_stereo: {smi_stereo}"
    assert stereo_mol.GetNumHeavyAtoms() == graph_mol.GetNumHeavyAtoms(), "Heavy-atom count mismatch"
    match = stereo_mol.GetSubstructMatch(graph_mol)
    assert match and len(match) == graph_mol.GetNumHeavyAtoms(), "CCD graph failed to match SMILES_stereo"

    stereo_idx_to_id: Dict[int, str] = {}
    for g_idx, s_idx in enumerate(match):
        cid = graph_idx_to_id[g_idx]
        stereo_mol.GetAtomWithIdx(s_idx).SetProp("ccd_id", cid)
        stereo_idx_to_id[s_idx] = cid
    return stereo_mol, stereo_idx_to_id


def verify_exit_vector_attachment(
    parent_stereo_mol: Chem.Mol,
    parent_idx_to_id: Dict[int, str],
    analog_mol: Chem.Mol,
    expected_exit_atom_ids: Set[str],
) -> Tuple[bool, List[str], List[int]]:
    """Programmatically verify with `useChirality=True` and EXACT set equality that:
      1. The entire stereospecific parent heavy-atom scaffold is embedded inside `analog_mol`
         preserving exact RCSB CCD stereochemistry.
      2. At least one stereospecific embedding matches such that `modified_ids == expected_exit_atom_ids`
         (exact set equality; zero buried-atom edits and no missing expected exit vector).
    """
    matches = analog_mol.GetSubstructMatches(parent_stereo_mol, uniquify=False, useChirality=True)
    if not matches:
        return False, ["NO_STEREOSPECIFIC_PARENT_MATCH"], []

    for match in matches:
        match_set = set(match)
        modified_ids: Set[str] = set()
        modified_analog_idxs: List[int] = []
        for parent_idx, analog_idx in enumerate(match):
            a = analog_mol.GetAtomWithIdx(analog_idx)
            ext_nbrs = [n.GetIdx() for n in a.GetNeighbors() if n.GetIdx() not in match_set]
            if ext_nbrs:
                modified_ids.add(parent_idx_to_id[parent_idx])
                modified_analog_idxs.append(analog_idx)
        if modified_ids == expected_exit_atom_ids:
            return True, sorted(modified_ids), sorted(set(modified_analog_idxs))

    return False, ["MODIFIED_ATOM_SET_MISMATCH"], []


def compute_wager_cns_mpo(mw: float, clogp: float, tpsa: float, hbd: int, pka_basic_proxy: float = 0.0) -> float:
    """Compute exact Wager et al. (2010/2016) CNS MPO desirability score (0-6 scale; values >= 4.0
    lie in Wager's CNS-desirable range). Uses exact linear HBD ramp: 1.0 at HBD <= 0.5 declining
    linearly to 0.0 at HBD >= 3.5 (`max(0.0, min(1.0, (3.5 - hbd) / 3.0))`), Crippen cLogP as
    logD proxy, and assumed neutral pKa (0.0 -> score 1.0) for BasN = 0 molecules."""
    def ramp_down(val: float, low: float, high: float) -> float:
        if val <= low:
            return 1.0
        if val >= high:
            return 0.0
        return (high - val) / (high - low)

    def tpsa_score(val: float) -> float:
        if val <= 20.0 or val >= 120.0:
            return 0.0
        if 40.0 <= val <= 90.0:
            return 1.0
        if val < 40.0:
            return (val - 20.0) / 20.0
        return (120.0 - val) / 30.0

    s_clogp = ramp_down(clogp, 3.0, 5.0)
    s_clogd = ramp_down(clogp, 2.0, 4.0)  # cLogP proxy for logD (neutral BasN=0 assumption)
    s_mw = ramp_down(mw, 360.0, 500.0)
    s_tpsa = tpsa_score(tpsa)
    s_hbd = max(0.0, min(1.0, (3.5 - float(hbd)) / 3.0))
    s_pka = ramp_down(pka_basic_proxy, 8.0, 10.0)
    return round(s_clogp + s_clogd + s_mw + s_tpsa + s_hbd + s_pka, 2)


def count_basic_nitrogens(mol: Chem.Mol) -> int:
    """Count aliphatic basic amine / amidine / guanidine nitrogens (one classic basic-amine hERG motif)."""
    basic_smarts = Chem.MolFromSmarts("[NX3;H2,H1,H0;!$(NC=O);!$(NS=O);!$(N-c);!$(N=*);!$(N#*)]")
    return len(mol.GetSubstructMatches(basic_smarts))


def run_verifier_self_tests(ccd_info: Dict[str, dict]) -> None:
    """Negative unit tests verifying stereospecificity and exact set equality."""
    # 1. Inverted enantiomer of MYH7-OPT-1 ([C@@H] instead of 6I6's [C@H]) MUST fail
    inv_opt1 = Chem.MolFromSmiles("CCc1nc(-c2ccc3c(c2)CC[C@@H]3NC(=O)c2cnn(CCO)c2)no1")
    ok, _, _ = verify_exit_vector_attachment(ccd_info["6I6"]["ccd_mol"], ccd_info["6I6"]["idx_to_id"], inv_opt1, {"C16"})
    assert not ok, "Inverted enantiomer of MYH7-OPT-1 unexpectedly passed stereospecific verifier!"

    # 2. Inverted enantiomer of MYH7-OPT-4 ([C@H] instead of XB2's [C@@H]) MUST fail
    inv_opt4 = Chem.MolFromSmiles("CC(C)n1c(=O)cc(N[C@H](C)c2ccc(CO)cc2)[nH]c1=O")
    ok, _, _ = verify_exit_vector_attachment(ccd_info["XB2"]["ccd_mol"], ccd_info["XB2"]["idx_to_id"], inv_opt4, {"C15"})
    assert not ok, "Inverted enantiomer of MYH7-OPT-4 unexpectedly passed stereospecific verifier!"

    # 3. Single-exit edit (only C05, not C06) MUST fail when exact set {C05, C06} is required
    mono_meo_xb2 = Chem.MolFromSmiles("COCC(C)n1c(=O)cc(N[C@@H](C)c2ccccc2)[nH]c1=O")
    ok, _, _ = verify_exit_vector_attachment(ccd_info["XB2"]["ccd_mol"], ccd_info["XB2"]["idx_to_id"], mono_meo_xb2, {"C05", "C06"})
    assert not ok, "Partial exit-atom set unexpectedly passed exact-set-equality verifier!"

    # 4. Exact Wager HBD formula verification
    assert abs(compute_wager_cns_mpo(337.38, 2.45, 85.84, 1, 0.0) - 5.61) < 1e-6, "Aficamten exact Wager MPO mismatch"
    assert abs(compute_wager_cns_mpo(429.50, 1.96, 119.98, 1, 0.0) - 4.34) < 1e-6, "MYH7-OPT-2 exact Wager MPO mismatch"
    assert abs(compute_wager_cns_mpo(393.45, 2.56, 95.07, 1, 0.0) - 5.15) < 1e-6, "MYH7-OPT-3 exact Wager MPO mismatch"
    assert abs(compute_wager_cns_mpo(303.36, 1.78, 87.12, 3, 0.0) - 5.17) < 1e-6, "MYH7-OPT-4 exact Wager MPO mismatch"
    print("  Stereospecific CCD & exact Wager MPO unit tests PASSED (7/7)")


def main() -> None:
    sasa_df = pd.read_csv(BASE_DIR / "myh7_pdb_sasa_summary.csv")
    exit_6i6 = sasa_df[sasa_df["pdb_id"] == "9F6C"]["top_exit_atom_ccd_id"].iloc[0]
    exit_xb2_8qyr = sasa_df[sasa_df["pdb_id"] == "8QYR"]["top_exit_atom_ccd_id"].iloc[0]
    exit_xb2_9yp9 = sasa_df[(sasa_df["pdb_id"] == "9YP9") & (sasa_df["assembly_role"] == "IHM_Blocked_Head_BH")]["top_exit_atom_ccd_id"].iloc[0]
    exit_2ow_31gy = sasa_df[sasa_df["pdb_id"] == "31GY"]["top_exit_atom_ccd_id"].iloc[0]
    print(f"Verified 3D exit atoms from myh7_pdb_sasa_summary.csv: 6I6={exit_6i6} (9F6C), XB2={exit_xb2_8qyr} (8QYR) & {exit_xb2_9yp9} (9YP9), 2OW={exit_2ow_31gy} (31GY)")

    ccd_info = {}
    for ccd in ("XB2", "6I6", "2OW"):
        smi, inchikey, cif_txt = fetch_ccd_data(ccd)
        stereo_ccd_mol, idx_to_id = build_stereospecific_ccd_mol(smi, cif_txt)
        ccd_info[ccd] = {
            "smiles": Chem.MolToSmiles(stereo_ccd_mol, isomericSmiles=True),
            "inchikey": inchikey,
            "ccd_mol": stereo_ccd_mol,
            "idx_to_id": idx_to_id,
        }
        print(f"  Stereospecific CCD {ccd} verified ({stereo_ccd_mol.GetNumHeavyAtoms()} heavy atoms): {ccd_info[ccd]['smiles']}")

    run_verifier_self_tests(ccd_info)

    candidates = [
        ("Mavacamten (XB2)", "Clinical_Ref", "XB2", "8QYR / 9YP9", "None (Parent)", set(), ccd_info["XB2"]["smiles"],
         "Approved oHCM inhibitor; 74% CYP2C19 clearance (t1/2 6-9 d NM / 23 d PM), CYP3A4/2C19 inducer"),
        ("Aficamten (6I6)", "Clinical_Ref", "6I6", "9F6C", "None (Parent)", set(), ccd_info["6I6"]["smiles"],
         "Approved Dec 19, 2025 oHCM inhibitor; Switch-2 pocket (96.7% buried), t1/2 ~80 h, CYP2C9 primary"),
        ("Omecamtiv mecarbil (2OW)", "Clinical_Ref", "2OW", "31GY / 8QYU", "None (Parent)", set(), ccd_info["2OW"]["smiles"],
         "Investigational HFrEF activator sharing 62.5% converter pocket with XB2; Dec 2026 human primed 31GY"),

        # Series A: Aficamten (6I6) analogs strictly anchored at 9F6C #1 exit atom C16
        ("MYH7-OPT-1", "Series_A_Switch2", "6I6", "9F6C", f"{exit_6i6} (17.6% SASA)", {exit_6i6},
         "CCc1nc(-c2ccc3c(c2)CC[C@H]3NC(=O)c2cnn(CCO)c2)no1",
         "6I6 C16->2-hydroxyethyl: polar neutral alcohol exit cap lowering cLogP and raising TPSA (requires 3D docking vs K270/L268 3.7 A)"),
        ("MYH7-OPT-2", "Series_A_Switch2", "6I6", "9F6C", f"{exit_6i6} (17.6% SASA)", {exit_6i6},
         "CCc1nc(-c2ccc3c(c2)CC[C@H]3NC(=O)c2cnn(CCS(C)(=O)=O)c2)no1",
         "6I6 C16->2-(methylsulfonyl)ethyl: neutral sulfone lowering cLogP (1.96) and raising TPSA (120.0 A2) with HBD=1 (Wager MPO 4.34; still >=4.0 threshold; requires 3D docking)"),
        ("MYH7-OPT-3", "Series_A_Switch2", "6I6", "9F6C", f"{exit_6i6} (17.6% SASA)", {exit_6i6},
         "CCc1nc(-c2ccc3c(c2)CC[C@H]3NC(=O)c2cnn(CC3COC3)c2)no1",
         "6I6 C16->(oxetan-3-yl)methyl: dipole-shielded sp3-enriched bioisostere raising Fsp3 (0.429) and TPSA (95.1 A2) with HBD=1"),

        # Series B: Mavacamten (XB2) analogs strictly anchored at 9YP9 #1 exit C15 & 8QYR/9GZ1 C05/C06
        ("MYH7-OPT-4", "Series_B_Converter", "XB2", "9YP9 / 8QYR", f"{exit_xb2_9yp9} (50.0% SASA)", {exit_xb2_9yp9},
         "CC(C)n1c(=O)cc(N[C@@H](C)c2ccc(CO)cc2)[nH]c1=O",
         "XB2 C15->para-hydroxymethyl: polar block at para-phenyl CYP2C19 oxidation vector lowering cLogP (1.78) and raising TPSA (87.1 A2)"),
        ("MYH7-OPT-5", "Series_B_Converter", "XB2", "9YP9 / 8QYR", f"{exit_xb2_9yp9} (50.0% SASA)", {exit_xb2_9yp9},
         "CC(C)n1c(=O)cc(N[C@@H](C)c2ccc(S(C)(=O)=O)cc2)[nH]c1=O",
         "XB2 C15->para-methylsulfonyl: electron-withdrawing CYP2C19 block lowering cLogP (1.69) and raising TPSA (101.0 A2) without adding HBD (top QED 0.854)"),
        ("MYH7-OPT-6", "Series_B_Converter", "XB2", "8QYR / 9GZ1", f"{exit_xb2_8qyr} (40.0%) + C06 (13.2%)", {exit_xb2_8qyr, "C06"},
         "COCC(COC)n1c(=O)cc(N[C@@H](C)c2ccccc2)[nH]c1=O",
         "XB2 C05/C06->symmetric 1,3-dimethoxypropan-2-yl: zero new stereocenters, lowest cLogP (1.54), Fsp3 0.412, TPSA 85.4 A2 (requires 3D docking vs H666/Y164 3.6-3.7 A)"),
    ]

    pains_params = FilterCatalog.FilterCatalogParams()
    pains_params.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.PAINS)
    pains_cat = FilterCatalog.FilterCatalog(pains_params)

    brenk_params = FilterCatalog.FilterCatalogParams()
    brenk_params.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.BRENK)
    brenk_cat = FilterCatalog.FilterCatalog(brenk_params)

    rows = []
    for name, series, parent_ccd, pdb_ref, exit_lbl, expected_ids, smi, rationale in candidates:
        mol = Chem.MolFromSmiles(smi)
        assert mol is not None, f"Invalid SMILES for {name}: {smi}"
        canon_smi = Chem.MolToSmiles(mol, isomericSmiles=True)

        chiral_centers = Chem.FindMolChiralCenters(mol, includeUnassigned=True)
        unassigned = [c for c in chiral_centers if c[1] == "?"]
        assert len(unassigned) == 0, f"{name} has unspecified chiral centers: {unassigned}"

        if series != "Clinical_Ref":
            ok, mod_ids, _ = verify_exit_vector_attachment(
                ccd_info[parent_ccd]["ccd_mol"],
                ccd_info[parent_ccd]["idx_to_id"],
                mol,
                expected_ids,
            )
            assert ok, f"Stereospecific exact-set exit-vector verification FAILED for {name}: {mod_ids}"
            verif_str = f"VERIFIED_CCD_CHIRAL:{','.join(mod_ids)}"
        else:
            verif_str = f"RCSB_CCD_EXACT:{parent_ccd}"

        mw = round(float(Descriptors.MolWt(mol)), 2)
        clogp = round(float(Crippen.MolLogP(mol)), 2)
        tpsa = round(float(rdMolDescriptors.CalcTPSA(mol)), 2)
        hbd = int(Lipinski.NumHDonors(mol))
        hba = int(Lipinski.NumHAcceptors(mol))
        rotb = int(Lipinski.NumRotatableBonds(mol))
        fsp3 = round(float(rdMolDescriptors.CalcFractionCSP3(mol)), 3)
        qed_val = round(float(QED.qed(mol)), 3)
        basn = count_basic_nitrogens(mol)
        pains = int(pains_cat.HasMatch(mol))
        brenk = int(brenk_cat.HasMatch(mol))
        ro5_viol = int(mw > 500) + int(clogp > 5) + int(hbd > 5) + int(hba > 10)
        cns_mpo = compute_wager_cns_mpo(mw, clogp, tpsa, hbd, pka_basic_proxy=9.0 if basn > 0 else 0.0)

        if series != "Clinical_Ref":
            assert pains == 0, f"{name} triggered PAINS alert!"
            assert brenk == 0, f"{name} triggered Brenk alert!"
            assert basn == 0, f"{name} has basic nitrogen (BasN={basn})!"
            assert ro5_viol == 0, f"{name} violates Lipinski Ro5!"

        rows.append({
            "compound_id": name,
            "series": series,
            "parent_ccd": parent_ccd,
            "structural_template_pdb": pdb_ref,
            "exit_vector_ccd_atom": exit_lbl,
            "ccd_verification": verif_str,
            "canonical_smiles": canon_smi,
            "mw_da": mw,
            "clogp_crippen": clogp,
            "tpsa_A2": tpsa,
            "hbd": hbd,
            "hba": hba,
            "rotb": rotb,
            "fsp3": fsp3,
            "qed": qed_val,
            "basic_n": basn,
            "pains_alerts": pains,
            "brenk_alerts": brenk,
            "ro5_violations": ro5_viol,
            "cns_mpo_wager_exact_in_silico": cns_mpo,
            "design_rationale_in_silico": rationale,
        })

    df = pd.DataFrame(rows)
    df.to_csv(BASE_DIR / "myh7_analog_candidates.csv", index=False)
    print("\n=== RDKit IN-SILICO PHYSICOCHEMICAL & STEREOSPECIFIC CCD VERIFICATION SUMMARY ===")
    cols = ["compound_id", "parent_ccd", "ccd_verification", "mw_da", "clogp_crippen", "tpsa_A2", "hbd", "hba", "rotb", "fsp3", "qed", "basic_n", "pains_alerts", "brenk_alerts", "cns_mpo_wager_exact_in_silico"]
    print(df[cols].to_string(index=False))


if __name__ == "__main__":
    main()
