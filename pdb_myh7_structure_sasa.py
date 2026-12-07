"""Pillar 3: Direct 3D Atomic Pocket SASA (160-point Shrake-Rupley), Multi-Chain IHM/ELC/RLC
Coordinate Ablation, Pocket-Contact Comparison, and Variant Mapping across a Curated
Representative 11-Structure 2023-2026 Beta-Cardiac Myosin (MYH7) Structural Panel.

Curated representative 11-structure panel (downloaded directly as mmCIF from RCSB PDB into
`.cache/pdb/`; additional public complexes such as 8QYQ, 9GZ2, 9YR7, 9YP4, and 9YRH exist in
RCSB and represent related states/replicates):
  - 8ACT (3.6 A, dep 2022-07-06, rel 2023-06-07, Nat Commun 2023, Human WT ligand-free 6-chain IHM)
  - 8QYR (1.80 A, dep 2023-10-26, rel 2023-12-13, Nat Commun 2024, Bovine PPS + mavacamten XB2)
  - 8QYU (1.96 A, dep 2023-10-26, rel 2023-12-13, Nat Commun 2024, Bovine S1+ELC PPS + omecamtiv 2OW)
  - 9F6C (2.33 A, dep 2024-05-01, rel 2024-09-04, Nat Cardiovasc Res 2024, Bovine PPS + aficamten 6I6)
  - 9GZ1 (3.70 A, dep 2024-10-03, rel 2025-03-12, Sci Adv May 2026, Human 6-chain IHM + mavacamten XB2)
  - 9YP9 (3.00 A, dep 2025-10-13, rel 2026-04-08, Sci Adv May 2026, Human 6-chain IHM + mavacamten XB2)
  - 37OA (3.00 A, dep 2026-07-29, rel 2026-11-04, bioRxiv Oct 2026, Human E525K DCM 6-chain IHM)
  - 37PY (3.20 A, dep 2026-07-31, rel 2026-11-04, bioRxiv Oct 2026, Human WT S1+ELC pre-powerstroke)
  - 37QC (3.30 A, dep 2026-07-31, rel 2026-11-04, bioRxiv Oct 2026, Human E525K S1+ELC pre-powerstroke)
  - 31GY (3.20 A, dep 2026-06-03, rel 2026-12-02, Acta Cryst D Dec 2026, Human primed + omecamtiv 2OW)
  - 31GZ (3.10 A, dep 2026-06-03, rel 2026-12-02, Acta Cryst D Dec 2026, Human omecamtiv-free Mg.ADP.Pi primed)

Note on SASA & filtering:
  - 160-point Shrake-Rupley SASA values are static numerical coordinate estimates on heavy atoms
    with waters and crystallization buffer additives (e.g., DMS at 3.97/3.99 A and GOL at 3.44 A
    near 2OW in 8QYU) excluded while protein chains and physiological nucleotide/Mg/Pi cofactors
    (ADP, ATP, MG, PO4, VO4, BEF) are retained.

Outputs (tracked CSVs in script directory):
  - myh7_pdb_sasa_summary.csv
  - myh7_pdb_atom_sasa.csv
  - myh7_pdb_pocket_contacts.csv
  - myh7_pdb_variants_distance.csv
"""

from __future__ import annotations

from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np
import pandas as pd
import requests
from Bio.PDB import MMCIFParser, Superimposer
from Bio.PDB.Chain import Chain
from Bio.PDB.Model import Model
from Bio.PDB.Residue import Residue
from Bio.PDB.SASA import ShrakeRupley
from Bio.PDB.Structure import Structure

BASE_DIR = Path(__file__).resolve().parent
PDB_CACHE = BASE_DIR / ".cache" / "pdb"
PDB_CACHE.mkdir(parents=True, exist_ok=True)

PDB_METADATA: Dict[str, dict] = {
    "8ACT": {"deposit_date": "2022-07-06", "release_date": "2023-06-07", "pub_date": "2023-05-31", "res_A": 3.60, "species": "Human (P12883 WT)", "state": "IHM_WT_LigandFree", "ligand": "NONE"},
    "8QYR": {"deposit_date": "2023-10-26", "release_date": "2023-12-13", "pub_date": "2024-06-07", "res_A": 1.80, "species": "Bovine (Q9BE39)", "state": "PPS_XB2", "ligand": "XB2"},
    "8QYU": {"deposit_date": "2023-10-26", "release_date": "2023-12-13", "pub_date": "2024-06-07", "res_A": 1.96, "species": "Bovine (Q9BE39)", "state": "PPS_ELC_2OW", "ligand": "2OW"},
    "9F6C": {"deposit_date": "2024-05-01", "release_date": "2024-09-04", "pub_date": "2024-08-29", "res_A": 2.33, "species": "Bovine (Q9BE39)", "state": "PPS_6I6", "ligand": "6I6"},
    "9GZ1": {"deposit_date": "2024-10-03", "release_date": "2025-03-12", "pub_date": "2026-05-01", "res_A": 3.70, "species": "Human (P12883)", "state": "IHM_XB2", "ligand": "XB2"},
    "9YP9": {"deposit_date": "2025-10-13", "release_date": "2026-04-08", "pub_date": "2026-05-01", "res_A": 3.00, "species": "Human (P12883)", "state": "IHM_XB2", "ligand": "XB2"},
    "37OA": {"deposit_date": "2026-07-29", "release_date": "2026-11-04", "pub_date": "2026-10-08", "res_A": 3.00, "species": "Human (P12883 E525K)", "state": "IHM_E525K_LigandFree", "ligand": "NONE"},
    "37PY": {"deposit_date": "2026-07-31", "release_date": "2026-11-04", "pub_date": "2026-10-08", "res_A": 3.20, "species": "Human (P12883 WT)", "state": "S1_ELC_WT", "ligand": "NONE"},
    "37QC": {"deposit_date": "2026-07-31", "release_date": "2026-11-04", "pub_date": "2026-10-08", "res_A": 3.30, "species": "Human (P12883 E525K)", "state": "S1_ELC_E525K", "ligand": "NONE"},
    "31GY": {"deposit_date": "2026-06-03", "release_date": "2026-12-02", "pub_date": "2026-12-01", "res_A": 3.20, "species": "Human (P12883)", "state": "Primed_2OW", "ligand": "2OW"},
    "31GZ": {"deposit_date": "2026-06-03", "release_date": "2026-12-02", "pub_date": "2026-12-01", "res_A": 3.10, "species": "Human (P12883)", "state": "Primed_MgADPPi_LigandFree", "ligand": "NONE"},
}

LIGAND_NAMES = {"XB2": "Mavacamten", "6I6": "Aficamten", "2OW": "Omecamtiv_Mecarbil"}

CURATED_VARIANTS: List[Tuple[str, int, str, str]] = [
    ("R249Q", 249, "HCM", "Myosin_Mesa_Switch1"),
    ("R403Q", 403, "HCM", "Cardiomyopathy_Loop"),
    ("R453C", 453, "HCM", "Myosin_Mesa_Switch2"),
    ("E525K", 525, "DCM", "Lower50kDa_IHM_Interface"),
    ("S532P", 532, "DCM", "Lower50kDa_ActinLoop"),
    ("R663H", 663, "HCM", "Myosin_Mesa_BH_Interface"),
    ("P710R", 710, "HCM", "SH1_Converter_Hinge"),
    ("G716R", 716, "HCM", "Converter_Allosteric_Rim"),
    ("R719W", 719, "HCM", "Converter_Allosteric_Rim"),
    ("R719Q", 719, "HCM", "Converter_Allosteric_Rim"),
    ("R723G", 723, "HCM", "Converter_Allosteric_Rim"),
    ("F764L", 764, "DCM", "Converter_Relay_Coupling"),
    ("D778G", 778, "HCM", "Pliant_Lever_Arm"),
    ("L781P", 781, "HCM", "Pliant_Lever_Arm"),
    ("S782N", 782, "HCM", "Pliant_ELC_Interface"),
]


def load_structure(pdb_id: str) -> Structure:
    p = PDB_CACHE / f"{pdb_id}.cif"
    if not p.exists():
        r = requests.get(f"https://files.rcsb.org/download/{pdb_id}.cif", timeout=60)
        r.raise_for_status()
        p.write_bytes(r.content)
    parser = MMCIFParser(QUIET=True)
    return parser.get_structure(pdb_id, str(p))


def copy_heavy_residue(res: Residue) -> Residue:
    """Fast parent-free copy of a Bio.PDB Residue containing heavy atoms only."""
    nr = Residue(res.id, res.resname, res.segid)
    for a in res:
        if a.element != "H" and not a.get_name().startswith("H"):
            nr.add(a.copy())
    return nr


def clone_filtered_model(
    model: Model,
    keep_chains: Optional[set] = None,
    keep_lig_key: Optional[Tuple[str, str, int]] = None,
    remove_waters: bool = True,
    only_single_ligand: Optional[Tuple[str, str, int]] = None,
) -> Model:
    """Create a clean parent-free Bio.PDB Model containing protein heavy atoms + nucleotide/Mg/Pi
    cofactors + target ligand only (excluding waters and crystallization additives such as DMS/GOL)."""
    m = Model(0)
    for ch in model:
        if keep_chains is not None and ch.id not in keep_chains:
            continue
        new_ch = Chain(ch.id)
        for res in ch:
            is_water = res.resname in ("HOH", "WAT", "DOD")
            is_target_lig = (
                only_single_ligand is not None
                and ch.id == only_single_ligand[0]
                and res.resname == only_single_ligand[1]
                and res.id[1] == only_single_ligand[2]
            )
            if only_single_ligand is not None:
                if is_target_lig:
                    nr = copy_heavy_residue(res)
                    if len(nr) > 0:
                        new_ch.add(nr)
                continue
            if remove_waters and is_water:
                continue
            if res.id[0] != " ":
                is_keep_lig = (
                    keep_lig_key is not None
                    and ch.id == keep_lig_key[0]
                    and res.resname == keep_lig_key[1]
                    and res.id[1] == keep_lig_key[2]
                )
                is_nuc = res.resname in ("ADP", "ATP", "MG", "PO4", "VO4", "BEF")
                # Also retain covalent post-translational modified amino acids (e.g. M3L trimethyl-lysine in 8ACT)
                is_ptm = res.resname in ("M3L",)
                if not (is_keep_lig or is_nuc or is_ptm):
                    continue
            nr = copy_heavy_residue(res)
            if len(nr) > 0:
                new_ch.add(nr)
        if len(new_ch) > 0:
            m.add(new_ch)
    return m


def compute_ligand_sasa(model: Model, chain_id: str, resname: str, resseq: int, keep_chains: Optional[set] = None) -> Tuple[float, Dict[str, float]]:
    """Run static 160-point Shrake-Rupley SASA on the complete filtered assembly (`level='A'`)
    and return (total_lig_sasa, {atom_name: sasa})."""
    m = clone_filtered_model(model, keep_chains=keep_chains, keep_lig_key=(chain_id, resname, resseq))
    ShrakeRupley(n_points=160).compute(m, level="A")
    lig_res = None
    for res in m[chain_id]:
        if res.resname == resname and res.id[1] == resseq:
            lig_res = res
            break
    if lig_res is None:
        raise RuntimeError(f"Ligand {chain_id}:{resname}{resseq} missing after clone")
    atom_sasa = {a.get_name(): float(a.sasa) for a in lig_res}
    return sum(atom_sasa.values()), atom_sasa


def compute_isolated_ligand_sasa(model: Model, chain_id: str, resname: str, resseq: int) -> Tuple[float, Dict[str, float]]:
    m = clone_filtered_model(model, keep_chains={chain_id}, only_single_ligand=(chain_id, resname, resseq))
    ShrakeRupley(n_points=160).compute(m, level="A")
    lig_res = next(iter(m[chain_id]))
    atom_sasa = {a.get_name(): float(a.sasa) for a in lig_res}
    return sum(atom_sasa.values()), atom_sasa


def classify_ihm_heads(model: Model) -> Dict[str, str]:
    """Identify Blocked Head (BH) vs Free Head (FH) directly from 3D cardiomyopathy-loop (R403)
    inter-head docking distance: BH R403 docks directly onto the partner head."""
    heavy_chains = [ch.id for ch in model if sum(1 for r in ch if r.id[0] == " ") > 500]
    if len(heavy_chains) != 2:
        return {c: "Monomer" for c in heavy_chains}
    c1, c2 = heavy_chains[0], heavy_chains[1]

    def r403_to_other(src_id: str, dst_id: str) -> float:
        src_atoms = [a.coord for r in model[src_id] if r.id[0] == " " and r.id[1] == 403 for a in r if a.element != "H"]
        dst_atoms = [a.coord for r in model[dst_id] if r.id[0] == " " for a in r if a.element != "H"]
        if not src_atoms or not dst_atoms:
            return 999.0
        dmat = np.linalg.norm(np.array(src_atoms)[:, None, :] - np.array(dst_atoms)[None, :, :], axis=-1)
        return float(dmat.min())

    d12 = r403_to_other(c1, c2)
    d21 = r403_to_other(c2, c1)
    if d12 < d21:
        return {c1: "Blocked_Head_BH", c2: "Free_Head_FH"}
    return {c2: "Blocked_Head_BH", c1: "Free_Head_FH"}


def compute_pocket_contacts(model: Model, lig_chain: str, lig_resname: str, lig_resseq: int, cutoff: float = 4.0) -> List[dict]:
    """Find all standard protein residues (from ANY chain in the assembly) within <= cutoff A heavy-atom distance."""
    lig_res = next(r for r in model[lig_chain] if r.resname == lig_resname and r.id[1] == lig_resseq)
    lig_atoms = [(a.get_name(), a.coord) for a in lig_res if a.element != "H"]
    lig_coords = np.array([c for _, c in lig_atoms])
    contacts = []
    for ch in model:
        for res in ch:
            if res.id[0] != " ":
                continue
            r_atoms = [(a.get_name(), a.coord) for a in res if a.element != "H"]
            if not r_atoms:
                continue
            r_coords = np.array([c for _, c in r_atoms])
            dmat = np.linalg.norm(r_coords[:, None, :] - lig_coords[None, :, :], axis=-1)
            min_d = float(dmat.min())
            if min_d <= cutoff:
                idx = np.unravel_index(int(np.argmin(dmat)), dmat.shape)
                n_pairs = int((dmat <= cutoff).sum())
                contacts.append({
                    "contact_chain": ch.id,
                    "same_chain_as_ligand": ch.id == lig_chain,
                    "resnum": int(res.id[1]),
                    "resname": res.resname,
                    "min_dist_A": round(min_d, 3),
                    "n_atom_pairs_le4A": n_pairs,
                    "closest_protein_atom": r_atoms[idx[0]][0],
                    "closest_ligand_atom": lig_atoms[idx[1]][0],
                })
    return contacts


def compute_residue_ihm_ablation(model: Model, chain_id: str, resnums: List[int]) -> Dict[int, dict]:
    """Compute static 160-point Shrake-Rupley SASA (`level='A'`, summing per-atom SASA to avoid
    Bio.PDB full_id collisions across multi-chain assemblies) in the complete multi-chain assembly
    vs single-chain ablated (chain_id only) -> delta_SASA quantifies partner-chain coordinate burial."""
    res_lookup = {r.id[1]: r for r in model[chain_id] if r.id[0] == " " and r.id[1] in set(resnums)}
    m_full = clone_filtered_model(model, keep_chains=None)
    m_mono = clone_filtered_model(model, keep_chains={chain_id})
    ShrakeRupley(n_points=160).compute(m_full, level="A")
    ShrakeRupley(n_points=160).compute(m_mono, level="A")

    full_map = {r.id[1]: sum(float(a.sasa) for a in r) for r in m_full[chain_id] if r.id[0] == " "}
    mono_map = {r.id[1]: sum(float(a.sasa) for a in r) for r in m_mono[chain_id] if r.id[0] == " "}

    other_coords_by_chain = {}
    for ch in model:
        if ch.id == chain_id:
            continue
        pts = [a.coord for r in ch if r.id[0] == " " for a in r if a.element != "H" and not a.get_name().startswith("H")]
        if pts:
            other_coords_by_chain[ch.id] = np.array(pts)

    out = {}
    for rn in resnums:
        s_full = full_map.get(rn, np.nan)
        s_mono = mono_map.get(rn, np.nan)
        if np.isfinite(s_full) and np.isfinite(s_mono):
            delta = s_mono - s_full
            assert delta >= -1e-4, f"Physical monotonicity violated at {chain_id}:{rn}: mono={s_mono} < full={s_full}"
            delta = max(0.0, delta)
        else:
            delta = np.nan
        best_dist = np.nan
        best_partner = ""
        if rn in res_lookup and other_coords_by_chain:
            rc = np.array([a.coord for a in res_lookup[rn] if a.element != "H" and not a.get_name().startswith("H")])
            for pch, pc in other_coords_by_chain.items():
                d = float(np.linalg.norm(rc[:, None, :] - pc[None, :, :], axis=-1).min())
                if not np.isfinite(best_dist) or d < best_dist:
                    best_dist = d
                    best_partner = pch
        out[rn] = {
            "sasa_full_A2": round(s_full, 2) if np.isfinite(s_full) else np.nan,
            "sasa_mono_A2": round(s_mono, 2) if np.isfinite(s_mono) else np.nan,
            "delta_sasa_buried_by_partners_A2": round(delta, 2) if np.isfinite(delta) else np.nan,
            "min_dist_other_chain_A": round(best_dist, 2) if np.isfinite(best_dist) else np.nan,
            "nearest_partner_chain": best_partner,
        }
    return out


def compute_ca_rmsd_pair(m1: Model, c1: str, m2: Model, c2: str, res_range: Tuple[int, int] = (35, 780)) -> Tuple[float, Dict[int, float]]:
    """Superimpose two motor domains on shared C-alpha atoms and return (rmsd, per_res_ca_shift)."""
    r1 = {r.id[1]: r["CA"] for r in m1[c1] if r.id[0] == " " and "CA" in r and res_range[0] <= r.id[1] <= res_range[1]}
    r2 = {r.id[1]: r["CA"] for r in m2[c2] if r.id[0] == " " and "CA" in r and res_range[0] <= r.id[1] <= res_range[1]}
    shared = sorted(set(r1) & set(r2))
    fixed = [r1[i].copy() for i in shared]
    moving = [r2[i].copy() for i in shared]
    sup = Superimposer()
    sup.set_atoms(fixed, moving)
    rot, tran = sup.rotran
    shifts = {}
    for rn, fa, ma in zip(shared, fixed, moving):
        mc = np.dot(ma.coord, rot) + tran
        shifts[rn] = round(float(np.linalg.norm(fa.coord - mc)), 3)
    return round(float(sup.rms), 3), shifts


def min_dist_res_to_lig(model: Model, chain_id: str, resnum: int, lig_resname: str, lig_resseq: int) -> Tuple[float, float]:
    """Return (min_heavy_atom_dist_A, ca_to_lig_min_dist_A)."""
    lig = next(r for r in model[chain_id] if r.resname == lig_resname and r.id[1] == lig_resseq)
    lig_coords = np.array([a.coord for a in lig if a.element != "H"])
    res = next((r for r in model[chain_id] if r.id[0] == " " and r.id[1] == resnum), None)
    if res is None:
        return np.nan, np.nan
    r_coords = np.array([a.coord for a in res if a.element != "H"])
    min_all = float(np.linalg.norm(r_coords[:, None, :] - lig_coords[None, :, :], axis=-1).min())
    ca_dist = float(np.linalg.norm(res["CA"].coord - lig_coords, axis=-1).min()) if "CA" in res else np.nan
    return round(min_all, 2), round(ca_dist, 2)


def main() -> None:
    print("[1/5] Loading curated 11-structure 2023-2026 RCSB PDB MYH7 panel (incl. WT ligand-free IHM 8ACT)...")
    structs = {pid: load_structure(pid) for pid in PDB_METADATA}
    models = {pid: s[0] for pid, s in structs.items()}

    print("[2/5] Running static 160-point Shrake-Rupley SASA & multi-chain IHM/ELC ablation across ligand complexes...")
    sasa_summary_rows = []
    atom_sasa_rows = []
    contact_rows = []

    lig_complexes = [
        ("8QYR", "B", "XB2", 801, "Monomer_Motor"),
        ("9F6C", "A", "6I6", 1003, "Monomer_A"),
        ("9F6C", "B", "6I6", 802, "Monomer_B"),
        ("31GY", "A", "2OW", 1204, "Human_Primed_Monomer"),
        ("8QYU", "A", "2OW", 908, "S1_ELC_A_G"),
        ("8QYU", "B", "2OW", 910, "S1_ELC_B_H"),
    ]
    ihm_roles = {pid: classify_ihm_heads(models[pid]) for pid in ("8ACT", "9YP9", "9GZ1", "37OA")}
    print("  Coordinate-derived IHM head roles:", ihm_roles)

    for pid in ("9YP9", "9GZ1"):
        m = models[pid]
        for ch_id in ("A", "B"):
            lig_res = next(r for r in m[ch_id] if r.resname == "XB2")
            lig_complexes.append((pid, ch_id, "XB2", int(lig_res.id[1]), f"IHM_{ihm_roles[pid][ch_id]}"))

    for pid, ch_id, ccd, resseq, role_lbl in lig_complexes:
        m = models[pid]
        meta = PDB_METADATA[pid]
        iso_tot, iso_atoms = compute_isolated_ligand_sasa(m, ch_id, ccd, resseq)
        full_tot, full_atoms = compute_ligand_sasa(m, ch_id, ccd, resseq, keep_chains=None)
        mono_tot, mono_atoms = compute_ligand_sasa(m, ch_id, ccd, resseq, keep_chains={ch_id})
        ablation_delta = mono_tot - full_tot
        burial_pct = (1.0 - full_tot / iso_tot) * 100.0 if iso_tot > 0 else np.nan

        # Inspect ligand B-factors (flags 9GZ1 placeholder 0.0 A^2 B-factors transparently)
        lig_raw = next(r for r in m[ch_id] if r.resname == ccd and r.id[1] == resseq)
        lig_bfactors = [float(a.get_bfactor()) for a in lig_raw if a.element != "H"]
        mean_bf = round(float(np.mean(lig_bfactors)), 2) if lig_bfactors else np.nan

        ranked = sorted(full_atoms.items(), key=lambda kv: kv[1], reverse=True)
        top1_id, top1_sasa = ranked[0]
        top1_pct = (top1_sasa / iso_atoms[top1_id] * 100.0) if iso_atoms[top1_id] > 0 else 0.0
        top3_str = "; ".join(
            f"{aid}={val:.2f}A2 ({val / iso_atoms[aid] * 100.0:.1f}%)" if iso_atoms[aid] > 0 else f"{aid}={val:.2f}A2"
            for aid, val in ranked[:4]
        )

        cts = compute_pocket_contacts(m, ch_id, ccd, resseq, cutoff=4.0)
        partner_cts = [c for c in cts if not c["same_chain_as_ligand"]]
        for c in cts:
            c.update({
                "pdb_id": pid,
                "deposit_date": meta["deposit_date"],
                "release_date": meta["release_date"],
                "ligand_ccd": ccd,
                "ligand_name": LIGAND_NAMES[ccd],
                "ligand_chain": ch_id,
                "assembly_role": role_lbl,
            })
            contact_rows.append(c)

        sasa_summary_rows.append({
            "pdb_id": pid,
            "deposit_date": meta["deposit_date"],
            "release_date": meta["release_date"],
            "pub_date": meta["pub_date"],
            "resolution_A": meta["res_A"],
            "species": meta["species"],
            "state": meta["state"],
            "assembly_role": role_lbl,
            "ligand_ccd": ccd,
            "ligand_name": LIGAND_NAMES[ccd],
            "ligand_chain": ch_id,
            "ligand_mean_bfactor_A2": mean_bf,
            "n_heavy_atoms": len(iso_atoms),
            "isolated_sasa_A2": round(iso_tot, 2),
            "bound_full_sasa_A2": round(full_tot, 2),
            "bound_monomer_ablated_sasa_A2": round(mono_tot, 2),
            "partner_ablation_delta_sasa_A2": round(ablation_delta, 3),
            "pocket_burial_pct": round(burial_pct, 2),
            "n_pocket_residues_le4A": len(cts),
            "n_partner_chain_contacts_le4A": len(partner_cts),
            "top_exit_atom_ccd_id": top1_id,
            "top_exit_atom_sasa_A2": round(top1_sasa, 2),
            "top_exit_atom_exposed_pct": round(top1_pct, 1),
            "top4_exposed_atoms": top3_str,
        })

        for aid, s_full in full_atoms.items():
            s_iso = iso_atoms[aid]
            s_mono = mono_atoms[aid]
            atom_sasa_rows.append({
                "pdb_id": pid,
                "assembly_role": role_lbl,
                "ligand_ccd": ccd,
                "ligand_chain": ch_id,
                "atom_id": aid,
                "isolated_sasa_A2": round(s_iso, 3),
                "bound_full_sasa_A2": round(s_full, 3),
                "bound_monomer_sasa_A2": round(s_mono, 3),
                "ablation_delta_A2": round(s_mono - s_full, 3),
                "exposed_pct": round((s_full / s_iso * 100.0) if s_iso > 0 else 0.0, 2),
            })

    df_sasa = pd.DataFrame(sasa_summary_rows)
    df_atoms = pd.DataFrame(atom_sasa_rows)
    df_contacts = pd.DataFrame(contact_rows)
    df_sasa.to_csv(BASE_DIR / "myh7_pdb_sasa_summary.csv", index=False)
    df_atoms.to_csv(BASE_DIR / "myh7_pdb_atom_sasa.csv", index=False)
    df_contacts.to_csv(BASE_DIR / "myh7_pdb_pocket_contacts.csv", index=False)

    print("[3/5] Quantifying ligand-free->ligand & WT->E525K conformational remodeling (incl. rigid-body converter check & WT apo IHM 8ACT)...")
    rmsd_31_full, shifts_31 = compute_ca_rmsd_pair(models["31GZ"], "A", models["31GY"], "A", (35, 780))
    rmsd_31_core, _ = compute_ca_rmsd_pair(models["31GZ"], "A", models["31GY"], "A", (35, 700))
    rmsd_31_conv, _ = compute_ca_rmsd_pair(models["31GZ"], "A", models["31GY"], "A", (710, 778))
    rmsd_37, shifts_37 = compute_ca_rmsd_pair(models["37PY"], "A", models["37QC"], "A")

    bh_8act = [k for k, v in ihm_roles["8ACT"].items() if "Blocked" in v][0]
    fh_8act = [k for k, v in ihm_roles["8ACT"].items() if "Free" in v][0]
    bh_9yp9 = [k for k, v in ihm_roles["9YP9"].items() if "Blocked" in v][0]
    fh_9yp9 = [k for k, v in ihm_roles["9YP9"].items() if "Free" in v][0]
    bh_37oa = [k for k, v in ihm_roles["37OA"].items() if "Blocked" in v][0]
    fh_37oa = [k for k, v in ihm_roles["37OA"].items() if "Free" in v][0]

    rmsd_8act_37oa_bh, _ = compute_ca_rmsd_pair(models["8ACT"], bh_8act, models["37OA"], bh_37oa)
    rmsd_8act_37oa_fh, _ = compute_ca_rmsd_pair(models["8ACT"], fh_8act, models["37OA"], fh_37oa)
    rmsd_9yp9_37oa_bh, _ = compute_ca_rmsd_pair(models["9YP9"], bh_9yp9, models["37OA"], bh_37oa)
    rmsd_9yp9_37oa_fh, _ = compute_ca_rmsd_pair(models["9YP9"], fh_9yp9, models["37OA"], fh_37oa)

    # Export 31GZ->31GY domain-decomposed static RMSDs directly into myh7_pdb_sasa_summary.csv as well
    df_sasa["apo_comparator_pdb"] = ""
    df_sasa["pair_ca_rmsd_full_35_780_A"] = np.nan
    df_sasa["pair_ca_rmsd_motor_core_35_700_A"] = np.nan
    df_sasa["pair_ca_rmsd_converter_710_778_A"] = np.nan
    mask_31gy = df_sasa["pdb_id"] == "31GY"
    df_sasa.loc[mask_31gy, "apo_comparator_pdb"] = "31GZ"
    df_sasa.loc[mask_31gy, "pair_ca_rmsd_full_35_780_A"] = rmsd_31_full
    df_sasa.loc[mask_31gy, "pair_ca_rmsd_motor_core_35_700_A"] = rmsd_31_core
    df_sasa.loc[mask_31gy, "pair_ca_rmsd_converter_710_778_A"] = rmsd_31_conv
    df_sasa.to_csv(BASE_DIR / "myh7_pdb_sasa_summary.csv", index=False)

    print(
        f"  31GZ(Mg.ADP.Pi)->31GY(2OW) C-alpha RMSD: full(35-780)={rmsd_31_full} A | "
        f"motor_core(35-700)={rmsd_31_core} A | internal_converter(710-778)={rmsd_31_conv} A"
    )
    print(
        f"  37PY(WT)->37QC(E525K)={rmsd_37} A | 8ACT(WT apo IHM)->37OA(E525K IHM) BH={rmsd_8act_37oa_bh} A, FH={rmsd_8act_37oa_fh} A | "
        f"9YP9(WT XB2 IHM)->37OA BH={rmsd_9yp9_37oa_bh} A, FH={rmsd_9yp9_37oa_fh} A"
    )

    print("[4/5] Running multi-chain IHM/ELC ablation across WT apo IHM (8ACT), WT XB2 IHM (9YP9), E525K apo IHM (37OA), and S1+ELC (37PY)...")
    resnums = sorted({rn for _, rn, _, _ in CURATED_VARIANTS})
    abl_8act_bh = compute_residue_ihm_ablation(models["8ACT"], bh_8act, resnums)
    abl_8act_fh = compute_residue_ihm_ablation(models["8ACT"], fh_8act, resnums)
    abl_9yp9_bh = compute_residue_ihm_ablation(models["9YP9"], bh_9yp9, resnums)
    abl_9yp9_fh = compute_residue_ihm_ablation(models["9YP9"], fh_9yp9, resnums)
    abl_37oa_bh = compute_residue_ihm_ablation(models["37OA"], bh_37oa, resnums)
    abl_37oa_fh = compute_residue_ihm_ablation(models["37OA"], fh_37oa, resnums)
    abl_37py_elc = compute_residue_ihm_ablation(models["37PY"], "A", resnums)

    var_rows = []
    for var_lbl, rn, pheno, region in CURATED_VARIANTS:
        d_xb2_8qyr, ca_xb2 = min_dist_res_to_lig(models["8QYR"], "B", rn, "XB2", 801)
        d_xb2_9yp9_bh, _ = min_dist_res_to_lig(models["9YP9"], bh_9yp9, rn, "XB2", 1402)
        d_6i6_9f6c, ca_6i6 = min_dist_res_to_lig(models["9F6C"], "A", rn, "6I6", 1003)
        d_2ow_31gy, ca_2ow_31 = min_dist_res_to_lig(models["31GY"], "A", rn, "2OW", 1204)
        d_2ow_8qyu, _ = min_dist_res_to_lig(models["8QYU"], "A", rn, "2OW", 908)

        var_rows.append({
            "variant": var_lbl,
            "resnum": rn,
            "canonical_phenotype": pheno,
            "structural_region": region,
            "min_dist_XB2_8QYR_A": d_xb2_8qyr,
            "ca_dist_XB2_8QYR_A": ca_xb2,
            "min_dist_XB2_9YP9_BH_A": d_xb2_9yp9_bh,
            "min_dist_6I6_9F6C_A": d_6i6_9f6c,
            "ca_dist_6I6_9F6C_A": ca_6i6,
            "min_dist_2OW_31GY_A": d_2ow_31gy,
            "ca_dist_2OW_31GY_A": ca_2ow_31,
            "min_dist_2OW_8QYU_A": d_2ow_8qyu,
            "ihm_8ACT_WT_apo_BH_delta_sasa_A2": abl_8act_bh[rn]["delta_sasa_buried_by_partners_A2"],
            "ihm_8ACT_WT_apo_BH_partner_dist_A": abl_8act_bh[rn]["min_dist_other_chain_A"],
            "ihm_8ACT_WT_apo_FH_delta_sasa_A2": abl_8act_fh[rn]["delta_sasa_buried_by_partners_A2"],
            "ihm_9YP9_BH_delta_sasa_A2": abl_9yp9_bh[rn]["delta_sasa_buried_by_partners_A2"],
            "ihm_9YP9_BH_partner_dist_A": abl_9yp9_bh[rn]["min_dist_other_chain_A"],
            "ihm_9YP9_FH_delta_sasa_A2": abl_9yp9_fh[rn]["delta_sasa_buried_by_partners_A2"],
            "ihm_37OA_E525K_BH_delta_sasa_A2": abl_37oa_bh[rn]["delta_sasa_buried_by_partners_A2"],
            "ihm_37OA_E525K_BH_partner_dist_A": abl_37oa_bh[rn]["min_dist_other_chain_A"],
            "ihm_37OA_E525K_FH_delta_sasa_A2": abl_37oa_fh[rn]["delta_sasa_buried_by_partners_A2"],
            "s1_elc_37PY_delta_sasa_A2": abl_37py_elc[rn]["delta_sasa_buried_by_partners_A2"],
            "ca_shift_31GZ_to_31GY_A": shifts_31.get(rn, np.nan),
            "ca_shift_37PY_to_37QC_A": shifts_37.get(rn, np.nan),
            "rmsd_31GZ_to_31GY_full_35_780_A": rmsd_31_full,
            "rmsd_31GZ_to_31GY_motor_core_35_700_A": rmsd_31_core,
            "rmsd_31GZ_to_31GY_converter_710_778_A": rmsd_31_conv,
            "rmsd_8ACT_to_37OA_BH_A": rmsd_8act_37oa_bh,
            "rmsd_8ACT_to_37OA_FH_A": rmsd_8act_37oa_fh,
            "rmsd_37PY_to_37QC_A": rmsd_37,
        })

    df_vars = pd.DataFrame(var_rows)
    df_vars.to_csv(BASE_DIR / "myh7_pdb_variants_distance.csv", index=False)

    print("[5/5] Computing cross-ligand pocket Jaccard overlap & printing summary tables...")
    p_xb2_8qyr = set(df_contacts[(df_contacts["pdb_id"] == "8QYR") & (df_contacts["same_chain_as_ligand"])]["resnum"])
    p_xb2_9yp9 = set(df_contacts[(df_contacts["pdb_id"] == "9YP9") & (df_contacts["ligand_chain"] == bh_9yp9) & (df_contacts["same_chain_as_ligand"])]["resnum"])
    p_6i6_9f6c = set(df_contacts[(df_contacts["pdb_id"] == "9F6C") & (df_contacts["ligand_chain"] == "A") & (df_contacts["same_chain_as_ligand"])]["resnum"])
    p_2ow_31gy = set(df_contacts[(df_contacts["pdb_id"] == "31GY") & (df_contacts["same_chain_as_ligand"])]["resnum"])
    p_2ow_8qyu = set(df_contacts[(df_contacts["pdb_id"] == "8QYU") & (df_contacts["ligand_chain"] == "A") & (df_contacts["same_chain_as_ligand"])]["resnum"])

    def jacc(s1: set, s2: set) -> Tuple[int, float]:
        inter = len(s1 & s2)
        union = len(s1 | s2)
        return inter, round(inter / union, 3) if union else 0.0

    print("\n=== POCKET CONTACT SETS (<= 4.0 A heavy-atom; protein + physiological cofactors only) ===")
    print(f"  XB2 (8QYR, n={len(p_xb2_8qyr)}): {sorted(p_xb2_8qyr)}")
    print(f"  XB2 (9YP9 BH, n={len(p_xb2_9yp9)}): {sorted(p_xb2_9yp9)}")
    print(f"  6I6 (9F6C A, n={len(p_6i6_9f6c)}): {sorted(p_6i6_9f6c)}")
    print(f"  2OW (31GY, n={len(p_2ow_31gy)}): {sorted(p_2ow_31gy)}")
    print(f"  2OW (8QYU A, n={len(p_2ow_8qyu)}): {sorted(p_2ow_8qyu)}")
    print("  Jaccard XB2(8QYR) vs 6I6(9F6C):", jacc(p_xb2_8qyr, p_6i6_9f6c))
    print("  Jaccard XB2(8QYR) vs 2OW(31GY):", jacc(p_xb2_8qyr, p_2ow_31gy))
    print("  Jaccard XB2(8QYR) vs 2OW(8QYU):", jacc(p_xb2_8qyr, p_2ow_8qyu))
    print("  Jaccard 6I6(9F6C) vs 2OW(31GY):", jacc(p_6i6_9f6c, p_2ow_31gy))

    print("\n=== LIGAND 160-POINT SHRAKE-RUPLEY SASA & MULTI-CHAIN ABLATION SUMMARY ===")
    print(df_sasa[["pdb_id", "assembly_role", "ligand_ccd", "ligand_mean_bfactor_A2", "isolated_sasa_A2", "bound_full_sasa_A2", "partner_ablation_delta_sasa_A2", "pocket_burial_pct", "n_pocket_residues_le4A", "top_exit_atom_ccd_id", "top_exit_atom_sasa_A2", "top_exit_atom_exposed_pct"]].to_string(index=False))

    print("\n=== VARIANT IHM ABLATION: WT APO (8ACT) vs WT+XB2 (9YP9) vs E525K APO (37OA) ===")
    print(df_vars[["variant", "canonical_phenotype", "min_dist_XB2_8QYR_A", "min_dist_XB2_9YP9_BH_A", "min_dist_6I6_9F6C_A", "ihm_8ACT_WT_apo_BH_delta_sasa_A2", "ihm_9YP9_BH_delta_sasa_A2", "ihm_37OA_E525K_BH_delta_sasa_A2", "ca_shift_31GZ_to_31GY_A"]].to_string(index=False))


if __name__ == "__main__":
    main()
