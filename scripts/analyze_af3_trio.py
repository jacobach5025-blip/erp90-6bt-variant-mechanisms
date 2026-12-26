#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Same-seed (1356536054) AF3 trio comparison across 20 models:
WT (5 models) vs ERp90 p.Ala180Gly (5), p.Asp564Gly (5) and p.Thr186Pro (5).

Inputs (AF3 outputs are NOT redistributed; re-obtainable from AlphaFold Server):
  <wt_dir>/fold_erfad_erp90_fad_ndp_npb29_model_{0..4}.cif
  <wt_dir>/fold_erfad_erp90_fad_ndp_npb29_summary_confidences_{0..4}.json
  <a180g_dir>/fold_erfad_erp90_a180g_fad_ndp_npb29_model_{0..4}.cif
  <d564g_dir>/fold_erfad_erp90_d564g_fad_ndp_npb29_model_{0..4}.cif
  <t186p_dir>/fold_erfad_erp90_t186p_fad_ndp_npb29_model_{0..4}.cif
(default: <workspace>/research/erfad-6bt/{af3,af3_a180g,af3_d564g,af3_t186p};
 override with --wt-dir / --a180g-dir / --d564g-dir / --t186p-dir)

Mature AF3 numbering: chain A = ERFAD (658 aa; UniProt = mature + 26),
chain B = ERp90 (798 aa; UniProt = mature + 27), C = NPB-29, D = FAD, E = NADPH.
Variant sites (mature -> UniProt): B:153 -> Ala180, B:159 -> Thr186, B:537 -> Asp564.

Outputs (package results/):
  af3_trio_comparison.json  20-model per-model metrics, per-variant paired comparisons,
                            C-alpha RMSD matrices, dihedral table, residue-identity checks,
                            honest-limitation text.
  af3_trio_comparison.csv   one row per model (20 rows), union of scalar metrics.
  af3_trio_summary.csv      per-variant WT vs variant summary (mean +/- SD [range], paired delta).
  af3_trio_twenty_models.csv  compact 20-model table (global ipTM, ERFAD-ERp90 ipTM,
                            ERFAD-FAD/NADPH ipTM, gate, FAD(N5)-NADPH(C4N), has_clash, ...).

Run:  python3 scripts/analyze_af3_trio.py
Deps: numpy only (+ structlib.py in this folder).
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import os
from pathlib import Path

import numpy as np

from structlib import parse_cif_atoms, build_atom_arrays, neighbor_pairs, dihedral

HERE = Path(__file__).resolve().parent
PKG = HERE.parent
WORKSPACE = PKG.parents[1]
RES = PKG / "results"

SEED = 1356536054
N_MODELS = 5
UPDATE_TS = os.environ.get("ERP90_UPDATE_TS") or "2026-12-26 17:30 KST"

WT = {"dir": "af3", "prefix": "fold_erfad_erp90_fad_ndp_npb29", "n_atoms": 12024}

# variant key -> run spec.  turns / domains are mature ERp90 residue ranges.
VARIANTS = {
    "A180G": {
        "dir": "af3_a180g", "prefix": "fold_erfad_erp90_a180g_fad_ndp_npb29",
        "res": 153, "uniprot": 180, "res_wt": "ALA", "res_mut": "GLY", "n_atoms": 12023,
        "domain": (104, 223), "domain_name": "Trx2", "turn": (144, 156), "turn_name": "H144-156",
        "distance_metric": "val111_min_dist",
    },
    "D564G": {
        "dir": "af3_d564g", "prefix": "fold_erfad_erp90_d564g_fad_ndp_npb29",
        "res": 537, "uniprot": 564, "res_wt": "ASP", "res_mut": "GLY", "n_atoms": 12020,
        "domain": (506, 695), "domain_name": "Trx5", "turn": (534, 544), "turn_name": "turn 534-544",
        "distance_metric": "d537_to_tyr533_oh_min",
    },
    "T186P": {
        "dir": "af3_t186p", "prefix": "fold_erfad_erp90_t186p_fad_ndp_npb29",
        "res": 159, "uniprot": 186, "res_wt": "THR", "res_mut": "PRO", "n_atoms": 12024,
        "domain": (104, 223), "domain_name": "Trx2", "turn": (155, 163), "turn_name": "turn 155-163",
        "distance_metric": "phi_159",
    },
}
VARIANT_ORDER = ["A180G", "D564G", "T186P"]
RUN_ORDER = ["WT", "A180G", "D564G", "T186P"]

GATE_ILE = ("A", 53)     # ERFAD UniProt Ile79 -> mature A:53
GATE_PHE = ("A", 372)    # ERFAD UniProt Phe398 -> mature A:372
INTERFACE_CUT = 4.5
CONTACT_CUT = 5.0
BACKBONE = ("N", "CA", "C", "O")
VAL111_SIDECHAIN = ("CB", "CG1", "CG2")
TRX2 = (104, 223)
TRX5 = (506, 695)
HELIX = (144, 156)
TURN534 = (534, 544)
TURN155 = (155, 163)
SITES = (153, 159, 537)          # the three variant sites (mature)
TYR533 = 533


# ------------------------------------------------------------------ geometry helpers
def _fit(P, Q):
    """Return (U, pc, qc) mapping P onto Q by Kabsch superposition."""
    pc = P.mean(0)
    qc = Q.mean(0)
    P0 = P - pc
    Q0 = Q - qc
    V, _, Wt = np.linalg.svd(P0.T @ Q0)
    d = np.sign(np.linalg.det(V @ Wt)) or 1.0
    U = V @ np.diag([1.0, 1.0, d]) @ Wt
    return U, pc, qc


def _apply(X, U, pc, qc):
    return (X - pc) @ U + qc


def _rmsd(P, Q):
    U, pc, qc = _fit(P, Q)
    return float(np.sqrt(((_apply(P, U, pc, qc) - Q) ** 2).sum(1).mean()))


def _superpose(P, Q):
    U, pc, qc = _fit(P, Q)
    Pp = _apply(P, U, pc, qc)
    return float(np.sqrt(((Pp - Q) ** 2).sum(1).mean())), Pp, U, pc, qc


def _ca(a, ch, lo=None, hi=None):
    m = (a["chain"] == ch) & (a["atom"] == "CA")
    if lo is not None:
        m &= (a["seq"] >= lo) & (a["seq"] <= hi)
    return a["xyz"][m]


def _res_idx(a, ch, seq):
    return np.where((a["chain"] == ch) & (a["seq"] == seq))[0]


def _atom_xyz(a, ch, seq, name):
    m = (a["chain"] == ch) & (a["seq"] == seq) & (a["atom"] == name)
    if not m.any():
        return None
    return a["xyz"][m][0]


def _min_pair(a, i1, i2):
    D = np.linalg.norm(a["xyz"][i1][:, None, :] - a["xyz"][i2][None, :, :], axis=2)
    k = np.unravel_index(int(np.argmin(D)), D.shape)
    return float(D[k]), str(a["atom"][i1[k[0]]]), str(a["atom"][i2[k[1]]])


def _dist(p, q):
    return float(np.linalg.norm(np.asarray(p) - np.asarray(q)))


def _uniprot(ch, seq):
    if ch == "A":
        return int(seq) + 26
    if ch == "B":
        return int(seq) + 27
    return None


def _tors(a, res):
    """Standard IUPAC backbone dihedrals of chain B residue `res`.

    phi   = C(i-1)-N(i)-CA(i)-C(i)
    psi   = N(i)-CA(i)-C(i)-N(i+1)
    omega = CA(i-1)-C(i-1)-N(i)-CA(i)   (peptide bond preceding residue i)
    """
    c_prev = _atom_xyz(a, "B", res - 1, "C")
    ca_prev = _atom_xyz(a, "B", res - 1, "CA")
    n = _atom_xyz(a, "B", res, "N")
    ca = _atom_xyz(a, "B", res, "CA")
    c = _atom_xyz(a, "B", res, "C")
    n_next = _atom_xyz(a, "B", res + 1, "N")
    phi = float(dihedral(c_prev, n, ca, c)) if c_prev is not None else None
    psi = float(dihedral(n, ca, c, n_next)) if n_next is not None else None
    omega = float(dihedral(ca_prev, c_prev, n, ca)) if ca_prev is not None else None
    return phi, psi, omega


def dihedral_reference(p0, p1, p2, p3):
    """Independent IUPAC torsion (Blondel & Karplus plane-normal formulation) for validation."""
    b1 = p1 - p0
    b2 = p2 - p1
    b3 = p3 - p2
    n1 = np.cross(b1, b2)
    n2 = np.cross(b2, b3)
    b2u = b2 / np.linalg.norm(b2)
    m1 = np.cross(n1, b2u)
    x = float(np.dot(n1, n2))
    y = float(np.dot(m1, n2))
    return -math.degrees(math.atan2(y, x))


def validate_dihedral_convention(a_wt_model0):
    """Sign/range verification of structlib.dihedral against an independent implementation
    and against the textbook alpha-helix (phi ~ -60 deg) sign convention."""
    rng = np.random.default_rng(1356536054)
    max_dev = 0.0
    for _ in range(200):
        p = rng.normal(size=(4, 3)) * 3.0
        d1 = float(dihedral(*p))
        d2 = dihedral_reference(*p)
        dev = abs((d1 - d2 + 180.0) % 360.0 - 180.0)
        max_dev = max(max_dev, dev)
    # alpha-helix H144-156 phi/psi in WT model_0
    phis, psis = [], []
    for r in range(HELIX[0] + 1, HELIX[1] - 1):
        phi, psi, _ = _tors(a_wt_model0, r)
        phis.append(phi)
        psis.append(psi)
    return {
        "reference": "independent plane-normal IUPAC torsion implementation (Blondel & Karplus 1996 formulation)",
        "random_triplets_tested": 200,
        "max_abs_deviation_deg": round(float(max_dev), 6),
        "agreement_within_1e-6": bool(max_dev < 1e-6),
        "helix_H144_156_WT_model0_phi_mean_deg": round(float(np.mean(phis)), 1),
        "helix_H144_156_WT_model0_psi_mean_deg": round(float(np.mean(psis)), 1),
        "helix_sign_check_passed": bool(np.mean(phis) < -40 and np.mean(psis) < -20),
        "convention": "IUPAC/IUB 1970: phi = C(i-1)-N(i)-CA(i)-C(i); psi = N(i)-CA(i)-C(i)-N(i+1); "
                      "right-handed alpha-helix gives phi ~ -60, psi ~ -45 (negative signs)",
    }


# ------------------------------------------------------------------ per-structure metrics
def analyse_model(a, conf, tag, model):
    """All scalar metrics for one of the 20 models (common to all runs)."""
    out = {"variant": tag, "model": model, "n_heavy_atoms": int(len(a["chain"]))}

    # ---- confidence (chain order A,B,C,D,E = ERFAD, ERp90, NPB-29, FAD, NADPH)
    cpi = conf["chain_pair_iptm"]
    cpp = conf["chain_pair_pae_min"]
    out.update({
        "iptm": conf.get("iptm"),
        "ptm": conf.get("ptm"),
        "ranking_score": conf.get("ranking_score"),
        "has_clash": conf.get("has_clash"),
        "fraction_disordered": conf.get("fraction_disordered"),
        "iptm_ERFAD_ERp90": cpi[0][1],
        "pae_min_ERFAD_ERp90": cpp[0][1],
        "iptm_ERFAD_FAD": cpi[0][3],
        "iptm_ERFAD_NADPH": cpi[0][4],
        "iptm_FAD_NADPH": cpi[3][4],
        "pae_min_FAD_NADPH": cpp[3][4],
    })

    p = a["plddt"]
    ca_all = a["atom"] == "CA"

    # ---- residue identity at the three variant sites (+ the Tyr533 / Phe506 caption check)
    ident = {}
    for s in SITES + (TYR533, 506):
        idx = _res_idx(a, "B", s)
        ident[f"B:{s}"] = {"comp": str(a["comp"][idx[0]]), "n_atoms": int(len(idx)),
                           "atoms": [str(x) for x in a["atom"][idx]]}
    out["residue_identity"] = ident

    # ---- pLDDT at the three variant sites (CA and residue mean) and regional means
    for s in SITES:
        idx = _res_idx(a, "B", s)
        mca = idx[a["atom"][idx] == "CA"]
        out[f"plddt_{s}_CA"] = round(float(p[mca[0]]), 2)
        out[f"plddt_{s}_mean"] = round(float(p[idx].mean()), 2)
    for key, lo, hi in (("plddt_Trx2_CA_mean", TRX2[0], TRX2[1]),
                        ("plddt_Trx5_CA_mean", TRX5[0], TRX5[1]),
                        ("plddt_H144_156_CA_mean", HELIX[0], HELIX[1]),
                        ("plddt_turn534_544_CA_mean", TURN534[0], TURN534[1]),
                        ("plddt_turn155_163_CA_mean", TURN155[0], TURN155[1])):
        m = ca_all & (a["chain"] == "B") & (a["seq"] >= lo) & (a["seq"] <= hi)
        out[key] = round(float(p[m].mean()), 2)
    out["plddt_ERp90_CA_mean"] = round(float(p[ca_all & (a["chain"] == "B")].mean()), 2)
    out["plddt_complex_mean"] = round(float(p.mean()), 2)

    # ---- contacts <= 5.0 A of each variant site (heavy atoms)
    for s in SITES:
        isx = _res_idx(a, "B", s)
        ia, ib, dd = neighbor_pairs(a["xyz"][isx], a["xyz"], CONTACT_CUT)
        partners = {}
        partner_atoms = set()
        for x, y, d in zip(ia, ib, dd):
            if y in set(isx.tolist()):
                continue
            ch = str(a["chain"][y])
            sq = int(a["seq"][y])
            key = (ch, sq) if sq >= 0 else (ch, str(a["comp"][y]))
            partner_atoms.add(int(y))
            cur = partners.get(key)
            if cur is None or float(d) < cur[1]:
                partners[key] = (str(a["atom"][y]), float(d))
        plist = []
        for key in partners:
            ch, sq = key
            if isinstance(sq, int):
                oth = _res_idx(a, ch, sq)
            else:
                oth = np.where((a["chain"] == ch) & (a["comp"] == sq))[0]
            dmin, an1, an2 = _min_pair(a, isx, oth)
            plist.append({"chain": ch, "mature": sq if isinstance(sq, int) else None,
                          "uniprot": _uniprot(ch, sq) if isinstance(sq, int) else None,
                          "resname": str(a["comp"][oth[0]]) if isinstance(sq, int) else str(sq),
                          "min_dist": round(dmin, 2), "pair": f"{an1}-{an2}"})
        plist.sort(key=lambda x: x["min_dist"])
        out[f"contacts_{s}_le5_res"] = len(plist)
        out[f"contacts_{s}_le5_atoms"] = len(partner_atoms)
        out[f"contacts_{s}_le5_partners"] = "; ".join(
            f"{x['chain']}:{x['mature']}{x['resname']} {x['min_dist']:.2f}" for x in plist)

    # ---- ERFAD <-> ERp90 interface (heavy atom <= 4.5 A; also <= 5.0 A)
    mB = a["chain"] == "B"
    mA = a["chain"] == "A"
    seqB = a["seq"][mB]
    seqA = a["seq"][mA]
    ia, ib, dd = neighbor_pairs(a["xyz"][mB], a["xyz"][mA], CONTACT_CUT)
    p45 = set()
    p50 = set()
    for x, y, d in zip(ia, ib, dd):
        pair = (int(seqB[x]), int(seqA[y]))
        p50.add(pair)
        if float(d) <= INTERFACE_CUT:
            p45.add(pair)
    B45 = sorted({q[0] for q in p45})
    A45 = sorted({q[1] for q in p45})
    out["interface_ERp90_residues_4.5A"] = len(B45)
    out["interface_ERFAD_residues_4.5A"] = len(A45)
    out["interface_residue_pairs_4.5A"] = len(p45)
    out["interface_ERp90_residues_5.0A"] = len({q[0] for q in p50})
    out["interface_Trx2_residues_4.5A"] = sum(1 for s in B45 if TRX2[0] <= s <= TRX2[1])
    out["interface_Trx5_residues_4.5A"] = sum(1 for s in B45 if TRX5[0] <= s <= TRX5[1])

    # ---- Gate Ile79-Phe398 (ERFAD UniProt; mature A:53 / A:372)
    g1 = _res_idx(a, GATE_ILE[0], GATE_ILE[1])
    g2 = _res_idx(a, GATE_PHE[0], GATE_PHE[1])
    dg, ga1, ga2 = _min_pair(a, g1, g2)
    out["gate_Ile79_Phe398_min_dist"] = round(dg, 2)
    out["gate_min_pair"] = f"{ga1}-{ga2}"
    cd1 = _atom_xyz(a, "A", GATE_ILE[1], "CD1")
    ce1 = _atom_xyz(a, "A", GATE_PHE[1], "CE1")
    out["gate_CD1_CE1_dist"] = round(_dist(cd1, ce1), 2) if cd1 is not None and ce1 is not None else None

    # ---- FAD(N5)-NADPH(C4N) and FAD(C4A)-NADPH(C4N)
    mD = a["chain"] == "D"
    mE = a["chain"] == "E"
    n5 = a["xyz"][np.where(mD & (a["atom"] == "N5"))[0][0]]
    c4n = a["xyz"][np.where(mE & (a["atom"] == "C4N"))[0][0]]
    c4a = a["xyz"][np.where(mD & (a["atom"] == "C4A"))[0][0]]
    out["FAD_N5_NADPH_C4N_dist"] = round(_dist(n5, c4n), 2)
    out["FAD_C4A_NADPH_C4N_dist"] = round(_dist(c4a, c4n), 2)

    # ---- each variant site -> FAD-C4a, ERFAD surface
    for s in SITES:
        isx = _res_idx(a, "B", s)
        out[f"res{s}_min_dist_to_FAD_C4A"] = round(float(np.linalg.norm(a["xyz"][isx] - c4a, axis=1).min()), 2)
        out[f"res{s}_min_dist_to_ERFAD"] = round(
            float(np.linalg.norm(a["xyz"][isx][:, None, :] - a["xyz"][mA][None, :, :], axis=2).min()), 2)

    # ---- A180G site: Val111 (B:111) geometry vs residue 153
    i153 = _res_idx(a, "B", 153)
    i111 = _res_idx(a, "B", 111)
    dmin, an1, an2 = _min_pair(a, i153, i111)
    out["val111_min_dist"] = round(dmin, 2)
    out["val111_min_pair"] = f"{an1}-{an2}"
    bb153 = i153[np.isin(a["atom"][i153], BACKBONE)]
    dbb, b1, b2 = _min_pair(a, bb153, i111)
    out["val111_min_dist_153backbone_to_val111"] = round(dbb, 2)
    out["val111_min_pair_153backbone"] = f"{b1}-{b2}"
    sc111 = i111[np.isin(a["atom"][i111], VAL111_SIDECHAIN)]
    dsc, s1, s2 = _min_pair(a, i153, sc111)
    out["val111_min_dist_to_111sidechain"] = round(dsc, 2)
    dbbs, x1, x2 = _min_pair(a, bb153, sc111)
    out["val111_min_dist_153backbone_to_111sidechain"] = round(dbbs, 2)
    ca153 = _atom_xyz(a, "B", 153, "CA")
    ca111 = _atom_xyz(a, "B", 111, "CA")
    cg2 = _atom_xyz(a, "B", 111, "CG2")
    out["CA_distance_153_111"] = round(_dist(ca153, ca111), 2)
    out["CG2val111_CA153_distance"] = round(_dist(cg2, ca153), 2)
    cb153 = _atom_xyz(a, "B", 153, "CB")
    out["CB153_CG2val111_distance"] = round(_dist(cb153, cg2), 2) if cb153 is not None else None
    out["val111_chi1_deg"] = round(float(dihedral(_atom_xyz(a, "B", 111, "N"), _atom_xyz(a, "B", 111, "CA"),
                                                   _atom_xyz(a, "B", 111, "CB"), _atom_xyz(a, "B", 111, "CG1"))), 1)
    hb = 0
    for i in range(HELIX[0], HELIX[1] - 3):
        oi = _atom_xyz(a, "B", i, "O")
        ni4 = _atom_xyz(a, "B", i + 4, "N")
        if oi is not None and ni4 is not None and _dist(oi, ni4) <= 3.5:
            hb += 1
    out["helix_144_156_hbond_proxy"] = hb

    # ---- D564G site: Tyr533 (mature B:533 = UniProt Tyr560) OH <-> residue 537 (mature B:537 = UniProt Asp564)
    i537 = _res_idx(a, "B", 537)
    oh_mask = (a["chain"] == "B") & (a["seq"] == TYR533) & (a["atom"] == "OH")
    oh_idx = np.where(oh_mask)[0]
    d537, p537a, p537b = _min_pair(a, i537, oh_idx)
    out["d537_to_tyr533_oh_min"] = round(d537, 2)
    out["d537_to_tyr533_oh_pair"] = f"{p537a}-{p537b}"
    ca537 = _atom_xyz(a, "B", 537, "CA")
    out["d537_CA_to_tyr533_oh"] = round(_dist(ca537, a["xyz"][oh_idx][0]), 2)
    nm537 = set(str(x) for x in a["atom"][i537])
    if "OD1" in nm537:   # WT-type Asp: carboxylate distances and the static controls
        od1 = _atom_xyz(a, "B", 537, "OD1")
        od2 = _atom_xyz(a, "B", 537, "OD2")
        cg = _atom_xyz(a, "B", 537, "CG")
        out["d537_OD1_to_tyr533_OH"] = round(_dist(od1, a["xyz"][oh_idx][0]), 2)
        out["d537_OD2_to_tyr533_OH"] = round(_dist(od2, a["xyz"][oh_idx][0]), 2)
        out["d537_CG_to_tyr533_OH"] = round(_dist(cg, a["xyz"][oh_idx][0]), 2)
        # static control 1 (brief): WT with OD1/OD2 deleted only (CG/CB remain) -> min distance to Tyr533 OH
        keep_od = i537[~np.isin(a["atom"][i537], ["OD1", "OD2"])]
        d_ctrl_od, c1, c2 = _min_pair(a, keep_od, oh_idx)
        out["d537_od_removed_ctrl_to_tyr533_oh"] = round(d_ctrl_od, 2)
        out["d537_od_removed_ctrl_pair"] = f"{c1}-{c2}"
        # static control 2: exact Gly substitution without relaxation = WT backbone N/CA/C/O only
        keep_bb = i537[np.isin(a["atom"][i537], BACKBONE)]
        d_ctrl_bb, b1n, b2n = _min_pair(a, keep_bb, oh_idx)
        out["d537_backbone_ctrl_to_tyr533_oh"] = round(d_ctrl_bb, 2)
        out["d537_backbone_ctrl_pair"] = f"{b1n}-{b2n}"
    else:
        for k in ("d537_OD1_to_tyr533_OH", "d537_OD2_to_tyr533_OH", "d537_CG_to_tyr533_OH",
                  "d537_od_removed_ctrl_to_tyr533_oh", "d537_backbone_ctrl_to_tyr533_oh"):
            out[k] = None

    # ---- T186P site: standard IUPAC phi/psi of residues 158 & 159, omega 159
    for r in (158, 159):
        phi, psi, om = _tors(a, r)
        out[f"phi_{r}"] = round(phi, 1)
        out[f"psi_{r}"] = round(psi, 1)
        if r == 159:
            out["omega_159"] = round(om, 1)
    comp159 = str(a["comp"][_res_idx(a, "B", 159)[0]])
    out["res159_comp"] = comp159
    if comp159 == "PRO":
        n159 = _atom_xyz(a, "B", 159, "N")
        cd159 = _atom_xyz(a, "B", 159, "CD")
        out["pro159_N_CD_dist"] = round(_dist(n159, cd159), 2)   # ring-closure (peptide bond) check, ideal 1.47 A
    else:
        out["pro159_N_CD_dist"] = None

    return out


# ------------------------------------------------------------------ pairwise comparison
def load_models(directory: Path, prefix: str, tag: str):
    parsed = []
    for i in range(N_MODELS):
        cif = directory / f"{prefix}_model_{i}.cif"
        conf = directory / f"{prefix}_summary_confidences_{i}.json"
        if not cif.exists():
            raise FileNotFoundError(f"missing {cif}")
        arr = build_atom_arrays(parse_cif_atoms(str(cif)))
        metrics = analyse_model(arr, json.loads(Path(conf).read_text()), tag, i)
        parsed.append({"metrics": metrics, "arr": arr, "model": i})
    return parsed


def pairwise_matrices(wt, mut, spec):
    dom = spec["domain"]
    turn = spec["turn"]
    keys = ["ERp90_CA_global", "ERFAD_CA_global", "domain_local_CA", "turn_CA_domainframe", "turn_CA_self"]
    mats = {k: np.zeros((N_MODELS, N_MODELS)) for k in keys}
    for j in range(N_MODELS):
        for i in range(N_MODELS):
            w = wt[i]["arr"]
            m = mut[j]["arr"]
            mats["ERp90_CA_global"][j, i] = _rmsd(_ca(w, "B"), _ca(m, "B"))
            mats["ERFAD_CA_global"][j, i] = _rmsd(_ca(w, "A"), _ca(m, "A"))
            P = _ca(w, "B", *dom)
            Q = _ca(m, "B", *dom)
            r, _, U, pc, qc = _superpose(P, Q)
            mats["domain_local_CA"][j, i] = r
            Tw = _ca(w, "B", *turn)
            Tm = _ca(m, "B", *turn)
            mats["turn_CA_domainframe"][j, i] = float(np.sqrt(((_apply(Tw, U, pc, qc) - Tm) ** 2).sum(1).mean()))
            mats["turn_CA_self"][j, i] = _rmsd(Tw, Tm)
    return mats


def within_run(arrs):
    """Within-run pairwise C-alpha RMSD (off-diagonal, 10 pairs) = ensemble conformational heterogeneity.

    Provides the null distribution for every between-run (variant vs WT) local metric:
    Trx2 and Trx5 local CA RMSD, the three turn windows in their domain frames, and the
    per-residue CA displacement of B:153 / B:159 (Trx2 frame) and B:537 (Trx5 frame).
    """
    out = {}
    for key, ch in (("ERp90_CA_global", "B"), ("ERFAD_CA_global", "A")):
        vals = []
        for i in range(N_MODELS):
            for j in range(i + 1, N_MODELS):
                vals.append(_rmsd(_ca(arrs[i]["arr"], ch), _ca(arrs[j]["arr"], ch)))
        out[key] = mean_sd(vals)
    specs = (("Trx2", TRX2, "H144_156_CA_Trx2frame", HELIX, "res153_CA_disp_Trx2", 153),
             ("Trx2", TRX2, "turn155_163_CA_Trx2frame", TURN155, "res159_CA_disp_Trx2", 159),
             ("Trx5", TRX5, "turn534_544_CA_Trx5frame", TURN534, "res537_CA_disp_Trx5", 537))
    seen = set()
    for dom_name, dom, turn_key, turn, res_key, res in specs:
        vdom, vturn, vres = [], [], []
        for i in range(N_MODELS):
            for j in range(i + 1, N_MODELS):
                w = arrs[i]["arr"]
                m = arrs[j]["arr"]
                P = _ca(w, "B", *dom)
                Q = _ca(m, "B", *dom)
                r, _, U, pc, qc = _superpose(P, Q)
                vdom.append(r)
                Tw = _ca(w, "B", *turn)
                Tm = _ca(m, "B", *turn)
                vturn.append(float(np.sqrt(((_apply(Tw, U, pc, qc) - Tm) ** 2).sum(1).mean())))
                a0 = _atom_xyz(w, "B", res, "CA")
                a1 = _atom_xyz(m, "B", res, "CA")
                vres.append(_dist(_apply(a0[None, :], U, pc, qc)[0], a1))
        if dom_name not in seen:
            out[f"{dom_name}_local_CA"] = mean_sd(vdom)
            seen.add(dom_name)
        out[turn_key] = mean_sd(vturn)
        out[res_key] = mean_sd(vres)
    return out


def _bb_displacements(w, m, U, pc, qc, seq):
    """Backbone (N,CA,C,O) displacement of one ERp90 residue after a domain-frame superposition."""
    ds = []
    for n in BACKBONE:
        a0 = _atom_xyz(w, "B", seq, n)
        a1 = _atom_xyz(m, "B", seq, n)
        if a0 is None or a1 is None:
            continue
        ds.append(_dist(_apply(a0[None, :], U, pc, qc)[0], a1))
    return ds


def matched_pair_metrics(wt_model, mut_model, spec):
    """Paired geometric deltas after (a) domain-frame and (b) global ERp90 CA superposition."""
    w = wt_model["arr"]
    m = mut_model["arr"]
    wm = wt_model["metrics"]
    mm = mut_model["metrics"]
    dom = spec["domain"]
    turn = spec["turn"]
    res = spec["res"]
    out = {}

    # global frames
    out["ERp90_CA_global_rmsd"] = round(_rmsd(_ca(w, "B"), _ca(m, "B")), 3)
    out["ERFAD_CA_global_rmsd"] = round(_rmsd(_ca(w, "A"), _ca(m, "A")), 3)

    # domain-frame superposition
    P = _ca(w, "B", *dom)
    Q = _ca(m, "B", *dom)
    r, _, U, pc, qc = _superpose(P, Q)
    out["domain_local_CA_rmsd"] = round(r, 3)
    Tw = _ca(w, "B", *turn)
    Tm = _ca(m, "B", *turn)
    out["turn_CA_rmsd_domainframe"] = round(
        float(np.sqrt(((_apply(Tw, U, pc, qc) - Tm) ** 2).sum(1).mean())), 3)
    out["turn_CA_rmsd_self"] = round(_rmsd(Tw, Tm), 3)

    # per-residue CA displacement inside the turn (domain frame)
    seqs = list(range(turn[0], turn[1] + 1))
    disp = []
    for s in seqs:
        a0 = _atom_xyz(w, "B", s, "CA")
        a1 = _atom_xyz(m, "B", s, "CA")
        disp.append(round(_dist(_apply(a0[None, :], U, pc, qc)[0], a1), 3))
    out["turn_residue_CA_disp"] = "; ".join(f"{s}:{d:.2f}" for s, d in zip(seqs, disp))
    out["turn_max_CA_disp"] = round(max(disp), 3)

    # variant residue motion in the domain frame
    ca0 = _atom_xyz(w, "B", res, "CA")
    ca1 = _atom_xyz(m, "B", res, "CA")
    out["res_CA_disp_domainframe"] = round(_dist(_apply(ca0[None, :], U, pc, qc)[0], ca1), 3)
    bbd = _bb_displacements(w, m, U, pc, qc, res)
    out["res_backbone_rmsd_domainframe"] = round(float(np.sqrt(np.mean(np.square(bbd)))), 3)

    # per-residue pLDDT delta at the variant site
    out[f"delta_plddt_{res}_CA"] = round(mm[f"plddt_{res}_CA"] - wm[f"plddt_{res}_CA"], 2)

    if spec["res"] == 153:
        # Val111 motion (Trx2 frame) — same definitions as scripts/analyze_af3_a180g.py
        def delta_pairs(seq, names):
            ds = []
            for n in names:
                a0 = _atom_xyz(w, "B", seq, n)
                a1 = _atom_xyz(m, "B", seq, n)
                if a0 is None or a1 is None:
                    continue
                ds.append(_dist(_apply(a0[None, :], U, pc, qc)[0], a1))
            return ds
        d_ca111 = delta_pairs(111, ("CA",))[0]
        bb111 = delta_pairs(111, BACKBONE)
        sc111 = delta_pairs(111, VAL111_SIDECHAIN)
        out["val111_CA_disp"] = round(d_ca111, 3)
        out["val111_backbone_rmsd"] = round(float(np.sqrt(np.mean(np.square(bb111)))), 3)
        out["val111_sidechain_rmsd"] = round(float(np.sqrt(np.mean(np.square(sc111)))), 3)
        cw = np.mean([_atom_xyz(w, "B", 111, n) for n in VAL111_SIDECHAIN], axis=0)
        cm = np.mean([_atom_xyz(m, "B", 111, n) for n in VAL111_SIDECHAIN], axis=0)
        out["val111_sidechain_centroid_disp"] = round(_dist(_apply(cw[None, :], U, pc, qc)[0], cm), 3)
        out["delta_val111_min_dist"] = round(mm["val111_min_dist"] - wm["val111_min_dist"], 2)
        out["relaxation_delta_vs_CB_deleted_WT"] = round(
            mm["val111_min_dist"] - wm["val111_min_dist_153backbone_to_val111"], 2)
        out["delta_val111_chi1_deg"] = round(mm["val111_chi1_deg"] - wm["val111_chi1_deg"], 1)

    if spec["res"] == 537:
        oh0 = _atom_xyz(w, "B", TYR533, "OH")
        oh1 = _atom_xyz(m, "B", TYR533, "OH")
        out["tyr533_OH_disp_domainframe"] = round(_dist(_apply(oh0[None, :], U, pc, qc)[0], oh1), 3)
        out["delta_d537_min_vs_WT"] = round(mm["d537_to_tyr533_oh_min"] - wm["d537_to_tyr533_oh_min"], 2)
        out["delta_d537_min_vs_OD_removed_ctrl"] = round(
            mm["d537_to_tyr533_oh_min"] - wm["d537_od_removed_ctrl_to_tyr533_oh"], 2)
        out["delta_d537_min_vs_backbone_ctrl"] = round(
            mm["d537_to_tyr533_oh_min"] - wm["d537_backbone_ctrl_to_tyr533_oh"], 2)
        out["delta_d537_CA_to_tyr533_oh_vs_WT"] = round(mm["d537_CA_to_tyr533_oh"] - wm["d537_CA_to_tyr533_oh"], 2)

    if spec["res"] == 159:
        for k in ("phi_158", "psi_158", "phi_159", "psi_159"):
            out[f"delta_{k}"] = round(mm[k] - wm[k], 1)
        # circular difference for a peptide-bond torsion that sits near +/-180 deg
        d_om = (mm["omega_159"] - wm["omega_159"] + 180.0) % 360.0 - 180.0
        out["delta_omega_159"] = round(d_om, 1)

    return out


# ------------------------------------------------------------------ aggregation
def mean_sd(vals):
    v = [float(x) for x in vals if x is not None and not (isinstance(x, float) and math.isnan(x))]
    if not v:
        return None
    n = len(v)
    mean = sum(v) / n
    sd = (sum((x - mean) ** 2 for x in v) / (n - 1)) ** 0.5 if n > 1 else 0.0
    return {"n": n, "mean": round(mean, 3), "sd": round(sd, 3),
            "min": round(min(v), 3), "max": round(max(v), 3),
            "values": [round(x, 3) for x in v]}


SCALAR_KEYS = [
    "iptm", "ptm", "ranking_score", "iptm_ERFAD_ERp90", "pae_min_ERFAD_ERp90",
    "iptm_ERFAD_FAD", "iptm_ERFAD_NADPH", "iptm_FAD_NADPH", "pae_min_FAD_NADPH", "has_clash",
    "plddt_153_CA", "plddt_153_mean", "plddt_159_CA", "plddt_159_mean", "plddt_537_CA", "plddt_537_mean",
    "plddt_Trx2_CA_mean", "plddt_Trx5_CA_mean", "plddt_H144_156_CA_mean", "plddt_turn534_544_CA_mean",
    "plddt_turn155_163_CA_mean", "plddt_ERp90_CA_mean", "plddt_complex_mean",
    "contacts_153_le5_res", "contacts_153_le5_atoms", "contacts_159_le5_res", "contacts_159_le5_atoms",
    "contacts_537_le5_res", "contacts_537_le5_atoms",
    "interface_ERp90_residues_4.5A", "interface_ERFAD_residues_4.5A", "interface_residue_pairs_4.5A",
    "interface_ERp90_residues_5.0A", "interface_Trx2_residues_4.5A", "interface_Trx5_residues_4.5A",
    "gate_Ile79_Phe398_min_dist", "gate_CD1_CE1_dist",
    "FAD_N5_NADPH_C4N_dist", "FAD_C4A_NADPH_C4N_dist",
    "res153_min_dist_to_FAD_C4A", "res153_min_dist_to_ERFAD",
    "res159_min_dist_to_FAD_C4A", "res159_min_dist_to_ERFAD",
    "res537_min_dist_to_FAD_C4A", "res537_min_dist_to_ERFAD",
    "val111_min_dist", "val111_min_dist_153backbone_to_val111", "val111_min_dist_to_111sidechain",
    "val111_min_dist_153backbone_to_111sidechain", "CA_distance_153_111", "CG2val111_CA153_distance",
    "CB153_CG2val111_distance", "val111_chi1_deg", "helix_144_156_hbond_proxy",
    "d537_to_tyr533_oh_min", "d537_CA_to_tyr533_oh", "d537_OD1_to_tyr533_OH", "d537_OD2_to_tyr533_OH",
    "d537_CG_to_tyr533_OH", "d537_od_removed_ctrl_to_tyr533_oh", "d537_backbone_ctrl_to_tyr533_oh",
    "phi_158", "psi_158", "phi_159", "psi_159", "omega_159", "pro159_N_CD_dist",
]

PAIR_KEYS = [
    "ERp90_CA_global_rmsd", "ERFAD_CA_global_rmsd", "domain_local_CA_rmsd",
    "turn_CA_rmsd_domainframe", "turn_CA_rmsd_self", "turn_max_CA_disp",
    "res_CA_disp_domainframe", "res_backbone_rmsd_domainframe", "delta_plddt_153_CA",
    "delta_plddt_159_CA", "delta_plddt_537_CA",
    "val111_CA_disp", "val111_backbone_rmsd", "val111_sidechain_rmsd", "val111_sidechain_centroid_disp",
    "delta_val111_min_dist", "relaxation_delta_vs_CB_deleted_WT", "delta_val111_chi1_deg",
    "tyr533_OH_disp_domainframe", "delta_d537_min_vs_WT", "delta_d537_min_vs_OD_removed_ctrl",
    "delta_d537_min_vs_backbone_ctrl", "delta_d537_CA_to_tyr533_oh_vs_WT",
    "delta_phi_158", "delta_psi_158", "delta_phi_159", "delta_psi_159", "delta_omega_159",
]

TWENTY_COLS = ["variant", "model", "iptm", "iptm_ERFAD_ERp90", "pae_min_ERFAD_ERp90",
               "iptm_ERFAD_FAD", "iptm_ERFAD_NADPH", "iptm_FAD_NADPH",
               "gate_Ile79_Phe398_min_dist", "FAD_N5_NADPH_C4N_dist", "FAD_C4A_NADPH_C4N_dist",
               "has_clash", "interface_ERp90_residues_4.5A", "interface_ERFAD_residues_4.5A",
               "plddt_153_CA", "plddt_159_CA", "plddt_537_CA"]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--wt-dir", default=None)
    ap.add_argument("--a180g-dir", default=None)
    ap.add_argument("--d564g-dir", default=None)
    ap.add_argument("--t186p-dir", default=None)
    ap.add_argument("--out-dir", default=str(RES))
    args = ap.parse_args()

    dirs = {}
    for tag, spec in (("WT", WT), ("A180G", VARIANTS["A180G"]), ("D564G", VARIANTS["D564G"]), ("T186P", VARIANTS["T186P"])):
        opt = {"WT": args.wt_dir, "A180G": args.a180g_dir, "D564G": args.d564g_dir, "T186P": args.t186p_dir}[tag]
        cands = [Path(opt)] if opt else [
            PKG / spec["dir"], PKG.parent / spec["dir"], WORKSPACE / "research" / "erfad-6bt" / spec["dir"]]
        d = next((p for p in cands if (p / f"{spec['prefix']}_model_0.cif").exists()), None)
        if d is None:
            raise SystemExit(f"AF3 directory for {tag} not found (tried {cands}); use --{tag.lower()}-dir")
        dirs[tag] = d
        print(f"{tag:5s} dir: {d}")

    # ---- load all 20 models
    runs = {}
    for tag in RUN_ORDER:
        spec = WT if tag == "WT" else VARIANTS[tag]
        runs[tag] = load_models(dirs[tag], spec["prefix"], tag)

    # ---- identity assertions (resn-verified): residue 533 is TYR (UniProt Tyr560), 506 is PHE (UniProt 533)
    ident_checks = {}
    for tag in RUN_ORDER:
        for m in runs[tag]:
            ident = m["metrics"]["residue_identity"]
            assert ident["B:533"]["comp"] == "TYR", f"{tag} model {m['model']}: B:533 is {ident['B:533']['comp']}"
            assert ident["B:506"]["comp"] == "PHE", f"{tag} model {m['model']}: B:506 is {ident['B:506']['comp']}"
            res = None if tag == "WT" else VARIANTS[tag]["res"]
            exp = None if tag == "WT" else VARIANTS[tag]["res_mut"]
            want = {153: "ALA", 159: "THR", 537: "ASP"}
            if res is not None:
                want[res] = exp
            for s in SITES:
                got = ident[f"B:{s}"]["comp"]
                assert got == want[s], f"{tag} model {m['model']}: B:{s}={got}, expected {want[s]}"
    ident_checks = {
        "B:533": {"comp_all_20_models": "TYR", "uniprot": 560,
                  "note": "mature B:533 TYR = UniProt Tyr560; B:506 is PHE (UniProt Phe533) — do not confuse"},
        "B:506": {"comp_all_20_models": "PHE", "uniprot": 533,
                  "note": "first residue of Trx5 (mature 506 = UniProt 533) is PHE, not Tyr"},
        "variant_sites": {
            "B:153": {"WT": "ALA", "A180G": "GLY", "uniprot": 180},
            "B:159": {"WT": "THR", "T186P": "PRO", "uniprot": 186},
            "B:537": {"WT": "ASP", "D564G": "GLY", "uniprot": 564},
        },
        "assertions_passed": True,
    }

    # ---- dihedral convention validation (using WT model_0)
    dih_check = validate_dihedral_convention(runs["WT"][0]["arr"])
    if not (dih_check["agreement_within_1e-6"] and dih_check["helix_sign_check_passed"]):
        raise SystemExit("dihedral convention validation failed: " + json.dumps(dih_check))

    # ---- per-variant comparisons against WT
    comp = {}
    for vkey in VARIANT_ORDER:
        spec = VARIANTS[vkey]
        wt = runs["WT"]
        mut = runs[vkey]
        mats = pairwise_matrices(wt, mut, spec)
        best_erp = [int(np.argmin(mats["ERp90_CA_global"][j])) for j in range(N_MODELS)]
        best_dom = [int(np.argmin(mats["domain_local_CA"][j])) for j in range(N_MODELS)]
        matched = []
        for j in range(N_MODELS):
            i = best_erp[j]
            row = {"variant": vkey, "model": j, "WT_bestmatch_model": i,
                   "WT_bestmatch_model_by_domain": best_dom[j],
                   "ERp90_CA_global_rmsd": round(float(mats["ERp90_CA_global"][j, i]), 3),
                   "ERFAD_CA_global_rmsd": round(float(mats["ERFAD_CA_global"][j, i]), 3),
                   "domain_local_CA_rmsd": round(float(mats["domain_local_CA"][j, i]), 3),
                   "turn_CA_rmsd_domainframe": round(float(mats["turn_CA_domainframe"][j, i]), 3),
                   "turn_CA_rmsd_self": round(float(mats["turn_CA_self"][j, i]), 3)}
            row.update(matched_pair_metrics(wt[i], mut[j], spec))
            matched.append(row)

        summary = {}
        for k in SCALAR_KEYS:
            wvals = [m["metrics"].get(k) for m in wt]
            mvals = [m["metrics"].get(k) for m in mut]
            if all(v is None for v in wvals + mvals):
                continue
            ent = {"WT": mean_sd(wvals), vkey: mean_sd(mvals)}
            if ent["WT"] and ent[vkey]:
                ent["unpaired_delta_mean"] = round(ent[vkey]["mean"] - ent["WT"]["mean"], 3)
                d = [round(mut[j]["metrics"][k] - wt[best_erp[j]]["metrics"][k], 3)
                     for j in range(N_MODELS)
                     if mut[j]["metrics"].get(k) is not None and wt[best_erp[j]]["metrics"].get(k) is not None]
                ent["paired_delta_bestmatch"] = mean_sd(d)
            summary[k] = ent
        # circular difference for the peptide-bond torsion omega_159 (sits near +/-180 deg)
        if "omega_159" in summary and summary["omega_159"]["WT"] and summary["omega_159"].get(vkey):
            summary["omega_159"]["unpaired_delta_mean"] = round(
                (summary["omega_159"][vkey]["mean"] - summary["omega_159"]["WT"]["mean"] + 180.0) % 360.0 - 180.0, 3)
        for k in PAIR_KEYS:
            vals = [r.get(k) for r in matched]
            if all(v is None for v in vals):
                continue
            summary[f"matched__{k}"] = mean_sd(vals)
        # circular omega paired delta (same values as matched__delta_omega_159)
        if "omega_159" in summary and "matched__delta_omega_159" in summary:
            summary["omega_159"]["paired_delta_bestmatch"] = summary["matched__delta_omega_159"]
        # transparency blocks
        same = {k: mean_sd([mats[k][j, j] for j in range(N_MODELS)]) for k in mats}
        allpairs = {k: mean_sd([mats[k][j, i] for j in range(N_MODELS) for i in range(N_MODELS)]) for k in mats}
        comp[vkey] = {
            "spec": {"res": spec["res"], "uniprot": spec["uniprot"], "domain": spec["domain_name"],
                     "domain_range": list(spec["domain"]), "turn": spec["turn_name"],
                     "turn_range": list(spec["turn"]), "n_heavy_atoms": spec["n_atoms"]},
            "best_match_wt_by_ERp90_global": best_erp,
            "best_match_wt_by_domain_local": best_dom,
            "matched_pairs": matched,
            "summary": summary,
            "pairwise_rmsd": {
                "rows": f"{vkey} model 0-4", "cols": "WT model 0-4",
                **{k: [[round(float(x), 3) for x in row] for row in mats[k]] for k in mats},
                "same_index": same,
                "all_25_pairs_stats": allpairs,
            },
        }

    # ---- within-run heterogeneity (WT + 3 variants) = null distribution for local motion
    within = {tag: within_run(runs[tag]) for tag in RUN_ORDER}

    # ---- T186P proline geometry check (phi in the expected Pro region; trans peptide bond; ring closed)
    t_sum = comp["T186P"]["summary"]
    phi_t = t_sum["phi_159"]["T186P"]
    psi_t = t_sum["psi_159"]["T186P"]
    om_t = t_sum["omega_159"]["T186P"]
    ncd_t = t_sum["pro159_N_CD_dist"]["T186P"]
    om_abs_min = min(abs(abs(t["metrics"]["omega_159"]) - 180.0) for t in runs["T186P"])
    pro_check = {
        "phi_159_T186P_mean_deg": phi_t["mean"],
        "phi_159_T186P_range_deg": [phi_t["min"], phi_t["max"]],
        "expected_proline_phi_region_deg": [-85.0, -45.0],
        "phi_within_expected_proline_region": bool(-85.0 <= phi_t["mean"] <= -45.0
                                                   and -85.0 <= phi_t["min"] and phi_t["max"] <= -45.0),
        "psi_159_T186P_mean_deg": psi_t["mean"],
        "phi_159_WT_mean_deg": t_sum["phi_159"]["WT"]["mean"],
        "psi_159_WT_mean_deg": t_sum["psi_159"]["WT"]["mean"],
        "omega_159_T186P_mean_deg": om_t["mean"],
        "omega_159_T186P_min_abs_dev_from_180_deg": round(float(om_abs_min), 1),
        "peptide_bond_trans": bool(om_abs_min < 20.0),
        "pro159_N_CD_dist_mean_A": ncd_t["mean"],
        "pro159_N_CD_dist_range_A": [ncd_t["min"], ncd_t["max"]],
        "ideal_peptide_N_CD_A": 1.47,
        "proline_ring_closed": bool(1.35 <= ncd_t["min"] and ncd_t["max"] <= 1.60),
    }

    # ---- 20-model table
    twenty = []
    for tag in RUN_ORDER:
        for m in runs[tag]:
            metrics = m["metrics"]
            twenty.append({k: metrics.get(k) for k in TWENTY_COLS})

    # ---- consistency check against v1.1.0 A180G result file (if present)
    consistency = {}
    old_path = RES / "af3_a180g_comparison.json"
    if old_path.exists():
        old = json.loads(old_path.read_text())
        s_old = old["summary"]
        s_new = comp["A180G"]["summary"]
        for k, tol in (("val111_min_dist", 0.011), ("val111_min_dist_153backbone_to_val111", 0.011),
                       ("plddt_153_CA", 0.011), ("interface_ERp90_residues_4.5A", 0.01),
                       ("gate_Ile79_Phe398_min_dist", 0.011), ("FAD_N5_NADPH_C4N_dist", 0.011)):
            oldk = {"plddt_153_CA": "plddt_res153_CA"}.get(k, k)
            a = s_old[oldk]["A180G"]["mean"]
            b = s_new[k]["A180G"]["mean"]
            consistency[k] = {"v1.1.0_mean": a, "trio_mean": b, "abs_diff": round(abs(a - b), 4),
                              "match": bool(abs(a - b) <= tol)}
        for k in ("Trx2_CA_local_rmsd", "H144_156_CA_Trx2frame_rmsd"):
            a = s_old["matched__" + k]["mean"]
            b = s_new["matched__" + {"Trx2_CA_local_rmsd": "domain_local_CA_rmsd",
                                     "H144_156_CA_Trx2frame_rmsd": "turn_CA_rmsd_domainframe"}[k]]["mean"]
            consistency[k] = {"v1.1.0_mean": a, "trio_mean": b, "abs_diff": round(abs(a - b), 4),
                              "match": bool(abs(a - b) <= 0.002)}
        for k in ("val111_CA_disp_Trx2", "val111_sidechain_rmsd_Trx2"):
            a = s_old["matched__" + k]["mean"]
            b = s_new["matched__" + {"val111_CA_disp_Trx2": "val111_CA_disp",
                                     "val111_sidechain_rmsd_Trx2": "val111_sidechain_rmsd"}[k]]["mean"]
            consistency[k] = {"v1.1.0_mean": a, "trio_mean": b, "abs_diff": round(abs(a - b), 4),
                              "match": bool(abs(a - b) <= 0.002)}
        consistency["all_match"] = all(v["match"] for v in consistency.values())

    result = {
        "meta": {
            "title": "ERp90 (TXNDC16) 6-BT GWAS variants: same-seed (1356536054) AF3 trio comparison, "
                     "20 models (WT 5 + A180G 5 + D564G 5 + T186P 5)",
            "script": "scripts/analyze_af3_trio.py",
            "seed": SEED,
            "update": UPDATE_TS,
            "n_models": N_MODELS * 4,
            "dirs": {k: str(v) for k, v in dirs.items()},
            "variants": {"A180G": {"mature": 153, "uniprot": 180, "rsid": "rs117463339"},
                         "D564G": {"mature": 537, "uniprot": 564, "rsid": "rs61744423"},
                         "T186P": {"mature": 159, "uniprot": 186, "rsid": "rs141268117"}},
            "numbering": "mature AF3 numbering; ERp90 UniProt = mature + 27 (Ala180=B:153, Thr186=B:159, "
                         "Asp564=B:537, Tyr560=B:533, Phe533=B:506); ERFAD UniProt = mature + 26 "
                         "(gate Ile79/Phe398 = A:53/A:372)",
            "definitions": {
                "val111_min_dist": "A180G: minimum heavy-atom distance between B:153 and B:111 Val",
                "val111_min_dist_153backbone_to_val111": "A180G: B:153 backbone N/CA/C/O -> Val111 heavy atoms "
                                                          "(= exact static Cbeta-deleted control for WT Ala153)",
                "relaxation_delta_vs_CB_deleted_WT": "A180G val111_min_dist minus WT Cbeta-deleted control",
                "d537_to_tyr533_oh_min": "D564G: minimum heavy-atom distance between residue B:537 and TYR B:533 OH "
                                         "(B:533 = UniProt Tyr560)",
                "d537_od_removed_ctrl_to_tyr533_oh": "WT static control: WT Asp537 with OD1/OD2 deleted (CG/CB kept) "
                                                    "-> Tyr533 OH minimum distance",
                "d537_backbone_ctrl_to_tyr533_oh": "WT static control: WT residue 537 backbone N/CA/C/O only "
                                                  "(= exact Gly substitution without relaxation) -> Tyr533 OH",
                "phi_159 / psi_159": "standard IUPAC backbone dihedrals of B:159 (Thr in WT; Pro in T186P): "
                                     "phi = C(158)-N(159)-CA(159)-C(159); psi = N(159)-CA(159)-C(159)-N(160)",
                "domain_local_CA_rmsd": "C-alpha RMSD after Kabsch superposition on the variant's thioredoxin domain "
                                        "(Trx2 104-223 for A180G/T186P; Trx5 506-695 for D564G)",
                "turn_CA_rmsd_domainframe": "C-alpha RMSD of the local turn/helix in that domain frame "
                                            "(H144-156 / turn 534-544 / turn 155-163)",
                "matched_pair": "for each variant model j, the WT model i (0-4) with the smallest global ERp90 "
                                "C-alpha RMSD (same convention as v1.1.0 scripts/analyze_af3_a180g.py)",
                "interface": "ERp90/ERFAD residues with any heavy atom <= 4.5 A of the other chain",
                "gate": "ERFAD mature Ile53 (UniProt Ile79) - Phe372 (UniProt Phe398)",
            },
            "dihedral_convention_check": dih_check,
            "t186p_proline_geometry_check": pro_check,
            "residue_identity_checks": ident_checks,
            "v1_1_0_consistency_check": consistency,
            "honest_limitations": [
                "All three substitutions keep the global fold, the ERFAD-ERp90 interface, the gate and the "
                "FAD-NADPH geometry in all AF3 models (static predictions).",
                "AF3 reports no ddG and no half-life: Delta ddG, thermodynamic stability and ERAD (M1) are NOT "
                "directly demonstrated. These are local physical fingerprints (confidence drop, local backbone/"
                "turn displacement, side-chain loss geometry, phi/psi shift) that seed hypotheses only.",
                "The same-seed 5-model ensembles are globally heterogeneous (erp90 global CA RMSD up to ~25 A "
                "within a run: domain hinge arrangements), so only local-domain superpositions are interpretable; "
                "best-match pairing by global ERp90 CA RMSD follows v1.1.0.",
                "AF3 coordinates carry no hydrogens, so hydrogen bonds are distance-only proxies.",
                "Inputs 08 (A180G+D564G) and 09 (A180G+T186P) were not submitted.",
            ],
        },
        "per_model": {tag: [m["metrics"] for m in runs[tag]] for tag in RUN_ORDER},
        "variant_comparison": comp,
        "within_run_rmsd": within,
        "twenty_model_table": twenty,
    }

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / "af3_trio_comparison.json").write_text(json.dumps(result, indent=2, ensure_ascii=False))

    # ---- CSV 1: per-model long table (20 rows)
    long_keys = ["variant", "model"] + SCALAR_KEYS
    with open(out_dir / "af3_trio_comparison.csv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=long_keys, extrasaction="ignore")
        w.writeheader()
        for tag in RUN_ORDER:
            for m in runs[tag]:
                w.writerow(m["metrics"])

    # ---- CSV 2: summary table (one block per variant)
    with open(out_dir / "af3_trio_summary.csv", "w", newline="", encoding="utf-8") as fh:
        cols = ["variant", "metric", "WT_mean", "WT_sd", "WT_min", "WT_max",
                "VAR_mean", "VAR_sd", "VAR_min", "VAR_max",
                "unpaired_delta_mean", "paired_delta_mean", "paired_delta_sd", "paired_delta_min",
                "paired_delta_max"]
        w = csv.DictWriter(fh, fieldnames=cols)
        w.writeheader()
        for vkey in VARIANT_ORDER:
            for k, ent in comp[vkey]["summary"].items():
                row = {"variant": vkey, "metric": k}
                if "WT" in ent and ent["WT"]:
                    row.update({"WT_mean": ent["WT"]["mean"], "WT_sd": ent["WT"]["sd"],
                                "WT_min": ent["WT"]["min"], "WT_max": ent["WT"]["max"]})
                if ent.get(vkey):
                    row.update({"VAR_mean": ent[vkey]["mean"], "VAR_sd": ent[vkey]["sd"],
                                "VAR_min": ent[vkey]["min"], "VAR_max": ent[vkey]["max"]})
                row["unpaired_delta_mean"] = ent.get("unpaired_delta_mean")
                pd = ent.get("paired_delta_bestmatch")
                if pd:
                    row.update({"paired_delta_mean": pd["mean"], "paired_delta_sd": pd["sd"],
                                "paired_delta_min": pd["min"], "paired_delta_max": pd["max"]})
                w.writerow(row)

    # ---- CSV 3: compact 20-model table
    with open(out_dir / "af3_trio_twenty_models.csv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=TWENTY_COLS)
        w.writeheader()
        for row in twenty:
            w.writerow(row)

    # ---- console summary
    def fmt(ent, nd=2):
        if not ent:
            return "-"
        return f"{ent['mean']:.{nd}f} ± {ent['sd']:.{nd}f} [{ent['min']:.{nd}f}–{ent['max']:.{nd}f}]"

    print("\n=== dihedral convention check:", json.dumps(dih_check, ensure_ascii=False))
    print("=== identity checks passed: B:533 TYR / B:506 PHE in all 20 models")
    print("\n=== 20-model headline table ===")
    for r in twenty:
        print(f"{r['variant']:5s} m{r['model']}  ipTM {r['iptm']:.2f}  ipTM_ERFAD-ERp90 {r['iptm_ERFAD_ERp90']:.2f}  "
              f"ERFAD-FAD {r['iptm_ERFAD_FAD']:.2f}  ERFAD-NADPH {r['iptm_ERFAD_NADPH']:.2f}  "
              f"gate {r['gate_Ile79_Phe398_min_dist']:.2f}  FAD-NADPH {r['FAD_N5_NADPH_C4N_dist']:.2f}  "
              f"clash {r['has_clash']}  iface {r['interface_ERp90_residues_4.5A']}/{r['interface_ERFAD_residues_4.5A']}  "
              f"pLDDT153/159/537 CA {r['plddt_153_CA']:.2f}/{r['plddt_159_CA']:.2f}/{r['plddt_537_CA']:.2f}")

    for vkey in VARIANT_ORDER:
        s = comp[vkey]["summary"]
        print(f"\n=== {vkey} vs WT (5 paired; best-match WT {comp[vkey]['best_match_wt_by_ERp90_global']}) ===")
        show = ["plddt_153_CA", "plddt_159_CA", "plddt_537_CA", "plddt_Trx2_CA_mean", "plddt_Trx5_CA_mean",
                "interface_ERp90_residues_4.5A", "interface_ERFAD_residues_4.5A",
                "gate_Ile79_Phe398_min_dist", "FAD_N5_NADPH_C4N_dist", "iptm", "iptm_ERFAD_ERp90",
                "val111_min_dist", "val111_min_dist_153backbone_to_val111",
                "d537_to_tyr533_oh_min", "d537_od_removed_ctrl_to_tyr533_oh", "d537_backbone_ctrl_to_tyr533_oh",
                "phi_159", "psi_159", "phi_158", "psi_158"]
        for k in show:
            if k in s and s[k].get("WT") and s[k].get(vkey):
                print(f"  {k:38s} WT {fmt(s[k]['WT'])} | {vkey} {fmt(s[k][vkey])} | "
                      f"Δpaired {fmt(s[k].get('paired_delta_bestmatch'))} | Δunpaired {s[k].get('unpaired_delta_mean')}")
        for k in ["ERp90_CA_global_rmsd", "ERFAD_CA_global_rmsd", "domain_local_CA_rmsd",
                  "turn_CA_rmsd_domainframe", "turn_CA_rmsd_self", "turn_max_CA_disp",
                  "res_CA_disp_domainframe", "res_backbone_rmsd_domainframe",
                  "delta_plddt_153_CA", "delta_plddt_159_CA", "delta_plddt_537_CA",
                  "val111_CA_disp", "val111_backbone_rmsd", "val111_sidechain_rmsd",
                  "delta_val111_min_dist", "relaxation_delta_vs_CB_deleted_WT", "delta_val111_chi1_deg",
                  "tyr533_OH_disp_domainframe", "delta_d537_min_vs_WT", "delta_d537_min_vs_OD_removed_ctrl",
                  "delta_d537_min_vs_backbone_ctrl", "delta_d537_CA_to_tyr533_oh_vs_WT",
                  "delta_phi_158", "delta_psi_158", "delta_phi_159", "delta_psi_159", "delta_omega_159"]:
            if f"matched__{k}" in s:
                print(f"  matched {k:34s} {fmt(s['matched__' + k], 3)}")
    print("\n=== within-run heterogeneity (10 pairs per run) ===")
    for tag in RUN_ORDER:
        w = within[tag]
        print(f"  {tag:5s} ERp90 global {fmt(w['ERp90_CA_global'])} | Trx2 local {fmt(w['Trx2_local_CA'],3)} | "
              f"Trx5 local {fmt(w['Trx5_local_CA'],3)}")
        print(f"        H144-156/Trx2 {fmt(w['H144_156_CA_Trx2frame'],3)} | turn155-163/Trx2 "
              f"{fmt(w['turn155_163_CA_Trx2frame'],3)} | turn534-544/Trx5 {fmt(w['turn534_544_CA_Trx5frame'],3)}")
        print(f"        res153 CA {fmt(w['res153_CA_disp_Trx2'],3)} | res159 CA {fmt(w['res159_CA_disp_Trx2'],3)} | "
              f"res537 CA {fmt(w['res537_CA_disp_Trx5'],3)}")
    print("\n=== T186P proline geometry check:", json.dumps(pro_check, ensure_ascii=False))
    print("\nv1.1.0 consistency:", json.dumps(consistency, ensure_ascii=False))
    print("wrote", out_dir / "af3_trio_comparison.json")


if __name__ == "__main__":
    main()
