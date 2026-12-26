#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Same-seed (1356536054) AF3 comparison: WT vs ERp90 p.Ala180Gly (mature Ala153->Gly) across models 0-4.

Inputs (not redistributed; re-obtainable from AlphaFold Server):
  <wt_dir>/fold_erfad_erp90_fad_ndp_npb29_model_{0..4}.cif
  <wt_dir>/fold_erfad_erp90_fad_ndp_npb29_summary_confidences_{0..4}.json
  <mut_dir>/fold_erfad_erp90_a180g_fad_ndp_npb29_model_{0..4}.cif
  <mut_dir>/fold_erfad_erp90_a180g_fad_ndp_npb29_summary_confidences_{0..4}.json
(default: <workspace>/research/erfad-6bt/af3 and .../af3_a180g; override with --wt-dir / --mut-dir)

Outputs (package results/):
  af3_a180g_comparison.json   per-model metrics (both runs), 5x5 C-alpha RMSD matrices,
                              matched-pair displacements, 5-model mean +/- SD / range summary
  af3_a180g_comparison.csv    per-model scalar rows (variant, model, metric values)
  af3_a180g_summary.csv       WT vs A180G 5-model mean +/- SD / range + paired deltas
  af3_a180g_matched_pairs.csv matched WT<->A180G pair details (RMSD, Val111 / residue 153 motion)

Heavy atoms only (AF3 coordinates carry no hydrogens). Residue numbers are mature AF3 numbering:
chain A = ERFAD (658 aa; UniProt = mature + 26), chain B = ERp90 (798 aa; UniProt = mature + 27),
chain C = NPB-29, D = FAD, E = NADPH.
The "gate" Ile79-Phe398 of the Paper 1 analysis is ERFAD UniProt 79/398 = mature A:53 (ILE) / A:372 (PHE).

Run:  python3 scripts/analyze_af3_a180g.py
Deps: numpy only (+ structlib.py in this folder).
"""
from __future__ import annotations

import argparse
import csv
import datetime as _dt
import json
import math
from pathlib import Path

import numpy as np

from structlib import parse_cif_atoms, build_atom_arrays, neighbor_pairs, dihedral

HERE = Path(__file__).resolve().parent
PKG = HERE.parent
WORKSPACE = PKG.parents[1]
RES = PKG / "results"

WT_PREFIX = "fold_erfad_erp90_fad_ndp_npb29"
MUT_PREFIX = "fold_erfad_erp90_a180g_fad_ndp_npb29"
N_MODELS = 5
VARIANT_RES = 153          # mature ERp90 Ala180 -> Gly180
VAL111 = 111               # mature ERp90 Val138? no: Val111 is mature = UniProt 138 (B:111 VAL in the brief)
TRX2 = (104, 223)          # Trx2 (PF24509) mature range
HELIX = (144, 156)         # helix H144-156 containing Ala153
GATE_ILE = ("A", 53)       # ERFAD UniProt Ile79 -> mature 53
GATE_PHE = ("A", 372)      # ERFAD UniProt Phe398 -> mature 372
INTERFACE_CUT = 4.5
CONTACT_CUT = 5.0
BACKBONE = ("N", "CA", "C", "O")
VAL111_SIDECHAIN = ("CB", "CG1", "CG2")

UPDATE_TS = "2026-12-26 16:10 KST"


# ------------------------------------------------------------------ geometry helpers
def _ca(a, ch, lo=None, hi=None):
    m = (a["chain"] == ch) & (a["atom"] == "CA")
    if lo is not None:
        m &= (a["seq"] >= lo) & (a["seq"] <= hi)
    return a["xyz"][m]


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
    """Kabsch-align P onto Q; return (rmsd, aligned P, U, pc, qc)."""
    U, pc, qc = _fit(P, Q)
    Pp = _apply(P, U, pc, qc)
    return float(np.sqrt(((Pp - Q) ** 2).sum(1).mean())), Pp, U, pc, qc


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


def _uniprot(ch, seq):
    if ch == "A":
        return int(seq) + 26
    if ch == "B":
        return int(seq) + 27
    return None


# ------------------------------------------------------------------ per-structure metrics
def analyse_model(cif_path: Path, conf_path: Path, variant: str, model: int):
    a = build_atom_arrays(parse_cif_atoms(str(cif_path)))
    conf = json.loads(Path(conf_path).read_text())
    out = {"variant": variant, "model": model, "file": cif_path.name,
           "n_heavy_atoms": int(len(a["chain"]))}

    # ---- confidence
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

    # ---- identity of residue 153
    i153 = _res_idx(a, "B", VARIANT_RES)
    comp153 = str(a["comp"][i153[0]])
    out["res153_comp"] = comp153
    out["res153_atoms"] = [str(x) for x in a["atom"][i153]]

    # ---- pLDDT
    p = a["plddt"]
    ca_all = a["atom"] == "CA"
    m153ca = i153[a["atom"][i153] == "CA"]
    out["plddt_res153_CA"] = round(float(p[m153ca[0]]), 2)
    out["plddt_res153_mean"] = round(float(p[i153].mean()), 2)
    out["plddt_res153_min"] = round(float(p[i153].min()), 2)
    for key, lo, hi in (("plddt_Trx2_CA_mean", TRX2[0], TRX2[1]),
                        ("plddt_H144_156_CA_mean", HELIX[0], HELIX[1])):
        m = ca_all & (a["chain"] == "B") & (a["seq"] >= lo) & (a["seq"] <= hi)
        out[key] = round(float(p[m].mean()), 2)
    out["plddt_ERp90_CA_mean"] = round(float(p[ca_all & (a["chain"] == "B")].mean()), 2)
    out["plddt_complex_mean"] = round(float(p.mean()), 2)

    # ---- residue 153 contacts <= 5.0 A (any other residue / ligand)
    ia, ib, dd = neighbor_pairs(a["xyz"][i153], a["xyz"], CONTACT_CUT)
    partners = {}
    partner_atoms = set()
    for x, y, d in zip(ia, ib, dd):
        if y in set(i153.tolist()):
            continue
        ch = str(a["chain"][y])
        sq = int(a["seq"][y])
        key = (ch, sq) if sq >= 0 else (ch, str(a["comp"][y]))
        partner_atoms.add(int(y))
        cur = partners.get(key)
        if cur is None or float(d) < cur[1]:
            partners[key] = (str(a["atom"][y]), float(d))
    # include residue-level min over ALL atom pairs (not just the first atom seen)
    plist = []
    for key, (an_name, _d) in partners.items():
        ch, sq = key
        if isinstance(sq, int):
            oth = _res_idx(a, ch, sq)
        else:
            oth = np.where((a["chain"] == ch) & (a["comp"] == sq))[0]
        dmin, an1, an2 = _min_pair(a, i153, oth)
        plist.append({"chain": ch, "mature": sq if isinstance(sq, int) else None,
                      "uniprot": _uniprot(ch, sq) if isinstance(sq, int) else None,
                      "resname": str(a["comp"][oth[0]]) if isinstance(sq, int) else str(sq),
                      "min_dist": round(dmin, 2), "pair": f"{an1}-{an2}"})
    plist.sort(key=lambda x: x["min_dist"])
    out["contacts_le5_n_residues"] = len(plist)
    out["contacts_le5_n_atoms"] = len(partner_atoms)
    out["contacts_le5_n_residues_le4"] = sum(1 for x in plist if x["min_dist"] <= 4.0)
    out["contacts_le5_n_residues_le4_5"] = sum(1 for x in plist if x["min_dist"] <= 4.5)
    out["contacts_le5_partners"] = "; ".join(
        f"{x['chain']}:{x['mature']}{x['resname']} {x['min_dist']:.2f}" for x in plist)

    # ---- Val111 (B:111) geometry vs residue 153
    i111 = _res_idx(a, "B", VAL111)
    dmin, an1, an2 = _min_pair(a, i153, i111)
    out["val111_min_dist"] = round(dmin, 2)
    out["val111_min_pair"] = f"{an1}-{an2}"
    # static "CB-deleted" control: residue-153 backbone (N,CA,C,O) vs Val111 all heavy atoms
    bb153 = i153[np.isin(a["atom"][i153], BACKBONE)]
    dbb, b1, b2 = _min_pair(a, bb153, i111)
    out["val111_min_dist_153backbone_to_val111"] = round(dbb, 2)
    out["val111_min_pair_153backbone"] = f"{b1}-{b2}"
    sc111 = i111[np.isin(a["atom"][i111], VAL111_SIDECHAIN)]
    dsc, s1, s2 = _min_pair(a, i153, sc111)
    out["val111_min_dist_to_111sidechain"] = round(dsc, 2)
    dbbs, x1, x2 = _min_pair(a, bb153, sc111)
    out["val111_min_dist_153backbone_to_111sidechain"] = round(dbbs, 2)
    ca153 = _atom_xyz(a, "B", VARIANT_RES, "CA")
    ca111 = _atom_xyz(a, "B", VAL111, "CA")
    cg2 = _atom_xyz(a, "B", VAL111, "CG2")
    out["CA_distance_153_111"] = round(float(np.linalg.norm(ca153 - ca111)), 2)
    out["CG2val111_CA153_distance"] = round(float(np.linalg.norm(cg2 - ca153)), 2)
    cb153 = _atom_xyz(a, "B", VARIANT_RES, "CB")
    out["CB153_CG2val111_distance"] = round(float(np.linalg.norm(cb153 - cg2)), 2) if cb153 is not None else None
    out["val111_chi1_deg"] = round(float(dihedral(_atom_xyz(a, "B", 111, "N"), _atom_xyz(a, "B", 111, "CA"),
                                                    _atom_xyz(a, "B", 111, "CB"), _atom_xyz(a, "B", 111, "CG1"))), 1)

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
    B45 = sorted({p[0] for p in p45})
    A45 = sorted({p[1] for p in p45})
    B50 = sorted({p[0] for p in p50})
    out["interface_ERp90_residues_4.5A"] = len(B45)
    out["interface_ERFAD_residues_4.5A"] = len(A45)
    out["interface_residue_pairs_4.5A"] = len(p45)
    out["interface_ERp90_residues_5.0A"] = len(B50)
    out["interface_Trx2_residues_4.5A"] = sum(1 for s in B45 if TRX2[0] <= s <= TRX2[1])

    # ---- Gate Ile79-Phe398 (ERFAD UniProt; mature A:53 / A:372)
    g1 = _res_idx(a, GATE_ILE[0], GATE_ILE[1])
    g2 = _res_idx(a, GATE_PHE[0], GATE_PHE[1])
    dg, ga1, ga2 = _min_pair(a, g1, g2)
    out["gate_Ile79_Phe398_min_dist"] = round(dg, 2)
    out["gate_min_pair"] = f"{ga1}-{ga2}"
    cd1 = _atom_xyz(a, "A", GATE_ILE[1], "CD1")
    ce1 = _atom_xyz(a, "A", GATE_PHE[1], "CE1")
    out["gate_CD1_CE1_dist"] = round(float(np.linalg.norm(cd1 - ce1)), 2) if cd1 is not None and ce1 is not None else None

    # ---- FAD(N5) - NADPH(C4N) and FAD(C4A) - NADPH(C4N)
    mD = a["chain"] == "D"
    mE = a["chain"] == "E"
    n5 = a["xyz"][np.where(mD & (a["atom"] == "N5"))[0][0]]
    c4n = a["xyz"][np.where(mE & (a["atom"] == "C4N"))[0][0]]
    c4a = a["xyz"][np.where(mD & (a["atom"] == "C4A"))[0][0]]
    out["FAD_N5_NADPH_C4N_dist"] = round(float(np.linalg.norm(n5 - c4n)), 2)
    out["FAD_C4A_NADPH_C4N_dist"] = round(float(np.linalg.norm(c4a - c4n)), 2)

    # ---- variant residue -> FAD-C4a, ERFAD surface
    out["res153_min_dist_to_FAD_C4A"] = round(float(np.linalg.norm(a["xyz"][i153] - c4a, axis=1).min()), 2)
    out["res153_min_dist_to_ERFAD"] = round(float(np.linalg.norm(a["xyz"][i153][:, None, :] - a["xyz"][mA][None, :, :],
                                                                   axis=2).min()), 2)
    # ERp90 closest atom to FAD-C4a (sanity: WT model_0 = Lys97 NZ 27.63 A)
    dBc4a = np.linalg.norm(a["xyz"][mB] - c4a, axis=1)
    k = int(np.argmin(dBc4a))
    b_idx = np.where(mB)[0][k]
    out["ERp90_closest_atom_to_FAD_C4A"] = f"{a['comp'][b_idx]}{int(a['seq'][b_idx])} {a['atom'][b_idx]}"
    out["ERp90_closest_dist_to_FAD_C4A"] = round(float(dBc4a[k]), 2)

    # ---- helix H144-156 O(i)...N(i+4) H-bond proxy (<= 3.5 A)
    hb = 0
    for i in range(HELIX[0], HELIX[1] - 3):
        oi = _atom_xyz(a, "B", i, "O")
        ni4 = _atom_xyz(a, "B", i + 4, "N")
        if oi is not None and ni4 is not None and np.linalg.norm(oi - ni4) <= 3.5:
            hb += 1
    out["helix_144_156_hbond_proxy"] = hb

    return out, a


# ------------------------------------------------------------------ pairwise comparison
def load_models(directory: Path, prefix: str, variant: str):
    parsed = []
    for i in range(N_MODELS):
        cif = directory / f"{prefix}_model_{i}.cif"
        conf = directory / f"{prefix}_summary_confidences_{i}.json"
        if not cif.exists():
            raise FileNotFoundError(f"missing {cif}")
        metrics, arr = analyse_model(cif, conf, variant, i)
        parsed.append({"metrics": metrics, "arr": arr, "model": i})
    return parsed


def pairwise_matrices(wt, mut):
    keys = {
        "ERp90_CA_global": lambda a: _ca(a, "B"),
        "ERFAD_CA_global": lambda a: _ca(a, "A"),
    }
    mats = {k: np.zeros((N_MODELS, N_MODELS)) for k in keys}
    for j in range(N_MODELS):
        for i in range(N_MODELS):
            for k, fn in keys.items():
                mats[k][j, i] = _rmsd(fn(wt[i]["arr"]), fn(mut[j]["arr"]))
    # Trx2 local superposition (104-223 CA); H144-156 RMSD measured in the Trx2 frame
    mats["Trx2_CA_local"] = np.zeros((N_MODELS, N_MODELS))
    mats["H144_156_CA_Trx2frame"] = np.zeros((N_MODELS, N_MODELS))
    mats["H144_156_CA_self"] = np.zeros((N_MODELS, N_MODELS))
    for j in range(N_MODELS):
        for i in range(N_MODELS):
            P = _ca(wt[i]["arr"], "B", TRX2[0], TRX2[1])
            Q = _ca(mut[j]["arr"], "B", TRX2[0], TRX2[1])
            r, _, U, pc, qc = _superpose(P, Q)
            mats["Trx2_CA_local"][j, i] = r
            for key, (lo, hi) in (("H144_156_CA_Trx2frame", HELIX), ("H144_156_CA_self", HELIX)):
                Hw = _ca(wt[i]["arr"], "B", lo, hi)
                Hm = _ca(mut[j]["arr"], "B", lo, hi)
                if key.endswith("self"):
                    mats[key][j, i] = _rmsd(Hw, Hm)
                else:
                    mats[key][j, i] = float(np.sqrt(((_apply(Hw, U, pc, qc) - Hm) ** 2).sum(1).mean()))
    return mats


def within_run(wt, mut):
    """Within-run pairwise C-alpha RMSD (off-diagonal, 10 pairs) to show ensemble conformational heterogeneity."""
    out = {}
    for tag, arrs in (("WT", wt), ("A180G", mut)):
        ent = {}
        for key, fn in (("ERp90_CA_global", lambda a: _ca(a, "B")), ("ERFAD_CA_global", lambda a: _ca(a, "A")),
                        ("Trx2_CA_local", lambda a: _ca(a, "B", TRX2[0], TRX2[1]))):
            vals = []
            for i in range(N_MODELS):
                for j in range(i + 1, N_MODELS):
                    vals.append(round(_rmsd(fn(arrs[i]["arr"]), fn(arrs[j]["arr"])), 3))
            ent[key] = mean_sd(vals)
        out[tag] = ent
    return out


def matched_pair_metrics(wt_model, mut_model):
    """Displacements of Val111 and residue 153 after (a) Trx2-domain and (b) global ERp90 CA alignment."""
    w = wt_model["arr"]
    m = mut_model["arr"]
    out = {}

    def disp(frame_lo, frame_hi, tag):
        P = _ca(w, "B", frame_lo, frame_hi) if frame_lo is not None else _ca(w, "B")
        Q = _ca(m, "B", frame_lo, frame_hi) if frame_lo is not None else _ca(m, "B")
        r, _, U, pc, qc = _superpose(P, Q)
        out[f"{tag}_fit_rmsd"] = round(r, 3)

        def at(arr, seq, name):
            x = _atom_xyz(arr, "B", seq, name)
            return None if x is None else _apply(x[None, :], U, pc, qc)[0]

        def delta_pairs(seq, names):
            ds = []
            for n in names:
                a0 = _atom_xyz(w, "B", seq, n)
                a1 = _atom_xyz(m, "B", seq, n)
                if a0 is None or a1 is None:
                    continue
                ds.append(float(np.linalg.norm(_apply(a0[None, :], U, pc, qc)[0] - a1)))
            return ds

        d_ca111 = delta_pairs(VAL111, ("CA",))[0]
        bb111 = delta_pairs(VAL111, BACKBONE)
        sc111 = delta_pairs(VAL111, VAL111_SIDECHAIN)
        bb153 = delta_pairs(VARIANT_RES, BACKBONE)
        ca153 = delta_pairs(VARIANT_RES, ("CA",))[0]
        out[f"val111_CA_disp_{tag}"] = round(d_ca111, 3)
        out[f"val111_backbone_rmsd_{tag}"] = round(float(np.sqrt(np.mean(np.square(bb111)))), 3)
        out[f"val111_sidechain_rmsd_{tag}"] = round(float(np.sqrt(np.mean(np.square(sc111)))), 3)
        # side-chain centroid displacement
        cw = np.mean([_atom_xyz(w, "B", VAL111, n) for n in VAL111_SIDECHAIN], axis=0)
        cm = np.mean([_atom_xyz(m, "B", VAL111, n) for n in VAL111_SIDECHAIN], axis=0)
        out[f"val111_sidechain_centroid_disp_{tag}"] = round(
            float(np.linalg.norm(_apply(cw[None, :], U, pc, qc)[0] - cm)), 3)
        out[f"res153_backbone_rmsd_{tag}"] = round(float(np.sqrt(np.mean(np.square(bb153)))), 3)
        out[f"res153_CA_disp_{tag}"] = round(ca153, 3)
        # ERFAD internal movement in the same ERp90 frame (relative orientation change)
        Aw = _ca(w, "A")
        Am = _ca(m, "A")
        out[f"ERFAD_CA_rmsd_in_{tag}_frame"] = round(
            float(np.sqrt(((_apply(Aw, U, pc, qc) - Am) ** 2).sum(1).mean())), 3)

    disp(TRX2[0], TRX2[1], "Trx2")
    disp(None, None, "ERp90")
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
    "iptm_ERFAD_FAD", "iptm_ERFAD_NADPH", "iptm_FAD_NADPH", "pae_min_FAD_NADPH",
    "plddt_res153_CA", "plddt_res153_mean", "plddt_res153_min",
    "plddt_Trx2_CA_mean", "plddt_H144_156_CA_mean", "plddt_ERp90_CA_mean", "plddt_complex_mean",
    "contacts_le5_n_residues", "contacts_le5_n_atoms",
    "contacts_le5_n_residues_le4", "contacts_le5_n_residues_le4_5",
    "val111_min_dist", "val111_min_dist_153backbone_to_val111", "val111_min_dist_to_111sidechain",
    "val111_min_dist_153backbone_to_111sidechain",
    "CA_distance_153_111", "CG2val111_CA153_distance", "CB153_CG2val111_distance", "val111_chi1_deg",
    "interface_ERp90_residues_4.5A", "interface_ERFAD_residues_4.5A", "interface_residue_pairs_4.5A",
    "interface_ERp90_residues_5.0A", "interface_Trx2_residues_4.5A",
    "gate_Ile79_Phe398_min_dist", "gate_CD1_CE1_dist",
    "FAD_N5_NADPH_C4N_dist", "FAD_C4A_NADPH_C4N_dist",
    "res153_min_dist_to_FAD_C4A", "res153_min_dist_to_ERFAD",
    "ERp90_closest_dist_to_FAD_C4A", "helix_144_156_hbond_proxy",
]

PAIR_KEYS = [
    "Trx2_fit_rmsd", "val111_CA_disp_Trx2", "val111_backbone_rmsd_Trx2",
    "val111_sidechain_rmsd_Trx2", "val111_sidechain_centroid_disp_Trx2",
    "res153_backbone_rmsd_Trx2", "res153_CA_disp_Trx2", "ERFAD_CA_rmsd_in_Trx2_frame",
    "ERp90_fit_rmsd", "val111_CA_disp_ERp90", "val111_backbone_rmsd_ERp90",
    "val111_sidechain_rmsd_ERp90", "val111_sidechain_centroid_disp_ERp90",
    "res153_backbone_rmsd_ERp90", "res153_CA_disp_ERp90", "ERFAD_CA_rmsd_in_ERp90_frame",
]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--wt-dir", default=None)
    ap.add_argument("--mut-dir", default=None)
    ap.add_argument("--out-dir", default=str(RES))
    args = ap.parse_args()

    cands_wt = [Path(args.wt_dir)] if args.wt_dir else [
        PKG / "af3", PKG.parent / "af3", WORKSPACE / "research" / "erfad-6bt" / "af3"]
    cands_mut = [Path(args.mut_dir)] if args.mut_dir else [
        PKG / "af3_a180g", PKG.parent / "af3_a180g", WORKSPACE / "research" / "erfad-6bt" / "af3_a180g"]
    wt_dir = next((p for p in cands_wt if (p / f"{WT_PREFIX}_model_0.cif").exists()), None)
    mut_dir = next((p for p in cands_mut if (p / f"{MUT_PREFIX}_model_0.cif").exists()), None)
    if wt_dir is None or mut_dir is None:
        raise SystemExit(f"AF3 directories not found (wt={cands_wt}, mut={cands_mut}). Use --wt-dir/--mut-dir.")

    print("WT dir:", wt_dir)
    print("A180G dir:", mut_dir)
    wt = load_models(wt_dir, WT_PREFIX, "WT")
    mut = load_models(mut_dir, MUT_PREFIX, "A180G")

    mats = pairwise_matrices(wt, mut)
    wr = within_run(wt, mut)

    # best-match WT model for each A180G model (min global ERp90 CA RMSD)
    best_erp90 = [int(np.argmin(mats["ERp90_CA_global"][j])) for j in range(N_MODELS)]
    best_erfad = [int(np.argmin(mats["ERFAD_CA_global"][j])) for j in range(N_MODELS)]

    matched = []
    for j in range(N_MODELS):
        i = best_erp90[j]
        wm = wt[i]
        mm = mut[j]
        row = {
            "A180G_model": j, "WT_bestmatch_model": i,
            "ERp90_CA_global_rmsd": round(float(mats["ERp90_CA_global"][j, i]), 3),
            "ERFAD_CA_global_rmsd": round(float(mats["ERFAD_CA_global"][j, i]), 3),
            "Trx2_CA_local_rmsd": round(float(mats["Trx2_CA_local"][j, i]), 3),
            "H144_156_CA_Trx2frame_rmsd": round(float(mats["H144_156_CA_Trx2frame"][j, i]), 3),
            "H144_156_CA_self_rmsd": round(float(mats["H144_156_CA_self"][j, i]), 3),
            "WT_val111_min_dist": wm["metrics"]["val111_min_dist"],
            "A180G_val111_min_dist": mm["metrics"]["val111_min_dist"],
            "delta_val111_min_dist": round(mm["metrics"]["val111_min_dist"] - wm["metrics"]["val111_min_dist"], 2),
            "WT_val111_min_dist_153backbone_to_val111": wm["metrics"]["val111_min_dist_153backbone_to_val111"],
            "relaxation_delta_vs_CB_deleted_WT": round(
                mm["metrics"]["val111_min_dist"] - wm["metrics"]["val111_min_dist_153backbone_to_val111"], 2),
            "delta_plddt_res153_CA": round(mm["metrics"]["plddt_res153_CA"] - wm["metrics"]["plddt_res153_CA"], 2),
            "delta_iface_ERp90": mm["metrics"]["interface_ERp90_residues_4.5A"] - wm["metrics"]["interface_ERp90_residues_4.5A"],
            "delta_iface_ERFAD": mm["metrics"]["interface_ERFAD_residues_4.5A"] - wm["metrics"]["interface_ERFAD_residues_4.5A"],
            "delta_gate": round(mm["metrics"]["gate_Ile79_Phe398_min_dist"] - wm["metrics"]["gate_Ile79_Phe398_min_dist"], 2),
            "delta_FAD_N5_NADPH_C4N": round(mm["metrics"]["FAD_N5_NADPH_C4N_dist"] - wm["metrics"]["FAD_N5_NADPH_C4N_dist"], 2),
            "delta_res153_FAD_C4A": round(mm["metrics"]["res153_min_dist_to_FAD_C4A"] - wm["metrics"]["res153_min_dist_to_FAD_C4A"], 2),
        }
        row.update(matched_pair_metrics(wm, mm))
        matched.append(row)

    # ---- summary (5-model mean +/- SD / range; paired deltas)
    summary = {}
    for k in SCALAR_KEYS:
        wvals = [m["metrics"].get(k) for m in wt]
        mvals = [m["metrics"].get(k) for m in mut]
        if all(v is None for v in wvals + mvals):
            continue
        ent = {"WT": mean_sd(wvals), "A180G": mean_sd(mvals)}
        if ent["WT"] and ent["A180G"]:
            ent["unpaired_delta_mean"] = round(ent["A180G"]["mean"] - ent["WT"]["mean"], 3)
            d = [round(mut[j]["metrics"][k] - wt[best_erp90[j]]["metrics"][k], 3)
                 for j in range(N_MODELS) if mut[j]["metrics"].get(k) is not None and wt[best_erp90[j]]["metrics"].get(k) is not None]
            ent["paired_delta_bestmatch"] = mean_sd(d)
        summary[k] = ent
    for k in PAIR_KEYS:
        vals = [r.get(k) for r in matched]
        if all(v is None for v in vals):
            continue
        summary[f"matched__{k}"] = mean_sd(vals)
    for k in ["ERp90_CA_global_rmsd", "ERFAD_CA_global_rmsd", "Trx2_CA_local_rmsd",
              "H144_156_CA_Trx2frame_rmsd", "H144_156_CA_self_rmsd",
              "delta_val111_min_dist", "relaxation_delta_vs_CB_deleted_WT", "delta_plddt_res153_CA",
              "delta_iface_ERp90", "delta_iface_ERFAD", "delta_gate", "delta_FAD_N5_NADPH_C4N",
              "delta_res153_FAD_C4A"]:
        summary[f"matched__{k}"] = mean_sd([r[k] for r in matched])
    # ERFAD internal RMSD at its own best-matching WT model (ERFAD fold heterogeneity is large within runs)
    summary["ERFAD_bestmatch_by_ERFAD_CA_rmsd"] = mean_sd(
        [float(mats["ERFAD_CA_global"][j, best_erfad[j]]) for j in range(N_MODELS)])
    # same-index pairing (for transparency)
    same = {}
    for k in ["ERp90_CA_global", "ERFAD_CA_global", "Trx2_CA_local", "H144_156_CA_Trx2frame", "H144_156_CA_self"]:
        same[k] = mean_sd([mats[k][j, j] for j in range(N_MODELS)])
    summary["same_index_rmsd"] = same

    # all-pairs range for transparency (25 pairs)
    allpairs = {k: mean_sd([mats[k][j, i] for j in range(N_MODELS) for i in range(N_MODELS)])
                for k in mats}

    result = {
        "meta": {
            "title": "ERp90 p.Ala180Gly (mature Ala153Gly) AF3 same-seed (1356536054) WT vs A180G 5-model comparison",
            "script": "scripts/analyze_af3_a180g.py",
            "seed": 1356536054,
            "update": UPDATE_TS,
            "wt_dir": str(wt_dir),
            "mut_dir": str(mut_dir),
            "wt_prefix": WT_PREFIX,
            "mut_prefix": MUT_PREFIX,
            "n_models": N_MODELS,
            "numbering": "mature AF3 numbering; ERp90 UniProt = mature + 27 (Ala180 = B:153); ERFAD UniProt = mature + 26 (gate Ile79/Phe398 = A:53/A:372)",
            "definitions": {
                "val111_min_dist": "minimum heavy-atom distance between residue B:153 and B:111 (Val)",
                "val111_min_dist_153backbone_to_val111": "minimum heavy-atom distance between B:153 backbone N/CA/C/O and B:111 all heavy atoms (= exact static 'Cbeta-deleted' control for WT Ala153)",
                "relaxation_delta_vs_CB_deleted_WT": "A180G val111_min_dist minus WT backbone-only control: negative = Val111 moved slightly closer than pure CB removal would give",
                "interface": "ERp90/ERFAD residues with any heavy atom <= 4.5 A of the other chain",
                "gate": "ERFAD mature Ile53 (UniProt Ile79) - Phe372 (UniProt Phe398)",
                "Trx2": "ERp90 mature 104-223 (PF24509)",
                "H144-156": "helix containing Ala153 (mature 144-156)",
                "matched_pair": "for each A180G model j, the WT model i (0-4) with the smallest global ERp90 CA RMSD",
            },
        },
        "per_model": {
            "WT": [m["metrics"] for m in wt],
            "A180G": [m["metrics"] for m in mut],
        },
        "pairwise_rmsd": {
            "rows": "A180G model 0-4",
            "cols": "WT model 0-4",
            **{k: [[round(float(v), 3) for v in row] for row in mat] for k, mat in mats.items()},
            "best_match_wt_for_A180G_by_ERp90_global": best_erp90,
            "best_match_wt_for_A180G_by_ERFAD_global": best_erfad,
            "all_25_pairs_stats": allpairs,
        },
        "within_run_rmsd": wr,
        "matched_pairs": matched,
        "summary": summary,
    }

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / "af3_a180g_comparison.json").write_text(json.dumps(result, indent=2, ensure_ascii=False))

    # ---- CSV 1: per-model long table
    long_keys = ["variant", "model"] + SCALAR_KEYS
    with open(out_dir / "af3_a180g_comparison.csv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=long_keys, extrasaction="ignore")
        w.writeheader()
        for m in wt + mut:
            w.writerow(m["metrics"])

    # ---- CSV 2: summary table
    with open(out_dir / "af3_a180g_summary.csv", "w", newline="", encoding="utf-8") as fh:
        cols = ["metric", "WT_mean", "WT_sd", "WT_min", "WT_max", "A180G_mean", "A180G_sd", "A180G_min", "A180G_max",
                "unpaired_delta_mean", "paired_delta_mean", "paired_delta_sd", "paired_delta_min", "paired_delta_max"]
        w = csv.DictWriter(fh, fieldnames=cols)
        w.writeheader()
        for k, ent in summary.items():
            if not isinstance(ent, dict) or "WT" not in ent:
                continue
            row = {"metric": k}
            if ent.get("WT"):
                row.update({"WT_mean": ent["WT"]["mean"], "WT_sd": ent["WT"]["sd"], "WT_min": ent["WT"]["min"], "WT_max": ent["WT"]["max"]})
            if ent.get("A180G"):
                row.update({"A180G_mean": ent["A180G"]["mean"], "A180G_sd": ent["A180G"]["sd"], "A180G_min": ent["A180G"]["min"], "A180G_max": ent["A180G"]["max"]})
            row["unpaired_delta_mean"] = ent.get("unpaired_delta_mean")
            pd = ent.get("paired_delta_bestmatch")
            if pd:
                row.update({"paired_delta_mean": pd["mean"], "paired_delta_sd": pd["sd"], "paired_delta_min": pd["min"], "paired_delta_max": pd["max"]})
            w.writerow(row)

    # ---- CSV 3: matched pairs
    with open(out_dir / "af3_a180g_matched_pairs.csv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(matched[0].keys()))
        w.writeheader()
        for r in matched:
            w.writerow(r)

    # ---- console summary
    def fmt(ent, nd=2):
        if not ent:
            return "-"
        return f"{ent['mean']:.{nd}f} ± {ent['sd']:.{nd}f} [{ent['min']:.{nd}f}–{ent['max']:.{nd}f}]"

    print("\n=== 5-model summary (mean ± SD [min–max]) ===")
    for k in ["val111_min_dist", "val111_min_dist_153backbone_to_val111", "CA_distance_153_111",
              "CG2val111_CA153_distance", "val111_chi1_deg",
              "plddt_res153_CA", "plddt_ERp90_CA_mean", "plddt_Trx2_CA_mean", "plddt_H144_156_CA_mean",
              "contacts_le5_n_residues", "contacts_le5_n_atoms",
              "interface_ERp90_residues_4.5A", "interface_ERFAD_residues_4.5A", "interface_Trx2_residues_4.5A",
              "gate_Ile79_Phe398_min_dist", "FAD_N5_NADPH_C4N_dist", "FAD_C4A_NADPH_C4N_dist",
              "res153_min_dist_to_FAD_C4A", "res153_min_dist_to_ERFAD",
              "iptm", "iptm_ERFAD_ERp90", "pae_min_ERFAD_ERp90", "helix_144_156_hbond_proxy"]:
        s = summary[k]
        print(f"{k:42s} WT {fmt(s['WT'])} | A180G {fmt(s['A180G'])} | Δ(best-match) {fmt(s['paired_delta_bestmatch'])}")
    print("\n=== RMSD (A180G vs best-match WT) ===")
    for k in ["ERp90_CA_global_rmsd", "ERFAD_CA_global_rmsd", "Trx2_CA_local_rmsd",
              "H144_156_CA_Trx2frame_rmsd", "H144_156_CA_self_rmsd"]:
        print(f"{k:32s} {fmt(summary['matched__'+k], 2)}")
    print("best-match WT per A180G model (by ERp90 global CA RMSD):", best_erp90)
    print("same-index RMSD:", {k: fmt(v) for k, v in same.items()})
    print("Val111 local motion (Trx2-frame):",
          "CA disp", fmt(summary["matched__val111_CA_disp_Trx2"], 2),
          "| backbone RMSD", fmt(summary["matched__val111_backbone_rmsd_Trx2"], 2),
          "| sidechain RMSD", fmt(summary["matched__val111_sidechain_rmsd_Trx2"], 2),
          "| 153 backbone RMSD", fmt(summary["matched__res153_backbone_rmsd_Trx2"], 2))
    print("relaxation vs CB-deleted WT:", fmt(summary["matched__relaxation_delta_vs_CB_deleted_WT"]))
    print("wrote", out_dir / "af3_a180g_comparison.json")


if __name__ == "__main__":
    main()
