"""Extra numbers for the report: nearest interface distance, conserved-neighbor counts, per-atom SASA, helix extents, atom-contact lists."""
import json, os, sys
import numpy as np
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from structlib import parse_cif_atoms, build_atom_arrays, neighbor_pairs, sasa, sphere_points, VDW, elem_of, BACKBONE

CIF = os.path.join(HERE, "..", "af3", "fold_erfad_erp90_fad_ndp_npb29_model_0.cif")
SA = json.load(open(os.path.join(HERE, "structure_analysis.json")))
cons = {int(k): v for k, v in json.load(open(os.path.join(HERE, "msa_conservation.json"))).items()}
atoms = parse_cif_atoms(CIF); A = build_atom_arrays(atoms)
xyz = A["xyz"]; chain = A["chain"]; seq = A["seq"]; comp = A["comp"]; aname = A["atom"]; plddt = A["plddt"]
elem = np.array([elem_of(a) for a in aname]); radii = np.array([VDW.get(e, 1.7) for e in elem])
res_idx = {}
for i in range(len(chain)):
    if seq[i] < 0: continue
    res_idx.setdefault((chain[i], int(seq[i])), []).append(i)
res_idx = {k: np.array(v) for k, v in res_idx.items()}

ifaceB = sorted(int(k) for k in SA["interface_B_residues"])
ife_idx = np.concatenate([res_idx[("B", s)] for s in ifaceB])

out = {}
for lab, up in (("A180G", 180), ("T186S", 186), ("D564G", 564)):
    m = up - 27
    idx = res_idx[("B", m)]
    d_if = np.linalg.norm(xyz[idx][:, None, :] - xyz[ife_idx][None, :, :], axis=2)
    jmin = np.unravel_index(d_if.argmin(), d_if.shape)
    near_s = int(seq[ife_idx[jmin[1]]])
    # conserved neighbors within 10 A
    nb = SA["variant_metrics"][lab]["neighbors_10.0"]
    cons_nb = [(x["resname"], x["mature"], x["uniprot"], round(cons.get(x["mature"], 0), 1), x["min_dist"]) for x in nb]
    hi = [x for x in cons_nb if x[3] >= 80]
    hi90 = [x for x in cons_nb if x[3] >= 90]
    # per-atom SASA in complex
    prot_atoms = np.arange(len(xyz))
    sub = sasa(xyz[prot_atoms], radii[prot_atoms], n_points=512, probe=1.4) if False else None
    # compute per atom only for this residue: use neighbors to test occlusion
    per_atom = {}
    pts = sphere_points(1024)
    for i in idx:
        r_ext = radii[i] + 1.4
        d_others = np.linalg.norm(xyz - xyz[i], axis=1) < (r_ext + radii + 1.4)
        cand = np.where(d_others)[0]; cand = cand[cand != i]
        sp = xyz[i] + r_ext * pts
        if len(cand) == 0:
            per_atom[aname[i]] = round(float(4 * np.pi * r_ext ** 2), 2); continue
        dd = np.linalg.norm(sp[:, None, :] - xyz[cand][None, :, :], axis=2)
        buried = (dd < (radii[cand] + 1.4)[None, :]).any(axis=1)
        per_atom[aname[i]] = round(float(4 * np.pi * r_ext ** 2 * (1 - buried.mean())), 2)
    out[lab] = {"nearest_interface": {"mature": near_s, "uniprot": near_s + 27, "res": str(comp[res_idx[("B", near_s)][0]]),
                                       "dist": round(float(d_if.min()), 2)},
                "conserved_neighbors_10A_ge80": hi, "n_ge80": len(hi), "n_ge90": len(hi90),
                "per_atom_sasa": per_atom}

# helix extents from ssB
ssB = SA["ssB"]; off = SA["ssB_offset"]
segs = []
cur = ssB[0]; st = 0
for i, ch in enumerate(ssB + "X"):
    if ch != cur:
        if cur in "HE" and i - st >= 3:
            segs.append((cur, off + st, off + i - 1, i - st))
        cur = ch; st = i
out["ss_segments_ge3"] = segs
out["ss_around"] = {str(m): {"mature": m, "uniprot": m + 27, "ss": ssB[m - off]} for m in (153, 159, 537)}

# nearest interface residue for every variant, plus domain of variant
json.dump(out, open(os.path.join(HERE, "extras.json"), "w"), ensure_ascii=False, indent=1)
for lab, v in out.items():
    if lab == "ss_segments_ge3": continue
    if lab == "ss_around": print(lab, v); continue
    print(lab, "nearest interface:", v["nearest_interface"], "| n cons>=80:", v["n_ge80"], "n>=90:", v["n_ge90"])
    print("   hi80:", [(x[0], x[2], x[3], x[4]) for x in v["conserved_neighbors_10A_ge80"]])
    print("   per_atom_sasa:", v["per_atom_sasa"])
print("SS segments:", [s for s in segs if 120 <= s[1] <= 200 or 480 <= s[1] <= 560 or 60 <= s[1] <= 100])
