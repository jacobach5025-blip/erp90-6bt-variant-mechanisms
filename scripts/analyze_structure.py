"""3D structure deep-dive of ERp90(TXNDC16) GWAS variants in AF3 holo complex model_0.cif.
Heavy-atom only (AF3 output has no hydrogens). All residue numbers: mature (CIF auth_seq_id) and UniProt (mature+27).
Run: python3 analyze_structure.py
"""
import json, math, sys, os
import numpy as np
from collections import defaultdict, deque

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from structlib import parse_cif_atoms, build_atom_arrays, neighbor_pairs, sasa, VDW, elem_of, dihedral, BACKBONE

CIF = os.path.join(HERE, "..", "af3", "fold_erfad_erp90_fad_ndp_npb29_model_0.cif")
FULL = os.path.join(HERE, "..", "af3", "fold_erfad_erp90_fad_ndp_npb29_full_data_0.json")

OFFSET = 27  # UniProt Q9P2K2 numbering = mature + 27
OFF_A = 26   # UniProt Q8IWF2 numbering = mature + 26 (signal 1-26)
def off(c):
    return OFF_A if c == "A" else OFFSET if c == "B" else 0
def upn(c, s):
    return s + off(c) if c in ("A","B") else None
VAR = {  # UniProt numbering -> label
    "A180G": ("B", 180, "ALA", "GLY", "rs117463339"),
    "T186S": ("B", 186, "THR", "SER", "rs141268117"),
    "D564G": ("B", 564, "ASP", "GLY", "rs61744423"),
}
REF = {  # reference residues (UniProt numbering)
    "E486*": ("B", 486), "D373": ("B", 373), "R582(E)": ("A", 582), "R583(E)": ("A", 583),
    "S80(E)": ("A", 80), "N100(E)": ("A", 100), "R403(E)": ("A", 403),
}
MAXASA = {"ALA":129,"ARG":274,"ASN":195,"ASP":193,"CYS":167,"GLU":223,"GLN":225,"GLY":104,"HIS":224,
          "ILE":197,"LEU":201,"LYS":236,"MET":224,"PHE":240,"PRO":159,"SER":155,"THR":172,"TRP":285,"TYR":263,"VAL":174}

print("parsing", CIF)
atoms = parse_cif_atoms(CIF)
A = build_atom_arrays(atoms)
print("atoms", len(A["chain"]), "chains", {c:int((A['chain']==c).sum()) for c in np.unique(A['chain'])})
xyz = A["xyz"]; chain = A["chain"]; seq = A["seq"]; comp = A["comp"]; aname = A["atom"]; plddt = A["plddt"]
elem = np.array([elem_of(a) for a in aname])
radii = np.array([VDW.get(e, 1.7) for e in elem])

# ---------- residue tables ----------
residues = {}  # (chain, seq) -> dict(comp, idx(list))
for i in range(len(chain)):
    if seq[i] < 0: continue
    key = (chain[i], int(seq[i]))
    if key not in residues:
        residues[key] = {"comp": comp[i], "idx": []}
    residues[key]["idx"].append(i)
for k, v in residues.items():
    v["idx"] = np.array(v["idx"], int)

def resname(c, s):
    k = (c, s)
    if k not in residues: return None
    return residues[k]["comp"]

# verify identities
for lab, (c, up, wt, mut, rs) in VAR.items():
    m = up - OFFSET
    got = resname(c, m)
    print(f"{lab}: UniProt {up} -> mature {m} : model={got} expected={wt}  {'OK' if got==wt else 'MISMATCH'}")
for lab, (c, up) in REF.items():
    m = up - off(c)
    print(f"ref {lab}: mature {m} model={resname(c, m)}")

# ---------- SASA ----------
print("SASA complex ...")
sa_cpx = sasa(xyz, radii, n_points=512, probe=1.4)
maskB = chain == "B"
print("SASA chain B isolated ...")
sa_B = np.zeros(len(xyz)); sa_B[maskB] = sasa(xyz[maskB], radii[maskB], n_points=512, probe=1.4)
maskA = chain == "A"
print("SASA chain A isolated ...")
sa_A = np.zeros(len(xyz)); sa_A[maskA] = sasa(xyz[maskA], radii[maskA], n_points=512, probe=1.4)
print("done SASA")

def res_sasa(idx):
    return {"complex": float(sa_cpx[idx].sum()), "isolated": float((sa_B if chain[idx[0]]=="B" else sa_A)[idx].sum())}

# ---------- simplified DSSP ----------
def dssp_chain(c):
    seqs = sorted([s for (cc, s) in residues if cc == c])
    N = {}; CA = {}; C = {}; O = {}
    for s in seqs:
        idx = residues[(c, s)]["idx"]
        for a in aname[idx]:
            pass
        d = {aname[i]: xyz[i] for i in idx}
        if not all(k in d for k in ("N","CA","C","O")): continue
        N[s] = d["N"]; CA[s] = d["CA"]; C[s] = d["C"]; O[s] = d["O"]
    ss = [s for s in seqs if s in N]
    H = {}
    for k, s in enumerate(ss):
        if residues[(c, s)]["comp"] == "PRO": continue
        if s - 1 in C:
            v = C[s-1] - O[s-1]; v = v / np.linalg.norm(v)
            H[s] = N[s] + v
    # H-bonds: acceptor j (C=O of j) ... donor i (N-H of i)
    hb = defaultdict(set)  # hb[i].add(j) donor i -> acceptor j
    for i in ss:
        if i not in H: continue
        for j in ss:
            if j == i: continue
            rON = np.linalg.norm(O[j] - N[i]); rCH = np.linalg.norm(C[j] - H[i])
            rOH = np.linalg.norm(O[j] - H[i]); rCN = np.linalg.norm(C[j] - N[i])
            if min(rON, rCH, rOH, rCN) < 0.5: continue
            E = 0.084 * 332 * (1/rON + 1/rCH - 1/rOH - 1/rCN)
            if E < -0.5 and rOH < 3.5:
                hb[i].add(j)
    def HB(i, j):  # donor i (NH) -> acceptor j (CO) ; DSSP notation i is the CO residue
        return i in hb and j in hb[i]  # careful: hb[donor] -> acceptors
    # define bond(i,j) = H-bond from CO of i to NH of j
    def bond(i, j):
        return j in hb and i in hb[j]
    turn = {n: set() for n in (3,4,5)}
    for i in ss:
        for n in (3,4,5):
            if bond(i, i+n): turn[n].add(i)
    assign = {s: "C" for s in ss}
    # beta bridges: parallel/antiparallel
    for a_i in range(len(ss)):
        i = ss[a_i]
        for a_j in range(a_i+1, len(ss)):
            j = ss[a_j]
            if abs(i-j) <= 2: continue
            par = (bond(i-1, j) and bond(j, i+1)) or (bond(j-1, i) and bond(i, j+1))
            anti = (bond(i, j) and bond(j, i)) or (bond(i-1, j+1) and bond(j-1, i+1))
            if par or anti:
                assign[i] = "E"; assign[j] = "E"
    # turns
    for n in (5,4,3):
        for i in turn[n]:
            for k in range(i+1, i+n+1):
                if k in assign and assign[k] == "C": assign[k] = "T"
    # helices (override turns)
    for n, code in ((4,"H"),(3,"G")):
        for i in ss:
            if i in turn[n] and (i+1) in turn[n]:
                for k in range(i+1, i+n+1):
                    if k in assign: assign[k] = code
    return assign, bond, hb

print("DSSP-lite ...")
ssB, bondB, hbB = dssp_chain("B")
ssA, bondA, hbA = dssp_chain("A")

def ss_context(ss, center, width=3):
    ks = list(range(center-width, center+width+1))
    return "".join(ss.get(k, "-") for k in ks), ss.get(center, "?")

# ---------- contacts ----------
def min_dist_between(idxA, idxB):
    d = np.linalg.norm(xyz[idxA][:, None, :] - xyz[idxB][None, :, :], axis=2)
    return float(d.min())

def atoms_near(idx, cutoff):
    """atoms of the whole complex within cutoff of any atom in idx (excluding own residue)."""
    ia, ib, dd = neighbor_pairs(xyz[idx], xyz, cutoff)
    out = []
    for a, b, d in zip(ia, ib, dd):
        if chain[ib[b]] == chain[idx[0]] and seq[ib[b]] == seq[idx[0]]: continue
        out.append((ib[b], float(d)))
    return out

# residue-level neighbor table
res_keys = sorted(residues.keys(), key=lambda k: (k[0], k[1]))
res_idx_flat = [residues[k]["idx"] for k in res_keys]
print("residue neighbor search 12 A ...")
# all residue-residue min distances within 12 A (chain B-B and B-A)
res_contacts = defaultdict(dict)  # (c,s) -> {(c2,s2): min dist}
for ci, k1 in enumerate(res_keys):
    idx1 = residues[k1]["idx"]
    ia, ib, dd = neighbor_pairs(xyz[idx1], xyz, 12.0)
    for a, b, d in zip(ia, ib, dd):
        if seq[b] < 0: continue
        k2 = (chain[b], int(seq[b]))
        if k2 == k1: continue
        cur = res_contacts[k1].get(k2)
        if cur is None or d < cur: res_contacts[k1][k2] = float(d)

# Interface: ERp90(B) residues contacting ERFAD(A) within 4.5 A (any heavy atom)
interface_B = {}
for k1 in res_keys:
    if k1[0] != "B": continue
    for k2, d in res_contacts[k1].items():
        if k2[0] == "A" and d <= 4.5:
            interface_B[k1[1]] = d

# FAD / NADPH atoms
lig = {c: np.where(chain == c)[0] for c in ("D", "E")}
names_D = [aname[i] for i in lig["D"]]
names_E = [aname[i] for i in lig["E"]]
print("FAD atom names", names_D)
print("NADPH atom names", names_E)
def ligand_atom(ligchain, name):
    for i in lig[ligchain]:
        if aname[i] == name: return i
    return None
FAD_C4A = ligand_atom("D", "C4A")
FAD_N5 = ligand_atom("D", "N5")
NDP_C4N = ligand_atom("E", "C4N")
print("C4a idx", FAD_C4A, xyz[FAD_C4A] if FAD_C4A is not None else None)

# ERp90 residues nearest to FAD-C4a
d_to_c4a = {}
for k1 in res_keys:
    if k1[0] != "B": continue
    idx1 = residues[k1]["idx"]
    d_to_c4a[k1[1]] = float(np.linalg.norm(xyz[idx1] - xyz[FAD_C4A], axis=1).min())
nearest_B_c4a = sorted(d_to_c4a.items(), key=lambda x: x[1])[:10]

# ERFAD residues contacting FAD within 4.5 A
erfad_fad_res = {}
for k1 in res_keys:
    if k1[0] != "A": continue
    idx1 = residues[k1]["idx"]
    d = float(np.linalg.norm(xyz[idx1][:, None, :] - xyz[lig["D"]][None, :, :], axis=2).min())
    erfad_fad_res[k1[1]] = d

# ---------- variant metrics ----------
def variant_report(c, up, width=5):
    m = up - off(c)
    idx = residues[(c, m)]["idx"]
    rn = residues[(c, m)]["comp"]
    sc = np.array([aname[i] not in BACKBONE for i in idx])
    bb = ~sc
    out = {"chain": c, "mature": m, "uniprot": up, "resname": rn}
    out["plddt"] = {"CA": float(plddt[idx][list(aname[idx]).index("CA")]), "mean": float(plddt[idx].mean()), "min": float(plddt[idx].min())}
    sa = res_sasa(idx)
    out["sasa_complex"] = sa["complex"]; out["sasa_isolated"] = sa["isolated"]
    out["sasa_sidechain_complex"] = float(sa_cpx[idx][sc].sum())
    out["sasa_backbone_complex"] = float(sa_cpx[idx][bb].sum())
    out["rel_sasa_complex_pct"] = 100 * sa["complex"] / MAXASA.get(rn, 200)
    out["rel_sasa_sidechain_pct_of_max"] = 100 * out["sasa_sidechain_complex"] / MAXASA.get(rn, 200)
    out["buried_area_at_interface"] = max(0.0, sa["isolated"] - sa["complex"])
    sc_str, ss = ss_context(ssB if c == "B" else ssA, m)
    out["ss"] = ss; out["ss_context"] = sc_str
    out["ss_B"] = ssB.get(m) if c == "B" else None
    # neighbor tables
    nb = defaultdict(float)
    for (c2, s2), d in res_contacts[(c, m)].items():
        nb[(c2, s2)] = d
    for cut in (4.5, 6.0, 8.0, 10.0):
        lst = sorted([(c2, s2, d) for (c2, s2), d in nb.items() if d <= cut], key=lambda x: x[2])
        out[f"neighbors_{cut}"] = [{"chain": c2, "mature": s2, "uniprot": upn(c2, s2),
                                      "resname": resname(c2, s2), "min_dist": round(d, 2)} for c2, s2, d in lst]
    # distances
    out["dist_FAD_C4a"] = round(float(np.linalg.norm(xyz[idx] - xyz[FAD_C4A], axis=1).min()), 2)
    out["dist_FAD_C4a_sidechain"] = round(float(np.linalg.norm(xyz[idx][sc] - xyz[FAD_C4A], axis=1).min()), 2) if sc.any() else None
    out["dist_FAD_any"] = round(float(np.linalg.norm(xyz[idx][:, None, :] - xyz[lig["D"]][None, :, :], axis=2).min()), 2)
    out["dist_NADPH_any"] = round(float(np.linalg.norm(xyz[idx][:, None, :] - xyz[lig["E"]][None, :, :], axis=2).min()), 2)
    out["dist_NADPH_C4N"] = round(float(np.linalg.norm(xyz[idx] - xyz[NDP_C4N], axis=1).min()), 2)
    # ERFAD nearest
    m_other = chain != c
    d_erfad = np.linalg.norm(xyz[idx][:, None, :] - xyz[m_other][None, :, :], axis=2)
    j = np.unravel_index(d_erfad.argmin(), d_erfad.shape)
    aidx = np.where(m_other)[0][j[1]]
    out["dist_otherchain_min"] = round(float(d_erfad.min()), 2)
    out["otherchain_nearest"] = {"chain": chain[aidx], "mature": int(seq[aidx]), "uniprot": upn(chain[aidx], int(seq[aidx])),
                                   "resname": comp[aidx], "atom": aname[aidx]}
    # nearest interface residue in own chain
    if c == "B" and interface_B:
        cand = sorted([(s2, d) for (c2, s2), d in nb.items() if c2 == "B" and s2 in interface_B], key=lambda x: x[1])
        out["nearest_interface_residue"] = [{"mature": s2, "uniprot": upn("B", s2), "resname": resname("B", s2), "min_dist": round(d, 2)} for s2, d in cand[:5]]
    # side-chain atom contacts (within 4.0 A)
    contacts = []
    for i in idx:
        if aname[i] in BACKBONE: continue
        dvec = np.linalg.norm(xyz - xyz[i], axis=1)
        for j2 in np.where(dvec <= 4.0)[0]:
            if j2 == i: continue
            k2 = (chain[j2], int(seq[j2])) if seq[j2] > 0 else (chain[j2], -1)
            if k2 == (c, m): continue
            contacts.append({"atom": aname[i], "partner_chain": chain[j2], "partner_mature": int(seq[j2]) if seq[j2] > 0 else None,
                             "partner_uniprot": upn(chain[j2], int(seq[j2])) if seq[j2] > 0 else None,
                             "partner_resname": comp[j2], "partner_atom": aname[j2], "dist": round(float(dvec[j2]), 2)})
    out["sidechain_contacts_4A"] = sorted(contacts, key=lambda x: x["dist"])
    # polar contacts (N/O/S to N/O/S < 3.6 A) involving side chain
    polar = [x for x in contacts if x["atom"][0] in "NOS" and x["partner_atom"][0] in "NOS" and x["dist"] < 3.6 and x["partner_chain"] in ("A","B")]
    out["polar_contacts_3.6A"] = polar
    # packing count: heavy atoms within 4.5 A of side-chain atoms
    cnt = 0
    for i in idx:
        if aname[i] in BACKBONE: continue
        dvec = np.linalg.norm(xyz - xyz[i], axis=1)
        cnt += int(((dvec <= 4.5) & (chain != c)).sum() + ((dvec <= 4.5) & (chain == c) & (seq != m)).sum())
    out["sidechain_heavy_atoms_within4.5_total"] = cnt
    out["n_sidechain_heavy"] = int(sc.sum())
    out["sidechain_atoms"] = [aname[i] for i in idx if aname[i] not in BACKBONE]
    return out

rep = {}
for lab, (c, up, wt, mut, rs) in VAR.items():
    rep[lab] = variant_report(c, up)
    rep[lab]["rsid"] = rs; rep[lab]["mut"] = mut
for lab, (c, up) in REF.items():
    rep["ref_" + lab] = variant_report(c, up)

# ---------- disulfides ----------
def disulfides(c):
    sg = [i for i in np.where(chain == c)[0] if comp[i] == "CYS" and aname[i] == "SG"]
    out = []
    for a_i in range(len(sg)):
        for b_i in range(a_i+1, len(sg)):
            d = float(np.linalg.norm(xyz[sg[a_i]] - xyz[sg[b_i]]))
            if d < 3.0:
                out.append({"cys1_mature": int(seq[sg[a_i]]), "cys2_mature": int(seq[sg[b_i]]),
                            "cys1_uniprot": upn(c, int(seq[sg[a_i]])), "cys2_uniprot": upn(c, int(seq[sg[b_i]])),
                            "sg_sg": round(d, 2), "seq_gap": int(seq[sg[b_i]] - seq[sg[a_i]])})
    return out
dis = {"A": disulfides("A"), "B": disulfides("B")}
print("disulfides", json.dumps(dis, indent=1))

# ---------- interface summary ----------
intA = {}
for k1 in res_keys:
    if k1[0] != "A": continue
    for k2, d in res_contacts[k1].items():
        if k2[0] == "B" and d <= 4.5: intA[k1[1]] = min(intA.get(k1[1], 99), d)
print("interface residues: ERp90", len(interface_B), "ERFAD", len(intA))
ii = sorted(interface_B.items())
print("ERp90 interface range:", ii[0], ii[-1])

# ---------- conserved contact-path search on ERp90 (and into ERFAD) ----------
# Conservation map is loaded from msa_analysis.json if present
cons = {}
cons_path = os.path.join(HERE, "msa_conservation.json")
if os.path.exists(cons_path):
    cons = {int(k): v for k, v in json.load(open(cons_path)).items()}
# Build residue graph on A+B: edge if min heavy-atom distance <= 5.0 A and |seq diff|>2 (different chain always allowed)
print("building residue contact graph ...")
G = defaultdict(dict)
for k1 in res_keys:
    if k1[0] not in ("A", "B"): continue
    for k2, d in res_contacts[k1].items():
        if k2[0] not in ("A", "B"): continue
        if k2 == k1: continue
        if k1[0] == k2[0] and abs(k1[1] - k2[1]) <= 2: continue
        if d <= 5.0:
            G[k1][k2] = d

import heapq
def dijkstra(start, targets, cost_fn):
    dist = {start: 0.0}; prev = {}; pq = [(0.0, start)]
    while pq:
        d, u = heapq.heappop(pq)
        if d > dist.get(u, 1e9): continue
        if u in targets: break
        for v, dd in G[u].items():
            c = cost_fn(u, v, dd)
            nd = d + c
            if nd < dist.get(v, 1e9):
                dist[v] = nd; prev[v] = u; heapq.heappush(pq, (nd, v))
    return dist, prev

def path_to(prev, target):
    p = [target]
    while p[-1] in prev: p.append(prev[p[-1]])
    return p[::-1]

targets_iface = {( "B", s) for s in interface_B}
paths = {}
for lab, (c, up, wt, mut, rs) in VAR.items():
    start = (c, up - OFFSET)
    for cost_name, cost_fn in [
        ("hops", lambda u, v, dd: 1.0),
        ("cons_weighted", lambda u, v, dd: 1.0 + (0 if u[0] != "B" else (2.0 if cons.get(u[1], 0) < 80 else 0.0)) + (0 if v[0] != "B" else (2.0 if cons.get(v[1], 0) < 80 else 0.0))),
    ]:
        dist, prev = dijkstra(start, targets_iface, cost_fn)
        if targets_iface & set(dist):
            tgt = min((t for t in targets_iface if t in dist), key=lambda t: dist[t])
            pth = path_to(prev, tgt)
            paths[f"{lab}__{cost_name}"] = {
                "cost": round(dist[tgt], 2),
                "path": [{"chain": k[0], "mature": k[1], "uniprot": upn(k[0], k[1]),
                          "resname": resname(*k), "cons": cons.get(k[1]) if k[0] == "B" else None} for k in pth],
                "n_hops": len(pth) - 1,
            }
# path from nearest ERp90 interface residue to FAD-C4a (nearest ERFAD residue)
erfad_c4a_res = [(s, d) for s, d in erfad_fad_res.items() if d <= 4.0]
print("ERFAD residues within 4 A of FAD:", sorted(erfad_c4a_res, key=lambda x: x[1])[:15])
tgt_fad = {("A", s) for s, d in erfad_c4a_res}
# also: from each variant to the closest ERFAD residue to C4a
for lab, (c, up, wt, mut, rs) in VAR.items():
    start = (c, up - OFFSET)
    dist, prev = dijkstra(start, tgt_fad, lambda u, v, dd: 1.0)
    if tgt_fad & set(dist):
        tgt = min((t for t in tgt_fad if t in dist), key=lambda t: dist[t])
        pth = path_to(prev, tgt)
        paths[f"{lab}__to_FAD_C4a_neighborhood"] = {
            "cost": round(dist[tgt], 2), "n_hops": len(pth) - 1,
            "path": [{"chain": k[0], "mature": k[1], "uniprot": upn(k[0], k[1]),
                      "resname": resname(*k), "cons": cons.get(k[1]) if k[0] == "B" else None} for k in pth],
        }

# ---------- PAE ----------
print("PAE ...")
fd = json.load(open(FULL))
tc = np.array(fd["token_chain_ids"]); tr = np.array(fd["token_res_ids"]); pae = np.array(fd["pae"])
tok = {}
for i, (c, r) in enumerate(zip(tc, tr)):
    if c in ("A", "B"):
        tok.setdefault((c, int(r)), i)
pae_out = {}
for lab, (c, up, wt, mut, rs) in VAR.items():
    m = up - OFFSET
    ti = tok[(c, m)]
    nbl = [(c2, s2) for (c2, s2), d in res_contacts[(c, m)].items() if d <= 10.0 and c2 in ("A", "B")]
    nb_tok = [tok[k] for k in nbl if k in tok]
    iface_tok = [tok[("B", s)] for s in interface_B]
    c4a_nb = [tok[("A", s)] for s, d in erfad_c4a_res if ("A", s) in tok]
    pae_out[lab] = {
        "pae_to_10A_neighbors_mean": round(float(pae[ti, nb_tok].mean()), 2) if nb_tok else None,
        "pae_to_10A_neighbors_max": round(float(pae[ti, nb_tok].max()), 2) if nb_tok else None,
        "pae_to_interface_residues_min": round(float(pae[ti, iface_tok].min()), 2),
        "pae_to_interface_residues_mean": round(float(pae[ti, iface_tok].mean()), 2),
        "pae_to_FAD_C4a_nb_residues_min": round(float(pae[ti, c4a_nb].min()), 2),
    }

# ---------- cross-model consistency ----------
models = {}
for mi in range(5):
    cp = os.path.join(HERE, "..", "af3", f"fold_erfad_erp90_fad_ndp_npb29_model_{mi}.cif")
    at = parse_cif_atoms(cp); a2 = build_atom_arrays(at)
    x2 = a2["xyz"]
    c2a = [i for i in range(len(a2["chain"])) if a2["chain"][i]=="D" and a2["atom"][i]=="C4A"][0]
    for lab, (c, up, wt, mut, rs) in VAR.items():
        m = up - OFFSET
        idx = [i for i in range(len(a2["chain"])) if a2["chain"][i]==c and a2["seq"][i]==m]
        prot = a2["chain"] != c
        d = np.linalg.norm(x2[idx][:, None, :] - x2[prot][None, :, :], axis=2)
        models.setdefault(lab, []).append({
            "model": mi,
            "plddt_ca": round(float(a2["plddt"][[i for i in idx if a2["atom"][i]=="CA"][0]]), 1),
            "dist_FAD_C4a": round(float(np.linalg.norm(x2[idx] - x2[c2a], axis=1).min()), 2),
            "dist_otherchain_min": round(float(d.min()), 2),
            "dist_FAD_any": round(float(np.linalg.norm(x2[idx][:, None, :] - x2[a2["chain"]=="D"][None, :, :], axis=2).min()), 2),
        })

out = {
    "file": os.path.relpath(CIF), "n_atoms": int(len(xyz)),
    "variant_metrics": rep, "disulfides": dis,
    "interface_B_residues": {str(k): round(v, 2) for k, v in sorted(interface_B.items())},
    "interface_A_count": len(intA),
    "nearest_ERp90_residues_to_FAD_C4a": [(int(s), upn("B", int(s)), resname("B", s), round(d, 2)) for s, d in nearest_B_c4a],
    "paths": paths, "pae": pae_out, "cross_model": models,
    "ssB": "".join(ssB.get(s, "?") for s in sorted(ssB)),
    "ssB_offset": min(ssB),
}
with open(os.path.join(HERE, "structure_analysis.json"), "w") as fh:
    json.dump(out, fh, ensure_ascii=False, indent=1, default=str)
print("wrote structure_analysis.json")

# console summary
for lab in VAR:
    r = rep[lab]
    print("\n==", lab, r["resname"], "mature", r["mature"], "UniProt", r["uniprot"])
    for k in ("plddt","ss","ss_context","sasa_complex","sasa_isolated","rel_sasa_complex_pct","sasa_sidechain_complex","buried_area_at_interface",
              "dist_FAD_C4a","dist_FAD_any","dist_NADPH_any","dist_otherchain_min","otherchain_nearest","nearest_interface_residue"):
        print("  ", k, r[k])
    print("   neighbors<=6:", [(x["resname"], x["mature"], x["min_dist"]) for x in r["neighbors_6.0"]])
    print("   neighbors<=8 n=", len(r["neighbors_8.0"]), [(x["resname"], x["mature"]) for x in r["neighbors_8.0"]])
    print("   polar:", [(x["atom"], x["partner_resname"], x["partner_mature"], x["partner_atom"], x["dist"]) for x in r["polar_contacts_3.6A"]])
print("\nnearest ERp90 to FAD-C4a:", out["nearest_ERp90_residues_to_FAD_C4a"])
for k, v in paths.items():
    print(k, v["n_hops"], "->", " - ".join(f"{x['resname']}{x['uniprot'] if x['chain']!='D' else ''}({x['chain']})" for x in v["path"]))
print(json.dumps(pae_out, indent=1))
