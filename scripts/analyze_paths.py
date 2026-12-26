"""Non-local residue-contact graph paths (variant -> ERFAD interface -> FAD-C4a) + domain-level interface/PAE summary."""
import json, os, sys, heapq
import numpy as np
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from structlib import parse_cif_atoms, build_atom_arrays, neighbor_pairs

CIF = os.path.join(HERE, "..", "af3", "fold_erfad_erp90_fad_ndp_npb29_model_0.cif")
FULL = os.path.join(HERE, "..", "af3", "fold_erfad_erp90_fad_ndp_npb29_full_data_0.json")
OFF = {"A": 26, "B": 27}
cons = {int(k): v for k, v in json.load(open(os.path.join(HERE, "msa_conservation.json"))).items()}

atoms = parse_cif_atoms(CIF); A = build_atom_arrays(atoms)
xyz = A["xyz"]; chain = A["chain"]; seq = A["seq"]; comp = A["comp"]; aname = A["atom"]
res_idx = {}
for i in range(len(chain)):
    if seq[i] < 0: continue
    res_idx.setdefault((chain[i], int(seq[i])), []).append(i)
res_idx = {k: np.array(v) for k, v in res_idx.items()}
keys = sorted(res_idx)

def rn(k): return str(comp[res_idx[k][0]])
def up(k): return k[1] + OFF.get(k[0], 0)

# contacts <= 5.0 A between residues
pairs = set(); dist = {}
for k1 in keys:
    if k1[0] not in ("A", "B"): continue
    ia, ib, dd = neighbor_pairs(xyz[res_idx[k1]], xyz, 5.5)
    for a, b, d in zip(ia, ib, dd):
        if seq[b] < 0: continue
        k2 = (chain[b], int(seq[b]))
        if k2 == k1 or k2[0] not in ("A", "B"): continue
        if d <= 5.0:
            pairs.add((k1, k2)); dist[(k1, k2)] = min(dist.get((k1, k2), 99), float(d))

interface_B = sorted({k1[1] for (k1, k2) in pairs if k1[0] == "B" and k2[0] == "A"} |
                     {k2[1] for (k1, k2) in pairs if k2[0] == "B" and k1[0] == "A"})
# domains (mature numbering, from Pfam/InterPro Q9P2K2 minus 27)
DOM = [("Trx1_PF24508", 1, 103), ("Trx2_PF24509", 104, 223), ("Trx3_PF24510", 224, 314), ("Trx4_PF00085", 367, 466),
       ("Trx5_PF13848", 506, 695), ("Cterm", 696, 798), ("linker_315-366", 315, 366), ("linker_467-505", 467, 505)]
def dom_of(m):
    for n, a, b in DOM:
        if a <= m <= b: return n
    return "?"

# interface by domain
iface_dom = defaultdict(list)
for s in interface_B:
    iface_dom[dom_of(s)].append(s)
print("Interface ERp90 residues by domain:")
for n, a, b in DOM:
    lst = sorted(iface_dom.get(n, []))
    span = (min(lst), max(lst)) if lst else None
    print(f"  {n:16s} len {b-a+1:3d}  n_iface {len(lst):3d}  span {span}")

# graph: intra-chain edges need |i-j| >= 5 (non-local); inter-chain any
G = defaultdict(dict)
for (k1, k2) in pairs:
    for (u, v) in ((k1, k2), (k2, k1)):
        if u[0] == v[0] and abs(u[1] - v[1]) < 5: continue
        G[u][v] = min(G[u].get(v, 99), dist[(k1, k2)])

def dijkstra(start, targets, cost_fn):
    D = {start: 0.0}; P = {}; pq = [(0.0, start)]
    while pq:
        d, u = heapq.heappop(pq)
        if d > D.get(u, 1e12): continue
        if u in targets: return D, P, u
        for v in G[u]:
            nd = d + cost_fn(u, v)
            if nd < D.get(v, 1e12):
                D[v] = nd; P[v] = u; heapq.heappush(pq, (nd, v))
    return D, P, None

def trace(P, t):
    p = [t]
    while p[-1] in P: p.append(P[p[-1]])
    return p[::-1]

VAR = {"A180G": ("B", 180), "T186S(T186P)": ("B", 186), "D564G": ("B", 564)}
# FAD-C4a neighbourhood in ERFAD: residues within 4.5 A of C4A
c4i = [i for i in range(len(chain)) if chain[i] == "D" and aname[i] == "C4A"][0]
c4_nb = set()
for i in range(len(chain)):
    if chain[i] == "A" and np.linalg.norm(xyz[i] - xyz[c4i]) <= 4.5:
        c4_nb.add(("A", int(seq[i])))
tgt_iface = {("B", s) for s in interface_B}
tgt_c4 = c4_nb

cost_hops = lambda u, v: 1.0
def cost_cons(u, v):
    pen = 0.0
    for k in (u, v):
        if k[0] == "B" and cons.get(k[1], 0) < 80: pen += 2.0
        if k[0] == "A": pen += 0.5  # mild penalty for inter-chain crossings
    return 1.0 + pen

out = {"interface_by_domain": {n: sorted(iface_dom.get(n, [])) for n, a, b in DOM},
       "domains": DOM, "paths": {}}
for lab, (c, upos) in VAR.items():
    start = (c, upos - OFF[c])
    for cname, cf in (("hops", cost_hops), ("cons_weighted", cost_cons)):
        D, P, t = dijkstra(start, tgt_iface, cf)
        if t is not None:
            pth = trace(P, t)
            out["paths"][f"{lab}__to_interface__{cname}"] = {
                "n_hops": len(pth) - 1, "cost": round(D[t], 2),
                "path": [{"chain": k[0], "mature": k[1], "uniprot": up(k), "res": rn(k), "cons": cons.get(k[1]) if k[0] == "B" else None} for k in pth]}
        D, P, t = dijkstra(start, tgt_c4, cf)
        if t is not None:
            pth = trace(P, t)
            out["paths"][f"{lab}__to_FAD_C4a_neighborhood__{cname}"] = {
                "n_hops": len(pth) - 1, "cost": round(D[t], 2),
                "path": [{"chain": k[0], "mature": k[1], "uniprot": up(k), "res": rn(k), "cons": cons.get(k[1]) if k[0] == "B" else None} for k in pth]}

# conserved-only subgraph reachability: can the variant reach the interface using only ERp90 nodes with cons>=80?
for lab, (c, upos) in VAR.items():
    start = (c, upos - OFF[c])
    seen = {start}; dq = [start]
    while dq:
        u = dq.pop()
        for v in G[u]:
            if v in seen: continue
            if v[0] == "B" and cons.get(v[1], 0) < 80: continue
            seen.add(v); dq.append(v)
    hit = sorted([s for s in interface_B if ("B", s) in seen])
    out["paths"].setdefault("conserved80_reach", {})[lab] = {"n_nodes_reached_B": len([k for k in seen if k[0] == "B"]),
                                                              "n_iface_reached": len(hit), "iface_reached": hit[:20],
                                                              "reaches_FAD_C4a_nb": any(k in seen for k in tgt_c4)}

# domain-level PAE (mean over tokens of domain pairs) from full_data_0
fd = json.load(open(FULL)); tc = np.array(fd["token_chain_ids"]); tr = np.array(fd["token_res_ids"]); pae = np.array(fd["pae"])
tok = {}
for i, (c, r) in enumerate(zip(tc, tr)):
    if c in ("A", "B"): tok.setdefault((c, int(r)), i)
toks_of = lambda ch, a, b: [tok[(ch, s)] for s in range(a, b + 1) if (ch, s) in tok]
dom_pae = {}
domtok = {n: toks_of("B", a, b) for n, a, b in DOM}
for n, a, b in DOM:
    row = {}
    for m2, a2, b2 in DOM:
        if n == m2: continue
        sub = pae[np.ix_(domtok[n], domtok[m2])]
        row[m2] = round(float(sub.mean()), 1)
    # to ERFAD
    row["ERFAD_all"] = round(float(pae[np.ix_(domtok[n], toks_of("A", 1, 658))].mean()), 1)
    row["ERFAD_C4a_nb"] = round(float(pae[np.ix_(domtok[n], [tok[k] for k in c4_nb if k in tok])].mean()), 1)
    dom_pae[n] = row
out["domain_pae_mean"] = dom_pae

# cross-model: which models put Trx2 in contact with ERFAD; domain placement
out["cross_model_contacts"] = {}
for mi in range(5):
    at = parse_cif_atoms(os.path.join(HERE, "..", "af3", f"fold_erfad_erp90_fad_ndp_npb29_model_{mi}.cif"))
    a2 = build_atom_arrays(at)
    x2 = a2["xyz"]; ch2 = a2["chain"]; sq2 = a2["seq"]
    d = {}
    for n, a0, b0 in DOM[:5]:
        idxB = [i for i in range(len(ch2)) if ch2[i] == "B" and a0 <= sq2[i] <= b0]
        idxA = np.where(ch2 == "A")[0]
        dd = np.linalg.norm(x2[idxB][:, None, :] - x2[idxA][None, :, :], axis=2).min()
        c4 = [i for i in range(len(ch2)) if ch2[i] == "D" and a2["atom"][i] == "C4A"][0]
        dc4 = float(np.linalg.norm(x2[idxB][:, None, :] - x2[c4][None, :], axis=2).min())
        d[n] = {"min_to_ERFAD": round(float(dd), 2), "min_to_FAD_C4a": round(dc4, 2),
                "n_contact_res": int(len({int(sq2[i]) for i in idxB if np.linalg.norm(x2[i] - x2[idxA], axis=1).min() <= 4.5}))}
    out["cross_model_contacts"][f"model_{mi}"] = d

json.dump(out, open(os.path.join(HERE, "path_analysis.json"), "w"), ensure_ascii=False, indent=1)
print("\nPATHS")
for k, v in out["paths"].items():
    if "path" in v:
        print(k, v["n_hops"], "|", " - ".join(f"{x['res']}{x['uniprot']}({x['chain']})" for x in v["path"]))
    else:
        print(k, v)
print("\nDOMAIN PAE")
for n, row in dom_pae.items(): print(" ", n, row)
print("\nCROSS-MODEL (min dist domain->ERFAD / domain->C4a / n contact res)")
for k, v in out["cross_model_contacts"].items():
    print(" ", k, {n: (d["min_to_ERFAD"], d["min_to_FAD_C4a"], d["n_contact_res"]) for n, d in v.items()})
