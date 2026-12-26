"""Deep-MSA conservation / substitution spectrum analysis for ERp90 (TXNDC16) AF3 MSAs.
Columns are indexed in mature ERp90 numbering (query = mature 798 aa; UniProt = column + 27).
"""
import os, json, sys
from collections import Counter, defaultdict
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
MSA_DIR = os.path.join(HERE, "..", "af3", "msas")
FILES = {
    "unpaired_b": "fold_erfad_erp90_fad_ndp_npb29_unpaired_msa_chains_b.a3m",
    "paired_b": "fold_erfad_erp90_fad_ndp_npb29_paired_msa_chains_b.a3m",
    "unpaired_a": "fold_erfad_erp90_fad_ndp_npb29_unpaired_msa_chains_a.a3m",
    "paired_a": "fold_erfad_erp90_fad_ndp_npb29_paired_msa_chains_a.a3m",
}

def read_a3m(path):
    seqs = []; names = []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                names.append(line[1:]); seqs.append([])
            elif seqs:
                seqs[-1].append(line)
    out = []
    for s in seqs:
        s = "".join(s).upper()
        out.append(s.replace("-", ""))  # remove lowercase insertions already uppercased? a3m: lower = insertion
    # NOTE: upper() converts insertion lowercase to uppercase; need to strip lowercase BEFORE upper
    return names, out

def read_a3m_correct(path):
    seqs = []; names = []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                names.append(line[1:]); seqs.append([])
            elif seqs:
                seqs[-1].append(line.strip())
    out = []
    for parts in seqs:
        s = "".join(parts)
        # a3m: lowercase = insertion (remove), uppercase/'-' = match states
        match = "".join(ch for ch in s if ch.isupper() or ch == "-")
        out.append(match)
    return names, out

def analyze(key, qlen=None):
    names, seqs = read_a3m_correct(os.path.join(MSA_DIR, FILES[key]))
    query = seqs[0]
    L = len(query)
    n = len(seqs)
    # check length consistency
    lens = Counter(len(s) for s in seqs)
    good = [s for s in seqs if len(s) == L]
    bad = n - len(good)
    arr = np.array([list(s) for s in good])  # (n, L)
    counts = []
    for j in range(L):
        col = arr[:, j]
        ng = col[col != "-"]
        c = Counter(ng.tolist())
        counts.append(c)
    return {"n_total": n, "n_len_match": len(good), "n_other_len": bad, "query": query, "lens": dict(lens), "counts": counts}

res = {}
for key in ("unpaired_b", "paired_b", "unpaired_a", "paired_a"):
    print("reading", key)
    r = analyze(key)
    res[key] = r
    print(key, "n_total", r["n_total"], "len_match", r["n_len_match"], "lens", r["lens"])

def conservation_profile(r):
    q = r["query"]; L = len(q)
    cons = []; gap = []; nongap = []
    for j in range(L):
        c = r["counts"][j]; ng = sum(c.values())
        cons.append(round(100.0 * c.get(q[j], 0) / ng, 1) if ng else 0.0)
        gap.append(round(100.0 * (r["n_len_match"] - ng) / r["n_len_match"], 1))
        nongap.append(ng)
    return cons, gap, nongap

out = {}
for key in ("unpaired_b", "paired_b"):
    r = res[key]
    cons, gap, nongap = conservation_profile(r)
    out[key] = {"n_total": r["n_total"], "n_len_match": r["n_len_match"], "cons": cons, "gap": gap, "nongap": nongap}
    print(key, "mean conservation", round(float(np.mean(cons)), 1), "median", round(float(np.median(cons)), 1))

U = res["unpaired_b"]; qb = U["query"]
cons, gap, nongap = conservation_profile(U)
# save conservation map (mature numbering) for the structure script
json.dump({str(i + 1): cons[i] for i in range(len(cons))}, open(os.path.join(HERE, "msa_conservation.json"), "w"))

POS = {  # UniProt numbering
    "A180": 180, "T186": 186, "D564": 564, "E486*": 486, "D373": 373,
}
report = {"msa_file": FILES["unpaired_b"], "n_total": U["n_total"], "n_len_match": U["n_len_match"],
          "overall": {"mean_cons": round(float(np.mean(cons)), 1), "median_cons": round(float(np.median(cons)), 1)}}

print("\n== Variant positions, MSA (unpaired_b) ==")
var_pos = {}
for lab, up in POS.items():
    m = up - 27
    c = U["counts"][m - 1]; ng = sum(c.values())
    top = c.most_common(12)
    var_pos[lab] = {"uniprot": up, "mature": m, "query_res": qb[m - 1], "nongap": ng, "gap_pct": round(100*(U["n_len_match"]-ng)/U["n_len_match"], 1),
                    "cons_pct": round(100*c.get(qb[m-1],0)/ng, 1) if ng else None,
                    "top_aa": [[a, k, round(100*k/ng, 1)] for a, k in top],
                    "G_pct": round(100*c.get("G", 0)/ng, 1) if ng else None,
                    "S_pct": round(100*c.get("S", 0)/ng, 1) if ng else None}
    print(lab, var_pos[lab])

print("\n== Check the earlier report's positions (mature 180,186,564) ==")
for m in (180, 186, 564, 173, 174, 177, 178, 189, 153, 159, 537):
    c = U["counts"][m - 1]; ng = sum(c.values())
    print(m, "UniProt", m + 27, qb[m-1], "cons", round(100*c.get(qb[m-1],0)/ng,1), "gap%", round(100*(U["n_len_match"]-ng)/U["n_len_match"],1), c.most_common(3))

# Cysteines & neighbors
cys_pos = [i + 1 for i, ch in enumerate(qb) if ch == "C"]
cys = {}
for m in cys_pos:
    c = U["counts"][m - 1]; ng = sum(c.values())
    cys[f"{m}({m+27})"] = {"cons_pct": round(100*c.get("C", 0)/ng, 1), "top": [[a, k] for a, k in c.most_common(4)]}
report["cys_conservation"] = cys
print("\nCys:", json.dumps(cys, indent=0))

# Highly conserved neighbors: top conserved positions in ERp90 (10 A window of variant positions will be combined later)
order = sorted(range(len(cons)), key=lambda j: -cons[j])
report["top_conserved_positions"] = [{"mature": j + 1, "uniprot": j + 28, "res": qb[j], "cons": cons[j], "gap": gap[j]} for j in order[:30]]
print("\ntop conserved:", [(x["mature"], x["res"], x["cons"]) for x in report["top_conserved_positions"]])

# substitution spectrum near variants
for lab, up in POS.items():
    m = up - 27
    ctx = {}
    for k in range(m - 6, m + 6):
        if k < 1 or k > len(qb): continue
        c = U["counts"][k - 1]; ng = sum(c.values())
        ctx[f"{qb[k-1]}{k}"] = {"cons": round(100*c.get(qb[k-1],0)/ng, 1), "gap": round(100*(U["n_len_match"]-ng)/U["n_len_match"], 1),
                                "top": [[a, round(100*k2/ng, 1)] for a, k2 in c.most_common(4)]}
    var_pos[lab]["context_11"] = ctx

# Sensitivity: paired_b
r2 = res["paired_b"]; cons2, gap2, ng2 = conservation_profile(r2)
report["paired_sensitivity"] = {}
for lab, up in POS.items():
    m = up - 27
    c = r2["counts"][m - 1]; ng = sum(c.values())
    report["paired_sensitivity"][lab] = {"n_total": r2["n_total"], "n_len_match": r2["n_len_match"], "cons_pct": round(100*c.get(qb[m-1],0)/ng, 1) if ng else None,
                                          "gap_pct": round(100*(r2["n_len_match"]-ng)/r2["n_len_match"], 1), "top": [[a, k] for a, k in c.most_common(4)]}
print("\npaired sensitivity:", json.dumps(report["paired_sensitivity"], indent=0))

# gap in paired vs unpaired: the 71-73% gap claim check
report["variant_positions"] = var_pos
json.dump(report, open(os.path.join(HERE, "msa_analysis.json"), "w"), ensure_ascii=False, indent=1)
print("\nwrote msa_analysis.json")
