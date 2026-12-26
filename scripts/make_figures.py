#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Regenerate Figures 1-3 (300 dpi) for the ERp90 (TXNDC16) 6-BT variant-mechanism preprint.

Reads results/verified_numbers.json, results/structure_analysis.json,
results/msa_conservation.json, results/msa_analysis.json and results/predictor_comparison.csv.
Run:  python3 scripts/make_figures.py
"""
from __future__ import annotations

import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Rectangle, FancyArrowPatch

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "results"
FIG = ROOT / "figures"
FIG.mkdir(exist_ok=True)

NAVY = "#1B2A41"
NAVY2 = "#2C4360"
TERRA = "#B05A3C"
GOLD = "#B08A3C"
GREEN = "#2B6654"
SLATE = "#54657A"
MUTED = "#7F8C9A"
LIGHT = "#C7D0DA"
BG = "#FBFAF7"
GRID = "#E4E9EF"
RED = "#8E4139"

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 7.2,
    "axes.titlesize": 8.3,
    "axes.titleweight": "bold",
    "axes.labelsize": 7.4,
    "axes.edgecolor": "#6D7A89",
    "axes.linewidth": 0.8,
    "xtick.color": "#435161",
    "ytick.color": "#435161",
    "text.color": "#1F2937",
    "figure.facecolor": "white",
    "savefig.facecolor": "white",
    "pdf.fonttype": 42,
})

VN = json.loads((RES / "verified_numbers.json").read_text())
SA = json.loads((RES / "structure_analysis.json").read_text())
MSC = {int(k): float(v) for k, v in json.loads((RES / "msa_conservation.json").read_text()).items()}
MSA = json.loads((RES / "msa_analysis.json").read_text())

VAR_COL = {"A180G": NAVY, "T186P": GOLD, "D564G": TERRA}
VAR_LABEL = {"A180G": "Ala180Gly (rs117463339)", "T186P": "Thr186Pro (rs141268117)", "D564G": "Asp564Gly (rs61744423)"}

DOMS = [
    ("Trx1", "PF24508", 1, 103, "#A9C6DE"),
    ("Trx2", "PF24509", 104, 223, "#5F93BE"),
    ("Trx3", "PF24510", 224, 314, "#A9C6DE"),
    ("Trx4", "PF00085", 367, 466, "#E8B072"),
    ("Trx5", "PF13848", 506, 695, "#D9793A"),
    ("C-term", "", 696, 798, "#B7CFA8"),
]
DISULFIDES = [(57, 66, "C57–C66"), (189, 199, "C189–C199"), (422, 429, "C422–C429")]
VAR_POS = {"A180G": 153, "T186P": 159, "D564G": 537}


# ====================================================================== Figure 1
def figure1():
    fig = plt.figure(figsize=(9.6, 8.9))
    gs = fig.add_gridspec(2, 1, height_ratios=[1.0, 1.42], hspace=0.42)

    # ---------------- Panel A: domain architecture
    ax = fig.add_subplot(gs[0])
    ax.set_xlim(-10, 815)
    ax.set_ylim(-1.50, 1.32)
    ax.set_yticks([])
    ax.set_xlabel("ERp90 (TXNDC16) mature residue number (UniProt Q9P2K2 = mature + 27)")
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)
    ax.tick_params(axis="y", left=False)
    ax.set_title("A  ERp90 domain architecture, disulfide bridges, ERFAD interface and the three 6-BT GWAS substitutions",
                 loc="left")
    for name, pf, s, e, col in DOMS:
        ax.add_patch(Rectangle((s, 0.0), e - s, 0.58, facecolor=col, edgecolor="#3E5366", lw=0.7, zorder=2))
        ax.text((s + e) / 2, 0.42, name, ha="center", va="center", fontsize=7.4, fontweight="bold",
                color="white" if col in ("#5F93BE", "#D9793A") else NAVY, zorder=3)
        if pf:
            ax.text((s + e) / 2, 0.185, pf, ha="center", va="center", fontsize=5.6,
                    color="white" if col in ("#5F93BE", "#D9793A") else NAVY2, zorder=3)
    # linkers
    for s, e in [(315, 366), (467, 505)]:
        ax.plot([s, e], [0.29, 0.29], color="#9AA9B8", lw=1.0, zorder=1)

    # disulfide arcs above the bar (quadratic in data units so they are visible at any span)
    tt = np.linspace(0, 1, 40)
    for c1, c2, lab in DISULFIDES:
        hh = 0.15 if (c2 - c1) < 20 else 0.22
        ax.plot(c1 + (c2 - c1) * tt, 0.60 + hh * 4 * tt * (1 - tt), color=GREEN, lw=1.1, zorder=3)
        ax.text((c1 + c2) / 2, 0.60 + hh + 0.02, lab, ha="center", va="bottom", fontsize=5.9, color=GREEN)

    # ERFAD interface ticks (mature numbering)
    iface = sorted(int(k) for k in SA["interface_B_residues"])
    for r in iface:
        ax.plot([r, r], [-0.02, -0.15], color=RED, lw=1.2, solid_capstyle="butt", zorder=2)
    ax.text(2, -1.34, f"Red ticks = ERFAD interface residues (≤4.5 Å, n={len(iface)}); none of Ala180 / Thr186 / Asp564 is in the interface",
            fontsize=6.2, color=RED, va="top")

    # N-glycosylation and DKEL markers
    ax.plot([433], [-0.045], marker="D", ms=4.2, color=GOLD, zorder=4, clip_on=False)
    ax.text(433, -0.20, "N433 glycan", ha="center", va="top", fontsize=5.8, color=GOLD)
    ax.plot([790.5], [-0.045], marker="s", ms=4.0, color=SLATE, zorder=4, clip_on=False)
    ax.text(789, -0.20, "DKEL 789–792", ha="center", va="top", fontsize=5.8, color=SLATE)

    # variant markers below the bar
    ax.plot([VAR_POS["A180G"]], [-0.04], marker="v", ms=6.5, color=NAVY, zorder=5, clip_on=False)
    ax.annotate("Ala180Gly\nrs117463339", xy=(VAR_POS["A180G"], -0.06), xytext=(VAR_POS["A180G"] - 6, -0.66),
                ha="right", va="top", fontsize=6.4, color=NAVY, fontweight="bold",
                arrowprops=dict(arrowstyle="-", color=NAVY, lw=0.8, shrinkA=0, shrinkB=2))
    ax.plot([VAR_POS["T186P"]], [-0.04], marker="v", ms=6.5, color=GOLD, zorder=5, clip_on=False)
    ax.annotate("Thr186Pro\nrs141268117", xy=(VAR_POS["T186P"], -0.06), xytext=(VAR_POS["T186P"] + 8, -0.66),
                ha="left", va="top", fontsize=6.4, color=GOLD, fontweight="bold",
                arrowprops=dict(arrowstyle="-", color=GOLD, lw=0.8, shrinkA=0, shrinkB=2))
    ax.plot([VAR_POS["D564G"]], [-0.04], marker="v", ms=6.5, color=TERRA, zorder=5, clip_on=False)
    ax.annotate("Asp564Gly\nrs61744423", xy=(VAR_POS["D564G"], -0.06), xytext=(VAR_POS["D564G"], -0.66),
                ha="center", va="top", fontsize=6.4, color=TERRA, fontweight="bold",
                arrowprops=dict(arrowstyle="-", color=TERRA, lw=0.8, shrinkA=0, shrinkB=2))

    # ---------------- Panel B: distance map
    ax2 = fig.add_subplot(gs[1])
    targets = ["FAD-C4a", "FAD (any atom)", "NADPH (any atom)", "ERFAD surface\n(nearest atom)",
               "ERFAD interface\n(nearest residue)", "nearest disulfide", "N433 glycan", "DKEL motif"]
    dt = VN["structure"]["distance_targets_A"]
    data = {
        "A180G": [dt["FAD-C4a"][0], dt["FAD any atom"][0], dt["NADPH any atom"][0], dt["ERFAD nearest atom"][0],
                  dt["ERFAD nearest interface residue"][0], min(dt["disulfide C57-C66"][0], dt["disulfide C189-C199"][0], dt["disulfide C422-C429"][0]),
                  dt["N-glycosylation N433"][0], dt["DKEL motif (mature 789)"][0]],
        "T186P": [dt["FAD-C4a"][1], dt["FAD any atom"][1], dt["NADPH any atom"][1], dt["ERFAD nearest atom"][1],
                  dt["ERFAD nearest interface residue"][1], min(dt["disulfide C57-C66"][1], dt["disulfide C189-C199"][1], dt["disulfide C422-C429"][1]),
                  dt["N-glycosylation N433"][1], dt["DKEL motif (mature 789)"][1]],
        "D564G": [dt["FAD-C4a"][2], dt["FAD any atom"][2], dt["NADPH any atom"][2], dt["ERFAD nearest atom"][2],
                  dt["ERFAD nearest interface residue"][2], min(dt["disulfide C57-C66"][2], dt["disulfide C189-C199"][2], dt["disulfide C422-C429"][2]),
                  dt["N-glycosylation N433"][2], dt["DKEL motif (mature 789)"][2]],
    }
    y = np.arange(len(targets))[::-1]
    h = 0.26
    for i, key in enumerate(("A180G", "T186P", "D564G")):
        off = (i - 1) * h
        bars = ax2.barh(y + off, data[key], height=h * 0.92, color=VAR_COL[key],
                        edgecolor="white", lw=0.4, label=VAR_LABEL[key], zorder=3)
        for yy, val in zip(y + off, data[key]):
            ax2.text(val + 1.2, yy, f"{val:.1f}", va="center", ha="left", fontsize=5.9,
                     color=VAR_COL[key], fontweight="bold")
    ax2.set_yticks(y)
    ax2.set_yticklabels(targets)
    ax2.set_xlim(0, 118)
    ax2.set_xlabel("minimum heavy-atom distance from the variant residue (Å, AF3 holo model_0)")
    ax2.set_title("B  The three substitutions sit far from the FAD-C4a centre and outside the ERFAD interface",
                  loc="left")
    ax2.grid(axis="x", color=GRID, lw=0.6, zorder=0)
    ax2.set_axisbelow(True)
    for s in ("top", "right"):
        ax2.spines[s].set_visible(False)
    from matplotlib.lines import Line2D
    ax2.axvline(25.38, color=MUTED, ls=(0, (4, 3)), lw=0.9, zorder=1)
    ax2.axvline(27.63, color=NAVY2, ls="-", lw=1.0, zorder=1)
    h1 = Line2D([0], [0], color=MUTED, ls=(0, (4, 3)), lw=0.9,
                label="old memo 25.38 Å (Asp454 OD2) — not reproduced")
    h2 = Line2D([0], [0], color=NAVY2, lw=1.0,
                label="ERp90 closest atom → FAD-C4a: Lys97 NZ 27.63 Å (model_0)")
    hd, lb = ax2.get_legend_handles_labels()
    ax2.legend(hd + [h1, h2], lb + [h1.get_label(), h2.get_label()], loc="upper center",
               bbox_to_anchor=(0.5, -0.17), ncol=2, fontsize=6.0, frameon=False)

    fig.savefig(FIG / "fig1_erp90_domain_and_distances.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


# ====================================================================== Figure 2
def figure2():
    fig = plt.figure(figsize=(9.6, 7.6))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.0, 1.05], width_ratios=[1.0, 1.12], hspace=0.42, wspace=0.22)

    # -------- Panel A: conservation profile
    ax = fig.add_subplot(gs[0, :])
    xs = np.arange(1, 799)
    ys = np.array([MSC[i] for i in xs])
    for name, pf, s, e, col in DOMS:
        ax.add_patch(Rectangle((s, 0), e - s + 1, 100, facecolor=col, alpha=0.14, lw=0, zorder=0))
    ax.fill_between(xs, 0, ys, color="#9FB1C4", lw=0, zorder=1)
    ax.plot(xs, ys, color=NAVY2, lw=0.7, zorder=2)
    ax.axhline(MSA["overall"]["mean_cons"], color=MUTED, ls=(0, (4, 3)), lw=0.8, zorder=1)
    ax.text(793, MSA["overall"]["mean_cons"] + 2, f"mean {MSA['overall']['mean_cons']:.1f}%", fontsize=5.8,
            color=MUTED, ha="right", va="bottom",
            bbox=dict(facecolor="white", edgecolor="none", alpha=0.75, pad=0.8))
    marks = [(153, "Ala180Gly", NAVY, 100, "left"), (159, "Thr186Pro", GOLD, 56, "right"), (537, "Asp564Gly", TERRA, 100, "left")]
    for pos, lab, col, ytxt, ha in marks:
        ax.axvline(pos, color=col, lw=1.3, zorder=4)
        dx = 4 if ha == "left" else -4
        ax.text(pos + dx, ytxt, f"{lab} {ys[pos - 1]:.1f}%", fontsize=5.9, color=col, fontweight="bold",
                va="top", ha=ha, zorder=6,
                bbox=dict(facecolor="white", edgecolor="none", alpha=0.72, pad=1.0))
    for name, pf, s, e, col in DOMS:
        ax.text((s + e) / 2, 4, name, fontsize=6.0, color=NAVY2, ha="center")
    ax.set_xlim(1, 798)
    ax.set_ylim(0, 102)
    ax.set_ylabel("% identity (non-gap)")
    ax.set_xlabel("ERp90 mature residue number")
    ax.set_title("A  Deep-MSA conservation (AF3 unpaired MSA, n = 9,560; gap 94% / 94% / 85% at the three variant columns)",
                 loc="left")
    ax.grid(axis="y", color=GRID, lw=0.6)
    ax.set_axisbelow(True)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)

    # -------- Panel B: substitution spectra
    axb = fig.add_subplot(gs[1, 0])
    positions = [("A180", "Ala180Gly", "G"), ("T186", "Thr186Pro", "P"), ("D564", "Asp564Gly", "G")]
    ybase = np.arange(len(positions))[::-1]
    grey = "#C9D3DD"
    for yi, (pk, lab, mutaa) in zip(ybase, positions):
        vp = MSA["variant_positions"][pk]
        top = vp["top_aa"][:7]
        left = 0.0
        for aa, count, pct in top:
            col = NAVY if aa == vp["query_res"] else (TERRA if aa == mutaa else grey)
            axb.barh(yi, pct, left=left, height=0.62, color=col, edgecolor="white", lw=0.5)
            if pct >= 9.0:
                axb.text(left + pct / 2, yi, f"{aa} {pct:.1f}", ha="center", va="center", fontsize=6.0,
                         color="white" if col in (NAVY, TERRA) else NAVY2,
                         fontweight="bold" if col in (NAVY, TERRA) else "normal")
            left += pct
        axb.barh(yi, 100 - left, left=left, height=0.62, color="#EDF1F5", edgecolor="white", lw=0.5)
    axb.set_yticks(ybase)
    axb.set_yticklabels(["Ala180 (mature 153)", "Thr186 (mature 159)", "Asp564 (mature 537)"])
    axb.set_xlim(0, 100)
    axb.set_xlabel("share of non-gap sequences (%)")
    axb.set_title("B  Substitution spectrum at the variant columns", loc="left")
    for s in ("top", "right"):
        axb.spines[s].set_visible(False)
    axb.text(0, -0.23,
             "Not labelled: Thr186 — I 5.0, S 4.5, A 4.3; Asp564 — A 7.6, L 7.5, S 4.0, T 3.2.\n"
             "Gly: Ala180 0.3% (2 seq), Asp564 1.2%  ·  Ser at Thr186 4.5%  ·  Pro at Thr186 0.17% (1 seq)",
             transform=axb.transAxes, fontsize=5.7, color=NAVY2, va="top")

    # -------- Panel C: predictor heatmap
    axc = fig.add_subplot(gs[1, 1])
    rows = [("rs117463339 C", "Ala180Gly"), ("rs141268117 G", "Thr186Pro"), ("rs61744423 C", "Asp564Gly"),
            ("rs7155490 T", "Glu486Lys"), ("rs141268117 A", "Thr186Ser")]
    pre = {r["rsid"]: r for r in VN["predictors"]}
    cols = ["SIFT\n(lower = damaging)", "PolyPhen-2", "CADD\n(phred, /40)", "REVEL", "AlphaMissense"]
    mat = np.zeros((len(rows), len(cols)))
    txs = [["" for _ in cols] for _ in rows]
    for i, (rs_allele, lab) in enumerate(rows):
        rs, al = rs_allele.split()
        r = pre[rs]
        r = next(x for x in VN["predictors"] if x["rsid"] == rs and x["allele"] == al)
        if r.get("sift_score") is None:
            mat[i, :] = np.nan
            txs[i][0] = "—"
            txs[i][1] = "—"
            txs[i][2] = f"{r['cadd_phred']:.0f}"
            mat[i, 2] = r["cadd_phred"] / 40
            txs[i][3] = "—"; txs[i][4] = "—"
            continue
        mat[i, 0] = 1 - r["sift_score"]
        mat[i, 1] = r["polyphen_score"]
        mat[i, 2] = r["cadd_phred"] / 40
        mat[i, 3] = r["revel"]
        mat[i, 4] = r["alphamissense_score"]
        txs[i][0] = f"{r['sift_score']:.2f}"
        txs[i][1] = f"{r['polyphen_score']:.3f}"
        txs[i][2] = f"{r['cadd_phred']:.1f}"
        txs[i][3] = f"{r['revel']:.3f}"
        txs[i][4] = f"{r['alphamissense_score']:.3f}"
    cmap = plt.get_cmap("RdYlGn_r").copy()
    cmap.set_bad("#FFFFFF")
    im = axc.imshow(np.ma.masked_invalid(mat), cmap=cmap, vmin=0, vmax=1, aspect="auto")
    for i in range(len(rows)):
        for j in range(len(cols)):
            v = mat[i, j]
            if np.isnan(v):
                tc = MUTED
            else:
                tc = "white" if (v > 0.72 or v < 0.2) else NAVY
            axc.text(j, i, txs[i][j], ha="center", va="center", fontsize=6.3, color=tc, fontweight="bold")
    axc.set_xticks(range(len(cols)))
    axc.set_xticklabels(cols, fontsize=6.0)
    axc.set_yticks(range(len(rows)))
    axc.set_yticklabels([lab for _, lab in rows], fontsize=6.4)
    axc.set_title("C  In-silico predictors: disease-pathogenicity axis, not a quantitative-trait axis", loc="left")
    axc.tick_params(length=0)
    for s in axc.spines.values():
        s.set_visible(False)
    axc.set_xticks(np.arange(-0.5, len(cols), 1), minor=True)
    axc.set_yticks(np.arange(-0.5, len(rows), 1), minor=True)
    axc.grid(which="minor", color="white", lw=1.6)
    axc.tick_params(which="minor", length=0)
    cb = fig.colorbar(im, ax=axc, fraction=0.035, pad=0.02)
    cb.set_label("normalised damage score", fontsize=6.0)
    cb.ax.tick_params(labelsize=5.5)

    fig.savefig(FIG / "fig2_conservation_and_predictors.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


# ====================================================================== Figure 3
def figure3():
    fig = plt.figure(figsize=(9.6, 7.2))
    gs = fig.add_gridspec(2, 1, height_ratios=[1.0, 1.0], hspace=0.42)

    # -------- Panel A: dosage paradox
    ax = fig.add_subplot(gs[0])
    items = [
        ("rs113569986 A\neQTL lead (expr β −0.645)", -0.243, NAVY2, "1.0×"),
        ("rs7155490 T\nGlu486Lys (expr β −0.310)", -0.297, GOLD, "1.2×"),
        ("rs61744423 C\nAsp564Gly", -0.418, TERRA, "1.7×"),
        ("rs117463339 C\nAla180Gly", -0.902, NAVY, "3.7×"),
        ("rs141268117 G\nThr186Pro", -0.907, GOLD, "3.7×"),
    ]
    ypos = np.arange(len(items))[::-1]
    ax.axvspan(-0.4, -0.2, color="#E3ECF3", zorder=0)
    ax.text(-0.30, -0.185, "shaded: expected range for a single-allele expression loss (−0.2 to −0.4 SD)",
            transform=ax.get_xaxis_transform(), ha="center", va="top", fontsize=6.0, color=NAVY2)
    ax.barh(ypos, [b for _, b, _, _ in items], height=0.60,
            color=[c for _, _, c, _ in items], edgecolor="white", lw=0.5, zorder=3)
    for yy, (_, b, c, fold) in zip(ypos, items):
        ax.text(0.015, yy, f"{b:.3f}  ({fold} of eQTL allele)", va="center", ha="left", fontsize=6.6,
                color=c, fontweight="bold")
    ax.axvline(-0.243, color=NAVY2, ls=(0, (4, 3)), lw=0.9, zorder=1)
    ax.set_yticks(ypos)
    ax.set_yticklabels([l for l, _, _, _ in items], fontsize=6.4)
    ax.set_xlim(-1.08, 0.48)
    ax.set_ylim(-0.55, 4.62)
    ax.set_xlabel("6-BT effect size, CLSA β (SD per allele)")
    ax.set_title("A  Dosage paradox: coding alleles A180G / T186P lower 6-BT ~3.7× more than the expression eQTL allele",
                 loc="left")
    for s_ in ("top", "right", "left"):
        ax.spines[s_].set_visible(False)
    ax.tick_params(axis="y", length=0)
    ax.grid(axis="x", color=GRID, lw=0.6, zorder=0)
    ax.set_axisbelow(True)

    # -------- Panel B: M1-M5 verdict board
    axb = fig.add_subplot(gs[1])
    axb.set_xlim(0, 10)
    axb.set_ylim(0, 5.6)
    axb.axis("off")
    axb.set_title("B  Mechanistic hypotheses M1–M5: verdict summary", loc="left", pad=2)
    verdicts = [
        ("M1", "Folding / stability / half-life loss  →  ERAD degradation or reduced holo-complex amount",
         "SUPPORTED (primary; needs dominant-negative / co-ERAD component)",
         "A180 buried CB (side-chain SASA 0.24 Å², conservation 93.4%) · D564 buried Tyr533 H-bond 2.57 Å · dosage axis consistent",
         GREEN, "STRONG"),
        ("M2", "Reduced ERFAD–ERp90 binding affinity",
         "NO STRUCTURAL SUPPORT",
         "not interface residues (buried area 0 Å²; 10.8 / 17.1 / 34.1 Å from interface) · confident interface is Trx4+Trx5",
         "#8A97A8", "NONE"),
        ("M3", "Long-range allostery / inter-domain hinge",
         "POSSIBLE, UNSUPPORTED",
         "2-block hinge (PAE ~30) exists · but no conserved (≥80%) path from any variant to the interface",
         "#8A97A8", "NONE"),
        ("M4", "Substrate / chaperone capture pocket",
         "UNSUPPORTED (untestable)",
         "A180 buried; D564 OD1 buried in a H-bond · no known pocket · NPB-29 docking failed (ipTM 0.16)",
         "#8A97A8", "NONE"),
        ("M5", "ER localization / glycosylation / secretion",
         "UNLIKELY",
         "signal peptide cleaved · DKEL 23.5–89.7 Å · N433 glycan 42–69 Å · no sequon change · SpliceAI ≤0.03",
         "#8A97A8", "REFUTED"),
    ]
    for i, (mid, name, verdict, ev, col, tag) in enumerate(verdicts):
        y = 4.7 - i * 1.06
        axb.add_patch(Rectangle((0.02, y - 0.34), 0.70, 0.66, facecolor=col, edgecolor="none"))
        axb.text(0.37, y - 0.01, mid, ha="center", va="center", fontsize=10.5, color="white", fontweight="bold")
        axb.text(0.86, y + 0.16, name, fontsize=7.6, color=NAVY, fontweight="bold", va="center")
        axb.text(10.0, y + 0.16, tag, fontsize=6.6, color=col, ha="right", va="center", fontweight="bold")
        axb.text(0.86, y - 0.10, verdict + "   —   " + ev, fontsize=6.2, color=SLATE, va="center")
        if i < len(verdicts) - 1:
            axb.plot([0.02, 10.0], [y - 0.50, y - 0.50], color=GRID, lw=0.7)

    fig.savefig(FIG / "fig3_dosage_paradox_and_hypotheses.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


# ====================================================================== Figure 4
def figure4():
    """AF3 trio fingerprints (same seed 1356536054, 20 models): ΔpLDDT, local turn RMSD, geometry."""
    tri_path = RES / "af3_trio_comparison.json"
    if not tri_path.exists():
        print("fig4 skipped:", tri_path, "not found")
        return
    TRIO = json.loads(tri_path.read_text())
    VC = TRIO["variant_comparison"]
    PM = TRIO["per_model"]
    WR = TRIO["within_run_rmsd"]
    VCOL = {"A180G": NAVY, "D564G": TERRA, "T186P": GOLD}
    JIT = np.array([-0.12, -0.06, 0.0, 0.06, 0.12])

    def strip(ax, x, vals, col, ms=24, face=None, edge=None):
        ax.scatter(x + JIT[:len(vals)], vals, s=ms, color=face if face is not None else col,
                   edgecolor=edge if edge is not None else col, lw=0.8, zorder=4, alpha=0.95)
        m = float(np.mean(vals))
        sd = float(np.std(vals, ddof=1))
        ax.errorbar([x], [m], yerr=[sd], fmt="none", ecolor=col, elinewidth=1.6, capsize=3.2,
                    capthick=1.4, zorder=5)
        ax.plot([x - 0.21, x + 0.21], [m, m], color=col, lw=2.0, zorder=5)
        return m, sd

    fig = plt.figure(figsize=(10.6, 8.0))
    outer = fig.add_gridspec(2, 1, height_ratios=[1.0, 1.06], hspace=0.46)
    top = outer[0].subgridspec(1, 2, wspace=0.26)
    bot = outer[1].subgridspec(1, 3, wspace=0.40)

    # ------------------------------------------------------------------ Panel A: ΔpLDDT (variant residue CA)
    ax = fig.add_subplot(top[0])
    cats = [("A180G", "A180G\nB:153 Ala180", "delta_plddt_153_CA"),
            ("D564G", "D564G\nB:537 Asp564", "delta_plddt_537_CA"),
            ("T186P", "T186P\nB:159 Thr186", "delta_plddt_159_CA")]
    ax.axhline(0, color=SLATE, lw=0.8, ls=(0, (4, 3)), zorder=1)
    ax.axhspan(-1, 1, color="#EEF2F6", zorder=0)
    for i, (vk, lab, key) in enumerate(cats):
        vals = VC[vk]["summary"]["matched__" + key]["values"]
        m, sd = strip(ax, i, vals, VCOL[vk])
        ax.text(i, m - sd - 0.28, f"{m:+.2f} ± {sd:.2f}", ha="center", va="top",
                fontsize=7.2, fontweight="bold", color=VCOL[vk])
    ax.set_xticks(range(len(cats)))
    ax.set_xticklabels([c[1] for c in cats], fontsize=7.2)
    ax.set_xlim(-0.55, 2.55)
    ax.set_ylim(-5.6, 2.15)
    ax.set_ylabel("ΔpLDDT at variant residue Cα  (variant − matched WT)", fontsize=7.2)
    ax.set_title("A  pLDDT at the substitution site: only D564G drops (Δ −3.92)", loc="left", fontsize=8.2)
    ax.text(-0.48, 2.06, "dots = 5 models (paired with best-match WT) · bar = mean ± SD · grey band = ±1 pLDDT",
            fontsize=6.2, color=SLATE, va="top")
    ax.grid(axis="y", color=GRID, lw=0.6, zorder=0)

    # ------------------------------------------------------------------ Panel B: local turn RMSD
    axb = fig.add_subplot(top[1])
    bcats = [("A180G", "A180G\nH144–156 (Trx2)", "turn_CA_rmsd_domainframe", "H144_156_CA_Trx2frame"),
             ("D564G", "D564G\nturn 534–544 (Trx5)", "turn_CA_rmsd_domainframe", "turn534_544_CA_Trx5frame"),
             ("T186P", "T186P\nturn 155–163 (Trx2)", "turn_CA_rmsd_domainframe", "turn155_163_CA_Trx2frame")]
    for i, (vk, lab, key, wkey) in enumerate(bcats):
        vals = VC[vk]["summary"]["matched__" + key]["values"]
        m, sd = strip(axb, i, vals, VCOL[vk])
        wv = WR["WT"][wkey]
        axb.add_patch(Rectangle((i - 0.28, wv["mean"] - wv["sd"]), 0.56, 2 * wv["sd"],
                                facecolor="#B7C2CE", edgecolor="none", alpha=0.45, zorder=1))
        axb.plot([i - 0.22, i + 0.22], [wv["mean"], wv["mean"]], color="#5C6B7A", lw=1.1,
                 ls=(0, (3, 2)), zorder=2)
        axb.text(i, max(vals) + 0.032, f"{m:.3f} ± {sd:.3f}", ha="center", va="bottom", fontsize=7.2,
                 fontweight="bold", color=VCOL[vk])
    axb.plot([], [], color="#5C6B7A", ls=(0, (3, 2)), lw=1.1, label="WT within-run null (10 pairs, mean ± SD)")
    axb.scatter([], [], s=24, color=NAVY, label="variant vs matched WT (5 models)")
    axb.legend(loc="upper left", fontsize=6.0, frameon=False, handlelength=1.4, borderaxespad=0.3)
    axb.set_xticks(range(len(bcats)))
    axb.set_xticklabels([c[1] for c in bcats], fontsize=7.2)
    axb.set_xlim(-0.55, 2.55)
    axb.set_ylim(0, 0.80)
    axb.set_ylabel("local turn Cα RMSD, Å  (domain frame)", fontsize=7.2)
    axb.set_title("B  Turn Cα RMSD: D564G 0.55 ≫ T186P 0.19 ≈ A180G 0.09 Å", loc="left", fontsize=7.9)
    axb.grid(axis="y", color=GRID, lw=0.6, zorder=0)

    # ------------------------------------------------------------------ Panel C1: A180G distances
    axc = fig.add_subplot(bot[0])
    w153 = [m["val111_min_dist"] for m in PM["WT"]]
    ctrl = [m["val111_min_dist_153backbone_to_val111"] for m in PM["WT"]]
    mut = [m["val111_min_dist"] for m in PM["A180G"]]
    for i, (vals, col, face) in enumerate([(w153, SLATE, None), (ctrl, "#7F8C9A", "#C7D0DA"), (mut, NAVY, None)]):
        m, sd = strip(axc, i, vals, col, face=face)
        axc.text(i, m + sd + 0.10, f"{m:.2f}", ha="center", va="bottom", fontsize=6.8,
                 fontweight="bold", color=NAVY if i == 2 else SLATE)
    axc.annotate("", xy=(1.80, np.mean(mut) - 0.02), xytext=(0.30, np.mean(w153) + 0.02),
                 arrowprops=dict(arrowstyle="->", color=NAVY, lw=1.0))
    axc.text(0.95, 3.62, "Δ +1.12 Å\n= Cβ loss", ha="center", va="center", fontsize=6.5,
             color=NAVY, fontweight="bold", linespacing=1.15)
    axc.set_xticks([0, 1, 2])
    axc.set_xticklabels(["WT\n(Ala153)", "WT Cβ-deleted\ncontrol", "A180G\n(Gly153)"], fontsize=6.6)
    axc.set_xlim(-0.55, 2.55)
    axc.set_ylim(3.0, 5.45)
    axc.set_ylabel("min heavy-atom distance, Å", fontsize=7.2)
    axc.set_title("C1  A180G: B:153–Val111 distance", loc="left", fontsize=8.0)
    axc.text(-0.48, 5.40, "A180G 0.24 Å closer than the Cβ-deleted control", fontsize=5.9, color=SLATE, va="top")
    axc.grid(axis="y", color=GRID, lw=0.6, zorder=0)

    # ------------------------------------------------------------------ Panel C2: D564G distances
    axd = fig.add_subplot(bot[1])
    wt_d = [m["d537_to_tyr533_oh_min"] for m in PM["WT"]]
    ctl_od = [m["d537_od_removed_ctrl_to_tyr533_oh"] for m in PM["WT"]]
    ctl_bb = [m["d537_backbone_ctrl_to_tyr533_oh"] for m in PM["WT"]]
    dmut = [m["d537_to_tyr533_oh_min"] for m in PM["D564G"]]
    series = [(wt_d, SLATE, None, "WT\nOD1–OH"),
              (ctl_od, "#7F8C9A", "#C7D0DA", "WT OD1/OD2-\nremoved ctrl"),
              (dmut, TERRA, None, "D564G\nGly537 CA–OH"),
              (ctl_bb, "#7F8C9A", "#E2E2E2", "WT backbone-\nonly ctrl")]
    for i, (vals, col, face, lab) in enumerate(series):
        m, sd = strip(axd, i, vals, col, face=face)
        axd.text(i, m + sd + 0.10, f"{m:.2f}", ha="center", va="bottom", fontsize=6.8,
                 fontweight="bold", color=TERRA if i == 2 else SLATE)
    axd.set_xticks(range(4))
    axd.set_xticklabels(["WT\nOD1–OH", "OD1/OD2\nremoved", "D564G\nGly537–OH", "backbone\nonly ctrl"], fontsize=6.4)
    axd.set_xlim(-0.55, 3.55)
    axd.set_ylim(1.9, 6.0)
    axd.set_ylabel("min heavy-atom distance, Å", fontsize=7.2)
    axd.set_title("C2  D564G: Tyr533 OH–B:537 distance", loc="left", fontsize=8.0)
    axd.text(-0.48, 5.95, "Δ vs WT +0.87 Å · vs OD-removed ctrl +0.14 Å\nvs backbone-only ctrl −1.37 Å (backbone moved in)",
             fontsize=5.8, color=NAVY, va="top", linespacing=1.25)
    axd.grid(axis="y", color=GRID, lw=0.6, zorder=0)

    # ------------------------------------------------------------------ Panel C3: T186P phi/psi
    axe = fig.add_subplot(bot[2])
    axe.axvspan(-85, -45, color="#F6EEDC", zorder=0)
    axe.text(-65, -12.2, "Pro-preferred φ (−85…−45°)", ha="center", fontsize=6.0, color="#8A6A2C")
    wt_phi = [m["phi_159"] for m in PM["WT"]]
    wt_psi = [m["psi_159"] for m in PM["WT"]]
    t_phi = [m["phi_159"] for m in PM["T186P"]]
    t_psi = [m["psi_159"] for m in PM["T186P"]]
    best = VC["T186P"]["best_match_wt_by_ERp90_global"]
    for j in range(5):
        i = best[j]
        axe.annotate("", xy=(t_phi[j], t_psi[j]), xytext=(wt_phi[i], wt_psi[i]),
                     arrowprops=dict(arrowstyle="->", color="#9AA7B5", lw=0.9, shrinkA=2, shrinkB=2), zorder=2)
    axe.scatter(wt_phi, wt_psi, s=28, facecolor="white", edgecolor=SLATE, lw=1.0, zorder=4,
                label="WT Thr159 (5 models)")
    axe.scatter(t_phi, t_psi, s=28, color=GOLD, edgecolor=GOLD, lw=0.8, zorder=5,
                label="T186P Pro159 (5 models)")
    axe.set_xlim(-108, -68)
    axe.set_ylim(-60, -8)
    axe.set_xlabel("φ159 (IUPAC, °)", fontsize=7.2)
    axe.set_ylabel("ψ159 (IUPAC, °)", fontsize=7.2)
    axe.set_title("C3  T186P: φ/ψ of residue 159 (5 models)", loc="left", fontsize=8.0)
    axe.text(-107.3, -58.5,
             "φ159  −99.1 → −78.3°  (Δ +19.0°)\nψ159  −37.1 → −23.4°  (Δ +13.8°)\nψ158  −21.7 → −51.4°  (Δ −28.2°)\n"
             "ω159 still trans (Δ −5.0°); Pro ring N–CD 1.45 Å",
             fontsize=5.9, color=NAVY, va="bottom", ha="left", linespacing=1.3)
    axe.legend(loc="upper left", fontsize=5.9, frameon=False, handletextpad=0.3, borderaxespad=0.2)
    axe.grid(color=GRID, lw=0.5, zorder=0)

    fig.savefig(FIG / "fig4_af3_trio_fingerprints.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    figure1()
    figure2()
    figure3()
    figure4()
    for p in sorted(FIG.glob("*.png")):
        print("wrote", p.name, p.stat().st_size)
