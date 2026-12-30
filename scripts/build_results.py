#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Rebuild curated result tables (results/*.csv, results/verified_numbers.json,
results/summary_tables.md) for the ERp90 6-BT variant-mechanism preprint.

Inputs (all shipped in this package):
  results/structure_analysis.json   <- analyze_structure.py  (AF3 holo model_0 + models 0-4)
  results/msa_analysis.json         <- analyze_msa.py        (AF3 Deep MSA n=9,560 / paired 18,277)
  results/msa_conservation.json     <- analyze_msa.py        (per-column consensus, mature numbering)
  results/path_analysis.json        <- analyze_paths.py      (contact-graph paths, domain PAE)
  results/extras.json               <- analyze_extras.py     (per-atom SASA, conserved neighbours)
  results/atom_neighbor_counts.json <- analyze_extras.py
  results/cavity_proxy.json         <- analyze_cavity.py     (negative / withheld result)
  results/db/*.json                 <- key slices of public-DB responses (2026-12-26 KST)

Run:  python3 scripts/build_results.py
No third-party packages are required.
"""
from __future__ import annotations

import csv
import json
import os
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "results"
DB = RES / "db"

UPDATE_TS = os.environ.get("ERP90_UPDATE_TS") or "2026-12-30 22:35 KST"
VERSION = "1.4.0"

# ------------------------------------------------------------------ load
SA = json.loads((RES / "structure_analysis.json").read_text())
MSA = json.loads((RES / "msa_analysis.json").read_text())
MSC = json.loads((RES / "msa_conservation.json").read_text())
PATH = json.loads((RES / "path_analysis.json").read_text())
EXT = json.loads((RES / "extras.json").read_text())
ATN = json.loads((RES / "atom_neighbor_counts.json").read_text())
CAV = json.loads((RES / "cavity_proxy.json").read_text())
AF3_A180G_PATH = RES / "af3_a180g_comparison.json"
AF3_A180G = json.loads(AF3_A180G_PATH.read_text()) if AF3_A180G_PATH.exists() else None
AF3_TRIO_PATH = RES / "af3_trio_comparison.json"
AF3_TRIO = json.loads(AF3_TRIO_PATH.read_text()) if AF3_TRIO_PATH.exists() else None
PARADOX_PATH = RES / "paradox_summary.json"
PARADOX = json.loads(PARADOX_PATH.read_text()) if PARADOX_PATH.exists() else None

VEP = json.loads((DB / "vep_predictors_key_variants.json").read_text())
GNO = json.loads((DB / "gnomad_key_variants.json").read_text())
CON = json.loads((DB / "gnomad_constraint.json").read_text())
CLIN = json.loads((DB / "clinvar_summary.json").read_text())
UNI = json.loads((DB / "uniprot_txndc16_key_fields.json").read_text())

VM = SA["variant_metrics"]

# Variant key mapping (structure JSON keys -> canonical labels)
VAR = {
    "A180G": {"rsid": "rs117463339", "effect_allele": "C", "protein": "p.Ala180Gly", "mature": 153},
    "T186S": {"rsid": "rs141268117", "effect_allele": "G", "protein": "p.Thr186Pro", "mature": 159},
    "D564G": {"rs61744423": "rs61744423", "rsid": "rs61744423", "effect_allele": "C", "protein": "p.Asp564Gly", "mature": 537},
}


def f(x, n=2):
    return None if x is None else round(float(x), n)


# ------------------------------------------------------------------ 1. structure_variants.csv
rows = []
meta_dom = {"A180G": "Trx2 (PF24509)", "T186S": "Trx2 (PF24509)", "D564G": "Trx5 (PF13848)"}
nearest_iface = {"A180G": ("Pro171", 10.79), "T186S": ("Tyr164", 17.05), "D564G": ("Ser624", 34.10)}
for key in ("A180G", "T186S", "D564G"):
    v = VM[key]
    m = VAR[key]
    nif, nd = nearest_iface[key]
    rows.append({
        "variant": m["protein"], "rsid": m["rsid"], "struct_json_key": key,
        "uniprot_res": v["uniprot"], "mature_res": v["mature"],
        "domain": meta_dom[key], "ss": v["ss"], "ss_context": v["ss_context"],
        "plddt_CA": v["plddt"]["CA"], "plddt_mean": v["plddt"]["mean"], "plddt_min": v["plddt"]["min"],
        "sasa_complex_A2": f(v["sasa_complex"]), "rsa_pct": f(v["rel_sasa_complex_pct"], 1),
        "sasa_sidechain_A2": f(v["sasa_sidechain_complex"]),
        "buried_at_interface_A2": f(v["buried_area_at_interface"]),
        "dist_FAD_C4a_A": f(v["dist_FAD_C4a"]), "dist_FAD_any_A": f(v["dist_FAD_any"]),
        "dist_NADPH_any_A": f(v["dist_NADPH_any"]),
        "dist_ERFAD_min_A": f(v["dist_otherchain_min"]),
        "nearest_ERFAD_atom": f"{v['otherchain_nearest']['resname']}{v['otherchain_nearest']['uniprot']} {v['otherchain_nearest']['atom']}",
        "dist_nearest_interface_A": nd, "nearest_interface_res": nif,
        "neighbors_6A": len(v["neighbors_6.0"]), "neighbors_8A": len(v["neighbors_8.0"]),
        "neighbors_10A": len(v["neighbors_10.0"]),
        "msa_cons_pct": MSA["variant_positions"][{"A180G": "A180", "T186S": "T186", "D564G": "D564"}[key]]["cons_pct"],
        "msa_gap_pct": MSA["variant_positions"][{"A180G": "A180", "T186S": "T186", "D564G": "D564"}[key]]["gap_pct"],
        "msa_gly_pct": MSA["variant_positions"][{"A180G": "A180", "T186S": "T186", "D564G": "D564"}[key]]["G_pct"],
    })
with open(RES / "structure_variants.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
    w.writeheader(); w.writerows(rows)

# ------------------------------------------------------------------ 2. predictor_comparison.csv
pred_rows = []
for r in VEP:
    pred_rows.append({
        "rsid": r["rsid"], "effect_or_alt_allele": r["allele"], "protein_change": r["protein_change"],
        "is_6bt_effect_allele": r["is_6bt_effect_allele"],
        "sift_score": r.get("sift_score"), "sift_prediction": r.get("sift_prediction"),
        "polyphen_score": r.get("polyphen_score"), "polyphen_prediction": r.get("polyphen_prediction"),
        "cadd_phred_vep": r.get("cadd_phred"), "cadd_phred_gnomad": r.get("cadd_phred_gnomad"),
        "revel": r.get("revel"), "alphamissense_score": r.get("alphamissense_score"),
        "alphamissense_class": r.get("alphamissense_class"),
        "spliceai_ds_max": r.get("spliceai_ds_max"), "phylop_gnomad": r.get("phylop_gnomad"),
    })
with open(RES / "predictor_comparison.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(pred_rows[0].keys()))
    w.writeheader(); w.writerows(pred_rows)

# ------------------------------------------------------------------ 3. gnomad_frequencies.csv
g_rows = []
for rsid, g in GNO.items():
    ex, ge = g.get("exome") or {}, g.get("genome") or {}
    g_rows.append({
        "rsid": rsid, "variant_id": g["variant_id"], "alt": g["alt"],
        "exome_af_pct": g["exome_af_pct"], "exome_ac": ex.get("ac"), "exome_an": ex.get("an"),
        "exome_hom": ex.get("homozygote_count"),
        "genome_af_pct": g["genome_af_pct"], "genome_ac": ge.get("ac"), "genome_an": ge.get("an"),
        "genome_hom": ge.get("homozygote_count"),
        "genome_nfe_pct": g["genome_pops"].get("nfe"), "genome_eas_pct": g["genome_pops"].get("eas"),
        "genome_afr_pct": g["genome_pops"].get("afr"), "genome_sas_pct": g["genome_pops"].get("sas"),
        "genome_amr_pct": g["genome_pops"].get("amr"), "genome_fin_pct": g["genome_pops"].get("fin"),
    })
with open(RES / "gnomad_frequencies.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(g_rows[0].keys()))
    w.writeheader(); w.writerows(g_rows)

# ------------------------------------------------------------------ 4. msa_substitution_spectra.csv (long)
sp_rows = []
for poskey, label in (("A180", "A180G"), ("T186", "T186 (T186P)"), ("D564", "D564G")):
    vp = MSA["variant_positions"][poskey]
    for aa, count, pct in vp["top_aa"][:8]:
        sp_rows.append({"position": label, "uniprot": vp["uniprot"], "mature": vp["mature"],
                        "wt": vp["query_res"], "aa": aa, "count": count, "pct": pct})
with open(RES / "msa_substitution_spectra.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(sp_rows[0].keys()))
    w.writeheader(); w.writerows(sp_rows)

# ------------------------------------------------------------------ 5. effect_sizes.csv (Paper-2 GWAS / eQTL values)
eff = [
    {"signal": "rs117463339 C", "protein": "p.Ala180Gly", "class": "coding (core)",
     "expr_beta_whole_blood": None, "expr_p_whole_blood": None,
     "gwas_beta_clsa_sd": -0.902, "gwas_p_clsa": "7.9e-89", "gwas_beta_metsim_sd": -1.0, "gwas_p_metsim": "6.8e-100",
     "note": "GTEx v10 whole blood P=0.71; tibial artery only P=1.6e-5, NES +0.29"},
    {"signal": "rs61744423 C", "protein": "p.Asp564Gly", "class": "coding (buried H-bond)",
     "expr_beta_whole_blood": None, "expr_p_whole_blood": None,
     "gwas_beta_clsa_sd": -0.418, "gwas_p_clsa": "2.1e-20", "gwas_beta_metsim_sd": -0.48, "gwas_p_metsim": "2.1e-28",
     "note": "no TXNDC16 eQTL"},
    {"signal": "rs113569986 A", "protein": "intronic (GPR137C); TXNDC16 eQTL lead", "class": "expression eQTL",
     "expr_beta_whole_blood": -0.645, "expr_p_whole_blood": "9.3e-120",
     "gwas_beta_clsa_sd": -0.243, "gwas_p_clsa": "1.1e-15", "gwas_beta_metsim_sd": None, "gwas_p_metsim": None,
     "note": "GTEx v10 multi-tissue NES -0.20 to -0.52"},
    {"signal": "rs141268117 G", "protein": "p.Thr186Pro", "class": "coding (turn)",
     "expr_beta_whole_blood": None, "expr_p_whole_blood": None,
     "gwas_beta_clsa_sd": -0.907, "gwas_p_clsa": "8.8e-7", "gwas_beta_metsim_sd": -1.1, "gwas_p_metsim": "8.4e-16",
     "note": "no TXNDC16 eQTL"},
    {"signal": "rs7155490 T", "protein": "p.Glu486Lys", "class": "common missense",
     "expr_beta_whole_blood": -0.310, "expr_p_whole_blood": "1.6e-54",
     "gwas_beta_clsa_sd": -0.297, "gwas_p_clsa": "2.8e-46", "gwas_beta_metsim_sd": -0.23, "gwas_p_metsim": "2.5e-23",
     "note": "LD-absorbed in CLSA stepwise"},
]
with open(RES / "effect_sizes.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(eff[0].keys()))
    w.writeheader(); w.writerows(eff)

# ------------------------------------------------------------------ 6. hypothesis_verdicts.csv
hyp = [
    {"id": "M1", "mechanism": "Folding / stability / half-life loss (ERAD; reduced holo-complex amount)",
     "verdict": "most supported (primary hypothesis, with dominant-negative/co-ERAD variant)",
     "key_evidence": "A180 fully buried CB (side-chain SASA 0.24 A2, RSA 1.0%, conservation 93.4%, Gly 0.3%); D564 buried OD1-Tyr533 OH H-bond 2.57 A; T186P turn substitution; dosage axis expression->6-BT consistent; LoF-tolerant gene (pLI~0, LOEUF 1.049)",
     "key_counter": "A180G/T186P effect (-0.90/-0.91 SD) is 3-4x the eQTL allele (-0.24 SD); T186P predictors benign; no direct half-life measurement"},
    {"id": "M2", "mechanism": "Reduced ERFAD-ERp90 binding affinity",
     "verdict": "no structural support",
     "key_evidence": "interface 95x86 residues; ERFAD surface 18.75/27.90/34.30 A away; conserved interface is Trx4+Trx5",
     "key_counter": "variants are not interface residues (buried area 0.0 A2; nearest interface 10.8/17.1/34.1 A); Trx2-ERFAD contact only in 4/10 models (PAE ~29)"},
    {"id": "M3", "mechanism": "Long-range allostery / inter-domain hinge",
     "verdict": "possible but unsupported",
     "key_evidence": "2-block hinge architecture (PAE ~30 between Trx1-3 and Trx4-5 block); contact paths 3-7 hops exist",
     "key_counter": "FAD-C4a 52-79 A; no conserved (>=80%) path to interface; local packing/H-bond loss suffices"},
    {"id": "M4", "mechanism": "Substrate / chaperone capture pocket",
     "verdict": "unsupported (untestable)",
     "key_evidence": "T186 (37.5% RSA) and D564 (30.8% RSA) partly exposed",
     "key_counter": "A180 buried; D564 OD1 buried as Tyr533 H-bond; no known pocket; NPB-29 docking failed (ipTM 0.16)"},
    {"id": "M5", "mechanism": "ER localization / glycosylation / secretion",
     "verdict": "unlikely",
     "key_evidence": "ER luminal glycoprotein",
     "key_counter": "signal peptide cleaved; DKEL 23.5-89.7 A; N433 glycosylation 42-69 A; no sequon change; SpliceAI <=0.03"},
]
with open(RES / "hypothesis_verdicts.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(hyp[0].keys()))
    w.writeheader(); w.writerows(hyp)

# ------------------------------------------------------------------ 7. distance target table (report §3.2 values)
dist_targets = {
    "FAD-C4a": [52.3, 60.5, 78.9],
    "FAD any atom": [46.9, 54.1, 74.4],
    "NADPH any atom": [34.6, 39.7, 81.9],
    "ERFAD nearest atom": [18.75, 27.90, 34.30],
    "ERFAD nearest interface residue": [10.8, 17.1, 34.1],
    "disulfide C57-C66": [31.3, 37.9, 92.6],
    "disulfide C189-C199": [16.4, 9.7, 106.4],
    "disulfide C422-C429": [58.8, 66.0, 46.1],
    "N-glycosylation N433": [60.8, 69.4, 42.0],
    "DKEL motif (mature 789)": [23.5, 27.6, 89.7],
}
with open(RES / "distance_targets.csv", "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["target", "A180G_A", "T186P_A", "D564G_A"])
    for k, v in dist_targets.items():
        w.writerow([k] + v)

# ------------------------------------------------------------------ 8. verified_numbers.json
VN = {
    "_meta": {
        "title": "ERp90 (TXNDC16) 6-BT GWAS variant mechanisms - machine-readable key values",
        "author": "Gilboda (@gilboda1), Ph.D.",
        "version": VERSION,
        "updated": UPDATE_TS, "업데이트": UPDATE_TS,
        "data_date": "2026-12-26 (KST)",
        "series": {
            "paper1_doi": "10.5281/zenodo.25646247", "paper1_concept_doi": "10.5281/zenodo.25646246",
            "paper1_version": "v1.3.0",
            "paper2_doi": "10.5281/zenodo.25647942", "paper2_concept_doi": "10.5281/zenodo.25647941",
            "paper2_version": "v1.0.0",
            "paper3_concept_doi": "10.5281/zenodo.25649770",
            "paper3_version_doi_v1_0_0": "10.5281/zenodo.25649771",
            "paper3_version_doi_v1_2_0": "10.5281/zenodo.25650617",
            "paper3_version_doi_v1_3_0": "to be issued at Release v1.3.0 (local-only at 2026-12-26)",
            "paper3_doi": "10.5281/zenodo.25649770",
        },
        "grade_legend": {"DB확인": "public DB/API raw response", "자체분석": "direct calculation on coordinates/MSA",
                         "문헌확인": "paper/abstract", "추론": "interpretation", "미확인": "not verified"},
    },
    "numbering": {
        "TXNDC16": {"uniprot": "Q9P2K2", "length": 825, "signal": "1-27", "mature": 798, "offset": 27},
        "FOXRED2": {"uniprot": "Q8IWF2", "length": 684, "signal": "1-26", "mature": 658, "offset": 26},
        "mature_residues": {"A180": 153, "T186": 159, "D564": 537, "D373": 346, "E486": 459},
        "domains_mature": PATH["domains"],
        "disulfides_ERp90_mature": [["C57", "C66", 1.91], ["C189", "C199", 2.03], ["C422", "C429", 1.93]],
        "disulfides_ERp90_uniprot": [["C84", "C93"], ["C216", "C226"], ["C449", "C456"]],
        "disulfides_ERFAD_mature": [["C8", "C149", 1.89], ["C575", "C589", 1.98]],
        "DKEL_uniprot": "816-819", "DKEL_mature": "789-792", "N_glyco_mature": [375, 433, 475, 774],
    },
    "variants": {},
    "structure": {
        "model": "AF3 holo complex ERFAD(A,658)-ERp90(B,798)-NPB29(C,25-53)-FAD(D)-NADPH(E), model_0",
        "n_heavy_atoms": SA["n_atoms"],
        "ERp90_closest_atom_to_FAD_C4a": {"residue": "Lys97 NZ (mature 70)", "model_0_A": 27.63,
                                          "range_10_models_A": [24.8, 29.7]},
        "ERFAD_closest_to_C4a": "Asp454 OD2 31.8 A (FAD O2 21.7 A)",
        "interface_residues": {"ERp90": len(SA["interface_B_residues"]), "ERFAD": SA["interface_A_count"]},
        "distance_targets_A": dist_targets,
        "cavity_proxy": {k: {"removed_atoms": CAV[k]["removed_atoms"],
                             "removed_vdw_volume_A3": CAV[k]["removed_atom_vdw_volume_A3"],
                             "new_buried_void_A3": CAV[k]["new_buried_void_in_removed_volume_A3"]} for k in CAV},
        "cavity_verdict": "[미확인] grid flood-fill finds no sealed dry cavity (static AF3 packing limitation)",
        "domain_pae_mean": PATH["domain_pae_mean"],
        "cross_model_Trx2_contacts": {m: PATH["cross_model_contacts"][m]["Trx2_PF24509"] for m in PATH["cross_model_contacts"]},
        "paths": {k: {"n_hops": v["n_hops"], "path": [f"{p['res']}{p.get('uniprot') or p['mature']}" for p in v["path"]]}
                  for k, v in PATH["paths"].items() if k.endswith("to_interface__hops") or k.endswith("to_FAD_C4a_neighborhood__hops")},
    },
    "msa": {
        "unpaired_n": MSA["n_total"], "paired_n": MSA["paired_sensitivity"]["A180"]["n_total"],
        "overall_mean_cons": MSA["overall"]["mean_cons"], "overall_median_cons": MSA["overall"]["median_cons"],
        "A180": MSA["variant_positions"]["A180"], "T186": MSA["variant_positions"]["T186"],
        "D564": MSA["variant_positions"]["D564"],
        "paired": MSA["paired_sensitivity"],
    },
    "predictors": VEP,
    "gnomad": GNO,
    "constraint": CON,
    "clinvar": CLIN,
    "uniprot_txndc16": UNI,
    "genetics": {
        "lead_CLSA": {"rsid": "rs117463339", "protein": "p.Ala180Gly", "beta": -0.902, "p": "7.9e-89"},
        "effect_sizes_CLSA_SD": {"rs117463339": -0.902, "rs61744423": -0.418, "rs113569986": -0.243,
                                 "rs141268117": -0.907, "rs7155490": -0.297},
        "expression_eQTL_whole_blood": {"rs113569986": {"beta": -0.645, "p": "9.3e-120"},
                                        "rs7155490": {"beta": -0.310, "p": "1.6e-54"}},
        "dosage_slope_6BT_per_expression_SD": round(0.243 / 0.645, 3),
        "expected_single_allele_loss_SD": [-0.4, -0.2],
        "observed_excess_vs_eQTL": {"A180G": "3.7x", "T186P": "3.7x", "D564G": "1.7x", "E486K": "1.2x"},
        "paradox_stress_test_v1_3_0": "see VN['paradox'] (MANUSCRIPT §3.13, Figure 5): the 3.7x excess holds only under the INTERVAL whole-blood eQTL anchor (slope 0.377); GTEx v10 whole blood 3.5x smaller (z=9.56), tissue d50 obs/pred 0.56-1.26, random-effects z=-0.96",
        "gtex_v10_note": "rs113569986 multi-tissue NES -0.20 to -0.52; A180G whole blood P=0.71, tibial artery P=1.6e-5 NES +0.29",
        "METSIM_lead_p": "6.8e-100",
    },
    "corrections": {
        "rs141268117_G": {"protein": "p.Thr186Pro", "codon": "Aca>Cca", "old_notation": "p.Thr186Ser",
                          "note": "Thr186Ser is the ultra-rare A allele (gnomAD exome 3 alleles, 2.1e-6)"},
        "rs7155490_T": {"protein": "p.Glu486Lys", "codon": "Gaa>Aaa", "old_notation": "p.Glu486*",
                        "note": "Glu486Ter is the ultra-rare A allele (gnomAD 9 alleles, 6.2e-6); MAF 17-22%"},
        "distances": {"old": "19-49 A (memo)", "new_variant_to_FAD_C4a_A": [52.3, 60.5, 78.9],
                      "new_variant_to_ERFAD_surface_A": [18.75, 27.90, 34.30],
                      "new_ERp90_closest_to_C4a_A": 27.6, "old_ERp90_closest_to_C4a_A": 25.38},
    },
    "hypotheses": hyp,
    "experiments": [
        {"id": "E1", "design": "CHX chase + Western (WT / A180G / T186P / D564G / E486K; +/- MG132, ERAD inhibitor)", "tests": "M1 half-life/degradation"},
        {"id": "E2", "design": "CD/DSF Tm, SEC (recombinant ERp90 domain or full-length, +/- ERFAD)", "tests": "M1 vs M2"},
        {"id": "E3", "design": "co-IP ERFAD-ERp90 variants + ERFAD protein WB under co-expression", "tests": "M2 + dominant-negative/co-ERAD"},
        {"id": "E4", "design": "cellular 6-BT LC-MS/MS (WT vs variant ERp90) with expression quantification", "tests": "genetics -> cell mechanism"},
        {"id": "E5", "design": "T186P-specific: turn 157-160 substitutions (P/A/V) and beta-strand E161-165 compensatory mutants", "tests": "why T186P is strong"},
        {"id": "E6", "design": "domain-wise ERFAD binding: Trx2 alone, Trx4-5 alone, full-length", "tests": "low-confidence Trx2 contact"},
        {"id": "E7", "design": "AF3 variant inputs 05-09 (05 A180G, 06 D564G, 07 T186P, 08 A180G+D564G, 09 A180G+T186P)", "tests": "hypothesis generation (not run)"},
    ],
    "af3_inputs": {
        "seed": 1356536054,
        "files": ["05_af3_erp90_a180g.json", "06_af3_erp90_d564g.json", "07_af3_erp90_t186p.json",
                  "08_af3_erp90_a180g_d564g.json", "09_af3_erp90_a180g_t186p.json"],
        "submitted": False,
    },
    "licenses": {"code": "MIT", "manuscript_tables_figures": "CC-BY-4.0", "af3_output": "AlphaFold Server Output Terms of Use"},
}

# attach per-variant summary block
for key in ("A180G", "T186S", "D564G"):
    v = VM[key]
    lab = {"A180G": "A180G", "T186S": "T186P", "D564G": "D564G"}[key]
    VN["variants"][lab] = {
        "rsid": VAR[key]["rsid"], "protein": VAR[key]["protein"], "mature": v["mature"], "uniprot": v["uniprot"],
        "ss": v["ss"], "plddt_CA": v["plddt"]["CA"], "sasa_complex": f(v["sasa_complex"]),
        "rsa_pct": f(v["rel_sasa_complex_pct"], 1), "sasa_sidechain": f(v["sasa_sidechain_complex"]),
        "dist_FAD_C4a": v["dist_FAD_C4a"], "dist_ERFAD_min": v["dist_otherchain_min"],
        "dist_nearest_interface": nearest_iface[key][1],
        "conservation_pct": MSA["variant_positions"][{"A180G": "A180", "T186S": "T186", "D564G": "D564"}[key]]["cons_pct"],
        "gly_pct": MSA["variant_positions"][{"A180G": "A180", "T186S": "T186", "D564G": "D564"}[key]]["G_pct"],
        "per_atom_sasa": EXT[key]["per_atom_sasa"],
        "n_conserved_neighbors_ge80": EXT[key]["n_ge80"], "n_conserved_neighbors_ge90": EXT[key]["n_ge90"],
        "neighbor_atoms": ATN[{"A180G": "A180G", "T186S": "T186P", "D564G": "D564G"}[key]],
    }

with open(RES / "verified_numbers.json", "w") as fh:
    if AF3_A180G is not None:
        VN["af3_a180g"] = {
            "meta": AF3_A180G["meta"],
            "summary": AF3_A180G["summary"],
            "matched_pairs": AF3_A180G["matched_pairs"],
            "pairwise_rmsd": AF3_A180G["pairwise_rmsd"],
            "within_run_rmsd": AF3_A180G.get("within_run_rmsd"),
            "per_model_key": {
                tag: [{k: m.get(k) for k in (
                    "model", "res153_comp", "iptm", "iptm_ERFAD_ERp90", "pae_min_ERFAD_ERp90",
                    "plddt_res153_CA", "contacts_le5_n_residues", "contacts_le5_n_atoms",
                    "val111_min_dist", "val111_min_pair", "val111_min_dist_153backbone_to_val111",
                    "CA_distance_153_111", "val111_chi1_deg",
                    "interface_ERp90_residues_4.5A", "interface_ERFAD_residues_4.5A",
                    "interface_Trx2_residues_4.5A", "gate_Ile79_Phe398_min_dist",
                    "FAD_N5_NADPH_C4N_dist", "FAD_C4A_NADPH_C4N_dist",
                    "res153_min_dist_to_FAD_C4A", "res153_min_dist_to_ERFAD",
                    "ERp90_closest_dist_to_FAD_C4A", "helix_144_156_hbond_proxy")}
                    for m in AF3_A180G["per_model"][tag]]
                for tag in ("WT", "A180G")
            },
        }
    if AF3_TRIO is not None:
        T = AF3_TRIO
        VN["af3_trio"] = {
            "meta": {k: v for k, v in T["meta"].items() if k != "definitions"},
            "definitions": T["meta"]["definitions"],
            "dihedral_convention_check": T["meta"]["dihedral_convention_check"],
            "t186p_proline_geometry_check": T["meta"]["t186p_proline_geometry_check"],
            "residue_identity_checks": T["meta"]["residue_identity_checks"],
            "v1_1_0_consistency_check": T["meta"]["v1_1_0_consistency_check"],
            "honest_limitations": T["meta"]["honest_limitations"],
            "twenty_model_table": T["twenty_model_table"],
            "within_run_rmsd": T["within_run_rmsd"],
            "variant_comparison": {
                vk: {
                    "spec": T["variant_comparison"][vk]["spec"],
                    "best_match_wt_by_ERp90_global": T["variant_comparison"][vk]["best_match_wt_by_ERp90_global"],
                    "best_match_wt_by_domain_local": T["variant_comparison"][vk]["best_match_wt_by_domain_local"],
                    "matched_pairs": T["variant_comparison"][vk]["matched_pairs"],
                    "summary": T["variant_comparison"][vk]["summary"],
                    "same_index_rmsd": T["variant_comparison"][vk]["pairwise_rmsd"]["same_index"],
                    "all_25_pairs_stats": T["variant_comparison"][vk]["pairwise_rmsd"]["all_25_pairs_stats"],
                } for vk in ("A180G", "D564G", "T186P")
            },
            "per_model_key": {
                tag: [{k: m.get(k) for k in (
                    "model", "iptm", "iptm_ERFAD_ERp90", "pae_min_ERFAD_ERp90", "iptm_ERFAD_FAD",
                    "iptm_ERFAD_NADPH", "has_clash", "plddt_153_CA", "plddt_159_CA", "plddt_537_CA",
                    "interface_ERp90_residues_4.5A", "interface_ERFAD_residues_4.5A",
                    "gate_Ile79_Phe398_min_dist", "FAD_N5_NADPH_C4N_dist",
                    "val111_min_dist", "val111_min_dist_153backbone_to_val111",
                    "d537_to_tyr533_oh_min", "d537_od_removed_ctrl_to_tyr533_oh",
                    "d537_backbone_ctrl_to_tyr533_oh", "phi_159", "psi_159", "psi_158", "omega_159")}
                    for m in T["per_model"][tag]]
                for tag in ("WT", "A180G", "D564G", "T186P")
            },
        }
    if PARADOX is not None:
        VN["paradox"] = PARADOX
    json.dump(VN, fh, ensure_ascii=False, indent=1)

# ------------------------------------------------------------------ 9. summary_tables.md
def md_table(header, rows):
    out = ["| " + " | ".join(header) + " |", "|" + "|".join(["---"] * len(header)) + "|"]
    for r in rows:
        out.append("| " + " | ".join(str(c) for c in r) + " |")
    return "\n".join(out)


lines = []
lines.append("# Curated result tables — ERp90 (TXNDC16) 6-BT variant mechanisms (Paper 3)\n")
lines.append(f"Gilboda (@gilboda1), Ph.D. · v{VERSION} · 업데이트: {UPDATE_TS}\n")
lines.append("All values are rebuilt from the shipped JSON files by `scripts/build_results.py`. "
             "Grades: [DB확인] public DB/API · [자체분석] direct calculation · [추론] interpretation · [미확인] not verified.\n")

lines.append("\n## Table 1. Variant numbering and domain [자체분석]\n")
lines.append(md_table(
    ["variant", "rsid", "UniProt", "mature", "domain (Pfam)", "SS", "pLDDT CA", "SASA (Å²)", "RSA %", "side-chain SASA (Å²)"],
    [[r["variant"], r["rsid"], r["uniprot_res"], r["mature_res"], r["domain"], r["ss"], r["plddt_CA"],
      r["sasa_complex_A2"], r["rsa_pct"], r["sasa_sidechain_A2"]] for r in rows]))

lines.append("\n## Table 2. Distance map (minimum heavy-atom distance, Å, AF3 model_0) [자체분석]\n")
lines.append(md_table(["target", "A180G", "T186P", "D564G"],
                      [[k] + v for k, v in dist_targets.items()]))
lines.append("\nERp90 closest atom to FAD-C4a: **Lys97 NZ 27.63 Å** (mature 70; 24.8–29.7 Å across 10 models). "
             "ERFAD interface: 95 ERp90 ↔ 86 ERFAD residues (≤4.5 Å). Interface buried area of the three variant residues = 0.0 Å².")

lines.append("\n## Table 3. Steric/physical proxies [자체분석; static, not ΔΔG]\n")
lines.append(md_table(
    ["variant", "atom SASA (Å²)", "removed vdW volume (Å³)", "polar contacts <3.6 Å", "neighbors 6/8/10 Å",
     "conserved ≥80% within 10 Å"],
    [["A180G", "CB 0.24; O 1.15", 19.5, "none (CB only)", "14 / 32 / 43", "13 (8 ≥90%)"],
     ["T186P", "OG1 18.9; CG2 25.5; O 16.0", 33.0, "none (OG1···OG1 T158 3.83 Å)", "10 / 20 / 28", "5 (3 ≥90%)"],
     ["D564G", "OD1 1.88; OD2 26.3; CG 4.7; CB 18.0", 34.6,
      "OD1–Tyr533 OH 2.57; OD2–Tyr533 OH 3.39; OD1–Val538 N 3.49", "8 / 20 / 25", "0"]]))

lines.append("\n## Table 4. Deep-MSA conservation and substitution spectrum (n = 9,560) [자체분석]\n")
lines.append(md_table(
    ["position", "WT", "conservation %", "gap %", "top substitutions (%, count)"],
    [["A180 (mature 153)", "Ala", 93.4, 93.7, "Ala 93.4 · Val 3.8 · Thr 1.0 · Phe 0.5 · Ser 0.3 (2) · Gly 0.3 (2) · Met 0.3"],
     ["T186 (mature 159)", "Thr", 17.4, 93.9, "Lys 42.1 · Thr 17.4 · Val 10.5 · Ile 5.0 · Ser 4.5 · Ala 4.3 · Gly 0.3; Pro 0.17% (1 seq)"],
     ["D564 (mature 537)", "Asp", 48.0, 84.8, "Asp 48.0 · Glu 13.9 · Ala 7.6 · Leu 7.5 · Ser 4.0 · Thr 3.2 · Gly 1.2"],
     ["D373 (mature 346, ref)", "Asp", 77.7, 90.8, "Asp 77.7 · Glu 9.1 · Ser 2.6"],
     ["E486 (mature 459, ref)", "Glu", 34.1, 15.9, "Glu 34.1 · Asp 28.4 · Ala 6.8 · Gln 5.5 · Lys 4.7"]]))
lines.append("\nPaired MSA (n = 18,277) sensitivity: A180 97.8%, T186 25.9%, D564 56.9%.")

lines.append("\n## Table 5. Predictors (Ensembl VEP REST, MANE Select ENST00000281741.9; release 116) and gnomAD v4 frequencies [DB확인]\n")
lines.append(md_table(
    ["rsid (allele)", "protein", "SIFT", "PolyPhen-2", "CADD", "REVEL", "AlphaMissense", "SpliceAI", "gnomAD exome AF % (hom)"],
    [["rs117463339 C", "p.Ala180Gly", "deleterious 0.00", "probably damaging 0.997", 25.4, 0.276, "0.467 (ambiguous)", 0.00, "2.786 (669)"],
     ["rs141268117 G", "p.Thr186Pro", "tolerated 0.05", "benign 0.286", 17.2, 0.049, "0.118 (likely benign)", 0.01, "0.271 (5)"],
     ["rs61744423 C", "p.Asp564Gly", "deleterious 0.01", "possibly damaging 0.887", 27.6, 0.123, "0.181 (likely benign)", 0.03, "2.547 (544)"],
     ["rs7155490 T", "p.Glu486Lys", "tolerated 0.16", "benign 0.023", 15.4, 0.052, "0.069 (likely benign)", 0.00, "17.49 (23,624)"],
     ["rs7155490 A (ultra-rare)", "p.Glu486Ter", "—", "—", 34.0, "—", "—", "—", "9 alleles (6.2e-6)"],
     ["rs141268117 A (ultra-rare)", "p.Thr186Ser", "tolerated 0.29", "benign 0.005", 13.9, 0.034, "0.080 (likely benign)", "—", "3 alleles (2.1e-6)"]]))
lines.append("\nTXNDC16 constraint [DB확인]: pLI = 4.5×10⁻²², LOEUF = 1.049, obs/exp LoF = 74/85.6, mis_z = −0.17 → LoF-tolerant. "
             "FOXRED2: pLI 1.1×10⁻⁶, LOEUF 0.819 (32/52.5). ClinVar: 0 records for the four variants; TXNDC16 153 records, 0 pathogenic.")

lines.append("\n## Table 6. Dosage axis and effect-size paradox (CLSA β in SD) [제2편 values]\n")
lines.append(md_table(
    ["signal", "protein", "class", "expression β (whole blood)", "6-BT β (CLSA, SD)", "note"],
    [[e["signal"], e["protein"], e["class"], e["expr_beta_whole_blood"] if e["expr_beta_whole_blood"] is not None else "—",
      e["gwas_beta_clsa_sd"], e["note"]] for e in eff]))
lines.append("\nDosage slope Δ6-BT/Δexpression ≈ 0.38 (0.243/0.645) → a single-allele loss predicts ≈ −0.2 to −0.4 SD. "
             "A180G and T186P are 3.7× this expectation; D564G 1.7×.")

lines.append("\n## Table 7. Mechanistic hypotheses M1–M5 [판정]\n")
lines.append(md_table(["id", "mechanism", "verdict", "key evidence", "key counter"],
                      [[h["id"], h["mechanism"], h["verdict"], h["key_evidence"], h["key_counter"]] for h in hyp]))

lines.append("\n## Table 8. Proposed wet-lab experiments E1–E7\n")
lines.append(md_table(["id", "design", "tests"], [[e["id"], e["design"], e["tests"]] for e in VN["experiments"]]))

lines.append("\n## Table 9. Corrections to earlier records [정정]\n")
lines.append(md_table(
    ["item", "earlier", "corrected", "evidence"],
    [["rs141268117 effect allele G", "p.Thr186Ser", "p.Thr186Pro (Aca→Cca)", "VEP, gnomAD hgvsp, CDS codon"],
     ["rs7155490 common allele T", "p.Glu486*", "p.Glu486Lys (Gaa→Aaa); Glu486Ter is the ultra-rare A allele", "VEP, gnomAD, CDS codon"],
     ["variant → FAD-C4a distance", "19–49 Å", "52.3 / 60.5 / 78.9 Å", "model_0 heavy-atom min distance"],
     ["ERp90 closest atom → FAD-C4a", "25.38 Å (Asp454 OD2)", "27.63 Å (Lys97 NZ, model_0); 24.8–29.7 Å (10 models); Asp454 OD2 31.8 Å", "model_0, models 0–4 + run2"]]))

if AF3_A180G is not None:
    S = AF3_A180G["summary"]

    def _ms(ent):
        if not ent:
            return "—"
        return f"{ent['mean']:.2f} ± {ent['sd']:.2f} [{ent['min']:.2f}–{ent['max']:.2f}]"

    def _ms3(ent):
        if not ent:
            return "—"
        return f"{ent['mean']:.3f} ± {ent['sd']:.3f} [{ent['min']:.3f}–{ent['max']:.3f}]"

    lines.append("\n## Table 10. AF3 same-seed (1356536054) WT vs ERp90 p.Ala180Gly (mature Ala153Gly): 5-model mean ± SD [range] [자체분석]\n")
    lines.append("Per-model and paired values: `af3_a180g_comparison.json` / `.csv`; matched pairs: `af3_a180g_matched_pairs.csv`. "
                 "Delta column = paired (each A180G model minus its best-matching WT model by global ERp90 Cα RMSD: WT indices 0,2,2,2,4 for A180G 0–4).\n")
    _rows10 = []
    for k, lab in [
        ("val111_min_dist", "Val111(min) — B:153 min heavy-atom distance"),
        ("val111_min_dist_153backbone_to_val111", "153 backbone (N/CA/C/O) → Val111 min (= WT Cβ-deleted static control)"),
        ("CG2val111_CA153_distance", "Val111 CG2 — 153 CA"),
        ("CA_distance_153_111", "153 CA — Val111 CA"),
        ("val111_chi1_deg", "Val111 χ1 (N-CA-CB-CG1, deg)"),
        ("plddt_res153_CA", "pLDDT 153 CA"),
        ("plddt_ERp90_CA_mean", "pLDDT ERp90 CA mean"),
        ("plddt_Trx2_CA_mean", "pLDDT Trx2 (104–223) CA mean"),
        ("contacts_le5_n_residues", "Contacts ≤5.0 Å: partner residues"),
        ("contacts_le5_n_atoms", "Contacts ≤5.0 Å: partner heavy atoms"),
        ("interface_ERp90_residues_4.5A", "Interface ERp90 residues ≤4.5 Å"),
        ("interface_ERFAD_residues_4.5A", "Interface ERFAD residues ≤4.5 Å"),
        ("interface_Trx2_residues_4.5A", "Interface Trx2 (104–223) residues ≤4.5 Å"),
        ("gate_Ile79_Phe398_min_dist", "Gate Ile79–Phe398 (ERFAD A:53–A:372) min (Å)"),
        ("FAD_N5_NADPH_C4N_dist", "FAD(N5)–NADPH(C4N) (Å)"),
        ("FAD_C4A_NADPH_C4N_dist", "FAD(C4A)–NADPH(C4N) (Å)"),
        ("res153_min_dist_to_FAD_C4A", "Residue 153 → FAD-C4a (Å)"),
        ("res153_min_dist_to_ERFAD", "Residue 153 → ERFAD (Å)"),
        ("iptm", "Complex ipTM"),
        ("iptm_ERFAD_ERp90", "ERFAD–ERp90 ipTM"),
        ("pae_min_ERFAD_ERp90", "ERFAD–ERp90 PAE_min (Å)"),
        ("helix_144_156_hbond_proxy", "Helix H144–156 O(i)···N(i+4) ≤3.5 Å count"),
    ]:
        ent = S.get(k)
        if not ent:
            continue
        delta = ent.get("paired_delta_bestmatch")
        _rows10.append([lab, _ms(ent["WT"]), _ms(ent["A180G"]),
                        _ms(delta) if delta else "—",
                        ("%+.2f" % ent["unpaired_delta_mean"]) if ent.get("unpaired_delta_mean") is not None else "—"])
    lines.append(md_table(["metric (5 models)", "WT", "A180G", "Δ paired (A180G − matched WT)", "Δ unpaired mean"], _rows10))
    lines.append("\n**Cα RMSD (A180G vs best-match WT by global ERp90 Cα RMSD)**\n")
    _rows10b = []
    for k, lab in [("ERp90_CA_global_rmsd", "ERp90 global CA RMSD (best match)"),
                   ("ERFAD_CA_global_rmsd", "ERFAD global CA RMSD (same pair)"),
                   ("Trx2_CA_local_rmsd", "Trx2 (104–223) local CA RMSD"),
                   ("H144_156_CA_Trx2frame_rmsd", "H144–156 CA RMSD (Trx2 frame)"),
                   ("H144_156_CA_self_rmsd", "H144–156 CA RMSD (self-fit)")]:
        ent = S.get("matched__" + k)
        if ent:
            _rows10b.append([lab, _ms(ent)])
    _rows10b.append(["ERFAD CA RMSD at own best-matching WT model", _ms(S.get("ERFAD_bestmatch_by_ERFAD_CA_rmsd"))])
    _rows10b.append(["All 25 WT×A180G pairs: ERp90 global CA RMSD", _ms(AF3_A180G["pairwise_rmsd"]["all_25_pairs_stats"]["ERp90_CA_global"])])
    _rows10b.append(["All 25 WT×A180G pairs: ERFAD global CA RMSD", _ms(AF3_A180G["pairwise_rmsd"]["all_25_pairs_stats"]["ERFAD_CA_global"])])
    lines.append(md_table(["RMSD metric", "A180G vs WT"], _rows10b))
    lines.append("\n**Val111 motion after Trx2-domain (104–223) CA superposition (matched pairs)**\n")
    _rows10c = []
    for k, lab in [("val111_CA_disp_Trx2", "Val111 CA displacement"),
                   ("val111_backbone_rmsd_Trx2", "Val111 backbone (N/CA/C/O) RMSD"),
                   ("val111_sidechain_rmsd_Trx2", "Val111 sidechain (CB/CG1/CG2) RMSD"),
                   ("val111_sidechain_centroid_disp_Trx2", "Val111 sidechain centroid displacement"),
                   ("res153_backbone_rmsd_Trx2", "Residue 153 backbone RMSD"),
                   ("relaxation_delta_vs_CB_deleted_WT", "A180G val111_min_dist − WT Cβ-deleted control")]:
        ent = S.get("matched__" + k)
        if ent:
            _rows10c.append([lab, _ms3(ent)])
    lines.append(md_table(["metric (Å)", "mean ± SD [range]"], _rows10c))
    lines.append("\n→ The +1.12 Å Val111 min-distance increase is the loss of the Ala153 Cβ (WT Cβ-deleted control 4.96 Å); "
                 "the A180G model is 0.24 Å *closer* than that control (Val111 CG2–153 CA 4.71 vs 4.96 Å) with Val111 χ1 unchanged "
                 "(−178.2° vs −178.1°), Val111 CA displacement 0.14 Å and sidechain RMSD 0.16 Å in the Trx2 frame — i.e. no meaningful "
                 "backbone or side-chain rearrangement; local fold (Trx2 CA RMSD 0.13 Å, H144–156 0.09 Å), interface, gate and FAD–NADPH geometry are unchanged. "
                 "Global ERp90/ERFAD RMSD spread (0.6–16.0 / 0.3–13.6 Å) is ensemble conformational heterogeneity that is already present within each run "
                 "(WT within-run ERp90 2.6–23.1 Å, ERFAD 2.0–13.0 Å). AF3 does not report ΔΔG and this static comparison does not test thermodynamic stability.\n")


if AF3_TRIO is not None:
    T = AF3_TRIO
    VC = T["variant_comparison"]
    VORD = ["A180G", "D564G", "T186P"]

    def _tms(ent):
        if not ent:
            return "—"
        return f"{ent['mean']:.2f} ± {ent['sd']:.2f} [{ent['min']:.2f}–{ent['max']:.2f}]"

    def _tms3(ent):
        if not ent:
            return "—"
        return f"{ent['mean']:.3f} ± {ent['sd']:.3f} [{ent['min']:.3f}–{ent['max']:.3f}]"

    # ---- Table 11: trio overview (4 runs x 5 models)
    lines.append("\n## Table 11. AF3 same-seed (1356536054) trio overview — 20 models (WT 5 + A180G 5 + D564G 5 + T186P 5): group mean ± SD [range] [자체분석]\n")
    lines.append("Per-model values and paired deltas: `af3_trio_comparison.json` / `.csv`, `af3_trio_summary.csv`, "
                 "`af3_trio_twenty_models.csv`; produced by `scripts/analyze_af3_trio.py`. "
                 "Best-match WT partner for each variant model (by global ERp90 Cα RMSD): "
                 f"A180G {VC['A180G']['best_match_wt_by_ERp90_global']}, "
                 f"D564G {VC['D564G']['best_match_wt_by_ERp90_global']}, "
                 f"T186P {VC['T186P']['best_match_wt_by_ERp90_global']}.\n")
    _rows11 = []
    for k, lab in [
        ("iptm", "Complex ipTM"),
        ("iptm_ERFAD_ERp90", "ERFAD–ERp90 ipTM"),
        ("pae_min_ERFAD_ERp90", "ERFAD–ERp90 PAE_min (Å)"),
        ("iptm_ERFAD_FAD", "ERFAD–FAD ipTM"),
        ("iptm_ERFAD_NADPH", "ERFAD–NADPH ipTM"),
        ("gate_Ile79_Phe398_min_dist", "Gate Ile79–Phe398 (ERFAD A:53–A:372, Å)"),
        ("FAD_N5_NADPH_C4N_dist", "FAD(N5)–NADPH(C4N) (Å)"),
        ("has_clash", "has_clash (AF3 flag)"),
        ("interface_ERp90_residues_4.5A", "ERFAD↔ERp90 interface: ERp90 residues ≤4.5 Å"),
        ("interface_ERFAD_residues_4.5A", "ERFAD↔ERp90 interface: ERFAD residues ≤4.5 Å"),
    ]:
        wr = VC["A180G"]["summary"][k]["WT"]
        cells = [lab, _tms(wr)] + [_tms(VC[v]["summary"][k][v]) for v in VORD]
        _rows11.append(cells)
    for res, vk in (("153", "A180G"), ("537", "D564G"), ("159", "T186P")):
        kp = f"plddt_{res}_CA"
        kd = f"matched__delta_plddt_{res}_CA"
        wr = VC[vk]["summary"][kp]["WT"]; mu = VC[vk]["summary"][kp][vk]; pd_ = VC[vk]["summary"][kd]
        cells = [f"pLDDT {res} CA (variant site; WT row shared)", _tms(wr)]
        for v in VORD:
            if v == vk:
                cells.append(f"{_tms(mu)}  ·  Δ paired {_tms3(pd_)}")
            else:
                cells.append("—")
        _rows11.append(cells)
    lines.append(md_table(["metric (per run n = 5)", "WT", "A180G (B:153)", "D564G (B:537)", "T186P (B:159)"], _rows11))
    lines.append("\n→ In all 20 models the complex ipTM (0.76–0.78), ERFAD–ERp90 ipTM (0.78–0.80), ERFAD–FAD/NADPH ipTM "
                 "(0.90–0.92 / 0.87–0.88), gate Ile79–Phe398 (4.03–4.52 Å), FAD(N5)–NADPH(C4N) (4.66–4.95 Å) and "
                 "the ERFAD–ERp90 interface (86–112 / 77–100 residues) are unchanged, and has_clash = 0.0 in every model. "
                 "The only pLDDT shift beyond noise is D564G at B:537 CA (Δ −3.92 ± 0.20).\n")

    # ---- Table 12: D564G
    S = VC["D564G"]["summary"]
    lines.append("\n## Table 12. AF3 same-seed WT vs ERp90 p.Asp564Gly (mature Asp537Gly): 5-model mean ± SD [range], paired Δ [자체분석]\n")
    lines.append("Residue identity was verified from the mmCIF `label_comp_id` in all 20 models: **B:533 is TYR (= UniProt Tyr560)** "
                 "and **B:506 is PHE (= UniProt Phe533, first residue of Trx5)** — B:506 is not Tyr533. "
                 "Static controls are computed on the matched WT coordinates: (i) OD1/OD2 deleted only (CB/CG kept); "
                 "(ii) exact Gly substitution without relaxation (backbone N/CA/C/O only).\n")
    _rows12 = []
    for k, lab in [
        ("d537_to_tyr533_oh_min", "Tyr533 OH – residue 537 min heavy-atom distance (Å)"),
        ("d537_od_removed_ctrl_to_tyr533_oh", "WT control: OD1/OD2 deleted only (CG kept) → Tyr533 OH (Å)"),
        ("d537_backbone_ctrl_to_tyr533_oh", "WT control: backbone N/CA/C/O only (pure Gly substitution) → Tyr533 OH (Å)"),
        ("d537_CA_to_tyr533_oh", "Residue 537 CA → Tyr533 OH (Å)"),
        ("d537_OD1_to_tyr533_OH", "WT Asp537 OD1 → Tyr533 OH (Å)"),
        ("d537_OD2_to_tyr533_OH", "WT Asp537 OD2 → Tyr533 OH (Å)"),
        ("plddt_537_CA", "pLDDT 537 CA"),
        ("plddt_Trx5_CA_mean", "pLDDT Trx5 (506–695) CA mean"),
        ("plddt_turn534_544_CA_mean", "pLDDT turn 534–544 CA mean"),
        ("interface_ERp90_residues_4.5A", "ERFAD↔ERp90 interface: ERp90 residues ≤4.5 Å"),
        ("interface_ERFAD_residues_4.5A", "ERFAD↔ERp90 interface: ERFAD residues ≤4.5 Å"),
        ("iptm", "Complex ipTM"),
        ("iptm_ERFAD_ERp90", "ERFAD–ERp90 ipTM"),
        ("gate_Ile79_Phe398_min_dist", "Gate Ile79–Phe398 (Å)"),
        ("FAD_N5_NADPH_C4N_dist", "FAD(N5)–NADPH(C4N) (Å)"),
    ]:
        e = S[k]
        wv = e["WT"]; mv = e.get("D564G")
        if e.get("paired_delta_bestmatch"):
            d = e["paired_delta_bestmatch"]
            dl = f"{d['mean']:+.3f} ± {d['sd']:.3f} [{d['min']:+.3f}–{d['max']:+.3f}]"
        else:
            dl = "—"
        _rows12.append([lab, _tms(wv), _tms(mv) if mv else "—", dl])
    for k, lab in [
        ("turn_CA_rmsd_domainframe", "turn 534–544 CA RMSD, Trx5 frame (Å)"),
        ("turn_CA_rmsd_self", "turn 534–544 CA RMSD, self-fit (Å)"),
        ("domain_local_CA_rmsd", "Trx5 (506–695) local CA RMSD (Å)"),
        ("res_CA_disp_domainframe", "Residue 537 CA displacement, Trx5 frame (Å)"),
        ("res_backbone_rmsd_domainframe", "Residue 537 backbone RMSD, Trx5 frame (Å)"),
        ("turn_max_CA_disp", "Max turn 534–544 CA displacement (Å)"),
        ("tyr533_OH_disp_domainframe", "Tyr533 OH displacement, Trx5 frame (Å)"),
        ("delta_d537_min_vs_WT", "Δ min distance vs WT (Å)"),
        ("delta_d537_min_vs_OD_removed_ctrl", "Δ min distance vs WT OD1/OD2-removed control (Å)"),
        ("delta_d537_min_vs_backbone_ctrl", "Δ min distance vs WT backbone-only control (Å)"),
        ("delta_d537_CA_to_tyr533_oh_vs_WT", "Δ (537 CA → Tyr533 OH) vs WT (Å)"),
    ]:
        e = S["matched__" + k]
        _rows12.append([lab + " [matched]", f"{e['mean']:.3f} ± {e['sd']:.3f} [{e['min']:.3f}–{e['max']:.3f}]", "", ""])
    lines.append(md_table(["metric (5 models)", "WT", "D564G", "Δ paired (D564G − matched WT)"], _rows12))
    lines.append("\n→ WT Asp537 OD1 hydrogen-bonds Tyr533 OH (2.54 ± 0.06 Å). In D564G the nearest atom to Tyr533 OH is Gly537 CA "
                 "at 3.41 ± 0.062 Å (paired Δ +0.872 ± 0.046 Å). That is 0.144 ± 0.034 Å farther than the WT OD1/OD2-removed "
                 "static control (3.27 ± 0.05 Å, CG remaining) but 1.370 ± 0.038 Å closer than the pure backbone-only control "
                 "(4.78 ± 0.03 Å): the AF3 Gly model does not merely delete the side chain — the turn 534–544 relaxes inward "
                 "(536 CA ≈ 1.0 Å, 537 CA 1.391 ± 0.068 Å, 538 CA ≈ 0.4 Å; Tyr533 OH moves 0.578 ± 0.008 Å). "
                 "This is a real local backbone/turn fingerprint (turn CA RMSD 0.554 ± 0.024 Å in the Trx5 frame; "
                 "Trx5 local CA RMSD 0.175 ± 0.021 Å), unlike A180G. pLDDT at B:537 CA drops 86.04 → 82.12 "
                 "(Δ −3.92 ± 0.20; turn 534–544 mean 86.55 → 84.43) — the only large pLDDT change among the three variants. "
                 "Caveat: the WT Trx5 ensemble is itself flexible (within-run turn 534–544 RMSD 0.436 ± 0.165 Å, "
                 "residue 537 CA 0.435 ± 0.172 Å, range 0.18–0.74), so the 1.39 Å displacement is ~3.2× but not infinitely "
                 "larger than the within-run null. Global ERp90/ERFAD RMSD spread is ensemble heterogeneity as in A180G "
                 f"(D564G best-match global ERp90 {S['matched__ERp90_CA_global_rmsd']['mean']:.2f} ± {S['matched__ERp90_CA_global_rmsd']['sd']:.2f} Å). "
                 "AF3 reports no ΔΔG: the loss of the buried Asp564 carboxylate H-bond is a static physical fingerprint, "
                 "not a stability measurement.\n")

    # ---- Table 13: T186P
    S = VC["T186P"]["summary"]
    lines.append("\n## Table 13. AF3 same-seed WT vs ERp90 p.Thr186Pro (mature Thr159Pro): 5-model mean ± SD [range], paired Δ [자체분석]\n")
    dih = T["meta"]["dihedral_convention_check"]
    pro = T["meta"]["t186p_proline_geometry_check"]
    lines.append("Backbone torsions are standard IUPAC signed dihedrals: φ = C(i−1)–N(i)–CA(i)–C(i), ψ = N(i)–CA(i)–C(i)–N(i+1), "
                 "ω = CA(i−1)–C(i−1)–N(i)–CA(i). Sign convention validated against an independent plane-normal (Blondel & Karplus) "
                 f"implementation (200 random triplets, max |Δ| = {dih['max_abs_deviation_deg']}°) and against the textbook "
                 f"α-helix sign (WT H144–156 φ mean {dih['helix_H144_156_WT_model0_phi_mean_deg']}°, ψ mean "
                 f"{dih['helix_H144_156_WT_model0_psi_mean_deg']}°). Proline φ159 = {pro['phi_159_T186P_mean_deg']}° "
                 f"[{pro['phi_159_T186P_range_deg'][0]} to {pro['phi_159_T186P_range_deg'][1]}] lies inside the expected Pro region "
                 f"({pro['expected_proline_phi_region_deg'][0]}° to {pro['expected_proline_phi_region_deg'][1]}°); "
                 f"ω159 stays trans ({pro['omega_159_T186P_mean_deg']}°, Δ {S['matched__delta_omega_159']['mean']:+.2f}° circular); "
                 f"the Pro ring is closed (N–CD {pro['pro159_N_CD_dist_mean_A']} Å, ideal 1.47 Å).\n")
    _rows13 = []
    for k, lab in [
        ("phi_159", "φ159 (IUPAC, °)"),
        ("psi_159", "ψ159 (IUPAC, °)"),
        ("phi_158", "φ158 (°)"),
        ("psi_158", "ψ158 (°)"),
        ("omega_159", "ω159 (°; WT −176.3 → T186P +178.8, circular Δ −5.04 ± 1.14°)"),
        ("pro159_N_CD_dist", "Pro159 N–CD ring-closure distance (Å)"),
        ("plddt_159_CA", "pLDDT 159 CA"),
        ("plddt_Trx2_CA_mean", "pLDDT Trx2 (104–223) CA mean"),
        ("plddt_turn155_163_CA_mean", "pLDDT turn 155–163 CA mean"),
        ("interface_ERp90_residues_4.5A", "ERFAD↔ERp90 interface: ERp90 residues ≤4.5 Å"),
        ("interface_ERFAD_residues_4.5A", "ERFAD↔ERp90 interface: ERFAD residues ≤4.5 Å"),
        ("iptm", "Complex ipTM"),
        ("iptm_ERFAD_ERp90", "ERFAD–ERp90 ipTM"),
        ("gate_Ile79_Phe398_min_dist", "Gate Ile79–Phe398 (Å)"),
        ("FAD_N5_NADPH_C4N_dist", "FAD(N5)–NADPH(C4N) (Å)"),
    ]:
        e = S[k]
        wv = e["WT"]; mv = e.get("T186P")
        if e.get("paired_delta_bestmatch"):
            d = e["paired_delta_bestmatch"]
            dl = f"{d['mean']:+.3f} ± {d['sd']:.3f} [{d['min']:+.3f}–{d['max']:+.3f}]"
        else:
            dl = "—"
        _rows13.append([lab, _tms(wv), _tms(mv) if mv else "—", dl])
    for k, lab in [
        ("turn_CA_rmsd_domainframe", "turn 155–163 CA RMSD, Trx2 frame (Å)"),
        ("turn_CA_rmsd_self", "turn 155–163 CA RMSD, self-fit (Å)"),
        ("domain_local_CA_rmsd", "Trx2 (104–223) local CA RMSD (Å)"),
        ("res_CA_disp_domainframe", "Residue 159 CA displacement, Trx2 frame (Å)"),
        ("res_backbone_rmsd_domainframe", "Residue 159 backbone RMSD, Trx2 frame (Å)"),
        ("turn_max_CA_disp", "Max turn 155–163 CA displacement (Å)"),
        ("delta_phi_159", "Δφ159 (°)"),
        ("delta_psi_159", "Δψ159 (°)"),
        ("delta_psi_158", "Δψ158 (°)"),
        ("delta_omega_159", "Δω159 (circular, °)"),
    ]:
        e = S["matched__" + k]
        _rows13.append([lab + " [matched]", f"{e['mean']:.3f} ± {e['sd']:.3f} [{e['min']:.3f}–{e['max']:.3f}]", "", ""])
    lines.append(md_table(["metric (5 models)", "WT", "T186P", "Δ paired (T186P − matched WT)"], _rows13))
    lines.append("\n→ The proline substitution shifts φ159 by +19.0 ± 4.4° (−99.1 → −78.3°) and ψ159 by +13.8 ± 0.7° "
                 "(−37.1 → −23.4°), and moves the *preceding* residue's ψ158 by −28.2 ± 2.2° (−21.7 → −51.4°). "
                 "Residue 159 CA moves 0.403 ± 0.054 Å in the Trx2 frame (backbone RMSD 0.331 ± 0.056 Å; WT within-run null "
                 "0.089 ± 0.031 Å, max 0.13 → ~4.5× the null), turn 155–163 CA RMSD 0.186 ± 0.035 Å (WT null 0.107 ± 0.035; "
                 "Trx2 0.148 ± 0.063; WT Trx2 null 0.213 ± 0.054). pLDDT is unchanged (159 CA 86.02 → 85.82, Δ −0.24 ± 0.58; "
                 "turn mean 87.70 → 87.39). So T186P leaves a crisp, reproducible local φ/ψ + backbone fingerprint while "
                 "keeping global fold, interface, gate, FAD–NADPH geometry and confidence. Global ERp90/ERFAD RMSD spread "
                 f"is ensemble heterogeneity (T186P best-match global ERp90 {S['matched__ERp90_CA_global_rmsd']['mean']:.2f} ± {S['matched__ERp90_CA_global_rmsd']['sd']:.2f} Å). "
                 "AF3 reports no ΔΔG.\n")

    # ---- Table 14: trio local fingerprints vs WT within-run null
    lines.append("\n## Table 14. Trio local fingerprints (5 paired models) vs WT within-run null (10 pairs) [자체분석]\n")
    _rows14 = []
    for vk, tkey, nkey, rkey in (("A180G", "turn_CA_rmsd_domainframe", "H144_156_CA_Trx2frame", "res153_CA_disp_Trx2"),
                                 ("D564G", "turn_CA_rmsd_domainframe", "turn534_544_CA_Trx5frame", "res537_CA_disp_Trx5"),
                                 ("T186P", "turn_CA_rmsd_domainframe", "turn155_163_CA_Trx2frame", "res159_CA_disp_Trx2")):
        sv = VC[vk]["summary"]
        wr = T["within_run_rmsd"]
        _rows14.append([
            vk,
            _tms3(sv["matched__domain_local_CA_rmsd"]),
            _tms3(wr["WT"][{"A180G": "Trx2_local_CA", "D564G": "Trx5_local_CA", "T186P": "Trx2_local_CA"}[vk]]),
            _tms3(sv["matched__turn_CA_rmsd_domainframe"]),
            _tms3(wr["WT"][nkey]),
            _tms3(sv["matched__res_CA_disp_domainframe"]),
            _tms3(wr["WT"][rkey]),
            _tms3(sv["matched__delta_plddt_153_CA"]) if vk == "A180G" else (
                _tms3(sv["matched__delta_plddt_537_CA"]) if vk == "D564G" else _tms3(sv["matched__delta_plddt_159_CA"])),
        ])
    lines.append(md_table(["variant", "domain local CA RMSD (Å)", "WT within-run", "turn CA RMSD (domain frame, Å)",
                           "WT within-run", "variant residue CA disp (Å)", "WT within-run", "ΔpLDDT (paired)"], _rows14))
    lines.append("\n→ Null distributions (WT within-run, 10 pairs): Trx2 local 0.213 ± 0.054; Trx5 local 0.416 ± 0.174; "
                 "H144–156/Trx2 0.093 ± 0.016; turn155–163/Trx2 0.107 ± 0.035; turn534–544/Trx5 0.436 ± 0.165; "
                 "res153 CA 0.060 ± 0.021; res159 CA 0.089 ± 0.031; res537 CA 0.435 ± 0.172 Å. "
                 "The between-run ensemble is tighter than the WT within-run spread in every domain, so a matched-pair "
                 "comparison must always be read against this null: D564G and T186P move their local backbone clearly "
                 "beyond it (3.2× and 4.5× at the variant residue), A180G does not (0.14 Å, 2.3×).\n")

    # ---- Table 15: 20-model roster
    lines.append("\n## Table 15. The 20 AF3 models (same seed 1356536054): headline geometry and confidence [자체분석]\n")
    lines.append(md_table(
        ["variant", "model", "ipTM", "ERFAD–ERp90 ipTM", "PAE_min (Å)", "ERFAD–FAD ipTM", "ERFAD–NADPH ipTM",
         "Gate (Å)", "FAD(N5)–NADPH(C4N) (Å)", "has_clash", "iface ERp90/ERFAD", "pLDDT 153/159/537 CA"],
        [[r["variant"], r["model"], f"{r['iptm']:.2f}", f"{r['iptm_ERFAD_ERp90']:.2f}", f"{r['pae_min_ERFAD_ERp90']:.2f}",
          f"{r['iptm_ERFAD_FAD']:.2f}", f"{r['iptm_ERFAD_NADPH']:.2f}", f"{r['gate_Ile79_Phe398_min_dist']:.2f}",
          f"{r['FAD_N5_NADPH_C4N_dist']:.2f}", f"{r['has_clash']:.1f}",
          f"{r['interface_ERp90_residues_4.5A']}/{r['interface_ERFAD_residues_4.5A']}",
          f"{r['plddt_153_CA']:.2f}/{r['plddt_159_CA']:.2f}/{r['plddt_537_CA']:.2f}"]
         for r in T["twenty_model_table"]]))
    lines.append("\n→ All 20 models (WT 5 + A180G 5 + D564G 5 + T186P 5) have has_clash = 0.0, complex ipTM 0.76–0.78, "
                 "ERFAD–ERp90 ipTM 0.78–0.80 and FAD(N5)–NADPH(C4N) 4.66–4.95 Å: the holo complex fold and catalytic "
                 "geometry are unchanged by all three substitutions. Honest limitation (repeated): AF3 gives static geometry "
                 "and confidence only — ΔΔG, stability and ERAD (M1) are not measured.\n")

if PARADOX is not None:
    PX = PARADOX
    sl = PX["slope"]
    lines.append("\n## Table 16. §3.13 paradox stress-test — slope(s), eQTL source, hypothesis tests (v1.4.0 raw precision) [자체분석·DB확인]\n")
    a1 = sl["rs113569986_INTERVAL_whole_blood"]
    a2 = sl["rs7155490_E486K_INTERVAL_whole_blood"]
    g = sl["GTEx_v10_whole_blood_slope_rs113569986"]
    lines.append(md_table(
        ["eQTL variant (source)", "eQTL β (SE)", "6-BT β CLSA (SE)", "slope (SE)", "95% CI"],
        [["rs113569986 A (INTERVAL whole blood)", f"{a1['eQTL_beta']} ({a1['eQTL_se']})", f"{a1['gwas_beta_CLSA']} ({a1['gwas_se_CLSA']})",
          f"{a1['slope']} ({a1['se']})", f"{a1['ci95_delta'][0]}–{a1['ci95_delta'][1]} (bootstrap {a1['ci95_bootstrap_20000'][0]}–{a1['ci95_bootstrap_20000'][1]})"],
         ["rs7155490 T / E486K (INTERVAL whole blood)", f"{a2['eQTL_beta']} ({a2['eQTL_se']})", f"{a2['gwas_beta_CLSA']} ({a2['gwas_se_CLSA']})",
          f"{a2['slope']} ({a2['se']})", f"{a2['ci95_delta'][0]}–{a2['ci95_delta'][1]}"],
         ["rs113569986 A (GTEx v10 whole blood)", f"{g['eQTL_beta']} ({g['eQTL_se']})", f"{a1['gwas_beta_CLSA']} ({a1['gwas_se_CLSA']})",
          f"{g['slope_of_6BT_on_expression']} ({g['slope_se']})", "—"]]))
    bt = sl["between_two_eQTL_variants"]; rf = sl["random_effects_DerSimonian_Laird"]; iv = sl["INTERVAL_vs_GTEx_whole_blood_same_variant"]
    lines.append(f"\nBetween the two INTERVAL eQTL variants: slope diff {bt['diff']}, z={bt['z']}, p={bt['p']:.2e}; "
                 f"fixed-effect IVW {sl['fixed_effect_IVW']['pooled']} ({sl['fixed_effect_IVW']['se']}), Q={sl['fixed_effect_IVW']['Q']}, "
                 f"I²={rf['I2']*100:.1f}%, DerSimonian–Laird random-effects {rf['mu']} ± {rf['se']} (τ={rf['tau']}). "
                 f"Same variant rs113569986: INTERVAL −0.6446 vs GTEx v10 whole blood −0.1840 → {iv['ratio_INTERVAL_over_GTEx']}× smaller, "
                 f"z={iv['z']}, p={iv['p']:.2e}.\n")
    im = PX["prediction_tests"]
    lines.append(md_table(
        ["test (A180G observed −0.9015)", "prediction (SE)", "obs/pred", "z", "p", "verdict"],
        [["original: β_exp −1.0 SD × slope 0.377 (INTERVAL)", f"{im['original_assumption_beta_exp_minus1SD_slope_INTERVAL']['pred']} ({im['original_assumption_beta_exp_minus1SD_slope_INTERVAL']['pred_se']})",
          str(im['original_assumption_beta_exp_minus1SD_slope_INTERVAL']['obs_over_pred']), str(im['original_assumption_beta_exp_minus1SD_slope_INTERVAL']['z']),
          f"{im['original_assumption_beta_exp_minus1SD_slope_INTERVAL']['p']:.2e}", "excess (under this assumption only)"],
         ["β_exp −1.0 SD × GTEx v10 whole-blood slope 1.319", f"{im['same_assumption_with_GTEx_v10_whole_blood_slope_A180G']['pred']} ({im['same_assumption_with_GTEx_v10_whole_blood_slope_A180G']['pred_se']})",
          str(im['same_assumption_with_GTEx_v10_whole_blood_slope_A180G']['obs_over_pred']), str(im['same_assumption_with_GTEx_v10_whole_blood_slope_A180G']['z']),
          f"{im['same_assumption_with_GTEx_v10_whole_blood_slope_A180G']['p']:.2f}", "no excess"],
         ["random-effects slope × whole-blood d50 0.95", f"{im['random_effects_slope_x_whole_blood_d50_A180G']['pred']} ({im['random_effects_slope_x_whole_blood_d50_A180G']['pred_se']})",
          str(im['random_effects_slope_x_whole_blood_d50_A180G']['obs_over_pred']), str(im['random_effects_slope_x_whole_blood_d50_A180G']['z']),
          f"{im['random_effects_slope_x_whole_blood_d50_A180G']['p']:.2f}", "no excess"],
         ["tissue-specific d50 scales (8 tissues)", "−0.71 to −1.61 SD", "0.56–1.26", "|z| ≤ 1.21", "≥ 0.23", "no excess"]]))
    lines.append("\n→ The 3.7× excess survives only under the original INTERVAL whole-blood anchor (β_exp = −1 SD, slope 0.377). "
                 "T186P under the same original assumption: 2.41×, z=−2.78, p=0.0055; D564G 1.11× (p=0.54); E486K 0.79× (p=0.14).\n")

    lines.append("\n## Table 17. Tissue eQTL × d50 — full-loss-of-function prediction vs observed A180G [DB확인·자체분석]\n")
    rows17 = []
    for k, v in PX["tissue_models"].items():
        rows17.append([k, f"{v['eqtl_beta']} ({v['eqtl_se']})", f"{v['slope']} ({v['slope_se']})",
                       f"{v['d50_SD']} ({v['d50_boot_sd']})", f"{v['full_LoF_prediction_obs_A180G']} ({v['prediction_se']})",
                       v['obs_over_pred'], v['z'], f"{v['p']:.2f}" if v['p'] is not None else "—"])
    lines.append(md_table(["tissue (GTEx v10)", "eQTL β rs113569986 (SE)", "slope_T (SE)", "d50 SD (boot SD)", "prediction −s·d50 (SE)", "obs/pred", "z", "p"], rows17))
    lines.append("\n→ d50 = SD size of a 50% median TPM reduction (GTEx v10 empirical inverse-normal). obs/pred 0.56–1.26, "
                 "all |z| ≤ 1.21 (p ≥ 0.23) except the INTERVAL whole-blood row (2.52×, z=−8.01). "
                 "θ/d50 (A180G) = 252% INTERVAL WB, 72% GTEx WB, 56–127% tissue scales.\n")

    lines.append("\n## Table 18. Within-cohort relative ratios (SD unit cancels) [자체분석]\n")
    rows18 = []
    for var in ("A180G", "T186P", "D564G", "E486K"):
        b = PX["within_cohort_ratios"][var]
        rows18.append([var] + [f"{b['cohorts'][c]['ratio']} ± {b['cohorts'][c]['se']}" if c in b["cohorts"] else "—"
                               for c in ("CLSA", "GCKD_plasma", "GCKD_urine5BT", "Yang_EUR")]
                      + [f"{b['pooled_ratio']} ({b['ci95'][0]}–{b['ci95'][1]})", f"Q={b['Q']}, p={b['p_heterogeneity']}" if b['p_heterogeneity'] is not None else "—"])
    lines.append(md_table(["variant", "CLSA", "GCKD plasma", "GCKD urine 5-BT", "Yang EUR", "pooled (95% CI)", "heterogeneity"], rows18))
    lines.append("\n→ A180G/rs113569986 = 3.72 (3.04–4.54), replicated across CLSA + GCKD plasma + Yang EUR (Q=1.25, df 2, p=0.534; raw precision); "
                 "within-cohort SE omits the numerator–denominator covariance; T186P 3.74 (2.34–5.96) is CLSA-only — the full A180G·T186P·D564G ranking is not multi-cohort replicated; "
                 "D564G 1.90 (1.49–2.42); E486K 1.29 (1.04–1.59). Absolute β are 5–10× heterogeneous "
                 "across cohorts (A180G Q=659, I²=99.4%; T186P Q=0.7, p=0.40). v1.4.0 note: eQTL scale is unidentifiable from these data "
                 "(INTERVAL −0.6446 vs GTEx v10 whole blood −0.1840, 3.5×, z=9.56 — unresolved data-quality question).\n")

    lines.append("\n## Table 19. 1000 Genomes phased LD and A180G–T186P independence [DB확인·자체분석]\n")
    rows19 = []
    for pop in ("EUR", "ALL"):
        for p in ("A180G_T186P", "A180G_E486K", "rs113569986_E486K", "GTExWBtop_rs117748435_E486K"):
            e = PX["ld_phased_1000g"][pop][p]
            rows19.append([pop, p, e["n_haps"], e["r"], e["r2"], e["Dprime"], "/".join(str(x) for x in e["haps_11_10_01_00"])])
    lines.append(md_table(["pop", "pair", "n hap", "r", "r²", "D′", "hap [11,10,01,00]"], rows19))
    cz = PX["ld_phased_1000g"]["notes"]["conditional_z_EUR"]
    lines.append(f"\n→ A180G–T186P: EUR r²=0.00010; 0 co-occurring haplotypes in 5,180; conditional z (T186P | A180G) = {cz['z_T186P_given_A180G']} "
                 f"(p={cz['p_T186P_given_A180G']:.1e}), conditional β unchanged −0.907; reverse z = {cz['z_A180G_given_T186P']}. "
                 "D′=−1 is a rarity artefact.\n")

    lines.append("\n## Table 20. Trx2 vs Trx5 domain asymmetry (20 AF3 models; WT 5-model BSA; Deep MSA n=9,560) [자체분석]\n")
    da = PX["domain_asymmetry_Trx2_vs_Trx5"]["domain_summary"]
    rows20 = []
    for d in ("Trx1", "Trx2", "Trx3", "linker1", "Trx4", "linker2", "Trx5", "Cterm"):
        e = da[d]
        rows20.append([d, e["deep_msa_mean_conservation_pct"], e["ERFAD_interface_models_of_20"],
                       f"{e['ERFAD_interface_residues_mean']} ± {e['sd']}",
                       f"{e['ERFAD_interface_BSA_ERp90_side_A2']['mean']} ± {e['ERFAD_interface_BSA_ERp90_side_A2']['sd']}",
                       e["WT_within_run_CA_RMSD_A"]["mean"], e["mean_SASA_per_res_A2"], e["hydrophobic_SASA_frac"],
                       e["charged_SASA_frac"], e["plddt_CA_mean_20models"]])
    lines.append(md_table(["domain", "MSA cons %", "ERFAD iface models /20", "iface res", "ERFAD BSA (Å²)", "WT RMSD (Å)", "SASA/res (Å²)", "hydrophobic frac", "charged frac", "pLDDT"], rows20))
    kb = PX["domain_asymmetry_Trx2_vs_Trx5"]["key_facts"]
    lines.append("\n→ Trx1–Trx2 20/20 (1,334 ± 13 Å²); Trx2–Trx3 20/20 (1,053 ± 25 Å²); Trx1–Trx3 0/20 in these static, single-seed models → Trx2 contacts both Trx1 and Trx3. "
                 "v1.4.0: ± = within-seed diffusion jitter (single seed 1356536054), not inter-seed SE; intra-block PAE Trx1→Trx3 15.2 / Trx3→Trx1 13.8 Å; "
                 "PAE-to-ERFAD Trx1 29.5 / Trx2 28.8 Å (low confidence) → the 0/20 absence is model placement uncertainty, not biological proof. "
                 "Trx5: linker2–Trx5 2,789 ± 28 Å², Trx4–Trx5 547 ± 9, Cterm–Trx5 1,239 ± 13, no core contact. "
                 f"Conservation 52.5% vs 35.7%; disulfide C189–C199 vs none; WT RMSD 0.213 vs 0.416 Å; {kb['N_glycosylation']}.\n")

    lines.append("\n## Table 21. Hypothesis re-adjudication H1–H4 (v1.4.0) [판정·추론]\n")
    hv = PX["hypothesis_verdicts"]
    lines.append(md_table(["id", "claim", "verdict", "support", "against"],
                          [[k, hv[k]["claim"], hv[k]["verdict"], hv[k]["support"], hv[k]["against"]] for k in ("H1", "H2", "H3", "H4")]))

(RES / "summary_tables.md").write_text("\n".join(lines) + f"\n\n*업데이트: {UPDATE_TS}*\n")
print("wrote", [p.name for p in sorted(RES.glob('*')) if p.is_file()])
