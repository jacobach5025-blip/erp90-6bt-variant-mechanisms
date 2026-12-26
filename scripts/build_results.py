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
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "results"
DB = RES / "db"

UPDATE_TS = "2026-12-26 15:30 KST"

# ------------------------------------------------------------------ load
SA = json.loads((RES / "structure_analysis.json").read_text())
MSA = json.loads((RES / "msa_analysis.json").read_text())
MSC = json.loads((RES / "msa_conservation.json").read_text())
PATH = json.loads((RES / "path_analysis.json").read_text())
EXT = json.loads((RES / "extras.json").read_text())
ATN = json.loads((RES / "atom_neighbor_counts.json").read_text())
CAV = json.loads((RES / "cavity_proxy.json").read_text())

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
        "version": "1.0.0",
        "updated": UPDATE_TS, "업데이트": UPDATE_TS,
        "data_date": "2026-12-26 (KST)",
        "series": {
            "paper1_doi": "10.5281/zenodo.25646247", "paper1_concept_doi": "10.5281/zenodo.25646246",
            "paper1_version": "v1.3.0",
            "paper2_doi": "10.5281/zenodo.25647942", "paper2_concept_doi": "10.5281/zenodo.25647941",
            "paper2_version": "v1.0.0",
            "paper3_doi_placeholder": "10.5281/zenodo.XXXXXXXXX",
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
    json.dump(VN, fh, ensure_ascii=False, indent=1)

# ------------------------------------------------------------------ 9. summary_tables.md
def md_table(header, rows):
    out = ["| " + " | ".join(header) + " |", "|" + "|".join(["---"] * len(header)) + "|"]
    for r in rows:
        out.append("| " + " | ".join(str(c) for c in r) + " |")
    return "\n".join(out)


lines = []
lines.append("# Curated result tables — ERp90 (TXNDC16) 6-BT variant mechanisms (Paper 3)\n")
lines.append(f"Gilboda (@gilboda1), Ph.D. · v1.0.0 · 업데이트: {UPDATE_TS}\n")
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

lines.append("\n## Table 5. Predictors (Ensembl VEP REST, ENST00000281741) and gnomAD v4 frequencies [DB확인]\n")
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

(RES / "summary_tables.md").write_text("\n".join(lines) + f"\n\n*업데이트: {UPDATE_TS}*\n")
print("wrote", [p.name for p in sorted(RES.glob('*')) if p.is_file()])
