#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Curate the v1.3.0 §3.13 "3.7x paradox stress-test & Trx2 bridge" numbers.

Reads the intermediate JSON files produced by the paradox analysis scripts
(scripts/paradox/compute_stats.py, compute_stats2.py, analyze_domains.py,
analyze_bsa.py, analyze_seq_domains.py) and writes:

  results/paradox_summary.json     — all key §3.13 values in one file
  results/paradox_tissue_models.csv    — tissue eQTL x d50 full-LoF predictions
  results/paradox_ratios.csv           — within-cohort relative ratios
  results/paradox_ld_phased.csv        — 1000G phased LD / haplotype pairs
  results/paradox_slopes.csv           — slope(s) and eQTL-source comparison

Inputs (source working tree, not redistributed; see README §Reproducing):
  research/erfad-6bt/paradox-trx2-vs-trx5/data/stats_results.json
  research/erfad-6bt/paradox-trx2-vs-trx5/data/stats_results_added.json
  research/erfad-6bt/paradox-trx2-vs-trx5/data/domain_summary.json
  research/erfad-6bt/paradox-trx2-vs-trx5/data/domain_seq_msa_rmsd.json

Run:  python3 scripts/paradox/build_paradox_summary.py [--data-dir DIR]
No third-party packages are required.
"""
from __future__ import annotations

import argparse
import csv
import json
import os
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
RES = ROOT / "results"

UPDATE_TS = os.environ.get("ERP90_UPDATE_TS") or "2026-12-30 21:05 KST"
VERSION = "1.4.0"

DEFAULT_DATA_DIRS = [
    ROOT.parent.parent / "research" / "erfad-6bt" / "paradox-trx2-vs-trx5" / "data",
    ROOT.parent / "research" / "erfad-6bt" / "paradox-trx2-vs-trx5" / "data",
    Path("research/erfad-6bt/paradox-trx2-vs-trx5/data"),
]


def load_data_dir(arg):
    cands = [Path(arg)] if arg else [p for p in DEFAULT_DATA_DIRS if p.exists()]
    for c in cands:
        if (c / "stats_results.json").exists():
            return c
    raise SystemExit("data dir not found; pass --data-dir pointing at research/erfad-6bt/paradox-trx2-vs-trx5/data")


def r(x, n=3):
    if x is None:
        return None
    return round(float(x), n)


ap = argparse.ArgumentParser()
ap.add_argument("--data-dir", default=None)
args = ap.parse_args()
DD = load_data_dir(args.data_dir)

A = json.loads((DD / "stats_results.json").read_text())
B = json.loads((DD / "stats_results_added.json").read_text())
DS = json.loads((DD / "domain_summary.json").read_text())
DM = json.loads((DD / "domain_seq_msa_rmsd.json").read_text())

# ------------------------------------------------------------------ slope block
sl = A["slope"]
slope_block = {
    "rs113569986_INTERVAL_whole_blood": {
        "eQTL_beta": -0.644585, "eQTL_se": 0.0269012, "gwas_beta_CLSA": -0.242728, "gwas_se_CLSA": 0.0302926,
        "slope": r(sl["INTERVAL_WB_rs113569986"]["slope"], 4), "se": r(sl["INTERVAL_WB_rs113569986"]["se"], 4),
        "ci95_delta": [r(v, 4) for v in sl["INTERVAL_WB_rs113569986"]["ci95"]],
        "ci95_bootstrap_20000": [r(v, 4) for v in sl["INTERVAL_WB_rs113569986"]["boot95"]],
    },
    "rs7155490_E486K_INTERVAL_whole_blood": {
        "eQTL_beta": -0.309618, "eQTL_se": 0.0196525, "gwas_beta_CLSA": -0.297, "gwas_se_CLSA": 0.021,
        "slope": r(sl["INTERVAL_WB_E486K_rs7155490"]["slope"], 4), "se": r(sl["INTERVAL_WB_E486K_rs7155490"]["se"], 4),
        "ci95_delta": [r(v, 4) for v in sl["INTERVAL_WB_E486K_rs7155490"]["ci95"]],
    },
    "between_two_eQTL_variants": {
        "diff": r(sl["heterogeneity_two_eQTL"]["diff"], 4), "z": r(sl["heterogeneity_two_eQTL"]["z"], 3),
        "p": sl["heterogeneity_two_eQTL"]["p"],
    },
    "fixed_effect_IVW": {"pooled": r(sl["fixed_IVW"]["pooled"], 4), "se": r(sl["fixed_IVW"]["se"], 4),
                          "Q": r(sl["fixed_IVW"]["Q"], 2), "Q_p": sl["fixed_IVW"]["Q_p"]},
    "random_effects_DerSimonian_Laird": {"mu": r(sl["random_effects_DL"]["mu"], 4), "se": r(sl["random_effects_DL"]["se"], 4),
                                         "tau": r(sl["random_effects_DL"]["tau"], 4), "tau2": r(sl["random_effects_DL"]["tau2"], 5),
                                         "I2": r(sl["random_effects_DL"]["I2"], 4)},
    "GTEx_v10_whole_blood_slope_rs113569986": {
        "eQTL_beta": -0.184025, "eQTL_se": 0.0399751, "eQTL_p": 4.88815e-06,
        "gtex_api_NES": -0.1994973123073578, "gtex_api_p": 3.835610129526643e-08, "n": 800,
        "slope_of_6BT_on_expression": r(A["tissue_models"]["Whole_Blood"]["slope"], 4),
        "slope_se": r(A["tissue_models"]["Whole_Blood"]["slope_se"], 4),
    },
    "INTERVAL_vs_GTEx_whole_blood_same_variant": {
        "INTERVAL_beta": -0.644585, "GTEx_v10_beta": -0.184025,
        "ratio_INTERVAL_over_GTEx": r(0.644585 / 0.184025, 2),
        "diff": B["eqtl_tissue_comparison"]["INTERVAL_vs_GTExWB"]["diff"],
        "z": B["eqtl_tissue_comparison"]["INTERVAL_vs_GTExWB"]["z"],
        "p": B["eqtl_tissue_comparison"]["INTERVAL_vs_GTExWB"]["p"],
    },
}

# ------------------------------------------------------------------ tissue models
tm = A["tissue_models"]
pt = B["prediction_tests_corrected"]["A180G"]
tissue_rows = []
tissue_block = {}
for k, v in tm.items():
    pr = pt["theta_d50"][k]
    tissue_block[k] = {
        "eqtl_beta": r(v["gtex_eqtl_beta"], 4), "eqtl_se": r(v["gtex_eqtl_se"], 4),
        "eqtl_p": v.get("gtex_eqtl_p"), "gtex_nes_api": v.get("gtex_nes_api"),
        "slope": r(v["slope"], 4), "slope_se": r(v["slope_se"], 4),
        "d50_SD": v["d50"]["d50_SD"], "d50_boot_sd": v["d50"]["d50_SD_boot_sd"],
        "d50_ci95": v["d50"]["d50_SD_boot95"], "n_samples": v["d50"]["n"], "median_TPM": v["d50"]["median_TPM"],
        "sd_log2TPM": v["d50"]["sd_log2TPM"],
        "full_LoF_prediction_obs_A180G": pr["pred"], "prediction_se": pr["pred_se"],
        "obs_over_pred": pr["obs_over_pred"], "z": pr["z"], "p": pr["p"],
    }
    tissue_rows.append([k, v["gtex_eqtl_beta"], v["gtex_eqtl_se"], v.get("gtex_eqtl_p"), v["d50"]["n"], v["d50"]["median_TPM"],
                        v["d50"]["sd_log2TPM"], v["d50"]["d50_SD"], v["d50"]["d50_SD_boot_sd"],
                        v["slope"], v["slope_se"], pr["pred"], pr["pred_se"], pr["obs_over_pred"], pr["z"], pr["p"]])

with open(RES / "paradox_tissue_models.csv", "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["tissue", "eqtl_beta_rs113569986", "eqtl_se", "eqtl_p", "n_samples", "median_TPM", "sd_log2TPM",
                "d50_SD", "d50_boot_sd", "slope_T", "slope_T_se", "pred_fullLoF_SD", "pred_se",
                "obs_over_pred_A180G", "z", "p"])
    w.writerows(tissue_rows)

re_wb = pt["random_effects_slope_x_d50_WB"]
theta = pt["implied_theta_SD"]
implications = {
    "original_assumption_beta_exp_minus1SD_slope_INTERVAL": B["prediction_tests_corrected"]["A180G"]["assume_beta_exp_1.0SD_slope_INTERVAL"],
    "original_assumption_T186P": B["prediction_tests_corrected"]["T186P"]["assume_beta_exp_1.0SD_slope_INTERVAL"],
    "original_assumption_D564G": B["prediction_tests_corrected"]["D564G"]["assume_beta_exp_1.0SD_slope_INTERVAL"],
    "original_assumption_E486K": B["prediction_tests_corrected"]["E486K"]["assume_beta_exp_1.0SD_slope_INTERVAL"],
    "same_assumption_with_GTEx_v10_whole_blood_slope_A180G": B["prediction_tests_corrected"]["A180G"]["assume_beta_exp_1.0SD_slope_GTExWB"],
    "same_assumption_with_GTEx_v10_whole_blood_slope_T186P": B["prediction_tests_corrected"]["T186P"]["assume_beta_exp_1.0SD_slope_GTExWB"],
    "random_effects_slope_x_whole_blood_d50_A180G": re_wb,
    "random_effects_slope_x_whole_blood_d50_T186P": B["prediction_tests_corrected"]["T186P"]["random_effects_slope_x_d50_WB"],
    "implied_theta_SD_A180G": theta,
    "theta_over_d50_pct_A180G": {"INTERVAL_whole_blood": 252, "GTEx_whole_blood": 72, "liver": 56, "kidney_cortex": 106,
                                   "small_intestine": 85, "pancreas": 127, "colon": 105, "stomach": 79, "testis": 118},
    "range_obs_over_pred_tissue_scales_A180G": [0.56, 1.26],
    "max_abs_z_tissue_scales_A180G": 1.21,
    "min_p_tissue_scales_A180G": 0.226,
}

# ------------------------------------------------------------------ ratios (same-cohort, SD cancels)
rp = B["ratio_pooled"]
wr = A["within_cohort_ratio_vs_eQTL"]
ratio_block = {}
ratio_rows = []
for var in ("A180G", "T186P", "D564G", "E486K"):
    ratio_block[var] = {
        "cohorts": {c: {"ratio": r(v["ratio"], 2), "se": r(v["se"], 2)} for c, v in wr[var].items()},
        "pooled_ratio": rp[var]["pooled_ratio"], "ci95": rp[var]["ci95"], "cohorts_used": rp[var]["cohorts_used"],
        "Q": rp[var]["Q"], "df": rp[var]["df"], "p_heterogeneity": rp[var]["p"],
    }
    for c, v in wr[var].items():
        ratio_rows.append([var, c, v["ratio"], v["se"]])
with open(RES / "paradox_ratios.csv", "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["variant", "cohort", "ratio_vs_rs113569986", "se"])
    w.writerows(ratio_rows)

cc = A["cohort_consistency"]
cohort_block = {k: {"n_cohorts": cc[k]["n_cohorts"], "Q": cc[k]["Q"], "df": cc[k]["df"], "p": cc[k]["p"], "I2": cc[k]["I2"],
                    "cohorts": cc[k]["cohorts"]} for k in ("A180G", "D564G", "T186P", "E486K", "eQTL")}

# ------------------------------------------------------------------ LD / conditional
ld = B["ld_phased_1000g"]
cond = B["conditional_z"]
key_pairs = ["A180G_T186P", "A180G_D564G", "A180G_rs113569986", "T186P_D564G", "T186P_rs113569986",
             "D564G_rs113569986", "A180G_E486K", "rs113569986_E486K", "GTExWBtop_rs117748435_E486K"]
ld_block = {}
ld_rows = []
for pop in ("EUR", "ALL"):
    ld_block[pop] = {}
    for p in key_pairs:
        e = ld[pop][p]
        ld_block[pop][p] = {"n_haps": e["n_haps"], "f_a": e["f_a"], "f_b": e["f_b"], "r": e["r"], "r2": e["r2"],
                            "Dprime": e["Dprime"], "haps_11_10_01_00": e["haps_11_10_01_00"]}
        ld_rows.append([pop, p, e["n_haps"], e["f_a"], e["f_b"], e["r"], e["r2"], e["Dprime"]] + e["haps_11_10_01_00"])
with open(RES / "paradox_ld_phased.csv", "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["population", "pair", "n_haps", "f_a", "f_b", "r", "r2", "Dprime", "hap_11", "hap_10", "hap_01", "hap_00"])
    w.writerows(ld_rows)

ld_block["notes"] = {
    "A180G_T186P": "no co-occurring haplotype in 5,180 haplotypes (A180G 75, T186P 5); expected 0.07 under independence; P(0)=0.93; D'=-1 is a rarity artefact",
    "conditional_z_EUR": {"r_used": cond["EUR"]["r"], "z_T186P_given_A180G": cond["EUR"]["z_T_given_A"],
                           "p_T186P_given_A180G": cond["EUR"]["p_T_given_A"], "z_A180G_given_T186P": cond["EUR"]["z_A_given_T"],
                           "conditional_beta_T186P_unchanged": -0.907, "z_uncond_T186P": cond["EUR"]["z_uncond_T"],
                           "z_uncond_A180G": cond["EUR"]["z_uncond_A"]},
    "conditional_z_ALL": {"r_used": cond["ALL"]["r"], "z_T186P_given_A180G": cond["ALL"]["z_T_given_A"],
                           "p_T186P_given_A180G": cond["ALL"]["p_T_given_A"]},
}

# eQTL tissue comparison (rs113569986 vs INTERVAL -0.645)
etc = B["eqtl_tissue_comparison"]
eqtl_tissue_block = {k: {"beta": etc[k]["beta"], "se": etc[k]["se"], "diff_vs_INTERVAL": etc[k]["diff_vs_INTERVAL"],
                         "z_vs_INTERVAL": etc[k]["z_vs_INTERVAL"], "p_vs_INTERVAL": etc[k]["p_vs_INTERVAL"]}
                     for k in ("Whole_Blood", "Liver", "Kidney_Cortex", "Small_Intestine_Terminal_Ileum", "Pancreas",
                               "Colon_Transverse", "Stomach", "Testis")}
gtex_notes = {
    "rs113569986_significant_tissues_GTEx_v10": 45, "sign_flips": 0,
    "whole_blood_NES": -0.199, "whole_blood_is_smallest": True,
    "solid_tissue_2_to_3x_larger": True,
    "gtex_v10_significant_eQTL_count_TXNDC16": {"whole_blood": 147, "small_intestine": 111, "pancreas": 243,
                                                  "colon_sigmoid": 163, "colon_transverse": 353, "stomach": 193,
                                                  "testis": 323, "artery_tibial": 435, "liver": 0, "kidney_cortex": 0,
                                                  "kidney_medulla": 0},
    "whole_blood_top_variant": {"rsid": "rs117748435", "NES": -0.221, "p": 1.9e-9, "E486K_proxy_Dprime": 1.0, "E486K_r": 0.58, "E486K_r2": 0.34},
    "v8_same_pattern": {"whole_blood_NES": -0.202, "whole_blood_p": 1.5e-6, "small_intestine": -0.562, "pancreas": -0.419,
                         "colon": -0.453, "testis": -0.826, "liver_kidney_significant": 0},
    "A180G_tissue_eQTL": {"artery_tibial_NES": 0.292, "artery_tibial_p": 1.6e-5, "small_intestine_beta": 0.319,
                           "small_intestine_p": 0.037, "testis_beta": 0.326, "testis_p": 0.012,
                           "note": "small opposite-sign (+) signal; feedback hypothesis [inference]"},
}

# ------------------------------------------------------------------ Trx2 vs Trx5 asymmetry
ds_if = DS["domain_iface_summary_20models"]
bsa = DS["bsa_wt5"]
domains = ["Trx1", "Trx2", "Trx3", "linker1", "Trx4", "linker2", "Trx5", "Cterm"]
dom_block = {}
for d in domains:
    t_int = bsa.get("inter_Trx1|Trx2") if d == "Trx1" else bsa.get("inter_Trx2|Trx3") if d == "Trx2" else None
    dom_block[d] = {
        "n_res": DM["dom_surf"][d]["n_res"],
        "deep_msa_mean_conservation_pct": DM["msa_domain"][d]["mean_cons_all"],
        "deep_msa_median_conservation_pct": DM["msa_domain"][d]["median_cons"],
        "deep_msa_mean_gap_pct": DM["msa_domain"][d]["mean_gap"],
        "n_positions_cons_ge80": DM["msa_domain"][d]["n_cons_ge80"],
        "plddt_CA_mean_20models": ds_if[d]["plddt_mean"],
        "WT_within_run_CA_RMSD_A": {"mean": DM["within_run_ca_rmsd"][d]["mean"], "sd": DM["within_run_ca_rmsd"][d]["sd"],
                                     "min": DM["within_run_ca_rmsd"][d]["min"], "max": DM["within_run_ca_rmsd"][d]["max"]},
        "ERFAD_interface_models_of_20": ds_if[d]["iface_models_ge1"],
        "ERFAD_interface_residues_mean": ds_if[d]["iface_res_mean"], "sd": ds_if[d]["iface_res_sd"],
        "ERFAD_interface_BSA_ERp90_side_A2": {"mean": bsa["ERFAD_" + d]["mean"], "sd": bsa["ERFAD_" + d]["sd"],
                                               "vals": bsa["ERFAD_" + d]["vals"]},
        "mean_SASA_per_res_A2": DM["dom_surf"][d]["mean_SASA_per_res"],
        "total_SASA_A2": DM["dom_surf"][d]["total_SASA"],
        "hydrophobic_SASA_frac": DM["dom_surf"][d]["hydrophobic_SASA_frac"],
        "charged_SASA_frac": DM["dom_surf"][d]["charged_SASA_frac"],
        "n_gly_sequons": DM["dom_surf"][d]["n_gly_sequon"],
    }
pairwise_bsa = {k: {"mean": v["mean"], "sd": v["sd"], "n_models": v.get("n_models", 5)}
                for k, v in bsa.items() if k.startswith("inter_")}
domain_asymmetry = {
    "domain_summary": dom_block,
    "pairwise_interface_BSA_A2": pairwise_bsa,
    "key_facts": {
        "Trx1_Trx2_contact": "20/20 models, 1,334 ± 13 Å²",
        "Trx2_Trx3_contact": "20/20 models, 1,053 ± 25 Å²",
        "Trx1_Trx3_direct_contact": "0/20 models",
        "Trx2_is_sole_Trx1_Trx3_bridge_in_static_models": True,
        "seed_note": "20 AF3 models = 4 conditions x 5 diffusion samples of one seed (1356536054); ± = within-seed diffusion jitter, not inter-seed SE",
        "Trx5_terminal": "linker2–Trx5 2,789 ± 28 Å² (largest pair), Trx4–Trx5 547 ± 9, Cterm–Trx5 1,239 ± 13, no contact with Trx1–3 core",
        "Trx2_ERFAD_interface": "15/20 models, 4.85 ± 3.87 residues, ERp90-side BSA 183 ± 165 Å² (WT 5: one 0, one 16.7)",
        "Trx5_ERFAD_interface": "20/20 models, 23.1 ± 0.85 residues, ERp90-side BSA 799 ± 15 Å²",
        "conservation": "Trx2 52.5% vs Trx5 35.7% (gap 93.8% vs 88.2%); >=80% positions 22 vs 12; median 52.0 vs 31.5",
        "disulfide": "Trx2 C189–C199 2.03–2.10 Å (conserved 97.3/97.8%); Trx5 none (C637 lone, 62.2%)",
        "flexibility": "WT within-run CA RMSD Trx2 0.213 vs Trx5 0.416 Å; pLDDT 85.2 vs 87.6",
        "surface": "Trx2 most buried (46 Å²/residue; hydrophobic SASA 0.335 highest, charged 0.334 lowest); Trx5 total SASA 10,134 Å² (largest)",
        "N_glycosylation": "sequons only at N375, N433 (Trx4), N475 (linker2), N774 (Cterm); none in Trx2/Trx5; 0 sequons within 3 residues of variants 153/159/537",
    },
}

# ------------------------------------------------------------------ hypothesis verdicts (report §6.1)
hypothesis_verdicts = {
    "H1": {"claim": "Trx2 dominant-negative / co-ERAD degradation of ERFAD",
           "verdict": "possible but no longer necessary — evidence most weakened",
           "support": "only under the INTERVAL whole-blood scale (A180G 2.4–2.5×, z=-7.8/-2.8); static-model Trx2 domain asymmetry (Trx1–Trx3 0/20; single seed, within-seed jitter); ERFAD face (Trx4/Trx5/Cterm) intact; LoF-tolerant gene",
           "against": "excess disappears under GTEx whole blood (z=+1.25), tissue d50 (all |z|≤1.21) and random-effects slope (z=-0.96, p=0.34); A180G no AF3 motion; Trx2–ERFAD contact weak (BSA 183 Å²); no direct co-IP/ERAD evidence"},
    "H2": {"claim": "tissue/eQTL scale illusion — whole-blood INTERVAL anchor overstates expression loss",
           "verdict": "NOT established — the eQTL scale is unidentifiable from these data (INTERVAL vs GTEx v10 whole blood 3.5-fold, unresolved data-quality question)",
           "support": "GTEx v10 whole-blood eQTL 3.5× smaller (z=9.56) → slope 1.32 → prediction −1.32 > observed; d50 1.2–2.8 SD in solid tissues; obs/pred 0.56–1.26, all non-significant; slope heterogeneity I²=97%; absolute β heterogeneous across cohorts (I² 99%)",
           "against": "INTERVAL (−0.6446 ± 0.0269) vs GTEx v10 whole blood (−0.1840 ± 0.0400) differ 3.5-fold (z=9.56) — unresolved data-quality question; whichever scale is wrong decides the paradox; which tissue makes 6-BT unknown; liver/kidney eQTLs nominal only; d50 is an empirical-TPM approximation"},
    "H3": {"claim": "D564G partial loss of function (hypomorph)",
           "verdict": "partially supported (consistent with data) — direct activity needed",
           "support": "D564G β = 46% of A180G; ratio 1.90 vs 3.72 across cohorts; only large local AF3 structural fingerprint (pLDDT −3.92, 1.39 Å)",
           "against": "no residual-activity measurement; A180G/T186P θ/d50 0.56–1.27 indistinguishable from complete loss"},
    "H4": {"claim": "Trx2-specific chaperone/substrate binding or ER-escape defect (T186P surface + A180G buried)",
           "verdict": "unsupported (untestable)",
           "support": "T186 is a partly exposed turn, A180 buried; Trx2 hydrophobic surface patch (0.335); T186P φ/ψ fingerprint; Trx2 domain asymmetry (static model)",
           "against": "no known pocket/substrate/chaperone (NPB-29 docking failed ipTM 0.16); T186P conservation 17.4%, AlphaMissense 0.118; no N-glycosylation sequon; DKEL-independent"},
}

summary = {
    "_meta": {
        "title": "Paper 3 v1.4.0 §3.13 — '3.7× paradox' stress-test and Trx2 bridge: machine-readable key values",
        "author": "Gilboda (@gilboda1), Ph.D.",
        "version": VERSION,
        "updated": UPDATE_TS,
        "업데이트": UPDATE_TS,
        "source_report": "research/erfad-6bt/paradox-trx2-vs-trx5-2026-12-26.md (v1.0, 2026-12-26 17:50 KST)",
        "source_scripts": "research/erfad-6bt/paradox-trx2-vs-trx5/*.py (copied to scripts/paradox/)",
        "figure": "figures/fig5_paradox_falsification.png (4 panels, 300 dpi, 4,650×3,750 px)",
        "data": ["GTEx Portal API v2 (v8, v10) singleTissueEqtl / geneExpression / medianGeneExpression",
                 "eQTL Catalogue r8 QTS000015 (GTEx v10, ge) 8 tissues",
                 "1000 Genomes 30x high-coverage phased VCF chr14 (2,590 unrelated = 5,180 haplotypes; EUR 1,050)",
                 "CLSA (GCST90200201), GCKD plasma (GCST90264725), GCKD urine 5-BT (GCST90264678), Yang EUR (GCST90616200), METSIM PheWeb C100020414",
                 "20 same-seed (1356536054) AF3 models; WT 5-model SASA BSA; Deep MSA n=9,560"],
        "grades": {"DB확인": "public DB/API raw response", "자체분석": "direct calculation",
                   "추론": "interpretation", "미확인": "not verified"},
        "one_line_conclusion": "The 3.7× excess exists only under the INTERVAL whole-blood eQTL anchor and the whole-blood SD unit, and the eQTL scale itself is unidentifiable from these data (INTERVAL −0.6446 vs GTEx v10 whole blood −0.1840, 3.5×, z=9.56); what survives is scale-invariant — the within-cohort relative ratio (3.72, 95% CI 3.04–4.54; Q=1.25, df 2, p=0.534; raw precision; T186P 3.74 is CLSA-only), the complete A180G–T186P independence (r²=0.00010; 0/5,180 co-occurring haplotypes; conditional z=−5.12), and a static-model domain asymmetry (Trx1–Trx3 0/20 models; Trx2 contacts both; single seed 1356536054, ± = within-seed diffusion jitter).",
    },
    "slope": slope_block,
    "prediction_tests": implications,
    "tissue_models": tissue_block,
    "cohort_consistency_absolute_beta": cohort_block,
    "within_cohort_ratios": ratio_block,
    "ld_phased_1000g": ld_block,
    "eqtl_tissue_comparison_vs_INTERVAL": eqtl_tissue_block,
    "gtex_v10_notes": gtex_notes,
    "domain_asymmetry_Trx2_vs_Trx5": domain_asymmetry,
    "hypothesis_verdicts": hypothesis_verdicts,
    "what_survives": [
        "within-cohort relative ratio A180G/rs113569986 = 3.72 (95% CI 3.04–4.54; Q=1.25, df 2, p=0.534) replicated in CLSA, GCKD plasma and Yang EUR (raw precision; GCKD urine 5.01 ± 3.94, not pooled); T186P 3.74 is CLSA-only — full ranking not multi-cohort replicated; within-cohort SE omits the numerator–denominator covariance",
        "A180G vs T186P fully independent: EUR r²=0.00010; 0 co-occurring haplotypes of 5,180; conditional z=−5.12 (p≈3×10⁻⁷), conditional β unchanged −0.907",
        "Static-model domain asymmetry: Trx2 contacts Trx1 and Trx3 (Trx1–Trx2 1,334 ± 13 Å², Trx2–Trx3 1,053 ± 25 Å², Trx1–Trx3 0/20 models; single seed 1356536054, ± = within-seed diffusion jitter); intra-block PAE Trx1→Trx3 15.2 / Trx3→Trx1 13.8 Å; PAE-to-ERFAD Trx1 29.5 / Trx2 28.8 Å (low confidence) → model placement uncertainty, not biological proof; conservation 52.5% vs Trx5 35.7%; WT within-run RMSD 0.213 vs 0.416 Å; disulfide C189–C199 (vs none in Trx5)",
        "rs113569986 is negative in all 45 GTEx v10 significant tissues (no sign flip); E486K is the GTEx whole-blood eQTL haplotype (rs117748435, D′=1)",
    ],
    "limitations": [
        "eQTL scale is unidentifiable from these data: INTERVAL whole-blood eQTL (−0.6446) vs GTEx v10 whole blood (−0.1840), same variant, differ 3.5-fold, z=9.56 — cause not identified [미확인]; no absolute-scale prediction test can adjudicate H1 vs H2",
        "which tissue makes 6-BT is not established",
        "d50 is an empirical inverse-normal approximation on GTEx v10 TPM (not identical to covariate-adjusted eQTL residual SD); covariate adjustment would make d50 larger, so the null conclusion is conservative [추론]",
        "FOXRED2 (ERFAD) expression data returned 0 rows from the GTEx v10 API → co-expression not analysed [미확인]",
        "ultra-rare T186P LD power limited (5 haplotypes in 1000G; binomial 95% upper bound ≈52%) — independence rests on conditional GWAS (z=−5.12)",
        "E486K is a coding variant, so its slope (0.9599 ± 0.0907) is not a pure eQTL slope; absolute β values are 5–10× heterogeneous across cohorts (trait scaling)",
        "AF3 models are static (no ΔΔG); 20 models = 4 conditions × 5 diffusion samples of a single seed (1356536054) — every ± is within-seed diffusion jitter, not an inter-seed SE; global fold, interface, gate, FAD–NADPH geometry unchanged; local fingerprints only",
        "EAS validation impossible (D564G/T186P ~0% in gnomAD EAS)",
    ],
}

(RES / "paradox_summary.json").write_text(json.dumps(summary, ensure_ascii=False, indent=1))

with open(RES / "paradox_slopes.csv", "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["eQTL_variant", "eQTL_beta", "eQTL_se", "gwas_beta_CLSA", "gwas_se_CLSA", "slope", "se", "ci95_low", "ci95_high"])
    a1 = slope_block["rs113569986_INTERVAL_whole_blood"]
    w.writerow(["rs113569986 (INTERVAL whole blood)", a1["eQTL_beta"], a1["eQTL_se"], a1["gwas_beta_CLSA"], a1["gwas_se_CLSA"],
                a1["slope"], a1["se"], a1["ci95_delta"][0], a1["ci95_delta"][1]])
    a2 = slope_block["rs7155490_E486K_INTERVAL_whole_blood"]
    w.writerow(["rs7155490 E486K (INTERVAL whole blood)", a2["eQTL_beta"], a2["eQTL_se"], a2["gwas_beta_CLSA"], a2["gwas_se_CLSA"],
                a2["slope"], a2["se"], a2["ci95_delta"][0], a2["ci95_delta"][1]])
    g = slope_block["GTEx_v10_whole_blood_slope_rs113569986"]
    w.writerow(["rs113569986 (GTEx v10 whole blood)", g["eQTL_beta"], g["eQTL_se"], a1["gwas_beta_CLSA"], a1["gwas_se_CLSA"],
                g["slope_of_6BT_on_expression"], g["slope_se"], "", ""])

print("wrote", ["paradox_summary.json", "paradox_tissue_models.csv", "paradox_ratios.csv",
                 "paradox_ld_phased.csv", "paradox_slopes.csv"])
