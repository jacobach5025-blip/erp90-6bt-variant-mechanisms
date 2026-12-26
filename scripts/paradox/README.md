# scripts/paradox — v1.3.0 §3.13 "3.7× paradox" stress-test & Trx2 bridge

These are the core analysis scripts of the v1.3.0 update (Paper 3, §3.13; source report
`research/erfad-6bt/paradox-trx2-vs-trx5-2026-12-26.md`, 2026-12-26 17:50 KST). They were run from the working
directory `research/erfad-6bt/paradox-trx2-vs-trx5/` (which holds the `data/` folder they read and write); that raw
working tree (API caches, 1000G VCF tabix index, GTEx sample-level TPM JSON) is **not** redistributed. The curated
outputs are shipped in `results/paradox_summary.json` and `results/paradox_*.csv`.

| File | What it does (inputs → outputs) |
|---|---|
| `fetch_gtex.py` | GTEx Portal API v2 `singleTissueEqtl` (v8, v10) for 5 variants → `data/gtex_singleTissueEqtl_5variants.json` |
| `fetch_gtex_gene.py` | GTEx v8/v10 gene-level significant eQTLs for TXNDC16 across 24 tissues → `data/gtex_gene_TXNDC16_by_tissue.json` |
| `fetch_eqtl_catalogue_gtex10.py` | eQTL Catalogue r8 QTS000015 (GTEx v10, ge) nominal values, 8 tissues (DuckDB httpfs) → `data/eqtl_gtex10_bytissue/*.csv` |
| `fetch_gtex_expression.py` | GTEx v10 TXNDC16 per-tissue TPM samples (17 tissues) and median expression → `data/gtex_v10_geneExpression_samples.json`, `data/gtex_v10_medianGeneExpression.json` |
| `fetch_1000g_phased.py` | 1000G 30× high-coverage phased VCF (chr14, remote tabix), 6 coordinates → `data/1000g_phased_haplotypes_6pos.npz` |
| `analyze_domains.py` | 20 AF3 models (WT 5 + A180G 5 + D564G 5 + T186P 5): per-domain ERFAD contact, disulfide, inter-domain contacts → `data/domain_structure.json` |
| `analyze_bsa.py` | WT 5-model SASA-based ERFAD interface BSA and domain-pair BSA → `data/domain_bsa_wt5.json` |
| `analyze_seq_domains.py` | domain-wise sequons, Deep-MSA conservation, hydrophobic/charged SASA, WT within-run Cα RMSD → `data/domain_seq_msa_rmsd.json` |
| `compute_stats.py` | slope + bootstrap CI, tissue d50, tissue-specific full-LoF predictions, cohort consistency, within-cohort ratios → `data/stats_results.json` |
| `compute_stats2.py` | sign-corrected prediction z, pooled ratios, GTEx-vs-INTERVAL eQTL comparison, 1000G phased LD/haplotypes, conditional z → `data/stats_results_added.json` |
| `make_figure.py` | 4-panel summary figure → `research/erfad-6bt/paradox-trx2-vs-trx5.png` (= `figures/fig5_paradox_falsification.png`) |
| `build_paradox_summary.py` | (run from the package root) curates the intermediate JSONs into `results/paradox_summary.json` + `results/paradox_*.csv` |

**Rebuild the curated outputs only (no network, source data tree required):**

```bash
python3 scripts/paradox/build_paradox_summary.py --data-dir /path/to/research/erfad-6bt/paradox-trx2-vs-trx5/data
```

`analyze_domains.py` / `make_figure.py` contain absolute paths of the source working tree
(`/workspace/research/erfad-6bt/...`) and are shipped unchanged from the source report; adjust the paths if you
rerun them elsewhere. External endpoints are listed in `README.md` and `NOTICE.md`.
