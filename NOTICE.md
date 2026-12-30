# NOTICE — attribution, source-data terms and licence scope

**Version 1.4.0 · 업데이트: 2026-12-30 22:35 KST**

> **v1.4.0 (업데이트: 2026-12-30 22:35 KST) — errata / reframing (light).** eQTL scale unidentifiable (H2 not established); scale-invariant within-cohort ratio 3.72 (95 % CI 3.04–4.54; Q = 1.25, p = 0.534; raw precision; T186P 3.74 CLSA-only); single seed 1356536054 (± = within-seed diffusion jitter, not inter-seed SE); Trx1–Trx3 0/20 softened (PAE-to-ERFAD Trx1 29.5 / Trx2 28.8 Å, low confidence); §3.13 regenerated from raw-precision inputs. No change to DOIs (v1.3.0 Version DOI 10.5281/zenodo.25652888; Concept DOI 10.5281/zenodo.25649770).

> **Metadata update (2026-12-26 19:10 KST):** the assigned **v1.3.0 Version DOI is `10.5281/zenodo.25652888`** (Concept DOI `10.5281/zenodo.25649770`); author ORCID `0009-0007-7658-6561` added to `CITATION.cff`/`README.md`/`MANUSCRIPT.md`. No scientific content changed.

> v1.3.0 (2026-12-26 18:25 KST) adds the **"3.7× paradox" stress test and the Trx2 bridge** — `MANUSCRIPT.md` §3.13 (Tables 17–21, Figure 5), §2.6 methods, `scripts/paradox/` (11 analysis scripts + `build_paradox_summary.py`), `results/paradox_summary.json`, `results/paradox_tissue_models.csv` / `paradox_ratios.csv` / `paradox_ld_phased.csv` / `paradox_slopes.csv`, `figures/fig5_paradox_falsification.png`; new public data sources GTEx Portal API v2 (v8/v10), eQTL Catalogue r8 (QTS000015, GTEx v10) and 1000 Genomes 30× phased VCF; records the assigned v1.2.0 Version DOI `10.5281/zenodo.25650617` and corrects the package-status wording to the live record.
>
> v1.2.0 (2026-12-26 17:30 KST) adds the complete same-seed (1356536054) AF3 trio — WT 5 + ERp90 p.Ala180Gly 5 + p.Asp564Gly 5 + p.Thr186Pro 5 (20 models) — `MANUSCRIPT.md` §3.12 (Tables 13–16, Figure 4), `scripts/analyze_af3_trio.py`, `results/af3_trio_*`, `figures/fig4_af3_trio_fingerprints.png`; official Paper 3 Concept DOI `10.5281/zenodo.25649770` (v1.0.0 Version DOI `10.5281/zenodo.25649771`) replaces the placeholder (AlphaFold Server output, same Terms of Use).
>
> v1.1.0 (2026-12-26 16:10 KST) added the same-seed (1356536054) AF3 ERp90 p.Ala180Gly run (models 0–4) compared with the WT models 0–4 — `MANUSCRIPT.md` §3.12, `scripts/analyze_af3_a180g.py`, `results/af3_a180g_*`.

## 1. Scope

This repository is the GitHub/Zenodo record of a **computational preprint package** (Paper 3 in the ERFAD–ERp90 /
6-BT series) dissecting the mechanism of four `TXNDC16` (ERp90) 6-bromotryptophan GWAS signals, prepared on
2026-12-26 (KST). **Live record:** v1.0.0 (Version DOI `10.5281/zenodo.25649771`), v1.2.0 (Version DOI
`10.5281/zenodo.25650617`, issued with Release v1.2.0) and v1.3.0 (Version DOI `10.5281/zenodo.25652888`,
issued with Release v1.3.0) are published on GitHub
(`jacobach5025-blip/erp90-6bt-variant-mechanisms`) and Zenodo; the Paper 3 **Concept DOI is
`10.5281/zenodo.25649770`**.

## 2. Licences

- **Code** (`scripts/`): MIT Licence — `LICENSE`.
- **Manuscript, derived results, tables, figures and AF3 input JSONs** (`MANUSCRIPT.md`, `MANUSCRIPT_KO.pdf`, `results/`,
  `figures/`, `af3_inputs/`): Creative Commons Attribution 4.0 International — `LICENSE-DATA`.
- **AlphaFold Server output** (structures, PAE/pLDDT values, MSA-derived statistics): remains subject to the **AlphaFold
  Server Output Terms of Use** — `terms_of_use.md` and <https://alphafoldserver.com/output-terms>. Our use is non-commercial
  academic research with open publication; no commercial use, no automated ligand-docking, no model training. Published or
  distributed output and derivatives are provided under and subject to those Terms; modifications (derived distances, SASA,
  conservation statistics) are ours and are described in `MANUSCRIPT.md`.
- **Compact DB slices** (`results/db/`): compiled from public sources listed below; users must also observe the original
  providers' terms. No individual-level human data are redistributed.

## 3. Prior work and relation to the prior packages

This work builds on and extends:

- **Paper 1** — Gilboda (@gilboda1), **Ph.D.** *ERFAD–ERp90–FAD–NADPH holo complex at Claude Conjecture #292: AlphaFold 3
  structure, conservation and the ERO1A–TXNDC16 LD check.* Version 1.3.0, Zenodo, 2026.
  **doi:10.5281/zenodo.25646247** · Concept DOI: **10.5281/zenodo.25646246** · <https://doi.org/10.5281/zenodo.25646247> ·
  <https://github.com/jacobach5025-blip/erfad-6bt-holo-audit>. Source of the AF3 holo model and Deep MSA.
- **Paper 2** — Gilboda (@gilboda1), **Ph.D.** *Genetic Dissection of the 14q22.1 (TXNDC16–ERO1A) Locus for Human
  6-Bromotryptophan: Conditional Regression, eQTL Colocalization, and Trans-Ancestry Design.* Version 1.0.0, Zenodo, 2026.
  **doi:10.5281/zenodo.25647942** · Concept DOI: **10.5281/zenodo.25647941** · <https://doi.org/10.5281/zenodo.25647942> ·
  <https://github.com/jacobach5025-blip/ero1a-txndc16-6bt-finemapping>. Source of the four independent 6-BT signals.
- Lucas Farias Rodrigues. *Independent 3D structural, evolutionary, and secretome audit of human ERFAD (FOXRED2) and ERp90
  (TXNDC16) as a candidate tryptophan 6-brominase.* Zenodo, 23 Dec 2026. doi:10.5281/zenodo.25575661 ·
  <https://github.com/birnayt/erfad-structural-audit>.
- Anthropic. *Claude Conjectures — Conjecture #292.* Version 1, 17 Dec 2026. <https://conjectures.claude.com/genome-gazing/292>.

## 4. Public data sources and attribution

| Source | Query / use (2026-12-26 KST) | Link |
|---|---|---|
| Ensembl REST — VEP | `vep/human/id/{rsID}` with CADD, REVEL, AlphaMissense parameters (GRCh38, ENST00000281741) | https://rest.ensembl.org |
| Ensembl REST — Variation | `variation/human/{rsID}?pops=1` | https://rest.ensembl.org |
| Ensembl REST — Sequence | `sequence/id/ENST00000281741?type=cds` / `cdna` (codon verification) | https://rest.ensembl.org |
| gnomAD v4 GraphQL | `variant(variantId:…, dataset:gnomad_r4)`, `gene(...){gnomad_constraint{…}}` | https://gnomad.broadinstitute.org |
| UniProt KB | `Q9P2K2` (TXNDC16), `Q8IWF2` (FOXRED2) | https://www.uniprot.org |
| InterPro / Pfam API | domain entries for `Q9P2K2` | https://www.ebi.ac.uk/interpro |
| ClinVar E-utilities | esearch/esummary for the four rsIDs and `TXNDC16[gene]` | https://www.ncbi.nlm.nih.gov/clinvar |
| GTEx Portal API v2 | v8/v10 `singleTissueEqtl` for 5 variants; gene-level eQTLs for TXNDC16 (24 tissues); v10 `geneExpression` / `medianGeneExpression` | https://gtexportal.org/api/v2 |
| eQTL Catalogue r8 | QTS000015 (GTEx v10, ge) nominal values for 8 tissues (whole blood, liver, kidney cortex, small intestine, pancreas, colon, stomach, testis) | http://ftp.ebi.ac.uk/pub/databases/spot/eQTL/r8/ |
| 1000 Genomes 30× phased VCF | chr14 CCDG_14151… phased VCF (2,590 unrelated; 5,180 haplotypes) at 6 coordinates (LD/haplotype counts) | https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/ |
| Europe PMC REST | literature searches | https://europepmc.org |
| AlphaFold Server | holo-complex model and Deep MSA (obtained in Paper 1) | https://alphafoldserver.com |

## 5. Analytical caveats (summary)

- Static AF3 model only: no ΔΔG, no half-life, no abundance; no hydrogens, so H-bonds are distance-based candidates. The 20-model same-seed trio (§3.12) gives local static fingerprints only (D564G: pLDDT −3.9 at B:537 Cα, turn 534–544 shift; T186P: φ/ψ shift, turn 155–163 shift; A180G: deleted Cβ only).
- v1.3.0 §3.13 stress test: the 3.7× effect-size excess holds only under the INTERVAL whole-blood eQTL anchor (slope 0.377). GTEx v10 whole blood for the same variant is 3.5× smaller (β −0.184 ± 0.040; the cause of the discrepancy is unknown); tissue d50 is an empirical-TPM approximation; the 6-BT-producing tissue is unknown; FOXRED2 expression returned no GTEx v10 rows; T186P LD power is limited (5 haplotypes).
- Trx2–ERFAD contact is present in only 4 of 10 models in v1.0–1.2 (PAE ~29); in the 20-model analysis 15/20 models but BSA 183 ± 165 Å² (weak).
- Conservation and substitution spectra come from the AF3 Deep MSA (9,560 unpaired; 18,277 paired sequences).
- AlphaMissense/REVEL measure disease pathogenicity, not a quantitative-trait loss-of-function axis.
- No EAS validation for Asp564Gly/Thr186Pro (0 % in gnomAD v4 EAS); pQTL unverified.
- This is a computational preprint and not medical advice; it has not been peer reviewed.
- Nomenclature corrections: rs141268117-G = p.Thr186Pro (not Thr186Ser); rs7155490-T = p.Glu486Lys (not Glu486*).

## 6. Contact / citation

Use `CITATION.cff` and the BibTeX entry in `README.md`. Paper 3 Concept DOI: `10.5281/zenodo.25649770` (v1.3.0 Version DOI
`10.5281/zenodo.25652888`; v1.2.0 Version DOI `10.5281/zenodo.25650617`; v1.0.0 Version DOI `10.5281/zenodo.25649771`).
Author ORCID: `0009-0007-7658-6561` (<https://orcid.org/0009-0007-7658-6561>).
