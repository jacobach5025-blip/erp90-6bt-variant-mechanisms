# NOTICE — attribution, source-data terms and licence scope

**Version 1.2.0 · 업데이트: 2026-12-26 17:30 KST**

> v1.2.0 (2026-12-26 17:30 KST) adds the complete same-seed (1356536054) AF3 trio — WT 5 + ERp90 p.Ala180Gly 5 + p.Asp564Gly 5 + p.Thr186Pro 5 (20 models) — `MANUSCRIPT.md` §3.12 (Tables 13–16, Figure 4), `scripts/analyze_af3_trio.py`, `results/af3_trio_*`, `figures/fig4_af3_trio_fingerprints.png`; official Paper 3 Concept DOI `10.5281/zenodo.25649770` (v1.0.0 Version DOI `10.5281/zenodo.25649771`) replaces the placeholder (AlphaFold Server output, same Terms of Use).
>
> v1.1.0 (2026-12-26 16:10 KST) added the same-seed (1356536054) AF3 ERp90 p.Ala180Gly run (models 0–4) compared with the WT models 0–4 — `MANUSCRIPT.md` §3.12, `scripts/analyze_af3_a180g.py`, `results/af3_a180g_*`.

## 1. Scope

This repository contains a **local, computational preprint package** (Paper 3 in the ERFAD–ERp90 / 6-BT series)
dissecting the mechanism of four `TXNDC16` (ERp90) 6-bromotryptophan GWAS signals. It was prepared on 2026-12-26 (KST)
as a local git repository. It has **not** been pushed to GitHub, uploaded through a browser, or deposited to Zenodo at the
time of writing. The Paper 3 record carries its official **Concept DOI `10.5281/zenodo.25649770`** (v1.0.0 Version DOI
`10.5281/zenodo.25649771`) in `CITATION.cff`; no v1.2.0 Version DOI has been issued yet — it will be minted at Release v1.2.0.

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
| GTEx Portal API v10 | single-tissue eQTL for key variants | https://gtexportal.org |
| Europe PMC REST | literature searches | https://europepmc.org |
| AlphaFold Server | holo-complex model and Deep MSA (obtained in Paper 1) | https://alphafoldserver.com |

## 5. Analytical caveats (summary)

- Static AF3 model only: no ΔΔG, no half-life, no abundance; no hydrogens, so H-bonds are distance-based candidates. The 20-model same-seed trio (§3.12) gives local static fingerprints only (D564G: pLDDT −3.9 at B:537 Cα, turn 534–544 shift; T186P: φ/ψ shift, turn 155–163 shift; A180G: deleted Cβ only).
- Trx2–ERFAD contact is present in only 4 of 10 models (PAE ~29); low confidence.
- Conservation and substitution spectra come from the AF3 Deep MSA (9,560 unpaired; 18,277 paired sequences).
- AlphaMissense/REVEL measure disease pathogenicity, not a quantitative-trait loss-of-function axis.
- No EAS validation for Asp564Gly/Thr186Pro (0 % in gnomAD v4 EAS); pQTL unverified.
- This is a computational preprint and not medical advice; it has not been peer reviewed.
- Nomenclature corrections: rs141268117-G = p.Thr186Pro (not Thr186Ser); rs7155490-T = p.Glu486Lys (not Glu486*).

## 6. Contact / citation

Use `CITATION.cff` and the BibTeX entry in `README.md`. Paper 3 Concept DOI: `10.5281/zenodo.25649770` (v1.0.0 Version DOI
`10.5281/zenodo.25649771`); the v1.2.0 Version DOI is added only after Release v1.2.0 is actually published.
