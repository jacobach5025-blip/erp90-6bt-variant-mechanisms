# Structural and Evolutionary Dissection of the ERp90 (TXNDC16) 6-Bromotryptophan GWAS Variants: Folding/Stability Loss Converges on a Dosage Axis

**Author:** Gilboda (@gilboda1), Ph.D. · **ORCID:** [0009-0007-7658-6561](https://orcid.org/0009-0007-7658-6561)  
**Affiliation:** Independent researcher (open-science computational study)  
**Version:** 1.4.0 · **업데이트: 2026-12-30 22:35 KST**  
**Preprint status:** Not peer reviewed; computational reanalysis of public data and AlphaFold Server models, no new wet-lab experiments  
**Series (prior work):**  
- Paper 1 — Gilboda (@gilboda1), Ph.D. *ERFAD–ERp90–FAD–NADPH holo complex at Claude Conjecture #292*, v1.3.0, Zenodo. **DOI: 10.5281/zenodo.25646247** (Concept DOI: 10.5281/zenodo.25646246)  
- Paper 2 — Gilboda (@gilboda1), Ph.D. *Genetic Dissection of the 14q22.1 (TXNDC16–ERO1A) Locus for Human 6-Bromotryptophan*, v1.0.0, Zenodo. **DOI: 10.5281/zenodo.25647942** (Concept DOI: 10.5281/zenodo.25647941)  
**This record (Paper 3):** Concept DOI **10.5281/zenodo.25649770** (always-latest / series citation); v1.2.0 Version DOI **10.5281/zenodo.25650617**; v1.0.0 Version DOI **10.5281/zenodo.25649771**; v1.3.0 Version DOI **10.5281/zenodo.25652888**  
**Repository package:** `publish/erp90-6bt-variant-mechanisms/` · **Licence:** manuscript, tables and figures CC BY 4.0; code MIT  
**AlphaFold Server Output Terms of Use:** this information is subject to AlphaFold Server Output Terms of Use found at <https://alphafoldserver.com/output-terms> (full text in `terms_of_use.md`; non-commercial academic open publication only).

> **v1.4.0 errata / reframing (업데이트: 2026-12-30 22:35 KST).** Light-framing correction build on v1.3.0. Raw-precision recomputation of §3.13 changed only rounding-level values (table below). (1) **eQTL scale / H2:** H2 is no longer called the "leading explanation" or "paradox resolved" — the eQTL scale is **unidentifiable from these data** (same variant `rs113569986`: INTERVAL whole blood β = −0.6446 ± 0.0269 vs GTEx v10 whole blood −0.1840 ± 0.0400, 3.5× apart, z = 9.56, p = 1.2×10⁻²¹ — unresolved data-quality question). The **scale-invariant within-cohort ratio** is the primary surviving finding: **A180G/rs113569986 = 3.72 (95 % CI 3.04–4.54; Q = 1.25, df 2, p = 0.534)** — raw-precision IVW (log scale) of CLSA, GCKD plasma and Yang EUR (v1.3.0 rounded inputs gave 3.71 (3.04–4.52), Q = 1.4, p = 0.50); the within-cohort SE uses the delta method without the covariance between the ratio numerator and denominator. **T186P 3.74 (2.34–5.96) is CLSA-only** (not multi-cohort replicated); D564G 1.90 (1.49–2.42), E486K 1.29 (1.04–1.59). `scripts/paradox/compute_stats.py` (v1.4.0) re-reads unrounded betas/SEs from Paper 2's regional GWAS extracts when present (fallback: the rounded hard-coded values). (2) **Single seed:** all 20 AF3 models (WT/A180G/D564G/T186P × 5; seed 1356536054) share **one seed**; every `±` is **within-seed diffusion jitter (SD of 5 same-seed samples) — not an inter-seed standard error**. (3) **Trx1–Trx3 0/20:** kept as a static-model observation, softened — intra-block PAE Trx1→Trx3 15.2 Å, Trx3→Trx1 13.8 Å, whereas PAE-to-ERFAD is **Trx1 29.5 / Trx2 28.8 Å (low confidence)**; the 28.8–29.5 Å figures are NOT the Trx1–Trx3 PAE. Trx2 "sole bridge" wording is model-dependent, not biological proof. (4) Raw-precision updates quoted in §3.13: E486K slope 0.9599 (0.0907); Δslope z = 5.64, p = 1.7×10⁻⁸; IVW Q = 31.9; random-effects slope 0.663 ± 0.292 (τ = 0.406); cohort Q A180G 659.3 / D564G 157.9 / E486K 244.8 / eQTL 53.1; A180G ratio cohorts 3.71 / 4.28 / 5.01 / 2.99; D564G Q 2.0 (p = 0.38); E486K Q 0.8 (p = 0.67). Full table in the Appendix "Errata v1.4.0".

---

## Abstract

**Background.** Plasma 6-bromotryptophan (6-BT) has a strong, reproducible human GWAS signal at 14q22.1 that Paper 2 assigned to `TXNDC16` (encoding ERp90, a thioredoxin-like ER protein) and to four independent signals: `rs117463339` p.Ala180Gly, `rs61744423` p.Asp564Gly, `rs141268117` p.Thr186Pro, and the intronic expression-eQTL lead `rs113569986`. The three coding substitutions sit far from the catalytic flavin (FAD-C4a) in the AlphaFold 3 (AF3) ERFAD–ERp90 holo complex. Why do they lower 6-BT so strongly?

**Methods.** We reanalysed the AF3 holo-complex model (`ERFAD–ERp90–NPB-29–FAD–NADPH`, model_0 and models 0–4 plus an independent run) together with three same-seed (1356536054) ERp90 variant AF3 runs — p.Ala180Gly (A180G), p.Asp564Gly (D564G) and p.Thr186Pro (T186P), 5 models each (20 models with WT; heavy atoms 12,024 WT / 12,023 A180G / 12,020 D564G / 12,024 T186P) — an AF3 Deep MSA for ERp90 (9,560 unpaired; 18,277 paired sequences), residue-level geometry (Shrake–Rupley SASA, simplified DSSP, contact graph, PAE blocks), and public databases (Ensembl VEP with CADD/REVEL/AlphaMissense, Ensembl variation, gnomAD v4 variants and constraint, ClinVar, UniProt, InterPro/Pfam, GTEx, Europe PMC). In v1.3.0 the effect-size excess was stress-tested (§3.13) with GTEx Portal API v2 and eQTL Catalogue r8 GTEx-v10 tissue eQTLs (8 tissues), GTEx-v10 expression distributions (empirical **d50**: the SD size of a 50 % median-expression reduction), 1000 Genomes 30× phased haplotypes (2,590 unrelated individuals; 5,180 haplotypes), and a 20-model domain-level comparison of Trx2 and Trx5 (ERFAD-interface BSA, Deep-MSA conservation, disulfide, within-run Cα RMSD).

**Results.** All four signals converge on one axis — a reduced amount of functional ERp90. The dosage axis is genetically established: the eQTL lead `rs113569986-A` lowers `TXNDC16` expression (β = −0.645, P = 9.3×10⁻¹²⁰) and 6-BT (β = −0.243, P = 1.1×10⁻¹⁵), and `rs7155490-T` (p.Glu486Lys) does the same (−0.310 → −0.297 SD); the coding variants are not eQTLs. The three substitutions lie 52.3 / 60.5 / 78.9 Å from FAD-C4a, 18.75 / 27.90 / 34.30 Å from the ERFAD surface, and 10.8 / 17.1 / 34.1 Å from the nearest ERFAD-interface residue; none is an interface residue (buried area 0.0 Å²). **Ala180** is a fully buried Trx2 core residue (side-chain SASA 0.24 Å², RSA 1.0 %; conservation 93.4 %, Gly 0.3 % = 2 sequences) whose substitution removes the β-carbon (≈19.5 Å³) — a classic core cavity. In the same-seed A180G AF3 models (5 models), the B:153–B:111 Val minimum distance rises from 3.59 ± 0.03 Å to 4.71 ± 0.06 Å (paired Δ +1.12 ± 0.03 Å; model_0 3.54 → 4.62 Å), but this is entirely the deleted Cβ (WT Cβ-deleted control 4.96 ± 0.03 Å): the A180G model is 0.24 Å *closer* than that control, Val111 χ1 is unchanged, Val111 moves ≤0.16 Å in the Trx2 frame (Trx2 local Cα RMSD 0.125 Å), and interface, gate and FAD–NADPH geometry are unchanged. AF3 static geometry reports no ΔΔG and does not detect the point-mutation stability defect. Across the complete 20-model trio the complex fold, ERFAD–ERp90 interface, gate (4.03–4.52 Å), FAD(N5)–NADPH(C4N) (4.66–4.95 Å), ipTM (0.76–0.78; ERFAD–ERp90 0.78–0.80) and has_clash = 0 are unchanged, and each variant carries a distinct local fingerprint: **D564G** lowers pLDDT at B:537 Cα by −3.92 ± 0.20 and the Tyr533 OH···537 minimum distance rises 2.54 → 3.41 Å (WT OD1/OD2-deleted control 3.27 Å; backbone-only control 4.78 Å) while turn 534–544 relaxes inward (537 Cα 1.39 ± 0.07 Å; turn Cα RMSD 0.554 ± 0.024 Å; within-run WT null 0.436 ± 0.165 Å); **T186P** shifts φ159 −99.1 → −78.3° (inside the Pro region), ψ159 −37.1 → −23.4° and ψ158 −21.7 → −51.4°, moves residue 159 Cα 0.40 ± 0.05 Å (turn 155–163 RMSD 0.186 ± 0.035 Å; WT null 0.107 ± 0.035 Å) and leaves pLDDT unchanged (−0.24 ± 0.58); **A180G** shows no motion beyond noise (153 Cα 0.14 Å; pLDDT −0.62 ± 0.80). **Asp564** is a buried Trx5 residue whose OD1 (SASA 1.88 Å²) hydrogen-bonds Tyr533 OH (2.57 Å) and Val538 N (3.49 Å); Asp→Gly removes a carboxylate (≈34.6 Å³) and a buried H-bond. **Thr186→Pro** is a proline substitution in turn 157–160 between helix H144–156 and β-strand E161–165 (conservation 17.4 %, Ser tolerated at 4.5 %, Pro 0.17 %). Mechanistic verdict: **M1 (folding/stability/half-life loss → ERAD degradation or reduced holo-complex amount) is the best-supported hypothesis**; M2 (binding), M3 (allostery), and M4 (pocket) have no structural support; M5 (localization/glycosylation) is unlikely (SpliceAI ≤0.03, no sequon change). However, Ala180Gly (−0.902 SD) and Thr186Pro (−0.907 SD) are ~3.7× the effect predicted from the INTERVAL whole-blood eQTL dosage slope (0.38) — a **dominant-negative / co-ERAD effect-size paradox** that remains unverified. **v1.4.0 stress test (§3.13):** the 3.7× excess does not survive a change of scale, but the eQTL scale itself is unidentifiable from these data. The same variant `rs113569986` in GTEx v10 whole blood has a 3.5× smaller eQTL β (−0.184 ± 0.040; z = 9.56, p = 1.2×10⁻²¹; INTERVAL −0.6446 ± 0.0269; 3.5×, unresolved data-quality question), giving a full-loss prediction of −1.32 ± 0.33 SD and obs/pred 0.68 (z = +1.25, p = 0.21); with tissue-specific d50 scales (0.95–2.82 SD) obs/pred is 0.56–1.26 (all |z| ≤ 1.21, p ≥ 0.23), and the random-effects slope across two eQTL variants (0.663 ± 0.292; I² = 97 %) gives z = −0.96 (p = 0.34). Because the INTERVAL vs GTEx whole-blood discrepancy is unresolved, no absolute-scale prediction test can adjudicate H1 vs H2. What survives is scale-invariant: the within-cohort relative ratio A180G/rs113569986 = **3.72 (95 % CI 3.04–4.54; Q = 1.25, p = 0.53)** from CLSA, GCKD plasma and Yang EUR (raw precision; T186P 3.74 is CLSA-only; D564G 1.90 (1.49–2.42); E486K 1.29 (1.04–1.59)); complete independence of Ala180Gly and Thr186Pro (r² = 0.00010; 0 of 5,180 phased haplotypes co-occur; conditional z = −5.12, p ≈ 3×10⁻⁷); and a static-model domain asymmetry — Trx1–Trx3 direct contact 0/20 models, Trx2 the only domain contacting both (Trx1–Trx2 1,334 ± 13 Å², Trx2–Trx3 1,053 ± 25 Å²; ± = within-seed diffusion jitter, single seed 1356536054), with PAE-to-ERFAD Trx1 29.5 / Trx2 28.8 Å (low confidence), so the 0/20 absence reflects model placement uncertainty rather than proof of biological absence. H1 remains possible; H3 partially supported; H4 unsupported; H2 is not established. Two nomenclature corrections are documented: `rs141268117-G` is **p.Thr186Pro** (not Thr186Ser) and `rs7155490-T` is **p.Glu486Lys** (not Glu486Ter); variant–FAD-C4a distances are corrected to 52.3/60.5/78.9 Å and the ERp90 closest atom to FAD-C4a to 27.63 Å (Lys97 NZ, model_0).

**Conclusions.** Structure, evolution, and genetics all point to a quantitative folding/stability defect that lowers functional ERp90 — best tested by cycloheximide chase, thermal stability, co-immunoprecipitation, and cellular 6-BT measurements (E1–E7). The apparent dominant-negative amplification is not robust to the choice of eQTL scale, and the INTERVAL vs GTEx v10 whole-blood eQTL discrepancy (3.5×) is unresolved; the scale-invariant within-cohort relative ratio (3.72) and the independence of Ala180Gly/Thr186Pro remain the constraints any mechanism must satisfy. Low AlphaMissense/REVEL scores reflect a disease-pathogenicity axis, not the quantitative-trait loss-of-function axis that matters here.

**Keywords:** 6-bromotryptophan; TXNDC16; ERp90; FOXRED2; ERFAD; Ala180Gly; Thr186Pro; Asp564Gly; AlphaFold 3; MSA conservation; protein stability; ERAD; effect-size paradox; eQTL scale; tissue d50; Trx2 bridge; Claude Conjecture #292

---

## 1. Introduction

**The question.** Paper 2 resolved the 14q22.1 6-BT locus in favour of `TXNDC16` (ERp90) and identified four independent signals that all lower plasma 6-BT: `rs117463339` (p.Ala180Gly), `rs61744423` (p.Asp564Gly), `rs141268117` (p.Thr186Pro, previously mislabelled Thr186Ser), and `rs113569986` (an intronic cis-eQTL lead for `TXNDC16`). The two strongest coding signals, Ala180Gly and Thr186Pro, each lower 6-BT by about −0.9 SD per allele. Yet the ERp90 subunit builds no part of the ERFAD active site [1,2]. How far are these residues from catalysis, and what structural mechanism could transmit their effect?

**What is already known.** ERp90 co-immunoprecipitates with ERFAD (`FOXRED2`) [3] and comprises five thioredoxin-like domains without a CXXC motif [4]. ERFAD is the FAD-binding partner of the holo complex modelled in Paper 1 [2], where the ERFAD–ERp90 interface is large (86 ↔ 95 residues within 4.5 Å) and the confident ERFAD contact is made by ERp90's Trx4–Trx5 block. `TXNDC16` is LoF-tolerant (gnomAD v4 pLI ≈ 0, LOEUF ≈ 1.05), and no Mendelian disease is established for the gene.

**Approach.** We perform a structure-first, evolution-informed dissection: (i) numbering and domain verification against UniProt/InterPro; (ii) a distance and interface map in the holo model; (iii) static steric and hydrogen-bond proxies for each substitution; (iv) contact-graph and PAE analysis of possible allosteric routes; (v) deep-MSA conservation and substitution spectra; (vi) pathogenicity predictors and population-genetic context, explicitly separated from the quantitative-trait axis; (vii) a mechanistic verdict across five candidate hypotheses M1–M5; and (viii) a quantitative treatment of the effect-size disparity that motivates a dominant-negative/co-ERAD hypothesis and a set of decisive experiments E1–E7.

**Scope & honesty statement.** This is a computational preprint. All protein-level statements are static proxies (SASA, distances, conservation) — not ΔΔG, half-life, or abundance measurements. Where evidence is absent we say so explicitly ([unverified]).

---

## 2. Materials and Methods

### 2.1 Structure model and numbering

We used the AF3 five-chain holo model from Paper 1: `fold_erfad_erp90_fad_ndp_npb29_model_0.cif` (ERFAD chain A, 658 aa mature; ERp90 chain B, 798 aa mature; NPB-29 peptide chain C, 25–53; FAD chain D; NADPH chain E; 12,024 heavy atoms; complex ipTM 0.78; ERFAD–ERp90 ipTM 0.79, PAE_min 2.04 Å; models 0–4 share one seed set; an independent run, `af3_run2`, was used as a consistency check). For the Ala180Gly validation, the same-seed (1356536054) AF3 job `ERFAD_ERp90_A180G_FAD_NDP_NPB29` (input `af3_inputs/05_af3_erp90_a180g.json`) was completed; its five models `fold_erfad_erp90_a180g_fad_ndp_npb29_model_0–4.cif` (12,023 heavy atoms each) differ from WT in a single residue (chain B 153 Ala→Gly, verified from the job sequence; all other chains identical). Numbering: UniProt Q9P2K2 (`TXNDC16`, 825 aa, signal peptide 1–27, chain 28–825) has offset **+27** relative to the mature AF3 numbering; UniProt Q8IWF2 (`FOXRED2`, 684 aa, signal 1–26) has offset **+26**. Variants are named by UniProt numbering (Ala180Gly / Thr186Pro / Asp564Gly → mature 153 / 159 / 537). Coordinates contain no hydrogens, so all H-bonds are distance-based candidates only.

### 2.2 Deep MSA

AF3 Deep MSA files were used: `unpaired_msa_chains_b.a3m` (n = 9,560 sequences; 798 mature columns; 0 length mismatches) and `paired_msa_chains_b.a3m` (n = 18,277) for sensitivity. Lowercase a3m insertions were removed and match-state columns used; conservation per column is the modal-residue fraction among non-gap sequences (overall mean 43.4 %, median 39.6 %).

### 2.3 Geometric calculations

A minimal numpy implementation (`structlib.py`) provided: an mmCIF atom parser; Shrake–Rupley SASA (heavy atoms, probe 1.4 Å, 512 sphere points; complex and isolated-chain references); a simplified Kabsch–Sander DSSP (H-bond energy ≤ −0.5 kcal mol⁻¹ with idealised hydrogens); residue–residue minimum heavy-atom distances; a non-covalent contact graph (same-chain |i−j| ≥ 5, inter-chain allowed, ≤ 5.0 Å); PAE token matrices; per-atom SASA; atom-neighbour counts; and a grid cavity flood-fill (negative/withheld result). Conventions: interface residues are ERp90 residues with a heavy atom ≤ 4.5 Å from any ERFAD heavy atom (95 residues); interface buried area is the SASA loss upon complex formation.

### 2.4 Public databases and predictors

Ensembl VEP REST (GRCh38, `ENST00000281741.9` MANE Select = NM_020784.3; Ensembl release 116; queried 2026-12-30; CADD, REVEL, AlphaMissense parameters), Ensembl variation, gnomAD v4 GraphQL (`variant`, `gene.gnomad_constraint`), UniProt (`Q9P2K2`, `Q8IWF2`), InterPro/Pfam API, ClinVar E-utilities, GTEx Portal API v10 (`singleTissueEqtl`), Europe PMC, and Ensembl cDNA/CDS sequences (codon verification). All values were fetched on 2026-12-26 (KST).

### 2.5 Evidence grading

Every statement is tagged: [DB] public DB/API raw response; [calc] direct calculation on coordinates/MSA; [lit] literature/abstract; [inference] interpretation; [unverified] not verified. Pathogenicity predictors (SIFT, PolyPhen-2, CADD, REVEL, AlphaMissense) were trained mainly on disease cohorts and therefore measure a **disease-pathogenicity axis**, not a quantitative-trait loss-of-function axis; low scores do not show that a variant has no functional effect on 6-BT levels.

### 2.6 Paradox stress-test and Trx2/Trx5 domain analysis (v1.3.0, §3.13)

**Data.** (i) GTEx Portal API v2 `singleTissueEqtl` (v8/v10, five variants; gene-level significant eQTLs for `TXNDC16` across 24 tissues) and GTEx v10 `geneExpression` / `medianGeneExpression` (TXNDC16; 17 tissues with sample-level TPM, 54-tissue medians); (ii) eQTL Catalogue r8 **QTS000015 (GTEx v10, ge)** nominal values for eight tissues (whole blood, liver, kidney cortex, small intestine terminal ileum, pancreas, colon transverse, stomach, testis) and the five variants; (iii) 1000 Genomes 30× high-coverage phased VCF (chr14; 2,590 unrelated individuals = 5,180 haplotypes; EUR 1,050) at six coordinates for phased r, r², D′ and haplotype counts; (iv) the harmonised 6-BT GWAS summary statistics of Paper 2 (CLSA, GCKD plasma, GCKD urine 5-BT, Yang EUR, METSIM). All accessed 2026-12-26 (KST).

**Definitions.** Slope s = β_6BT(eQTL variant) / β_exp(eQTL variant) (SD per SD); delta-method SE = |s|·√[(SE_b/β_b)² + (SE_a/β_a)²] (eQTL and GWAS cohorts independent) and a 20,000-draw parametric bootstrap; between-variant heterogeneity by Cochran Q and DerSimonian–Laird random effects [23]. θ (phenotype-equivalent expression loss) = β_obs / s. **d50** = the SD size of reducing `TXNDC16` expression to 50 % of its median, from the empirical inverse-normal z = −Φ⁻¹(F(0.5·median)) of the GTEx v10 TPM distribution (bootstrap 1,000). Full-loss prediction = −s × d50; z = (β_obs − prediction)/√(SE_obs² + SE_pred²) with SE_pred = √[(d50·SE_s)² + (s·SE_d50)²]. Within-cohort ratios β(coding)/β(rs113569986) cancel the trait SD unit and were pooled on the log scale (CLSA + GCKD plasma + Yang EUR). Conditional z used the phased r (T186P | A180G): z_cond = (z_T − r·z_A)/√(1 − r²). Domain analysis on the 20 AF3 models: per-domain ERFAD contacts (≤4.5 Å), WT 5-model Shrake–Rupley BSA (ERFAD interface and domain pairs), Deep-MSA conservation (n = 9,560) and sequon search on the 798-aa mature sequence, and WT within-run Cα RMSD. Scripts: `scripts/paradox/` (`compute_stats.py`, `compute_stats2.py`, `analyze_domains.py`, `analyze_bsa.py`, `analyze_seq_domains.py`, `build_paradox_summary.py`); outputs: `results/paradox_summary.json`, `results/paradox_*.csv`.

---

## 3. Results

### 3.1 Numbering and domain verification

UniProt Q9P2K2 is 825 aa with a 1–27 signal peptide (mature 798 aa). Model residues mature 153, 159, 537 are ALA, THR, ASP — exactly UniProt 180, 186, 564 [calc]. Pfam/InterPro domains (ERp90): **Trx1** PF24508 27–130 (mature 1–103); **Trx2** PF24509 131–250 (mature 104–223, IPR057642); **Trx3** PF24510 251–341 (mature 224–314); **Trx4** PF00085 394–493 (mature 367–466); **Trx5** PF13848 533–722 (mature 506–695); C-terminal region mature 696–798. **Ala180 and Thr186 lie in Trx2; Asp564 lies in Trx5**, 31 residues from its N-terminal start (Table 1). Three disulfide bridges are observed in the structure (SG–SG): **Cys57–Cys66 (1.91 Å), Cys189–Cys199 (2.03 Å), Cys422–Cys429 (1.93 Å)** in mature numbering (= UniProt 84–93, 216–226, 449–456; UniProt annotates only 449–456). UniProt annotates an ER-retention motif DKEL at 816–819 (mature 789–792) and N-glycosylation at Asn460 (mature 433); sequons are also present at mature 375 (NAT), 475 (NIT) and 774 (NRS).

### 3.2 Nomenclature and distance corrections

**Table 1. Nomenclature and distance corrections to earlier records.**

| Item | 전 → 후 값 | 결론 변경 여부 (없음 / 있음) | Evidence |
|---|---|---|---|
| `rs141268117` 6-BT effect allele **G** | p.Thr186**Ser** → **p.Thr186Pro** (codon `Aca→Cca`) | 없음 (명명 교정) | **Ensembl release 116 · MANE Select `ENST00000281741.9` (GRCh38.p14; NM_020784.3) · executed 2026-12-30**; VEP consequence; gnomAD hgvsp; cDNA/CDS codon [DB] |
| `rs141268117` allele **A** | conflated with G → p.Thr186Ser — ultra-rare (gnomAD exome 3 alleles, 2.1×10⁻⁶), not the 6-BT GWAS effect allele | 없음 (대립유전자 구분 명확화) | **Ensembl release 116 · MANE Select `ENST00000281741.9` · executed 2026-12-30**; Ensembl variation, gnomAD [DB] |
| `rs7155490` common allele **T** (MAF 17–22 %) | p.Glu486**\*** → **p.Glu486Lys** (`Gaa→Aaa`) | 없음 (명명 교정) | **Ensembl release 116 · MANE Select `ENST00000281741.9` (GRCh38.p14; NM_020784.3) · executed 2026-12-30**; VEP; gnomAD; CDS [DB] |
| `rs7155490` allele **A** | — → p.Glu486Ter — ultra-rare (gnomAD exome 9 alleles, 6.2×10⁻⁶); "common stop-gained allele" claim rejected | 없음 (대립유전자 구분 명확화) | **Ensembl release 116 · MANE Select `ENST00000281741.9` · executed 2026-12-30**; Ensembl variation, gnomAD [DB] |
| Variant → FAD-C4a distance | 19–49 Å (memorandum) → **52.3 / 60.5 / 78.9 Å** (Ala180 / Thr186 / Asp564) | 없음 (수치 정정; 해석 불변) | AF3 model_0 minimum heavy-atom distance [calc] |
| ERp90 → FAD-C4a closest atom | 25.38 Å (Asp454 OD2) → **Lys97 NZ 27.63 Å (model_0)**; 24.8–29.7 Å across 10 models; Asp454 OD2 31.8 Å (FAD O2 21.7 Å) | 없음 (수치 정정; 해석 불변) | model_0, models 0–4 + run2 [calc] |

Consequence: the common missense allele at `rs7155490` is a conservative Glu→Lys substitution, not a stop-gained allele; and the coding signal `rs141268117-G` encodes proline. Earlier figures and text in Papers 1–2 that used Thr186Ser / Glu486* should be read with these corrections.

### 3.3 Basic metrics of the variant residues

**Table 2. Variant residues in the AF3 holo model (model_0) [calc].**

| | **Ala180Gly** (rs117463339) | **Thr186Pro** (rs141268117) | **Asp564Gly** (rs61744423) |
|---|---|---|---|
| UniProt → mature | 180 → 153 | 186 → 159 | 564 → 537 |
| Domain | Trx2 (PF24509) | Trx2 (PF24509) | Trx5 (PF13848) |
| Secondary structure (simplified DSSP) | H — helix 144–156 | T — turn 157–160 (helix 144–156 ↔ β 161–165) | T — turn 534–537 → helix 538–544 |
| pLDDT (CA / mean / min) | 88.5 / 87.9 / 85.3 | 86.3 / 82.9 / 74.0 | 86.0 / 79.5 / 67.3 |
| SASA (complex), Å² | **1.28** | 64.5 | 59.5 |
| Relative SASA (Tien max), % | **1.0** | 37.5 | 30.8 |
| Side-chain SASA, Å² | **0.24 (CB only)** | 44.6 | 51.3 |
| Interface buried area, Å² | 0.0 | 0.0 | 0.0 |
| Neighbour residues (≤6 / 8 / 10 Å) | 14 / 32 / 43 | 10 / 20 / 28 | 8 / 20 / 25 |
| Neighbour heavy atoms (≤6 / 8 / 10 Å) | 75 / 148 / 260 | 54 / 97 / 176 | 66 / 104 / 154 |
| Deep-MSA conservation, % (gap %) | **93.4** (93.7) | 17.4 (93.9) | 48.0 (84.8) |
| Substitution spectrum (top) | Ala 93.4 · Val 3.8 · Thr 1.0 · **Gly 0.3 (2 seq)** | **Lys 42.1** · Thr 17.4 · Val 10.5 · Ile 5.0 · **Ser 4.5** · Ala 4.3 · **Pro 0.17 (1 seq)** | Asp 48.0 · Glu 13.9 · Ala 7.6 · Leu 7.5 · Ser 4.0 · **Gly 1.2** |
| Paired-MSA conservation, % | 97.8 | 25.9 | 56.9 |

### 3.4 Distance map: all three substitutions are far from catalysis and outside the interface

**Table 3. Minimum heavy-atom distances (Å, AF3 model_0) [calc].**

| Target | Ala180Gly | Thr186Pro | Asp564Gly | Reference |
|---|---|---|---|---|
| **FAD-C4a** | **52.3** | **60.5** | **78.9** | ERp90 closest atom to C4a = Lys97 NZ **27.63** (24.8–29.7, 10 models) |
| FAD (any atom) | 46.9 | 54.1 | 74.4 | ERp90–FAD minimum = Asp427 OD2 21.7 (UniProt 454) |
| NADPH (any atom) | 34.6 | 39.7 | 81.9 | ERp90–NADPH minimum 15.1 |
| **ERFAD nearest atom** | **18.75** (Phe547 CE1) | **27.90** (Phe547 CE1) | **34.30** (Met622 CE) | ERFAD mature 521 / 521 / 596 |
| Nearest **interface** residue (ERp90) | Pro171 (mature 144) **10.8** | Tyr164 (137) **17.1** | Ser624 (597) **34.1** | interface = 95 ERp90 residues ≤4.5 Å from ERFAD |
| Disulfide C57–C66 | 31.3 | 37.9 | 92.6 | SG–SG 1.91 |
| Disulfide C189–C199 | 16.4 | **9.7** | 106.4 | SG–SG 2.03 (within Trx2) |
| Disulfide C422–C429 | 58.8 | 66.0 | 46.1 | SG–SG 1.93 (Trx4) |
| N-glycosylation N433 | 60.8 | 69.4 | 42.0 | — |
| DKEL motif (mature 789) | 23.5 | 27.6 | 89.7 | — |

**Figure 1** (fig1_erp90_domain_and_distances.png) shows the domain architecture with disulfide bridges, ERFAD interface ticks and the three substitutions, together with the distance map. Notably, the interface is distributed over Trx1 (5 residues), Trx2 (11), linker 315–366 (16), Trx4 (23), Trx5 (25) and the C-terminus (21); Trx3 contributes none. None of Ala180, Thr186 or Asp564 is an interface residue (buried area 0.0 Å²). The confident ERFAD contact region is Trx4 (mean PAE to ERFAD 10.1) and Trx5 (14.8), whereas Trx1 (29.5) and Trx2 (28.8) are low-confidence; Trx2 contacts ERFAD in only 4 of 10 models (models 0–2 in run 1 and model 3 in run 2).

### 3.5 What the substitution removes — static proxies

**Table 4. Static steric/chemical proxies (direction only; not ΔΔG) [calc].**

| | **Ala180→Gly** | **Thr186→Pro** | **Asp564→Gly** |
|---|---|---|---|
| Per-atom SASA, Å² (complex) | CB **0.24**; N/CA/C 0.00; O 1.15 | OG1 18.9; CG2 25.5; CB 0.00; O 16.0 | **OD1 1.88**; OD2 26.3; CG 4.7; CB 18.0 |
| Atoms removed (vdW volume proxy) | CB (≈19.5 Å³) | OG1 + CG2 (≈33.0 Å³) | CG + OD1 + OD2 (≈34.6 Å³) |
| Polar contacts lost (<3.6 Å) | none (CB only, non-polar) | none (nearest: OG1···OG1 Thr158 3.83 Å) | **OD1–Tyr533 OH 2.57**, OD2–Tyr533 OH 3.39, OD1–Val538 N 3.49 |
| Side-chain contacts (<4.0 Å) | CB–Phe154 N 3.25; CB–Val149 O 3.33; CB–Val111 CG2 3.54; CB–Met150 O 3.57; CB–Phe162 3.64; CB–Ala152 C 3.70 (9 contacts, 6 residues) | CB–Tyr160 N 3.18; CB–Tyr156 O 3.54; CB–Thr158 C 3.63; OG1–Thr158 OG1 3.83; CB–Tyr160 CD2 3.84; CG2–Tyr160 CE2 3.87; OG1–Tyr156 O 3.93; CG2–Tyr160 CZ 3.96 | OD1–Tyr533 OH 2.57; OD2–Ile479 CD1 3.16; CG–Tyr533 OH 3.29; OD2–Tyr533 OH 3.39; OD2–Ile479 CG1 3.41; OD1–Val538 N 3.49; OD1–Tyr533 CZ 3.50 … (14 total) |
| Packing heavy atoms within 4.5 Å | 17 | 20 | 28 |
| Conserved neighbours ≥80 % within 10 Å | **13 (8 ≥90 %)** | 5 (3 ≥90 %) | 0 |
| Static interpretation [inference] | Non-polar packing alanine of helix H144–156; CB buried among Phe154, Val149, Val111, Met150, Phe162, Leu107 → Gly creates a core cavity (≈20 Å³) and loses 9 non-polar contacts → classic local folding defect | Turn(157–160) residue between helix end and β-strand E161–165; partly exposed (37.5 %), no polar contact → Pro is acceptable in a turn, but (i) loses CG2/OG1 and (ii) φ restriction may distort the following β-strand and helix end | Turn 534–537 → helix 538–544; buried OD1 fixes Tyr533 OH (2.57 Å) and Val538 N (3.49 Å); Asp→Gly removes a carboxylate and a buried H-bond plus charge → local destabilisation + electrostatic change |

A simple grid flood-fill cavity scan (probe 1.4/1.0/0.7 Å) found that the space vacated after substitution is solvent-connected, so a sealed dry cavity could not be quantified: **cavity volume is reported as [unverified]** (a packing limitation of static AF3 models).

### 3.6 ERFAD interface, domain blocks, and the conserved-path scan

* **Interface scale:** 95 ERp90 residues ↔ 86 ERFAD residues (≤4.5 Å). Domain decomposition of the ERp90 interface: Trx1 5 · Trx2 11 · Trx3 0 · linker 315–366 16 · Trx4 23 · linker 467–505 0 · Trx5 25 · C-term 21.
* **PAE blocks:** intra [Trx1–Trx3] PAE 8–15; intra [linker 467–505–Trx4–Trx5] PAE 5–8; between the blocks PAE ≈ 30 → ERp90 is a two-block, hinged multi-domain protein. PAE to ERFAD: Trx4 10.1, Trx5 14.8 (confident); Trx1 29.5, Trx2 28.8 (low confidence).
* **Contact-graph paths (≤5.0 Å, |i−j| ≥ 5):** shortest hops to an ERFAD interface residue are **3** (Ala180 → Val138 85.5 % → Phe131 72.6 % → Ile168 33.7 % [interface]), **4** (Thr186 → Lys248 → Phe243 → Leu211 → Tyr164 interface) and **7** (Asp564 → … → Tyr479 interface). Paths to the FAD-C4a neighbourhood are 12 / 13 / 16 hops through mostly non-conserved surface residues. **Within the conservation ≥80 % subgraph, no variant reaches any interface residue** (Ala180 reaches 28 nodes, 0 interface; Thr186 and Asp564 reach only themselves). → **M3 (conserved allosteric relay) is unsupported.**

### 3.7 Evolutionary conservation and substitution spectra

**Table 5. Deep-MSA conservation and substitution spectrum (ERp90 unpaired MSA, n = 9,560; overall mean 43.4 %) [calc].**

| Position (mature/UniProt) | WT | Conservation % | Gap % | Top substitutions (%, count) | Paired MSA (n = 18,277) |
|---|---|---|---|---|---|
| Ala180 (153) | Ala | **93.4** | 93.7 | Ala 93.4 · Val 3.8 · Thr 1.0 · Phe 0.5 · Ser 0.3 (2) · **Gly 0.3 (2)** · Met 0.3 | 97.8 % (Ala 953, Val 10, Thr 6, Ser 1) |
| Thr186 (159) | Thr | **17.4** | 93.9 | Lys 42.1 · Thr 17.4 · Val 10.5 · Ile 5.0 · **Ser 4.5** · Ala 4.3 · Gly 0.3; **Pro 0.17 % (1 seq)** | 25.9 % (Lys 251, Thr 247, Val 164, Ile 144) |
| Asp564 (537) | Asp | **48.0** | 84.8 | Asp 48.0 · **Glu 13.9** · Ala 7.6 · Leu 7.5 · Ser 4.0 · Thr 3.2 · **Gly 1.2** | 56.9 % (Asp 1,717, Glu 312, Asn 157, Gln 153) |
| Asp373 (346), reference | Asp | 77.7 | 90.8 | Asp 77.7 · Glu 9.1 · Ser 2.6 | 78.2 % |
| Glu486 (459), reference | Glu | 34.1 | 15.9 | Glu 34.1 · Asp 28.4 · Ala 6.8 · Gln 5.5 · Lys 4.7 | 35.5 % |

**Ala180 is a typical hyper-conserved core position** (rank 30/798 of invariant residues; 13 conserved neighbours ≥80 % within 10 Å; Gly is effectively forbidden — 2/600 sequences). **Thr186 is a variable turn position** (Lys most common; Ser tolerated in 4.5 %; Pro only 1/580 sequences) — so Thr186Pro has a weak "conservation violation" signature, consistent with benign-looking predictors. **Asp564 is an acidic/H-bond position** (Glu 13.9 % is the common conservative substitution; Gly 1.2 % rare).

### 3.8 Pathogenicity predictors, population frequencies, constraint, ClinVar

**Table 6. Ensembl VEP predictors and gnomAD v4 frequencies [DB].**

| rsID (allele) | Protein | SIFT | PolyPhen-2 | CADD (VEP / gnomAD) | REVEL | AlphaMissense | PhyloP | SpliceAI | gnomAD v4 exome AF % (hom) |
|---|---|---|---|---|---|---|---|---|---|
| rs117463339 **C** | p.Ala180Gly | deleterious 0.00 | probably damaging 0.997 | **25.4** / 24.8 | 0.276 | **0.467 (ambiguous)** | 7.01 | 0.00 | **2.786** (669) |
| rs141268117 **G** | p.Thr186Pro | tolerated 0.05 | benign 0.286 | 17.2 / 17.5 | 0.049 | **0.118 (likely benign)** | 1.80 | 0.01 | **0.271** (5) |
| rs61744423 **C** | p.Asp564Gly | deleterious 0.01 | possibly damaging 0.887 | **27.6** / 25.9 | 0.123 | **0.181 (likely benign)** | 6.30 | 0.03 | **2.547** (544) |
| rs7155490 **T** | p.Glu486Lys | tolerated 0.16 | benign 0.023 | 15.4 / 13.1 | 0.052 | 0.069 (likely benign) | 1.81 | 0.00 | 17.49 (23,624) |
| rs7155490 **A** (ultra-rare) | p.Glu486Ter | — | — | 34.0 / — | — | — | — | — | 9 alleles (6.2×10⁻⁶) |
| rs141268117 **A** (ultra-rare) | p.Thr186Ser | tolerated 0.29 | benign 0.005 | 13.9 / — | 0.034 | 0.080 (likely benign) | — | — | 3 alleles (2.1×10⁻⁶) |
| rs113569986 **A** | intronic | — | — | 3.37 | — | — | −0.555 | 0.00 | genome 5.49 (261) |

**Interpretation [inference].** AlphaMissense and REVEL are trained to recognise disease-causing variants and are biased toward low scores for common polymorphisms (2–3 % frequency; hundreds of homozygotes). **A low score does not mean that a variant has no loss-of-function effect on a quantitative trait such as 6-BT**; rather, the low scores agree with the absence of a severe Mendelian phenotype. Ala180Gly is "damaging" by SIFT/PolyPhen/CADD but intermediate/weak by AlphaMissense/REVEL. SpliceAI ≤ 0.03 for all three variants makes a splicing mechanism unlikely.

Population frequencies and constraint: gnomAD v4 genome: Ala180Gly 2.22 % (NFE 3.16, EAS 0.35, AFR 0.77), Thr186Pro 0.196 % (EAS 0 %), Asp564Gly 2.02 % (EAS 0 %), rs113569986-A 5.49 % (EAS 0.81 %), Glu486Lys 19.15 % (EAS 32.5 %). Homozygotes exist for all (669 / 5 / 544 / 261 / 23,624 in exome/genome), so none is a recessive lethal or severe Mendelian variant. **TXNDC16 is LoF-tolerant**: pLI = 4.5×10⁻²², LOEUF = 1.049, observed/expected LoF 74/85.6, mis_z −0.17. FOXRED2 (ERFAD): pLI 1.1×10⁻⁶, LOEUF 0.819 (32/52.5). ClinVar has **0 records** for the four variants; for the gene, 153 records (29 uncertain-significance and 2 likely-benign among the first 50 summaries, 0 pathogenic) and no established gene–disease trait. Europe PMC: "TXNDC16" 118 hits (mostly bioinformatics/prognostic markers), "ERp90" 19 hits, "ERp90 AND FOXRED2" 3 hits (Riemer 2011 [3] + 2 reviews), "TXNDC16 AND knockout" 0 functional studies, "TXNDC16 AND bromotryptophan" 0.

### 3.9 The dosage axis: expression → 6-BT is genetically established

**Table 7. Dosage axis and effect sizes (CLSA β in SD; from Paper 2 [5]) [DB].**

| Signal | Protein | Class | Expression β (whole blood) | 6-BT β (CLSA, SD) | METSIM β (P) | eQTL |
|---|---|---|---|---|---|---|
| rs117463339 C | p.Ala180Gly | coding (core) | — | **−0.902** (7.9×10⁻⁸⁹) | −1.0 (6.8×10⁻¹⁰⁰) | none (GTEx blood P = 0.71; tibial artery P = 1.6×10⁻⁵, NES +0.29) |
| rs61744423 C | p.Asp564Gly | coding (buried H-bond) | — | −0.418 (2.1×10⁻²⁰) | −0.48 (2.1×10⁻²⁸) | none |
| rs113569986 A | intronic (GPR137C); TXNDC16 eQTL lead | expression eQTL | **−0.645** (9.3×10⁻¹²⁰) | −0.243 (1.1×10⁻¹⁵) | — | GTEx v10 multi-tissue NES −0.20 to −0.52 |
| rs141268117 G | p.Thr186Pro | coding (turn) | — | **−0.907** (8.8×10⁻⁷) | −1.1 (8.4×10⁻¹⁶) | none |
| rs7155490 T | p.Glu486Lys | common missense | −0.310 (1.6×10⁻⁵⁴) | −0.297 (2.8×10⁻⁴⁶) | −0.23 (2.5×10⁻²³) | yes |

The direction is consistent across every signal: **lower ERp90 expression → lower 6-BT**. The coding variants are not `TXNDC16` eQTLs, so their effect must be post-transcriptional (protein stability/degradation/complex amount). If the eQTL allele's slope (Δ6-BT/Δexpression = 0.243/0.645 = **0.38**) applies, one allele's worth of expression loss predicts roughly **−0.2 to −0.4 SD** (the slope and that prediction are stress-tested in §3.13).

### 3.10 Mechanistic hypotheses M1–M5

**Table 8. Verdict on competing mechanisms.**

| Hypothesis | For | Against | Verdict |
|---|---|---|---|
| **M1. Folding/stability/half-life loss → ERAD or reduced holo-complex amount** | A180 fully buried CB (RSA 1.0 %), conserved 93.4 %, Gly 0.3 %; D564 buried OD1–Tyr533 OH 2.57 Å H-bond; T186P turn substitution; dosage axis consistent; LoF-tolerant gene; many homozygotes; Trx2 is the sole Trx1–Trx3 core bridge (§3.13) | T186P predictors benign; no direct half-life/abundance measurement; the 3–4× excess over the INTERVAL eQTL slope is not robust to eQTL scale (§3.13) | **Most supported (primary)** — a dominant-negative/co-ERAD component is no longer required (§3.13) |
| **M2. Reduced ERFAD–ERp90 binding affinity** | ERp90 is an ERFAD co-IP partner [3]; interface 95×86 residues; a misfolded Trx2 could act indirectly | variants are not interface residues (0.0 Å² buried; 10.8/17.1/34.1 Å to nearest interface residue); confident interface is Trx4+Trx5; Trx2 contact in 4/10 models (PAE ~29) | **No structural support** (test by co-IP) |
| **M3. Long-range allostery / inter-domain hinge** | two-block hinge (PAE ≈ 30); contact chains of 3–7 hops exist | FAD-C4a 52–79 Å; **no conserved (≥80 %) path to the interface**; local packing/H-bond loss explains the physics; no direct evidence of conformational change | **Possible but unsupported** |
| **M4. Substrate/chaperone capture pocket** | T186 (37.5 %) and D564 (30.8 %) partly exposed | A180 buried; D564 OD1 buried as a H-bond; no known pocket; NPB-29 docking failed (ipTM 0.16) | **Unsupported (untestable)** |
| **M5. ER localization / glycosylation / secretion** | ER-luminal glycoprotein | signal peptide cleaved; DKEL 23.5–89.7 Å; N433 glycan 42–69 Å; no sequon change; SpliceAI ≤0.03; no transmembrane domain | **Unlikely** |

### 3.11 The effect-size paradox: dominant-negative / co-ERAD hypothesis

The single unresolved number is why Ala180Gly and Thr186Pro are so strong. The eQTL-anchored slope predicts ≈ −0.24 SD per allele of expression loss (band −0.2 to −0.4 SD), yet A180G = −0.902 and T186P = −0.907 (3.7×), D564G = −0.418 (1.7×), E486K = −0.297 (1.2×). Candidate explanations: (a) **dominant-negative / toxic gain / co-ERAD** — the Thr4–Trx5–C-term interface used for ERFAD binding is intact, so the variant ERp90 could still bind ERFAD but deliver a "dead complex" that drags ERFAD into ERAD, losing >50 % of function per allele; (b) non-linearity (threshold/saturation) of the expression–6-BT relation; (c) eQTL effect size differs in the 6-BT-producing tissue; (d) an unusual mechanism for the "quiet" T186P variant. All are **[unverified]** and require experiments (E1–E4). Hypothesis (a) is compatible with 669 healthy Ala180Gly homozygotes because it affects a quantitative trait only.

**v1.3.0 stress test (§3.13).** The excess in this section holds only under the INTERVAL whole-blood eQTL anchor (β_exp −0.645, slope 0.377) and the whole-blood SD unit (β_exp = −1 SD). With the GTEx v10 whole-blood eQTL of the same variant (β −0.184 ± 0.040; 3.5× smaller, z = 9.56), with tissue-specific d50 scales (0.95–2.82 SD), or with the random-effects slope across two eQTL variants (0.663 ± 0.292), the observed A180G effect equals the full-loss prediction (obs/pred 0.68×, 0.56–1.26×; all |z| ≤ 1.21, p ≥ 0.23; random-effects z = −0.96, p = 0.34). Because the INTERVAL vs GTEx whole-blood eQTL scale discrepancy is unresolved [v1.4.0], these absolute-scale tests cannot adjudicate H1 vs H2; a dominant-negative/co-ERAD mechanism (H1) is therefore no longer *required*, though it is not excluded. What survives is scale-invariant: the within-cohort relative ratio (A180G/rs113569986 = 3.72, 95 % CI 3.04–4.54), the complete independence of A180G and T186P (r² = 0.00010; conditional z = −5.12), and the static-model domain asymmetry (Trx2 contacts Trx1 and Trx3 in 20/20 models each; Trx1–Trx3 0/20).

**Figure 2** (fig2_conservation_and_predictors.png) summarises the conservation profile, substitution spectra, and predictor heatmap; **Figure 3** (fig3_dosage_paradox_and_hypotheses.png) shows the effect-size paradox and the M1–M5 verdict board.

### 3.12 AF3 Validation of the Three Missense Variants (Same-Seed 1356536054, 20 Models)

The same-seed (1356536054) AF3 jobs for the three coding variants — `ERFAD_ERp90_A180G_FAD_NDP_NPB29` (input 05), `ERFAD_ERp90_D564G_FAD_NDP_NPB29` (06) and `ERFAD_ERp90_T186P_FAD_NDP_NPB29` (07) — were completed and analysed together with the WT run (5 models each; **20 models**). Each variant run differs from WT at exactly one mature residue (verified residue-by-residue from the mmCIF: A180G B:153 ALA→GLY; D564G B:537 ASP→GLY; T186P B:159 THR→PRO; all other residues identical; heavy atoms 12,024 WT / 12,023 A180G / 12,020 D564G / 12,024 T186P) [calc]. The integrated comparison is produced by `scripts/analyze_af3_trio.py` → `results/af3_trio_comparison.json` / `.csv`, `af3_trio_summary.csv`, `af3_trio_twenty_models.csv`; the v1.1.0 A180G analysis (`scripts/analyze_af3_a180g.py`, `results/af3_a180g_*`) is reproduced exactly by the trio script (all 10 checked values identical). Residue identities were verified from the mmCIF `label_comp_id` in all 20 models: **B:533 is TYR (= UniProt Tyr560)** and **B:506 is PHE (= UniProt Phe533, first residue of Trx5)** — B:506 is not Tyr533 [calc]. **Ensemble heterogeneity.** All four runs are globally heterogeneous: within-run pairwise Cα RMSD reaches 2.61–23.13 Å for ERp90 in WT (A180G 4.55–26.87, D564G 2.15–26.87, T186P 10.47–31.50 Å) because models differ in inter-domain arrangement; only local domains are invariant (within-run local Cα RMSD 0.15–0.30 Å WT Trx2, 0.15–0.71 Å WT Trx5). Model indices therefore do not pair across runs; for each variant model we took as its WT partner the model with the smallest global ERp90 Cα RMSD (A180G ↔ WT 0, 2, 2, 2, 4; D564G ↔ 0, 2, 1, 4, 3; T186P ↔ 2, 4, 4, 1, 3). All-25-pair statistics are given alongside, and every local metric is compared with the **WT within-run null** (10 within-WT pairs, same superposition; within-run values per run are in `results/af3_trio_comparison.json → within_run_rmsd`). **Seed note (v1.4.0).** All four runs (WT, A180G, D564G, T186P) share a **single seed (1356536054)**; the 20 models are 4 conditions × 5 diffusion samples of that one seed. Every `±` value in §3.12 and §3.13 is therefore **within-seed diffusion jitter (SD across the 5 same-seed samples), not an inter-seed standard error**: it measures diffusion sampling noise only and does not capture seed-to-seed reproducibility.

#### 3.12.1 Ala180Gly (B:153; UniProt Ala180) — no change beyond the deleted Cβ

**All B:153–B:111 changes are the same in every one of the five A180G models** — there is no model in which Val111 behaves differently (Tables 10–12).

**Table 10. Same-seed WT vs A180G: 5-model mean ± SD [range], paired Δ (A180G − matched WT) [calc].**

| Metric (n = 5 per run) | WT | A180G | Δ paired |
|---|---|---|---|
| **B:153–B:111 Val min heavy-atom distance, Å** | **3.59 ± 0.03 [3.54–3.62]** | **4.71 ± 0.06 [4.62–4.76]** | **+1.12 ± 0.03 [+1.08–+1.15]** |
| 153 backbone (N/CA/C/O) → Val111 min, Å (= WT Cβ-deleted control) | 4.96 ± 0.03 [4.91–4.98] | 4.71 ± 0.06 [4.62–4.76] | −0.24 ± 0.03 [−0.29–−0.21] |
| Val111 CG2 – 153 CA, Å | 4.96 ± 0.03 [4.91–4.98] | 4.71 ± 0.06 [4.62–4.76] | −0.24 ± 0.03 |
| 153 CA – Val111 CA, Å | 7.14 ± 0.04 [7.09–7.17] | 6.94 ± 0.06 [6.85–6.99] | −0.20 ± 0.04 [−0.24–−0.17] |
| Val111 χ1 (N–CA–CB–CG1), ° | −178.1 ± 0.2 [−178.4–−177.9] | −178.2 ± 0.3 [−178.4–−177.7] | +0.1 ± 0.1 [0.0–+0.2] |
| pLDDT 153 CA | 88.66 ± 0.52 [88.01–89.43] | 87.77 ± 0.71 [86.87–88.67] | −0.62 ± 0.80 [−1.17–+0.66] |
| pLDDT ERp90 CA mean | 80.95 ± 0.14 [80.80–81.09] | 80.86 ± 0.07 [80.77–80.94] | +0.02 ± 0.09 |
| pLDDT Trx2 (104–223) CA mean | 85.29 ± 0.40 [84.79–85.73] | 85.31 ± 0.45 [84.69–85.83] | +0.30 ± 0.54 |
| Contacts ≤5.0 Å of B:153, residues / atoms | 13.6 ± 0.6 / 46.0 ± 1.4 | 14.4 ± 0.9 / 46.4 ± 2.1 | +0.6 ± 0.9 / −0.4 ± 2.3 |
| Interface ERp90 / ERFAD residues ≤4.5 Å | 92.6 ± 4.2 / 83.4 ± 3.9 | 95.6 ± 2.3 / 84.8 ± 1.9 | +1.2 ± 3.1 / 0.0 ± 3.0 |
| Interface Trx2 (104–223) residues ≤4.5 Å | 4.6 ± 4.2 [0–10] | 6.6 ± 4.3 [0–11] | +1.4 ± 2.1 |
| Gate Ile79–Phe398 (ERFAD A:53–A:372), Å | 4.28 ± 0.17 [4.06–4.50] | 4.30 ± 0.18 [4.03–4.51] | −0.05 ± 0.08 |
| FAD(N5)–NADPH(C4N), Å | 4.75 ± 0.10 [4.67–4.91] | 4.77 ± 0.12 [4.66–4.95] | +0.02 ± 0.05 |
| FAD(C4A)–NADPH(C4N), Å | 20.41 ± 0.09 | 20.43 ± 0.08 | +0.04 ± 0.08 |
| 153 → FAD-C4a, Å | 60.56 ± 11.64 [51.66–75.51] | 59.83 ± 13.61 [53.14–84.13] | +3.27 ± 3.15 (model_0: 52.30 → 53.25) |
| 153 → ERFAD, Å | 22.89 ± 5.99 [17.96–29.57] | 21.13 ± 6.53 [17.09–32.65] | +0.74 ± 1.72 |
| Complex ipTM / ERFAD–ERp90 ipTM | 0.77 ± 0.01 / 0.79 ± 0.00 | 0.77 ± 0.01 / 0.79 ± 0.00 | 0.00 ± 0.01 / 0.00 ± 0.00 |
| ERFAD–ERp90 PAE_min, Å | 2.22 ± 0.19 [2.04–2.53] | 2.17 ± 0.19 [2.02–2.49] | −0.07 ± 0.07 |
| Helix H144–156 O(i)···N(i+4) ≤3.5 Å count | 9 ± 0 (all 5) | 9 ± 0 (all 5) | 0 |

*Contacts ≤5.0 Å:* WT uses Ala153 CB; A180G uses Gly153 CA (CA–CG2 4.62 Å in model_0) and additionally brings Ala148 (4.95–4.97 Å) into the 5 Å shell in four models; partner-residue count and partner-atom count are unchanged within one residue. The interface, gate and catalytic geometry are indistinguishable from WT within ensemble noise.

**Table 11. Cα RMSD (Å): A180G vs WT [calc].**

| Comparison | Best-match WT pair | Same-index pair (0–0 … 4–4) | All 25 WT×A180G pairs | Within-run WT / A180G (10 pairs) |
|---|---|---|---|---|
| **ERp90** (global, 798 CA) | 8.43 ± 7.03 [0.60–16.02] (A180G 0–4: 1.26, 0.60, 16.02, 12.24, 12.02; WT partner 0, 2, 2, 2, 4) | 9.60 ± 6.50 [1.26–16.02] | 15.10 ± 8.44 [0.60–26.89] | 2.61–23.13 / 4.55–26.87 |
| **ERFAD** (global, 658 CA) | 5.95 ± 6.16 [0.41–13.60] (same pair); own best-matching WT: 1.40 ± 1.45 [0.31–3.73] | 6.33 ± 6.23 [0.41–13.60] | 6.41 ± 4.68 [0.31–13.99] | 1.97–12.96 / 1.99–14.06 |
| **Trx2** (104–223, local fit) | **0.125 ± 0.068 [0.051–0.215]** | 0.15 ± 0.06 [0.08–0.22] | 0.20 ± 0.08 [0.05–0.34] | 0.15–0.30 / 0.14–0.35 |
| **H144–156** (Trx2 frame) | 0.087 ± 0.049 [0.058–0.175] | 0.10 ± 0.05 [0.06–0.18] | 0.11 ± 0.03 [0.06–0.18] | — |
| **H144–156** (self-fit) | 0.043 ± 0.010 [0.030–0.055] | 0.05 ± 0.02 [0.03–0.08] | 0.055 ± 0.015 [0.03–0.09] | — |

*Reading:* the large global ERp90/ERFAD RMSDs reflect the conformational heterogeneity already present **within** each run (WT ERp90 up to 23.13 Å, ERFAD up to 12.96 Å) — the AF3 ensembles contain several inter-domain arrangements — and are not a mutation effect. The Trx2 domain fold (Trx2 Cα RMSD 0.051–0.215 Å, H144–156 0.058–0.175 Å) is identical to WT in every model.

**Table 12. Val111 motion after Trx2-domain (104–223) Cα superposition (matched pairs, 5 models) [calc].**

| Quantity | Mean ± SD [range] |
|---|---|
| Val111 Cα displacement, Å | 0.144 ± 0.016 [0.126–0.167] |
| Val111 backbone (N/CA/C/O) RMSD, Å | 0.160 ± 0.016 [0.137–0.178] |
| Val111 side-chain (CB/CG1/CG2) RMSD, Å | 0.158 ± 0.013 [0.145–0.174] |
| Val111 side-chain centroid displacement, Å | 0.156 ± 0.012 [0.144–0.173] |
| Residue 153 backbone RMSD, Å | 0.115 ± 0.048 [0.070–0.195] |
| Residue 153 Cα displacement, Å | 0.141 ± 0.037 [0.106–0.204] |
| Trx2 fit RMSD (104–223 CA), Å | 0.125 ± 0.068 [0.051–0.215] |
| A180G Val111 min − WT Cβ-deleted control, Å | −0.244 ± 0.034 [−0.290–−0.210] |

**Cβ loss vs real motion — the direct answer.** The WT minimum is always Ala153 **CB**–Val111 **CG2** (3.54–3.62 Å). Deleting only the CB atom from the WT coordinates and changing nothing else gives a 153-backbone···Val111 minimum of **4.96 ± 0.03 Å** (4.91–4.98 Å; CA–CG2). The A180G models give **4.71 ± 0.06 Å** (4.62–4.76 Å; also CA–CG2) — i.e. **0.24 ± 0.03 Å shorter than the pure Cβ-deletion expectation**, never longer. After superposing the Trx2 domain, Val111 Cα moves 0.14 Å, its backbone and side chain move 0.16 Å, residue 153 backbone moves 0.12 Å, and Val111 χ1 is unchanged (−178.2° vs −178.1°). So the +1.08–1.15 Å increase in the B:153–B:111 minimum distance is **100 % the loss of the Ala153 Cβ** (a ~0.25 Å apparent approach of Val111 CG2 toward the vacated pocket is within coordinate noise and is *not* a backbone or side-chain rearrangement). Global-frame displacements (0.4–6.7 Å in the JSON) only track the different domain conformers and are not mutation-induced.

#### 3.12.2 Asp564Gly (B:537; UniProt Asp564) — the only large pLDDT drop, and a real inward shift of turn 534–544

In WT, Asp537 OD1 hydrogen-bonds Tyr533 OH at 2.54 ± 0.06 Å (OD2 3.39 ± 0.04 Å; CG 3.27 ± 0.05 Å); Asp→Gly removes CB, CG, OD1 and OD2. In the D564G models the nearest heavy atom to Tyr533 OH is Gly537 **CA** at **3.41 ± 0.06 Å** (paired Δ **+0.87 ± 0.05 Å**; model_0 2.57 → 3.46 Å). Two static controls computed on the matched WT coordinates separate side-chain loss from backbone motion: (i) WT with **OD1/OD2 deleted only** (CB/CG kept) gives **3.27 ± 0.05 Å** — the D564G model is 0.14 ± 0.03 Å farther than that; (ii) WT **backbone only** (N/CA/C/O = the exact Gly substitution without relaxation) gives **4.78 ± 0.03 Å** — the D564G model is **1.37 ± 0.04 Å closer**. The Gly model therefore does not merely lose the side chain: the turn 534–544 relaxes inward (Cα displacement 536 ≈ 1.0 Å, **537 1.39 ± 0.07 Å**, 538 ≈ 0.4 Å, 534–535 and 539–544 ≤0.25 Å; 534–544 Cα RMSD **0.554 ± 0.024 Å** in the Trx5 frame, self-fit 0.403 Å; Tyr533 OH itself moves 0.578 ± 0.008 Å; Trx5 local Cα RMSD 0.175 ± 0.021 Å). The confidence drop is specific to this site: **pLDDT at B:537 CA falls from 86.04 ± 0.19 to 82.12 ± 0.20 (Δ −3.92 ± 0.20; every model negative, −4.16 to −3.65)**, turn 534–544 CA mean 86.55 → 84.43 (Δ −2.12 ± 0.20), Trx5 87.67 → 87.16 (Δ −0.51 ± 0.12). (The residue-mean pLDDT of 537 rises to 82.2 from 79.5 only because Gly has no low-pLDDT side-chain atoms; it is not comparable across residue types — the Cα pLDDT is the comparable metric.) Everything else is unchanged: gate Ile79–Phe398 4.28 → 4.31 Å, FAD(N5)–NADPH(C4N) 4.75 → 4.75 Å, complex ipTM 0.77 → 0.77, ERFAD–ERp90 ipTM 0.79 → 0.79, has_clash 0; interface counts 92.6 → 97.8 (ERp90) and 83.4 → 87.2 (ERFAD) move by ensemble noise only (paired Δ +5.2 ± 8.0 / +3.8 ± 7.0, driven by model 4 with the hinge-open conformer). **Caveat — the WT Trx5 baseline is itself flexible**: within the WT run, Trx5 local Cα RMSD is 0.416 ± 0.174 Å (0.148–0.708) and residue 537 Cα moves 0.435 ± 0.172 Å (0.18–0.74) between WT models, so the 1.39 Å D564G displacement is ~3.2× the within-run null (above its maximum 0.74 Å) but the Trx5 turn is not rigid even in WT; the D564G ensemble itself is tighter (within-run 0.396 ± 0.130 Å). The large global ERp90 RMSD of matched pairs (5.28 ± 6.13 Å; models 3 and 4 pair at ~12 Å globally while Trx5 matches at 0.17–0.18 Å) is again domain-arrangement heterogeneity. The AF3 model therefore shows a local, reproducible pLDDT + turn-geometry fingerprint of losing a buried carboxylate H-bond; it does not report ΔΔG (see the honest limits below).

**Table 13. Same-seed WT vs ERp90 p.Asp564Gly (mature Asp537Gly): 5-model mean ± SD [range], paired Δ (D564G − matched WT) [calc].**

| Metric (n = 5 per run) | WT | D564G | Δ paired |
|---|---|---|---|
| Tyr533 OH – B:537 min heavy-atom distance, Å | 2.54 ± 0.06 [2.45–2.60] | 3.41 ± 0.06 [3.34–3.49] | +0.87 ± 0.05 [+0.79–+0.90] |
| WT control: OD1/OD2 deleted only (CB/CG kept) → Tyr533 OH, Å | 3.27 ± 0.05 [3.21–3.33] | — | — |
| WT control: backbone N/CA/C/O only (pure Gly substitution) → Tyr533 OH, Å | 4.78 ± 0.03 [4.75–4.82] | — | — |
| Residue 537 CA → Tyr533 OH, Å | 5.10 ± 0.04 [5.05–5.15] | 3.41 ± 0.06 [3.34–3.49] | -1.68 ± 0.03 [-1.72–-1.66] |
| WT Asp537 OD1 → Tyr533 OH, Å | 2.54 ± 0.06 [2.45–2.60] | — | — |
| WT Asp537 OD2 → Tyr533 OH, Å | 3.39 ± 0.04 [3.35–3.45] | — | — |
| pLDDT 537 CA | 86.04 ± 0.19 [85.85–86.29] | 82.12 ± 0.20 [81.80–82.32] | -3.92 ± 0.20 [-4.16–-3.65] |
| pLDDT Trx5 (506–695) CA mean | 87.67 ± 0.17 [87.52–87.89] | 87.16 ± 0.17 [86.89–87.31] | -0.51 ± 0.12 [-0.64–-0.35] |
| pLDDT turn 534–544 CA mean | 86.55 ± 0.17 [86.42–86.74] | 84.43 ± 0.20 [84.10–84.64] | -2.12 ± 0.20 [-2.32–-1.89] |
| ERFAD↔ERp90 interface — ERp90 residues ≤4.5 Å | 92.60 ± 4.16 [86.00–97.00] | 97.80 ± 8.41 [91.00–112.00] | +5.20 ± 7.98 [+0.00–+19.00] |
| ERFAD↔ERp90 interface — ERFAD residues ≤4.5 Å | 83.40 ± 3.91 [77.00–87.00] | 87.20 ± 7.73 [80.00–100.00] | +3.80 ± 6.98 [-1.00–+16.00] |
| Gate Ile79–Phe398 (ERFAD A:53–A:372), Å | 4.28 ± 0.17 [4.06–4.50] | 4.31 ± 0.17 [4.10–4.52] | +0.02 ± 0.01 [+0.02–+0.04] |
| FAD(N5)–NADPH(C4N), Å | 4.75 ± 0.10 [4.67–4.91] | 4.75 ± 0.10 [4.66–4.90] | -0.00 ± 0.01 [-0.02–+0.01] |
| Complex ipTM / ERFAD–ERp90 ipTM | 0.77 ± 0.01 [0.76–0.78] / 0.79 ± 0.00 [0.78–0.79] | 0.77 ± 0.01 [0.76–0.78] / 0.79 ± 0.01 [0.78–0.80] | +0.00 ± 0.01 [-0.01–+0.01] / +0.00 ± 0.01 [-0.01–+0.01] |
| *turn 534–544 CA RMSD, Trx5 frame, Å* (matched pairs) | — | — | 0.554 ± 0.024 [0.524–0.583] |
| *turn 534–544 CA RMSD, self-fit, Å* (matched pairs) | — | — | 0.403 ± 0.017 [0.380–0.417] |
| *Trx5 (506–695) local CA RMSD, Å* (matched pairs) | — | — | 0.175 ± 0.021 [0.149–0.207] |
| *Residue 537 CA displacement, Trx5 frame, Å* (matched pairs) | — | — | 1.391 ± 0.068 [1.286–1.473] |
| *Residue 537 backbone RMSD, Trx5 frame, Å* (matched pairs) | — | — | 1.144 ± 0.071 [1.035–1.223] |
| *Max turn 534–544 CA displacement, Å* (matched pairs) | — | — | 1.391 ± 0.068 [1.286–1.473] |
| *Tyr533 OH displacement, Trx5 frame, Å* (matched pairs) | — | — | 0.578 ± 0.008 [0.564–0.584] |
| *Δ min distance vs WT, Å* (matched pairs) | — | — | 0.872 ± 0.046 [0.790–0.900] |
| *Δ min distance vs WT OD1/OD2-removed control, Å* (matched pairs) | — | — | 0.144 ± 0.034 [0.090–0.170] |
| *Δ min distance vs WT backbone-only control, Å* (matched pairs) | — | — | -1.370 ± 0.038 [-1.410–-1.330] |
| *Δ (537 CA → Tyr533 OH) vs WT, Å* (matched pairs) | — | — | -1.684 ± 0.029 [-1.720–-1.660] |

#### 3.12.3 Thr186Pro (B:159; UniProt Thr186) — a reproducible φ/ψ shift of residue 159 and its predecessor

Thr159 is a turn residue between helix H144–156 and β-strand E161–165. In the T186P models the proline ring is closed (N–CD **1.454 ± 0.005 Å**, ideal 1.47 Å) and the peptide bond before Pro159 stays trans (ω159 178.84 ± 0.81°, circular Δ −5.0 ± 1.1°). Backbone torsions are reported as standard IUPAC signed dihedrals (φ = C(i−1)–N(i)–CA(i)–C(i); ψ = N(i)–CA(i)–C(i)–N(i+1); ω = CA(i−1)–C(i−1)–N(i)–CA(i)); the sign convention was validated against an independent plane-normal implementation (200 random triplets, max |Δ| = 0.0°) and against the textbook α-helix sign (WT H144–156 mean φ −63.3°, ψ −41.1°) [calc]. The substitution shifts **φ159 from −99.1 ± 4.0° to −78.3 ± 0.8° (Δ +19.0 ± 4.4°)**, which lies inside the expected proline φ region (−85° to −45°), **ψ159 from −37.1 ± 0.4° to −23.4 ± 0.5° (Δ +13.8 ± 0.7°)**, and the **preceding residue's ψ158 from −21.7 ± 3.3° to −51.4 ± 0.4° (Δ −28.2 ± 2.2°)**; φ158 is unchanged (+4.8 ± 5.6°). The turn moves reproducibly: **residue 159 Cα 0.403 ± 0.054 Å** (backbone RMSD 0.331 ± 0.056 Å), turn 155–163 Cα RMSD **0.186 ± 0.035 Å** (Trx2 frame; self-fit 0.157 Å), Trx2 local Cα RMSD 0.148 ± 0.063 Å. Against the WT within-run null (residue 159 Cα 0.089 ± 0.031 Å, max 0.13; turn 155–163 0.107 ± 0.035 Å; Trx2 0.213 ± 0.054 Å) the residue-159 displacement is ~4.5× the null — the largest local backbone change among the three variants relative to its baseline, though smaller in absolute Å than D564G. Unlike D564G, **pLDDT is unchanged** (159 CA 86.02 → 85.82, Δ −0.24 ± 0.58; turn mean 87.70 → 87.39, Δ −0.44 ± 0.60; Trx2 85.29 → 85.31). Interface (ERp90 92.6 → 88.8; ERFAD 83.4 → 81.4), gate 4.28 → 4.29 Å, FAD(N5)–NADPH(C4N) 4.75 → 4.74 Å, complex ipTM 0.77 → 0.78, ERFAD–ERp90 ipTM 0.79 → 0.79 and has_clash 0 are unchanged. The AF3 model thus gives T186P a crisp local φ/ψ + backbone fingerprint (consistent with its 'quiet' sequence statistics and its large 6-BT effect), but not a stability or ΔΔG measurement.

**Table 14. Same-seed WT vs ERp90 p.Thr186Pro (mature Thr159Pro): 5-model mean ± SD [range], paired Δ (T186P − matched WT) [calc].**

| Metric (n = 5 per run) | WT | T186P | Δ paired |
|---|---|---|---|
| φ159 (IUPAC), ° | -99.14 ± 3.95 [-101.80–-92.30] | -78.30 ± 0.76 [-79.30–-77.20] | +19.02 ± 4.41 [+13.80–+23.40] |
| ψ159 (IUPAC), ° | -37.10 ± 0.38 [-37.70–-36.70] | -23.44 ± 0.54 [-24.30–-22.90] | +13.76 ± 0.65 [+12.90–+14.50] |
| φ158, ° | -82.68 ± 3.54 [-86.50–-77.40] | -78.84 ± 3.18 [-83.10–-75.30] | +4.76 ± 5.62 [-3.10–+11.20] |
| ψ158, ° | -21.70 ± 3.33 [-25.40–-17.00] | -51.36 ± 0.35 [-51.90–-51.00] | -28.22 ± 2.22 [-31.30–-25.60] |
| ω159, ° (circular Δ −5.0 ± 1.1°; trans in all models) | -176.28 ± 1.03 [-177.40–-174.70] | 178.84 ± 0.81 [177.70–179.90] | -5.04 ± 1.14 [-6.20–-3.50] (circular) |
| Pro159 ring N–CD distance, Å (ideal 1.47) | — | 1.45 ± 0.01 [1.45–1.46] | — |
| pLDDT 159 CA | 86.02 ± 0.56 [85.10–86.50] | 85.82 ± 0.41 [85.40–86.31] | -0.24 ± 0.58 [-0.81–+0.41] |
| pLDDT Trx2 (104–223) CA mean | 85.29 ± 0.40 [84.79–85.73] | 85.31 ± 0.29 [85.00–85.74] | -0.14 ± 0.47 [-0.60–+0.38] |
| pLDDT turn 155–163 CA mean | 87.70 ± 0.54 [86.90–88.39] | 87.39 ± 0.31 [87.07–87.76] | -0.44 ± 0.60 [-1.17–+0.20] |
| ERFAD↔ERp90 interface — ERp90 residues ≤4.5 Å | 92.60 ± 4.16 [86.00–97.00] | 88.80 ± 6.65 [83.00–97.00] | -2.00 ± 5.00 [-9.00–+5.00] |
| ERFAD↔ERp90 interface — ERFAD residues ≤4.5 Å | 83.40 ± 3.91 [77.00–87.00] | 81.40 ± 4.72 [77.00–87.00] | -0.20 ± 3.77 [-6.00–+4.00] |
| Gate Ile79–Phe398 (ERFAD A:53–A:372), Å | 4.28 ± 0.17 [4.06–4.50] | 4.29 ± 0.16 [4.14–4.50] | -0.08 ± 0.16 [-0.35–+0.03] |
| FAD(N5)–NADPH(C4N), Å | 4.75 ± 0.10 [4.67–4.91] | 4.74 ± 0.07 [4.66–4.82] | +0.03 ± 0.11 [-0.13–+0.14] |
| Complex ipTM / ERFAD–ERp90 ipTM | 0.77 ± 0.01 [0.76–0.78] / 0.79 ± 0.00 [0.78–0.79] | 0.78 ± 0.01 [0.77–0.78] / 0.79 ± 0.00 [0.79–0.80] | +0.01 ± 0.01 [-0.01–+0.02] / +0.01 ± 0.01 [+0.00–+0.02] |
| *turn 155–163 CA RMSD, Trx2 frame, Å* (matched pairs) | — | — | 0.186 ± 0.035 [0.145–0.227] |
| *turn 155–163 CA RMSD, self-fit, Å* (matched pairs) | — | — | 0.157 ± 0.018 [0.138–0.173] |
| *Trx2 (104–223) local CA RMSD, Å* (matched pairs) | — | — | 0.148 ± 0.063 [0.070–0.213] |
| *Residue 159 CA displacement, Trx2 frame, Å* (matched pairs) | — | — | 0.403 ± 0.054 [0.336–0.479] |
| *Residue 159 backbone RMSD, Trx2 frame, Å* (matched pairs) | — | — | 0.331 ± 0.056 [0.270–0.410] |
| *Max turn 155–163 CA displacement, Å* (matched pairs) | — | — | 0.403 ± 0.054 [0.336–0.479] |
| *Δφ159, °* (matched pairs) | — | — | 19.020 ± 4.405 [13.800–23.400] |
| *Δψ159, °* (matched pairs) | — | — | 13.760 ± 0.654 [12.900–14.500] |
| *Δψ158, °* (matched pairs) | — | — | -28.220 ± 2.222 [-31.300–-25.600] |
| *Δω159 (circular), °* (matched pairs) | — | — | -5.040 ± 1.137 [-6.200–-3.500] |

#### 3.12.4 The 20-model trio — shared fold, three distinct local fingerprints

Across all 20 models (WT 5 + A180G 5 + D564G 5 + T186P 5; Table 16) the complex fold and catalytic geometry are untouched: complex ipTM 0.76–0.78 (group means 0.772–0.778), ERFAD–ERp90 ipTM 0.78–0.80 (0.788–0.792), ERFAD–ERp90 PAE_min 1.96–2.53 Å, ERFAD–FAD ipTM 0.90–0.92, ERFAD–NADPH ipTM 0.87–0.88, gate Ile79–Phe398 4.03–4.52 Å (group means 4.28–4.31 Å), FAD(N5)–NADPH(C4N) 4.66–4.95 Å (4.74–4.77 Å) and **has_clash = 0.0 in all 20 models**; the ERFAD–ERp90 interface stays large (ERp90 83–112, ERFAD 77–100 residues within 4.5 Å; group means 92.6/83.4 WT, 95.6/84.8 A180G, 97.8/87.2 D564G, 88.8/81.4 T186P — differences are ensemble noise, not a gain or loss of interface). **Figure 4** (fig4_af3_trio_fingerprints.png) puts the three fingerprints side by side: (A) ΔpLDDT at the variant Cα — only D564G drops (−3.92 ± 0.20; A180G −0.62 ± 0.80; T186P −0.24 ± 0.58); (B) local turn Cα RMSD in the domain frame against the WT within-run null — D564G turn 534–544 0.554 ± 0.024 Å, T186P turn 155–163 0.186 ± 0.035 Å, A180G H144–156 0.087 ± 0.049 Å; (C) the representative geometry change of each variant — A180G B:153–Val111 distance (3.59 → 4.71 Å vs the Cβ-deleted control 4.96 Å), D564G Tyr533 OH–B:537 distance (2.54 → 3.41 Å vs the OD1/OD2-removed control 3.27 Å and the backbone-only control 4.78 Å), and the T186P φ/ψ shift of residue 159 (with ψ158). Table 15 sets each local metric against the WT within-run null.

**Table 15. Trio local fingerprints against the WT within-run null (10 within-WT pairs) [calc].**

| Variant (residue) | Domain local Cα RMSD vs matched WT (Å) | WT within-run null (Å) | Turn Cα RMSD, domain frame (Å) | WT within-run null (Å) | Variant-residue Cα displacement (Å) | WT within-run null (Å) | ΔpLDDT at variant Cα (paired) |
|---|---|---|---|---|---|---|---|
| A180G (B:153) | 0.125 ± 0.068 [0.051–0.215] | 0.213 ± 0.054 [0.152–0.301] | 0.087 ± 0.049 [0.058–0.175] (H144–156) | 0.093 ± 0.016 [0.067–0.122] | 0.141 ± 0.037 [0.106–0.204] | 0.060 ± 0.021 [0.029–0.092] | -0.62 ± 0.80 [-1.17–+0.66] |
| D564G (B:537) | 0.175 ± 0.021 [0.149–0.207] | 0.416 ± 0.174 [0.148–0.708] | 0.554 ± 0.024 [0.524–0.583] (turn 534–544) | 0.436 ± 0.165 [0.157–0.769] | 1.391 ± 0.068 [1.286–1.473] | 0.435 ± 0.172 [0.179–0.736] | -3.92 ± 0.20 [-4.16–-3.65] |
| T186P (B:159) | 0.148 ± 0.063 [0.070–0.213] | 0.213 ± 0.054 [0.152–0.301] | 0.186 ± 0.035 [0.145–0.227] (turn 155–163) | 0.107 ± 0.035 [0.062–0.173] | 0.403 ± 0.054 [0.336–0.479] | 0.089 ± 0.031 [0.031–0.132] | -0.24 ± 0.58 [-0.81–+0.41] |

**Table 16. The 20 AF3 models (same seed 1356536054): headline geometry and confidence [calc].**

| Variant | Model | ipTM | ERFAD–ERp90 ipTM | PAE_min (Å) | ERFAD–FAD ipTM | ERFAD–NADPH ipTM | Gate Ile79–Phe398 (Å) | FAD(N5)–NADPH(C4N) (Å) | has_clash | Interface ERp90/ERFAD | pLDDT 153/159/537 CA |
|---|---|---|---|---|---|---|---|---|---|---|---|
| WT | 0 | 0.78 | 0.79 | 2.04 | 0.91 | 0.88 | 4.06 | 4.91 | 0.0 | 95/86 | 88.51/86.30/85.99 |
| WT | 1 | 0.78 | 0.79 | 2.10 | 0.91 | 0.88 | 4.21 | 4.79 | 0.0 | 92/83 | 88.51/85.90/86.29 |
| WT | 2 | 0.77 | 0.79 | 2.21 | 0.91 | 0.88 | 4.41 | 4.72 | 0.0 | 97/87 | 88.01/85.10/85.88 |
| WT | 3 | 0.77 | 0.79 | 2.22 | 0.91 | 0.88 | 4.23 | 4.68 | 0.0 | 93/84 | 88.84/86.31/85.85 |
| WT | 4 | 0.76 | 0.78 | 2.53 | 0.90 | 0.87 | 4.50 | 4.67 | 0.0 | 86/77 | 89.43/86.50/86.19 |
| A180G | 0 | 0.78 | 0.79 | 2.05 | 0.91 | 0.88 | 4.03 | 4.95 | 0.0 | 97/85 | 87.38/86.43/86.15 |
| A180G | 1 | 0.78 | 0.79 | 2.14 | 0.91 | 0.88 | 4.43 | 4.73 | 0.0 | 96/87 | 86.87/85.11/85.78 |
| A180G | 2 | 0.77 | 0.79 | 2.15 | 0.91 | 0.87 | 4.28 | 4.69 | 0.0 | 98/86 | 88.67/86.93/85.38 |
| A180G | 3 | 0.78 | 0.79 | 2.02 | 0.91 | 0.88 | 4.27 | 4.81 | 0.0 | 95/84 | 87.67/86.33/85.95 |
| A180G | 4 | 0.76 | 0.78 | 2.49 | 0.90 | 0.87 | 4.51 | 4.66 | 0.0 | 92/82 | 88.26/86.52/86.26 |
| D564G | 0 | 0.78 | 0.80 | 1.96 | 0.91 | 0.88 | 4.10 | 4.90 | 0.0 | 97/85 | 88.21/86.00/82.12 |
| D564G | 1 | 0.78 | 0.79 | 2.12 | 0.91 | 0.87 | 4.43 | 4.73 | 0.0 | 97/88 | 87.51/84.74/82.23 |
| D564G | 2 | 0.78 | 0.79 | 2.05 | 0.91 | 0.88 | 4.23 | 4.80 | 0.0 | 92/83 | 88.21/85.64/82.13 |
| D564G | 3 | 0.77 | 0.79 | 2.34 | 0.91 | 0.87 | 4.52 | 4.66 | 0.0 | 91/80 | 89.11/86.40/82.32 |
| D564G | 4 | 0.76 | 0.78 | 2.38 | 0.90 | 0.87 | 4.25 | 4.66 | 0.0 | 112/100 | 89.01/86.23/81.80 |
| T186P | 0 | 0.78 | 0.79 | 2.16 | 0.91 | 0.88 | 4.42 | 4.73 | 0.0 | 95/86 | 88.31/85.40/86.09 |
| T186P | 1 | 0.78 | 0.80 | 2.19 | 0.92 | 0.88 | 4.50 | 4.68 | 0.0 | 85/79 | 89.11/86.20/86.39 |
| T186P | 2 | 0.78 | 0.79 | 2.25 | 0.92 | 0.88 | 4.15 | 4.81 | 0.0 | 83/77 | 88.71/85.70/86.38 |
| T186P | 3 | 0.77 | 0.79 | 2.21 | 0.91 | 0.88 | 4.24 | 4.66 | 0.0 | 97/87 | 89.14/86.31/85.87 |
| T186P | 4 | 0.77 | 0.79 | 2.21 | 0.91 | 0.88 | 4.14 | 4.82 | 0.0 | 84/78 | 88.71/85.50/85.99 |

**Honest limits of this AF3 trio.** (i) AF3 predicts a static structure and a confidence, **not a thermodynamic ΔΔG or a folding stability**. The trio therefore does not demonstrate ΔΔG, half-life or ERAD (M1): it reports local physical fingerprints — a pLDDT drop at the substituted Cα (D564G only), local backbone/turn displacement beyond the within-run null (D564G, T186P), side-chain-loss geometry against static controls (A180G, D564G) and a φ/ψ shift (T186P) — that seed hypotheses only. (ii) The global folds, ERFAD–ERp90 interface, gate and FAD–NADPH geometry are unchanged in all 20 models; a static model cannot detect a buried-side-chain stability defect such as the A180 Cβ cavity (≈19.5 Å³), which remains a sequence/structure proxy (conservation 93.4 %, Gly 0.3 %, 13 conserved neighbours). (iii) All between-run local metrics must be read against the WT within-run null (Table 15), and the global ERp90/ERFAD RMSD spread (up to ~31 Å) is ensemble domain-arrangement heterogeneity, not a mutation effect. (iv) AF3 coordinates carry no hydrogens (distance-only H-bond proxies) and the WT Trx5 turn is intrinsically flexible. (v) The structural case for all three variants still needs the wet-lab ΔΔG/Tm/half-life measurements (E1, E2); inputs 08 (A180G+D564G) and 09 (A180G+T186P) remain unsubmitted and the same static-geometry limit would apply.

### 3.13 The "3.7× paradox" stress test and the Trx2 bridge (v1.3.0)

The effect-size paradox of §3.11 rested on **one eQTL anchor** (INTERVAL whole blood, rs113569986, β_exp = −0.6446, slope 0.377) and **one SD unit** ("complete loss of one allele = −1.0 SD"). In v1.3.0 we stress-tested both with independent data: GTEx v10 whole-blood and tissue eQTLs (GTEx Portal API v2; eQTL Catalogue r8 QTS000015, 8 tissues), the empirical tissue scale **d50** (how many SD a 50 % reduction of the median `TXNDC16` transcript is, from GTEx v10 TPM distributions), 1000 Genomes 30× phased haplotypes (2,590 unrelated individuals; 5,180 haplotypes), and a domain-level structural/evolutionary comparison of **Trx2 vs Trx5** across the 20 same-seed AF3 models. Scripts: `scripts/paradox/`; outputs: `results/paradox_summary.json`, `results/paradox_*.csv`; **Figure 5**.

#### 3.13.1 The slope is not unique, and the eQTL anchor differs 3.5× between studies [DB][calc]

**Table 17. Slope(s), heterogeneity and eQTL source (v1.3.0).**

| eQTL variant (source) | Expression β (SE) | 6-BT β, CLSA (SE) | Slope s (SE) | 95 % CI |
|---|---|---|---|---|
| rs113569986 A (INTERVAL whole blood, n = 4,729) | −0.6446 (0.0269) | −0.2427 (0.0303) | **0.3766 (0.0496)** | 0.279–0.474 (bootstrap 0.281–0.476) |
| rs7155490 T / E486K (INTERVAL whole blood) | −0.3096 (0.0197) | −0.2972 (0.0208) | **0.9599 (0.0907)** | 0.782–1.138 |
| rs113569986 A (GTEx v10 whole blood, n = 800) | **−0.1840 (0.0400)**, P = 4.9×10⁻⁶ | −0.2427 (0.0303) | **1.319 (0.330)** | — |

Between the two INTERVAL eQTL variants: Δslope 0.583, z = 5.64, p = 1.7×10⁻⁸; fixed-effect Q = 31.9 (df 1), **I² = 96.9 %**; DerSimonian–Laird random-effects slope **0.663 ± 0.292** (τ = 0.406) [v1.4.0 raw precision]. The same variant in two whole-blood studies: INTERVAL −0.6446 vs GTEx v10 −0.1840 → **3.5× smaller** (z = 9.56, p = 1.2×10⁻²¹; GTEx API NES −0.199, P = 3.8×10⁻⁸). Under the original assumption (β_exp = −1.0 SD, slope 0.377): A180G 2.39× (z = −7.83, p = 4.8×10⁻¹⁵), T186P 2.41× (z = −2.78, p = 0.0055), D564G 1.11× (p = 0.54), E486K 0.79× (p = 0.14). With the GTEx v10 whole-blood slope (1.319): prediction −1.319 ± 0.330 SD → A180G **0.68× (z = +1.25, p = 0.21)**, T186P 0.69× (z = +1.09, p = 0.28) — **no paradox**.

#### 3.13.2 Tissue d50 scales — the SD yardstick differs 3× between tissues [DB][calc]

**Table 18. Tissue eQTL × d50 full-loss predictions vs observed A180G (−0.9015 ± 0.0451).**

| Tissue (GTEx v10) | n | d50 (SD) | eQTL β rs113569986 (SE) | slope_T (SE) | Prediction −s·d50 (SE) | obs/pred | z | p |
|---|---|---|---|---|---|---|---|---|
| **Whole blood, INTERVAL** | 803 | 0.95 (0.05) | −0.645 (0.027) | 0.377 (0.050) | −0.358 (0.051) | **2.52×** | **−8.01** | 1.1×10⁻¹⁵ |
| Whole blood, GTEx v10 | 803 | 0.95 (0.05) | −0.184 (0.040) | 1.319 (0.330) | −1.253 (0.321) | 0.72× | +1.09 | 0.28 |
| Liver | 262 | 1.58 (0.13) | −0.239 (0.109) | 1.016 (0.48) | −1.605 (0.769) | 0.56× | +0.91 | 0.36 |
| Kidney cortex | 104 | 1.20 (0.20) | −0.343 (0.192) | 0.708 (0.405) | −0.849 (0.506) | 1.06× | −0.10 | 0.92 |
| Small intestine (terminal ileum) | 207 | 2.59 (0.69) | −0.593 (0.100) | 0.409 (0.086) | −1.059 (0.359) | 0.85× | +0.44 | 0.66 |
| Pancreas | 362 | 1.39 (0.09) | −0.473 (0.073) | 0.513 (0.102) | −0.713 (0.149) | 1.26× | −1.21 | 0.23 |
| Colon transverse | 479 | 1.81 (0.12) | −0.510 (0.058) | 0.476 (0.080) | −0.862 (0.156) | 1.05× | −0.24 | 0.81 |
| Stomach | 407 | 1.79 (0.13) | −0.383 (0.068) | 0.635 (0.137) | −1.136 (0.260) | 0.79× | +0.89 | 0.37 |
| Testis | 414 | 2.82 (0.51) | −0.900 (0.058) | 0.270 (0.038) | −0.761 (0.174) | 1.18× | −0.78 | 0.43 |
| Random-effects slope × whole-blood d50 | — | 0.95 | — | 0.663 (0.292) | −0.630 (0.279) | 1.43× | −0.96 | 0.34 |

Whole-blood `TXNDC16` expression is the most dispersed (SD log2 TPM 1.061 vs small intestine 0.551, testis 0.353), so a 50 % reduction is only **0.95 SD** in blood but **1.20–2.82 SD** in solid tissues. Only the INTERVAL whole-blood scale yields the excess (2.52×, z = −8.01); every GTEx-v10 tissue scale gives obs/pred **0.56–1.26** with all \|z\| ≤ 1.21 (p ≥ 0.23). θ/d50 (A180G): 252 % (INTERVAL whole blood), 72 % (GTEx whole blood), 56–127 % (tissue scales). GTEx v10: rs113569986 is significant in 45 tissues, **all negative** (no sign flip); whole blood is the smallest (NES −0.199), solid tissues are 2–3× larger; liver and kidney cortex are nominal only (0 significant GTEx eQTLs; significant TXNDC16 eQTL counts: whole blood 147, small intestine 111, pancreas 243, colon 353/163, stomach 193, testis 323, artery tibial 435, liver 0, kidney cortex 0, kidney medulla 0); the whole-blood top variant rs117748435 (NES −0.221, p = 1.9×10⁻⁹) is a D′ = 1 proxy of E486K (r = 0.58). A180G shows a small opposite-sign (+) tissue eQTL signal (artery tibial NES +0.292, P = 1.6×10⁻⁵; small intestine +0.319, p = 0.037; testis +0.326, p = 0.012) — possibly feedback [inference].

#### 3.13.3 What survives: the relative ratio, complete independence and the Trx2 bridge [DB][calc]

**Table 19. Within-cohort relative ratios (the SD unit cancels) and A180G–T186P independence.**

| Variant | CLSA | GCKD plasma | GCKD urine 5-BT | Yang EUR | Pooled (95 % CI) | Q (p) |
|---|---|---|---|---|---|---|
| **A180G** | 3.71 ± 0.50 | 4.28 ± 0.86 | 5.01 ± 3.94 | 2.99 ± 0.75 | **3.72 (3.04–4.54)** | 1.25 (0.53) |
| T186P | 3.74 ± 0.89 | — | — | — | 3.74 (2.34–5.96) (**CLSA only**) | — |
| D564G | 1.72 ± 0.28 | 2.47 ± 0.56 | 3.61 ± 2.94 | 1.61 ± 0.54 | 1.90 (1.49–2.42) | 2.0 (0.38) |
| E486K | 1.22 ± 0.18 | 1.51 ± 0.31 | 1.66 ± 1.34 | 1.18 ± 0.31 | 1.29 (1.04–1.59) | 0.8 (0.67) |

Absolute β values are 5–10× heterogeneous across cohorts (A180G Q = 659.3, df 4, p = 2.3×10⁻¹⁴¹, I² = 99.4 %; D564G Q = 157.9, I² = 97.5 %; T186P Q = 0.7, p = 0.40 — consistent across CLSA and METSIM; E486K Q = 244.8, I² = 98.4 %; eQTL Q = 53.1, I² = 94.4 %); the ratio removes that scale. The A180G ratio is pooled over three cohorts (CLSA, GCKD plasma, Yang EUR; log-scale IVW; Q = 1.25, df 2, p = 0.534; the within-cohort SE via the delta method omits the covariance between the two effects); **T186P is CLSA-only**, so the full A180G·T186P·D564G ranking is not multi-cohort replicated. [v1.4.0 raw precision] 1000G phased (EUR n = 1,050 haplotypes): **A180G–T186P r = −0.010, r² = 0.00010, D′ = −1.000**, haplotypes [11, 10, 01, 00] = [0, 27, 4, 1,019]; ALL 5,180 haplotypes r = −0.0038, r² = 1.4×10⁻⁵, [0, 75, 5, 5,100] — **zero co-occurrence** (expected 0.07 under independence; P(0) = 0.93). D′ = −1 is a rarity artefact (T186P f = 0.1 %). Conditional GWAS: T186P | A180G **z = −5.12** (p = 3.1×10⁻⁷), conditional β unchanged (−0.907); A180G | T186P z = −20.03 → two independent signals. E486K is in LD with A180G (EUR r = 0.355, r² = 0.126, D′ = 1) and with rs113569986 (r = 0.574, r² = 0.329).

**Table 20. Trx2 vs Trx5 domain asymmetry (20 AF3 models; WT 5-model BSA; Deep MSA n = 9,560).**

| Domain | Res | MSA cons % (gap %) | ≥80 % pos | pLDDT | WT RMSD (Å) | ERFAD iface models /20 | iface res | ERFAD BSA (Å²) | SASA/res (Å²) | hydrophobic | charged | disulfide |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Trx1 | 103 | 55.0 (94.6) | 21 | 79.4 | 0.262 | 13 | 2.65 ± 2.30 | 77 ± 74 | 57 | 0.228 | 0.466 | C57–C66 |
| **Trx2** | 120 | **52.5 (93.8)** | 22 | 85.2 | **0.213** | 15 | 4.85 ± 3.87 | **183 ± 165** | **46** | **0.335** | **0.334** | **C189–C199** |
| Trx3 | 91 | 52.2 (94.2) | 14 | 83.4 | 0.122 | 2 | 0.10 ± 0.31 | 0 | 56 | 0.258 | 0.381 | none |
| linker1 | 52 | 36.5 (89.9) | 1 | 71.7 | 4.551 | 20 | 16.15 ± 0.67 | 785 ± 13 | 95 | 0.222 | 0.588 | none |
| Trx4 | 100 | 27.9 (11.6) | 8 | 93.3 | 0.093 | 20 | 22.55 ± 0.94 | 934 ± 16 | 49 | 0.316 | 0.350 | C422–C429 |
| linker2 | 39 | 28.0 (77.3) | 0 | 88.2 | 0.109 | 0 | 0 | 0 | 44 | 0.290 | 0.358 | none |
| **Trx5** | 190 | **35.7 (88.2)** | 12 | 87.6 | **0.416** | **20** | **23.1 ± 0.85** | **799 ± 15** | 53 | 0.283 | 0.352 | none (C637 lone) |
| Cterm | 103 | 52.2 (96.8) | 18 | 52.3 | 18.786 | 20 | 24.3 ± 4.82 | 1,314 ± 172 | 126 | 0.274 | 0.446 | none |

Pairwise domain BSA (WT 5 models, Å²; ± = within-seed diffusion jitter): **Trx1–Trx2 1,334 ± 13**, **Trx2–Trx3 1,053 ± 25**, Trx3–linker1 1,256 ± 68, Trx4–linker1 1,036 ± 11, Trx4–linker2 831 ± 19, Trx4–Trx5 547 ± 9, **linker2–Trx5 2,789 ± 28**, Cterm–Trx5 1,239 ± 13, Cterm–Trx2 710 ± 511; **Trx1–Trx3 direct contact 0/20 models** in this static, single-seed model set — Trx2 is the only domain contacting both Trx1 and Trx3 in these models (observed-model feature; intra-block PAE Trx1→Trx3 15.2 Å, Trx3→Trx1 13.8 Å, while PAE-to-ERFAD is Trx1 29.5 / Trx2 28.8 Å, low confidence — the 0/20 absence reflects model placement uncertainty and is not proof of biological absence; all ± are within-seed diffusion jitter, seed 1356536054). Trx5 is a terminal domain (no contact with the Trx1–3 core), yet it carries the ERFAD interface (20/20 models, 799 ± 15 Å²), while the Trx2–ERFAD contact is weak (15/20 models, 183 ± 165 Å²; WT 5: one 0, one 16.7). Conservation is similar in depth (gap 93.8 % vs 88.2 %) and higher in Trx2 (52.5 % vs 35.7 %; ≥80 % positions 22 vs 12); Trx2 carries the conserved disulfide Cys189–Cys199 (2.03–2.10 Å, conserved 97.3/97.8 %) and is the most buried thioredoxin domain (46 Å² per residue; hydrophobic SASA 0.335 highest, charged 0.334 lowest), whereas Trx5 is the largest and most exposed (total SASA 10,134 Å²) and the most flexible WT domain (within-run Cα RMSD 0.416 vs 0.213 Å; pLDDT 87.6 vs 85.2 — flexibility is not low confidence). N-glycosylation sequons occur only at N375, N433 (Trx4), N475 (linker2) and N774 (Cterm); none is in Trx2 or Trx5, and none lies within 3 residues of variants 153/159/537 (T186P creates or removes no sequon). The static AF3 structural change is **anti-correlated** with effect size: D564G has the only large local change (§3.12.2), A180G almost none.

#### 3.13.4 Hypothesis re-adjudication (H1–H4) and what remains [inference]

**Table 21. Hypothesis re-adjudication after the v1.3.0 stress test.**

| Hypothesis | Claim | Verdict | Key evidence for | Key evidence against |
|---|---|---|---|---|
| **H1** | Trx2 dominant-negative / co-ERAD degradation of ERFAD | **Possible but no longer necessary — evidence most weakened** | Excess only under the INTERVAL whole-blood scale (A180G 2.4–2.5×, z = −7.8/−2.8); Trx2 is the Trx1–Trx3 core bridge; ERFAD face (Trx4/Trx5/Cterm) intact; LoF-tolerant gene | Excess vanishes under GTEx whole blood (z = +1.25), tissue d50 (all \|z\| ≤ 1.21) and random-effects slope (z = −0.96, p = 0.34); A180G no AF3 motion; Trx2–ERFAD contact weak (183 Å²); no co-IP/ERAD evidence |
| **H2** | Tissue/eQTL scale illusion — the whole-blood INTERVAL anchor overstates expression loss | **Not established — the eQTL scale is unidentifiable from these data** | GTEx v10 whole-blood eQTL 3.5× smaller (z = 9.56) → slope 1.32 → prediction −1.32 > observed; d50 1.2–2.8 SD in solid tissue; obs/pred 0.56–1.26, all non-significant; slope I² = 97 %; absolute β I² 99 % | INTERVAL (−0.6446) vs GTEx v10 whole blood (−0.1840) differ 3.5-fold — unresolved data-quality question; whichever scale is wrong decides the "paradox"; which tissue makes 6-BT is unknown; liver/kidney eQTLs nominal only; d50 is an empirical-TPM approximation |
| **H3** | D564G partial loss of function (hypomorph) | **Partially supported** — direct activity needed | D564G β = 46 % of A180G; ratio 1.90 vs 3.72 across cohorts; only large local AF3 fingerprint (pLDDT −3.92, 1.39 Å) | No residual-activity measurement; A180G/T186P θ/d50 0.56–1.27 indistinguishable from complete loss |
| **H4** | Trx2-specific chaperone/substrate binding or ER-escape defect | **Unsupported (untestable)** | T186 partly exposed, A180 buried; Trx2 hydrophobic surface patch (0.335); T186P φ/ψ fingerprint; Trx2 core bridge | No known pocket/substrate/chaperone (NPB-29 docking ipTM 0.16); T186P conservation 17.4 %, AlphaMissense 0.118; no sequon; DKEL-independent |

**What remains.** The scale-invariant result is the within-cohort ratio: **A180G/rs113569986 = 3.72 (95 % CI 3.04–4.54; Q = 1.25, p = 0.53)**, replicated across CLSA, GCKD plasma and Yang EUR — the primary surviving finding; **T186P 3.74 (2.34–5.96) is CLSA-only**, so the full A180G·T186P·D564G ranking is not multi-cohort replicated; D564G 1.90 (1.49–2.42) and E486K 1.29 (1.04–1.59) are multi-cohort. Candidate explanations: (i) A180G·T186P act through the Trx2 core/turn on stability or complex amount by ≥2× (H1 variant); (ii) the tissue d50 of 1.2–2.8 SD suffices to explain a −0.9 SD effect (H2); (iii) D564G is a partial loss of function (H3). None is settled by the present data — CHX chase, ERFAD co-IP and cellular 6-BT LC-MS/MS (E1–E4) remain the decisive experiments. **Honest limits of §3.13.** The eQTL scale is unidentifiable from these data: INTERVAL (−0.6446 ± 0.0269) and GTEx v10 whole blood (−0.1840 ± 0.0400) differ 3.5-fold (z = 9.56) — an unresolved data-quality question [unverified], so neither H1 nor H2 can be adjudicated on absolute-scale predictions. Because the INTERVAL scale is the one that creates the 3.7× excess and it is the scale most discrepant with GTEx, the excess cannot be taken at face value; but GTEx is not thereby proven correct. d50 is an empirical inverse-normal approximation on raw TPM; covariate-adjusted eQTL residual SD would make d50 larger, so the null conclusion is conservative [inference]. The 6-BT-producing tissue is not established, FOXRED2 expression returned no GTEx v10 rows (co-expression not tested), and T186P LD power is limited (5 phased haplotypes; binomial 95 % upper bound ≈52 %), so its independence rests on the conditional GWAS (z = −5.12). E486K (a coding variant) is not a pure eQTL slope. AF3 models are static (no ΔΔG) and single-seed (within-seed diffusion jitter). EAS validation remains impossible.

**Figure 5** (fig5_paradox_falsification.png) — **the 3.7× paradox stress-test.** (A) Full-loss prediction (−s·d50) per scale vs observed A180G (−0.902 ± 0.045; yellow band = 95 % CI): only the INTERVAL whole-blood row (red) exceeds the observation (obs/pred 2.52, z = −8.01); GTEx v10 whole blood 0.72×; the eight tissue scales 0.56–1.26×; random-effects slope 1.43× (z = −0.96). (B) Slope heterogeneity and eQTL source: slope 0.377 (95 % CI 0.279–0.474) from INTERVAL rs113569986 vs 0.960 (0.782–1.138) from rs7155490 (E486K) — difference z = 5.64, p = 1.7×10⁻⁸, I² = 97 %; the same rs113569986 in GTEx v10 whole blood (open square, β = −0.184) implies slope 1.32 (3.5× disagreement, z = 9.6); red triangles mark the d50 scale points. (C) Domain-wise ERFAD-interface BSA and adjacent-domain BSA: Trx2 is a weakly ERFAD-contacting core bridge in these static, single-seed models (Trx1–Trx2 1,334 Å², Trx2–Trx3 1,053 Å², Trx1–Trx3 0/20; ± = within-seed diffusion jitter), Trx5 a terminal domain (linker2–Trx5 2,789 Å²). (D) Deep-MSA conservation, WT within-run Cα RMSD and pLDDT per domain: Trx2 52.5 %, 0.213 Å vs Trx5 35.7 %, 0.416 Å.

---

## 4. Discussion

**One axis, several roads.** Genetics says a lower amount of functional ERp90 lowers 6-BT; structure says the three coding variants damage the fold (A180, D564) or a turn (T186) without touching catalysis or the binding interface. That convergence makes M1 the most parsimonious mechanism and rules out a direct catalytic/interface story.

**v1.4.0 — the paradox shrinks to a scale, but the scale is unresolved.** The 3.7× excess of §3.11 depended on one anchor (INTERVAL whole-blood eQTL, slope 0.377) and on the whole-blood SD unit (β_exp = −1 SD). Using the same variant in GTEx v10 whole blood (3.5× smaller), the tissue-specific d50 yardsticks (0.95 SD in blood, 1.2–2.8 SD in solid tissues), or the random-effects slope across two eQTL variants (0.663 ± 0.292), the observed A180G effect is what complete loss of one allele predicts (obs/pred 0.56–1.26; all |z| ≤ 1.21). A dominant-negative/co-ERAD mechanism (H1) is therefore no longer *required* by the data, although it is not excluded — and because INTERVAL and GTEx v10 whole blood disagree 3.5-fold on the same variant (z = 9.56), the eQTL scale is unidentifiable from these data and neither H1 nor H2 can be declared the winner. What survives is scale-invariant: the within-cohort relative ratio — A180G/rs113569986 = 3.72 (95 % CI 3.04–4.54; Q = 1.25, p = 0.53; CLSA, GCKD plasma, Yang EUR; T186P 3.74 is CLSA-only) — the complete independence of A180G and T186P (r² = 0.0001; conditional z = −5.12), and a static-model structural asymmetry: Trx2 contacts both Trx1 and Trx3 (20/20 models each; Trx1–Trx3 0/20; ± = within-seed diffusion jitter, single seed 1356536054; PAE-to-ERFAD Trx1 29.5 / Trx2 28.8 Å, low confidence), whereas Trx5 is a flexible terminal domain that carries the ERFAD interface. Any mechanism must satisfy these constraints; the scale test shows that the magnitude of the A180G effect does not by itself demand a trans-acting amplification.

**Why predictors look benign.** Ala180Gly and Asp564Gly are common (2–3 %), with hundreds of homozygotes, and are absent from ClinVar. Pathogenicity-trained predictors therefore score them as weak or ambiguous. That is the expected behaviour for a quantitative-trait variant — and is exactly why AlphaMissense/REVEL must not be used as evidence that "there is no risk". The conservation spectrum (Ala 93.4 % with Gly 0.3 %; Asp 48 % with Gly 1.2 %) is a far better functional readout for a core residue.

**Thr186Pro is the heterodox signal.** It is poorly conserved (17.4 %), Ser is tolerated (4.5 %), and every predictor calls it benign — yet it has the largest effect. Two readings: (i) a proline in a turn between helix H144–156 and β-strand E161–165 distorts the local geometry more than sequence statistics suggest (φ-restriction, loss of OG1/CG2) — the same-seed AF3 T186P models do show the expected φ/ψ shift (φ159 −99.1 → −78.3°, ψ159 −37.1 → −23.4°, ψ158 −21.7 → −51.4°) with residue 159 Cα moving 0.40 Å (§3.12.3); (ii) it acts by another route, perhaps related to the same dominant-negative mechanism. The E5 and E3 experiments separate these.

**What would falsify M1.** If CHX-chase and Tm/SEC show normal half-life and stability for the three variants, or if a variant behaves like wild-type in a cellular 6-BT assay, then M1 falls and a non-structural mechanism (M3/M4 or an unknown one) must be sought.

**Honest limits.** The AF3 model is a single static prediction; it lacks hydrogens; it does not give ΔΔG; and the Trx2–ERFAD contact is low-confidence (4/10 models in v1.0–1.2; 15/20 with BSA 183 ± 165 Å² in v1.3.0 §3.13). The holo-complex may not represent the relevant tissue or a chaperone-bound state. eQTL data are whole-blood; tissue-specific effect sizes are now estimated (§3.13) but the 6-BT-producing tissue is unknown, and the cause of the 3.5× INTERVAL–GTEx whole-blood eQTL discrepancy (z = 9.6) is unidentified. d50 is an empirical-TPM approximation; FOXRED2 expression was absent from GTEx v10 (co-expression not tested). EAS validation is impossible for D564G/T186P (0 % in gnomAD EAS).

---

## 5. Proposed wet-lab experiments E1–E7

**Table 9. Decisive experiments.**

| # | Design | Tests | Why decisive |
|---|---|---|---|
| **E1** | CHX chase + Western (HEK293/HepG2; ERp90 WT, A180G, T186P, D564G, E486K; ± MG132 / ERAD inhibitor such as kifunensine) | M1 (half-life, degradation route) | turns the static stability proxy into a number |
| **E2** | CD/DSF (nanoDSF) Tm and SEC of purified recombinant ERp90 domain or full-length, ± ERFAD | M1 vs M2 | separates folding stability from complex formation |
| **E3** | co-IP (ERFAD–ERp90 variants) with quantitative WB of ERFAD upon variant co-expression | M2 + §3.11(a) dominant-negative/co-ERAD | the core test of the "dead complex" hypothesis |
| **E4** | cellular 6-BT by LC-MS/MS (WT vs variants) with matched expression quantification | genetics → cell mechanism | does variant ERp90 itself reproduce the 6-BT drop? |
| **E5** | T186P-specific: turn 157–160 substitutions (P/A/V) and β-strand E161–165 compensatory mutants | why T186P is strong | local geometry vs other mechanism |
| **E6** | domain-wise ERFAD binding: Trx2 alone, Trx4–5 alone, full-length | which domain is needed for ERFAD binding | tests the low-confidence Trx2 contact |
| **E7** | AF3 variant inputs: **05 A180G, 06 D564G, 07 T186P completed and analysed (20 models, §3.12)**; 08 A180G+D564G, 09 A180G+T186P (seed 1356536054) prepared, not submitted | hypothesis generation | which loop/domain is destabilised (D564G: pLDDT −3.9, turn 534–544 shift; T186P: φ/ψ + turn 155–163 shift; A180G: Cβ loss only) |

---

## 6. Limitations and [unverified] items

- **ΔΔG, half-life, abundance, complex amount** — all unmeasured; this work provides static proxies only.
- **AF3 static-geometry limit** — the 20-model same-seed trio (§3.12; WT, A180G, D564G, T186P × 5) keeps the global fold, ERFAD–ERp90 interface, gate and FAD–NADPH geometry and has_clash = 0 in all models, while giving three local fingerprints: D564G pLDDT at B:537 Cα −3.92 ± 0.20 with turn 534–544 shift (turn Cα RMSD 0.554 Å; 537 Cα 1.39 Å); T186P φ159 −99.1 → −78.3°, ψ158 −21.7 → −51.4° with residue 159 Cα 0.40 Å (turn 155–163 RMSD 0.186 Å); A180G only the deleted Cβ (153 Cα 0.14 Å; H144–156 0.087 Å). AF3 reports no ΔΔG, so these fingerprints neither confirm nor refute M1; inputs 08–09 remain unsubmitted.
- **H-bond angles** — no hydrogens in AF3 coordinates; distance-based candidates only.
- **Cavity volume** — grid flood-fill found no sealed dry cavity; reported [unverified].
- **Simplified DSSP** — idealised-hydrogen Kabsch–Sander implementation; ±1 residue differences vs canonical DSSP are possible.
- **Trx2–ERFAD contact** — only 4/10 models in v1.0–1.2 (PAE ~29); in the 20-model analysis 15/20 models but only 4.85 ± 3.87 residues and ERp90-side BSA 183 ± 165 Å² (WT 5: one 0, one 16.7) → weak, low-confidence.
- **T186P mechanism** — unresolved; candidates in §3.11 and §3.13 (H1–H4).
- **The 3.7× excess is not robust to eQTL scale (v1.3.0 §3.13)** — it holds only under the INTERVAL whole-blood anchor (β_exp −0.645, slope 0.377) and the assumption "complete loss = −1 SD". GTEx v10 whole blood for the same variant is 3.5× smaller (−0.184 ± 0.040; z = 9.56) and the cause of that between-study difference is unknown [unverified]. Tissue d50 is an empirical inverse-normal approximation on GTEx v10 TPM; the 6-BT-producing tissue is not established. FOXRED2 expression returned no GTEx v10 rows, so co-expression was not tested. T186P LD power is limited (5 phased haplotypes).
- **pQTL** — no credible set in Open Targets (Paper 2); not re-queried → [unverified].
- **EAS validation** — D564G and T186P are effectively absent in EAS (gnomADg EAS 0 %).
- **Predictor semantics** — AlphaMissense/REVEL score disease pathogenicity; low scores ≠ no quantitative-trait effect.
- **Nomenclature consequences** — updating Figure/Table labels in Papers 1–2 is outside this preprint.

---

## 7. Reproducibility and data/code availability

All numbers in this manuscript are in `results/verified_numbers.json`, `results/summary_tables.md` and the CSV tables, and are rebuilt by
`python3 scripts/build_results.py`; figures are rebuilt by `python3 scripts/make_figures.py` (numpy + matplotlib, 300 dpi).
The same-seed WT-vs-A180G AF3 comparison is produced by `python3 scripts/analyze_af3_a180g.py` → `results/af3_a180g_comparison.json` / `.csv`
(plus `af3_a180g_summary.csv`, `af3_a180g_matched_pairs.csv`), reading the WT (`../af3`) and A180G (`../af3_a180g`) model 0–4 mmCIF and
summary-confidence JSON files (default resolution: `research/erfad-6bt/af3` and `research/erfad-6bt/af3_a180g`; override with `--wt-dir` / `--mut-dir`). The integrated 20-model trio comparison is produced by `python3 scripts/analyze_af3_trio.py` → `results/af3_trio_comparison.json` / `.csv`, `af3_trio_summary.csv`, `af3_trio_twenty_models.csv`, reading WT (`../af3`), A180G (`../af3_a180g`), D564G (`../af3_d564g`) and T186P (`../af3_t186p`) model 0–4 files (override with `--wt-dir` / `--a180g-dir` / `--d564g-dir` / `--t186p-dir`); `python3 scripts/make_figures.py` now also draws Figure 4 (`figures/fig4_af3_trio_fingerprints.png`). The v1.3.0 paradox stress-test (§3.13) is reproduced by `scripts/paradox/` — `compute_stats.py`, `compute_stats2.py`, `analyze_domains.py`, `analyze_bsa.py`, `analyze_seq_domains.py`, `make_figure.py` (run from the source working tree `research/erfad-6bt/paradox-trx2-vs-trx5/`), curated by `python3 scripts/paradox/build_paradox_summary.py` → `results/paradox_summary.json`, `results/paradox_tissue_models.csv`, `results/paradox_ratios.csv`, `results/paradox_ld_phased.csv`, `results/paradox_slopes.csv`, `figures/fig5_paradox_falsification.png`.
Upstream scripts (`structlib.py`, `analyze_structure.py`, `analyze_msa.py`, `analyze_paths.py`, `analyze_extras.py`, `analyze_cavity.py`,
`fetch_dbs.py`) are shipped unchanged and expect the AF3 model/MSA files in the Paper 1 working tree. Raw AF3 mmCIF/A3M files
(hundreds of MB) and full API responses are **not** redistributed; `results/db/` holds the key slices. External endpoints and
accessed dates are listed in `README.md` and `NOTICE.md`. AlphaFold Server outputs remain subject to the AlphaFold Server Output
Terms of Use (`terms_of_use.md`).

---

## 8. References

1. Anthropic. Claude Conjectures — Conjecture #292, "Human ERFAD, a flavoprotein known for its role in protein degradation, may also brominate tryptophan." Version 1, 17 Dec 2026. <https://conjectures.claude.com/genome-gazing/292>
2. Gilboda (@gilboda1), Ph.D. ERFAD–ERp90–FAD–NADPH holo complex at Claude Conjecture #292: AlphaFold 3 structure, conservation and the ERO1A–TXNDC16 LD check. v1.3.0, Zenodo, 2026. **doi:10.5281/zenodo.25646247** (Concept DOI: 10.5281/zenodo.25646246).
3. Riemer J, Hansen HG, Appenzeller-Herzog C, Johansson L, Ellgaard L. Identification of the PDI-family member ERp90 as an interaction partner of ERFAD. *PLoS One* 2011;6:e17037. doi:10.1371/journal.pone.0017037
4. UniProt Consortium. TXNDC16 (Q9P2K2), FOXRED2 (Q8IWF2). <https://www.uniprot.org/uniprotkb/Q9P2K2> (accessed 2026-12-26).
5. Gilboda (@gilboda1), Ph.D. Genetic Dissection of the 14q22.1 (TXNDC16–ERO1A) Locus for Human 6-Bromotryptophan: Conditional Regression, eQTL Colocalization, and Trans-Ancestry Design. v1.0.0, Zenodo, 2026. **doi:10.5281/zenodo.25647942** (Concept DOI: 10.5281/zenodo.25647941).
6. Rodrigues LF. Independent 3D structural, evolutionary, and secretome audit of human ERFAD (FOXRED2) and ERp90 (TXNDC16) as a candidate tryptophan 6-brominase. Zenodo, 23 Dec 2026. doi:10.5281/zenodo.25575661
7. Abramson J, Adler J, Dunger J, et al. Accurate structure prediction of biomolecular interactions with AlphaFold 3. *Nature* 2024;630:493–500. doi:10.1038/s41586-024-07487-w
8. Kabsch W, Sander C. Dictionary of protein secondary structure: pattern recognition of hydrogen-bonded and geometrical features. *Biopolymers* 1983;22:2577–2637. doi:10.1002/bip.360221211
9. Shrake A, Rupley JA. Environment and exposure to solvent of protein atoms. *J Mol Biol* 1973;79:351–371. doi:10.1016/0022-2836(73)90011-9
10. Tien MZ, Meyer AG, Sydykova DK, Spielman SJ, Wilke CO. Maximum allowed solvent accessibilities of residues in proteins. *PLoS One* 2013;8:e80635. doi:10.1371/journal.pone.0080635
11. McLaren W, Gil L, Hunt SE, et al. The Ensembl Variant Effect Predictor. *Genome Biol* 2016;17:122. doi:10.1186/s13059-016-0974-4
12. Schubach M, Maass T, Nazaretyan L, Röner S, Kircher M. CADD v1.7: using protein language models, regulatory CNNs and other nucleotide-level scores to improve genome-wide variant predictions. *Nucleic Acids Res* 2024;52:D1143–D1154. doi:10.1093/nar/gkad989
13. Ioannidis NM, Rothstein JH, Pejaver V, et al. REVEL: an ensemble method for predicting the pathogenicity of rare missense variants. *Am J Hum Genet* 2016;99:877–885. doi:10.1016/j.ajhg.2016.08.016
14. Cheng J, Novati G, Pan J, et al. Accurate proteome-wide missense variant effect prediction with AlphaMissense. *Science* 2023;381:eadg7492. doi:10.1126/science.adg7492
15. Chen S, Francioli LC, Goodrich JK, et al. A genomic mutational constraint map using variation in 76,156 human genomes. *Nature* 2024;625:92–100. doi:10.1038/s41586-023-06792-8
16. Landrum MJ, Lee JM, Benson M, et al. ClinVar: improving access to variant interpretations and supporting evidence. *Nucleic Acids Res* 2018;46:D1062–D1067. doi:10.1093/nar/gkx1153
17. GTEx Consortium. The GTEx Consortium atlas of genetic regulatory effects across human tissues. *Science* 2020;369:1318–1330. doi:10.1126/science.aaz1776
18. Jumper J, Evans R, Pritzel A, et al. Highly accurate protein structure prediction with AlphaFold. *Nature* 2021;596:583–589. doi:10.1038/s41586-021-03819-2
19. Paysan-Lafosse T, Blum M, Chuguransky S, et al. InterPro in 2022. *Nucleic Acids Res* 2023;51:D418–D427. doi:10.1093/nar/gkac993
20. Mistry J, Chuguransky S, Williams L, et al. Pfam: The protein families database in 2021. *Nucleic Acids Res* 2021;49:D412–D419. doi:10.1093/nar/gkaa913
21. Kerimov N, Hayhurst JD, Peikova K, et al. A compendium of uniformly processed human gene expression and splicing quantitative trait loci. *Nat Genet* 2021;53:1290–1299. doi:10.1038/s41588-021-00924-w
22. Byrska-Bishop M, Evani US, Zhao X, et al. High-coverage whole-genome sequencing of the expanded 1000 Genomes Project cohort including 602 trios. *Cell* 2022;185:3426–3440.e19. doi:10.1016/j.cell.2022.08.004
23. DerSimonian R, Laird N. Meta-analysis in clinical trials. *Control Clin Trials* 1986;7:177–188. doi:10.1016/0197-2456(86)90046-2
24. GTEx Portal API v2 (singleTissueEqtl, geneExpression, medianGeneExpression). <https://gtexportal.org/api/v2/> (accessed 2026-12-26).

---

## Appendix. Document metadata and version history

| Item | Value |
|---|---|
| Title | Structural and Evolutionary Dissection of the ERp90 (TXNDC16) 6-Bromotryptophan GWAS Variants: Folding/Stability Loss Converges on a Dosage Axis |
| Author | Gilboda (@gilboda1), Ph.D. · ORCID [0009-0007-7658-6561](https://orcid.org/0009-0007-7658-6561) |
| Version | 1.4.0 |
| **업데이트** | **2026-12-30 22:35 KST** |
| Data timestamp | 2026-12-26 14:25–15:45 KST (structure + DB; WT models); A180G AF3 run (seed 1356536054) downloaded 2026-12-26 15:43 KST; D564G and T186P AF3 runs (seed 1356536054) received 2026-12-26 (KST); v1.3.0 paradox data 17:15–17:45 KST (GTEx Portal API v2; eQTL Catalogue r8; 1000G phased); data cut-off 2026-12-26 |
| Series | Paper 1: 10.5281/zenodo.25646247 (v1.3.0; Concept 10.5281/zenodo.25646246) · Paper 2: 10.5281/zenodo.25647942 (v1.0.0; Concept 10.5281/zenodo.25647941) · Paper 3: Concept DOI 10.5281/zenodo.25649770 (v1.2.0 version DOI 10.5281/zenodo.25650617; v1.0.0 version DOI 10.5281/zenodo.25649771; v1.3.0 version DOI 10.5281/zenodo.25652888) |
| Licence | Manuscript, tables, figures: CC BY 4.0 · Code: MIT · AlphaFold Server output: AlphaFold Server Output Terms of Use |
| Status | Computational preprint — not peer reviewed; no wet-lab data; not medical advice |

**Errata v1.4.0 — 전 → 후 값 · 결론 변경 여부 (없음 / 있음) — what changed from v1.3.0**

| # | 항목 | 전 → 후 값 (v1.3.0 → v1.4.0) | 결론 변경 여부 (없음 / 있음) | 근거 |
|---|---|---|---|---|
| 1 | eQTL scale / H2 | "H2 (tissue/eQTL scale illusion) is the leading explanation"; "the paradox is a choice of scale" → **not established — the eQTL scale is unidentifiable from these data** (INTERVAL −0.6446 ± 0.0269 vs GTEx v10 whole blood −0.1840 ± 0.0400, 3.5×, z = 9.56, p = 1.2×10⁻²¹ — unresolved data-quality question) | **있음** (H2 최우선 철회 → 미확립) | Same variant, two whole-blood eQTL studies; neither proven correct |
| 2 | Primary surviving finding | ratio 3.71 (3.04–4.52), Q = 1.4, p = 0.50 (rounded inputs) → **within-cohort ratio 3.72 (95 % CI 3.04–4.54; Q = 1.25, df 2, p = 0.534)** (3.71586; raw-precision IVW of CLSA + GCKD plasma + Yang EUR); within-cohort SE omits the covariance between the two effects | 없음 (반올림 수준 정밀화) | Unrounded GWAS extracts (Paper 2 `data/extracts/*.tsv.gz`); `compute_stats.py` now reads them if present |
| 3 | T186P ratio | "3.74" presented alongside the multi-cohort ratios → **3.74 (2.34–5.96) is CLSA-only**; full A180G·T186P·D564G ranking not multi-cohort replicated | **있음** (다코호트 검증 범위 한정) | `results/paradox_summary.json → within_cohort_ratios.T186P.cohorts_used = ["CLSA"]` |
| 4 | Other raw-precision values | 0.9592 (0.0911); Δslope z 5.62, p 1.95×10⁻⁸; Q 31.54; 0.6629 ± 0.2913; τ 0.405; cohort Q 659.2 / 159.3 / 245.1 / 53.6; ratio cohorts 4.29 / 5.05 / 2.97; D564G Q 2.0 (0.36); E486K Q 0.9 (0.65) → 0.9599 (0.0907); z 5.64, p 1.67×10⁻⁸; Q 31.85; 0.6633 ± 0.2916; τ 0.4059; 659.3 / 157.9 / 244.8 / 53.1; 4.28 / 5.01 / 2.99; 2.0 (0.377); 0.8 (0.667) | 없음 (반올림 수준 ≤0.3 %) | rounding-level (≤0.3 %) |
| 5 | Single seed ± | "mean ± SD" without seed label → all 20 models = 4 conditions × 5 diffusion samples of **one seed (1356536054)**; every ± is **within-seed diffusion jitter, not an inter-seed SE** | **있음** (불확실성 해석 정정) | `af3_inputs/05–09` all modelSeeds `[1356536054]` |
| 6 | Trx1–Trx3 0/20 | "Trx2 is the sole bridge / sole Trx1–Trx3 core bridge" → static-model observation only: intra-block PAE Trx1→Trx3 **15.2 Å**, Trx3→Trx1 **13.8 Å**; PAE-to-ERFAD Trx1 **29.5** / Trx2 **28.8 Å** (low confidence) → 0/20 absence reflects model placement uncertainty, not biological absence | **있음** (생물학적 결론 한정) | `results/path_analysis.json → domain_pae_mean` |

**Version history**

| Date (KST) | Version | Content | Verification |
|---|---|---|---|
| 2026-12-26 15:30 | v1.0.0 (first edition) | Numbering/domain verification; nomenclature corrections (Thr186Pro, Glu486Lys); distance corrections (52.3/60.5/78.9 Å; 27.63 Å); SASA/DSSP/pLDDT/neighbours; distance map; static steric proxies; interface/PAE/contact-path analysis; Deep-MSA conservation and substitution spectra (n = 9,560 / 18,277); VEP predictors; gnomAD v4 frequencies/constraint; ClinVar/Europe PMC; dosage axis; M1–M5 verdict; effect-size paradox; E1–E7; AF3 variant inputs 05–09 (prepared) | [DB], [calc], [lit], [inference], [unverified] |
| 2026-12-26 16:30 | **v1.1.0** | **New §3.12 AF3 Validation of ERp90 p.Ala180Gly (Same-Seed 1356536054)**: completed A180G AF3 run (models 0–4) vs WT models 0–4 — B:111 Val minimum distance (3.59 ± 0.03 → 4.71 ± 0.06 Å; pair Δ +1.12 ± 0.03 Å; model_0 3.54 → 4.62 Å), WT Cβ-deleted control 4.96 ± 0.03 Å, Val111 backbone/side-chain motion ≤0.16 Å (χ1 unchanged), pLDDT, contacts ≤5 Å, ERFAD↔ERp90 interface counts, Cα RMSD (ERp90, ERFAD, Trx2, H144–156) with ensemble-heterogeneity control, gate Ile79–Phe398, FAD(N5)–NADPH(C4N); Tables 10–12; new `scripts/analyze_af3_a180g.py` + `results/af3_a180g_comparison.json/.csv`, `af3_a180g_summary.csv`, `af3_a180g_matched_pairs.csv`; honest AF3 ΔΔG limitation; E7 and limitations updated; verified_numbers.json v1.1.0 | [calc], [inference], [unverified] |
| 2026-12-26 17:30 KST | **v1.2.0** | **20-model AF3 trio (same seed 1356536054): WT 5 + A180G 5 + D564G 5 + T186P 5.** New §3.12 integrated (3.12.1 A180G unchanged; 3.12.2 D564G: pLDDT 537 CA 86.04 → 82.12, Δ −3.92 ± 0.20; Tyr533 OH–537 2.54 → 3.41 Å vs OD1/OD2-removed control 3.27 Å and backbone-only control 4.78 Å; turn 534–544 Cα RMSD 0.554 ± 0.024 Å, 537 Cα 1.39 ± 0.07 Å; 3.12.3 T186P: IUPAC φ159 −99.1 → −78.3°, ψ159 −37.1 → −23.4°, ψ158 −21.7 → −51.4°; turn 155–163 RMSD 0.186 ± 0.035 Å, 159 Cα 0.40 ± 0.05 Å; pLDDT unchanged; 3.12.4 20-model summary, Figure 4, WT within-run nulls, honest limits), Tables 13–16, new `scripts/analyze_af3_trio.py` + `results/af3_trio_comparison.json/.csv`, `af3_trio_summary.csv`, `af3_trio_twenty_models.csv`, `figures/fig4_af3_trio_fingerprints.png`; official DOI (Concept 10.5281/zenodo.25649770; v1.0.0 Version DOI 10.5281/zenodo.25649771) replacing the placeholder; CITATION.cff 1.2.0; verified_numbers.json v1.2.0 | [calc], [inference], [unverified] |
| 2026-12-26 18:25 KST | **v1.3.0** | **§3.13 The "3.7× paradox" stress-test and the Trx2 bridge (new; §2.6 methods).** Same variant rs113569986: INTERVAL whole blood −0.6446 vs GTEx v10 whole blood −0.1840 ± 0.0400 (3.5× smaller, z = 9.56, p = 1.2×10⁻²¹) → slope 1.319 ± 0.330, full-loss prediction −1.319 ± 0.330 SD, A180G 0.68× (z = +1.25, p = 0.21); two-eQTL slope heterogeneity 0.377 vs 0.959 (z = 5.62, p = 1.95×10⁻⁸, I² = 96.8 %, random-effects 0.663 ± 0.291); tissue d50 0.95–2.82 SD with GTEx-v10 tissue eQTLs → obs/pred 0.56–1.26 (all \|z\| ≤ 1.21, p ≥ 0.23; INTERVAL whole blood 2.52× z = −8.01 only); random-effects z = −0.96 (p = 0.34); within-cohort ratio A180G/rs113569986 3.71 (3.04–4.52; Q = 1.4, p = 0.50) replicated across CLSA/GCKD/Yang; A180G–T186P independence r² = 0.00010, 0/5,180 co-occurring haplotypes, conditional z = −5.12; rs113569986 negative in all 45 significant GTEx v10 tissues, E486K = GTEx whole-blood eQTL haplotype (rs117748435, D′ = 1); Trx2 sole Trx1–Trx3 core bridge (Trx1–Trx2 1,334 ± 13, Trx2–Trx3 1,053 ± 25 Å², Trx1–Trx3 0/20; Trx2 vs Trx5: conservation 52.5 % vs 35.7 %, WT RMSD 0.213 vs 0.416 Å, disulfide C189–C199 vs none, ERFAD BSA 183 ± 165 vs 799 ± 15 Å²); H1–H4 re-adjudication (H2 leading, H1 possible but necessity weakened, H3 partial, H4 unsupported); Tables 17–21, Figure 5, `scripts/paradox/` (11 scripts + build_paradox_summary.py), `results/paradox_summary.json`, `results/paradox_*.csv`; v1.2.0 Version DOI 10.5281/zenodo.25650617, CITATION.cff 1.3.0, NOTICE/README live-state wording corrected, verified_numbers.json v1.3.0 | [DB], [calc], [inference], [unverified] |

| 2026-12-30 22:35 KST | **v1.4.0 (errata / reframing)** | **Light-framing correction build; raw-precision recomputation of §3.13 (rounding-level changes only).** (1) eQTL scale / H2 reframed: H2 no longer "leading explanation" — the eQTL scale is unidentifiable from these data (INTERVAL −0.6446 ± 0.0269 vs GTEx v10 whole blood −0.1840 ± 0.0400, 3.5×, z = 9.56); the scale-invariant within-cohort ratio elevated as primary surviving finding: A180G/rs113569986 **3.72 (95 % CI 3.04–4.54; Q = 1.25, df 2, p = 0.534)** from CLSA + GCKD plasma + Yang EUR (v1.3.0 rounded inputs: 3.71 (3.04–4.52), Q = 1.4, p = 0.50); within-cohort SE omits the numerator–denominator covariance; **T186P 3.74 (2.34–5.96) is CLSA-only** — full ranking not multi-cohort replicated. `scripts/paradox/compute_stats.py` re-reads unrounded betas/SEs from Paper 2 extracts when present. (2) Single seed 1356536054 (4 conditions × 5 samples = 20 models): all ± labelled within-seed diffusion jitter, not inter-seed SE. (3) Trx1–Trx3 0/20 softened: intra-block PAE Trx1→Trx3 15.2 / Trx3→Trx1 13.8 Å; PAE-to-ERFAD Trx1 29.5 / Trx2 28.8 Å (low confidence) — model placement uncertainty, not biological proof; "sole bridge" qualified. (4) Raw-precision numbers updated: E486K slope 0.9599 (0.0907); Δslope z = 5.64, p = 1.7×10⁻⁸; IVW Q = 31.9, I² = 96.9 %; RE slope 0.663 ± 0.292 (τ = 0.406); cohort Q A180G 659.3 / D564G 157.9 / E486K 244.8 / eQTL 53.1; A180G ratio cohorts 3.71 / 4.28 / 5.01 / 2.99; D564G Q 2.0 (0.38); E486K Q 0.8 (0.67). | Recomputed; all values reproduced by `scripts/paradox/compute_stats.py` → `compute_stats2.py` → `build_paradox_summary.py` (v1.4.0). |
| 2026-12-26 19:10 KST | **v1.3.0 (metadata update)** | **Official v1.3.0 Version DOI 10.5281/zenodo.25652888 recorded** (Concept DOI 10.5281/zenodo.25649770 unchanged; v1.2.0 Version DOI 10.5281/zenodo.25650617; v1.0.0 Version DOI 10.5281/zenodo.25649771); author ORCID **0009-0007-7658-6561** added to the author line; no scientific number, table, figure or script changed. | [metadata] |

*업데이트: 2026-12-30 22:35 KST*
