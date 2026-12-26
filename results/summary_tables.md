# Curated result tables — ERp90 (TXNDC16) 6-BT variant mechanisms (Paper 3)

Gilboda (@gilboda1), Ph.D. · v1.0.0 · 업데이트: 2026-12-26 15:30 KST

All values are rebuilt from the shipped JSON files by `scripts/build_results.py`. Grades: [DB확인] public DB/API · [자체분석] direct calculation · [추론] interpretation · [미확인] not verified.


## Table 1. Variant numbering and domain [자체분석]

| variant | rsid | UniProt | mature | domain (Pfam) | SS | pLDDT CA | SASA (Å²) | RSA % | side-chain SASA (Å²) |
|---|---|---|---|---|---|---|---|---|---|
| p.Ala180Gly | rs117463339 | 180 | 153 | Trx2 (PF24509) | H | 88.51 | 1.28 | 1.0 | 0.24 |
| p.Thr186Pro | rs141268117 | 186 | 159 | Trx2 (PF24509) | T | 86.3 | 64.46 | 37.5 | 44.57 |
| p.Asp564Gly | rs61744423 | 564 | 537 | Trx5 (PF13848) | T | 85.99 | 59.46 | 30.8 | 51.34 |

## Table 2. Distance map (minimum heavy-atom distance, Å, AF3 model_0) [자체분석]

| target | A180G | T186P | D564G |
|---|---|---|---|
| FAD-C4a | 52.3 | 60.5 | 78.9 |
| FAD any atom | 46.9 | 54.1 | 74.4 |
| NADPH any atom | 34.6 | 39.7 | 81.9 |
| ERFAD nearest atom | 18.75 | 27.9 | 34.3 |
| ERFAD nearest interface residue | 10.8 | 17.1 | 34.1 |
| disulfide C57-C66 | 31.3 | 37.9 | 92.6 |
| disulfide C189-C199 | 16.4 | 9.7 | 106.4 |
| disulfide C422-C429 | 58.8 | 66.0 | 46.1 |
| N-glycosylation N433 | 60.8 | 69.4 | 42.0 |
| DKEL motif (mature 789) | 23.5 | 27.6 | 89.7 |

ERp90 closest atom to FAD-C4a: **Lys97 NZ 27.63 Å** (mature 70; 24.8–29.7 Å across 10 models). ERFAD interface: 95 ERp90 ↔ 86 ERFAD residues (≤4.5 Å). Interface buried area of the three variant residues = 0.0 Å².

## Table 3. Steric/physical proxies [자체분석; static, not ΔΔG]

| variant | atom SASA (Å²) | removed vdW volume (Å³) | polar contacts <3.6 Å | neighbors 6/8/10 Å | conserved ≥80% within 10 Å |
|---|---|---|---|---|---|
| A180G | CB 0.24; O 1.15 | 19.5 | none (CB only) | 14 / 32 / 43 | 13 (8 ≥90%) |
| T186P | OG1 18.9; CG2 25.5; O 16.0 | 33.0 | none (OG1···OG1 T158 3.83 Å) | 10 / 20 / 28 | 5 (3 ≥90%) |
| D564G | OD1 1.88; OD2 26.3; CG 4.7; CB 18.0 | 34.6 | OD1–Tyr533 OH 2.57; OD2–Tyr533 OH 3.39; OD1–Val538 N 3.49 | 8 / 20 / 25 | 0 |

## Table 4. Deep-MSA conservation and substitution spectrum (n = 9,560) [자체분석]

| position | WT | conservation % | gap % | top substitutions (%, count) |
|---|---|---|---|---|
| A180 (mature 153) | Ala | 93.4 | 93.7 | Ala 93.4 · Val 3.8 · Thr 1.0 · Phe 0.5 · Ser 0.3 (2) · Gly 0.3 (2) · Met 0.3 |
| T186 (mature 159) | Thr | 17.4 | 93.9 | Lys 42.1 · Thr 17.4 · Val 10.5 · Ile 5.0 · Ser 4.5 · Ala 4.3 · Gly 0.3; Pro 0.17% (1 seq) |
| D564 (mature 537) | Asp | 48.0 | 84.8 | Asp 48.0 · Glu 13.9 · Ala 7.6 · Leu 7.5 · Ser 4.0 · Thr 3.2 · Gly 1.2 |
| D373 (mature 346, ref) | Asp | 77.7 | 90.8 | Asp 77.7 · Glu 9.1 · Ser 2.6 |
| E486 (mature 459, ref) | Glu | 34.1 | 15.9 | Glu 34.1 · Asp 28.4 · Ala 6.8 · Gln 5.5 · Lys 4.7 |

Paired MSA (n = 18,277) sensitivity: A180 97.8%, T186 25.9%, D564 56.9%.

## Table 5. Predictors (Ensembl VEP REST, ENST00000281741) and gnomAD v4 frequencies [DB확인]

| rsid (allele) | protein | SIFT | PolyPhen-2 | CADD | REVEL | AlphaMissense | SpliceAI | gnomAD exome AF % (hom) |
|---|---|---|---|---|---|---|---|---|
| rs117463339 C | p.Ala180Gly | deleterious 0.00 | probably damaging 0.997 | 25.4 | 0.276 | 0.467 (ambiguous) | 0.0 | 2.786 (669) |
| rs141268117 G | p.Thr186Pro | tolerated 0.05 | benign 0.286 | 17.2 | 0.049 | 0.118 (likely benign) | 0.01 | 0.271 (5) |
| rs61744423 C | p.Asp564Gly | deleterious 0.01 | possibly damaging 0.887 | 27.6 | 0.123 | 0.181 (likely benign) | 0.03 | 2.547 (544) |
| rs7155490 T | p.Glu486Lys | tolerated 0.16 | benign 0.023 | 15.4 | 0.052 | 0.069 (likely benign) | 0.0 | 17.49 (23,624) |
| rs7155490 A (ultra-rare) | p.Glu486Ter | — | — | 34.0 | — | — | — | 9 alleles (6.2e-6) |
| rs141268117 A (ultra-rare) | p.Thr186Ser | tolerated 0.29 | benign 0.005 | 13.9 | 0.034 | 0.080 (likely benign) | — | 3 alleles (2.1e-6) |

TXNDC16 constraint [DB확인]: pLI = 4.5×10⁻²², LOEUF = 1.049, obs/exp LoF = 74/85.6, mis_z = −0.17 → LoF-tolerant. FOXRED2: pLI 1.1×10⁻⁶, LOEUF 0.819 (32/52.5). ClinVar: 0 records for the four variants; TXNDC16 153 records, 0 pathogenic.

## Table 6. Dosage axis and effect-size paradox (CLSA β in SD) [제2편 values]

| signal | protein | class | expression β (whole blood) | 6-BT β (CLSA, SD) | note |
|---|---|---|---|---|---|
| rs117463339 C | p.Ala180Gly | coding (core) | — | -0.902 | GTEx v10 whole blood P=0.71; tibial artery only P=1.6e-5, NES +0.29 |
| rs61744423 C | p.Asp564Gly | coding (buried H-bond) | — | -0.418 | no TXNDC16 eQTL |
| rs113569986 A | intronic (GPR137C); TXNDC16 eQTL lead | expression eQTL | -0.645 | -0.243 | GTEx v10 multi-tissue NES -0.20 to -0.52 |
| rs141268117 G | p.Thr186Pro | coding (turn) | — | -0.907 | no TXNDC16 eQTL |
| rs7155490 T | p.Glu486Lys | common missense | -0.31 | -0.297 | LD-absorbed in CLSA stepwise |

Dosage slope Δ6-BT/Δexpression ≈ 0.38 (0.243/0.645) → a single-allele loss predicts ≈ −0.2 to −0.4 SD. A180G and T186P are 3.7× this expectation; D564G 1.7×.

## Table 7. Mechanistic hypotheses M1–M5 [판정]

| id | mechanism | verdict | key evidence | key counter |
|---|---|---|---|---|
| M1 | Folding / stability / half-life loss (ERAD; reduced holo-complex amount) | most supported (primary hypothesis, with dominant-negative/co-ERAD variant) | A180 fully buried CB (side-chain SASA 0.24 A2, RSA 1.0%, conservation 93.4%, Gly 0.3%); D564 buried OD1-Tyr533 OH H-bond 2.57 A; T186P turn substitution; dosage axis expression->6-BT consistent; LoF-tolerant gene (pLI~0, LOEUF 1.049) | A180G/T186P effect (-0.90/-0.91 SD) is 3-4x the eQTL allele (-0.24 SD); T186P predictors benign; no direct half-life measurement |
| M2 | Reduced ERFAD-ERp90 binding affinity | no structural support | interface 95x86 residues; ERFAD surface 18.75/27.90/34.30 A away; conserved interface is Trx4+Trx5 | variants are not interface residues (buried area 0.0 A2; nearest interface 10.8/17.1/34.1 A); Trx2-ERFAD contact only in 4/10 models (PAE ~29) |
| M3 | Long-range allostery / inter-domain hinge | possible but unsupported | 2-block hinge architecture (PAE ~30 between Trx1-3 and Trx4-5 block); contact paths 3-7 hops exist | FAD-C4a 52-79 A; no conserved (>=80%) path to interface; local packing/H-bond loss suffices |
| M4 | Substrate / chaperone capture pocket | unsupported (untestable) | T186 (37.5% RSA) and D564 (30.8% RSA) partly exposed | A180 buried; D564 OD1 buried as Tyr533 H-bond; no known pocket; NPB-29 docking failed (ipTM 0.16) |
| M5 | ER localization / glycosylation / secretion | unlikely | ER luminal glycoprotein | signal peptide cleaved; DKEL 23.5-89.7 A; N433 glycosylation 42-69 A; no sequon change; SpliceAI <=0.03 |

## Table 8. Proposed wet-lab experiments E1–E7

| id | design | tests |
|---|---|---|
| E1 | CHX chase + Western (WT / A180G / T186P / D564G / E486K; +/- MG132, ERAD inhibitor) | M1 half-life/degradation |
| E2 | CD/DSF Tm, SEC (recombinant ERp90 domain or full-length, +/- ERFAD) | M1 vs M2 |
| E3 | co-IP ERFAD-ERp90 variants + ERFAD protein WB under co-expression | M2 + dominant-negative/co-ERAD |
| E4 | cellular 6-BT LC-MS/MS (WT vs variant ERp90) with expression quantification | genetics -> cell mechanism |
| E5 | T186P-specific: turn 157-160 substitutions (P/A/V) and beta-strand E161-165 compensatory mutants | why T186P is strong |
| E6 | domain-wise ERFAD binding: Trx2 alone, Trx4-5 alone, full-length | low-confidence Trx2 contact |
| E7 | AF3 variant inputs 05-09 (05 A180G, 06 D564G, 07 T186P, 08 A180G+D564G, 09 A180G+T186P) | hypothesis generation (not run) |

## Table 9. Corrections to earlier records [정정]

| item | earlier | corrected | evidence |
|---|---|---|---|
| rs141268117 effect allele G | p.Thr186Ser | p.Thr186Pro (Aca→Cca) | VEP, gnomAD hgvsp, CDS codon |
| rs7155490 common allele T | p.Glu486* | p.Glu486Lys (Gaa→Aaa); Glu486Ter is the ultra-rare A allele | VEP, gnomAD, CDS codon |
| variant → FAD-C4a distance | 19–49 Å | 52.3 / 60.5 / 78.9 Å | model_0 heavy-atom min distance |
| ERp90 closest atom → FAD-C4a | 25.38 Å (Asp454 OD2) | 27.63 Å (Lys97 NZ, model_0); 24.8–29.7 Å (10 models); Asp454 OD2 31.8 Å | model_0, models 0–4 + run2 |

*업데이트: 2026-12-26 15:30 KST*
