# Curated result tables — ERp90 (TXNDC16) 6-BT variant mechanisms (Paper 3)

Gilboda (@gilboda1), Ph.D. · v1.4.0 · 업데이트: 2026-12-30 22:35 KST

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

## Table 5. Predictors (Ensembl VEP REST, MANE Select ENST00000281741.9; release 116) and gnomAD v4 frequencies [DB확인]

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

## Table 10. AF3 same-seed (1356536054) WT vs ERp90 p.Ala180Gly (mature Ala153Gly): 5-model mean ± SD [range] [자체분석]

Per-model and paired values: `af3_a180g_comparison.json` / `.csv`; matched pairs: `af3_a180g_matched_pairs.csv`. Delta column = paired (each A180G model minus its best-matching WT model by global ERp90 Cα RMSD: WT indices 0,2,2,2,4 for A180G 0–4).

| metric (5 models) | WT | A180G | Δ paired (A180G − matched WT) | Δ unpaired mean |
|---|---|---|---|---|
| Val111(min) — B:153 min heavy-atom distance | 3.59 ± 0.03 [3.54–3.62] | 4.71 ± 0.06 [4.62–4.76] | 1.12 ± 0.03 [1.08–1.15] | +1.12 |
| 153 backbone (N/CA/C/O) → Val111 min (= WT Cβ-deleted static control) | 4.96 ± 0.03 [4.91–4.98] | 4.71 ± 0.06 [4.62–4.76] | -0.24 ± 0.03 [-0.29–-0.21] | -0.25 |
| Val111 CG2 — 153 CA | 4.96 ± 0.03 [4.91–4.98] | 4.71 ± 0.06 [4.62–4.76] | -0.24 ± 0.03 [-0.29–-0.21] | -0.25 |
| 153 CA — Val111 CA | 7.14 ± 0.04 [7.09–7.17] | 6.94 ± 0.06 [6.85–6.99] | -0.20 ± 0.04 [-0.24–-0.17] | -0.20 |
| Val111 χ1 (N-CA-CB-CG1, deg) | -178.10 ± 0.23 [-178.40–-177.90] | -178.20 ± 0.28 [-178.40–-177.70] | 0.08 ± 0.08 [0.00–0.20] | -0.10 |
| pLDDT 153 CA | 88.66 ± 0.52 [88.01–89.43] | 87.77 ± 0.71 [86.87–88.67] | -0.62 ± 0.80 [-1.17–0.66] | -0.89 |
| pLDDT ERp90 CA mean | 80.95 ± 0.14 [80.80–81.09] | 80.86 ± 0.07 [80.77–80.94] | 0.02 ± 0.09 [-0.10–0.13] | -0.08 |
| pLDDT Trx2 (104–223) CA mean | 85.29 ± 0.40 [84.79–85.73] | 85.31 ± 0.45 [84.69–85.83] | 0.30 ± 0.54 [-0.20–1.04] | +0.02 |
| Contacts ≤5.0 Å: partner residues | 13.60 ± 0.55 [13.00–14.00] | 14.40 ± 0.89 [13.00–15.00] | 0.60 ± 0.89 [-1.00–1.00] | +0.80 |
| Contacts ≤5.0 Å: partner heavy atoms | 46.00 ± 1.41 [45.00–48.00] | 46.40 ± 2.07 [44.00–49.00] | -0.40 ± 2.30 [-4.00–2.00] | +0.40 |
| Interface ERp90 residues ≤4.5 Å | 92.60 ± 4.16 [86.00–97.00] | 95.60 ± 2.30 [92.00–98.00] | 1.20 ± 3.11 [-2.00–6.00] | +3.00 |
| Interface ERFAD residues ≤4.5 Å | 83.40 ± 3.91 [77.00–87.00] | 84.80 ± 1.92 [82.00–87.00] | 0.00 ± 3.00 [-3.00–5.00] | +1.40 |
| Interface Trx2 (104–223) residues ≤4.5 Å | 4.60 ± 4.16 [0.00–10.00] | 6.60 ± 4.28 [0.00–11.00] | 1.40 ± 2.07 [-1.00–4.00] | +2.00 |
| Gate Ile79–Phe398 (ERFAD A:53–A:372) min (Å) | 4.28 ± 0.17 [4.06–4.50] | 4.30 ± 0.18 [4.03–4.51] | -0.05 ± 0.08 [-0.14–0.02] | +0.02 |
| FAD(N5)–NADPH(C4N) (Å) | 4.75 ± 0.10 [4.67–4.91] | 4.77 ± 0.12 [4.66–4.95] | 0.02 ± 0.05 [-0.03–0.09] | +0.01 |
| FAD(C4A)–NADPH(C4N) (Å) | 20.41 ± 0.09 [20.32–20.55] | 20.43 ± 0.08 [20.35–20.55] | 0.04 ± 0.08 [-0.01–0.19] | +0.01 |
| Residue 153 → FAD-C4a (Å) | 60.56 ± 11.64 [51.66–75.51] | 59.83 ± 13.61 [53.14–84.13] | 3.27 ± 3.15 [0.95–8.62] | -0.73 |
| Residue 153 → ERFAD (Å) | 22.89 ± 5.99 [17.96–29.57] | 21.13 ± 6.53 [17.09–32.65] | 0.74 ± 1.72 [-0.87–3.34] | -1.76 |
| Complex ipTM | 0.77 ± 0.01 [0.76–0.78] | 0.77 ± 0.01 [0.76–0.78] | 0.00 ± 0.01 [0.00–0.01] | +0.00 |
| ERFAD–ERp90 ipTM | 0.79 ± 0.00 [0.78–0.79] | 0.79 ± 0.00 [0.78–0.79] | 0.00 ± 0.00 [0.00–0.00] | +0.00 |
| ERFAD–ERp90 PAE_min (Å) | 2.22 ± 0.19 [2.04–2.53] | 2.17 ± 0.19 [2.02–2.49] | -0.07 ± 0.07 [-0.19–0.01] | -0.05 |
| Helix H144–156 O(i)···N(i+4) ≤3.5 Å count | 9.00 ± 0.00 [9.00–9.00] | 9.00 ± 0.00 [9.00–9.00] | 0.00 ± 0.00 [0.00–0.00] | +0.00 |

**Cα RMSD (A180G vs best-match WT by global ERp90 Cα RMSD)**

| RMSD metric | A180G vs WT |
|---|---|
| ERp90 global CA RMSD (best match) | 8.43 ± 7.03 [0.60–16.02] |
| ERFAD global CA RMSD (same pair) | 5.95 ± 6.16 [0.41–13.60] |
| Trx2 (104–223) local CA RMSD | 0.12 ± 0.07 [0.05–0.21] |
| H144–156 CA RMSD (Trx2 frame) | 0.09 ± 0.05 [0.06–0.17] |
| H144–156 CA RMSD (self-fit) | 0.04 ± 0.01 [0.03–0.06] |
| ERFAD CA RMSD at own best-matching WT model | 1.40 ± 1.45 [0.31–3.73] |
| All 25 WT×A180G pairs: ERp90 global CA RMSD | 15.10 ± 8.44 [0.60–26.89] |
| All 25 WT×A180G pairs: ERFAD global CA RMSD | 6.41 ± 4.68 [0.31–13.99] |

**Val111 motion after Trx2-domain (104–223) CA superposition (matched pairs)**

| metric (Å) | mean ± SD [range] |
|---|---|
| Val111 CA displacement | 0.144 ± 0.016 [0.126–0.167] |
| Val111 backbone (N/CA/C/O) RMSD | 0.160 ± 0.016 [0.137–0.178] |
| Val111 sidechain (CB/CG1/CG2) RMSD | 0.158 ± 0.013 [0.145–0.174] |
| Val111 sidechain centroid displacement | 0.156 ± 0.012 [0.144–0.173] |
| Residue 153 backbone RMSD | 0.115 ± 0.048 [0.070–0.195] |
| A180G val111_min_dist − WT Cβ-deleted control | -0.244 ± 0.034 [-0.290–-0.210] |

→ The +1.12 Å Val111 min-distance increase is the loss of the Ala153 Cβ (WT Cβ-deleted control 4.96 Å); the A180G model is 0.24 Å *closer* than that control (Val111 CG2–153 CA 4.71 vs 4.96 Å) with Val111 χ1 unchanged (−178.2° vs −178.1°), Val111 CA displacement 0.14 Å and sidechain RMSD 0.16 Å in the Trx2 frame — i.e. no meaningful backbone or side-chain rearrangement; local fold (Trx2 CA RMSD 0.13 Å, H144–156 0.09 Å), interface, gate and FAD–NADPH geometry are unchanged. Global ERp90/ERFAD RMSD spread (0.6–16.0 / 0.3–13.6 Å) is ensemble conformational heterogeneity that is already present within each run (WT within-run ERp90 2.6–23.1 Å, ERFAD 2.0–13.0 Å). AF3 does not report ΔΔG and this static comparison does not test thermodynamic stability.


## Table 11. AF3 same-seed (1356536054) trio overview — 20 models (WT 5 + A180G 5 + D564G 5 + T186P 5): group mean ± SD [range] [자체분석]

Per-model values and paired deltas: `af3_trio_comparison.json` / `.csv`, `af3_trio_summary.csv`, `af3_trio_twenty_models.csv`; produced by `scripts/analyze_af3_trio.py`. Best-match WT partner for each variant model (by global ERp90 Cα RMSD): A180G [0, 2, 2, 2, 4], D564G [0, 2, 1, 4, 3], T186P [2, 4, 4, 1, 3].

| metric (per run n = 5) | WT | A180G (B:153) | D564G (B:537) | T186P (B:159) |
|---|---|---|---|---|
| Complex ipTM | 0.77 ± 0.01 [0.76–0.78] | 0.77 ± 0.01 [0.76–0.78] | 0.77 ± 0.01 [0.76–0.78] | 0.78 ± 0.01 [0.77–0.78] |
| ERFAD–ERp90 ipTM | 0.79 ± 0.00 [0.78–0.79] | 0.79 ± 0.00 [0.78–0.79] | 0.79 ± 0.01 [0.78–0.80] | 0.79 ± 0.00 [0.79–0.80] |
| ERFAD–ERp90 PAE_min (Å) | 2.22 ± 0.19 [2.04–2.53] | 2.17 ± 0.19 [2.02–2.49] | 2.17 ± 0.18 [1.96–2.38] | 2.20 ± 0.03 [2.16–2.25] |
| ERFAD–FAD ipTM | 0.91 ± 0.00 [0.90–0.91] | 0.91 ± 0.00 [0.90–0.91] | 0.91 ± 0.00 [0.90–0.91] | 0.91 ± 0.01 [0.91–0.92] |
| ERFAD–NADPH ipTM | 0.88 ± 0.00 [0.87–0.88] | 0.88 ± 0.01 [0.87–0.88] | 0.87 ± 0.01 [0.87–0.88] | 0.88 ± 0.00 [0.88–0.88] |
| Gate Ile79–Phe398 (ERFAD A:53–A:372, Å) | 4.28 ± 0.17 [4.06–4.50] | 4.30 ± 0.18 [4.03–4.51] | 4.31 ± 0.17 [4.10–4.52] | 4.29 ± 0.16 [4.14–4.50] |
| FAD(N5)–NADPH(C4N) (Å) | 4.75 ± 0.10 [4.67–4.91] | 4.77 ± 0.12 [4.66–4.95] | 4.75 ± 0.10 [4.66–4.90] | 4.74 ± 0.07 [4.66–4.82] |
| has_clash (AF3 flag) | 0.00 ± 0.00 [0.00–0.00] | 0.00 ± 0.00 [0.00–0.00] | 0.00 ± 0.00 [0.00–0.00] | 0.00 ± 0.00 [0.00–0.00] |
| ERFAD↔ERp90 interface: ERp90 residues ≤4.5 Å | 92.60 ± 4.16 [86.00–97.00] | 95.60 ± 2.30 [92.00–98.00] | 97.80 ± 8.41 [91.00–112.00] | 88.80 ± 6.65 [83.00–97.00] |
| ERFAD↔ERp90 interface: ERFAD residues ≤4.5 Å | 83.40 ± 3.91 [77.00–87.00] | 84.80 ± 1.92 [82.00–87.00] | 87.20 ± 7.73 [80.00–100.00] | 81.40 ± 4.72 [77.00–87.00] |
| pLDDT 153 CA (variant site; WT row shared) | 88.66 ± 0.52 [88.01–89.43] | 87.77 ± 0.71 [86.87–88.67]  ·  Δ paired -0.624 ± 0.798 [-1.170–0.660] | — | — |
| pLDDT 537 CA (variant site; WT row shared) | 86.04 ± 0.19 [85.85–86.29] | — | 82.12 ± 0.20 [81.80–82.32]  ·  Δ paired -3.920 ± 0.195 [-4.160–-3.650] | — |
| pLDDT 159 CA (variant site; WT row shared) | 86.02 ± 0.56 [85.10–86.50] | — | — | 85.82 ± 0.41 [85.40–86.31]  ·  Δ paired -0.240 ± 0.582 [-0.810–0.410] |

→ In all 20 models the complex ipTM (0.76–0.78), ERFAD–ERp90 ipTM (0.78–0.80), ERFAD–FAD/NADPH ipTM (0.90–0.92 / 0.87–0.88), gate Ile79–Phe398 (4.03–4.52 Å), FAD(N5)–NADPH(C4N) (4.66–4.95 Å) and the ERFAD–ERp90 interface (86–112 / 77–100 residues) are unchanged, and has_clash = 0.0 in every model. The only pLDDT shift beyond noise is D564G at B:537 CA (Δ −3.92 ± 0.20).


## Table 12. AF3 same-seed WT vs ERp90 p.Asp564Gly (mature Asp537Gly): 5-model mean ± SD [range], paired Δ [자체분석]

Residue identity was verified from the mmCIF `label_comp_id` in all 20 models: **B:533 is TYR (= UniProt Tyr560)** and **B:506 is PHE (= UniProt Phe533, first residue of Trx5)** — B:506 is not Tyr533. Static controls are computed on the matched WT coordinates: (i) OD1/OD2 deleted only (CB/CG kept); (ii) exact Gly substitution without relaxation (backbone N/CA/C/O only).

| metric (5 models) | WT | D564G | Δ paired (D564G − matched WT) |
|---|---|---|---|
| Tyr533 OH – residue 537 min heavy-atom distance (Å) | 2.54 ± 0.06 [2.45–2.60] | 3.41 ± 0.06 [3.34–3.49] | +0.872 ± 0.046 [+0.790–+0.900] |
| WT control: OD1/OD2 deleted only (CG kept) → Tyr533 OH (Å) | 3.27 ± 0.05 [3.21–3.33] | — | — |
| WT control: backbone N/CA/C/O only (pure Gly substitution) → Tyr533 OH (Å) | 4.78 ± 0.03 [4.75–4.82] | — | — |
| Residue 537 CA → Tyr533 OH (Å) | 5.10 ± 0.04 [5.05–5.15] | 3.41 ± 0.06 [3.34–3.49] | -1.684 ± 0.029 [-1.720–-1.660] |
| WT Asp537 OD1 → Tyr533 OH (Å) | 2.54 ± 0.06 [2.45–2.60] | — | — |
| WT Asp537 OD2 → Tyr533 OH (Å) | 3.39 ± 0.04 [3.35–3.45] | — | — |
| pLDDT 537 CA | 86.04 ± 0.19 [85.85–86.29] | 82.12 ± 0.20 [81.80–82.32] | -3.920 ± 0.195 [-4.160–-3.650] |
| pLDDT Trx5 (506–695) CA mean | 87.67 ± 0.17 [87.52–87.89] | 87.16 ± 0.17 [86.89–87.31] | -0.508 ± 0.125 [-0.640–-0.350] |
| pLDDT turn 534–544 CA mean | 86.55 ± 0.17 [86.42–86.74] | 84.43 ± 0.20 [84.10–84.64] | -2.120 ± 0.195 [-2.320–-1.890] |
| ERFAD↔ERp90 interface: ERp90 residues ≤4.5 Å | 92.60 ± 4.16 [86.00–97.00] | 97.80 ± 8.41 [91.00–112.00] | +5.200 ± 7.981 [+0.000–+19.000] |
| ERFAD↔ERp90 interface: ERFAD residues ≤4.5 Å | 83.40 ± 3.91 [77.00–87.00] | 87.20 ± 7.73 [80.00–100.00] | +3.800 ± 6.979 [-1.000–+16.000] |
| Complex ipTM | 0.77 ± 0.01 [0.76–0.78] | 0.77 ± 0.01 [0.76–0.78] | +0.002 ± 0.008 [-0.010–+0.010] |
| ERFAD–ERp90 ipTM | 0.79 ± 0.00 [0.78–0.79] | 0.79 ± 0.01 [0.78–0.80] | +0.002 ± 0.008 [-0.010–+0.010] |
| Gate Ile79–Phe398 (Å) | 4.28 ± 0.17 [4.06–4.50] | 4.31 ± 0.17 [4.10–4.52] | +0.024 ± 0.009 [+0.020–+0.040] |
| FAD(N5)–NADPH(C4N) (Å) | 4.75 ± 0.10 [4.67–4.91] | 4.75 ± 0.10 [4.66–4.90] | -0.004 ± 0.013 [-0.020–+0.010] |
| turn 534–544 CA RMSD, Trx5 frame (Å) [matched] | 0.554 ± 0.024 [0.524–0.583] |  |  |
| turn 534–544 CA RMSD, self-fit (Å) [matched] | 0.403 ± 0.017 [0.380–0.417] |  |  |
| Trx5 (506–695) local CA RMSD (Å) [matched] | 0.175 ± 0.021 [0.149–0.207] |  |  |
| Residue 537 CA displacement, Trx5 frame (Å) [matched] | 1.391 ± 0.068 [1.286–1.473] |  |  |
| Residue 537 backbone RMSD, Trx5 frame (Å) [matched] | 1.144 ± 0.071 [1.035–1.223] |  |  |
| Max turn 534–544 CA displacement (Å) [matched] | 1.391 ± 0.068 [1.286–1.473] |  |  |
| Tyr533 OH displacement, Trx5 frame (Å) [matched] | 0.578 ± 0.008 [0.564–0.584] |  |  |
| Δ min distance vs WT (Å) [matched] | 0.872 ± 0.046 [0.790–0.900] |  |  |
| Δ min distance vs WT OD1/OD2-removed control (Å) [matched] | 0.144 ± 0.034 [0.090–0.170] |  |  |
| Δ min distance vs WT backbone-only control (Å) [matched] | -1.370 ± 0.038 [-1.410–-1.330] |  |  |
| Δ (537 CA → Tyr533 OH) vs WT (Å) [matched] | -1.684 ± 0.029 [-1.720–-1.660] |  |  |

→ WT Asp537 OD1 hydrogen-bonds Tyr533 OH (2.54 ± 0.06 Å). In D564G the nearest atom to Tyr533 OH is Gly537 CA at 3.41 ± 0.062 Å (paired Δ +0.872 ± 0.046 Å). That is 0.144 ± 0.034 Å farther than the WT OD1/OD2-removed static control (3.27 ± 0.05 Å, CG remaining) but 1.370 ± 0.038 Å closer than the pure backbone-only control (4.78 ± 0.03 Å): the AF3 Gly model does not merely delete the side chain — the turn 534–544 relaxes inward (536 CA ≈ 1.0 Å, 537 CA 1.391 ± 0.068 Å, 538 CA ≈ 0.4 Å; Tyr533 OH moves 0.578 ± 0.008 Å). This is a real local backbone/turn fingerprint (turn CA RMSD 0.554 ± 0.024 Å in the Trx5 frame; Trx5 local CA RMSD 0.175 ± 0.021 Å), unlike A180G. pLDDT at B:537 CA drops 86.04 → 82.12 (Δ −3.92 ± 0.20; turn 534–544 mean 86.55 → 84.43) — the only large pLDDT change among the three variants. Caveat: the WT Trx5 ensemble is itself flexible (within-run turn 534–544 RMSD 0.436 ± 0.165 Å, residue 537 CA 0.435 ± 0.172 Å, range 0.18–0.74), so the 1.39 Å displacement is ~3.2× but not infinitely larger than the within-run null. Global ERp90/ERFAD RMSD spread is ensemble heterogeneity as in A180G (D564G best-match global ERp90 5.28 ± 6.13 Å). AF3 reports no ΔΔG: the loss of the buried Asp564 carboxylate H-bond is a static physical fingerprint, not a stability measurement.


## Table 13. AF3 same-seed WT vs ERp90 p.Thr186Pro (mature Thr159Pro): 5-model mean ± SD [range], paired Δ [자체분석]

Backbone torsions are standard IUPAC signed dihedrals: φ = C(i−1)–N(i)–CA(i)–C(i), ψ = N(i)–CA(i)–C(i)–N(i+1), ω = CA(i−1)–C(i−1)–N(i)–CA(i). Sign convention validated against an independent plane-normal (Blondel & Karplus) implementation (200 random triplets, max |Δ| = 0.0°) and against the textbook α-helix sign (WT H144–156 φ mean -63.3°, ψ mean -41.1°). Proline φ159 = -78.3° [-79.3 to -77.2] lies inside the expected Pro region (-85.0° to -45.0°); ω159 stays trans (178.84°, Δ -5.04° circular); the Pro ring is closed (N–CD 1.454 Å, ideal 1.47 Å).

| metric (5 models) | WT | T186P | Δ paired (T186P − matched WT) |
|---|---|---|---|
| φ159 (IUPAC, °) | -99.14 ± 3.95 [-101.80–-92.30] | -78.30 ± 0.76 [-79.30–-77.20] | +19.020 ± 4.405 [+13.800–+23.400] |
| ψ159 (IUPAC, °) | -37.10 ± 0.38 [-37.70–-36.70] | -23.44 ± 0.54 [-24.30–-22.90] | +13.760 ± 0.654 [+12.900–+14.500] |
| φ158 (°) | -82.68 ± 3.54 [-86.50–-77.40] | -78.84 ± 3.18 [-83.10–-75.30] | +4.760 ± 5.621 [-3.100–+11.200] |
| ψ158 (°) | -21.70 ± 3.33 [-25.40–-17.00] | -51.36 ± 0.35 [-51.90–-51.00] | -28.220 ± 2.222 [-31.300–-25.600] |
| ω159 (°; WT −176.3 → T186P +178.8, circular Δ −5.04 ± 1.14°) | -176.28 ± 1.03 [-177.40–-174.70] | 178.84 ± 0.81 [177.70–179.90] | -5.040 ± 1.137 [-6.200–-3.500] |
| Pro159 N–CD ring-closure distance (Å) | — | 1.45 ± 0.01 [1.45–1.46] | — |
| pLDDT 159 CA | 86.02 ± 0.56 [85.10–86.50] | 85.82 ± 0.41 [85.40–86.31] | -0.240 ± 0.582 [-0.810–+0.410] |
| pLDDT Trx2 (104–223) CA mean | 85.29 ± 0.40 [84.79–85.73] | 85.31 ± 0.29 [85.00–85.74] | -0.136 ± 0.469 [-0.600–+0.380] |
| pLDDT turn 155–163 CA mean | 87.70 ± 0.54 [86.90–88.39] | 87.39 ± 0.31 [87.07–87.76] | -0.438 ± 0.601 [-1.170–+0.200] |
| ERFAD↔ERp90 interface: ERp90 residues ≤4.5 Å | 92.60 ± 4.16 [86.00–97.00] | 88.80 ± 6.65 [83.00–97.00] | -2.000 ± 5.000 [-9.000–+5.000] |
| ERFAD↔ERp90 interface: ERFAD residues ≤4.5 Å | 83.40 ± 3.91 [77.00–87.00] | 81.40 ± 4.72 [77.00–87.00] | -0.200 ± 3.768 [-6.000–+4.000] |
| Complex ipTM | 0.77 ± 0.01 [0.76–0.78] | 0.78 ± 0.01 [0.77–0.78] | +0.008 ± 0.013 [-0.010–+0.020] |
| ERFAD–ERp90 ipTM | 0.79 ± 0.00 [0.78–0.79] | 0.79 ± 0.00 [0.79–0.80] | +0.006 ± 0.009 [+0.000–+0.020] |
| Gate Ile79–Phe398 (Å) | 4.28 ± 0.17 [4.06–4.50] | 4.29 ± 0.16 [4.14–4.50] | -0.080 ± 0.158 [-0.350–+0.030] |
| FAD(N5)–NADPH(C4N) (Å) | 4.75 ± 0.10 [4.67–4.91] | 4.74 ± 0.07 [4.66–4.82] | +0.034 ± 0.112 [-0.130–+0.140] |
| turn 155–163 CA RMSD, Trx2 frame (Å) [matched] | 0.186 ± 0.035 [0.145–0.227] |  |  |
| turn 155–163 CA RMSD, self-fit (Å) [matched] | 0.157 ± 0.018 [0.138–0.173] |  |  |
| Trx2 (104–223) local CA RMSD (Å) [matched] | 0.148 ± 0.063 [0.070–0.213] |  |  |
| Residue 159 CA displacement, Trx2 frame (Å) [matched] | 0.403 ± 0.054 [0.336–0.479] |  |  |
| Residue 159 backbone RMSD, Trx2 frame (Å) [matched] | 0.331 ± 0.056 [0.270–0.410] |  |  |
| Max turn 155–163 CA displacement (Å) [matched] | 0.403 ± 0.054 [0.336–0.479] |  |  |
| Δφ159 (°) [matched] | 19.020 ± 4.405 [13.800–23.400] |  |  |
| Δψ159 (°) [matched] | 13.760 ± 0.654 [12.900–14.500] |  |  |
| Δψ158 (°) [matched] | -28.220 ± 2.222 [-31.300–-25.600] |  |  |
| Δω159 (circular, °) [matched] | -5.040 ± 1.137 [-6.200–-3.500] |  |  |

→ The proline substitution shifts φ159 by +19.0 ± 4.4° (−99.1 → −78.3°) and ψ159 by +13.8 ± 0.7° (−37.1 → −23.4°), and moves the *preceding* residue's ψ158 by −28.2 ± 2.2° (−21.7 → −51.4°). Residue 159 CA moves 0.403 ± 0.054 Å in the Trx2 frame (backbone RMSD 0.331 ± 0.056 Å; WT within-run null 0.089 ± 0.031 Å, max 0.13 → ~4.5× the null), turn 155–163 CA RMSD 0.186 ± 0.035 Å (WT null 0.107 ± 0.035; Trx2 0.148 ± 0.063; WT Trx2 null 0.213 ± 0.054). pLDDT is unchanged (159 CA 86.02 → 85.82, Δ −0.24 ± 0.58; turn mean 87.70 → 87.39). So T186P leaves a crisp, reproducible local φ/ψ + backbone fingerprint while keeping global fold, interface, gate, FAD–NADPH geometry and confidence. Global ERp90/ERFAD RMSD spread is ensemble heterogeneity (T186P best-match global ERp90 9.68 ± 6.21 Å). AF3 reports no ΔΔG.


## Table 14. Trio local fingerprints (5 paired models) vs WT within-run null (10 pairs) [자체분석]

| variant | domain local CA RMSD (Å) | WT within-run | turn CA RMSD (domain frame, Å) | WT within-run | variant residue CA disp (Å) | WT within-run | ΔpLDDT (paired) |
|---|---|---|---|---|---|---|---|
| A180G | 0.125 ± 0.068 [0.051–0.215] | 0.213 ± 0.054 [0.152–0.301] | 0.087 ± 0.049 [0.058–0.175] | 0.093 ± 0.016 [0.067–0.122] | 0.141 ± 0.037 [0.106–0.204] | 0.060 ± 0.021 [0.029–0.092] | -0.624 ± 0.798 [-1.170–0.660] |
| D564G | 0.175 ± 0.021 [0.149–0.207] | 0.416 ± 0.174 [0.148–0.708] | 0.554 ± 0.024 [0.524–0.583] | 0.436 ± 0.165 [0.157–0.769] | 1.391 ± 0.068 [1.286–1.473] | 0.435 ± 0.172 [0.179–0.736] | -3.920 ± 0.195 [-4.160–-3.650] |
| T186P | 0.148 ± 0.063 [0.070–0.213] | 0.213 ± 0.054 [0.152–0.301] | 0.186 ± 0.035 [0.145–0.227] | 0.107 ± 0.035 [0.062–0.173] | 0.403 ± 0.054 [0.336–0.479] | 0.089 ± 0.031 [0.031–0.132] | -0.240 ± 0.582 [-0.810–0.410] |

→ Null distributions (WT within-run, 10 pairs): Trx2 local 0.213 ± 0.054; Trx5 local 0.416 ± 0.174; H144–156/Trx2 0.093 ± 0.016; turn155–163/Trx2 0.107 ± 0.035; turn534–544/Trx5 0.436 ± 0.165; res153 CA 0.060 ± 0.021; res159 CA 0.089 ± 0.031; res537 CA 0.435 ± 0.172 Å. The between-run ensemble is tighter than the WT within-run spread in every domain, so a matched-pair comparison must always be read against this null: D564G and T186P move their local backbone clearly beyond it (3.2× and 4.5× at the variant residue), A180G does not (0.14 Å, 2.3×).


## Table 15. The 20 AF3 models (same seed 1356536054): headline geometry and confidence [자체분석]

| variant | model | ipTM | ERFAD–ERp90 ipTM | PAE_min (Å) | ERFAD–FAD ipTM | ERFAD–NADPH ipTM | Gate (Å) | FAD(N5)–NADPH(C4N) (Å) | has_clash | iface ERp90/ERFAD | pLDDT 153/159/537 CA |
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

→ All 20 models (WT 5 + A180G 5 + D564G 5 + T186P 5) have has_clash = 0.0, complex ipTM 0.76–0.78, ERFAD–ERp90 ipTM 0.78–0.80 and FAD(N5)–NADPH(C4N) 4.66–4.95 Å: the holo complex fold and catalytic geometry are unchanged by all three substitutions. Honest limitation (repeated): AF3 gives static geometry and confidence only — ΔΔG, stability and ERAD (M1) are not measured.


## Table 16. §3.13 paradox stress-test — slope(s), eQTL source, hypothesis tests (v1.4.0 raw precision) [자체분석·DB확인]

| eQTL variant (source) | eQTL β (SE) | 6-BT β CLSA (SE) | slope (SE) | 95% CI |
|---|---|---|---|---|
| rs113569986 A (INTERVAL whole blood) | -0.644585 (0.0269012) | -0.242728 (0.0302926) | 0.3766 (0.0496) | 0.2794–0.4737 (bootstrap 0.2812–0.4763) |
| rs7155490 T / E486K (INTERVAL whole blood) | -0.309618 (0.0196525) | -0.297 (0.021) | 0.9599 (0.0907) | 0.7821–1.1377 |
| rs113569986 A (GTEx v10 whole blood) | -0.184025 (0.0399751) | -0.242728 (0.0302926) | 1.319 (0.3304) | — |

Between the two INTERVAL eQTL variants: slope diff 0.5833, z=5.643, p=1.67e-08; fixed-effect IVW 0.5106 (0.0435), Q=31.85, I²=96.9%, DerSimonian–Laird random-effects 0.6633 ± 0.2916 (τ=0.4059). Same variant rs113569986: INTERVAL −0.6446 vs GTEx v10 whole blood −0.1840 → 3.5× smaller, z=-9.56, p=1.20e-21.

| test (A180G observed −0.9015) | prediction (SE) | obs/pred | z | p | verdict |
|---|---|---|---|---|---|
| original: β_exp −1.0 SD × slope 0.377 (INTERVAL) | -0.377 (0.05) | 2.39 | -7.83 | 4.75e-15 | excess (under this assumption only) |
| β_exp −1.0 SD × GTEx v10 whole-blood slope 1.319 | -1.319 (0.33) | 0.68 | 1.25 | 0.21 | no excess |
| random-effects slope × whole-blood d50 0.95 | -0.63 (0.279) | 1.43 | -0.96 | 0.34 | no excess |
| tissue-specific d50 scales (8 tissues) | −0.71 to −1.61 SD | 0.56–1.26 | |z| ≤ 1.21 | ≥ 0.23 | no excess |

→ The 3.7× excess survives only under the original INTERVAL whole-blood anchor (β_exp = −1 SD, slope 0.377). T186P under the same original assumption: 2.41×, z=−2.78, p=0.0055; D564G 1.11× (p=0.54); E486K 0.79× (p=0.14).


## Table 17. Tissue eQTL × d50 — full-loss-of-function prediction vs observed A180G [DB확인·자체분석]

| tissue (GTEx v10) | eQTL β rs113569986 (SE) | slope_T (SE) | d50 SD (boot SD) | prediction −s·d50 (SE) | obs/pred | z | p |
|---|---|---|---|---|---|---|---|
| Whole_Blood | -0.184 (0.04) | 1.319 (0.3304) | 0.95 (0.05) | -1.253 (0.321) | 0.72 | 1.09 | 0.28 |
| Liver | -0.2389 (0.1087) | 1.0161 (0.4795) | 1.58 (0.13) | -1.605 (0.769) | 0.56 | 0.91 | 0.36 |
| Kidney_Cortex | -0.343 (0.1916) | 0.7077 (0.4051) | 1.2 (0.2) | -0.849 (0.506) | 1.06 | -0.1 | 0.92 |
| Small_Intestine_Terminal_Ileum | -0.5935 (0.0996) | 0.409 (0.0855) | 2.59 (0.69) | -1.059 (0.359) | 0.85 | 0.44 | 0.66 |
| Pancreas | -0.4729 (0.0728) | 0.5132 (0.1017) | 1.39 (0.09) | -0.713 (0.149) | 1.26 | -1.21 | 0.23 |
| Colon_Transverse | -0.5097 (0.0578) | 0.4762 (0.0803) | 1.81 (0.12) | -0.862 (0.156) | 1.05 | -0.24 | 0.81 |
| Stomach | -0.3825 (0.0677) | 0.6346 (0.1375) | 1.79 (0.13) | -1.136 (0.26) | 0.79 | 0.89 | 0.37 |
| Testis | -0.8996 (0.0576) | 0.2698 (0.0378) | 2.82 (0.51) | -0.761 (0.174) | 1.18 | -0.78 | 0.43 |
| Whole_Blood_INTERVAL | -0.6446 (0.0269) | 0.3766 (0.0496) | 0.95 (0.05) | -0.358 (0.051) | 2.52 | -8.01 | 0.00 |

→ d50 = SD size of a 50% median TPM reduction (GTEx v10 empirical inverse-normal). obs/pred 0.56–1.26, all |z| ≤ 1.21 (p ≥ 0.23) except the INTERVAL whole-blood row (2.52×, z=−8.01). θ/d50 (A180G) = 252% INTERVAL WB, 72% GTEx WB, 56–127% tissue scales.


## Table 18. Within-cohort relative ratios (SD unit cancels) [자체분석]

| variant | CLSA | GCKD plasma | GCKD urine 5-BT | Yang EUR | pooled (95% CI) | heterogeneity |
|---|---|---|---|---|---|---|
| A180G | 3.71 ± 0.5 | 4.28 ± 0.86 | 5.01 ± 3.94 | 2.99 ± 0.75 | 3.72 (3.04–4.54) | Q=1.3, p=0.5343459655476483 |
| T186P | 3.74 ± 0.89 | — | — | — | 3.74 (2.34–5.96) | — |
| D564G | 1.72 ± 0.28 | 2.47 ± 0.56 | 3.61 ± 2.94 | 1.61 ± 0.54 | 1.9 (1.49–2.42) | Q=2.0, p=0.37697359655701035 |
| E486K | 1.22 ± 0.18 | 1.51 ± 0.31 | 1.66 ± 1.34 | 1.18 ± 0.31 | 1.29 (1.04–1.59) | Q=0.8, p=0.6671139829317738 |

→ A180G/rs113569986 = 3.72 (3.04–4.54), replicated across CLSA + GCKD plasma + Yang EUR (Q=1.25, df 2, p=0.534; raw precision); within-cohort SE omits the numerator–denominator covariance; T186P 3.74 (2.34–5.96) is CLSA-only — the full A180G·T186P·D564G ranking is not multi-cohort replicated; D564G 1.90 (1.49–2.42); E486K 1.29 (1.04–1.59). Absolute β are 5–10× heterogeneous across cohorts (A180G Q=659, I²=99.4%; T186P Q=0.7, p=0.40). v1.4.0 note: eQTL scale is unidentifiable from these data (INTERVAL −0.6446 vs GTEx v10 whole blood −0.1840, 3.5×, z=9.56 — unresolved data-quality question).


## Table 19. 1000 Genomes phased LD and A180G–T186P independence [DB확인·자체분석]

| pop | pair | n hap | r | r² | D′ | hap [11,10,01,00] |
|---|---|---|---|---|---|---|
| EUR | A180G_T186P | 1050 | -0.01 | 0.000101 | -1.0 | 0/27/4/1019 |
| EUR | A180G_E486K | 1050 | 0.3548 | 0.125874 | 1.0 | 27/0/155/868 |
| EUR | rs113569986_E486K | 1050 | 0.5736 | 0.328987 | 0.983 | 69/1/113/867 |
| EUR | GTExWBtop_rs117748435_E486K | 1050 | 0.5837 | 0.340659 | 1.0 | 70/0/112/868 |
| ALL | A180G_T186P | 5180 | -0.0038 | 1.4e-05 | -1.0 | 0/75/5/5100 |
| ALL | A180G_E486K | 5180 | 0.2278 | 0.051889 | 1.0 | 75/0/1068/4037 |
| ALL | rs113569986_E486K | 5180 | 0.2707 | 0.073252 | 0.701 | 161/49/982/3988 |
| ALL | GTExWBtop_rs117748435_E486K | 5180 | 0.3377 | 0.114024 | 1.0 | 162/0/981/4037 |

→ A180G–T186P: EUR r²=0.00010; 0 co-occurring haplotypes in 5,180; conditional z (T186P | A180G) = -5.12 (p=3.1e-07), conditional β unchanged −0.907; reverse z = -20.03. D′=−1 is a rarity artefact.


## Table 20. Trx2 vs Trx5 domain asymmetry (20 AF3 models; WT 5-model BSA; Deep MSA n=9,560) [자체분석]

| domain | MSA cons % | ERFAD iface models /20 | iface res | ERFAD BSA (Å²) | WT RMSD (Å) | SASA/res (Å²) | hydrophobic frac | charged frac | pLDDT |
|---|---|---|---|---|---|---|---|---|---|
| Trx1 | 55.0 | 13 | 2.65 ± 2.3 | 76.9 ± 73.9 | 0.262 | 57.0 | 0.228 | 0.466 | 79.4 |
| Trx2 | 52.5 | 15 | 4.85 ± 3.87 | 183.3 ± 164.5 | 0.213 | 46.0 | 0.335 | 0.334 | 85.2 |
| Trx3 | 52.2 | 2 | 0.1 ± 0.31 | 0.0 ± 0.0 | 0.122 | 56.0 | 0.258 | 0.381 | 83.4 |
| linker1 | 36.5 | 20 | 16.15 ± 0.67 | 785.3 ± 13.1 | 4.551 | 95.0 | 0.222 | 0.588 | 71.7 |
| Trx4 | 27.9 | 20 | 22.55 ± 0.94 | 934.4 ± 15.5 | 0.093 | 49.0 | 0.316 | 0.35 | 93.3 |
| linker2 | 28.0 | 0 | 0.0 ± 0.0 | 0.0 ± 0.0 | 0.109 | 44.0 | 0.29 | 0.358 | 88.2 |
| Trx5 | 35.7 | 20 | 23.1 ± 0.85 | 799.2 ± 15.3 | 0.416 | 53.0 | 0.283 | 0.352 | 87.6 |
| Cterm | 52.2 | 20 | 24.3 ± 4.82 | 1313.8 ± 172.3 | 18.786 | 126.0 | 0.274 | 0.446 | 52.3 |

→ Trx1–Trx2 20/20 (1,334 ± 13 Å²); Trx2–Trx3 20/20 (1,053 ± 25 Å²); Trx1–Trx3 0/20 in these static, single-seed models → Trx2 contacts both Trx1 and Trx3. v1.4.0: ± = within-seed diffusion jitter (single seed 1356536054), not inter-seed SE; intra-block PAE Trx1→Trx3 15.2 / Trx3→Trx1 13.8 Å; PAE-to-ERFAD Trx1 29.5 / Trx2 28.8 Å (low confidence) → the 0/20 absence is model placement uncertainty, not biological proof. Trx5: linker2–Trx5 2,789 ± 28 Å², Trx4–Trx5 547 ± 9, Cterm–Trx5 1,239 ± 13, no core contact. Conservation 52.5% vs 35.7%; disulfide C189–C199 vs none; WT RMSD 0.213 vs 0.416 Å; sequons only at N375, N433 (Trx4), N475 (linker2), N774 (Cterm); none in Trx2/Trx5; 0 sequons within 3 residues of variants 153/159/537.


## Table 21. Hypothesis re-adjudication H1–H4 (v1.4.0) [판정·추론]

| id | claim | verdict | support | against |
|---|---|---|---|---|
| H1 | Trx2 dominant-negative / co-ERAD degradation of ERFAD | possible but no longer necessary — evidence most weakened | only under the INTERVAL whole-blood scale (A180G 2.4–2.5×, z=-7.8/-2.8); static-model Trx2 domain asymmetry (Trx1–Trx3 0/20; single seed, within-seed jitter); ERFAD face (Trx4/Trx5/Cterm) intact; LoF-tolerant gene | excess disappears under GTEx whole blood (z=+1.25), tissue d50 (all |z|≤1.21) and random-effects slope (z=-0.96, p=0.34); A180G no AF3 motion; Trx2–ERFAD contact weak (BSA 183 Å²); no direct co-IP/ERAD evidence |
| H2 | tissue/eQTL scale illusion — whole-blood INTERVAL anchor overstates expression loss | NOT established — the eQTL scale is unidentifiable from these data (INTERVAL vs GTEx v10 whole blood 3.5-fold, unresolved data-quality question) | GTEx v10 whole-blood eQTL 3.5× smaller (z=9.56) → slope 1.32 → prediction −1.32 > observed; d50 1.2–2.8 SD in solid tissues; obs/pred 0.56–1.26, all non-significant; slope heterogeneity I²=97%; absolute β heterogeneous across cohorts (I² 99%) | INTERVAL (−0.6446 ± 0.0269) vs GTEx v10 whole blood (−0.1840 ± 0.0400) differ 3.5-fold (z=9.56) — unresolved data-quality question; whichever scale is wrong decides the paradox; which tissue makes 6-BT unknown; liver/kidney eQTLs nominal only; d50 is an empirical-TPM approximation |
| H3 | D564G partial loss of function (hypomorph) | partially supported (consistent with data) — direct activity needed | D564G β = 46% of A180G; ratio 1.90 vs 3.72 across cohorts; only large local AF3 structural fingerprint (pLDDT −3.92, 1.39 Å) | no residual-activity measurement; A180G/T186P θ/d50 0.56–1.27 indistinguishable from complete loss |
| H4 | Trx2-specific chaperone/substrate binding or ER-escape defect (T186P surface + A180G buried) | unsupported (untestable) | T186 is a partly exposed turn, A180 buried; Trx2 hydrophobic surface patch (0.335); T186P φ/ψ fingerprint; Trx2 domain asymmetry (static model) | no known pocket/substrate/chaperone (NPB-29 docking failed ipTM 0.16); T186P conservation 17.4%, AlphaMissense 0.118; no N-glycosylation sequon; DKEL-independent |

*업데이트: 2026-12-30 22:35 KST*
