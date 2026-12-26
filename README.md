# ERp90 (TXNDC16) 6-BT GWAS variants — structural and evolutionary mechanism dissection (Paper 3)

[![DOI](https://img.shields.io/badge/DOI-10.5281%2Fzenodo.25649770-blue.svg)](https://doi.org/10.5281/zenodo.25649770)
[![License: MIT](https://img.shields.io/badge/code-MIT-blue.svg)](LICENSE)
[![License: CC BY 4.0](https://img.shields.io/badge/data%20%26%20manuscript-CC%20BY%204.0-lightgrey.svg)](LICENSE-DATA)
[![Python 3.9+](https://img.shields.io/badge/python-3.9%2B-green.svg)](scripts/requirements.txt)

> **AlphaFold Server Output Terms of Use.** This information is subject to AlphaFold Server Output Terms of Use found at
> <https://alphafoldserver.com/output-terms>. Full text: [`terms_of_use.md`](terms_of_use.md) · compliance notice: [`NOTICE.md`](NOTICE.md).

**Why do four independent 6-bromotryptophan GWAS variants in ERp90 (`TXNDC16`) — Ala180Gly, Thr186Pro, Asp564Gly and
the expression eQTL lead rs113569986 — lower plasma 6-BT so strongly when they sit 52–79 Å from the catalytic FAD-C4a?**

**Author:** Gilboda (@gilboda1), **Ph.D.** · **Version 1.2.0** · **업데이트: 2026-12-26 17:30 KST** · **Status:** computational preprint (not peer reviewed; no new wet-lab data)

> **v1.2.0 (2026-12-26 17:30 KST):** the complete same-seed (1356536054) AF3 **trio — WT 5 + Ala180Gly 5 + Asp564Gly 5 + Thr186Pro 5 = 20 models** — integrated in §3.12 of `MANUSCRIPT.md` (Tables 13–16, **Figure 4**), new `scripts/analyze_af3_trio.py`, `results/af3_trio_comparison.json/.csv`, `af3_trio_summary.csv`, `af3_trio_twenty_models.csv`, `figures/fig4_af3_trio_fingerprints.png`; official Paper 3 DOI (Concept `10.5281/zenodo.25649770`; v1.0.0 Version DOI `10.5281/zenodo.25649771`) replaces the placeholder.
>
> **v1.1.0 (2026-12-26 16:10 KST):** added the completed same-seed (1356536054) AF3 **ERp90 p.Ala180Gly** run (models 0–4) vs WT (models 0–4) — §3.12 in `MANUSCRIPT.md`, Tables 10–12, `scripts/analyze_af3_a180g.py`, `results/af3_a180g_*`.

**Series.**
- **Paper 1** — Gilboda (@gilboda1), Ph.D. *ERFAD–ERp90–FAD–NADPH holo complex at Claude Conjecture #292*, v1.3.0, Zenodo.
  **DOI [`10.5281/zenodo.25646247`](https://doi.org/10.5281/zenodo.25646247)** · Concept DOI `10.5281/zenodo.25646246` ·
  <https://github.com/jacobach5025-blip/erfad-6bt-holo-audit>
- **Paper 2** — Gilboda (@gilboda1), Ph.D. *Genetic Dissection of the 14q22.1 (TXNDC16–ERO1A) Locus for Human 6-Bromotryptophan*,
  v1.0.0, Zenodo. **DOI [`10.5281/zenodo.25647942`](https://doi.org/10.5281/zenodo.25647942)** · Concept DOI `10.5281/zenodo.25647941` ·
  <https://github.com/jacobach5025-blip/ero1a-txndc16-6bt-finemapping>
- **Paper 3 (this record, v1.2.0)** — **Concept DOI [`10.5281/zenodo.25649770`](https://doi.org/10.5281/zenodo.25649770)** · v1.2.0 Version DOI [`10.5281/zenodo.25650617`](https://doi.org/10.5281/zenodo.25650617) · v1.0.0 Version DOI `10.5281/zenodo.25649771`.
  This is a **local-only** package: v1.2.0 is not yet pushed to GitHub and Release v1.2.0 is not yet published.

---

## Headline findings

1. **All four independent 6-BT signals converge on one axis — lower amount of functional ERp90.** The dose axis is genetically
   established: the blood expression eQTL lead `rs113569986-A` lowers `TXNDC16` expression (β = −0.645, P = 9.3×10⁻¹²⁰) **and** 6-BT
   (β = −0.243, P = 1.1×10⁻¹⁵); `rs7155490-T` (Glu486Lys) does the same (−0.310 → −0.297 SD). The three coding variants are **not**
   `TXNDC16` eQTLs, so they act at the protein level.
2. **The three substitutions are "structural" residues, not catalytic or interface residues.** In the AF3 holo complex (ERFAD + ERp90 +
   NPB-29 + FAD + NADPH, model_0): variant → **FAD-C4a 52.3 / 60.5 / 78.9 Å**; variant → ERFAD surface 18.75 / 27.90 / 34.30 Å;
   variant → nearest **ERFAD-interface residue 10.8 / 17.1 / 34.1 Å**. None is an interface residue (interface buried area 0.0 Å²).
   The closest ERp90 atom to FAD-C4a is **Lys97 NZ at 27.63 Å** (24.8–29.7 Å across 10 models).
3. **Ala180 is a fully buried Trx2 core residue** (helix H144–156; side-chain SASA **0.24 Å²**, RSA 1.0 %, CA pLDDT 88.5; conservation
   **93.4 %**, Gly 0.3 % = 2 sequences). Ala→Gly deletes the β-carbon (≈19.5 Å³) → classic core cavity.
4. **Asp564 is a buried Trx5 H-bond residue** (turn 534–537 → helix 538–544; OD1 SASA **1.88 Å²**; **OD1–Tyr533 OH 2.57 Å**;
   OD1–Val538 N 3.49 Å; conserved acidic 62 % [Asp 48.0 + Glu 13.9], Gly 1.2 %). Asp→Gly removes both the carboxylate (≈34.6 Å³) and
   the buried H-bond.
5. **Thr186→Pro is a turn substitution** (turn 157–160 between helix H144–156 and β-strand E161–165; RSA 37.5 %; conservation low,
   17.4 %, with **Ser tolerated at 4.5 %**, Pro 0.17 % = 1/580 sequences; no polar contact <3.6 Å). It is the "quiet" variant that
   nevertheless has the largest effect.
6. **Mechanistic verdict: M1 (folding/stability/half-life loss → ERAD or reduced holo-complex amount) ≫ M2 ≈ M3 ≈ M4 > M5.**
   No conserved (≥80 %) contact path connects any variant to the ERFAD interface (M3 unsupported). SpliceAI ≤0.03, no sequon change,
   DKEL and N433 glycosylation 23.5–89.7 Å away (M5 unlikely). **AlphaMissense/REVEL are low only because they score disease
   pathogenicity, not a quantitative-trait loss-of-function axis** — they must not be read as "no risk".
7. **One puzzle remains — the effect-size paradox.** The eQTL allele (−0.645 SD expression → −0.243 SD 6-BT; slope 0.38) predicts
   about −0.2 to −0.4 SD for a single-allele expression loss. **Ala180Gly (−0.902) and Thr186Pro (−0.907) are 3.7× that** (Asp564Gly
   −0.418, 1.7×; Glu486Lys −0.297, 1.2×). A dominant-negative / co-ERAD "dead complex" mechanism is proposed and remains
   **[미확인]** — testable by E1–E7 (CHX chase, co-IP, Tm, cellular 6-BT LC-MS/MS).
8. **Gene constraint agrees with a quantitative-trait, not a Mendelian, mechanism.** TXNDC16 is LoF-tolerant (pLI ≈ 4.5×10⁻²²,
   LOEUF 1.049, observed/expected LoF 74/85.6); homozygotes exist for every variant (669 / 544 / 5 / 261 / 23,624); ClinVar has 0 records
   for the four variants and 0 pathogenic records for the gene.

---

## NEW in v1.2.0 — 20-model AF3 trio (same seed 1356536054: WT, Ala180Gly, Asp564Gly, Thr186Pro — 5 models each)

Inputs `05` (Ala180Gly), `06` (Asp564Gly) and `07` (Thr186Pro) were run with the same seed and the same 5-chain holo-complex input;
each variant differs from WT at exactly one mature residue (B:153 ALA→GLY, 12,023 heavy atoms; B:537 ASP→GLY, 12,020; B:159 THR→PRO,
12,024; WT 12,024). All 20 models were compared by `scripts/analyze_af3_trio.py` (`results/af3_trio_comparison.json/.csv`,
`af3_trio_summary.csv`, `af3_trio_twenty_models.csv`). Residue identities were checked from the mmCIF in all 20 models:
**B:533 = TYR (UniProt Tyr560)** and **B:506 = PHE (UniProt Phe533 — not Tyr533)**. Model indices do not pair across runs
(global ERp90 Cα RMSD within a run reaches 23–32 Å: domain-arrangement heterogeneity), so each variant model is paired with its
best-match WT model by global ERp90 Cα RMSD (A180G ↔ WT 0,2,2,2,4; D564G ↔ 0,2,1,4,3; T186P ↔ 2,4,4,1,3), and every local metric is
read against the **WT within-run null** (10 within-WT pairs).

| Metric (5-model mean ± SD [range]) | WT | A180G (B:153) | D564G (B:537) | T186P (B:159) |
|---|---|---|---|---|
| Complex ipTM | 0.77 ± 0.01 | 0.77 ± 0.01 | 0.77 ± 0.01 | 0.78 ± 0.01 |
| ERFAD–ERp90 ipTM | 0.79 ± 0.00 | 0.79 ± 0.00 | 0.79 ± 0.01 | 0.79 ± 0.00 |
| ERFAD–FAD / ERFAD–NADPH ipTM | 0.91 / 0.88 | 0.91 / 0.88 | 0.91 / 0.87 | 0.91 / 0.88 |
| Gate Ile79–Phe398 (Å) | 4.28 ± 0.17 | 4.30 ± 0.18 | 4.31 ± 0.17 | 4.29 ± 0.16 |
| FAD(N5)–NADPH(C4N) (Å) | 4.75 ± 0.10 | 4.77 ± 0.12 | 4.75 ± 0.10 | 4.74 ± 0.07 |
| has_clash | 0 (5/5) | 0 (5/5) | 0 (5/5) | 0 (5/5) |
| ERFAD↔ERp90 interface residues ≤4.5 Å (ERp90 / ERFAD) | 92.6 / 83.4 | 95.6 / 84.8 | 97.8 / 87.2 | 88.8 / 81.4 |
| **pLDDT at variant Cα** | 153: 88.66 · 537: 86.04 · 159: 86.02 | **87.77** (Δ paired **−0.62 ± 0.80**) | **82.12** (Δ paired **−3.92 ± 0.20**) | **85.82** (Δ paired −0.24 ± 0.58) |
| **Variant-residue Cα displacement, domain frame (Å)** | — | 0.141 ± 0.037 (WT null 0.060 ± 0.021) | **1.391 ± 0.068** (WT null 0.435 ± 0.172) | 0.403 ± 0.054 (WT null 0.089 ± 0.031) |
| **Local turn Cα RMSD, domain frame (Å)** | — | H144–156 0.087 ± 0.049 (WT null 0.093) | **turn 534–544 0.554 ± 0.024** (WT null 0.436) | **turn 155–163 0.186 ± 0.035** (WT null 0.107) |
| **Signature geometry** | — | B:153–B:111 Val 3.59 → **4.71 Å** (WT Cβ-deleted control **4.96 Å**; A180G 0.24 Å closer) | Tyr533 OH–B:537 2.54 → **3.41 Å** (WT OD1/OD2-removed control **3.27 Å**; backbone-only control **4.78 Å** → turn relaxes in) | IUPAC **φ159 −99.1 → −78.3°** (Pro region), **ψ159 −37.1 → −23.4°**, **ψ158 −21.7 → −51.4°**; ω159 trans; Pro ring N–CD 1.45 Å |

**Reading.** All 20 models keep the global fold, ERFAD–ERp90 interface, gate and FAD–NADPH geometry (has_clash 0 in every model) —
the three substitutions leave **three distinct local fingerprints**: D564G is the only one with a large pLDDT drop (−3.92) and shows a
reproducible inward shift of turn 534–544 beyond the WT within-run null (537 Cα 1.39 Å; 3.2× the null, above its 0.74 Å maximum, though
WT Trx5 is itself flexible); T186P shows a reproducible φ/ψ shift and turn 155–163 backbone displacement (159 Cα 0.40 Å; 4.5× the
null) with pLDDT unchanged; A180G shows no motion beyond noise (only the deleted Cβ). **AF3 reports no ΔΔG** — these are local static
fingerprints that seed hypotheses, not proof of stability loss or ERAD (M1). Inputs 08 (A180G+D564G) and 09 (A180G+T186P) remain
unsubmitted. Figure 4 (`figures/fig4_af3_trio_fingerprints.png`) shows (A) ΔpLDDT, (B) local turn RMSD vs the WT within-run null and
(C) the representative geometry change of each variant.

---

## NEW in v1.1.0 — AF3 validation of Ala180Gly (same seed 1356536054, 5 models)

The prepared input `af3_inputs/05_af3_erp90_a180g.json` was run; its five models (12,023 heavy atoms each; single sequence difference
B:153 Ala→Gly) were compared with the five WT models from the same seed (`scripts/analyze_af3_a180g.py` → `results/af3_a180g_comparison.json/.csv`).
Both ensembles are globally heterogeneous (within-run ERp90 Cα RMSD up to 23.1 Å WT / 26.9 Å A180G; ERFAD 1.97–12.96 / 1.99–14.06 Å),
so each A180G model was paired with its best-matching WT model (global ERp90 Cα RMSD: WT indices 0, 2, 2, 2, 4).

| Metric (5-model mean ± SD [range]) | WT | A180G | Δ paired (A180G − matched WT) |
|---|---|---|---|
| **B:153–B:111 Val min heavy-atom distance, Å** | **3.59 ± 0.03 [3.54–3.62]** | **4.71 ± 0.06 [4.62–4.76]** | **+1.12 ± 0.03 [+1.08–+1.15]** (model_0: 3.54 → 4.62, +1.08) |
| 153 backbone (N/CA/C/O) → Val111 min, Å (= WT Cβ-deleted control) | 4.96 ± 0.03 [4.91–4.98] | 4.71 ± 0.06 [4.62–4.76] | −0.24 ± 0.03 [−0.29–−0.21] |
| Val111 χ1 (N–CA–CB–CG1), ° | −178.1 ± 0.2 | −178.2 ± 0.3 | +0.1 |
| Val111 motion after Trx2 fit: Cα disp / side-chain RMSD, Å | — | 0.144 ± 0.016 / 0.158 ± 0.013 | — |
| pLDDT 153 CA / pLDDT Trx2 CA mean | 88.66 ± 0.52 / 85.29 ± 0.40 | 87.77 ± 0.71 / 85.31 ± 0.45 | −0.62 ± 0.80 / +0.30 ± 0.54 |
| Contacts ≤5.0 Å of B:153: residues / atoms | 13.6 ± 0.6 / 46.0 ± 1.4 | 14.4 ± 0.9 / 46.4 ± 2.1 | +0.6 ± 0.9 / −0.4 ± 2.3 |
| ERFAD↔ERp90 interface residues ≤4.5 Å: ERp90 / ERFAD | 92.6 ± 4.2 / 83.4 ± 3.9 | 95.6 ± 2.3 / 84.8 ± 1.9 | +1.2 ± 3.1 / 0.0 ± 3.0 |
| Interface Trx2 (104–223) residues ≤4.5 Å | 4.6 ± 4.2 [0–10] | 6.6 ± 4.3 [0–11] | +1.4 ± 2.1 |
| Gate Ile79–Phe398 (ERFAD A:53–A:372), Å | 4.28 ± 0.17 [4.06–4.50] | 4.30 ± 0.18 [4.03–4.51] | −0.05 ± 0.08 |
| FAD(N5)–NADPH(C4N), Å | 4.75 ± 0.10 [4.67–4.91] | 4.77 ± 0.12 [4.66–4.95] | +0.02 ± 0.05 |
| Complex ipTM / ERFAD–ERp90 ipTM | 0.77 ± 0.01 / 0.79 ± 0.00 | 0.77 ± 0.01 / 0.79 ± 0.00 | 0.00 / 0.00 |
| Cα RMSD ERp90 / ERFAD (global, best match), Å | — | 8.43 ± 7.03 / 5.95 ± 6.16 | ensemble heterogeneity, not mutation |
| Cα RMSD Trx2 (local fit) / H144–156 (Trx2 frame), Å | — | **0.125 ± 0.068 / 0.087 ± 0.049** | invariant |

**Conclusion (honest).** The +1.12 Å increase in the B:153–B:111 minimum distance is **entirely the deleted Ala153 Cβ**: the WT
Cβ-deleted static control is 4.96 Å, the A180G model is 0.24 Å *closer* than that control (Val111 CG2–153 CA 4.71 Å), Val111 χ1 is
unchanged, Val111 moves ≤0.16 Å after Trx2 superposition, and the Trx2 fold (Cα RMSD 0.13 Å), helix H144–156, ERFAD interface, gate and
FAD–NADPH geometry are unchanged in all five models. The large global ERp90/ERFAD RMSD spread (0.6–16.0 / 0.3–13.6 Å) is conformational
heterogeneity already present **within** each run. **AF3 reports a static structure, not a thermodynamic ΔΔG** — this comparison neither
confirms nor refutes M1 (folding/stability loss); 06–09 remain unsubmitted in v1.1.0 (06 and 07 were completed in v1.2.0 — see above).

---

## Nomenclature and distance corrections (transparent self-correction)

| Item | Earlier record | Corrected | Evidence |
|---|---|---|---|
| `rs141268117` 6-BT effect allele **G** | p.Thr186**Ser** | **p.Thr186Pro** (codon `Aca→Cca`) | VEP, gnomAD hgvsp, cDNA/CDS codon (3-way) |
| `rs141268117` allele A | — | p.Thr186Ser, ultra-rare (gnomAD exome 3 alleles, 2.1×10⁻⁶) — not the 6-BT GWAS effect allele | Ensembl variation, gnomAD |
| `rs7155490` common allele **T** (MAF 17–22 %) | p.Glu486**\*** | **p.Glu486Lys** (`Gaa→Aaa`) | VEP, gnomAD, CDS codon |
| `rs7155490` allele A | — | p.Glu486Ter, ultra-rare (9 alleles, 6.2×10⁻⁶) — the "common stop-gained allele" claim is rejected | Ensembl variation, gnomAD |
| Variant → FAD-C4a distance | 19–49 Å | **52.3 / 60.5 / 78.9 Å** (Ala180 / Thr186 / Asp564) | AF3 model_0 heavy-atom minimum distance |
| ERp90 → FAD-C4a closest atom | 25.38 Å (Asp454 OD2) | **27.63 Å (Lys97 NZ, model_0)**; 24.8–29.7 Å (10 models); Asp454 OD2 31.8 Å (FAD O2 21.7 Å) | model_0, models 0–4 + run2 |

---

## Key numbers at a glance

| Quantity | Ala180Gly (rs117463339) | Thr186Pro (rs141268117) | Asp564Gly (rs61744423) |
|---|---|---|---|
| UniProt → mature | 180 → **153** | 186 → **159** | 564 → **537** |
| Domain (Pfam) | Trx2 (PF24509) | Trx2 (PF24509) | Trx5 (PF13848) |
| Secondary structure | helix H144–156 | turn 157–160 | turn 534–537 → helix 538–544 |
| pLDDT (CA) | 88.5 | 86.3 | 86.0 |
| SASA / RSA | 1.28 Å² / 1.0 % | 64.5 Å² / 37.5 % | 59.5 Å² / 30.8 % |
| Side-chain SASA | **0.24 Å² (CB only)** | 44.6 Å² | 51.3 Å² (OD1 1.88) |
| → FAD-C4a (Å) | **52.3** | **60.5** | **78.9** |
| → ERFAD surface (Å) | 18.75 (Phe547 CE1) | 27.90 (Phe547 CE1) | 34.30 (Met622 CE) |
| → nearest interface residue (Å) | 10.8 (Pro171) | 17.1 (Tyr164) | 34.1 (Ser624) |
| Deep-MSA conservation | **93.4 %** (Gly 0.3 %) | 17.4 % (Ser 4.5 %, Pro 0.17 %) | 48.0 % (Glu 13.9 %, Gly 1.2 %) |
| SIFT / PolyPhen-2 | del 0.00 / PDam 0.997 | tol 0.05 / benign 0.286 | del 0.01 / PDam 0.887 |
| CADD / REVEL / AlphaMissense | 25.4 / 0.276 / 0.467 (ambiguous) | 17.2 / 0.049 / 0.118 (likely benign) | 27.6 / 0.123 / 0.181 (likely benign) |
| SpliceAI max | 0.00 | 0.01 | 0.03 |
| gnomAD v4 exome AF (hom) | 2.786 % (669) | 0.271 % (5) | 2.547 % (544) |
| CLSA 6-BT β (SD) | **−0.902** (7.9×10⁻⁸⁹) | **−0.907** (8.8×10⁻⁷) | −0.418 (2.1×10⁻²⁰) |
| METSIM β (P) | −1.0 (6.8×10⁻¹⁰⁰) | −1.1 (8.4×10⁻¹⁶) | −0.48 (2.1×10⁻²⁸) |
| TXNDC16 eQTL | none (blood P = 0.71) | none | none |

Dosage axis: `rs113569986-A` expression β = −0.645 (P = 9.3×10⁻¹²⁰) → 6-BT β = −0.243 (P = 1.1×10⁻¹⁵); slope 0.38.
`rs7155490-T` (Glu486Lys) expression β = −0.310 → 6-BT β = −0.297. TXNDC16 constraint: pLI 4.5×10⁻²², LOEUF 1.049 (74/85.6 LoF).
ERFAD (FOXRED2): pLI 1.1×10⁻⁶, LOEUF 0.819 (32/52.5).

---

## Repository contents

| Path | Content |
|---|---|
| [`MANUSCRIPT.md`](MANUSCRIPT.md) | English formal preprint: Abstract, Introduction, Methods, Results, Nomenclature & Distance Corrections, Hypotheses M1–M5, Effect-Size Paradox, Experiments E1–E7, Limitations, Reproducibility, References (incl. Papers 1 & 2) |
| [`MANUSCRIPT_KO.pdf`](MANUSCRIPT_KO.pdf) | Korean research-paper edition (A4, ReportLab/Noto Sans KR, 4 figures, tables) — identical copy at `reports/2026-292-ERp90-6BT-변이-기전-분석논문.pdf` |
| [`figures/fig1_erp90_domain_and_distances.png`](figures/fig1_erp90_domain_and_distances.png) | ERp90 domain map (Trx1–5, 3 disulfide bridges, ERFAD interface ticks) + distance map to FAD-C4a / ERFAD (300 dpi) |
| [`figures/fig2_conservation_and_predictors.png`](figures/fig2_conservation_and_predictors.png) | Deep-MSA conservation profile (n = 9,560), substitution spectra, predictor heatmap (300 dpi) |
| [`figures/fig3_dosage_paradox_and_hypotheses.png`](figures/fig3_dosage_paradox_and_hypotheses.png) | Effect-size (dosage) paradox and M1–M5 verdict board (300 dpi) |
| [`figures/fig4_af3_trio_fingerprints.png`](figures/fig4_af3_trio_fingerprints.png) | AF3 trio fingerprints (20 models): (A) ΔpLDDT at the variant Cα, (B) local turn Cα RMSD vs WT within-run null, (C) representative geometry change per variant (300 dpi) |
| [`scripts/`](scripts/) | `structlib.py`, `analyze_structure.py`, `analyze_msa.py`, `analyze_paths.py`, `analyze_extras.py`, `analyze_cavity.py`, `fetch_dbs.py` (analysis code, logic unchanged), **`analyze_af3_a180g.py`** (same-seed WT vs A180G 5-model comparison, v1.1.0), **`analyze_af3_trio.py`** (20-model WT/A180G/D564G/T186P comparison, v1.2.0), `build_results.py`, `make_figures.py`, `requirements.txt` |
| [`results/`](results/) | `verified_numbers.json` (v1.2.0), `summary_tables.md`, `structure_variants.csv`, `distance_targets.csv`, `predictor_comparison.csv`, `gnomad_frequencies.csv`, `msa_substitution_spectra.csv`, `effect_sizes.csv`, `hypothesis_verdicts.csv`; **`af3_a180g_comparison.json` / `.csv`, `af3_a180g_summary.csv`, `af3_a180g_matched_pairs.csv`** (v1.1.0 A180G AF3 validation); **`af3_trio_comparison.json` / `.csv`, `af3_trio_summary.csv`, `af3_trio_twenty_models.csv`** (v1.2.0 20-model trio); raw analysis JSONs (`structure_analysis.json`, `msa_analysis.json`, `msa_conservation.json`, `path_analysis.json`, `extras.json`, `atom_neighbor_counts.json`, `cavity_proxy.json`); `db/` = sliced public-DB responses (VEP predictors, gnomAD variants + constraint, ClinVar summary, UniProt fields) |
| [`af3_inputs/`](af3_inputs/) | AF3 job JSONs (seed 1356536054): `05` Ala180Gly, `06` Asp564Gly, `07` Thr186Pro — **completed and analysed (§3.12, 20 models)**; `08` Ala180Gly+Asp564Gly, `09` Ala180Gly+Thr186Pro — **prepared, not submitted** (+ README) |
| [`CITATION.cff`](CITATION.cff) | Citation metadata (v1.2.0; Concept DOI 10.5281/zenodo.25649770, v1.2.0 Version DOI 10.5281/zenodo.25650617, v1.0.0 Version DOI 10.5281/zenodo.25649771; Papers 1 & 2 DOIs included) |
| [`LICENSE`](LICENSE), [`LICENSE-DATA`](LICENSE-DATA), [`NOTICE.md`](NOTICE.md) | MIT code; CC BY 4.0 manuscript/tables/figures; attribution and data-source notice |
| [`terms_of_use.md`](terms_of_use.md) | AlphaFold Server Output Terms of Use (full text) |
| [`.gitignore`](.gitignore) | Excludes large raw inputs (mmCIF, A3M, full API caches) and caches |

**Not included on purpose:** the AF3 mmCIF coordinates and A3M MSAs (hundreds of MB; re-obtainable from AlphaFold Server and public
databases), full API responses (only key slices are shipped in `results/db/`), and any browser- or login-derived data.

---

## Reproducing the results

```bash
pip install -r scripts/requirements.txt     # numpy + matplotlib
python3 scripts/build_results.py            # rebuilds results/*.csv, verified_numbers.json, summary_tables.md
python3 scripts/make_figures.py             # rebuilds figures/*.png at 300 dpi
python3 scripts/analyze_af3_a180g.py        # rebuilds results/af3_a180g_* (needs AF3 WT and A180G model 0-4 CIF + summary JSON)
python3 scripts/analyze_af3_trio.py         # rebuilds results/af3_trio_* (WT, A180G, D564G, T186P model 0-4 CIF + summary JSON)
```

`build_results.py` and `make_figures.py` need only the files shipped in this package. `analyze_af3_a180g.py` reads the WT
(`research/erfad-6bt/af3/fold_erfad_erp90_fad_ndp_npb29_model_0-4.cif`) and A180G
(`research/erfad-6bt/af3_a180g/fold_erfad_erp90_a180g_fad_ndp_npb29_model_0-4.cif`) models plus their `summary_confidences_{0-4}.json`
(default paths; override with `--wt-dir` / `--mut-dir` / `--out-dir`). `analyze_af3_trio.py` reads WT (`research/erfad-6bt/af3`), A180G (`.../af3_a180g`), D564G (`.../af3_d564g`) and T186P (`.../af3_t186p`) model 0–4 CIF + summary JSON (`--wt-dir` / `--a180g-dir` / `--d564g-dir` / `--t186p-dir`); `make_figures.py` also draws Figure 4 from its output. The upstream analysis scripts
(`analyze_structure.py`, `analyze_msa.py`, `analyze_paths.py`, `analyze_extras.py`, `analyze_cavity.py`, `fetch_dbs.py`) read the
AF3 holo model (`fold_erfad_erp90_fad_ndp_npb29_model_0.cif`, `full_data_0.json`, models 0–4, run2 models) and the AF3 Deep MSA
(`*_unpaired_msa_chains_b.a3m` n = 9,560; `*_paired_msa_chains_b.a3m` n = 18,277) from the Paper 1 working tree, and should be run
from a directory where `../af3/` contains those files. Public endpoints used (accessed 2026-12-26 KST):

- Ensembl VEP: `https://rest.ensembl.org/vep/human/id/{rsID}?content-type=application/json&CADD=1&REVEL=1&AlphaMissense=1`
- Ensembl variation: `https://rest.ensembl.org/variation/human/{rsID}?content-type=application/json&pops=1`
- gnomAD v4 GraphQL: `https://gnomad.broadinstitute.org/api` (`variant(variantId:…, dataset:gnomad_r4)`, `gene(...){gnomad_constraint{…}}`)
- UniProt: `https://rest.uniprot.org/uniprotkb/Q9P2K2.json`, `Q8IWF2.json` · InterPro/Pfam: `https://www.ebi.ac.uk/interpro/api/entry/pfam/protein/uniprot/Q9P2K2/`
- ClinVar E-utilities: `https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=clinvar&term=…`
- GTEx Portal API v10: `https://gtexportal.org/api/v2/association/singleTissueEqtl` · Europe PMC REST: `https://www.ebi.ac.uk/europepmc/webservices/rest/search`
- Ensembl cDNA/CDS: `https://rest.ensembl.org/sequence/id/ENST00000281741?type=cds`

Coordinates are GRCh38; ERp90 residue numbers are given as UniProt Q9P2K2 (signal 1–27; mature = UniProt − 27) alongside mature
AF3 numbering. ERFAD (Q8IWF2) offset is 26 (mature 658 aa).

---

## Citation

```bibtex
@misc{gilboda2026erp90mechanisms,
  author       = {Gilboda (@gilboda1)},
  title        = {Structural and Evolutionary Dissection of the ERp90 (TXNDC16) 6-Bromotryptophan
                  GWAS Variants: Folding/Stability Loss Converges on a Dosage Axis},
  year         = {2026},
  month        = dec,
  version      = {1.2.0},
  note         = {Computational preprint; not peer reviewed. Builds on doi:10.5281/zenodo.25646247
                  (Paper 1) and doi:10.5281/zenodo.25647942 (Paper 2)},
  doi          = {10.5281/zenodo.25649770}
}
```

**Paper 3 DOI (Concept):** [`10.5281/zenodo.25649770`](https://doi.org/10.5281/zenodo.25649770) (v1.2.0 Version DOI [`10.5281/zenodo.25650617`](https://doi.org/10.5281/zenodo.25650617); v1.0.0 Version DOI `10.5281/zenodo.25649771`) ·
**Paper 1 DOI:** [`10.5281/zenodo.25646247`](https://doi.org/10.5281/zenodo.25646247) (v1.3.0; Concept `10.5281/zenodo.25646246`) ·
**Paper 2 DOI:** [`10.5281/zenodo.25647942`](https://doi.org/10.5281/zenodo.25647942) (v1.0.0; Concept `10.5281/zenodo.25647941`)

---

## Licence and data attribution

- **Code (`scripts/`):** MIT — see [`LICENSE`](LICENSE).
- **Manuscript, tables, figures, derived results (`MANUSCRIPT.md`, `MANUSCRIPT_KO.pdf`, `results/`, `figures/`):** CC BY 4.0 — see [`LICENSE-DATA`](LICENSE-DATA).
- **AlphaFold Server output (structures, PAE, pLDDT, MSA-derived statistics):** provided under and subject to the AlphaFold Server
  Output Terms of Use — see [`terms_of_use.md`](terms_of_use.md). Used here for non-commercial academic research and open
  publication only; no commercial use, no ligand-docking automation, no model training.
- **Source data:** UniProt, InterPro/Pfam, Ensembl VEP/variation, gnomAD v4, ClinVar, GTEx, Europe PMC — see [`NOTICE.md`](NOTICE.md).
  No individual-level human data are redistributed.

---

## 국문 요약

**「ERp90(TXNDC16) 6-BT GWAS 변이 4개의 기전 해부 — Ala180Gly · Thr186Pro · Asp564Gly · rs113569986」** — Gilboda (@gilboda1), **Ph.D.** ·
v1.2.0 · **업데이트: 2026-12-26 17:30 KST** · 제3편 Concept DOI **`10.5281/zenodo.25649770`** (v1.2.0 버전 DOI `10.5281/zenodo.25650617`; v1.0.0 버전 DOI `10.5281/zenodo.25649771`) · 제1편 공식 DOI **`10.5281/zenodo.25646247`**
(v1.3.0, Concept `10.5281/zenodo.25646246`) · 제2편 공식 DOI **`10.5281/zenodo.25647942`** (v1.0.0, Concept `10.5281/zenodo.25647941`)의 후속
독립 프리프린트.

### 핵심 결론

1. **4개 독립 신호가 "기능성 ERp90 양의 감소" 한 축으로 수렴한다.** `rs113569986-A`는 TXNDC16 발현(β −0.645, P=9.3×10⁻¹²⁰)과 6-BT
   (−0.243, P=1.1×10⁻¹⁵)를 함께 낮춘다(용량 축 확립). 코딩 변이 3개는 eQTL이 아니므로 단백질 수준 기전이다.
2. **세 변이는 촉매·결합면에서 멀다.** FAD-C4a까지 **52.3 / 60.5 / 78.9 Å**, ERFAD 표면 18.75 / 27.90 / 34.30 Å, ERFAD 계면 최근접
   10.8 / 17.1 / 34.1 Å(계면 매몰 면적 0.0 Å²). ERp90에서 FAD-C4a 최근접 원자는 **Lys97 NZ 27.63 Å**(model_0; 10개 모델 24.8–29.7 Å).
3. **Ala180 = Trx2 완전 매몰 코어 잔기**(side-chain SASA 0.24 Å², 보존도 93.4 %, Gly 0.3 %) — Ala→Gly는 ≈19.5 Å³ 코어 캐비티.
   **Asp564 = Trx5 매몰 H-bond 잔기**(OD1 SASA 1.9 Å², Tyr533 OH 2.57 Å, 산성 62 %, Gly 1.2 %) — 카복실산염과 H-bond 동시 소실.
   **Thr186→Pro = turn(157–160) 프로린 치환**(보존도 17.4 %, Ser 4.5 % 허용, Pro 0.17 %).
4. **기전 판정: M1(접힘/안정성 저하) ≫ M2 ≈ M3 ≈ M4 > M5.** 보존도 ≥80 % 경로 없음(M3 미지지), SpliceAI ≤0.03·시퀀손 없음(M5 낮음).
   **AlphaMissense/REVEL이 낮은 것은 질병 병원성 축의 점수일 뿐, 정량 형질 기능 소실이 없다는 뜻이 아니다.**
5. **효과크기 역설.** eQTL 대립유전자(−0.243 SD) 기준 기울기 0.38로는 −0.2~−0.4 SD가 예상되는데 **Ala180Gly·Thr186Pro는 −0.90 SD(3.7배)**.
   우성-음성/동반 ERAD "죽은 복합체" 가설은 **[미확인]** — E1–E7 실험으로 판정한다.
6. **투명한 자기교정 2건 + 거리 정정**: `rs141268117-G = p.Thr186Pro`(Thr186Ser는 초희귀 A 대립유전자), `rs7155490-T = p.Glu486Lys`
   (Glu486Ter는 초희귀 A 대립유전자), 변이→FAD-C4a 52.3/60.5/78.9 Å, ERp90 최근접 27.6 Å(Lys97 NZ).
7. **[v1.1.0 신규] Ala180Gly AF3 동일 시드(1356536054) 5모델 실측 검증(§3.12).** B:153–B:111 Val 최소거리는 **3.59 ± 0.03 → 4.71 ± 0.06 Å**
   (짝지은 Δ **+1.12 ± 0.03 Å**; model_0 3.54 → 4.62 Å)지만, WT에서 CB만 지운 정적 대조군이 **4.96 ± 0.03 Å**로 A180G가 오히려 0.24 Å 더 가깝다.
   = **거리 증가는 전적으로 Ala153 Cβ 소실**이며, Trx2 정렬 후 Val111 이동은 Cα 0.144 / 곁사슬 RMSD 0.158 Å, χ1 불변(−178.2 vs −178.1°),
   Trx2 국소 Cα RMSD 0.125 Å, 계면 잔기·Gate 4.28→4.30 Å·FAD(N5)–NADPH(C4N) 4.75→4.77 Å·ipTM 0.77→0.77 모두 불변(5개 모델 전부 동일).
   전체 ERp90/ERFAD RMSD가 큰 것은 각 실행 안에 이미 존재하는 도메인 배열 이질성(WT 실행 내 ERp90 최대 23.1 Å)이다.
   **AF3는 ΔΔG를 주지 않는다** — 이 정적 비교는 M1(접힘/안정성 저하)을 입증하지도 반증하지도 않는다.
8. **[v1.2.0 신규] 20모델 AF3 삼인방 — WT 5 + Ala180Gly 5 + Asp564Gly 5 + Thr186Pro 5(동일 시드 1356536054, §3.12.2–3.12.4, 그림 4).**
   전역 접힘·ERFAD–ERp90 계면·Gate Ile79–Phe398(4.03–4.52 Å)·FAD(N5)–NADPH(C4N)(4.66–4.95 Å)·ipTM(0.76–0.78; ERFAD–ERp90 0.78–0.80)은
   전 20모델 불변이고 has_clash는 0이다. **D564G**: B:537 Cα pLDDT **86.04 → 82.12(Δ −3.92 ± 0.20)**, Tyr533 OH–B:537 최소거리
   2.54 → **3.41 Å**(WT OD1/OD2 제거 정적 대조군 3.27 Å, 백본-전용 대조군 4.78 Å → **반대각 534–544가 안쪽으로 이완**; 턴 Cα RMSD
   0.554 ± 0.024 Å, 537 Cα **1.39 ± 0.07 Å**; WT 실행-내 영-분포 0.435 ± 0.172 Å). **T186P**: 표준 IUPAC **φ159 −99.1 → −78.3°**
   (Pro 영역), **ψ159 −37.1 → −23.4°**, **ψ158 −21.7 → −51.4°**, ω159 trans, Pro 고리 N–CD 1.45 Å; 159 Cα **0.40 ± 0.05 Å**
   (턴 155–163 Cα RMSD **0.186 ± 0.035 Å**; WT 영-분포 0.107/0.089 Å); pLDDT 불변(−0.24 ± 0.58). **A180G**: 잡음 수준(153 Cα 0.14 Å).
   AF3는 ΔΔG를 보고하지 않는다 → 세 지문은 국소 물리 지문이며 M1의 직접 증명이 아니다(입력 08·09 미제출).

### 정직한 한계

- ΔΔG·단백질 반감기·발현량·복합체 양 **직접 측정 없음**(모두 정적 프록시). H-bond는 수소 원자 부재로 거리 기준만.
- **AF3 정적 한계**: 20모델 삼인방(§3.12)은 전역 접힘·계면·Gate·FAD–NADPH 기하 불변, has_clash 0 가운데 세 국소 지문(D564G: pLDDT −3.92·턴 534–544 이동; T186P: φ/ψ 이동·턴 155–163 이동; A180G: Cβ 소실뿐)만 보인다. AF3는 ΔΔG를 보고하지 않으므로 M1을 판정하지 못한다(입력 08·09 미제출).
- Trx2–ERFAD 접촉은 10개 AF3 모델 중 4개에서만(PAE ~29) → 저신뢰. 캐비티 정량은 격자 flood-fill로 판정 불가 → [미확인].
- EAS에서 Asp564Gly·Thr186Pro 사실상 부재(gnomADg EAS 0 %)로 동아시아 검증 불가.
- pQTL [미확인]. Twins/조직 eQTL 크기 차이는 검증하지 않음. 본 문서는 계산 프리프린트이며 의료 조언이 아니다.
