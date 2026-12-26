# ERp90 (TXNDC16) 6-BT GWAS variants — structural and evolutionary mechanism dissection (Paper 3)

[![DOI](https://img.shields.io/badge/DOI-10.5281%2Fzenodo.XXXXXXXXX-lightgrey.svg)](#citation) <!-- placeholder until Zenodo deposit -->
[![License: MIT](https://img.shields.io/badge/code-MIT-blue.svg)](LICENSE)
[![License: CC BY 4.0](https://img.shields.io/badge/data%20%26%20manuscript-CC%20BY%204.0-lightgrey.svg)](LICENSE-DATA)
[![Python 3.9+](https://img.shields.io/badge/python-3.9%2B-green.svg)](scripts/requirements.txt)

> **AlphaFold Server Output Terms of Use.** This information is subject to AlphaFold Server Output Terms of Use found at
> <https://alphafoldserver.com/output-terms>. Full text: [`terms_of_use.md`](terms_of_use.md) · compliance notice: [`NOTICE.md`](NOTICE.md).

**Why do four independent 6-bromotryptophan GWAS variants in ERp90 (`TXNDC16`) — Ala180Gly, Thr186Pro, Asp564Gly and
the expression eQTL lead rs113569986 — lower plasma 6-BT so strongly when they sit 52–79 Å from the catalytic FAD-C4a?**

**Author:** Gilboda (@gilboda1), **Ph.D.** · **Version 1.0.0** · **업데이트: 2026-12-26 15:30 KST** · **Status:** computational preprint (not peer reviewed; no new wet-lab data)

**Series.**
- **Paper 1** — Gilboda (@gilboda1), Ph.D. *ERFAD–ERp90–FAD–NADPH holo complex at Claude Conjecture #292*, v1.3.0, Zenodo.
  **DOI [`10.5281/zenodo.25646247`](https://doi.org/10.5281/zenodo.25646247)** · Concept DOI `10.5281/zenodo.25646246` ·
  <https://github.com/jacobach5025-blip/erfad-6bt-holo-audit>
- **Paper 2** — Gilboda (@gilboda1), Ph.D. *Genetic Dissection of the 14q22.1 (TXNDC16–ERO1A) Locus for Human 6-Bromotryptophan*,
  v1.0.0, Zenodo. **DOI [`10.5281/zenodo.25647942`](https://doi.org/10.5281/zenodo.25647942)** · Concept DOI `10.5281/zenodo.25647941` ·
  <https://github.com/jacobach5025-blip/ero1a-txndc16-6bt-finemapping>
- **Paper 3 (this record, v1.0.0)** — **temporary DOI placeholder `10.5281/zenodo.XXXXXXXXX`** (to be replaced immediately after the Zenodo deposit).
  This is a **local-only** package: not pushed to GitHub and not deposited to Zenodo at the time of writing.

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
| [`MANUSCRIPT_KO.pdf`](MANUSCRIPT_KO.pdf) | Korean research-paper edition (A4, ReportLab/Noto Sans KR, 3 figures, tables) — identical copy at `reports/2026-292-ERp90-6BT-변이-기전-분석논문.pdf` |
| [`figures/fig1_erp90_domain_and_distances.png`](figures/fig1_erp90_domain_and_distances.png) | ERp90 domain map (Trx1–5, 3 disulfide bridges, ERFAD interface ticks) + distance map to FAD-C4a / ERFAD (300 dpi) |
| [`figures/fig2_conservation_and_predictors.png`](figures/fig2_conservation_and_predictors.png) | Deep-MSA conservation profile (n = 9,560), substitution spectra, predictor heatmap (300 dpi) |
| [`figures/fig3_dosage_paradox_and_hypotheses.png`](figures/fig3_dosage_paradox_and_hypotheses.png) | Effect-size (dosage) paradox and M1–M5 verdict board (300 dpi) |
| [`scripts/`](scripts/) | `structlib.py`, `analyze_structure.py`, `analyze_msa.py`, `analyze_paths.py`, `analyze_extras.py`, `analyze_cavity.py`, `fetch_dbs.py` (analysis code, logic unchanged), `build_results.py`, `make_figures.py`, `requirements.txt` |
| [`results/`](results/) | `verified_numbers.json`, `summary_tables.md`, `structure_variants.csv`, `distance_targets.csv`, `predictor_comparison.csv`, `gnomad_frequencies.csv`, `msa_substitution_spectra.csv`, `effect_sizes.csv`, `hypothesis_verdicts.csv`; raw analysis JSONs (`structure_analysis.json`, `msa_analysis.json`, `msa_conservation.json`, `path_analysis.json`, `extras.json`, `atom_neighbor_counts.json`, `cavity_proxy.json`); `db/` = sliced public-DB responses (VEP predictors, gnomAD variants + constraint, ClinVar summary, UniProt fields) |
| [`af3_inputs/`](af3_inputs/) | AF3 job JSONs (seed 1356536054): `05` copy (Ala180Gly, from Paper 1), `06` Asp564Gly, `07` Thr186Pro, `08` Ala180Gly+Asp564Gly, `09` Ala180Gly+Thr186Pro (+ README); **prepared, not submitted** |
| [`CITATION.cff`](CITATION.cff) | Citation metadata (v1.0.0; DOI placeholder; Papers 1 & 2 DOIs included) |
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
```

`build_results.py` and `make_figures.py` need only the files shipped in this package. The upstream analysis scripts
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
  version      = {1.0.0},
  note         = {Computational preprint; not peer reviewed. Builds on doi:10.5281/zenodo.25646247
                  (Paper 1) and doi:10.5281/zenodo.25647942 (Paper 2)},
  doi          = {10.5281/zenodo.XXXXXXXXX}
}
```

**Paper 3 DOI (placeholder):** `10.5281/zenodo.XXXXXXXXX` (replace after the Zenodo deposit) ·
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
v1.0.0 · **업데이트: 2026-12-26 15:30 KST** · 제3편 임시 DOI `10.5281/zenodo.XXXXXXXXX` · 제1편 공식 DOI **`10.5281/zenodo.25646247`**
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

### 정직한 한계

- ΔΔG·단백질 반감기·발현량·복합체 양 **직접 측정 없음**(모두 정적 프록시). H-bond는 수소 원자 부재로 거리 기준만.
- Trx2–ERFAD 접촉은 10개 AF3 모델 중 4개에서만(PAE ~29) → 저신뢰. 캐비티 정량은 격자 flood-fill로 판정 불가 → [미확인].
- EAS에서 Asp564Gly·Thr186Pro 사실상 부재(gnomADg EAS 0 %)로 동아시아 검증 불가.
- pQTL [미확인]. Twins/조직 eQTL 크기 차이는 검증하지 않음. 본 문서는 계산 프리프린트이며 의료 조언이 아니다.
