# Structural and Evolutionary Dissection of the ERp90 (TXNDC16) 6-Bromotryptophan GWAS Variants: Folding/Stability Loss Converges on a Dosage Axis

**Author:** Gilboda (@gilboda1), Ph.D.  
**Affiliation:** Independent researcher (open-science computational study)  
**Version:** 1.0.0 · **업데이트: 2026-12-26 15:30 KST**  
**Preprint status:** Not peer reviewed; computational reanalysis of public data and AlphaFold Server models, no new wet-lab experiments  
**Series (prior work):**  
- Paper 1 — Gilboda (@gilboda1), Ph.D. *ERFAD–ERp90–FAD–NADPH holo complex at Claude Conjecture #292*, v1.3.0, Zenodo. **DOI: 10.5281/zenodo.25646247** (Concept DOI: 10.5281/zenodo.25646246)  
- Paper 2 — Gilboda (@gilboda1), Ph.D. *Genetic Dissection of the 14q22.1 (TXNDC16–ERO1A) Locus for Human 6-Bromotryptophan*, v1.0.0, Zenodo. **DOI: 10.5281/zenodo.25647942** (Concept DOI: 10.5281/zenodo.25647941)  
**This record (Paper 3):** temporary DOI placeholder **10.5281/zenodo.XXXXXXXXX** (replace immediately after the Zenodo deposit)  
**Repository package:** `publish/erp90-6bt-variant-mechanisms/` · **Licence:** manuscript, tables and figures CC BY 4.0; code MIT  
**AlphaFold Server Output Terms of Use:** this information is subject to AlphaFold Server Output Terms of Use found at <https://alphafoldserver.com/output-terms> (full text in `terms_of_use.md`; non-commercial academic open publication only).

---

## Abstract

**Background.** Plasma 6-bromotryptophan (6-BT) has a strong, reproducible human GWAS signal at 14q22.1 that Paper 2 assigned to `TXNDC16` (encoding ERp90, a thioredoxin-like ER protein) and to four independent signals: `rs117463339` p.Ala180Gly, `rs61744423` p.Asp564Gly, `rs141268117` p.Thr186Pro, and the intronic expression-eQTL lead `rs113569986`. The three coding substitutions sit far from the catalytic flavin (FAD-C4a) in the AlphaFold 3 (AF3) ERFAD–ERp90 holo complex. Why do they lower 6-BT so strongly?

**Methods.** We reanalysed the AF3 holo-complex model (`ERFAD–ERp90–NPB-29–FAD–NADPH`, model_0 and models 0–4 plus an independent run), an AF3 Deep MSA for ERp90 (9,560 unpaired; 18,277 paired sequences), residue-level geometry (Shrake–Rupley SASA, simplified DSSP, contact graph, PAE blocks), and public databases (Ensembl VEP with CADD/REVEL/AlphaMissense, Ensembl variation, gnomAD v4 variants and constraint, ClinVar, UniProt, InterPro/Pfam, GTEx, Europe PMC).

**Results.** All four signals converge on one axis — a reduced amount of functional ERp90. The dosage axis is genetically established: the eQTL lead `rs113569986-A` lowers `TXNDC16` expression (β = −0.645, P = 9.3×10⁻¹²⁰) and 6-BT (β = −0.243, P = 1.1×10⁻¹⁵), and `rs7155490-T` (p.Glu486Lys) does the same (−0.310 → −0.297 SD); the coding variants are not eQTLs. The three substitutions lie 52.3 / 60.5 / 78.9 Å from FAD-C4a, 18.75 / 27.90 / 34.30 Å from the ERFAD surface, and 10.8 / 17.1 / 34.1 Å from the nearest ERFAD-interface residue; none is an interface residue (buried area 0.0 Å²). **Ala180** is a fully buried Trx2 core residue (side-chain SASA 0.24 Å², RSA 1.0 %; conservation 93.4 %, Gly 0.3 % = 2 sequences) whose substitution removes the β-carbon (≈19.5 Å³) — a classic core cavity. **Asp564** is a buried Trx5 residue whose OD1 (SASA 1.88 Å²) hydrogen-bonds Tyr533 OH (2.57 Å) and Val538 N (3.49 Å); Asp→Gly removes a carboxylate (≈34.6 Å³) and a buried H-bond. **Thr186→Pro** is a proline substitution in turn 157–160 between helix H144–156 and β-strand E161–165 (conservation 17.4 %, Ser tolerated at 4.5 %, Pro 0.17 %). Mechanistic verdict: **M1 (folding/stability/half-life loss → ERAD degradation or reduced holo-complex amount) is the best-supported hypothesis**; M2 (binding), M3 (allostery), and M4 (pocket) have no structural support; M5 (localization/glycosylation) is unlikely (SpliceAI ≤0.03, no sequon change). However, Ala180Gly (−0.902 SD) and Thr186Pro (−0.907 SD) are ~3.7× the effect predicted from the eQTL dosage slope (0.38) — a **dominant-negative / co-ERAD effect-size paradox** that remains unverified. Two nomenclature corrections are documented: `rs141268117-G` is **p.Thr186Pro** (not Thr186Ser) and `rs7155490-T` is **p.Glu486Lys** (not Glu486Ter); variant–FAD-C4a distances are corrected to 52.3/60.5/78.9 Å and the ERp90 closest atom to FAD-C4a to 27.63 Å (Lys97 NZ, model_0).

**Conclusions.** Structure, evolution, and genetics all point to a quantitative folding/stability defect that lowers functional ERp90 — best tested by cycloheximide chase, thermal stability, co-immunoprecipitation, and cellular 6-BT measurements (E1–E7). Low AlphaMissense/REVEL scores reflect a disease-pathogenicity axis, not the quantitative-trait loss-of-function axis that matters here.

**Keywords:** 6-bromotryptophan; TXNDC16; ERp90; FOXRED2; ERFAD; Ala180Gly; Thr186Pro; Asp564Gly; AlphaFold 3; MSA conservation; protein stability; ERAD; effect-size paradox; Claude Conjecture #292

---

## 1. Introduction

**The question.** Paper 2 resolved the 14q22.1 6-BT locus in favour of `TXNDC16` (ERp90) and identified four independent signals that all lower plasma 6-BT: `rs117463339` (p.Ala180Gly), `rs61744423` (p.Asp564Gly), `rs141268117` (p.Thr186Pro, previously mislabelled Thr186Ser), and `rs113569986` (an intronic cis-eQTL lead for `TXNDC16`). The two strongest coding signals, Ala180Gly and Thr186Pro, each lower 6-BT by about −0.9 SD per allele. Yet the ERp90 subunit builds no part of the ERFAD active site [1,2]. How far are these residues from catalysis, and what structural mechanism could transmit their effect?

**What is already known.** ERp90 co-immunoprecipitates with ERFAD (`FOXRED2`) [3] and comprises five thioredoxin-like domains without a CXXC motif [4]. ERFAD is the FAD-binding partner of the holo complex modelled in Paper 1 [2], where the ERFAD–ERp90 interface is large (86 ↔ 95 residues within 4.5 Å) and the confident ERFAD contact is made by ERp90's Trx4–Trx5 block. `TXNDC16` is LoF-tolerant (gnomAD v4 pLI ≈ 0, LOEUF ≈ 1.05), and no Mendelian disease is established for the gene.

**Approach.** We perform a structure-first, evolution-informed dissection: (i) numbering and domain verification against UniProt/InterPro; (ii) a distance and interface map in the holo model; (iii) static steric and hydrogen-bond proxies for each substitution; (iv) contact-graph and PAE analysis of possible allosteric routes; (v) deep-MSA conservation and substitution spectra; (vi) pathogenicity predictors and population-genetic context, explicitly separated from the quantitative-trait axis; (vii) a mechanistic verdict across five candidate hypotheses M1–M5; and (viii) a quantitative treatment of the effect-size disparity that motivates a dominant-negative/co-ERAD hypothesis and a set of decisive experiments E1–E7.

**Scope & honesty statement.** This is a computational preprint. All protein-level statements are static proxies (SASA, distances, conservation) — not ΔΔG, half-life, or abundance measurements. Where evidence is absent we say so explicitly ([unverified]).

---

## 2. Materials and Methods

### 2.1 Structure model and numbering

We used the AF3 five-chain holo model from Paper 1: `fold_erfad_erp90_fad_ndp_npb29_model_0.cif` (ERFAD chain A, 658 aa mature; ERp90 chain B, 798 aa mature; NPB-29 peptide chain C, 25–53; FAD chain D; NADPH chain E; 12,024 heavy atoms; complex ipTM 0.78; ERFAD–ERp90 ipTM 0.79, PAE_min 2.04 Å; models 0–4 share one seed set; an independent run, `af3_run2`, was used as a consistency check). Numbering: UniProt Q9P2K2 (`TXNDC16`, 825 aa, signal peptide 1–27, chain 28–825) has offset **+27** relative to the mature AF3 numbering; UniProt Q8IWF2 (`FOXRED2`, 684 aa, signal 1–26) has offset **+26**. Variants are named by UniProt numbering (Ala180Gly / Thr186Pro / Asp564Gly → mature 153 / 159 / 537). Coordinates contain no hydrogens, so all H-bonds are distance-based candidates only.

### 2.2 Deep MSA

AF3 Deep MSA files were used: `unpaired_msa_chains_b.a3m` (n = 9,560 sequences; 798 mature columns; 0 length mismatches) and `paired_msa_chains_b.a3m` (n = 18,277) for sensitivity. Lowercase a3m insertions were removed and match-state columns used; conservation per column is the modal-residue fraction among non-gap sequences (overall mean 43.4 %, median 39.6 %).

### 2.3 Geometric calculations

A minimal numpy implementation (`structlib.py`) provided: an mmCIF atom parser; Shrake–Rupley SASA (heavy atoms, probe 1.4 Å, 512 sphere points; complex and isolated-chain references); a simplified Kabsch–Sander DSSP (H-bond energy ≤ −0.5 kcal mol⁻¹ with idealised hydrogens); residue–residue minimum heavy-atom distances; a non-covalent contact graph (same-chain |i−j| ≥ 5, inter-chain allowed, ≤ 5.0 Å); PAE token matrices; per-atom SASA; atom-neighbour counts; and a grid cavity flood-fill (negative/withheld result). Conventions: interface residues are ERp90 residues with a heavy atom ≤ 4.5 Å from any ERFAD heavy atom (95 residues); interface buried area is the SASA loss upon complex formation.

### 2.4 Public databases and predictors

Ensembl VEP REST (GRCh38, `ENST00000281741` = NM_020784.3; CADD, REVEL, AlphaMissense parameters), Ensembl variation, gnomAD v4 GraphQL (`variant`, `gene.gnomad_constraint`), UniProt (`Q9P2K2`, `Q8IWF2`), InterPro/Pfam API, ClinVar E-utilities, GTEx Portal API v10 (`singleTissueEqtl`), Europe PMC, and Ensembl cDNA/CDS sequences (codon verification). All values were fetched on 2026-12-26 (KST).

### 2.5 Evidence grading

Every statement is tagged: [DB] public DB/API raw response; [calc] direct calculation on coordinates/MSA; [lit] literature/abstract; [inference] interpretation; [unverified] not verified. Pathogenicity predictors (SIFT, PolyPhen-2, CADD, REVEL, AlphaMissense) were trained mainly on disease cohorts and therefore measure a **disease-pathogenicity axis**, not a quantitative-trait loss-of-function axis; low scores do not show that a variant has no functional effect on 6-BT levels.

---

## 3. Results

### 3.1 Numbering and domain verification

UniProt Q9P2K2 is 825 aa with a 1–27 signal peptide (mature 798 aa). Model residues mature 153, 159, 537 are ALA, THR, ASP — exactly UniProt 180, 186, 564 [calc]. Pfam/InterPro domains (ERp90): **Trx1** PF24508 27–130 (mature 1–103); **Trx2** PF24509 131–250 (mature 104–223, IPR057642); **Trx3** PF24510 251–341 (mature 224–314); **Trx4** PF00085 394–493 (mature 367–466); **Trx5** PF13848 533–722 (mature 506–695); C-terminal region mature 696–798. **Ala180 and Thr186 lie in Trx2; Asp564 lies in Trx5**, 31 residues from its N-terminal start (Table 1). Three disulfide bridges are observed in the structure (SG–SG): **Cys57–Cys66 (1.91 Å), Cys189–Cys199 (2.03 Å), Cys422–Cys429 (1.93 Å)** in mature numbering (= UniProt 84–93, 216–226, 449–456; UniProt annotates only 449–456). UniProt annotates an ER-retention motif DKEL at 816–819 (mature 789–792) and N-glycosylation at Asn460 (mature 433); sequons are also present at mature 375 (NAT), 475 (NIT) and 774 (NRS).

### 3.2 Nomenclature and distance corrections

**Table 1. Nomenclature and distance corrections to earlier records.**

| Item | Earlier record | Corrected | Evidence |
|---|---|---|---|
| `rs141268117` 6-BT effect allele **G** | p.Thr186**Ser** | **p.Thr186Pro** (codon `Aca→Cca`) | VEP consequence; gnomAD hgvsp; cDNA/CDS codon [DB] |
| `rs141268117` allele **A** | conflated with G | p.Thr186Ser — ultra-rare (gnomAD exome 3 alleles, 2.1×10⁻⁶), not the 6-BT GWAS effect allele | Ensembl variation, gnomAD [DB] |
| `rs7155490` common allele **T** (MAF 17–22 %) | p.Glu486**\*** | **p.Glu486Lys** (`Gaa→Aaa`) | VEP; gnomAD; CDS [DB] |
| `rs7155490` allele **A** | — | p.Glu486Ter — ultra-rare (gnomAD exome 9 alleles, 6.2×10⁻⁶); "common stop-gained allele" claim rejected | Ensembl variation, gnomAD [DB] |
| Variant → FAD-C4a distance | 19–49 Å (memorandum) | **52.3 / 60.5 / 78.9 Å** (Ala180 / Thr186 / Asp564) | AF3 model_0 minimum heavy-atom distance [calc] |
| ERp90 → FAD-C4a closest atom | 25.38 Å (Asp454 OD2) | **Lys97 NZ 27.63 Å (model_0)**; 24.8–29.7 Å across 10 models; Asp454 OD2 31.8 Å (FAD O2 21.7 Å) | model_0, models 0–4 + run2 [calc] |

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

The direction is consistent across every signal: **lower ERp90 expression → lower 6-BT**. The coding variants are not `TXNDC16` eQTLs, so their effect must be post-transcriptional (protein stability/degradation/complex amount). If the eQTL allele's slope (Δ6-BT/Δexpression = 0.243/0.645 = **0.38**) applies, one allele's worth of expression loss predicts roughly **−0.2 to −0.4 SD**.

### 3.10 Mechanistic hypotheses M1–M5

**Table 8. Verdict on competing mechanisms.**

| Hypothesis | For | Against | Verdict |
|---|---|---|---|
| **M1. Folding/stability/half-life loss → ERAD or reduced holo-complex amount** | A180 fully buried CB (RSA 1.0 %), conserved 93.4 %, Gly 0.3 %; D564 buried OD1–Tyr533 OH 2.57 Å H-bond; T186P turn substitution; dosage axis consistent; LoF-tolerant gene; many homozygotes | A180G/T186P effects are 3–4× the eQTL allele; T186P predictors benign; no direct half-life/abundance measurement | **Most supported (primary)** — needs a dominant-negative/co-ERAD component |
| **M2. Reduced ERFAD–ERp90 binding affinity** | ERp90 is an ERFAD co-IP partner [3]; interface 95×86 residues; a misfolded Trx2 could act indirectly | variants are not interface residues (0.0 Å² buried; 10.8/17.1/34.1 Å to nearest interface residue); confident interface is Trx4+Trx5; Trx2 contact in 4/10 models (PAE ~29) | **No structural support** (test by co-IP) |
| **M3. Long-range allostery / inter-domain hinge** | two-block hinge (PAE ≈ 30); contact chains of 3–7 hops exist | FAD-C4a 52–79 Å; **no conserved (≥80 %) path to the interface**; local packing/H-bond loss explains the physics; no direct evidence of conformational change | **Possible but unsupported** |
| **M4. Substrate/chaperone capture pocket** | T186 (37.5 %) and D564 (30.8 %) partly exposed | A180 buried; D564 OD1 buried as a H-bond; no known pocket; NPB-29 docking failed (ipTM 0.16) | **Unsupported (untestable)** |
| **M5. ER localization / glycosylation / secretion** | ER-luminal glycoprotein | signal peptide cleaved; DKEL 23.5–89.7 Å; N433 glycan 42–69 Å; no sequon change; SpliceAI ≤0.03; no transmembrane domain | **Unlikely** |

### 3.11 The effect-size paradox: dominant-negative / co-ERAD hypothesis

The single unresolved number is why Ala180Gly and Thr186Pro are so strong. The eQTL-anchored slope predicts ≈ −0.24 SD per allele of expression loss (band −0.2 to −0.4 SD), yet A180G = −0.902 and T186P = −0.907 (3.7×), D564G = −0.418 (1.7×), E486K = −0.297 (1.2×). Candidate explanations: (a) **dominant-negative / toxic gain / co-ERAD** — the Thr4–Trx5–C-term interface used for ERFAD binding is intact, so the variant ERp90 could still bind ERFAD but deliver a "dead complex" that drags ERFAD into ERAD, losing >50 % of function per allele; (b) non-linearity (threshold/saturation) of the expression–6-BT relation; (c) eQTL effect size differs in the 6-BT-producing tissue; (d) an unusual mechanism for the "quiet" T186P variant. All are **[unverified]** and require experiments (E1–E4). Hypothesis (a) is compatible with 669 healthy Ala180Gly homozygotes because it affects a quantitative trait only.

**Figure 2** (fig2_conservation_and_predictors.png) summarises the conservation profile, substitution spectra, and predictor heatmap; **Figure 3** (fig3_dosage_paradox_and_hypotheses.png) shows the effect-size paradox and the M1–M5 verdict board.

---

## 4. Discussion

**One axis, several roads.** Genetics says a lower amount of functional ERp90 lowers 6-BT; structure says the three coding variants damage the fold (A180, D564) or a turn (T186) without touching catalysis or the binding interface. That convergence makes M1 the most parsimonious mechanism and rules out a direct catalytic/interface story.

**Why predictors look benign.** Ala180Gly and Asp564Gly are common (2–3 %), with hundreds of homozygotes, and are absent from ClinVar. Pathogenicity-trained predictors therefore score them as weak or ambiguous. That is the expected behaviour for a quantitative-trait variant — and is exactly why AlphaMissense/REVEL must not be used as evidence that "there is no risk". The conservation spectrum (Ala 93.4 % with Gly 0.3 %; Asp 48 % with Gly 1.2 %) is a far better functional readout for a core residue.

**Thr186Pro is the heterodox signal.** It is poorly conserved (17.4 %), Ser is tolerated (4.5 %), and every predictor calls it benign — yet it has the largest effect. Two readings: (i) a proline in a turn between helix H144–156 and β-strand E161–165 distorts the local geometry more than sequence statistics suggest (φ-restriction, loss of OG1/CG2); (ii) it acts by another route, perhaps related to the same dominant-negative mechanism. The E5 and E3 experiments separate these.

**What would falsify M1.** If CHX-chase and Tm/SEC show normal half-life and stability for the three variants, or if a variant behaves like wild-type in a cellular 6-BT assay, then M1 falls and a non-structural mechanism (M3/M4 or an unknown one) must be sought.

**Honest limits.** The AF3 model is a single static prediction; it lacks hydrogens; it does not give ΔΔG; and the Trx2–ERFAD contact is low-confidence (4/10 models). The holo-complex may not represent the relevant tissue or a chaperone-bound state. eQTL data are whole-blood; tissue-specific effect sizes are unknown. EAS validation is impossible for D564G/T186P (0 % in gnomAD EAS).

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
| **E7** | AF3 variant inputs (05 A180G, 06 D564G, 07 T186P, 08 A180G+D564G, 09 A180G+T186P; seed 1356536054) — **prepared, not submitted** | hypothesis generation | which loop/domain is destabilised |

---

## 6. Limitations and [unverified] items

- **ΔΔG, half-life, abundance, complex amount** — all unmeasured; this work provides static proxies only.
- **H-bond angles** — no hydrogens in AF3 coordinates; distance-based candidates only.
- **Cavity volume** — grid flood-fill found no sealed dry cavity; reported [unverified].
- **Simplified DSSP** — idealised-hydrogen Kabsch–Sander implementation; ±1 residue differences vs canonical DSSP are possible.
- **Trx2–ERFAD contact** — only 4/10 models (PAE ~29); low-confidence.
- **T186P mechanism and the 3.7× effect-size excess** — unresolved; candidates in §3.11.
- **pQTL** — no credible set in Open Targets (Paper 2); not re-queried → [unverified].
- **EAS validation** — D564G and T186P are effectively absent in EAS (gnomADg EAS 0 %).
- **Predictor semantics** — AlphaMissense/REVEL score disease pathogenicity; low scores ≠ no quantitative-trait effect.
- **Nomenclature consequences** — updating Figure/Table labels in Papers 1–2 is outside this preprint.

---

## 7. Reproducibility and data/code availability

All numbers in this manuscript are in `results/verified_numbers.json`, `results/summary_tables.md` and the CSV tables, and are rebuilt by
`python3 scripts/build_results.py`; figures are rebuilt by `python3 scripts/make_figures.py` (numpy + matplotlib, 300 dpi).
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

---

## Appendix. Document metadata and version history

| Item | Value |
|---|---|
| Title | Structural and Evolutionary Dissection of the ERp90 (TXNDC16) 6-Bromotryptophan GWAS Variants: Folding/Stability Loss Converges on a Dosage Axis |
| Author | Gilboda (@gilboda1), Ph.D. |
| Version | 1.0.0 (first edition) |
| **업데이트** | **2026-12-26 15:30 KST** |
| Data timestamp | 2026-12-26 14:25–14:50 KST (structure + DB), data cut-off 2026-12-26 |
| Series | Paper 1: 10.5281/zenodo.25646247 (v1.3.0; Concept 10.5281/zenodo.25646246) · Paper 2: 10.5281/zenodo.25647942 (v1.0.0; Concept 10.5281/zenodo.25647941) · Paper 3: 10.5281/zenodo.XXXXXXXXX (placeholder) |
| Licence | Manuscript, tables, figures: CC BY 4.0 · Code: MIT · AlphaFold Server output: AlphaFold Server Output Terms of Use |
| Status | Computational preprint — not peer reviewed; no wet-lab data; not medical advice |

**Version history**

| Date (KST) | Version | Content | Verification |
|---|---|---|---|
| 2026-12-26 15:45 | v1.0.0 (first edition) | Numbering/domain verification; nomenclature corrections (Thr186Pro, Glu486Lys); distance corrections (52.3/60.5/78.9 Å; 27.63 Å); SASA/DSSP/pLDDT/neighbours; distance map; static steric proxies; interface/PAE/contact-path analysis; Deep-MSA conservation and substitution spectra (n = 9,560 / 18,277); VEP predictors; gnomAD v4 frequencies/constraint; ClinVar/Europe PMC; dosage axis; M1–M5 verdict; effect-size paradox; E1–E7; AF3 variant inputs 05–09 (prepared) | [DB], [calc], [lit], [inference], [unverified] |

*업데이트: 2026-12-26 15:30 KST*
