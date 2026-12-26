# ERp90 변이체 AF3 입력 JSON (제3편 후속, 미제출)

> **업데이트: 2026-12-26 15:30 KST** · AlphaFold Server Output Terms of Use 적용 (`../terms_of_use.md`)

기존 `publish/erfad-6bt-holo-audit/inputs/05_af3_erp90_a180g.json`(ERFAD_ERp90_A180G_FAD_NDP_NPB29, seed 1356536054)을
템플릿으로 만든 동일 시드·동일 5-chain 입력 4종. 성숙 ERp90(798 aa) 기준 치환 위치:

- 153 = UniProt 180 (Ala180Gly, rs117463339)  ← 05에 이미 G
- 159 = UniProt 186 (Thr186Pro, rs141268117; 6-BT 효과대립유전자 G가 Pro)
- 537 = UniProt 564 (Asp564Gly, rs61744423)

| 파일 | job name | 153 / 159 / 537 |
|---|---|---|
| 06_af3_erp90_d564g.json | ERFAD_ERp90_D564G_FAD_NDP_NPB29 | A / T / G |
| 07_af3_erp90_t186p.json | ERFAD_ERp90_T186P_FAD_NDP_NPB29 | A / P / D |
| 08_af3_erp90_a180g_d564g.json | ERFAD_ERp90_A180G_D564G_FAD_NDP_NPB29 | G / T / G |
| 09_af3_erp90_a180g_t186p.json | ERFAD_ERp90_A180G_T186P_FAD_NDP_NPB29 | G / P / D |

주의: AF3는 정적 예측(ΔΔG·반감기 아님). `Thr186Ser`는 초희귀 A 대립유전자(6-BT 효과대립유전자 아님) — 필요 시 07의 index 158을 P→S로.
