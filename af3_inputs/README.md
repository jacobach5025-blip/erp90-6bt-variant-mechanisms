# ERp90 변이체 AF3 입력 JSON (제3편 후속)

> **업데이트: 2026-12-26 17:30 KST** · AlphaFold Server Output Terms of Use 적용 (`../terms_of_use.md`)

**상태 (v1.2.0):** `05`(Ala180Gly, `ERFAD_ERp90_A180G_FAD_NDP_NPB29`, seed 1356536054), `06`(Asp564Gly, `ERFAD_ERp90_D564G_FAD_NDP_NPB29`), `07`(Thr186Pro, `ERFAD_ERp90_T186P_FAD_NDP_NPB29`)가 **모두 실행 완료되어 WT 5모델과 함께 20모델 통합 비교 분석을 마쳤다**(`MANUSCRIPT.md` §3.12, `results/af3_trio_*`, `scripts/analyze_af3_trio.py`, 그림 4). `08`(A180G+D564G), `09`(A180G+T186P)는 미제출.

기존 `publish/erfad-6bt-holo-audit/inputs/05_af3_erp90_a180g.json`(ERFAD_ERp90_A180G_FAD_NDP_NPB29, seed 1356536054)을
템플릿으로 만든 동일 시드·동일 5-chain 입력 4종. 성숙 ERp90(798 aa) 기준 치환 위치:

- 153 = UniProt 180 (Ala180Gly, rs117463339)  ← 05에 이미 G
- 159 = UniProt 186 (Thr186Pro, rs141268117; 6-BT 효과대립유전자 G가 Pro)
- 537 = UniProt 564 (Asp564Gly, rs61744423)

| 파일 | job name | 153 / 159 / 537 | 상태 |
|---|---|---|---|
| 05_af3_erp90_a180g.json | ERFAD_ERp90_A180G_FAD_NDP_NPB29 | G / T / D | **완료 · 분석(§3.12.1, v1.1.0·v1.2.0)** |
| 06_af3_erp90_d564g.json | ERFAD_ERp90_D564G_FAD_NDP_NPB29 | A / T / G | **완료 · 분석(§3.12.2, v1.2.0)** |
| 07_af3_erp90_t186p.json | ERFAD_ERp90_T186P_FAD_NDP_NPB29 | A / P / D | **완료 · 분석(§3.12.3, v1.2.0)** |
| 08_af3_erp90_a180g_d564g.json | ERFAD_ERp90_A180G_D564G_FAD_NDP_NPB29 | G / T / G | 미제출 |
| 09_af3_erp90_a180g_t186p.json | ERFAD_ERp90_A180G_T186P_FAD_NDP_NPB29 | G / P / D | 미제출 |

결과 요약(v1.2.0, 20모델): AF3는 정적 예측(ΔΔG·반감기 아님)이며, D564G B:537 Cα pLDDT −3.92·turn 534–544 이동(0.554 Å)·537 Cα 1.39 Å, T186P φ159 −99.1→−78.3°·ψ158 −21.7→−51.4°·turn 155–163 이동(0.186 Å), A180G Cβ 소실만. 전역 접힘·계면·Gate·FAD–NADPH 기하는 20모델 모두 불변, has_clash 0.

주의: AF3는 정적 예측(ΔΔG·반감기 아님). `Thr186Ser`는 초희귀 A 대립유전자(6-BT 효과대립유전자 아님) — 필요 시 07의 index 158을 P→S로.
