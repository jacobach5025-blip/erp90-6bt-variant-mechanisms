import json, math
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
plt.rcParams['font.family']='Noto Sans CJK KR'
plt.rcParams['axes.unicode_minus']=False

st=json.load(open('data/stats_results_added.json'))
pt=st['prediction_tests_corrected']['A180G']
ds=json.load(open('data/domain_summary.json'))
dm=json.load(open('data/domain_seq_msa_rmsd.json'))
dstruct=json.load(open('data/domain_structure.json'))

fig=plt.figure(figsize=(15.5,12.5), dpi=300)
gs=fig.add_gridspec(2,2, hspace=0.42, wspace=0.30, left=0.075, right=0.955, top=0.895, bottom=0.065)

# ---------- Panel A ----------
ax=fig.add_subplot(gs[0,0])
lab=[('Whole_Blood_INTERVAL','전혈 INTERVAL eQTL\n(slope 0.377)'),
     ('Whole_Blood','전혈 GTEx v10'),
     ('Small_Intestine_Terminal_Ileum','소장 (terminal ileum)'),
     ('Colon_Transverse','결장 (transverse)'),
     ('Stomach','위'),
     ('Pancreas','췌장'),
     ('Liver','간'),
     ('Kidney_Cortex','신장 피질'),
     ('Testis','고환')]
vals=[]; ses=[]; labels=[]; zs=[]
for k,l in lab:
    v=pt['theta_d50'][k]; vals.append(-v['pred']); ses.append(v['pred_se']); labels.append(l); zs.append(v['z'])
re=pt['random_effects_slope_x_d50_WB']; vals.append(-re['pred']); ses.append(re['pred_se']); labels.append('두 eQTL 변이\n랜덤효과 기울기'); zs.append(re['z'])
y=np.arange(len(vals))
cols=['#d62728']+['#3b6ea5']*(len(vals)-2)+['#6a3d9a']
ax.barh(y, vals, xerr=ses, color=cols, alpha=0.88, height=0.66, capsize=3)
obs=0.90152; obs_se=0.0451
ax.axvspan(obs-1.96*obs_se, obs+1.96*obs_se, color='#ffbf00', alpha=0.40, zorder=0)
ax.axvline(obs, color='black', lw=2.0, ls='--')
ax.text(obs+0.04, -1.15, f'A180G 관측  |β|=0.902 ± 0.045', fontsize=8, va='center', ha='left')
for i,(v,se,z) in enumerate(zip(vals,ses,zs)):
    ax.text(v+se+0.03, i, f'obs/pred={obs/abs(v):.2f},  z={z:+.2f}', va='center', ha='left', fontsize=7.0)
ax.set_yticks(y); ax.set_yticklabels(labels, fontsize=7.6)
ax.invert_yaxis()
ax.set_xlabel('「1대립유전자 완전 상실」 예측 6-BT 효과 |β| (SD, CLSA 스케일)', fontsize=8.3)
ax.set_title('A. 3.7× 역설: 스케일을 바꾸면 예측치가 관측과 만난다\n(예측 = 기울기 × d50[조직]; 오차막대 = 예측 SE)', fontsize=9.3)
ax.set_xlim(0, 2.75)
ax.tick_params(axis='x', labelsize=7.5)
ax.set_ylim(len(vals)-0.4, -1.55)

# ---------- Panel B ----------
ax=fig.add_subplot(gs[0,1])
xx=np.linspace(-1.15,0.05,100)
for s,c in [(0.37656,'#1f77b4'),(0.95925,'#2ca02c')]:
    ax.plot(xx, s*xx, color=c, lw=1.8, alpha=0.7)
ax.plot([], [], color='#1f77b4', lw=1.8, label='slope 0.377 (95% CI 0.279–0.474)')
ax.plot([], [], color='#2ca02c', lw=1.8, label='slope 0.959 (0.781–1.138)')
ax.errorbar(-0.644585,-0.242728,xerr=1.96*0.0269,yerr=1.96*0.0303,fmt='o',ms=8,color='#1f77b4',capsize=3,lw=1.5)
ax.annotate('rs113569986\n(INTERVAL 전혈)',(-0.644585,-0.242728),xytext=(-0.63,0.0-0.06),fontsize=7.6)
ax.errorbar(-0.309618,-0.297,xerr=1.96*0.01965,yerr=1.96*0.021,fmt='o',ms=8,color='#2ca02c',capsize=3,lw=1.5)
ax.annotate('rs7155490 E486K\n(INTERVAL 전혈)',(-0.309618,-0.297),xytext=(-0.30,-0.40),fontsize=7.6)
ax.errorbar(-0.184025,-0.242728,xerr=1.96*0.03998,fmt='s',mfc='none',mec='#1f77b4',ms=8,capsize=3)
ax.annotate('같은 rs113569986의 GTEx v10 전혈 eQTL β=−0.184\n→ slope 1.32 (INTERVAL과 3.5배 불일치, z=9.6)',(-0.184,-0.243),xytext=(-0.76,-0.805),fontsize=7.2,color='#1f77b4')
ax.axhline(-0.90152, color='black', ls='--', lw=1.6)
ax.text(-1.12,-0.875,'A180G 관측 −0.902',fontsize=8)
for xv,lb in [(0.95,'전혈 d50=0.95'),(1.58,'간 1.58'),(2.59,'소장 2.59')]:
    ax.plot([-xv],[-0.90152],marker='v',color='#d62728',ms=7)
ax.annotate('▼ 완전 LoF d50: 전혈 0.95 / 간 1.58 / 소장 2.59 SD',(-1.10,-0.955),fontsize=7.2,color='#d62728')
ax.set_xlim(-1.17,0.10); ax.set_ylim(-1.0,0.03)
ax.axhline(0,color='grey',lw=0.6); ax.axvline(0,color='grey',lw=0.6)
ax.set_xlabel('발현 β (SD/대립유전자)', fontsize=8.3)
ax.set_ylabel('6-BT β (SD/대립유전자, CLSA)', fontsize=8.3)
ax.set_title('B. 기울기 이질성: 두 eQTL 변이의 기울기가 2.5배 다르다\n(I²=97%, 차이 z=5.6, p=1.9e-8)', fontsize=9.3)
ax.legend(fontsize=7.0, loc='lower right', frameon=False)
ax.tick_params(labelsize=7.5)

# ---------- Panel C ----------
ax=fig.add_subplot(gs[1,0])
doms=['Trx1','Trx2','Trx3','linker1','Trx4','linker2','Trx5','Cterm']
bs=ds['bsa_wt5']
erfad=[bs['ERFAD_'+d]['mean'] for d in doms]
erfad_sd=[bs['ERFAD_'+d]['sd'] for d in doms]
inter={d:0.0 for d in doms}
for k,v in bs.items():
    if not k.startswith('inter_'): continue
    d1,d2=k[len('inter_'):].split('|')
    for d in (d1,d2): inter[d]+=v['mean']/2
x=np.arange(len(doms)); w=0.4
ax.bar(x-w/2, erfad, w, yerr=erfad_sd, capsize=3, color='#3b6ea5', label='ERFAD 계면 BSA (ERp90 쪽, WT 5모델)')
ax.bar(x+w/2, [inter[d] for d in doms], w, color='#e69138', label='인접 도메인 BSA 합 (쌍별 매몰면적/2, WT 5모델)')
ax.axvspan(-0.5, 2.5, color='#cfe2f3', alpha=0.40, zorder=0)
ax.text(1.0, 2150, 'Trx1–Trx2–Trx3 코어\n(Trx1–Trx3 직접 접촉 0/20모델)', ha='center', fontsize=7.4)
for i,d in enumerate(doms):
    ax.text(i-w/2, erfad[i]+erfad_sd[i]+30, f'{erfad[i]:.0f}', ha='center', fontsize=6.5)
    ax.text(i+w/2, inter[d]+30, f'{inter[d]:.0f}', ha='center', fontsize=6.5)
ax.set_xticks(x); ax.set_xticklabels(doms, fontsize=7.8)
ax.set_ylabel('매몰 표면적 (Å²)', fontsize=8.3)
ax.set_ylim(0,2600)
ax.legend(fontsize=6.8, loc='upper left', frameon=False)
ax.set_title('C. Trx2 vs Trx5 비대칭: Trx2=Trx1–3 코어의 가교, Trx5=말단 대형 도메인\n(Trx2 ERFAD 계면 183±165 Å² vs Trx5 799±15 Å²)', fontsize=9.3)
ax.tick_params(labelsize=7.5)

# ---------- Panel D ----------
ax=fig.add_subplot(gs[1,1])
cons=[dm['msa_domain'][d]['mean_cons_all'] for d in doms]
rmsd=[dm['within_run_ca_rmsd'][d]['mean'] for d in doms]
plddt=[np.mean([mm['dom_stats'][d]['plddt_CA_mean'] for mm in dstruct['models']['WT']]) for d in doms]
ax.bar(x, cons, 0.6, color=['#9fc5e8']*3+['#cccccc']+['#9fc5e8']+['#cccccc']+['#f6b26b']+['#cccccc'], label='Deep MSA 평균 보존도 (%)')
ax.set_ylabel('Deep MSA 평균 보존도 (%)', fontsize=8.3)
ax.set_ylim(0,72)
for i,c in enumerate(cons): ax.text(i, c-4.8 if doms[i]=='Cterm' else c+1.2, f'{c:.1f}', ha='center', fontsize=7.0, color='white' if doms[i]=='Cterm' else 'black')
ax2=ax.twinx()
ax2.plot(x, rmsd, 'ko-', ms=6, lw=1.6, label='WT within-run Cα RMSD (Å, 10쌍)')
ax2.plot(x, np.array(plddt)/100, 's--', color='#555555', ms=5, lw=1.2, label='pLDDT(CA)/100')
for i,r in enumerate(rmsd):
    if r>1: ax2.text(i, r*1.25, f'{r:.1f}', ha='center', fontsize=6.8)
    elif doms[i]=='Trx5': ax2.text(i, r*0.70, f'{r:.2f}', ha='center', fontsize=6.5)
    else: ax2.text(i, r*1.6+0.03, f'{r:.2f}', ha='center', fontsize=6.5)
ax2.set_yscale('log'); ax2.set_ylim(0.05, 80)
ax2.set_yticks([0.1,1,10]); ax2.set_yticklabels(['0.1','1','10'], fontsize=7.5)
ax2.set_ylabel('RMSD (Å, log) · pLDDT×0.01', fontsize=8.0)
ax.set_xticks(x); ax.set_xticklabels(doms, fontsize=7.8)
h1,l1=ax.get_legend_handles_labels(); h2,l2=ax2.get_legend_handles_labels()
ax.legend(h1+h2, l1+l2, fontsize=6.6, loc='upper left', frameon=False)
ax.set_title('D. Trx2는 고보존·저유연·코어 매몰 / Trx5는 저보존·유연·말단\n(Trx2: MSA 52.5%, RMSD 0.213 Å, C189–C199 이황화 / Trx5: 35.7%, 0.416 Å, 이황화 없음)', fontsize=9.3)
ax.tick_params(labelsize=7.5)

fig.suptitle('ERp90(TXNDC16) Trx2 vs Trx5 — 3.7× 역전·역설의 통계·물리 해부 (2026-12-26)', fontsize=13)
fig.text(0.985,0.012,'업데이트: 2026-12-26 18:25 KST · 길보다(@gilboda1), Ph.D. · 데이터: 로컬+공개 API/문헌 [DB확인·자체분석]', ha='right', fontsize=7.5, color='#444444')
out='/workspace/research/erfad-6bt/paradox-trx2-vs-trx5.png'
fig.savefig(out, dpi=300)
print('saved', out)
