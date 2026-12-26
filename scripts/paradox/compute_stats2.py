import json, math
from statistics import NormalDist
import numpy as np
nd=NormalDist()
def z2p(z): return math.erfc(abs(z)/math.sqrt(2))

S=json.load(open('data/stats_results.json'))
CLSA={'A180G':(-0.90152,0.0451165),'D564G':(-0.417786,0.045136),'T186P':(-0.906982,0.184475),'E486K':(-0.297,0.021),'eQTL':(-0.242728,0.0302926)}
INT={'eQTL':(-0.644585,0.0269012),'E486K':(-0.309618,0.0196525)}
TM=S['tissue_models']; D50={k:v for k,v in S['tissue_models'].items()}

out={}
# (1) corrected prediction tests: predicted beta = - slope * theta  (theta = positive expression loss in SD)
def ptest(obs, obs_se, slope, slope_se, theta, theta_se=0.0):
    pred=-slope*theta
    se_pred=math.sqrt((theta*slope_se)**2 + (slope*theta_se)**2)
    se_tot=math.sqrt(obs_se**2+se_pred**2)
    z=(obs-pred)/se_tot
    return dict(obs=obs, obs_se=obs_se, pred=round(pred,3), pred_se=round(se_pred,3),
                obs_over_pred=round(obs/pred,2), z=round(z,2), p=z2p(z))
pt={}
for var in ['A180G','T186P','D564G','E486K']:
    o,ose=CLSA[var]
    row={}
    # (a) assume beta_exp = -1.0 SD, INTERVAL slope
    row['assume_beta_exp_1.0SD_slope_INTERVAL']=ptest(o,ose,S['slope']['INTERVAL_WB_rs113569986']['slope'],S['slope']['INTERVAL_WB_rs113569986']['se'],1.0)
    # (a2) assume beta_exp=-1.0 SD, GTEx v10 WB slope
    wb=TM['Whole_Blood']
    row['assume_beta_exp_1.0SD_slope_GTExWB']=ptest(o,ose,wb['slope'],wb['slope_se'],1.0)
    # (b) complete 1-allele LoF: theta = d50 per tissue
    row['theta_d50']={}
    for ts in ['Whole_Blood','Liver','Kidney_Cortex','Small_Intestine_Terminal_Ileum','Pancreas','Colon_Transverse','Stomach','Testis']:
        tm=TM[ts]; d=tm['d50']
        row['theta_d50'][ts]=ptest(o,ose,tm['slope'],tm['slope_se'],d['d50_SD'],d['d50_SD_boot_sd'])
    d=TM['Whole_Blood']['d50'] if isinstance(TM['Whole_Blood'].get('d50'),dict) else None
    row['theta_d50']['Whole_Blood_INTERVAL']=ptest(o,ose,S['slope']['INTERVAL_WB_rs113569986']['slope'],S['slope']['INTERVAL_WB_rs113569986']['se'],0.95,0.05)
    # (c) random-effects slope (two eQTL variants) x whole-blood d50
    re=S['slope']['random_effects_DL']
    row['random_effects_slope_x_d50_WB']=ptest(o,ose,re['mu'],re['se'],0.95,0.05)
    # (d) implied theta (SD) by slope model
    row['implied_theta_SD']={
      'INTERVAL':round(o/S['slope']['INTERVAL_WB_rs113569986']['slope'],2),
      'GTExWB':round(o/wb['slope'],2),
      'SI':round(o/TM['Small_Intestine_Terminal_Ileum']['slope'],2),
      'Pancreas':round(o/TM['Pancreas']['slope'],2),
      'Colon':round(o/TM['Colon_Transverse']['slope'],2),
      'Kidney':round(o/TM['Kidney_Cortex']['slope'],2),
      'Liver':round(o/TM['Liver']['slope'],2),
      'Testis':round(o/TM['Testis']['slope'],2)}
    pt[var]=row
out['prediction_tests_corrected']=pt

# (2) ratio heterogeneity across cohorts (log scale)
from math import exp, lgamma
def gammaincc(s,x):
    if x < s+1:
        ap=s; summ=1.0/s; delx=summ
        for n in range(1,1000):
            ap+=1; delx*=x/ap; summ+=delx
            if abs(delx)<abs(summ)*1e-12: break
        return 1.0 - summ*exp(-x+s*math.log(x)-lgamma(s))
    b=x+1-s; c=1e30; d=1/b; h=d
    for i in range(1,1000):
        an=-i*(i-s); b+=2; d=an*d+b
        if abs(d)<1e-30: d=1e-30
        c=b+an/c
        if abs(c)<1e-30: c=1e-30
        d=1/d; de=d*c; h*=de
        if abs(de-1)<1e-12: break
    return exp(-x+s*math.log(x)-lgamma(s))*h
def Q_from_logs(logs,ses):
    w=[1/s**2 for s in ses]; mu=sum(wi*li for wi,li in zip(w,logs))/sum(w)
    Q=sum(wi*(li-mu)**2 for wi,li in zip(w,logs)); df=len(logs)-1
    p=gammaincc(df/2,Q/2) if df>0 else None
    return mu,Q,df,p
rh={}
for var,r in S['within_cohort_ratio_vs_eQTL'].items():
    logs=[v['log_ratio'] for v in r.values()]; ses=[v['log_se'] for v in r.values()]
    mu,Q,df,p=Q_from_logs(logs,ses)
    # pooled estimate excluding noisy urine
    keep=[k for k in r if 'urine' not in k]
    mu2,Q2,df2,p2=Q_from_logs([r[k]['log_ratio'] for k in keep],[r[k]['log_se'] for k in keep])
    rh[var]={'pooled_ratio':round(math.exp(mu2),2),'ci95':[round(math.exp(mu2-1.96/math.sqrt(sum(1/r[k]['log_se']**2 for k in keep))),2), round(math.exp(mu2+1.96/math.sqrt(sum(1/r[k]['log_se']**2 for k in keep))),2)],
             'cohorts_used':keep,'Q':round(Q2,1),'df':df2,'p':p2, 'all4_Q':round(Q,1),'all4_p':p}
out['ratio_pooled']=rh

# (3) eQTL effect size comparison: tissue vs INTERVAL and vs GTEx WB
eq={}
for ts in ['Whole_Blood','Liver','Kidney_Cortex','Small_Intestine_Terminal_Ileum','Pancreas','Colon_Transverse','Stomach','Testis']:
    b=TM[ts]['gtex_eqtl_beta']; se=TM[ts]['gtex_eqtl_se']
    z_int=(b-INT['eQTL'][0])/math.sqrt(se**2+INT['eQTL'][1]**2)
    eq[ts]={'beta':b,'se':se,'diff_vs_INTERVAL':round(b-INT['eQTL'][0],3),'z_vs_INTERVAL':round(z_int,2),'p_vs_INTERVAL':z2p(z_int)}
b=INT['eQTL'][0]; se=INT['eQTL'][1]; wb=TM['Whole_Blood']
z_wb=(b-wb['gtex_eqtl_beta'])/math.sqrt(se**2+wb['gtex_eqtl_se']**2)
eq['INTERVAL_vs_GTExWB']={'INTERVAL':b,'GTExWB':wb['gtex_eqtl_beta'],'diff':round(b-wb['gtex_eqtl_beta'],3),'z':round(z_wb,2),'p':z2p(z_wb)}
out['eqtl_tissue_comparison']=eq

# (4) LD & conditional from phased 1000G
d=np.load('data/1000g_phased_haplotypes_6pos.npz', allow_pickle=True)
sup=d['sup']
def hap(p): return d[f'h_{p}'].reshape(-1)
def ld(p,q,mask):
    a=hap(p)[mask]; b=hap(q)[mask]
    ok=(a>=0)&(b>=0); a=a[ok]; b=b[ok]
    pa=a.mean(); pb=b.mean(); pab=(a*b).mean(); D=pab-pa*pb
    Dmax=min(pa*(1-pb),(1-pa)*pb) if D>=0 else min(pa*pb,(1-pa)*(1-pb))
    r=D/math.sqrt(pa*(1-pa)*pb*(1-pb)) if pa*(1-pa)*pb*(1-pb)>0 else float('nan')
    return dict(n_haps=int(len(a)), f_a=round(float(pa),5), f_b=round(float(pb),5), r=round(float(r),4), r2=round(float(r*r),6),
                Dprime=round(float(D/Dmax),3) if Dmax>0 else None,
                haps_11_10_01_00=[int(((a==1)&(b==1)).sum()),int(((a==1)&(b==0)).sum()),int(((a==0)&(b==1)).sum()),int(((a==0)&(b==0)).sum())])
ldout={}
for region in ['ALL','EUR','EAS','AFR','SAS','AMR']:
    mh=np.repeat(sup==region if region!='ALL' else sup!='',2)
    ldout[region]={
      'A180G_T186P':ld(52514946,52514929,mh),
      'A180G_D564G':ld(52514946,52457102,mh),
      'A180G_rs113569986':ld(52514946,52595817,mh),
      'T186P_D564G':ld(52514929,52457102,mh),
      'T186P_rs113569986':ld(52514929,52595817,mh),
      'D564G_rs113569986':ld(52457102,52595817,mh),
      'A180G_E486K':ld(52514946,52470537,mh),
      'rs113569986_E486K':ld(52595817,52470537,mh),
      'GTExWBtop_rs117748435_E486K':ld(52472487,52470537,mh),
    }
out['ld_phased_1000g']=ldout
# conditional z for T186P | A180G using LD r from 1000G EUR and ALL
zA=CLSA['A180G'][0]/CLSA['A180G'][1]; zT=CLSA['T186P'][0]/CLSA['T186P'][1]
cond={}
for reg in ['EUR','ALL']:
    r=ldout[reg]['A180G_T186P']['r']
    zc=(zT - r*zA)/math.sqrt(1-r*r)
    zc2=(zA - r*zT)/math.sqrt(1-r*r)
    cond[reg]={'r':r,'z_T_given_A':round(zc,2),'p_T_given_A':z2p(zc),'z_A_given_T':round(zc2,2),'p_A_given_T':z2p(zc2),
               'z_uncond_T':round(zT,2),'z_uncond_A':round(zA,2)}
out['conditional_z']=cond
# T186P beta unchanged after conditioning (approx): beta_cond = beta_T - r*(se_T/se_A)*beta_A ... use exact from stepwise doc: -0.907 (SE 0.184)
json.dump(out, open('data/stats_results_added.json','w'), indent=1)

print('== corrected predictions (A180G)')
for k,v in pt['A180G'].items():
    if isinstance(v,dict) and 'pred' in v: print('  ',k, v)
print('A180G implied theta', pt['A180G']['implied_theta_SD'])
print('== ratio pooled'); 
for k,v in rh.items(): print(' ',k,v)
print('== eqtl cmp'); print(json.dumps(eq, indent=0))
print('== LD A180G/T186P EUR', ldout['EUR']['A180G_T186P'], 'ALL', ldout['ALL']['A180G_T186P'])
print('== conditional', cond)
