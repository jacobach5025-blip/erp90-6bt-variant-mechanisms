import json, math
import numpy as np
from statistics import NormalDist
nd=NormalDist()

def z2p(z):  # two-sided normal p
    return math.erfc(abs(z)/math.sqrt(2))
def norm_isf(p):  # two-sided p -> |z|
    return nd.inv_cdf(1-p/2)

# ---------------- GWAS / eQTL inputs ----------------
# CLSA (GCST90200201, N=8,214) SD units; GCKD plasma (GCST90264725, N=4,956); GCKD urine 5-BT (GCST90264678, N=2,802);
# Yang EUR (GCST90616200, N=2,392); METSIM PheWeb C100020414 (N=6,135)
CLSA = {
 'A180G': dict(rsid='rs117463339', beta=-0.90152, se=0.0451165, eaf=0.0297),
 'D564G': dict(rsid='rs61744423', beta=-0.417786, se=0.045136, eaf=0.0302),
 'T186P': dict(rsid='rs141268117', beta=-0.906982, se=0.184475, eaf=0.0018),
 'E486K': dict(rsid='rs7155490', beta=-0.297, se=0.021, eaf=0.1613),
 'eQTL':  dict(rsid='rs113569986', beta=-0.242728, se=0.0302926, eaf=0.0704),
}
GCKD = {
 'A180G': (-0.433, 0.026861), 'D564G': (-0.249789, 0.030105), 'E486K': (-0.153, 0.013), 'eQTL': (-0.101, 0.019),
}
GCKD_urine5BT = {
 'A180G': (-0.298, 0.072), 'D564G': (-0.215, 0.069), 'E486K': (-0.098, 0.030), 'eQTL': (-0.059, 0.044),
}
YANG = {
 'A180G': (-0.0981368, 0.0114286), 'D564G': (-0.053, 0.013), 'E486K': (-0.039, 0.005), 'eQTL': (-0.033, 0.007),
}
METSIM = {
 'A180G': (-1.0, 0.049), 'D564G': (-0.48, 0.043), 'T186P': (-1.1, 0.14), 'E486K': (-0.23, 0.023), 'eQTL': None,
}
# ---------------- v1.4 (2026-12-30): raw-precision override from Paper 2's regional GWAS extracts ----------------
# The v1.3.0 inputs above were hand-rounded (e.g. CLSA A180G -0.90152 / SE 0.0451165; eQTL -0.242728 / 0.0302926).
# When Paper 2's unrounded GWAS Catalog harmonised extracts are present in the sibling repository
# (../ero1a-txndc16-6bt-finemapping/data/extracts/*.tsv.gz), the same betas/SEs/EAFs are re-read from them.
from pathlib import Path as _Path
import gzip as _gzip

_RAW_DIR = _Path(__file__).resolve().parents[3] / 'ero1a-txndc16-6bt-finemapping' / 'data' / 'extracts'


def _load_raw_positions(gzname):
    p = _RAW_DIR / gzname
    if not p.exists():
        return None
    out = {}
    with _gzip.open(p, 'rt') as fh:
        for line in fh:
            c = line.rstrip('\n').split('\t')
            if len(c) < 9:
                continue
            try:
                pos = int(c[1]); beta = float(c[4]); se = float(c[5]); eaf = float(c[6])
            except ValueError:
                continue
            out[pos] = (beta, se, eaf)
    return out


_RAW_SPECS = {
    'CLSA': ('loc_GCST90200201.tsv.gz', {'A180G': 52514946, 'D564G': 52457102, 'T186P': 52514929, 'E486K': 52470537, 'eQTL': 52595817}),
    'GCKD': ('loc_GCST90264725.tsv.gz', {'A180G': 52514946, 'D564G': 52457102, 'E486K': 52470537, 'eQTL': 52595817}),
    'GCKD_urine5BT': ('loc52_GCST90264678.tsv.gz', {'A180G': 52514946, 'D564G': 52457102, 'E486K': 52470537, 'eQTL': 52595817}),
    'YANG': ('loc_GCST90616200.tsv.gz', {'A180G': 52514946, 'D564G': 52457102, 'E486K': 52470537, 'eQTL': 52595817}),
}
_RAW_PRECISION_USED = []
for _cname, (_gz, _posmap) in _RAW_SPECS.items():
    _d = _load_raw_positions(_gz)
    if _d is None:
        print(f'[raw-precision] {_gz} not found — keeping hard-coded (rounded) {_cname} values')
        continue
    _tgt = globals()[_cname]
    for _v, _p in _posmap.items():
        if _p not in _d or _v not in _tgt:
            continue
        _b, _se, _eaf = _d[_p]
        if isinstance(_tgt[_v], dict):
            _tgt[_v]['beta'] = _b; _tgt[_v]['se'] = _se; _tgt[_v]['eaf'] = _eaf
        else:
            _tgt[_v] = (_b, _se)
    _RAW_PRECISION_USED.append(_cname)
print('[raw-precision] overridden from unrounded extracts:', _RAW_PRECISION_USED)

# INTERVAL whole blood eQTL (eQTL Catalogue r8 QTD001000, n=4,729)
INT = {'eQTL': dict(beta=-0.644585, se=0.0269012), 'E486K': dict(beta=-0.309618, se=0.0196525),
       'A180G': dict(beta=0.0777251, se=0.0459305), 'D564G': dict(beta=-0.0972756, se=0.0427238)}
# GTEx v10 eQTL (eQTL Catalogue r8, SD units) from data/eqtl_gtex10_bytissue
import glob, csv
gtex={}
for f in glob.glob('data/eqtl_gtex10_bytissue/*.csv'):
    for row in csv.DictReader(open(f)):
        t=row['tissue']; gtex.setdefault(t,{})[row['rsid']]={'beta':float(row['beta']),'se':float(row['se']),'p':float(row['pvalue']),'maf':float(row['maf'])}
# GTEx API NES (v10) for rs113569986 by tissue
api=json.load(open('data/gtex_singleTissueEqtl_5variants.json'))
nes={}
for r in api['gtex_v10|rs113569986']:
    ts=r['tissueSiteDetailId']
    prev=nes.get(ts)
    if prev is None or r['pValue']<prev['p']: nes[ts]={'nes':r['nes'],'p':r['pValue']}

# ---------------- d50 from GTEx expression distribution ----------------
E=json.load(open('data/gtex_v10_geneExpression_samples.json'))
def d50_invnorm(x):
    x=np.asarray(sorted(x)); n=len(x); med=np.median(x); t=0.5*med
    p=(np.searchsorted(x, t, side='right'))/n
    p=min(max(p, 1e-4), 1-1e-4)
    return -nd.inv_cdf(p)  # magnitude of drop from median (z=0) to 50% median
rng=np.random.default_rng(20261226)
d50={}
for k,v in E.items():
    if not k.startswith('TXNDC16|'): continue
    ts=k.split('|')[1]; x=np.array(v['values'])
    est=d50_invnorm(x)
    bs=[]
    for _ in range(1000):
        bs.append(d50_invnorm(rng.choice(x, size=len(x), replace=True)))
    d50[ts]={'n':len(x),'median_TPM':round(float(np.median(x)),2),'mean_TPM':round(float(x.mean()),2),
             'sd_log2TPM':round(float(np.std(np.log2(np.maximum(x,1e-3)),ddof=1)),3),
             'd50_SD':round(float(est),2),'d50_SD_boot_sd':round(float(np.std(bs)),2),
             'd50_SD_boot95':[round(float(np.percentile(bs,2.5)),2), round(float(np.percentile(bs,97.5)),2)]}
print('d50:', json.dumps(d50, indent=0))

# mapping GTEx API tissue names -> eQTL catalogue tissue names
TISSUE_MAP = {
 'Whole_Blood':({'blood':'QTD000356','INTERVAL':None}, 'blood'),
 'Liver':({'liver':'QTD000266'}, 'liver'),
 'Kidney_Cortex':({'kidney_cortex':'QTD000261'}, 'kidney_cortex'),
 'Small_Intestine_Terminal_Ileum':({'small_intestine':'QTD000321'}, 'small_intestine'),
 'Pancreas':({'pancreas':'QTD000296'}, 'pancreas'),
 'Colon_Transverse':({'colon_transverse':'QTD000231'}, 'colon_transverse'),
 'Stomach':({'stomach':'QTD000331'}, 'stomach'),
 'Testis':({'testis':'QTD000336'}, 'testis'),
 'Artery_Tibial':({'artery_tibial':'QTD000141'}, 'artery_tibial'),
 'Thyroid':({'thyroid':'QTD000341'}, 'thyroid'),
 'Esophagus_Mucosa':({'esophagus_mucosa':'QTD000241'}, 'esophagus_mucosa'),
 'Adipose_Visceral_Omentum':({'adipose_visceral':'QTD000121'}, 'adipose_visceral'),
 'Brain_Hypothalamus':({'brain_hypothalamus':'QTD000186'}, 'brain_hypothalamus'),
 'Lung':({'lung':'QTD000271'}, 'lung'),
 'Nerve_Tibial':({'nerve_tibial':'QTD000286'}, 'nerve_tibial'),
 'Skin_Sun_Exposed_Lower_leg':({'skin_sun_exposed':'QTD000316'}, 'skin_sun_exposed'),
}
res={'slope':{}, 'tissue_models':{}, 'cohort_consistency':{}, 'ld_conditional':{}}
res['raw_precision_overridden_cohorts'] = list(_RAW_PRECISION_USED)
res['raw_precision_note'] = ('v1.4: CLSA/GCKD/GCKD_urine5BT/YANG betas and SEs re-read from Paper 2 unrounded GWAS Catalog harmonised extracts; "raw" res',)

# ---------------- slope: 6-BT per expression SD ----------------
b6 = CLSA['eQTL']['beta']; se6 = CLSA['eQTL']['se']
def ratio(num, senum, den, seden):
    r=num/den
    se=abs(r)*math.sqrt((senum/num)**2 + (seden/den)**2)
    return r, se
s1, s1se = ratio(b6, se6, INT['eQTL']['beta'], INT['eQTL']['se'])
s2, s2se = ratio(CLSA['E486K']['beta'], CLSA['E486K']['se'], INT['E486K']['beta'], INT['E486K']['se'])
res['slope']['INTERVAL_WB_rs113569986']={'slope':s1,'se':s1se,'ci95':[s1-1.96*s1se, s1+1.96*s1se]}
res['slope']['INTERVAL_WB_E486K_rs7155490']={'slope':s2,'se':s2se,'ci95':[s2-1.96*s2se, s2+1.96*s2se]}
# bootstrap CI for slope 1 (parametric)
bs=[]
for _ in range(20000):
    be=rng.normal(INT['eQTL']['beta'], INT['eQTL']['se'])
    bb=rng.normal(b6, se6)
    bs.append(bb/be)
res['slope']['INTERVAL_WB_rs113569986']['boot95']=[float(np.percentile(bs,2.5)), float(np.percentile(bs,97.5))]
# heterogeneity between the two slopes
zdiff=(s2-s1)/math.sqrt(s1se**2+s2se**2)
res['slope']['heterogeneity_two_eQTL']={'diff':s2-s1,'z':zdiff,'p':z2p(zdiff)}
w1=1/s1se**2; w2=1/s2se**2
pooled=(w1*s1+w2*s2)/(w1+w2)
Q=w1*(s1-pooled)**2+w2*(s2-pooled)**2
res['slope']['fixed_IVW']={'pooled':pooled,'se':1/math.sqrt(w1+w2),'Q':Q,'Q_p':z2p(math.sqrt(Q))}
# DerSimonian-Laird random effects
k=2; C=w1+w2-(w1**2+w2**2)/(w1+w2); tau2=max(0,(Q-(k-1))/C)
wr1=1/(s1se**2+tau2); wr2=1/(s2se**2+tau2)
mu=(wr1*s1+wr2*s2)/(wr1+wr2); semu=1/math.sqrt(wr1+wr2)
res['slope']['random_effects_DL']={'mu':mu,'se':semu,'tau':math.sqrt(tau2),'tau2':tau2,'I2':(Q-(k-1))/Q if Q>0 else 0}

# per-tissue slope: 6-BT (CLSA eQTL variant) / expression beta (GTEx v10, SD units)
for ts,(d,cat) in TISSUE_MAP.items():
    catk=list(d)[0]
    if gtex.get(cat) is None: continue
    e=gtex.get(cat).get('rs113569986')
    if e is None: continue
    s_t, se_t = ratio(b6, se6, e['beta'], e['se'])
    res['tissue_models'][ts]={'gtex_eqtl_beta':e['beta'],'gtex_eqtl_se':e['se'],'gtex_eqtl_p':e['p'],
        'gtex_nes_api':nes.get(ts),'slope':s_t,'slope_se':se_t,'d50':d50.get(ts)}

# GTEx v10 whole blood slope too (same as Whole_Blood above)
# For Whole_Blood include INTERVAL-based model separately
res['tissue_models']['Whole_Blood_INTERVAL']={'gtex_eqtl_beta':INT['eQTL']['beta'],'gtex_eqtl_se':INT['eQTL']['se'],
    'slope':s1,'slope_se':s1se,'d50':d50.get('Whole_Blood')}

# ---------------- prediction tests ----------------
def pred_test(obs, obs_se, s, s_se, theta, theta_se=0.0):
    pred=s*theta
    se_pred=math.sqrt((theta*s_se)**2 + (s*theta_se)**2)
    z=(obs-pred)/math.sqrt(obs_se**2+se_pred**2)
    return dict(obs=obs, obs_se=obs_se, pred=round(pred,3), pred_se=round(se_pred,3), ratio=round(obs/pred,2) if pred!=0 else None, z=round(z,2), p=z2p(z))

preds={}
for var in ['A180G','T186P','D564G','E486K']:
    o=CLSA[var]['beta']; ose=CLSA[var]['se']
    row={}
    # (a) assumption beta_exp = -1.0 SD, slope INTERVAL
    row['assume_beta_exp_1SD_INTERVAL_slope']=pred_test(o, ose, s1, s1se, 1.0)
    # (b) complete 1-allele LoF theta = d50 (tissue-specific)
    row['theta_d50']={}
    for ts,(d,cat) in TISSUE_MAP.items():
        if ts not in res['tissue_models']: continue
        tm=res['tissue_models'][ts]; dd=d50.get(ts)
        if dd is None: continue
        row['theta_d50'][ts]=pred_test(o, ose, tm['slope'], tm['slope_se'], dd['d50_SD'], dd['d50_SD_boot_sd'])
    dd=d50.get('Whole_Blood')
    row['theta_d50']['Whole_Blood_INTERVAL']=pred_test(o, ose, s1, s1se, dd['d50_SD'], dd['d50_SD_boot_sd'])
    # (c) implied theta = obs/slope
    row['implied_theta_SD_INTERVAL']={'theta':o/s1, 'se':abs(o/s1)*math.sqrt((ose/o)**2+(s1se/s1)**2)}
    preds[var]=row
res['prediction_tests']=preds

# ---------------- cross-cohort consistency ----------------
cohorts={'CLSA':CLSA,'GCKD_plasma':GCKD,'GCKD_urine5BT':GCKD_urine5BT,'Yang_EUR':YANG,'METSIM':METSIM}
def cochranQ(vals):
    # vals list of (beta, se)
    w=[1/se**2 for b,se in vals]; b=[b for b,se in vals]
    mu=sum(wi*bi for wi,bi in zip(w,b))/sum(w)
    Q=sum(wi*(bi-mu)**2 for wi,bi in zip(w,b))
    df=len(vals)-1
    # chi2 sf via regularized upper incomplete gamma
    from math import exp, lgamma
    def gammaincc(s,x):
        # series / continued fraction (Numerical Recipes)
        if x < s+1:
            # series
            ap=s; summ=1.0/s; delx=summ
            for n in range(1,1000):
                ap+=1; delx*=x/ap; summ+=delx
                if abs(delx)<abs(summ)*1e-12: break
            return 1.0 - summ*exp(-x+s*math.log(x)-lgamma(s))
        b=x+1-s; c=1e30; d=1/b; h=d
        for i in range(1,1000):
            an=-i*(i-s); b+=2; d=an*d+b; 
            if abs(d)<1e-30: d=1e-30
            c=b+an/c
            if abs(c)<1e-30: c=1e-30
            d=1/d; de=d*c; h*=de
            if abs(de-1)<1e-12: break
        return exp(-x+s*math.log(x)-lgamma(s))*h
    p=gammaincc(df/2, Q/2) if df>0 else None
    return mu, Q, df, p
def bs(v):
    return (v['beta'], v['se']) if isinstance(v,dict) else (v[0], v[1])
for var in ['A180G','D564G','T186P','E486K','eQTL']:
    vals=[]; detail={}
    for c,cd in cohorts.items():
        if var in cd and cd[var] is not None:
            b0,s0=bs(cd[var]); vals.append((b0,s0)); detail[c]={'beta':b0,'se':s0,'z':round(b0/s0,2)}
    mu,Q,df,p=cochranQ(vals)
    res['cohort_consistency'][var]={'cohorts':detail,'n_cohorts':len(vals),'Q':round(Q,1),'df':df,'p':p,'I2':round(max(0,(Q-df)/Q)*100,1) if Q>0 else 0}

# within-cohort ratio coding/eQTL
ratios={}
for c,cd in [('CLSA',CLSA),('GCKD_plasma',GCKD),('GCKD_urine5BT',GCKD_urine5BT),('Yang_EUR',YANG)]:
    eq=cd['eQTL']
    eqb,eqse = bs(eq)
    for var in ['A180G','T186P','D564G','E486K']:
        if var not in cd: continue
        b,se=bs(cd[var])
        r,rs=ratio(b,se,eqb,eqse)
        ratios.setdefault(var,{})[c]={'ratio':round(r,2),'se':round(rs,2),'log_ratio':math.log(r),'log_se':rs/r}

res['within_cohort_ratio_vs_eQTL']=ratios
json.dump(res, open('data/stats_results.json','w'), indent=1)
print('\nslope INTERVAL', res['slope']['INTERVAL_WB_rs113569986'])
print('slope E486K', res['slope']['INTERVAL_WB_E486K_rs7155490'])
print('het', res['slope']['heterogeneity_two_eQTL'], 'RE', res['slope']['random_effects_DL'])
for var in ['A180G','T186P','D564G','E486K']:
    print('\n==',var,'implied theta', preds[var]['implied_theta_SD_INTERVAL'])
    print(' assume 1SD:', preds[var]['assume_beta_exp_1SD_INTERVAL_slope'])
    for ts in ['Whole_Blood','Whole_Blood_INTERVAL','Liver','Kidney_Cortex','Small_Intestine_Terminal_Ileum','Pancreas','Colon_Transverse','Stomach','Testis','Artery_Tibial','Thyroid','Esophagus_Mucosa']:
        if ts in preds[var]['theta_d50']:
            x=preds[var]['theta_d50'][ts]; tm=res['tissue_models'].get(ts,{})
            print(f"   {ts:32s} d50={tm.get('d50',{}).get('d50_SD')} slope={tm.get('slope',0):.3f} pred={x['pred']:.3f} z={x['z']:+.2f} p={x['p']:.3g} ratio={x['ratio']}")
print('\ncohort consistency:')
for k,v in res['cohort_consistency'].items(): print(k, v['Q'], v['df'], v['p'], v['I2'])
print('\nratios:')
for k,v in ratios.items(): print(k, v)
