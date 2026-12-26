"""Per-domain sequence/evolution/surface metrics: charge, hydrophobic SASA fraction, sequons, MSA conservation, WT within-run RMSD."""
import os, sys, json
import numpy as np
sys.path.insert(0, '/workspace/research/erfad-6bt/erp90-mechanism-deepdive')
import structlib as S
ROOT='/workspace/research/erfad-6bt'
DOMAINS = [('Trx1',1,103),('Trx2',104,223),('Trx3',224,314),('linker1',315,366),
           ('Trx4',367,466),('linker2',467,505),('Trx5',506,695),('Cterm',696,798)]
def dom_of(s):
    for n,a,b in DOMAINS:
        if a<=s<=b: return n
    return None
THREE2ONE={'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLN':'Q','GLU':'E','GLY':'G','HIS':'H','ILE':'I',
'LEU':'L','LYS':'K','MET':'M','PHE':'F','PRO':'P','SER':'S','THR':'T','TRP':'W','TYR':'Y','VAL':'V'}
HYDRO=set('AVLIMFWY')
CHARGED_POS=set('KR'); CHARGED_NEG=set('DE')

def kabsch_rmsd(P,Q):
    # P,Q: (n,3); center and optimal rotation
    Pc=P-P.mean(0); Qc=Q-Q.mean(0)
    H=Pc.T@Qc
    U,Sv,Vt=np.linalg.svd(H)
    d=np.sign(np.linalg.det(Vt.T@U.T))
    D=np.diag([1,1,d])
    R=Vt.T@D@U.T
    Prot=Pc@R.T
    return float(np.sqrt(((Prot-Qc)**2).sum(1).mean()))

models={}
for v,tmpl in [('WT',f'{ROOT}/af3/fold_erfad_erp90_fad_ndp_npb29_model_{{i}}.cif'),
               ('A180G',f'{ROOT}/af3_a180g/fold_erfad_erp90_a180g_fad_ndp_npb29_model_{{i}}.cif'),
               ('D564G',f'{ROOT}/af3_d564g/fold_erfad_erp90_d564g_fad_ndp_npb29_model_{{i}}.cif'),
               ('T186P',f'{ROOT}/af3_t186p/fold_erfad_erp90_t186p_fad_ndp_npb29_model_{{i}}.cif')]:
    models[v]=[S.build_atom_arrays(S.parse_cif_atoms(tmpl.format(i=i))) for i in range(5)]

# sequence from WT model 0 chain B
arr=models['WT'][0]; ch=arr['chain']; B=ch=='B'; seq=arr['seq']; comp=arr['comp']
seen={}
for s,c in zip(seq[B], comp[B]):
    if int(s) not in seen: seen[int(s)]=THREE2ONE.get(c,'X')
aseq=''.join(seen[i] for i in range(1,799))
print('seq len', len(aseq), aseq[145:170])
with open('data/ERp90_mature_sequence.txt','w') as f: f.write(aseq+'\n')

# sequons N-X-S/T (X != P)
sequons=[]
for i in range(len(aseq)-2):
    if aseq[i]=='N' and aseq[i+1]!='P' and aseq[i+2] in 'ST':
        sequons.append((i+1, aseq[i:i+3], dom_of(i+1), i+2))  # 1-based start, motif, domain, 1-based S/T pos
print('sequons:', sequons)
# sequons overlapping variant sites (mature 153,159,537)
for r in [153,159,537]:
    near=[(s,m,d) for s,m,d,st in sequons if abs(s-r)<=3]
    print('variant mature', r, 'sequon within 3:', near)

# MSA conservation per domain from a3m
A3M=f'{ROOT}/af3/msas/fold_erfad_erp90_fad_ndp_npb29_unpaired_msa_chains_b.a3m'
seqs=[]
with open(A3M) as fh:
    cur=None
    for line in fh:
        if line.startswith('>'): seqs.append([])
        else: seqs[-1].append(line.strip())
def clean(parts):
    s=''.join(parts)
    return ''.join(ch for ch in s if ch.isupper() or ch=='-')
S2=[clean(x) for x in seqs]
L=len(S2[0]); S2=[x for x in S2 if len(x)==L]
print('MSA n', len(S2), 'L', L)
arrM=np.array([list(x) for x in S2])
q=aseq
cons=np.zeros(L); gap=np.zeros(L)
for j in range(L):
    col=arrM[:,j]; ng=col[col!='-']
    cons[j]=100.0*(ng==q[j]).sum()/len(ng) if len(ng) else 0
    gap[j]=100.0*(col=='-').mean()
dom_msa={}
for n,a,b in DOMAINS:
    cons_d=cons[a-1:b]; gap_d=gap[a-1:b]
    dom_msa[n]={'mean_cons_all':round(float(cons_d.mean()),1),'mean_cons_gap_lt_50':round(float(cons_d[gap_d<50].mean()),1) if (gap_d<50).any() else None,
                'median_cons':round(float(np.median(cons_d)),1),'mean_gap':round(float(gap_d.mean()),1),
                'n_positions':b-a+1,'n_gap_lt_50':int((gap_d<50).sum()),'n_cons_ge80':int((cons_d>=80).sum())}
print('MSA domain:', json.dumps(dom_msa, indent=0))

# per-domain charge & hydrophobic SASA (WT model 0, DB-only SASA)
arr=models['WT'][0]; xyz=arr['xyz']; elem=np.array([S.elem_of(a.strip('"')) for a in arr['atom']])
s_all=S.sasa(xyz[B], np.array([S.VDW.get(e,1.7) for e in elem[B]]), n_points=256, probe=1.4)
sb=seq[B]
dom_surf={}
for n,a,b in DOMAINS:
    idxs=np.where(B)[0]
    m=np.array([dom_of(int(s))==n for s in sb])
    res_sasa={}
    for k,i in enumerate(idxs):
        r=int(seq[i]); res_sasa.setdefault(r,0.0); res_sasa[r]+=float(s_all[k])
    tot=sum(res_sasa.values())
    hyd=sum(v for r,v in res_sasa.items() if THREE2ONE.get('', 'X') or True if aseq[r-1] in HYDRO)
    pos=sum(1 for r in range(a,b+1) if aseq[r-1] in CHARGED_POS); neg=sum(1 for r in range(a,b+1) if aseq[r-1] in CHARGED_NEG)
    dom_surf[n]={'net_charge_KR_minus_DE':pos-neg,'n_K_R':pos,'n_D_E':neg,'n_hydrophobic':sum(1 for r in range(a,b+1) if aseq[r-1] in HYDRO),
                 'hydrophobic_SASA_frac':round(hyd/tot,3) if tot>0 else None,'total_SASA':round(tot,1),
                 'mean_SASA_per_res':round(tot/(b-a+1),1), 'n_res':b-a+1}
print('dom surf:', json.dumps(dom_surf, indent=0))

# WT within-run RMSD per domain (10 pairs, CA)
def ca_coords(arr, dom):
    ch=arr['chain']; seq=arr['seq']; atom=arr['atom']; xyz=arr['xyz']
    m=(ch=='B')&(np.char.upper(atom)=='CA')
    s=seq[m]; x=xyz[m]
    a,b=[(a,b) for n,a,b in DOMAINS if n==dom][0]
    sel=np.array([a<=int(v)<=b for v in s])
    # order by seq
    idx=np.argsort(s[sel].astype(int))
    return x[sel][idx]
rmsd={}
for n,a,b in DOMAINS:
    vals=[]
    for i in range(5):
        for j in range(i+1,5):
            P=ca_coords(models['WT'][i], n); Q=ca_coords(models['WT'][j], n)
            vals.append(kabsch_rmsd(P,Q))
    rmsd[n]={'mean':round(float(np.mean(vals)),3),'sd':round(float(np.std(vals,ddof=1)),3),'min':round(float(min(vals)),3),'max':round(float(max(vals)),3),'n_pairs':len(vals)}
    print('RMSD', n, rmsd[n])
# variant runs within-run too (same domain)
for v in ['A180G','D564G','T186P']:
    rmsd[v]={}
    for n,a,b in DOMAINS:
        vals=[]
        for i in range(5):
            for j in range(i+1,5):
                vals.append(kabsch_rmsd(ca_coords(models[v][i], n), ca_coords(models[v][j], n)))
        rmsd[v][n]={'mean':round(float(np.mean(vals)),3),'sd':round(float(np.std(vals,ddof=1)),3)}

out={'sequence':aseq,'sequons':[{'start':s,'motif':m,'domain':d,'st_pos':st} for s,m,d,st in sequons],
     'msa_domain':dom_msa,'dom_surf':dom_surf,'within_run_ca_rmsd':rmsd}
json.dump(out, open('data/domain_seq_msa_rmsd.json','w'))
print('saved')
