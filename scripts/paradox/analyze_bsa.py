"""Buried surface area (BSA): ERFAD-ERp90 interface by ERp90 domain, and inter-domain BSA within ERp90 (WT 5 models)."""
import os, sys, json, time
import numpy as np
sys.path.insert(0, '/workspace/research/erfad-6bt/erp90-mechanism-deepdive')
import structlib as S
ROOT='/workspace/research/erfad-6bt'
MODELS=[f'{ROOT}/af3/fold_erfad_erp90_fad_ndp_npb29_model_{i}.cif' for i in range(5)]
DOMAINS = [('Trx1',1,103),('Trx2',104,223),('Trx3',224,314),('linker1',315,366),
           ('Trx4',367,466),('linker2',467,505),('Trx5',506,695),('Cterm',696,798)]
def dom_of(s):
    for n,a,b in DOMAINS:
        if a<=s<=b: return n
    return None
def sasa_per_atom(xyz, elem, pts=256):
    rad=np.array([S.VDW.get(e,1.7) for e in elem])
    return S.sasa(xyz, rad, n_points=pts, probe=1.4)

out=[]
t0=time.time()
for mi,path in enumerate(MODELS):
    atoms=S.parse_cif_atoms(path); arr=S.build_atom_arrays(atoms)
    ch=arr['chain']; seq=arr['seq']; xyz=arr['xyz']; atom=arr['atom']
    elem=np.array([S.elem_of(a.strip('"')) for a in atom])
    B=ch=='B'; A=ch=='A'
    xb, sb, eb = xyz[B], seq[B], elem[B]
    xa, ea = xyz[A], elem[A]
    # ERFAD-ERp90 interface BSA (ERp90 side)
    s_b = sasa_per_atom(xb, eb, 256)
    xab=np.vstack([xa,xb]); eab=np.concatenate([ea,eb])
    s_ab = sasa_per_atom(xab, eab, 256)[len(xa):]
    d_sasa = s_b - s_ab
    rec={'model':mi,'interface_BSA_ERp90_side':{},
         'interface_BSA_total_ERp90_side':float(d_sasa.sum())}
    for n,a,b in DOMAINS:
        m=np.array([dom_of(int(s))==n for s in sb])
        rec['interface_BSA_ERp90_side'][n]=round(float(d_sasa[m].sum()),1)
    # inter-domain BSA within chain B
    dom_idx={n: np.array([dom_of(int(s))==n for s in sb]) for n,a,b in DOMAINS}
    # contact pairs at <=4.5 A
    ia, ib, dd = S.neighbor_pairs(xb, xb, 4.5)
    pairs=set()
    for i,j in zip(ia,ib):
        r1=int(sb[i]); r2=int(sb[j])
        if r1==r2 or abs(r1-r2)<=1: continue
        d1=dom_of(r1); d2=dom_of(r2)
        if d1==d2: continue
        pairs.add(tuple(sorted((d1,d2))))
    # single-domain SASA
    sd={}
    for n,a,b in DOMAINS:
        m=dom_idx[n]
        sd[n]=sasa_per_atom(xb[m], eb[m], 128)
    inter={}
    for d1,d2 in sorted(pairs):
        m=dom_idx[d1]|dom_idx[d2]
        dd_=dom_idx[d1]
        su=sasa_per_atom(xb[m], eb[m], 128)
        bsa_total = sd[d1].sum()+sd[d2].sum()-su.sum()
        # per-side buried: residues of d1 lose SASA when d2 present
        mask_in_union = dom_idx[d1][m]
        s1_union = su[mask_in_union].sum()
        bsa_d1 = sd[d1].sum()-s1_union
        inter[f'{d1}|{d2}']={'BSA_total':round(float(bsa_total),1),'BSA_side_'+d1:round(float(bsa_d1),1)}
    rec['interdomain_BSA']=inter
    out.append(rec)
    print(mi, 'iface BSA total', round(float(d_sasa.sum()),1), rec['interface_BSA_ERp90_side'], 't', round(time.time()-t0,1), flush=True)
    print('   interdomain', {k:v['BSA_total'] for k,v in inter.items()}, flush=True)
json.dump(out, open('data/domain_bsa_wt5.json','w'))
print('saved')
