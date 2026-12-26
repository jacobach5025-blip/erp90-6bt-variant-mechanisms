"""Domain-level structure/evolution asymmetry analysis for ERp90 (Trx1-Trx5), 20 AF3 models.
Outputs: data/domain_structure.json
"""
import os, sys, json, time
import numpy as np
sys.path.insert(0, '/workspace/research/erfad-6bt/erp90-mechanism-deepdive')
import structlib as S

ROOT='/workspace/research/erfad-6bt'
MODELS = {
 'WT':   (f'{ROOT}/af3/fold_erfad_erp90_fad_ndp_npb29_model_{{i}}.cif'),
 'A180G':(f'{ROOT}/af3_a180g/fold_erfad_erp90_a180g_fad_ndp_npb29_model_{{i}}.cif'),
 'D564G':(f'{ROOT}/af3_d564g/fold_erfad_erp90_d564g_fad_ndp_npb29_model_{{i}}.cif'),
 'T186P':(f'{ROOT}/af3_t186p/fold_erfad_erp90_t186p_fad_ndp_npb29_model_{{i}}.cif'),
}
DOMAINS = [('Trx1',1,103),('Trx2',104,223),('Trx3',224,314),('linker1',315,366),
           ('Trx4',367,466),('linker2',467,505),('Trx5',506,695),('Cterm',696,798)]
def dom_of(seq):
    for name,a,b in DOMAINS:
        if a<=seq<=b: return name
    return None

def load(path):
    atoms=S.parse_cif_atoms(path)
    arr=S.build_atom_arrays(atoms)
    return arr

def residue_domain(seq_arr, chain_mask):
    """per-atom domain labels for chain B atoms"""
    out=[]
    for s in seq_arr[chain_mask]:
        out.append(dom_of(int(s)))
    return np.array(out)

def res_min_dist(xyz1, seq1, xyz2, seq2, cutoff=4.5):
    """residue-residue min heavy atom distance <= cutoff. returns set of (seq1,seq2) pairs and min dist per seq1"""
    ia, ib, dd = S.neighbor_pairs(xyz1, xyz2, cutoff)
    pairs=set(); mind={}
    for a,b,d in zip(ia,ib,dd):
        pairs.add((int(seq1[a]), int(seq2[b])))
        s=int(seq1[a])
        if s not in mind or d<mind[s]: mind[s]=float(d)
    return pairs, mind

def sasa_residue(xyz, elem, seq, n_points=256):
    rad=np.array([S.VDW.get(e,1.7) for e in elem])
    s=S.sasa(xyz, rad, n_points=n_points, probe=1.4)
    res={}
    for i,sq in enumerate(seq):
        res.setdefault(int(sq),0.0)
        res[int(sq)]+=float(s[i])
    return res

out={'domains':DOMAINS, 'models':{}}
t0=time.time()
for variant, tmpl in MODELS.items():
    out['models'][variant]=[]
    for mi in range(5):
        path=tmpl.format(i=mi)
        arr=load(path)
        ch=arr['chain']; seq=arr['seq']; comp=arr['comp']; atom=arr['atom']; xyz=arr['xyz']; pl=arr['plddt']
        elem=np.array([S.elem_of(a.strip('"')) for a in atom])
        B=ch=='B'; A=ch=='A'
        xb, sb, compb, atb, plb = xyz[B], seq[B], comp[B], atom[B], pl[B]
        xa, sa = xyz[A], seq[A]
        domb=residue_domain(seq, B)
        # 1) ERFAD interface per domain (<=4.5 A heavy atom)
        pairs, mind = res_min_dist(xb, sb, xa, sa, 4.5)
        iface_res=set(p[0] for p in pairs)
        # 2) inter-domain contacts within B (<=4.5 A), excluding same domain and adjacent sequence neighbors <=2
        # use residue-level min distances: compute via neighbor_pairs on B
        ia, ib, dd = S.neighbor_pairs(xb, xb, 4.5)
        dom_mind={}
        pair_contact={}
        seen=set()
        for a,b in zip(ia,ib):
            if a>=b: continue
            r1=int(sb[a]); r2=int(sb[b])
            if r1==r2: continue
            if abs(r1-r2)<=1: continue  # peptide neighbor skip (we aggregate at residue level anyway)
            d1=dom_of(r1); d2=dom_of(r2)
            if d1==d2: continue
            key=(d1,d2) if d1<d2 else (d2,d1)
            # residue pair contact set
            seen.add((key, min(r1,r2), max(r1,r2)))
        pair_res=set((k,r1,r2) for k,r1,r2 in seen)
        contact_pairs=sorted(set((k[0],k[1]) for k,r1,r2 in pair_res))
        for (d1,d2) in contact_pairs:
            key=f'{d1}-{d2}'
            if key in pair_contact: continue
            # residue-level min distance between domain pair
            j1=np.isin(domb,[d1]); j2=np.isin(domb,[d2])
            p2, m2 = res_min_dist(xb[j1], sb[j1], xb[j2], sb[j2], 4.5)
            pair_contact[key]={'n_res_pairs_4.5':len(p2), 'min_dist':round(min(m2.values()) if m2 else None,3) if m2 else None}
        # contact frequency per domain pair: count of residue-residue contact pairs at residue level
        pair_counts={}
        for k,r1,r2 in pair_res:
            key=f'{k[0]}-{k[1]}'; pair_counts[key]=pair_counts.get(key,0)+1
        # 3) disulfides: SG-SG
        sg_idx=np.where(B & (np.char.upper(comp)=='CYS') & (np.char.upper(atom)=='SG'))[0]
        sg_seq=seq[sg_idx]; sg_xyz=xyz[sg_idx]
        ds=[]
        for i in range(len(sg_idx)):
            for j in range(i+1,len(sg_idx)):
                d=float(np.linalg.norm(sg_xyz[i]-sg_xyz[j]))
                if d<4.0:
                    ds.append({'c1':int(sg_seq[i]),'c2':int(sg_seq[j]),'d':round(d,2),
                               'dom1':dom_of(int(sg_seq[i])),'dom2':dom_of(int(sg_seq[j]))})
        cys_all=sorted(set(int(s) for s in sb[np.char.upper(compb)=='CYS']))
        # per-domain metrics
        dom_stats={}
        for name,a,b in DOMAINS:
            m=np.array([dom_of(int(s))==name for s in sb])
            dd_=domb[m]
            iface=[r for r in iface_res if dom_of(r)==name]
            dom_stats[name]={
              'n_res':int(len(set(sb[m].tolist()))),
              'n_iface_res_4.5':len(iface),
              'min_dist_ERFAD': round(float(min([mind[r] for r in iface])) if iface else float(np.min(np.linalg.norm(xb[m][:,None,:]-xa[None,:,:],axis=2))),2),
              'plddt_CA_mean': round(float(np.mean(plb[m & (np.char.upper(atb)=='CA')])),2),
              'n_CYS': sum(1 for c in cys_all if dom_of(c)==name),
            }
        rec={'variant':variant,'model':mi,
             'iface_total_res':len(iface_res),
             'iface_by_domain':{k:v['n_iface_res_4.5'] for k,v in dom_stats.items()},
             'dom_stats':dom_stats,
             'interdomain_contact_pairs':pair_counts,
             'disulfides':ds,
             'cys_residues':cys_all}
        out['models'][variant].append(rec)
        print(variant, mi, 'iface', rec['iface_by_domain'], 'disulfides', [(d['c1'],d['c2'],d['d']) for d in ds], 't', round(time.time()-t0,1), flush=True)
json.dump(out, open('data/domain_structure.json','w'))
print('saved')
