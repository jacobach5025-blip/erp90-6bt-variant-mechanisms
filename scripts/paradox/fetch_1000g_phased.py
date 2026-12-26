import pysam, numpy as np, time, json
panel={}
for line in open('/workspace/work/ero1a/panel3202.txt'):
    f=line.split()
    if f[0]=='FamilyID': continue
    panel[f[1]]=dict(pop=f[5], sup=f[6], father=f[2], mother=f[3])
u14="https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/20201028_3202_phased/CCDG_14151_B01_GRM_WGS_2020-08-05_chr14.filtered.shapeit2-duohmm-phased.vcf.gz"
tb=pysam.TabixFile(u14)
POS=[52457102,52470537,52514929,52514946,52595817,52472487]
recs={}
for p in POS:
    for line in tb.fetch("chr14", p-1, p):
        f=line.split('\t')
        pos=int(f[1])
        if pos==p:
            recs[p]=f
            print('got', pos, f[3], f[4], len(f), flush=True)
json.dump({str(k):[v[2],v[3],v[4]] for k,v in recs.items()}, open('data/1000g_phased_records_meta.json','w'))
samples=None
# header via VariantFile read of the same region
vf=pysam.VariantFile(u14); samples=list(vf.header.samples)
print('samples',len(samples), flush=True)
keep=[i for i,s in enumerate(samples) if panel.get(s,{}).get('father')=='0' and panel.get(s,{}).get('mother')=='0']
unrel=[samples[i] for i in keep]; sup=np.array([panel[s]['sup'] for s in unrel]); pop=np.array([panel[s]['pop'] for s in unrel])
H={}
for p,f in recs.items():
    gts=[f[9+i].split(':')[0] for i in keep]
    h1=[]; h2=[]
    for g in gts:
        a=g.replace('|','/').split('/')
        if a[0]=='.' or a[1]=='.': h1.append(-1); h2.append(-1)
        else: h1.append(int(a[0])); h2.append(int(a[1]))
    H[p]=np.array([h1,h2]).T  # (n,2)
    print(p, 'alt', f[4], 'ALT freq', (H[p]==1).sum()/(2*len(keep)), flush=True)
np.savez_compressed('data/1000g_phased_haplotypes_6pos.npz', sup=sup, pop=pop, unrel=np.array(unrel), **{f'h_{p}':H[p] for p in POS})
