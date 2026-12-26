import duckdb, pandas as pd, time, sys, os
con=duckdb.connect(); con.execute("LOAD httpfs;"); con.execute("SET http_timeout=120000;")
base="http://ftp.ebi.ac.uk/pub/databases/spot/eQTL/r8/sumstats/"
posix="52514946,52514929,52457102,52470537,52595817"
DATASETS = {
 'blood':'QTD000356','liver':'QTD000266','kidney_cortex':'QTD000261','small_intestine':'QTD000321',
 'pancreas':'QTD000296','colon_transverse':'QTD000231','stomach':'QTD000331','testis':'QTD000336',
 'artery_tibial':'QTD000141','thyroid':'QTD000341','esophagus_mucosa':'QTD000241','adipose_visceral':'QTD000121',
 'brain_hypothalamus':'QTD000186','lung':'QTD000271','nerve_tibial':'QTD000286','skin_sun_exposed':'QTD000316',
}
os.makedirs('data/eqtl_gtex10_bytissue', exist_ok=True)
for name in sys.argv[1:]:
    qtd=DATASETS[name]
    fp=f'data/eqtl_gtex10_bytissue/{name}.csv'
    if os.path.exists(fp): print('skip', name); continue
    ds=f'QTS000015/{qtd}'
    u=base+ds+"/"+qtd+".all.parquet"
    q=f"""SELECT '{name}' tissue, '{qtd}' qtd, gene_id, position, ref, alt, rsid, pvalue, beta, se, maf FROM read_parquet('{u}')
    WHERE chromosome='14' AND position IN ({posix}) AND gene_id='ENSG00000087301'"""
    t0=time.time()
    try:
        df=con.execute(q).df()
        df.to_csv(fp, index=False)
        print(name, qtd, 'rows', len(df), 'time', round(time.time()-t0,1), flush=True)
    except Exception as e:
        print('ERR', name, e, flush=True)
