import json, urllib.request, urllib.parse, time
def get(url, tries=3):
    for t in range(tries):
        try:
            with urllib.request.urlopen(url, timeout=120) as r:
                return json.loads(r.read().decode())
        except Exception as e:
            print('ERR', e, url[:120]); time.sleep(2)
    return None
TIS=['Whole_Blood','Liver','Kidney_Cortex','Kidney_Medulla','Small_Intestine_Terminal_Ileum','Pancreas','Colon_Transverse','Stomach','Testis','Artery_Tibial','Thyroid','Esophagus_Mucosa','Brain_Hypothalamus','Adipose_Visceral_Omentum','Lung','Muscle_Skeletal','Cells_Cultured_fibroblasts']
out={}
for gid,name in [('ENSG00000087301.9','TXNDC16'), ('ENSG00000100350.14','FOXRED2')]:
    for ts in TIS:
        url='https://gtexportal.org/api/v2/expression/geneExpression?'+urllib.parse.urlencode({'gencodeId':gid,'tissueSiteDetailId':ts,'datasetId':'gtex_v10'})
        d=get(url)
        if d is None: continue
        if isinstance(d.get('data'),list) and len(d['data'])>0:
            rec=d['data'][0]
            out[f'{name}|{ts}']={'n':len(rec['data']),'unit':rec.get('unit'),'values':rec['data']}
            print(name, ts, len(rec['data']), rec.get('unit'), flush=True)
        else:
            print(name, ts, 'no data', flush=True)
        time.sleep(0.2)
json.dump(out, open('data/gtex_v10_geneExpression_samples.json','w'))
# median expression both genes
med={}
for gid,name in [('ENSG00000087301.9','TXNDC16'), ('ENSG00000100350.14','FOXRED2')]:
    url='https://gtexportal.org/api/v2/expression/medianGeneExpression?'+urllib.parse.urlencode({'gencodeId':gid,'datasetId':'gtex_v10','itemsPerPage':200})
    med[name]=get(url)['data']
json.dump(med, open('data/gtex_v10_medianGeneExpression.json','w'))
print('median rows', {k:len(v) for k,v in med.items()})
