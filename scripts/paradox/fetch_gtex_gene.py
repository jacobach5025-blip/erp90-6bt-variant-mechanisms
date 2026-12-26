import json, urllib.request, urllib.parse, time
TISSUES = ['Whole_Blood','Liver','Kidney_Cortex','Kidney_Medulla','Small_Intestine_Terminal_Ileum','Pancreas',
 'Colon_Transverse','Colon_Sigmoid','Stomach','Testis','Artery_Tibial','Thyroid','Esophagus_Mucosa',
 'Cells_Cultured_fibroblasts','Brain_Hypothalamus','Adipose_Visceral_Omentum','Lung','Muscle_Skeletal',
 'Adipose_Subcutaneous','Artery_Aorta','Skin_Sun_Exposed_Lower_leg','Nerve_Tibial','Esophagus_Muscularis','Breast_Mammary_Tissue']
def get(url, tries=3):
    for t in range(tries):
        try:
            with urllib.request.urlopen(url, timeout=90) as r:
                return json.loads(r.read().decode())
        except Exception as e:
            print('ERR', e); time.sleep(2)
    return None
out={}
for ds, gid in [('gtex_v10','ENSG00000087301.9'), ('gtex_v8','ENSG00000087301.8')]:
    for ts in TISSUES:
        rows=[]; page=0
        while True:
            url='https://gtexportal.org/api/v2/association/singleTissueEqtl?'+urllib.parse.urlencode({'gencodeId':gid,'tissueSiteDetailId':ts,'datasetId':ds,'itemsPerPage':250,'page':page})
            d=get(url)
            if d is None: break
            rows += d.get('data',[])
            pi=d.get('paging_info') or {}
            page+=1
            if page>=pi.get('numberOfPages',1): break
        out[f'{ds}|{ts}']=rows
        print(ds, ts, len(rows), flush=True)
json.dump(out, open('data/gtex_gene_TXNDC16_by_tissue.json','w'))
