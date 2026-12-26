import json, urllib.request, urllib.parse, time, sys

VARIANTS = {
 'rs113569986': 'chr14_52595817_G_A_b38',
 'rs117463339': 'chr14_52514946_G_C_b38',
 'rs141268117': 'chr14_52514929_T_G_b38',
 'rs61744423': 'chr14_52457102_T_C_b38',
 'rs7155490': 'chr14_52470537_C_T_b38',
}
def get(url, tries=3):
    for t in range(tries):
        try:
            with urllib.request.urlopen(url, timeout=60) as r:
                return json.loads(r.read().decode())
        except Exception as e:
            print('ERR', e, url[:100]); time.sleep(2)
    return None

out = {}
for ds in ['gtex_v10', 'gtex_v8']:
    for rs, vid in VARIANTS.items():
        rows=[]; page=0
        while True:
            url = ('https://gtexportal.org/api/v2/association/singleTissueEqtl?'
                   + urllib.parse.urlencode({'variantId': vid, 'datasetId': ds, 'itemsPerPage': 250, 'page': page}))
            d = get(url)
            if d is None: break
            rows += d.get('data', [])
            pi = d.get('paging_info', {})
            page += 1
            if page >= pi.get('numberOfPages', 1): break
            time.sleep(0.3)
        out[f'{ds}|{rs}'] = rows
        print(ds, rs, len(rows), flush=True)
json.dump(out, open('data/gtex_singleTissueEqtl_5variants.json','w'))
