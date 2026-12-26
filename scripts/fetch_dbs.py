"""Fetch public DB annotations for the 14q TXNDC16(ERp90) variants (Ensembl VEP+variation, gnomAD GraphQL, ClinVar, Europe PMC)."""
import json, os, time, requests

HERE = os.path.dirname(os.path.abspath(__file__))
DB = os.path.join(HERE, "db"); os.makedirs(DB, exist_ok=True)
S = requests.Session()
S.headers.update({"User-Agent": "research-script/1.0", "Accept": "application/json"})

def save(name, obj):
    with open(os.path.join(DB, name), "w") as fh:
        json.dump(obj, fh, ensure_ascii=False, indent=1)
    print("saved", name, type(obj), (len(obj) if hasattr(obj, '__len__') else ''))

def get(url, params=None, tries=3):
    for k in range(tries):
        try:
            r = S.get(url, params=params, timeout=120)
            if r.status_code == 200:
                return r.json()
            print("HTTP", r.status_code, url[:120])
            if r.status_code == 429:
                time.sleep(2); continue
            return {"_http_status": r.status_code, "_text": r.text[:500]}
        except Exception as e:
            print("ERR", e); time.sleep(2)
    return None

RS = {
    "rs117463339": "A180G", "rs141268117": "T186S", "rs61744423": "D564G",
    "rs113569986": "GPR137C_intron_eQTLlead", "rs7155490": "E486*", "rs12588865": "intron",
    "rs11623681": "3UTR", "rs145600547": "ERO1A_indel",
}

# ---- Ensembl VEP (by ID) with plugins ----
for rs in RS:
    d = get(f"https://rest.ensembl.org/vep/human/id/{rs}",
            {"content-type": "application/json", "CADD": 1, "REVEL": 1, "AlphaMissense": 1})
    save(f"vep_full_{rs}.json", d)
    time.sleep(0.5)

# ---- Ensembl variation ----
for rs in RS:
    d = get(f"https://rest.ensembl.org/variation/human/{rs}", {"content-type": "application/json", "pops": 1})
    save(f"ensvar_{rs}.json", d)
    time.sleep(0.4)

# ---- gnomAD v4 GraphQL ----
GQ = """
query V($id: String!) {
  variant(variantId: $id, dataset: gnomad_r4) {
    variantId
    chrom pos ref alt
    rsids
    genome { ac an af homozygote_count populations { id ac an } }
    exome { ac an af homozygote_count populations { id ac an } }
    flags
    lof
    lof_filter
    lof_flags
    transcript_consequences { gene_id gene_symbol consequence_terms canonical mane_select hgvsc hgvsp amino_acids protein_start protein_end }
    in_silico_predictors { id prediction score }
  }
}
"""
VAR_IDS = {  # GRCh38 ref-alt (Ensembl variation allele_string told us)
    "rs117463339": "14-52514946-G-C",
    "rs141268117": "14-52514949-T-G",
    "rs61744423": "14-52457102-T-C",
    "rs113569986": "14-52595817-?",  # fill after inspecting ensvar
    "rs7155490": "14-52470537-C-T",
}
def gql(q, v=None):
    r = requests.post("https://gnomad.broadinstitute.org/api", json={"query": q, "variables": v or {}}, timeout=120,
                      headers={"Content-Type": "application/json", "User-Agent": "research-script/1.0"})
    if r.status_code == 200:
        return r.json()
    return {"_http_status": r.status_code, "_text": r.text[:500]}

out = {}
for rs, vid in VAR_IDS.items():
    if "?" in vid: continue
    out[rs] = gql(GQ, {"id": vid})
    print(rs, vid, "->", "ok" if "data" in out[rs] else out[rs])
    time.sleep(0.3)
save("gnomad_variants.json", out)

# gene constraint for TXNDC16 (ENSG00000087301)
GG = """
query G($id: String!) {
  gene(gene_id: $id, reference_genome: GRCh38) {
    gene_id gene_symbol
    gnomad_constraint { pLI oe_lof oe_lof_lower oe_lof_upper oe_lof_upper_rank oe_mis oe_mis_upper mis_z lof_z exp_lof exp_lof_hi obs_lof obs_mis exp_mis o/e_loef_flags }
    gnomad_oe_lof { group ac an oe lof_upper lower_ci upper_ci }
    gnomad_oe_mis { group ac an oe }
    clinvar_variants { clinical_significance hgvsp variant_id}
  }
}
"""
cons = gql(GG, {"id": "ENSG00000087301"})
save("gnomad_gene_TXNDC16.json", cons)
# also FOXRED2 for comparison
try:
    cons2 = gql(GG, {"id": "ENSG00000186023"})
    save("gnomad_gene_FOXRED2.json", cons2)
except Exception as e:
    print(e)

# ---- ClinVar via NCBI E-utilities ----
terms = {"TXNDC16_gene": 'TXNDC16[gene]', "TXNDC16_broad": 'TXNDC16', "rs117463339": 'rs117463339',
         "rs141268117": 'rs141268117', "rs61744423": 'rs61744423', "rs7155490": 'rs7155490'}
clin = {}
for k, term in terms.items():
    r = requests.get("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi",
                     params={"db": "clinvar", "term": term, "retmode": "json", "retmax": 50}, timeout=60)
    try:
        clin[k] = r.json()
    except Exception:
        clin[k] = {"_status": r.status_code, "_text": r.text[:300]}
    time.sleep(0.4)
save("clinvar_search.json", clin)

# ---- Europe PMC literature counts/titles ----
queries = ['"TXNDC16"', '"ERp90"', '"ERp90" AND "FOXRED2"', '"TXNDC16" AND "FOXRED2"', '"ERp90" AND "structure"',
           '"TXNDC16" AND "knockout"', '"ERp90" AND "Riemer"', '"TXNDC16" AND "bromotryptophan"',
           '"TXNDC16" AND "variant"', '"ERp90" AND "disulfide"', '"TXNDC16" AND "eQTL"',
           '"FOXRED2" AND "ERp90" AND "2011"']
epmc = {}
for q in queries:
    r = get("https://www.ebi.ac.uk/europepmc/webservices/rest/search",
            {"query": q, "format": "json", "pageSize": 25, "resultType": "lite"})
    epmc[q] = r
    time.sleep(0.4)
save("europepmc_queries.json", epmc)

print("done")
