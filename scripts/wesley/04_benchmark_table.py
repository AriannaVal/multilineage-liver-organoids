from pathlib import Path
import csv, collections, hashlib, re

root = Path.cwd()
src = root / 'mapping/Wesley_noKupffer'
out = root / 'revision_wesley_noKupffer/tables'
out.mkdir(parents=True, exist_ok=True)
def read(p):
    with p.open() as f:
        return list(csv.DictReader(f))
rows = read(src/'query_predictions.csv')
assert len(rows) == len({r['barcode'] for r in rows}) == 52819
ref = read(src/'reference_metadata.csv')
assert len(ref) == 13208
assert {r['source_file'] for r in ref} == {'Hepatocytes','Cholangiocytes','Endothelial','Stellate'}
assert all(r['reference_lineage'] != 'Macrophage' for r in ref)
author_states = {x['reference_label'] for x in ref}
assert all(r['predicted.label'] in author_states for r in rows)
counts, totals, supports = collections.Counter(), collections.Counter(), collections.Counter()
statuses = ['Supported','Low-confidence','Unresolved']
for r in rows:
    lineage = r['predicted.lineage']
    assert lineage != 'Macrophage'
    status = ('Unresolved' if lineage in {'Unassigned','Unresolved epithelial'} else
              'Supported' if float(r['predicted.lineage.score']) >= .5 and float(r['lineage_margin']) >= .15 else 'Low-confidence')
    assert status == {'Supported':'Supported','Low confidence':'Low-confidence','Unresolved reference':'Unresolved'}[r['mapping_support']]
    counts[r['query_label'],lineage,status] += 1
    totals[r['query_label']] += 1
    supports[status] += 1
populations = ['Cholangiocyte-1','Cholangiocyte-2','Cholangiocyte-3','Cholangiocyte-4','Hepatocytes','HP-1','HP-2','HP-3','HSC activated','HSC quiescent','LSEC','Vascular-Endothelial','Off-target']
assert set(totals) == set(populations)
lineages = sorted({r['reference_lineage'] for r in ref})
result = []
for pop in populations:
    for lineage in lineages:
        for status in statuses:
            n = counts[pop,lineage,status]
            result.append([pop,'Wesley (Kupffer excluded)',lineage,status,n,totals[pop],100*n/totals[pop]])
    assert sum(counts[pop,l,s] for l in lineages for s in statuses) == totals[pop]
headers = ['Query population','Reference','Assigned lineage','Support category','Cells (n)','Population cells (N)','Percent of original population']
with (out/'population_lineage_support.csv').open('w',newline='') as f:
    w=csv.writer(f);w.writerow(headers);w.writerows(result)
with (out/'support_summary.csv').open('w',newline='') as f:
    w=csv.writer(f);w.writerow(['Support category','Cells (n)','Query cells (N)','Percent'])
    for s in statuses:w.writerow([s,supports[s],len(rows),100*supports[s]/len(rows)])
(src/'final_table_verification.txt').write_text(
    'PASS: 13,208 reference cells; four deposited compartments; no Kupffer input.\n'
    'PASS: all predicted author states occur in reference metadata.\n'
    'PASS: unchanged support thresholds; 13 exhaustive population partitions.\n'
    f'Counts: {dict(supports)}\n'
    'Reference restriction excludes Kupffer by design; this does not validate biological accuracy.\n'
    'UMAP is recalculated, not the published global embedding.\n'
    'Source SHA256: '+hashlib.sha256((src/'query_predictions.csv').read_bytes()).hexdigest()+'\n')
print(dict(supports), 'Verified detail rows:',len(result))
