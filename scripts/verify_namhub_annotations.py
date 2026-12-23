"""Check that live Synapse annotations and RecordSet rows exactly match the mapping CSVs.

Compares every file's annotations, each Dataset's NAMPortalDataset annotations and
every RecordSet row (by upsert key) with what the mapping CSVs say, after the same
filtering apply_namhub_annotations.py does (schema fields only, no empty values).

Usage: python verify_namhub_annotations.py MAPPINGS_DIR GSE274451_RECORDS_DIR CURATOR_DIR
"""
import sys
import synapseclient, csv, json, io, requests, collections, glob, os
syn=synapseclient.login(silent=True)
M, R = sys.argv[1], sys.argv[2]
sch={os.path.basename(p)[:-5]: json.load(open(p)) for p in glob.glob(os.path.join(sys.argv[3], '*.json'))}
def norm(v):
    if isinstance(v,str): v=json.loads(v) if v.startswith('[') else v
    out=[]
    for x in (v if isinstance(v,list) else [v]):
        s=str(x)
        try: f=float(s); s=str(int(f)) if f==int(f) else str(f)
        except ValueError: pass
        out.append(s)
    return sorted(out)
def live(eid): return {k:norm(v['value']) for k,v in syn.restGET(f'/entity/{eid}/annotations2')['annotations'].items()}
def expected(row, t):
    props=sch[t]['properties']; return {k:norm(v) for k,v in row.items() if k in props and v not in ('',None,'[]')}
def diff(a,b): return {k:(a.get(k),b.get(k)) for k in set(a)|set(b) if a.get(k)!=b.get(k)}
report=collections.Counter(); issues=[]
for acc,ds in {'GSE274451':'syn78405056','GSE267139':'syn78434439','GSE195688':'syn78434293'}.items():
    for r in csv.DictReader(open(f'{M}/{acc}/file_annotations.csv')):
        e,g=expected(r,r['template']),live(r['syn_id'])
        report[(acc,'files exact' if e==g else 'files DIFFER')]+=1
        if e!=g: issues.append((acc,r['syn_id'],diff(e,g)))
    d={x['field']:x['value'] for x in csv.DictReader(open(f'{M}/{acc}/dataset_annotations.csv')) if x['field']!='(removed)'}
    e,g=expected(d,'NAMPortalDataset'),live(ds)
    report[(acc,'dataset exact' if e==g else 'dataset DIFFERS')]+=1
    if e!=g: issues.append((acc,ds,diff(e,g)))
def rs_rows(rid):
    e=syn.restGET(f'/entity/{rid}')
    for _ in range(3):
        d=syn._getFileHandleDownload(e['dataFileHandleId'], rid, objectType='FileEntity')
        r=requests.get(d['preSignedURL'])
        if r.ok and not r.text.lstrip().startswith('<'): return list(csv.DictReader(io.StringIO(r.text)))
    raise RuntimeError(f'{rid}: could not download CSV ({r.status_code})')
recs=[('GSE274451','Individual','syn78730679',[R+'/individual.csv'],['StudyId','IndividualId']),
      ('GSE274451','IBDDiagnosis','syn78730680',[R+'/ibd_diagnosis.csv'],['StudyId','IndividualId','Diagnosis']),
      ('GSE274451','Treatment','syn78730681',[R+'/treatment.csv'],['StudyId','IndividualId','TherapeuticAgent']),
      ('GSE274451','Biospecimen','syn78730682',[R+'/biospecimen.csv'],['StudyId','BiospecimenId']),
      ('study syn74568095','Individual','syn78730623',[M+'/GSE267139/individual.csv',M+'/GSE195688/individual.csv'],['StudyId','IndividualId']),
      ('study syn74568095','Biospecimen','syn78730624',[M+'/GSE267139/biospecimen.csv',M+'/GSE195688/biospecimen.csv'],['StudyId','BiospecimenId'])]
for who,rec,rid,srcs,key in recs:
    exp={}
    for s in srcs:
        for r in csv.DictReader(open(s)): exp[tuple(r[k] for k in key)]=expected(r,rec)
    got={tuple(r[k] for k in key):expected(r,rec) for r in rs_rows(rid)}
    same=sum(1 for k in exp if got.get(k)==exp[k])
    report[(who,f'{rec} rows exact {same}/{len(exp)}, extra {len(set(got)-set(exp))}')]+=1
    issues+=[(who,rec,k,diff(exp[k],got.get(k) or {})) for k in exp if got.get(k)!=exp[k]]
for k,v in sorted(report.items()): print(k, v)
print('issues:', len(issues)); [print('  ',i) for i in issues[:12]]
