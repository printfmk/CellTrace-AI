"""Build helpers and version pins."""
from pathlib import Path
import csv, re, json, sqlite3, hashlib, os
from collections import Counter, defaultdict
root=Path(__file__).resolve().parents[1]
data=root/'02_Data'
raw=data/'raw'
kb=root/'03_Knowledge_Base'
out=root/'05_Evidence_Integration'
repos={'costa':('gustavolac/mc38id','f2fb1c7de45d84ea83b119f8d1c4c72268c9bc07'),'wilder':('jaredwilder/mc38-at-least-four-unrelated-tumors','1d55db64e3a87ba2815c89347e4dc136f21dd785')}
C1='costa/tables/supplementary_table_1_studies.tsv'
C2='costa/tables/supplementary_table_2_runs.tsv'
C6='costa/tables/supplementary_table_6_runs_outside_census.tsv'
W='wilder/frozen/final_assignments.tsv'
W2='wilder/frozen/second_run_check.tsv'
WM='wilder/frozen/prjna1226250_four_runs.tsv'
WP=['wilder/frozen/study_tumor_calls_'+x+'_papers.tsv' for x in ['240','rest']]
geo_url='https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc='
def tsv(f):
    with (raw/f).open(encoding='utf-8-sig',newline='') as stream:return list(csv.DictReader(stream,delimiter='\t',quoting=csv.QUOTE_NONE))
def write(path,rows):
    with path.open('w',encoding='utf-8',newline='') as stream:
        w=csv.DictWriter(stream,fieldnames=list(rows[0]),delimiter='\t',lineterminator='\n')
        w.writeheader()
        w.writerows(rows)
def joined(values):return ';'.join(dict.fromkeys(x for x in values if x))
def jsonfile(path):return json.loads(path.read_text(encoding='utf-8-sig'))
def writejson(path,obj):path.write_text(json.dumps(obj,ensure_ascii=False,indent=2)+'\n',encoding='utf8')
def find(p,text):
    m=re.search(p,text,re.M)
    return m.group(1).strip() if m else ''
def uri(filename,line):
    author,path=filename.split('/',1)
    user,sha=repos[author]
    return f'https://github.com/{user}/blob/{sha}/{path}#L{line}'
def verify():
    rows=[]
    for f in sorted((data/'metadata').glob('*.json')):
        i=jsonfile(f)
        path=raw/i['path']
        assert i['sha256']==hashlib.sha256(path.read_bytes()).hexdigest(),f'corrupt snapshot: {path}'
        i['version']=repos[path.relative_to(raw).parts[0]][1] if path.relative_to(raw).parts[0] in repos else ('v14' if path.name=='iclac_v14.xlsx' else 'snapshot')
        rows.append(i)
    assert {r['path'] for r in rows}=={p.relative_to(raw).as_posix() for p in raw.rglob('*') if p.is_file()}
    write(data/'Source_Manifest.tsv',rows)
    return rows
