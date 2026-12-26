"""Read-only exact identifier lookup. Does not perform fuzzy joins."""
from pathlib import Path
from contextlib import closing
import re, sqlite3
DB=Path(__file__).with_name('celltrace.db')

def _selected_runs(con,row,keys):
    # A sample may have several technical runs. At a run entry point,
    # recompute evidence for the requested run, retaining sibling IDs only.
    from evidence import annotate
    runs=row['srr'].split(';')
    row['sample_runs']=row['srr']
    if all(run in keys for run in runs):
        return row  # The stored evidence covers exactly this set of runs.
    row['srr']=';'.join(run for run in runs if run in keys)
    row['ena_locator']=';'.join(loc for run,loc in zip(runs,row['ena_locator'].split(';')) if run in keys)
    row['note']='仅审查请求的测序编号。同一 BioSample 的其他测序不用于本条身份判断。'
    records=[dict(r) for r in con.execute('SELECT * FROM calls WHERE bioproject=? ORDER BY rowid',(row['bioproject'],))]
    archive=[dict(r) for r in con.execute('SELECT * FROM archive_runs WHERE biosample=?',(row['biosample'],))]
    annotate([row],records,archive)
    return row

def query_runs(accessions: list[str])->list[dict]:
    """Resolve only listed sequencing runs, with at most one row per sample."""
    keys={v.strip().upper() for v in accessions}
    keys={v for v in keys if re.fullmatch(r'[SED]RR[0-9]+',v)}
    if not keys:return []
    with closing(sqlite3.connect(DB.as_uri()+'?mode=ro',uri=True)) as con:
        con.row_factory=sqlite3.Row
        con.execute('PRAGMA query_only=ON')
        ids=sorted(keys)
        rows={}
        for i in range(0,len(ids),500):
            chunk=ids[i:i+500]
            marks=','.join('?' for _ in chunk)
            sql=f'SELECT s.rowid AS _id,s.* FROM samples s WHERE s.rowid IN (SELECT sample_row FROM lookup WHERE accession IN ({marks}))'
            for result in con.execute(sql,chunk):
                row=dict(result)
                rows[row.pop('_id')]=row
        ordered=sorted(rows.values(),key=lambda r:(r['dataset'],r['gsm'],r['sample_id']))
        return [_selected_runs(con,row,keys) for row in ordered]

def query(accession: str)->list[dict]:
    key=accession.strip().upper()
    if not key:return []
    if re.fullmatch(r'[SED]RR[0-9]+',key):return query_runs([key])
    with closing(sqlite3.connect(DB.as_uri()+'?mode=ro',uri=True)) as con:
        con.row_factory=sqlite3.Row
        con.execute('PRAGMA query_only=ON')
        rows=[dict(r) for r in con.execute('SELECT s.* FROM samples s JOIN lookup l ON s.rowid=l.sample_row WHERE l.accession=? ORDER BY s.dataset,s.gsm,s.sample_id',(key,))]
        return rows
