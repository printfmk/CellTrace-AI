"""Per-run evidence and exact intersection analysis. No project-level imputation."""
from shared import *
mapping={'published MC38':'MC38-A','KRAS G12C tumor':'MC38-B','KRAS G13R tumor':'MC38-C','APC Q186* tumor':'MC38-D','CT26 (BALB/c colon tumor)':'CT26','B16-F10 melanoma':'B16F10','4T1':'4T1','MCA205':'MCA205'}
mapping.update({v:v for v in mapping.values()})

def calls():
    records=[]
    main={r['study']:r['run'] for r in tsv(W)}
    for filename,cohort in [(C2,'main'),(W,'main'),(C6,'outside'),(W2,'second'),(WM,'marker')]:
        author=filename.split('/')[0]
        for number,x in enumerate(tsv(filename),2):
            if filename==W2:
                assert main[x['study']]==x['first_run']
                run,verdict=x['second_run'],x['second_run_call']
                detail=x['verdict']+' | '+x['second_run_sample']
            elif filename==WM:
                run=x['run']
                verdict='Trp53 R270C '+x['trp53_r270c_mutant']+'/'+x['trp53_r270c_reads']
                x['study']=Path(filename).stem.split('_')[0].upper()
                detail=x['sample']
            else:
                run=x['run']
                verdict=x['final_assignment'] if filename==W else x['verdict']
                detail=x.get('evidence') or x.get('sample_title') or x.get('label_in_archive','')
            label=mapping.get(verdict,'')
            records.append(dict(srr=run,bioproject=x['study'],method=author,cohort=cohort,raw_call=verdict,identity=label,
                version=repos[author][1],dependency=run,locator=f'{filename}#L{number}',evidence_url=uri(filename,number),
                uncertainty='EXTERNAL' if label else ('MARKER_ONLY' if filename==WM else 'UNRESOLVED'),
                detail=detail,scope=x.get('role') or x.get('set') or 'run',
                post_registration=x.get('assigned_after_registration',''),registered_call=x.get('registered_call','')))
    return records
def annotate(samples,records,archive):
    per_run=defaultdict(list)
    projects=set()
    for r in records:
        per_run[r['srr']].append(r)
        projects.add(r['bioproject'])
    sibling=defaultdict(set)
    for r in archive:
        if r['srr'] in per_run:sibling[r['biosample']].add(r['srr'])
    for s in samples:
        runs=s['srr'].split(';')
        ev=[x for run in runs for x in per_run[run]]
        assert all(x['bioproject']==s['bioproject'] for x in ev)
        labels={r['identity'] for r in ev if r['identity']}
        match=joined(r['srr'] for r in ev)
        other=sorted(sibling[s['biosample']]-set(runs))
        level='SRR' if ev else ('BioSample' if other else ('BioProject' if s['bioproject'] in projects else 'UNKNOWN'))
        if len(labels)>1:state='DISCORDANT'
        elif any('mixture:' in r['raw_call'] or 'unconfirmed-' in r['raw_call'] for r in ev):state='UNRESOLVED'
        elif labels:state='EXTERNAL'
        elif ev:state='UNRESOLVED'
        else:state='UNKNOWN'
        s.update(identity=next(iter(labels)) if state=='EXTERNAL' else '',level=level,
            raw_call=joined(r['raw_call'] for r in ev),method=joined(r['method'] for r in ev),
            evidence_url=ev[0]['evidence_url'] if ev else '',evidence_urls=joined(r['evidence_url'] for r in ev),
            evidence_runs=match,identity_state=state,other_runs_same_biosample=joined(other),
            evidence_detail=' | '.join(f"{r['method']}/{r['cohort']} {r['srr']} {r['raw_call']}" for r in ev))
        notes=[s['note']]
        if ev:notes.append(s['evidence_detail'])
        if level in ['BioProject','BioSample']:notes.append('仅有'+level+'关联，未将其他测序的判断传播至本样本。')
        if len(runs)>1:notes.append(f'{len(runs)} 条测序归属同一 BioSample，匹配 {len(set(r["srr"] for r in ev))} 条。')
        s['note']=' '.join(x for x in notes if x)

def intersections(records):
    ca={x['study']:x for x in tsv(C1)}
    wa={x['study']:x for x in tsv(W)}
    common=set(ca)&set(wa)
    runs={r['srr'] for r in records if r['method']=='costa' and r['cohort']=='main'}
    result=[]
    for p in sorted(common):
        c,w=ca[p],wa[p]
        a=find(r'^lineage ([A-D])$',c['category'])
        b=find(r'^MC38-([A-D])$',mapping.get(w['final_assignment'],''))
        result.append(dict(bioproject=p,costa_category=c['category'],costa_raw=c['verdict'],wilder_raw=w['final_assignment'],
            wilder_run=w['run'],same_run='yes' if w['run'] in runs else 'no',both_major='yes' if a and b else 'no',
            concordance=('agree' if a==b else 'disagree') if a and b else 'NA'))
    write(out/'Project_Overlap.tsv',result)
    previous={x['BioProject']:x for x in tsv('local/09_Reports/MC38_BioProject_overlap.tsv')}
    exact=sum(any([r['bioproject'] not in previous,previous.get(r['bioproject'],{}).get('Run_also_in_Costa_table2')!=r['same_run'],previous.get(r['bioproject'],{}).get('Both_single_major_group')!=r['both_major']]) for r in result)+len(set(previous)-common)
    matches=[]
    for r in records:
        if r['method']!='costa':continue
        for z in records:
            if z['method']!='wilder' or r['srr']!=z['srr']:continue
            assert r['bioproject']==z['bioproject']
            matches.append(dict(srr=r['srr'],bioproject=r['bioproject'],costa=r['cohort'],wilder=z['cohort'],
                costa_raw=r['raw_call'],wilder_raw=z['raw_call'],costa_url=r['evidence_url'],wilder_url=z['evidence_url'],
                concordance=('agree' if r['identity']==z['identity'] else 'disagree') if r['identity'] and z['identity'] else 'NA'))
    write(out/'Run_Overlap.tsv',matches)
    stats=[]
    for author1 in [('main',),('outside',),('main','outside')]:
        for author2 in [('main',),('second',),('marker',),('main','second'),('main','second','marker')]:
            c={r['bioproject'] for r in records if r['method']=='costa' and r['cohort'] in author1}
            w={r['bioproject'] for r in records if r['method']=='wilder' and r['cohort'] in author2}
            m=[r for r in matches if r['costa'] in author1 and r['wilder'] in author2]
            stats.append(dict(costa='+'.join(author1),wilder='+'.join(author2),shared_projects=len(c&w),
                projects_sharing_runs=len({r['bioproject'] for r in m}),shared_runs=len({r['srr'] for r in m}),
                paired_rows=len(m),comparable_pairs=sum(r['concordance']!='NA' for r in m),discordant_pairs=sum(r['concordance']=='disagree' for r in m)))
    write(out/'Overlap_Summary.tsv',stats)
    return result,matches,stats,exact
