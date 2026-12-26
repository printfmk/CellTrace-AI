"""Rule-directed checks run only after the blind hash checkpoint."""
import json,csv
from pathlib import Path
from ct2 import table,dump
def fmt(x):
    return '无法估计' if x is None else f'{x:.4g}'
def reason(run,records,mol,design,gen,question,event):
    summary=[]; hypotheses=[]; target=[];scenario=any(r.get('scenario') for r in records)
    if scenario:summary.append('缩写映射未经直接证实。所有分组结果均为候选映射情景。')
    if mol:
        summary.append(f"纳入 {mol['n_samples']} 个表达记录，主分析 {mol['n_features']} 个特征。")
        if mol.get('unit')=='unknown':
            summary.append('表达量单位未确认，差值只按文件原尺度描述。')
        factors=[v for v in design['factors'] if v['r2'] is not None and len(v['levels'])>1]
        if factors:
            high=max(factors,key=lambda k:k['r2'])
            label={'group':'组别','condition':'条件','batch':'批次'}[high['factor']]
            summary.append(f"{label}的边际 R² 为 {fmt(high['r2'])}，只描述样本结构关联。")
            for x in factors:
                hypotheses.append(dict(hypothesis=x['factor']+' 对应表达结构',support='边际 R² '+fmt(x['r2'])+'，同水平距离中位数 '+fmt(x['within']),
                  counter='跨水平距离中位数 '+fmt(x['between'])+'，调整后偏 R² '+fmt(x.get('partial_r2'))+'。共同变化的未测变量仍可解释关联。',
                  need='未测批次、独立培养批次和随机化信息',change='若补入批次后目标项不再增加秩，将撤回可单独估计的判断。',path='design/factors.tsv'))
            event('分解登记因素','存在多水平设计，检查调整后的关联与近邻反例','design/factors.tsv',factors)
        else:summary.append('没有足够的可确认多水平设计。只展示无监督结果。')
        if not any(r.get('batch') for r in records):
            hypotheses.append(dict(hypothesis='批次或建库差异',support='没有完整批次表，批次解释保留',counter='没有可用于排除或确认批次的独立字段',need='逐样本批次',change='加入交叉批次后复算设计秩及偏 R²。',path='mapping/records.tsv'))
        for f in mol['flags']:
            sid=f.get('id','')
            nn=next((r for r in mol['nearest'] if r['id']==sid),{})
            for hypothesis,counter,need,change in [
                ('技术重复、对应错误或低质量','标记不能决定生物学来源。','独立样本表、建库批次、原始质控','核实重复后合并技术单元并重算。'),
                ('真实处理差异或组成差异','同一矩阵的替代距离不是独立验证。','独立培养或细胞组成测量','独立培养复现且质量合格后降低技术解释权重。')]:
                hypotheses.append(dict(hypothesis=sid+' '+hypothesis,support=str(f.get('code'))+' '+str(f.get('detail')),counter=counter+'近邻距离 '+fmt(nn.get('distance'))+'。',need=need,change=change,path='molecular/flags.tsv'))
        event('审查异常与替代距离','检查高距离或重复并列出替代解释','molecular/nearest.tsv',{'flag_count':len(mol['flags']),'stable':sum(bool(x['stable']) for x in mol['nearest'])})
        if design['contrasts']:
            event('计算分层差异','有可比较的水平，枚举两侧和可估性，报告逐一删除范围','design/contrasts.tsv',[{k:c[k] for k in ('id','estimable','rank','columns','median_abs_delta')} for c in design['contrasts']])
        if question:
            feature_ids=question.get('feature_ids',{})
            for c in design['contrasts']:
                with (run/'design'/c['file']).open(encoding='utf8') as f:
                    for row in csv.DictReader(f,delimiter='\t'):
                        for name in question.get('predefined',[]):
                            if row['gene']!=feature_ids.get(name,name):continue
                            target.append(dict(contrast=c['id'],stratum=c['stratum'],left=c['left'],right=c['right'],symbol=name,**row))
            table(run/'paper.tsv',target)
            event('检验预登记的转录主张','只按原表精确基因标识，不用结论补值','paper.tsv',{'measurements':len(target),'expected':len(question.get('predefined',[]))*len(design['contrasts']),'figure':'未确认'})
    from challenge import isolation,joint
    extra=isolation(run,records,mol,event) if mol else []
    linked=joint(run,design,gen,event)
    if extra:summary.append(f"有 {len(extra)} 条局部孤立线索，已触发组内复查。")
    if any(x['rank_if_supported'] for x in linked):summary.append('有比较与遗传背景差异候选完全重合，请核查联合表。')
    if gen:
        summary.append(f"遗传层共 {gen['pairs']} 对，可比较 {gen['comparable']} 对，弃判 {gen['abstained']} 对。")
        gsupport=f"加严过滤后可比较 {gen['comparable']} 对，差异候选 {gen['divergent']} 对。"
        hypotheses.append(dict(hypothesis='覆盖差异或测量偏倚',support='无法比较 '+str(gen['abstained'])+' 对',counter=gsupport,need='原始深度与独立 DNA 对照',change='共同位点与严格视图矛盾则保持弃判。',path='genetic/pairs.tsv'))
    else:gsupport='无独立等位基因表'
    hypotheses.append(dict(hypothesis='不同遗传背景',support=gsupport,counter='表达差异不能排除处理响应。相似性不能确定细胞系。',need='足量跨常染色体同位点观测及样本对应关系',change='独立遗传背景经验证且与组别重合时，再检验分组与背景的可分离性。',path='genetic/pairs.tsv' if gen else 'inputs.json'))
    summary.append('身份混杂尚无法验证。未对细胞系命名或对差异作因果归因。')
    table(run/'hypotheses.tsv',hypotheses)
    event('停止','规则调度到达当前证据边界','hypotheses.tsv',summary)
    return dict(extra=extra,joint=linked,summary=' '.join(summary),scenario=scenario,hypotheses=hypotheses,targets=target,question=question)

