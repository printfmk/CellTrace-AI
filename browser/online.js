// Runs only in the scientific Web Worker. Pin the downloaded bytes for preview and re-analysis.
const MiB=1048576;
let reviewState=null;
async function sha256(data){
  const d=await crypto.subtle.digest('SHA-256',data);
  return Array.from(new Uint8Array(d),v=>v.toString(16).padStart(2,'0')).join('');
}
async function obtain(route,cap){
  const ctrl=new AbortController(),timer=setTimeout(()=>ctrl.abort(),90000);
  try{
    const r=await fetch('/api/geo/'+route,{redirect:'error',credentials:'omit',signal:ctrl.signal,cache:'no-store'});
    if(!r.ok){
      let info;try{info=await r.json()}catch{}
      const ex=Error(info?.error||'本机服务未就绪，请重新运行 Start_CellTrace.cmd 并从新窗口打开。');
      ex.code=info?.error?r.status:0;throw ex;
    }
    const url=r.headers.get('X-Geo-URL'),n=Number(r.headers.get('X-Geo-Bytes'));
    if(!url?.startsWith('https://ftp.ncbi.nlm.nih.gov/geo/')||!Number.isSafeInteger(n)||n<=0||n>cap*MiB)
      throw Error('未收到有效 GEO 文件。请检查本机服务及文件大小。');
    const bytes=new Uint8Array(n),reader=r.body.getReader();let pos=0;
    for(;;){
      const {done,value}=await reader.read();
      if(done)break;
      if(pos+value.byteLength>n){await reader.cancel();throw Error('返回数据超过预报长度，下载已停止。')}
      bytes.set(value,pos);pos+=value.byteLength;
    }
    if(pos!==n)throw Error('文件不完整，请重试。');
    const file=url.split('/').pop();
    if(file.endsWith('.gz')&&(bytes[0]!==31||bytes[1]!==139))throw Error('GEO 压缩文件格式错误。');
    return {bytes,entry:{file,url,bytes:n,sha256:await sha256(bytes),retrieved_utc:new Date().toISOString()}};
  }catch(e){
    if(e.name==='AbortError'||e.name==='TypeError')throw Error('获取 GEO 文件中断或超时，请重试。');
    throw e;
  }finally{clearTimeout(timer)}
}
async function readRegistry(id){
  status('正在核对 GEO 系列、样本登记与附件清单…');
  let res;
  try{res=await fetch('/api/geo/'+id+'/registry',{signal:AbortSignal.timeout(80000),cache:'no-store',redirect:'error',credentials:'omit'})}
  catch(e){throw Error('读取 GEO 公开登记超时或连接中断，请稍后重试。')}
  const d=await res.json();
  if(!res.ok)throw Error(d.error||'暂时无法取得 GEO 公开登记。');
  if(d.accession!==id||!d.text.startsWith('^SERIES = '+id+'\n')||!Array.isArray(d.records)||d.records.length>96||!d.sources?.length)
    throw Error('GEO 备用登记校验失败。');
  return d;
}
async function registration(py,id){
  status('正在从 NCBI 获取 '+id+' 的登记与附件目录…');
  let meta,doc;
  try{meta=await obtain(id+'/matrix',12)}
  catch(e){
    if(e.code!==404)throw e;
    status('未找到单一系列矩阵，正在检查 GEO family SOFT 登记…');
    try{meta=await obtain(id+'/soft',8)}
    catch(err){
      if(err.code!==404)throw err;
      doc=await readRegistry(id);
      const bytes=new TextEncoder().encode(doc.text);
      meta={bytes,entry:{file:id+'_brief.txt',url:doc.sources[0].url,bytes:bytes.length,
        sha256:await sha256(bytes),retrieved_utc:doc.sources[0].retrieved_utc,parts:doc.sources}};
    }
  }
  const path='assets/'+meta.entry.file;
  py.FS.writeFile(path,meta.bytes);
  let plan;
  try{
    py.globals.set('lookup_id',id);py.globals.set('lookup_file',meta.entry.file);
    plan=JSON.parse(py.runPython('import geo_online\ngeo_online.describe(lookup_id, lookup_file)'));
  }finally{py.FS.unlink(path);py.globals.delete('lookup_id');py.globals.delete('lookup_file')}
  const archiveOnly=plan.code==='ready'&&!plan.eligible.length&&plan.files.some(f=>f.role==='archive');
  // Older series can acquire standard metadata after publication. Cross-check by GSM, never by order.
  if(archiveOnly&&!doc){
    try{doc=await readRegistry(id)}catch(e){plan.size_note='附件清单暂未核实，已跳过归档。'}
  }
  if(doc&&plan.code==='ready'&&plan.registered_ids?.length===doc.records.length&&
     doc.records.every(r=>plan.registered_ids.includes(r.accession))){
    plan.registry={records:doc.records,sources:doc.sources,listing:doc.archive?.source,counts:doc.counts_check};
    if(archiveOnly&&doc.archive){
      plan.reason=doc.archive.reason;
      plan.size_note=doc.archive.size_note;
      const check=doc.counts_check;
      if(check&&check.reference===plan.reference&&['missing','too_large'].includes(check.state)){
        plan.code='tracks_only';
        plan.reason+=check.state==='missing'?' 本次未找到 NCBI '+check.reference+' 重算 counts。':' NCBI 重算计数文件超过 25 MiB。';
        plan.reason+=' 请取得与这些 GSM 对应的基因表达矩阵，再从“本地文件”导入。';
        plan.reference='';
      }else{
        plan.trackNote=plan.reason+' 如有逐样本计数表，可从“本地文件”导入。';
      }
    }
  }
  return {id,plan,meta:meta.entry};
}
function decision(plan,reason){
  return {decision:{...plan,code:'choose_matrix',reason,allowChoice:true}};
}
async function prepareLive(py,req){
  const id=req.geo;
  if(!/^GSE[1-9][0-9]{0,8}$/.test(id))throw Error('GSE 编号无效。');
  if(req.columns?.length)throw Error('联网导入需要核对完整样本表。请清空“指定样本列”，或切换到本地文件。');
  const key=JSON.stringify([id,req.remote,req.attachment||'',req.unit]);
  if(!req.preview){
    if(!reviewState?.approved||reviewState.key!==key)throw Error('原预览已过期，请重新核对样本。');
    req.snapshot=reviewState.snapshot;return;
  }
  if(!req.attachment||reviewState?.id!==id){
    // Drop prior data and runtime paths when switching series. Asset paths for live files never overlap static ones.
    for(const file of py.FS.readdir('assets'))if(file.startsWith('live_')||file.endsWith('_live_metadata.txt.gz'))py.FS.unlink('assets/'+file);
    reviewState=null;
    reviewState=await registration(py,id);
  }
  const state=reviewState,plan=state.plan;
  state.approved=false;
  if(plan.code!=='ready')return {decision:plan};
  const ncbi=(!req.attachment&&req.remote==='counts')||req.attachment==='@NCBI';
  let filename,hint,route;
  if(ncbi){
    if(!plan.reference)throw Error('NCBI 重算入口暂仅支持单一物种的人或小鼠项目。');
    filename=id+'_raw_counts_'+plan.reference+'_NCBI.tsv.gz';
    hint='counts';route=id+'/counts/'+plan.reference;
  }else{
    const list=plan.eligible;
    if(req.attachment&&!list.some(f=>f.name===req.attachment))throw Error('请选择本系列登记中的表达附件。');
    if(!req.attachment&&(!list.length||list.length!==1||!list[0].named)){
      return decision(plan,plan.trackNote||(!list.length?'未找到可核实的独立表达矩阵。归档、差异结果和注释表不会作为表达数据导入。':'需要核实附件用途。请从下方选择逐样本表达矩阵，系统还会核对列名与 GSM。'));
    }
    const chosen=req.attachment?list.find(f=>f.name===req.attachment):list[0];
    filename=chosen.name;hint=chosen.unit;route=id+'/suppl/'+filename;
  }
  if(req.unit!=='auto'&&req.unit!=='unknown'&&hint!=='unknown'&&req.unit!==hint)
    throw Error('所选单位与附件标记 '+hint.toUpperCase()+' 冲突，请核对单位。');
  if(hint==='unknown'&&req.unit==='auto'&&!filename.toLowerCase().endsWith('.xlsx'))
    return decision(plan,'文件名未明确表达量单位。请依据 GEO 记录选择单位后再选文件，无法确认时可明确选“未知”。');
  status('正在校验文件大小并读取 '+filename+'…');
  let matrix;
  try{matrix=await obtain(route,25)}
  catch(e){
    if(e.code===404&&ncbi)return decision({...plan,reference:''},(plan.trackNote||'')+'本次未找到 '+plan.reference+' 重算 counts，请核对作者附件。');
    if(e.code===404)return decision({...plan,eligible:plan.eligible.filter(f=>f.name!==filename)},'已取得 '+id+' 的登记，但作者附件 '+filename+' 返回 404。请核对 GEO 文件目录或选择其他已核实来源。');
    throw e;
  }
  if(matrix.entry.file!==filename)throw Error('附件名与登记不一致。');
  const local='live_'+filename;
  py.FS.writeFile('assets/'+local,matrix.bytes);
  const citation='https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc='+id;
  const label=ncbi?'NCBI 独立重算 counts · '+plan.reference:'GEO 作者附件';
  const note=label+' · '+filename+' · '+plan.samples+' 条登记 · '+plan.organisms.join(' / ')+
    (ncbi?'。该定量与作者原表可能不同。':'。请核实分组和量纲。');
  state.key=key;
  state.snapshot=req.snapshot={
    key:id,settings:{unit_hint:hint},
    selection:{source:citation,selection:ncbi?'ncbi_counts':'series_attachment',matrix_name:filename,
      unit_hint:hint,unit_evidence:note,review:{title:plan.title,samples:plan.samples,platforms:plan.platforms,organisms:plan.organisms},
      ignored_files:plan.files.filter(f=>f.name!==filename).slice(0,20).map(f=>({reason:'未纳入本次分析',name:f.name}))},
    sources:{matrix:{...matrix.entry,file:local,original_name:filename},metadata:{...plan.metadata,url:state.meta.url,
      ...(state.meta.parts?{registry_sources:state.meta.parts,upstream_format:'filtered series and GSM records'}:{}),
      upstream_sha256:state.meta.sha256,upstream_bytes:state.meta.bytes,retrieved_utc:state.meta.retrieved_utc,filter:'GEO sample fields only'}}
  };
}
function confirmLive(result){
  const rows=result.records||[],plan=reviewState.plan;
  const matched=rows.filter(r=>r.status==='matched'&&/^GSM\d+$/.test(r.accession));
  if(rows.length!==plan.samples||matched.length!==rows.length||new Set(matched.map(r=>r.accession)).size!==rows.length)
    throw Error('附件有 '+rows.length+' 列，逐列匹配 '+matched.length+' 条，登记 '+plan.samples+' 条。无法完整对应，未进入分析。请检查样本表或试用 NCBI 重算 counts。');
  if(!result.qc||result.qc.genes<3)throw Error('可用特征过少，未进入分析。');
  result.qc.scale_note=[reviewState.snapshot.selection.unit_evidence,result.qc.scale_note].filter(Boolean).filter((s,i,v)=>v.indexOf(s)===i).join(' ');
  if(!rows.some(r=>r.group||r.condition))result.qc.scale_note+=' 未获得可用的分组或条件，不能依靠列序补组。';
  result.qc.geo_acquisition={matrix:reviewState.snapshot.sources.matrix,metadata:reviewState.snapshot.sources.metadata};
  reviewState.approved=true;
}

