'use strict';
importScripts('online.js');
let task;
function status(s){self.postMessage({progress:s})}
async function bytes(path){
  const response=await fetch(path,{credentials:'same-origin'});
  if(!response.ok)throw Error('加载计算文件失败，请检查网络后刷新。');
  return new Uint8Array(await response.arrayBuffer());
}
async function load(){
  status('正在从本机加载科学计算引擎。文件不会上传，请保持此页打开。');
  importScripts('runtime/pyodide.js');
  const py=await loadPyodide({indexURL:new URL('./runtime/',self.location).href});
  const [code]=await Promise.all([bytes('engine.zip'),py.loadPackage(['hashlib','lzma','numpy','scipy'])]);
  py.unpackArchive(code,'zip');
  py.FS.mkdir('assets');
  py.runPython('import ct2');
  return py;
}
self.onmessage=async({data})=>{
  try {
    const py=await (task||=load());
    const fs=py.FS;
    if(data.remote){
      const stopped=await prepareLive(py,data);
      if(stopped){self.postMessage({result:stopped});return}
    }else if (data.snapshot){
      status('读取公开数据并核对 SHA-256…');
      await Promise.all(Object.values(data.snapshot.sources).map(async f=>{
        if(!/^[\w.-]+$/.test(f.file)) throw Error('公开数据路径无效。');
        const target='assets/'+f.file;
        if(!fs.analyzePath(target).exists) fs.writeFile(target,await bytes('data/'+f.file));
      }));
    }
    status(data.preview?'正在浏览器中解析数据并匹配样本…':'正在浏览器中计算并生成报告。大矩阵可能需要几分钟，请保持此页打开。');
    py.globals.set('payload',JSON.stringify(data));
    let result;
    try {result=JSON.parse(py.runPython('ct2.serve(payload)'))}
    finally {py.globals.delete('payload')}
    if(data.preview){if(data.remote)confirmLive(result);self.postMessage({result});return}
    const base=result.id+'/';
    const html=fs.readFile(base+'report.html',{encoding:'utf8'});
    const files={};
    const save=(key,path,mime)=>files[key]=new Blob([fs.readFile(path)],{type:mime});
    save('json',base+'independent.json','application/json');
    if(fs.analyzePath(base+'pca.svg').exists)save('svg',base+'pca.svg','image/svg+xml');
    save('zip','result.zip','application/zip');
    for(const m of html.matchAll(/href="([A-Za-z0-9_./-]+\.(?:tsv|json))"/g)){
      if(!m[1].includes('..') && !files[m[1]] && fs.analyzePath(base+m[1]).exists)
        save(m[1],base+m[1],m[1].endsWith('.json')?'application/json':'text/tab-separated-values');
    }
    self.postMessage({result,html,files});
  } catch(e) {
    const msg=String(e.message||e).trim().split('\n').at(-1);
    if(data.remote && data.preview && reviewState?.id===data.geo && reviewState.key===JSON.stringify([data.geo,data.remote,data.attachment||'',data.unit]) && reviewState.plan.reference && reviewState.snapshot?.selection.selection==='series_attachment'){
      const other={...reviewState.plan,eligible:reviewState.plan.eligible.filter(it=>it.name!==reviewState.snapshot.selection.matrix_name)};
      const reason='作者附件未通过检查。'+msg.replace(/^(ValueError|RuntimeError): /,'').slice(0,210)+' 可另查 NCBI 重算数据，两套定量不会合并。';
      self.postMessage({result:decision(other,reason)});return;
    }
    self.postMessage({error:(data.remote?'GEO 联网导入 · ':'')+msg.replace(/^(ValueError|RuntimeError): /,'').slice(0,250)});
  }
};
