'use strict';
const $=id=>document.getElementById(id);
let mode='id',current=null,seq=0,pending=null;
function select(k){
  mode=k;
  document.querySelectorAll('[data-kind]').forEach(el=>el.setAttribute('aria-pressed',String(el.dataset.kind===k)));
  $('identifier').hidden=$('network').hidden=k!=='id';
  $('methods').hidden=k!=='text';
  $('file').hidden=k!=='pdf';
  $('private').hidden=k==='id';
  $('error').hidden=true;
}
function reset(){
  pending?.abort();
  pending=null;
  seq++;
  current=null;
  $('workspace').hidden=true;
  $('report').replaceChildren();
  $('examples').hidden=false;
  $('submit').disabled=false;
  $('submit').textContent='开始审查　→';
  $('error').hidden=true;
}
async function submit(){
  reset();
  const requestId=seq;
  pending=new AbortController();
  $('submit').disabled=true;
  $('submit').textContent='正在核查…';
  try{
    let value=mode==='id'?$('identifier').value.trim():$('methods').value;
    let kind=mode;
    if(mode!=='pdf'&&!value.trim())throw Error(mode==='id'?'请输入研究或论文编号。':'请粘贴 Methods 原文。');
    if(mode==='pdf'){
      const file=$('file').files[0];
      if(!file||file.size>12582912) throw Error('请选择不超过 12 MB 的 PDF 或 XML。');
      if(/\.xml$/i.test(file.name)){
        kind='xml'; value=await file.text();
        if(value.length>6000000)throw Error('XML 超过 600 万字符，请截取方法章节。');
      }else{
        value=await new Promise((resolve,reject)=>{
          const reader=new FileReader();
          reader.onload=()=>resolve(reader.result.split(',')[1]);
          reader.onerror=()=>reject(Error('文件读取失败。'));
          reader.readAsDataURL(file);
        });
      }
    }
    if(requestId!==seq)return;
    const resp=await fetch('/audit',{method:'POST',signal:pending.signal,headers:{'Content-Type':'application/json'},body:JSON.stringify({kind,value,live:kind==='id'&&$('live').checked})});
    const data=await resp.json();
    if(requestId!==seq)return;
    if(!resp.ok)throw Error(data.error||'请求失败，请重试。');
    current=data;
    $('report').innerHTML=data.fragment;
    $('examples').hidden=true;
    $('workspace').hidden=false;
    $('workspace').scrollIntoView({behavior:'smooth',block:'start'});
  } catch(e){
    if(requestId===seq){
      $('error').textContent=e instanceof TypeError?'未连接到本地服务，请重新启动 CellTrace 后重试。':e.message;
      $('error').hidden=false;
    }
  } finally {
    if(requestId===seq){
      pending=null;
      $('submit').disabled=false;
      $('submit').textContent='开始审查　→';
    }
  }
}
function save(fmt){
  if(!current)return;
  const blob=new Blob([fmt==='json'?JSON.stringify(current.report,null,2):current.html],{type:fmt==='json'?'application/json':'text/html;charset=utf-8'});
  const a=document.createElement('a');
  a.href=URL.createObjectURL(blob);
  a.download='CellTrace_'+current.report.query.replace(/[^a-z0-9._-]+/ig,'_')+'.'+fmt;
  a.click();
  setTimeout(()=>URL.revokeObjectURL(a.href),2000);
}
document.querySelectorAll('[data-kind]').forEach(el=>el.onclick=()=>{reset();select(el.dataset.kind)});
document.querySelectorAll('[data-id]').forEach(el=>el.onclick=()=>{select('id');$('identifier').value=el.dataset.id;submit()});
$('identifier').onkeydown=e=>{if(e.key==='Enter'&&!e.isComposing&&!e.repeat&&!pending)submit()};
$('submit').onclick=submit;
$('saveJson').onclick=()=>save('json');
$('saveHtml').onclick=()=>save('html');
$('reset').onclick=()=>{reset();select('id');$('identifier').value='';$('live').checked=false;window.scrollTo({top:0,behavior:'smooth'})};
for(const id of ['identifier','methods','file','live'])$(id).oninput=()=>{if(current||pending||!$('error').hidden)reset()};

