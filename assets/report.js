'use strict';
const q=id=>document.getElementById(id);
const rows=[...document.querySelectorAll('.alert')];
let level='';
function filter(){
  const text=q('query').value.toLowerCase().trim();
  for(const row of rows){
    row.hidden=(level!==''&&row.dataset.level!==level)||!row.textContent.toLowerCase().includes(text);
  }
  for(const a of document.querySelectorAll('article')){
    const span=a.querySelector('.visible-count');
    span.textContent=a.querySelectorAll('.alert:not([hidden])').length+' / '+a.querySelectorAll('.alert').length;
  }
}
for(const b of q('filters').querySelectorAll('button')){
  b.onclick=()=>{level=b.dataset.level;for(const e of q('filters').querySelectorAll('button'))e.setAttribute('aria-pressed',e===b);filter();};
}
q('query').oninput=filter;
q('edit').onclick=()=>{
  const show=document.body.classList.toggle('edit');
  q('edit').setAttribute('aria-pressed',show);
  q('edit').textContent=show?'结束填写':'填写答复';
};
function download(value,filename,mime='application/json'){
  const text=typeof value==='string'?value:JSON.stringify(value,null,2)+'\n';
  const url=URL.createObjectURL(new Blob([text],{type:mime}));
  const el=document.createElement('a');el.href=url;el.download=filename;el.click();
  setTimeout(()=>URL.revokeObjectURL(url),500);
}
function contents(){
  const doc=JSON.parse(q('ariadne-document').textContent);
  for(const el of document.querySelectorAll('.answer')){
    doc.reports[+el.dataset.report].findings[+el.dataset.index].author_response=el.innerText.trim();
  }
  return doc;
}
q('json').onclick=()=>download(contents(),'report.json');
q('save').onclick=()=>{
  const answers=Object.create(null);
  const owners=Object.create(null);
  for(const el of document.querySelectorAll('.answer[data-field]')){
    const k=el.dataset.field;
    if(owners[k]!==undefined && owners[k]!==el.dataset.report){
      alert('多份报告使用了相同的数据块名，请分开导出。');return;
    }
    owners[k]=el.dataset.report;
    (answers[k]??=[]).push(el.innerText.trim());
  }
  for(const k of Object.keys(answers))if(answers[k].length===1)answers[k]=answers[k][0];
  download(answers,'responses.json');
};
filter();

function cifText(text){
  return text.replace(/\r\n?/g,'\n').replace(/\n$/,'').replace(/^;/gm,' ;');
}
q('vrf').onclick=()=>{
  const doc=contents(),blocks=new Set(),owners=new Set();
  const articles=[...document.querySelectorAll('article')];
  let out='';
  for(const [index,article] of articles.entries()){
    const block=article.dataset.block;
    if(blocks.has(block.toLowerCase())){alert('存在重名数据块，请分开导出。');return}
    blocks.add(block.toLowerCase());
    const fields=new Map();
    for(const el of article.querySelectorAll('.answer[data-field]')){
      const key=el.dataset.field;
      if(!fields.has(key))fields.set(key,[]);
      fields.get(key).push(doc.reports[index].findings[+el.dataset.index]);
    }
    out+='data_'+block+'\n# Validation Reply Form\n\n';
    for(const [key,list] of fields){
      if(owners.has(key)){alert('存在同名答复字段，请分开导出。');return}
      owners.add(key);
      out+=key+'\n;\n';
      for(const alert of list){
        out+='PROBLEM: '+cifText(alert.message)+'\n';
        for(const line of alert.details||[])out+=cifText(line)+'\n';
        out+='RESPONSE: '+cifText(alert.author_response||'...')+'\n';
      }
      out+=';\n\n';
    }
  }
  download(out,'reply.cif','chemical/x-cif;charset=utf-8');
};
for(const link of document.querySelectorAll('.pairs a'))link.addEventListener('click',()=>{
  const target=document.getElementById(link.hash.slice(1));
  if(target?.hidden){q('query').value='';q('filters').querySelector('[data-level=""]').click();}
});
