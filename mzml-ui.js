'use strict';

const $=id=>document.getElementById(id);
const states={result:null,feature:null,controller:null};
const sampleTargets='PC 16:0/18:2(9Z,12Z) @ H,Na\nLPC 16:0 @ H';
const prefill=new URLSearchParams(location.search).get('target');
$('targets').value=prefill||sampleTargets;

function text(node,value){$(node).textContent=value}
function fmt(value,n=4){return Number.isFinite(value)?value.toFixed(n):'—'}
function make(tag,value,cls){
  const el=document.createElement(tag);
  if(value!==undefined)el.textContent=value;
  if(cls)el.className=cls;
  return el;
}

function parseTargets(value){
  return value.split(/\r?\n/).map(raw=>raw.trim()).filter(raw=>raw&&!raw.startsWith('#')).map((line,i)=>{
    const mass=/^([+-])?(\d+(?:\.\d+)?)$/.exec(line);
    if(mass)return {mz:Number(mass[2]),polarity:mass[1]==='-'?-1:1};
    const [lipid,adducts,extra]=line.split('@');
    const match=/^([A-Za-z]+)\s+(.+)$/.exec(lipid.trim());
    if(!match||extra!==undefined)throw Error('第 '+(i+1)+' 行需要脂质类别和链组成，或带极性的 m/z。');
    let chains=match[2].trim().split(/\s*[/_]\s*/);
    const sn=/^sn([12])\s+/.exec(chains[0]);
    if(sn)chains[0]=chains[0].slice(sn[0].length);
    if(chains[0]==='0:0')return {head:match[1],chains:chains.slice(1),sn_position:2,
      ...(adducts?{adducts:adducts.trim().split(/[\s,]+/)}:{})};
    return {head:match[1],chains,ordered:match[2].includes('/')&&chains.length===2,
      ...(sn?{sn_position:Number(sn[1])}:{}),...(adducts?{adducts:adducts.trim().split(/[\s,]+/)}:{})};
  });
}

$('settings').onsubmit=async event=>{
  event.preventDefault();
  const file=$('file').files[0];
  if(!file)return;
  const controller=new AbortController();
  states.controller=controller;
  $('status').classList.remove('bad');
  try{
    const cfg={targets:parseTargets($('targets').value),sample_id:$('sample').value||file.name,
      search:$('search').value,min_height:Number($('minimum').value),dia_width:Number($('dia').value),
      fallback_mode:$('fallback').value||null,include_catalog:$('catalog').checked};
    if($('ms1').value)cfg.ms1_ppm=Number($('ms1').value);
    if($('ms2').value)cfg.ms2_ppm=Number($('ms2').value);
    $('run').disabled=true;$('cancel').hidden=false;
    text('status','正在读取扫描目录、提取峰并匹配 MS2…');
    const token=document.querySelector('meta[name=lipidms-token]').content;
    const response=await fetch('/api/mzml',{method:'POST',body:file,headers:{
      'X-LipidMS-Token':token,'X-LipidMS-Filename':encodeURIComponent(file.name),
      'X-LipidMS-Config':encodeURIComponent(JSON.stringify(cfg))},signal:controller.signal});
    const result=await response.json();
    if(!response.ok)throw Error(result.error||'分析失败。');
    states.result=result;states.feature=null;
    render(result);text('status','分析完成');
  }catch(error){
    if(error.name==='AbortError')text('status','已关闭等待。后台计算完成前无法提交下一文件。');
    else{text('status',error.message);$('status').classList.add('bad')}
  }finally{
    $('run').disabled=false;$('cancel').hidden=true;states.controller=null;
  }
};
$('cancel').onclick=()=>states.controller?.abort();

function render(result){
  $('blank').hidden=true;$('results').hidden=false;$('exports').hidden=false;
  text('title',result.sample_id);
  text('subtitle',[result.metadata.instrument,result.metadata.index_source,
    'MS1 '+result.ms1_ppm+' ppm','MS2 '+result.ms2_ppm+' ppm'].join(' · '));
  const totals=[[result.scan_counts.MS1||0,'MS1 扫描'],[result.scan_counts.MS2||0,'MS2 扫描'],[result.clusters.length,'中性分子簇']];
  $('summary').replaceChildren(...totals.map(([n,label])=>{
    const div=make('div');div.append(make('strong',String(n)),make('small',label));return div;
  }));
  $('warnings').replaceChildren(...result.warnings.map(w=>make('p',w)));
  $('warnings').hidden=!result.warnings.length;
  $('features').replaceChildren(...result.features.map(f=>{
    const tr=make('tr');tr.dataset.id=f.id;
    const identity=make('td');
    const button=make('button',f.lipid_name+' · '+f.adduct,'targetBtn');
    button.onclick=()=>selectFeature(f);identity.append(button);
    if(f.flags.length)identity.append(make('small','疑似 ISF','warn'));
    tr.append(identity,make('td',fmt(f.rt_apex,3),'mono'),make('td',f.evidence_level),
      make('td',fmt(f.area,2)+(f.quantifier?' ✓':''),'mono'),make('td',String(f.ms2_scans.length)));
    return tr;
  }));
  if(!result.features.length){
    const tr=make('tr'),td=make('td','没有检出符合条件的色谱特征。');td.colSpan=5;tr.append(td);$('features').append(tr);
  }
  $('xicPicker').replaceChildren(...result.xics.map((x,i)=>new Option(x.name+' · '+x.adduct+' · '+fmt(x.mz),i)));
  selectFeature(result.features.find(f=>f.quantifier)||result.features[0]||null);
}
function selectFeature(f){
  states.feature=f;
  document.querySelectorAll('#features tr').forEach(tr=>tr.classList.toggle('active',tr.dataset.id===f?.id));
  if(f){
    const idx=states.result.xics.findIndex(x=>x.target_id===f.target_id&&x.adduct===f.adduct);
    $('xicPicker').value=idx;
  }
  const modes=Object.keys(f?.tracks||{});
  $('mode').replaceChildren(...(modes.length?modes.map(m=>new Option(m==='unknown'?'未知':m,m)):[new Option('无 MS2','')]));
  if(f){
    const i=f.isotope;
    simpleTable('isotope',['同位素','理论丰度比','实测丰度比','核验'],[
      ['M+1',fmt(i.M1.expected_ratio,3),fmt(i.M1.observed_ratio,3),i.M1.status],
      ['M+2',fmt(i.M2.expected_ratio,3),fmt(i.M2.observed_ratio,3),i.M2.status],
      ['M+0.5017','—',i.M0_intensity?fmt(i.half_spacing_intensity/i.M0_intensity,3):'—',i.possible_multicharge?'疑似多电荷':'—']]);
  }else $('isotope').replaceChildren();
  renderXic();renderSpectrum();
}

function plot(destination,points,{label,type,windows=[],hits=[],log=false}){
  const host=$(destination);
  host.replaceChildren();
  if(!points.length){host.append(make('p','无可绘制数据','note'));return}
  const w=760,h=190,left=65,right=735,top=16,bottom=151;
  const min=points[0][0],max=points.at(-1)[0];
  const upper=Math.max(1,points.reduce((largest,[,v])=>Math.max(largest,v),0));
  const x=m=>left+(right-left)*(m-min)/Math.max(1e-9,max-min);
  const y=i=>bottom-(bottom-top)*(log?Math.log1p(i)/Math.log1p(upper):i/upper);
  const svg=document.createElementNS('http://www.w3.org/2000/svg','svg');svg.setAttribute('viewBox','0 0 '+w+' '+h);
  svg.setAttribute('role','img');svg.setAttribute('aria-label',label);
  function part(name,attrs,value){
    const el=document.createElementNS(svg.namespaceURI,name);
    Object.entries(attrs).forEach(([k,v])=>el.setAttribute(k,v));
    if(value)el.textContent=value;
    svg.append(el);
  }
  for(const [a,b,apex] of windows){
    part('rect',{x:x(a),y:top,width:Math.max(1,x(b)-x(a)),height:bottom-top,fill:'#dff3ed'});
    part('line',{x1:x(apex),x2:x(apex),y1:top,y2:bottom,stroke:'#149382','stroke-dasharray':'3 3'});
  }
  part('path',{d:'M'+left+' '+top+'V'+bottom+'H'+right,fill:'none',stroke:'#91a7b1'});
  for(let i=0;i<=5;i++){
    const v=min+(max-min)*i/5,X=x(v);
    part('text',{x:X,y:bottom+19,'text-anchor':'middle'},fmt(v,type==='trace'?2:1));
  }
  part('text',{x:right,y:h-3,'text-anchor':'end'},label);
  part('text',{x:left-5,y:top+7,'text-anchor':'end'},upper.toExponential(1));
  if(type==='trace'){
    const path=points.map(([v,i],k)=>(k?'L':'M')+x(v).toFixed(2)+' '+y(i).toFixed(2)).join('');
    part('path',{d:path,fill:'none',stroke:'#08796e','stroke-width':2});
  }else{
    const matched=new Set(hits.map(m=>m.toFixed(6)));
    const batches={base:[],matched:[]};
    for(const [m,i] of points){
      const X=x(m).toFixed(2);
      batches[matched.has(m.toFixed(6))?'matched':'base'].push('M'+X+' '+bottom+'V'+y(i).toFixed(2));
    }
    for(const key in batches)part('path',{d:batches[key].join(''),fill:'none',stroke:key==='matched'?'#08796e':'#698d9d',
      'stroke-width':key==='matched'?2.2:1});
  }
  host.append(svg);
}
function renderXic(){
  const x=states.result?.xics[Number($('xicPicker').value)];
  const selection=states.feature;
  if(!x){plot('xic',[],{});return}
  text('xicHeading','提取离子色谱 · '+x.adduct);
  const windows=states.result.features.filter(f=>f.target_id===x.target_id&&f.adduct===x.adduct);
  plot('xic',x.rt.map((t,i)=>[t,x.intensity[i]]),{label:'保留时间 / min',type:'trace',
    windows:(selection&&windows.includes(selection)?[selection]:windows).map(f=>[f.rt_start,f.rt_end,f.rt_apex])});
}

function simpleTable(id,head,rows){
  const host=$(id);host.replaceChildren();
  if(!rows.length)return;
  const wrap=make('div',undefined,'tablewrap'),table=make('table'),thead=make('thead'),tr=make('tr'),tbody=make('tbody');
  head.forEach(h=>tr.append(make('th',h)));thead.append(tr);
  for(const row of rows){
    const line=make('tr');
    row.forEach(v=>line.append(make('td',String(v??'—'))));
    tbody.append(line);
  }
  table.append(thead,tbody);wrap.append(table);host.append(wrap);
}
function renderSpectrum(){
  const f=states.feature,mode=$('mode').value,t=f?.tracks[mode],view=$('view').value;
  if(!t){
    text('msNote','当前特征没有绑定的二级谱。');
    for(const id of ['spectrum','evidence','scanDetails','geometry'])$(id).replaceChildren();
    return;
  }
  const spec=view==='apex'?t.apex_spectrum.spectrum:t[view];
  plot('spectrum',spec,{label:'m/z',type:'sticks',log:$('scale').value==='log',hits:view==='consensus'?t.score.hits.map(h=>h.mz):[]});
  const d=Object.values(t.deconvolution);
  const note=[t.scans+' 张谱',t.score.matched_count+'/'+t.score.theoretical_count+' 个理论 m/z 命中',
    '加权 '+fmt(t.score.score_weighted,3),'谱熵 '+fmt(t.score.score_entropy,3)];
  if(t.low_mass_cutoff)note.push('离子阱低质量截止 '+fmt(t.low_mass_cutoff));
  if(d.length)note.push('混合窗口 '+d.length+' 组，'+d.filter(x=>x.status==='correlation_filtered').length+' 组完成相关性净化');
  if(view==='apex')note.push('峰顶单谱 '+t.apex_spectrum.scan_id);
  text('msNote',note.join(' · '));
  simpleTable('evidence',['共识匹配 m/z','误差 · ppm','碎片证据'],t.score.hits.map(h=>[
    fmt(h.mz),fmt(h.error_ppm,2),[...new Set(h.fragments.map(x=>x.name))].join(' / ')]));
  simpleTable('geometry',['链','碳位','电子能量 · eV','D̄','判别'],t.geometry.filter(g=>g.D!==null).map(g=>[
    g.source_chain,g.db_positions.join('/'),g.energy,fmt(g.D),g.classification]));
  simpleTable('scanDetails',['扫描','模式','能量','隔离中心','父 MS1','纯度','状态'],
    f.ms2_scans.filter(s=>s.mode===mode).map(s=>[s.id,s.mode,s.energy.map(e=>e.kind+' '+e.values.join('/')+' '+e.unit).join(' · '),
      fmt(s.isolation_center),s.parent_id,fmt(s.purity,3),s.purity_flag+(s.dia?' · DIA':'')]));
}
$('mode').onchange=$('view').onchange=$('scale').onchange=renderSpectrum;
$('xicPicker').onchange=renderXic;
function save(name,body,type){
  const link=make('a');link.href=URL.createObjectURL(new Blob([body],{type}));link.download=name;link.click();
  setTimeout(()=>URL.revokeObjectURL(link.href),10000);
}
$('json').onclick=()=>save('lipidms-mzml.json',JSON.stringify(states.result,null,2),'application/json');
$('csv').onclick=()=>{
  const fields=['sample_id','id','adduct_cluster_id','target_name','lipid_name','evidence_level','adduct','mz',
    'raw_rt','aligned_rt','rt_start','rt_apex','rt_end','area','height','quantifier','ms2_count','flags'];
  function csvValue(v){
    const str=String(v??'');
    return '"'+(/^[=+@-]/.test(str)&&typeof v==='string'?"'":"")+str.replaceAll('"','""')+'"';
  }
  const rows=states.result.features.map(f=>fields.map(k=>k==='ms2_count'?f.ms2_scans.length:
    k==='flags'?f.flags.map(x=>x.flag).join(' | '):f[k]));
  save('lipidms-features.csv','\uFEFF'+[fields,...rows].map(row=>row.map(csvValue).join(',')).join('\r\n'),'text/csv');
};
