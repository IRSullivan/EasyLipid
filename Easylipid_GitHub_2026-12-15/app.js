'use strict';
(async () => {
const $ = id => document.getElementById(id);
const all = (selector, root=document) => [...root.querySelectorAll(selector)];
function el(tag, props, ...children) {
  const node=Object.assign(document.createElement(tag),props);
  node.append(...children);
  return node;
}
const rulesNode = $('rules');
const rules = rulesNode.textContent ? JSON.parse(rulesNode.textContent) : await (await fetch(rulesNode.dataset.src)).json();
const engine = createLipidEngine(rules);
const eadEngine = createEadEngine(rules,engine);
let eadResult=null;

const symbols = {
  down:'M6 9l6 6 6-6', close:'M6 6l12 12M18 6 6 18',
  book:'M3 5q4-2 9 1 5-3 9-1v15q-4-2-9 0-5-2-9 0zM12 6v14',
  download:'M12 3v12m-5-5 5 5 5-5M4 16v4h16v-4',
  reset:'M3 4v6h6M3.5 10a9 9 0 1 1 1 7',
  swap:'M8 20V4M4 8l4-4 4 4M16 4v16m-4-4 4 4 4-4',
  sliders:'M3 6h5m4 0h9M3 18h10m4 0h4M3 12h12m4 0h2M8 4v4h4V4zM15 10v4h4v-4zM13 16v4h4v-4z',
  copy:'M9 9h12v12H9zM5 15H3V3h12v2',
  flask:'M9 3h6m-5 0v7l-6 9a1.5 1.5 0 0 0 1.3 2h13.4a1.5 1.5 0 0 0 1.3-2l-6-9V3M8 14h8',
  route:'M7 5a2 2 0 1 1-4 0 2 2 0 1 1 4 0zM7 5h10a3.5 3.5 0 0 1 0 7H7a3.5 3.5 0 0 0 0 7h13m-3-3 3 3-3 3',
  info:'M22 12a10 10 0 1 1-20 0 10 10 0 1 1 20 0zM12 11v5m0-9v.5',
  arrow:'M5 12h14m-6-6 6 6-6 6'
};
const icon = key => '<svg class="icon" aria-hidden="true" fill="none" viewBox="0 0 24 24" stroke="currentColor" stroke-width="1.8" stroke-linejoin="round" stroke-linecap="round"><path d="'+symbols[key]+'"/></svg>';
all('[data-i]').forEach(el=>el.outerHTML=icon(el.dataset.i));
const sub = s=>s.replace(/\d+/g,n=>'<sub>'+n+'</sub>');
const ionText = s=>sub(s.slice(0,-1).replace(/-/g,'−'))+'<sup>'+(s.endsWith('-')?'−':'+')+'</sup>';
const formula = (s,z,radical='')=>`[${sub(s)}]<sup>${radical}${z===1?'+':'−'}</sup>`;
const minus = '<span class="emptyCell">—</span>';
const note = text => `<span class="note">${text}</span>`;
const equation = (before, operator, change, result) => `<code>${before} ${operator} ${change} = ${result}</code>`;
const lossEquation = (before, change, result) => equation(before,'−',change,result);
const atomEquation = r => equation(engine.fixed(engine.mass(r.formula),8),r.z===1?'−':'+',rules.masses.e,r.exact_mz);
const names = {ead:'EAD',product:'按母离子 MS²',lcb:'长链碱基',acyl:'酰基碎片',head:'头基碎片',ms:'母离子',eff:'有效母离子'};
const options = ['2:0','8:0','10:0','12:0','14:0','14:1','15:0','16:0','16:1','17:0','18:0','18:1','18:2','18:3','20:0','20:1','20:3','20:4','20:5','22:0','22:4','22:5','22:6','24:0','24:1'];
const presets = [['PC','16:0','18:1','去甲基化'],['PS','16:0','18:1','双路径'],['PE','18:1',null,'溶血磷脂'],['PI','18:0','20:4','二次脱羧'],['PE','P-18:0','20:4','缩醛磷脂'],['PC','O-16:0','18:1','烷基醚'],['PC','16:0','18:2(9Z,12Z)','EAD 双键阶梯']];
const spClasses=rules.sphingolipids.classes;
const spExamples=[['Cer','d18:1','16:0','酰胺键'],['SM','d18:1','16:0','磷酸胆碱'],['SPH','t18:0',null,'三羟基'],['Cer','d18:0','h16:0','α-羟基'],['SPH','d18:2',null,'鞘二烯醇'],['Cer','t18:1','24:0','EAD 三羟基'],['HexCer','d18:1(4E)','16:0','EAD 糖基保留']];
const bases=['m18:0','m18:1','d16:0','d16:1','d17:1','d18:0','d18:1','d18:2','d20:0','d20:1','t18:0','t18:1','t20:0'];
let selected='', bond='acyl';
const pickPre=$('precursor');
const pHints={Li:'锂加合',Cl:'氯加合','-CH3':'去甲基化'};
let sp=false;
const familyStates=new Map();
let head='PC', lyso=false, tab='acyl', data=null, rows={}, picked=null, routeOpen=false, toastTimer;
const first=$('first'),second=$('second'),ordered=$('ordered');
const isOffline=location.protocol==='file:';
all('[data-online-only]').forEach(node=>node.hidden=isOffline);
all('[data-offline-only]').forEach(node=>node.hidden=!isOffline);
const mzmlLink=$('mzmlLink');
const mzmlRoute=isOffline?'http://127.0.0.1:8765/mzml':'/mzml';
mzmlLink.href=mzmlRoute;
mzmlLink.title='查看 DDA 鉴定、共洗脱加合物与 EAD 解混';
if(isOffline){
  mzmlLink.target='_blank';mzmlLink.rel='noopener';
  mzmlLink.title='请先双击 Start-Easylipid.cmd 启动本地分析服务';
  mzmlLink.onclick=()=>toast('页面打不开时，请先双击 Start-Easylipid.cmd');
}
$('mzmlHelp').onclick=event=>{
  event.preventDefault();
  const source=$('offlineMzml').textContent;
  if(!source)return toast('请打开生成的 Easylipid.html 查看 mzML 分析结果');
  const url=URL.createObjectURL(new Blob([JSON.parse(source)],{type:'text/html;charset=utf-8'}));
  window.open(url,'_blank','noopener');
  setTimeout(()=>URL.revokeObjectURL(url),60000);
};
function toast(s) {
  clearTimeout(toastTimer); $('toast').textContent=s; $('toast').hidden=false;
  toastTimer=setTimeout(()=>$('toast').hidden=true,2300);
}
function closeMenus() {
  all('.menu').forEach(m=>m.hidden=true);
  all('[aria-controls^="options"],#export').forEach(b=>b.setAttribute('aria-expanded','false'));
}
function toggleMenu(btn) {
  const menu = $(btn.getAttribute('aria-controls')), show=menu.hidden;
  closeMenus();
  if (!show) return;
  menu.hidden=false;
  btn.setAttribute('aria-expanded','true');
  if (!btn.dataset.for) return;
  const {top,bottom}=btn.getBoundingClientRect(), value=$(btn.dataset.for).value.trim();
  menu.classList.toggle('above',innerHeight-bottom<235&&top>238);
  all('button',menu).forEach(b=>b.classList.toggle('current',b.textContent===value));
  menu.scrollTop=Math.max(0,(menu.querySelector('.current')?.offsetTop||0)-65);
}
all('#export,.pick').forEach(button=>button.onclick=()=>toggleMenu(button));
const pickChain=(input,value)=>{input.value=value;closeMenus();refresh();input.focus();input.select()};
document.addEventListener('click',e=>{if(!e.target.closest('.pick,.menu,#export'))closeMenus()});
document.addEventListener('keydown',e=>{
  if (e.key==='Escape') {closeMenus();hideTip();if (!$('overlay').hidden) closeGuide()}
  if (!$('overlay').hidden && e.key==='Tab') {e.preventDefault();$('close').focus()}
});
function setGuide(open) {
  $('overlay').hidden=!open;
  document.body.style.overflow=open?'hidden':'';
  $(open?'close':'guide').focus();
}
const closeGuide=()=>setGuide(false);
$('guide').onclick=()=>setGuide(true);$('close').onclick=closeGuide;
$('overlay').onclick=({target})=>{if(target===$('overlay'))closeGuide()};
$('atoms').innerHTML=Object.entries(rules.masses).map(([k,v])=>'<span>'+k+' &nbsp;'+v+' Da</span>').join('');
function setFamily(next,initial=false) {
  if(!initial && next===sp)return;
  if(!initial)familyStates.set(sp,{head,lyso,tab,bond,selected,a:first.value,b:second.value,ordered:ordered.checked});
  sp=next;
  document.body.classList.toggle('sp',sp);
  $('familySP').setAttribute('aria-pressed',String(sp));$('familyGP').setAttribute('aria-pressed',String(!sp));
  $('bondSetting').hidden=sp;$('gpSetting').hidden=sp;ordered.parentNode.hidden=sp;$('swap').hidden=sp;$('spHelp').hidden=!sp;
  $('headTitle').textContent=sp?'鞘脂类别':'头基类型';
  $('chainFormat').textContent=sp?'长链碱基 / N-酰基':'碳数 : 双键数';
  first.placeholder=sp?'如 d18:1':'如 16:0';second.placeholder=sp?'如 16:0':'如 18:1';
  names.acyl=sp?'N-酰基':'酰基碎片';$('acylTab').firstChild.nodeValue=names.acyl+' ';
  $('heads').innerHTML=Object.keys(sp?spClasses:rules.heads).map(id=>`<button data-head="${id}">${id}</button>`).join('');
  $('examples').replaceChildren(...(sp?spExamples:presets).map(([id,a,b,text],i)=>{
    const name=(b||sp?id:'L'+id)+' '+a+(b?(sp||/^[OP]-/.test(a)?'/':'_')+b:'');
    return el('button',{className:'example',onclick:()=>usePreset(i),
      innerHTML:`<strong>${name}</strong><span>${text}</span>${icon('arrow')}`});
  }));
  const choices=sp?[bases,[...options.slice(3),'h16:0','h18:0','h24:0']]:[options,options];
  [first,second].forEach((input,i)=>$(i?'optionsB':'optionsA').replaceChildren(
    ...choices[i].map(value=>el('button',{onclick:()=>pickChain(input,value)},value))));
  const old=familyStates.get(sp);
  if(!old)return usePreset(0);
  ({head,lyso,tab,bond,selected,a:first.value,b:second.value,ordered:ordered.checked}=old);
  routeOpen=false;
  refresh();
}
$('heads').onclick=({target})=>{
  if(!target.dataset.head)return;
  head=target.dataset.head;
  if(head.endsWith('Cer')&&head!=='Cer')tab='ead';
  routeOpen=false;selected='';refresh();
};
function usePreset(i) {
  const [id,a,b,label]=(sp?spExamples:presets)[i];
  head=id;first.value=a;second.value=b||(sp?'16:0':'18:1');lyso=!sp&&!b;
  ordered.checked=false;tab=label.startsWith('EAD')?'ead':'product';routeOpen=false;bond='acyl';selected='';
  refresh();
}
for(const [id,value] of [['familyGP',false],['familySP',true]])$(id).onclick=()=>setFamily(value);
for(const [id,value] of [['gp',false],['lyso',true]])$(id).onclick=()=>{lyso=value;refresh()};
$('swap').onclick=()=>{[first.value,second.value]=[second.value,first.value];refresh()};
$('reset').onclick=()=>usePreset(0);
ordered.onchange=refresh;
all('[data-bond]').forEach(btn=>btn.onclick=()=>{
  bond=btn.dataset.bond;first.value=first.value.trim().replace(/^[PO]-/i,'');
  selected='';if(tab!=='ead')tab='product';refresh();
});
pickPre.onchange=()=>{
  if(!data||!data.precursors[pickPre.value])return;
  selected=pickPre.value;rows.product=data.ms2_by_precursor[selected];picked=null;
  renderResults();pickPre.focus();
};
for (const el of [first,second]) {
  el.oninput=()=>{closeMenus();el.value=el.value.replace(/：/g,':');refresh()};
  el.onkeydown=e=>{
    if(e.key==='ArrowDown'){e.preventDefault();const b=el.parentNode.querySelector('.pick');toggleMenu(b);
      const m=$(b.getAttribute('aria-controls'));if(!m.hidden)(m.querySelector('.current')||m.querySelector('button')).focus()}
    if(e.key==='Enter'){el.blur();closeMenus()}
  };
  el.onfocus=()=>el.select();
}
function refresh() {
  picked=null;hideTip();
  $('gp').setAttribute('aria-pressed',String(!lyso));$('lyso').setAttribute('aria-pressed',String(lyso));
  const classes=sp?spClasses:rules.heads;
  const single=lyso||head==='SPH';
  if(!sp&&/^[PO]-/i.test(first.value.trim())){
    bond=first.value.trim()[0].toUpperCase()==='P'?'vinyl-ether':'ether';
    first.value=first.value.trim().slice(2);selected='';if(tab!=='ead')tab='product';
  }
  const isEther=!sp&&bond!=='acyl';
  const prefix=sp?'':rules.ms2.bonds[bond];
  all('[data-bond]').forEach(btn=>btn.setAttribute('aria-pressed',String(btn.dataset.bond===bond)));
  $('bondName').textContent={acyl:'酯键',ether:'烷基醚','vinyl-ether':'缩醛磷脂'}[bond];
  $('bondHelp').hidden=!isEther;
  $('bondHelp').textContent=bond==='ether'?'链 A 为 sn-1 烷基醚，只有酯链生成脂肪酸碎片。':'双键数不计入乙烯基醚固有的双键。';
  $('chainTitle').textContent=sp||isEther?'链组成':'脂肪酰基链';
  ordered.parentNode.hidden=sp||isEther;
  if(isEther)ordered.checked=!single;
  all('#heads button').forEach(b=>{
    b.setAttribute('aria-pressed',String(b.dataset.head===head)); b.textContent=(lyso?'L':'')+b.dataset.head;
    b.title=(lyso?'溶血':'')+classes[b.dataset.head].name;
  });
  const family=(lyso?'溶血':'')+classes[head].name;
  $('fullName').textContent=family;$('hydroxyHelp').hidden=single;
  second.disabled=second.parentNode.querySelector('button').disabled=single;
  ordered.disabled=$('swap').disabled=single||sp||isEther;
  second.parentNode.classList.toggle('disabled',single);ordered.parentNode.classList.toggle('off',single);
  if(single||sp)ordered.checked=false;
  $('aLabel').textContent=sp?'LCB':isEther?prefix:ordered.checked?'sn-1':'链 A';
  $('bLabel').textContent=sp?'N-酰基':ordered.checked?'sn-2':'链 B';
  $('lcbTab').hidden=!sp;$('acylTab').hidden=head==='SPH'||(lyso&&isEther);$('headTab').hidden=sp&&head!=='SM';
  if($(tab+'Tab').hidden)tab='product';
  let valid=true;
  const clean=[];
  [first,second].forEach((input,i)=>{
    const err=$(i?'errB':'errA');let msg='';
    try {
      if(!input.disabled){
        const type=sp?(i?'NAcyl':'LCB'):'GP';
        const raw=!sp&&!i?prefix+input.value.trim():input.value;
        const value=raw.includes('(')?eadEngine.parseChain(raw,type).label:raw;
        clean[i]=value;
        if(sp)(i?engine.nAcyl:engine.lcb)(value);
        else engine.chain(!i?value.replace(/^[OP]-/i,''):value);
      }
    } catch(e){msg=e.message;valid=false}
    err.textContent=msg;err.hidden=!msg;input.setAttribute('aria-invalid',String(!!msg));input.parentNode.classList.toggle('invalid',!!msg);
  });
  $('results').hidden=!valid;$('empty').hidden=valid;$('export').disabled=!valid;
  if(!valid){data=null;return}
  data=engine.calculate(head,clean,ordered.checked);
  if(!data.precursors[selected])selected=sp||isEther?'H':head==='PC'?'HCOO':'-H';
  const precursors=Object.entries(data.precursors);
  pickPre.replaceChildren(...[1,-1].map(z=>el('optgroup',{label:z===1?'ESI+ 正离子':'ESI− 负离子'},
    ...precursors.filter(([,p])=>p.z===z).map(([key,p])=>new Option(`${p.label}  ·  ${p.mz}`,key)))));
  pickPre.value=selected;
  const lipidClass=data.name.split(' ')[0];
  const chainA=(sp?'':rules.ms2.bonds[bond])+first.value.trim();
  const chainB=second.disabled?'':(sp||data.ordered?'/':'_')+second.value.trim();
  mzmlLink.href=mzmlRoute+'?target='+encodeURIComponent(lipidClass+' '+chainA+chainB);
  $('lipid').textContent=data.name;$('formula').innerHTML=sub(data.formula);$('mass').textContent=data.neutral_mass;
  $('mass').title=data.exact_neutral_mass+' Da';$('classLabel').textContent=family;
  rows=makeRows(data);
  rows.product=data.ms2_by_precursor[selected];
  rows.ms.sort((a,b)=>b.z-a.z);
  for(const r of rows.ms)if(!r.hint)r.hint=pHints[r.id]||'理论参考';
  Object.keys(rows).forEach(k=>$(k+'Tab').querySelector('span').textContent=rows[k].length);
  renderResults();
}
function makeRows(d) {
  const sphingolipid=d.family==='SP', pc=d.head==='PC', sph=d.head==='SPH';
  const hints={
    H:!sphingolipid&&['PE','PC'].includes(d.head)?'常见质子化峰':'质子化'+(sphingolipid?'':'离子'),
    Na:'钠加合',K:'钾加合',NH4:['PG','PI','PA'].includes(d.head)?'含铵流动相常见':'铵加合',
    '-H':sphingolipid ? (sph||d.head==='SM'?'通常较弱':'去质子化') : (pc?'通常较弱':'常用母离子'),
    HCOO:sph?'通常较弱':pc?'甲酸体系常用':'甲酸根加合',CH3COO:pc?'乙酸体系常用':'乙酸根加合',
  };
  const groups={acyl:[],lcb:[],head:[...d.head_fragments].sort((a,b)=>b.z-a.z),
    ms:Object.entries(d.precursors).map(([id,r])=>({...r,id,name:r.label,hint:hints[id]}))};
  if(sphingolipid){
    const base={...d.lcb_fragments[0],label:'[LCB+H]+'};
    groups.lcb=d.lcb_fragments.map(r=>({...r,chain:d.lcb.label,position:'LCB',route:r.loss_mass?base:null}));
    groups.acyl=d.acyl_fragments.map(r=>({...r,chain:d.n_acyl.label,position:'N-酰基',route:r.loss_mass?d.routes[0]:null,
      path:r.series||'',name:(r.series?r.series+' · ':'')+r.name}));
    for(const r of d.source_ions){
      const delta=engine.mass(r.formula,1)-engine.mass(d.formula);
      groups.ms.splice(4,0,{...r,source:true,hint:r.name,offset:engine.fixed(delta),exact_offset:engine.fixed(delta,8)});
    }
    return groups;
  }
  d.acyl_fragments.forEach((a,i)=>{
    const base={chain:a.acyl_label,idx:i+(d.ether?1:0),acylIndex:i,position:d.ordered?'sn-'+(i+1+(d.ether?1:0)):'链 '+(i?'B':'A'),z:-1};
    groups.acyl.push({...base,name:'羧酸根离子',kind:'rcoo',formula:a.rcoo_formula,mz:a.rcoo_mz,exact_mz:a.exact_rcoo_mz});
    for(const [j,l] of a.losses.entries()){
      for (const k of ['ketene','fa']){
        const r=d.routes[j];
        groups.acyl.push({...base,kind:k,name:k==='fa'?'丢失游离脂肪酸':'丢失烯酮',route:r,
          path:d.routes.length>1?(j?'次路径':'主路径'):'',weak:d.lyso&&k==='ketene',
          loss_formula:a[k+'_formula'],loss_mass:a[k+'_mass'],exact_loss_mass:a['exact_'+k+'_mass'],
          formula:l['nl_'+k+'_formula'],mz:l['nl_'+k+'_mz'],exact_mz:l['exact_nl_'+k+'_mz']});
      }
    }
    if(a.co2_loss_mz)groups.acyl.push({...base,name:'羧酸根脱 CO₂',kind:'co2',mz:a.co2_loss_mz,
      exact_mz:a.exact_co2_loss_mz,formula:a.co2_loss_formula,loss_formula:'CO2',loss_mass:d.co2_mass,
      exact_loss_mass:d.exact_co2_mass,from:a.exact_rcoo_mz});
  });
  return groups;
}
function routeBlock() {
  const {routes,precursors}=data, [r]=routes, multiple=routes.length>1;
  const via=r.via.map(v=>{
    const p=precursors[v.precursor];
    return `<p>${ionText(p.label)} 丢失${v.name} ${sub(v.formula)}（${v.loss_mass} Da）<br>${lossEquation(p.exact_mz,v.exact_loss_mass,r.exact_mz)}</p>`;
  }).join('')||`<p>由中性分子去质子形成 ${formula(r.formula,-1)}，再分别减去${sp?'脂肪酰胺':'各链的脂肪酸'}或烯酮质量。<br>${lossEquation(data.exact_neutral_mass,precursors['-H'].exact_offset.slice(1),r.exact_mz)}</p>`;
  const explanation=r.id==='serine'?`<p>主路径的中间体等同于对应的 ${data.lyso?'LPA':'PA'} 去质子化离子。次路径直接从 ${ionText(routes[1].label)} 丢失脂肪酸或烯酮。</p>`
    :r.id==='demethylated'?`<p>以上加合物均为去甲基化产物 ${formula(r.formula,-1)} 的来源。后续只从该离子扣除${sp?'脂肪酰胺':'脂肪酸'}或烯酮。</p>`:'';
  const labels=routes.map((rt,i)=>`<span class="routeIon"><span>${multiple?(i?'次路径 ':'主路径 '):''}${ionText(rt.label)}</span><strong>${rt.mz}</strong></span>`).join('');
  const caption=multiple?'':`<span class="caption">${{demethylated:'先去甲基化',direct:'直接丢失',serine:'先脱丝氨酸残基'}[r.id]}</span>`;
  return `<div class="route"><button id="routeToggle" class="routeTop" aria-controls="routeBody" aria-expanded="${routeOpen}">${icon('route')}<b>有效母离子 <i>m/z</i></b>${labels}${caption}${icon('down')}</button>
    <div class="routeBody" id="routeBody" ${routeOpen?'':'hidden'}>${via}${explanation}</div></div>`;
}
function derivation(r) {
  const ion=formula(r.formula,r.z);
  if(tab==='ms'&&!r.source)return '中性质量加上经电子校正的离子质量偏移量。<br>'+
    equation(data.exact_neutral_mass,r.offset.startsWith('-')?'−':'+',r.exact_offset.replace('-',''),r.exact_mz);
  if(r.loss_mass) {
    const from=r.route||data.precursors[r.precursor];
    const label=tab==='product'?ionText(r.start_label):from?ionText(from.label):'[RCOO]⁻';
    const before=tab==='product'?r.exact_start_mz:from?.exact_mz||r.from;
    return `${label} 丢失 ${sub(r.loss_formula)}（${r.loss_mass} Da），得到 ${ion}。<br>${lossEquation(before,r.exact_loss_mass,r.exact_mz)}${tab!=='product'&&r.weak?'　溶血磷脂的烯酮丢失可能较弱，仅供理论参考。':''}`;
  }
  if(tab==='product')return (r.position?r.position+' · '+r.chain+'　':'')+ion+'　'+atomEquation(r);
  const hint=tab==='lcb'?'长链碱基质子化得到 ':sp&&tab==='acyl'?'由 N-酰基组成计算 ':r.kind==='rcoo'?'游离脂肪酸 '+sub(data.acyl_fragments[r.acylIndex??r.idx].fa_formula)+' 去质子形成 ':r.precursor?'来自 '+ionText(data.precursors[r.precursor].label)+' 的 ':'固定头基碎片 ';
  return hint+ion+'。<br>'+atomEquation(r);
}
const tablePanel=$('tablePanel');
const tabs=all('.tabs button');
function renderResults(draw=true) {
  if(!data)return;
  if(draw&&tab==='ead')updateEad();
  renderTable();
  if(draw)drawGraph();
}
function fragmentTable(titles, body) {
  const ead=tab==='ead', label=ead?'EAD 碎片':names[tab];
  const headers=titles.map((title,i)=>ead?`<th>${title}</th>`:`<th scope="col" class="${i>2?'num':''}">${title}</th>`).join('');
  return `<div class="tableWrap"><table aria-label="${label}"><thead><tr>${headers}</tr></thead><tbody>${body}</tbody></table></div>`;
}
function fragmentRow({mz, group, kind, ion, value, unit, detail, index, divider}) {
  const id=index===undefined?'':`detail${index}`;
  const classes=['dataRow',divider&&'divider',picked===mz&&'selected'].filter(Boolean).join(' ');
  const action=id?`查看 ${mz} 的计算过程`:`展开 ${mz} 计算过程`;
  return `<tr class="${classes}" data-mz="${mz}"${id?` data-index="${index}"`:''}><td>${group}</td>
    <td class="kind">${kind}</td><td class="ionFormula form">${ion}</td>
    <td class="num numeric loss" data-mobile="${unit}">${value}</td>
    <td class="mz"><button aria-label="${action}" aria-expanded="false"${id?` aria-controls="${id}"`:''}>${mz}${icon('down')}</button></td></tr>
    <tr class="calc"${id?` id="${id}"`:''} hidden><td colspan="5">${detail}</td></tr>`;
}
function renderTable() {
  const seq=rows[tab]||[], byIon=tab==='product', ead=tab==='ead';
  $('eadControls').hidden=!ead;
  $('eadCSV').hidden=$('eadJSON').hidden=!ead||!eadResult;
  tablePanel.classList.toggle('product',byIon||ead);
  $('precursorControl').hidden=!byIon;
  $('pathCSV').hidden=!byIon||seq.length===0;
  $('copy').disabled=!seq.length;
  tabs.forEach(button=>{
    const active=button.dataset.tab===tab;
    button.setAttribute('aria-selected',String(active));
    button.tabIndex=active?0:-1;
  });
  tablePanel.setAttribute('aria-labelledby',tab+'Tab');
  if(byIon){
    const p=data.precursors[selected],mid=seq.find(r=>r.kind==='intermediate');
    $('routeHint').innerHTML=selected==='-CH3'?'直接从去甲基化离子计算':mid?
      '先生成 <span class="formula">'+ionText(mid.name.includes('去甲基')?'[M-CH3]-':mid.name.includes('脱氨')?'[M+H]+':mid.name.includes('丝氨酸')?'[M-H-C3H5NO2]-':'[M-H]-')+' <b>'+mid.mz+'</b></span>':
      rules.ms2.metals.includes(selected)?'碱金属加合路径':p.z>0?'非金属加合路径':'负离子路径';
  }
  if(!seq.length){
    const message=ead?'当前条件下没有可显示的 EAD 碎片。':'本模型尚未为该加合物配置特征碎片。可切换到 [M+H]⁺ 查看非金属加合路径。';
    tablePanel.innerHTML=`<p class="emptyData">${message}</p>`;
    return;
  }
  if(ead){
    tablePanel.innerHTML=eadTable(seq);
    return;
  }
  const titles={product:['归属','碎片 / 路径','产物离子式','本步丢失 / Da','产物 m/z'],lcb:['模式','长链碱基碎片','产物离子式','中性丢失 / Da','产物 m/z'],
    acyl:[sp?'N-酰基':'酰基链','碎片归属','产物离子式','中性丢失 / Da','产物 m/z'],
    ms:['模式',sp?'离子形式':'加合离子','离子式','质量偏移 / Da',sp?'离子 m/z':'母离子 m/z'],
    head:['模式','碎片归属','产物离子式','中性丢失 / Da','产物 m/z']}[tab];
  const body=seq.map((r,i)=>{
    const badge=byIon?(r.kind==='intermediate'?'中间体':r.kind.includes('head')?'头基':r.kind==='choline'?'胆碱':'母离子')
      :r.z===1?'ESI+':'ESI−';
    const isChain=byIon&&r.chain||tab==='acyl';
    const secondChain=byIon?['sn-2','链 B'].includes(r.position):r.idx;
    const position=tab==='acyl'&&data.ordered?`<span class="chainId">${r.position}</span>`:'';
    const group=isChain?`${position}<span class="tag ${secondChain?'b':''}">${r.chain}</span>`
      :`<span class="mode ${r.z===1?'pos':''}">${badge}</span>`;
    const origin=byIon&&r.loss_mass&&r.start_label!==data.precursors[selected].label;
    const kind=byIon?r.name+(origin?note(`起点 ${ionText(r.start_label)} · ${r.start_mz}`):r.position?note(r.position):'')
      :tab==='ms'?ionText(r.label)+note(r.hint):r.name+(r.kind==='rcoo'?note('[RCOO]⁻'):'')+
        (r.path&&!r.series?note(r.path):'')+(r.weak?'<span class="weak">弱信号 / 理论参考</span>':'')+
        (r.precursor&&!r.route?note(ionText(data.precursors[r.precursor].label)):'');
    const val=tab==='ms'?(r.offset[0]==='-'?'−'+r.offset.slice(1):'+'+r.offset):r.loss_mass;
    const divider=i>0&&(r.z!==seq[i-1].z||r.idx!==seq[i-1].idx);
    return fragmentRow({mz:r.mz, group, kind, ion:formula(r.formula,r.z), value:val||minus,
      unit:val?(tab==='ms'?'偏移 ':'丢失 '):'', detail:derivation(r), index:i, divider});
  }).join('');
  const b=data.lcb, intro=tab==='acyl'?routeBlock():tab==='lcb'?
    `<div class="route"><div class="routeTop">${icon('flask')}<b>${b.label}</b><span>${sub(b.formula)}</span><strong>${b.neutral_mass} Da</strong><span>游离碱基 · ${b.hydroxyls} 个羟基</span></div></div>`:'';
  const notes=tableNotes(seq).filter(Boolean).map(note=>`<p>${note}</p>`);
  tablePanel.innerHTML=intro+fragmentTable(titles,body)+(notes.length?`<div class="notes">${notes.join('')}</div>`:'');
}
function tableNotes(seq) {
  if(tab==='product')return [
    selected==='-CH3'&&'已选择 [M−CH₃]⁻，后续中性丢失不再扣减甲基。',
    rules.ms2.metals.includes(selected)&&rules.ms2.headgroups[head]&&`头基金属盐按头基少一个氢、加一个 ${selected} 计算。协同丢失保留产物的正电荷。`,
    data.ether&&'sn-1 为醚链，不生成羧酸根、酰基正离子、脂肪酸或烯酮丢失。',
    sp&&head==='SM'&&selected==='Na'&&'磷酸胆碱与甲醛联合丢失的质量包含 CH₂O 的 30.0106 Da。',
    seq.some(r=>r.kind==='choline_fa')&&'胆碱断裂与脂肪酸组合丢失为理论候选，需结合实测谱图确认。',
    head!=='PA'&&seq.some(r=>r.kind==='vinyl_ether')&&'头基醇和烯基链醇按净增量各加一分子水计算，该组合为理论候选。',
    sp&&head==='SM'&&data.lcb.hydroxyls===1&&'假定碱基 C₁ 有可连接头基的羟基，不适用于 1-脱氧碱基。',
  ];
  if(sp){
    const singleOH=data.lcb.hydroxyls===1;
    const notes={ms:()=>[data.ionization_note],head:()=>['SM 与 PC 共有磷酸胆碱离子 184.0733。此模型不列入 PC 的 224.0682、226.0839、224.0693 和 242.0799 甘油骨架碎片。'],
      acyl:()=>[head==='SM'?'先去甲基化，再计算 N-酰基丢失。S、T、U 为高碰撞能量下的候选离子。':'从去质子化母离子计算烯酮和脂肪酰胺丢失，同时列出再脱水的产物。',
        new Set(seq.map(r=>r.exact_mz)).size<seq.length&&'部分产物的 m/z 相同。表格保留各项归属，图中重合峰共用一个位置。',
        data.n_acyl.hydroxy&&'N-酰基含一个额外的氧，相关离子按保留 α-羟基计算。'],
      lcb:()=>[head==='SM'&&'SM 的长链碱基碎片可能较弱，通常需要较高碰撞能量。',
        singleOH?'单羟基碱基仅列出元素组成允许的单脱水峰。':`脱两分子水的产物 m/z 为 ${data.lcb_fragments[2].mz}。脱水并丢失甲醛的通道假设碱基具有 C₁ 羟甲基。`],
    };
    return [...notes[tab](),head==='SM'&&singleOH&&'m 仅指定羟基数。此处假设 C₁ 有可连接头基的羟基，结果不适用于 1-脱氧碱基。'];
  }
  if(tab==='acyl'){
    const [acyl]=data.acyl_fragments;
    const overlap=data.lyso&&rows.head.find(h=>h.z===-1&&h.exact_mz===acyl.losses[0].exact_nl_fa_mz);
    return [data.lyso&&`${data.head==='PS'?'主路径中，':''}失去游离脂肪酸后不再含酰基${overlap?`，产物与${overlap.name}离子峰重合（m/z ${acyl.nl_fa_mz}）。`:'。'}`,
      data.sn_note,data.acyl_fragments.some(a=>a.co2_loss_mz)&&`碳数 ≥ 20 且双键数 ≥ 4，已列出羧酸根再丢失 CO₂（${data.co2_mass} Da）的理论峰。`];
  }
  if(tab==='ms')return [head==='PC'?'负离子模式下优先参考甲酸根或乙酸根加合物。去甲基化后再计算酰基中性丢失。':'负离子模式下通常参考 [M−H]⁻。加合离子是否检出取决于流动相和离子源条件。'];
  return ['标有母离子和中性丢失质量的行显示丢失后的产物 m/z。固定头基离子不随酰基链变化。'];
}
tablePanel.onclick=event=>{
  const route=event.target.closest('#routeToggle');
  if(route){
    routeOpen=!routeOpen;
    route.setAttribute('aria-expanded',String(routeOpen));
    $('routeBody').hidden=!routeOpen;
    return;
  }
  const row=event.target.closest('.dataRow'), selection=window.getSelection();
  if(!row||tab!=='ead'&&selection.toString()&&row.contains(selection.anchorNode))return;
  const detail=row.nextElementSibling, open=detail.hidden;
  detail.hidden=!open;
  row.querySelector('button').setAttribute('aria-expanded',String(open));
  if(tab!=='ead')row.classList.toggle('expanded',open);
  picked=open?row.dataset.mz:null;
  markPicked();
};
for(const [event, highlighted] of [['mouseenter',true],['mouseleave',false]]){
  tablePanel.addEventListener(event,({target})=>{
    if(target.matches('.dataRow'))markPeak(highlighted?target.dataset.mz:picked);
  },true);
}
const markPeak=mz=>all('.peak').forEach(g=>g.classList.toggle('hot',g.dataset.mz===mz));
function markPicked(){
  all('.dataRow').forEach(tr=>tr.classList.toggle('selected',tr.dataset.mz===picked));markPeak(picked);
}
tabs.forEach(b=>{
  b.onclick=()=>{tab=b.dataset.tab;picked=null;renderResults()};
  b.onkeydown=e=>{
    if(!['ArrowLeft','ArrowRight','Home','End'].includes(e.key))return;
    e.preventDefault();const visible=tabs.filter(btn=>!btn.hidden),n=visible.length;
    const next=visible[e.key==='Home'?0:e.key==='End'?n-1:(visible.indexOf(b)+(e.key==='ArrowLeft'?n-1:1))%n];
    next.click();next.focus();
  }
});
const hideTip=()=>$('graphTip').hidden=true;
function getPeaks() {
  const map=new Map();
  const add=(r,type,label)=>{
    if(!map.has(r.mz))map.set(r.mz,{type,mz:r.mz,items:[]});
    map.get(r.mz).items.push(label);
  };
  if(tab==='ead')rows.ead.forEach(r=>add(r,r.source_chain?'acyl':'head',r.name+(r.source_chain?' · '+r.source_chain:'')));
  else if(tab==='product')rows.product.forEach(r=>add(r,r.kind==='intermediate'?'eff':r.chain?'acyl':'head',(r.chain?r.chain+' · ':'')+r.name));
  else if(sp&&tab!=='acyl')rows[tab].forEach(r=>add(r,r.z===1?'acyl':'head',(r.z===1?'ESI+ · ':'ESI− · ')+(tab==='ms'?ionText(r.label):r.name)));
  else{
    data.routes.forEach(r=>add(r,'eff','有效母离子 '+ionText(r.label)));
    rows.acyl.forEach(r=>add(r,'acyl',r.position+' · '+r.chain+' '+r.name+(r.path?' · '+r.path:'')));
    if(!sp)rows.head.filter(r=>r.z===-1).forEach(r=>add(r,'head',r.name));
  }
  return [...map.values()].sort((a,b)=>Number(a.mz)-Number(b.mz));
}
function svgNode(tag, attrs, ...children) {
  const node=document.createElementNS('http://www.w3.org/2000/svg',tag);
  for(const [name,value] of Object.entries(attrs))node.setAttribute(name,value);
  node.append(...children);
  return node;
}
const svgLine=(x1,x2,y1,y2,style)=>svgNode('line',{x1,x2,y1,y2,...style});
const svgText=(x,y,value,attrs)=>svgNode('text',{x,y,'text-anchor':'middle',...attrs},value);
const productLegends={ead:{acyl:'链 / 骨架',head:'头基'},product:{acyl:'链碎片',head:'头基 / 丢失',eff:'中间体'}};
function drawGraph() {
  hideTip();
  const host=$('graph'), w=host.clientWidth, h=host.clientHeight;
  if(!data||!w)return;
  const isEad=tab==='ead', byIon=tab==='product';
  const mode=isEad?'EAD':byIon?(data.precursors[selected].z===1?'ESI+':'ESI−'):!sp||tab==='acyl'?'ESI−':tab==='lcb'?'ESI+':'ESI±';
  const subtitle=isEad&&eadResult?eadResult.precursor.label:byIon?data.precursors[selected].label:sp?names[tab]:'';
  $('graphTitle').textContent=mode+' 理论峰位'+(subtitle?' · '+subtitle:'');
  const peaks=getPeaks(), present=new Set(peaks.map(p=>p.type));
  const legend=productLegends[tab]||(!sp?{acyl:'酰基碎片',head:'头基碎片',eff:'有效母离子'}:
    tab==='acyl'?{acyl:'N-酰基碎片',eff:'有效母离子'}:tab==='lcb'?{acyl:'长链碱基'}:{acyl:'ESI+',head:'ESI−'});
  $('legend').innerHTML=Object.entries(legend).filter(([key])=>!productLegends[tab]||present.has(key))
    .map(([key,label])=>`<span class="${key}">${label}</span>`).join('');
  host.setAttribute('aria-label',mode+' 理论峰位，线高不代表丰度');
  if(!peaks.length){host.innerHTML='<p class="noPeaks">暂无该路径的理论峰位</p>';return}
  const min=Number(peaks[0].mz), max=Number(peaks.at(-1).mz), span=max-min;
  const zoom=(sp||byIon||isEad)&&span>=1&&max<1e6, target=(zoom?span*1.1:max)/(w>680?8:w>420?6:4);
  const power=Math.pow(10,Math.floor(Math.log10(target)));
  const step=[1,1.5,2,2.5,5,10].map(v=>v*power).find(v=>v>=target);
  const low=zoom?Math.max(0,Math.floor((min-span*.05)/step)*step):0;
  const end=Math.ceil((zoom?max+span*.05:max*1.025)/step)*step, start=zoom?17:11, right=w-32, base=h-24, top=base-36;
  const x=value=>start+(right-start)*(value-low)/(end-low);
  const graph=svgNode('svg',{width:w,height:h,'aria-label':mode+' 理论质荷比分布'},
    svgLine(start,right,base,base,{stroke:'#8aacb5',opacity:.65}));
  for(let i=0;i<=Math.round((end-low)/step);i++){
    const value=low+i*step, xx=x(value), tick=value>=1e6?value.toExponential(0).replace('+',''):String(value);
    graph.append(svgLine(xx,xx,11,base,{stroke:'#bbdadf','stroke-opacity':.13,'stroke-dasharray':'3 5'}),svgText(xx,h-5,tick,{class:'tick'}));
    if(value<end)graph.append(...[1,2,3,4].map(j=>svgNode('path',{d:`M${x(value+j*step/5)} ${base}v-4`,stroke:'#acc7ce','stroke-opacity':.45})));
  }
  graph.append(svgText(w,base-3,'m/z',{class:'tick','text-anchor':'end'}));
  const lanes=[[],[],[]], priority={eff:0,acyl:1,head:2};
  for(const p of peaks.slice().sort((a,b)=>priority[a.type]-priority[b.type])){
    const xx=x(+p.mz), half=(p.mz.length*(w<500?6.5:7.15)+7)/2;
    if(half*2>w/2)continue;
    for(const shift of [0,-.43,.43,-.8,.8]){
      const cx=Math.min(w-half,Math.max(half,xx+half*2*shift));
      const lane=lanes.findIndex(intervals=>intervals.every(([a,b])=>a>cx+half||b<cx-half));
      if(lane<0)continue;
      lanes[lane].push([cx-half,cx+half]);
      p.label={x:cx,y:top-10-lane*(w<500?16:19)};
      break;
    }
  }
  // Append leaders before the marks so neighboring labels stay in front.
  const marks=peaks.map((p,i)=>{
    const xx=x(+p.mz), l=p.label, title=p.items.map(label=>label.replace(/<[^>]*>/g,'')).join('，');
    if(l&&(Math.abs(l.x-xx)>1||top-l.y>14))graph.append(svgNode('path',{class:p.type,
      d:`M${xx} ${top-4} L${l.x} ${l.y+4}`,stroke:'var(--mark)','stroke-opacity':.48,'stroke-width':1,fill:'none','pointer-events':'none'}));
    const children=[svgNode('path',{class:'stick',d:`M${xx} ${base} V${top}`,'stroke-width':2.3}),svgNode('circle',{cx:xx,cy:top,r:3})];
    if(l)children.push(svgText(l.x,l.y,p.mz));
    children.push(svgNode('rect',{x:xx-6,y:top-5,width:12,height:base-top+6,fill:'transparent'}));
    return svgNode('g',{class:'peak '+p.type+(p.mz===picked?' hot':''),role:'button',tabindex:0,
      'aria-label':p.mz+' '+title,'data-index':i,'data-mz':p.mz},...children);
  });
  const show=p=>showPeak(p,x(+p.mz),peaks,x,host);
  const choose=p=>{
    if(picked===p.mz){picked=null;markPicked();hideTip();return}
    picked=p.mz;
    if(!sp&&tab!=='product'&&tab!=='ead')tab=p.type==='head'?'head':'acyl';
    routeOpen=p.type==='eff';renderResults(false);markPicked();show(p);
  };
  for(const [event,handler] of [['mouseenter',show],['focus',show],['mouseleave',hideTip],['blur',hideTip],['click',choose],['keydown',choose]])
    graph.addEventListener(event,e=>{
      const mark=event==='click'?e.target.closest('.peak'):e.target.matches('.peak')?e.target:null;
      if(!mark||(event==='keydown'&&!['Enter',' '].includes(e.key)))return;
      if(event==='keydown')e.preventDefault();
      handler(peaks[Number(mark.dataset.index)]);
    },true);
  graph.append(...marks);
  host.replaceChildren(graph);
}
function showPeak(p,xx,peaks,x,host) {
  const tip=$('graphTip'), close=peaks.filter(q=>q!==p&&Math.abs(xx-x(+q.mz))<3.5);
  tip.innerHTML=[p,...close].map(q=>'<b>m/z '+q.mz+'</b>'+q.items.map(label=>'<p>'+label+'</p>').join('')).join('<hr>');
  tip.hidden=false;
  const width=tip.offsetWidth, left=host.offsetLeft+xx, available=host.parentNode.clientWidth;
  tip.style.left=Math.max(8,Math.min(available-width-8,left+(left+width+22<available?14:-width-14)))+'px';
}
if(typeof ResizeObserver==='function')new ResizeObserver(drawGraph).observe($('graph'));
else window.addEventListener('resize',drawGraph);
function exportMatrix(only) {
  if(only==='ead')return [['脂质','母离子','层','假设','链','断键左碳','离子式','电荷','奇电子','丢失式','丢失质量','理论 m/z','精确 m/z'],
    ...(rows.ead||[]).map(r=>[data.name,eadResult.precursor.label,r.layer,r.hypothesis||'',r.source_chain||'',
      r.bond||'',r.formula,r.z,r.radical,r.loss_formula||'',r.loss_mass||'',r.mz,r.exact_mz])];
  const result=[['脂质','中性分子式','中性质量 (Da)','类别','电离模式',sp?'碱基或酰基':'酰基链','位次/编号','归属','路径','起始离子','起始 m/z','中性丢失式','丢失质量 (Da)','离子式','电荷','m/z','未舍入 m/z','备注']];
  const add=(type,r,source,desc,note='')=>result.push([data.name,data.formula,data.neutral_mass,r.source?'源内脱水':names[type],r.z===1?'ESI+':'ESI-',r.chain||'',r.position||'',r.source?r.label:r.name||r.label,desc||'',
    source?.label||'',source?.mz||'',r.loss_formula||'',r.loss_mass||'',r.formula,r.z,r.mz,r.exact_mz,note]);
  for(const key of only?[only]:['ms','eff','lcb','acyl','head','product']){
    if(key==='product'){
      for(const id of only?[selected]:Object.keys(data.ms2_by_precursor))
        for(const r of data.ms2_by_precursor[id])add(key,r,{label:r.start_label,mz:r.start_mz},data.precursors[id].label,r.kind);
      continue;
    }
    if(key==='eff'){
      for(const r of data.routes){
        if(!r.via.length)add(key,r,data.precursors['-H'],'直接丢失');
        else for(const via of r.via)add(key,{...r,loss_formula:via.formula,loss_mass:via.loss_mass},
          data.precursors[via.precursor],'丢失'+via.name);
      }
    } else for(const r of rows[key]){
      const src=r.kind==='co2'?{label:'[RCOO]-',mz:data.acyl_fragments[r.acylIndex??r.idx].rcoo_mz}:r.route||data.precursors[r.precursor];
      add(key,r,src,r.path,r.hint||(r.weak?'可能为弱信号，仅供理论参考':key==='acyl'?data.sn_note||'':''));
    }
  }
  return result;
}
function download(ext,only=null) {
  if(!data)return;
  const isCSV=ext==='csv';
  const content=isCSV?'\uFEFF'+exportMatrix(only).map(r=>r.map(x=>'"'+String(x).replace(/"/g,'""')+'"').join(',')).join('\r\n'):
    JSON.stringify(only==='ead'?eadResult:data,null,2);
  const blob=new Blob([content],{type:isCSV?'text/csv;charset=utf-8':'application/json;charset=utf-8'});
  const href=URL.createObjectURL(blob), suffix=only==='ead'?'-EAD-'+eadResult.adduct:only?'-'+selected:'';
  const link=el('a',{href,download:data.name.replace(/[ :/]/g,'-')+suffix+'-Easylipid.'+ext});
  document.body.append(link);link.click();link.remove();setTimeout(()=>URL.revokeObjectURL(href),10000);
  closeMenus();
}
for(const [id, ext, section] of [['eadCSV','csv','ead'],['eadJSON','json','ead'],['pathCSV','csv','product'],['json','json'],['csv','csv']])
  $(id).onclick=()=>download(ext,section);
$('copy').onclick=async()=>{
  const text=exportMatrix(tab).map(r=>r.join('\t')).join('\r\n');
  let ok=false;
  try{await navigator.clipboard.writeText(text);ok=true}catch(e){
    const tmp=el('textarea',{value:text,style:'position:fixed;left:0;top:0;opacity:0'});
    document.body.append(tmp);tmp.select();
    try{ok=document.execCommand('copy')}catch(ignored){}tmp.remove();$('copy').focus();
  }
  toast(ok?'已复制'+names[tab]+'表格':'浏览器未允许复制，请使用导出结果');
};
const eadLayers={headgroup:'头基',regio:'区域异构',lcb:'LCB / 酰基骨架',ladder:'碳链阶梯',triplet:'烯丙位伴峰'};
function updateEad() {
  const raw=(sp?'':rules.ms2.bonds[bond])+first.value.trim();
  const single=sp?head==='SPH':lyso;
  const showSn=!sp&&single&&bond==='acyl';
  $('eadSnWrap').hidden=!showSn;
  try{
    eadResult=eadEngine.generate(head,single?[raw]:[raw,second.value],{
      adduct:$('eadAdduct').value, ordered:ordered.checked, sn_position:showSn?Number($('eadSn').value)||null:null,
    });
    const {hypotheses,fragments,forbidden,notices,reference_mz}=eadResult, menu=$('eadHyp');
    const hyp=hypotheses.some(h=>h.id===menu.value)?menu.value:'', layer=$('eadLayer').value;
    $('eadHypWrap').hidden=hypotheses.length<2;
    menu.replaceChildren(new Option('全部假设',''),...hypotheses.map(h=>new Option(
      h.chains.map(c=>`sn-${c.sn_position} ${c.label}`).join(' / '),h.id)));
    menu.value=hyp;
    rows.ead=fragments.filter(f=>(!hyp||!f.hypothesis||hyp===f.hypothesis)&&
      (!layer||layer===f.layer||layer==='diagnostic'&&['headgroup','regio','lcb'].includes(f.layer)||
       layer==='triplet'&&f.role==='allylic_diagnostic_pair'));
    const sites=hypotheses[0].chains.filter(c=>c.db_positions?.length).map(c=>
      `${c.label} · ${c.db_positions.map((k,i)=>`Δ${k}${c.db_geometries[i]||''} (n-${c.db_omega[i]})`).join(' / ')}`);
    const bonds=[...new Set(forbidden.filter(f=>!hyp||f.hypothesis===hyp).map(f=>`${f.source_chain} Δ${f.bond}`))];
    $('eadNotice').textContent=[sites.length&&sites.join('，')+'。',...notices,bonds.length&&'跳过 C=C 键 '+bonds.join('、')+'。',
      reference_mz.length&&'附件 t18:1 低质量端参考 m/z '+reference_mz.join(' / ')+'，组成待确认。'].filter(Boolean).join(' ');
  }catch(err){eadResult=null;rows.ead=[];$('eadNotice').textContent=err.message}
}
function eadTable(fragments) {
  const precursor=eadResult.precursor;
  const body=fragments.map(f=>{
    const source=f.source_chain?note(f.hypothesis+' · '+f.source_chain+(f.chain?' · '+f.chain:'')+(f.bond?' · n-'+f.omega:'')):'';
    const detail=f.loss_formula?
      ionText(precursor.label)+' − '+sub(f.loss_formula)+'　'+lossEquation(precursor.exact_mz,f.exact_loss_mass,f.exact_mz):
      atomEquation(f);
    return fragmentRow({mz:f.mz, group:`<span class="mode">${eadLayers[f.layer]}</span>`, kind:f.name+source,
      ion:formula(f.formula,1,f.radical?'·':''), value:f.loss_mass??minus, unit:'丢失 ',
      detail:detail+'　'+(f.radical?'奇电子':'偶电子')});
  }).join('');
  return fragmentTable(['归属','碎片 / 键位','离子式','中性丢失 / Da','产物 m/z'],body);
}
for(const id of ['eadAdduct','eadSn','eadLayer','eadHyp'])
  $(id).onchange=()=>{picked=null;renderResults()};
setFamily(false,true);
})();
