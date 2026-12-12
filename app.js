'use strict';
(() => {
const $ = id => document.getElementById(id);
const all = (s, root=document) => Array.from(root.querySelectorAll(s));
const rules = JSON.parse($('rules').textContent);
const engine = createLipidEngine(rules);
const eadEngine = createEadEngine(rules,engine);
let eadResult=null,eadPeaks=null,eadObserved=null,eadNotice='';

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
const formula = (s,z)=>'['+sub(s)+']<sup>'+(z===1?'+':'−')+'</sup>';
const minus = '<span class="emptyCell">—</span>';
const names = {ead:'EAD',product:'按母离子 MS²',lcb:'长链碱基',acyl:'酰基碎片',head:'头基碎片',ms:'母离子',eff:'有效母离子'};
const options = ['2:0','8:0','10:0','12:0','14:0','14:1','15:0','16:0','16:1','17:0','18:0','18:1','18:2','18:3','20:0','20:1','20:3','20:4','20:5','22:0','22:4','22:5','22:6','24:0','24:1'];
const presets = [['PC','16:0','18:1','去甲基化'],['PS','16:0','18:1','双路径'],['PE','18:1',null,'溶血磷脂'],['PI','18:0','20:4','二次脱羧'],['PE','P-18:0','20:4','缩醛磷脂'],['PC','O-16:0','18:1','烷基醚'],['PC','16:0','18:2(9Z,12Z)','EAD 双键阶梯']];
const spClasses=rules.sphingolipids.classes;
const spExamples=[['Cer','d18:1','16:0','酰胺键'],['SM','d18:1','16:0','磷酸胆碱'],['SPH','t18:0',null,'三羟基'],['Cer','d18:0','h16:0','α-羟基'],['SPH','d18:2',null,'鞘二烯醇'],['Cer','t18:1','24:0','EAD 三羟基'],['HexCer','d18:1(4E)','16:0','EAD 糖基保留']];
const bases=['m18:0','m18:1','d16:0','d16:1','d17:1','d18:0','d18:1','d18:2','d20:0','d20:1','t18:0','t18:1','t20:0'];
let selected='', bond='acyl';
const pickPre=$('precursor');
const pHints={Li:'锂加合',Cl:'氯加合','-CH3':'去甲基化'};
let sp=false, savedGP=null, savedSP=null;
let head='PC', lyso=false, tab='acyl', data=null, rows={}, picked=null, routeOpen=false, toastTimer;
const first=$('first'),second=$('second'),ordered=$('ordered');
const mzmlLink=$('mzmlLink');
mzmlLink.onclick=event=>{
  if(location.protocol==='file:'){
    event.preventDefault();
    toast('请解压项目后双击 Start-LipidMS.cmd，再从本地网页打开 mzML 分析');
  }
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
  if (btn.classList.contains('pick')) {
    const inp=$(btn.dataset.for);
    menu.classList.toggle('above',innerHeight-btn.getBoundingClientRect().bottom<235 && btn.getBoundingClientRect().top>238);
    all('button',menu).forEach(b=>b.classList.toggle('current',b.textContent===inp.value.trim()));
    const current=menu.querySelector('.current');
    menu.scrollTop=current?Math.max(0,current.offsetTop-65):0;
  }
}
$('export').onclick=e=>toggleMenu(e.currentTarget);
all('.pick').forEach(btn=>{
  const menu=$(btn.getAttribute('aria-controls')), input=$(btn.dataset.for);
  menu.innerHTML=options.map(v=>'<button>'+v+'</button>').join('');
  menu.onclick=e=>{
    if (e.target.tagName!=='BUTTON') return;
    input.value=e.target.textContent;closeMenus();refresh();input.focus();input.select();
  };
  btn.onclick=()=>toggleMenu(btn);
});
document.addEventListener('click',e=>{
  if (!e.target.closest('.pick,.menu,#export')) closeMenus();
});
document.addEventListener('keydown',e=>{
  if (e.key==='Escape') {closeMenus();hideTip();if (!$('overlay').hidden) closeGuide()}
  if (!$('overlay').hidden && e.key==='Tab') {e.preventDefault();$('close').focus()}
});
function closeGuide() {$('overlay').hidden=true;document.body.style.overflow='';$('guide').focus()}
$('guide').onclick=()=>{$('overlay').hidden=false;document.body.style.overflow='hidden';$('close').focus()};
$('close').onclick=closeGuide;
$('overlay').onclick=e=>{if(e.target===$('overlay'))closeGuide()};
$('atoms').innerHTML=Object.entries(rules.masses).map(([k,v])=>'<span>'+k+' &nbsp;'+v+' Da</span>').join('');
function setFamily(next,initial=false) {
  if(!initial && next===sp)return;
  const state={head,lyso,tab,bond,selected,a:first.value,b:second.value,ordered:ordered.checked};
  if(!initial) {if(sp)savedSP=state;else savedGP=state}
  sp=next;
  document.body.classList.toggle('sp',sp);
  $('familySP').setAttribute('aria-pressed',String(sp));$('familyGP').setAttribute('aria-pressed',String(!sp));
  $('bondSetting').hidden=sp;$('gpSetting').hidden=sp;ordered.parentNode.hidden=sp;$('swap').hidden=sp;$('spHelp').hidden=!sp;
  $('headTitle').textContent=sp?'鞘脂类别':'头基类型';$('chainTitle').textContent=sp?'链组成':'脂肪酰基链';
  $('chainFormat').textContent=sp?'长链碱基 / N-酰基':'碳数 : 双键数';
  first.placeholder=sp?'如 d18:1':'如 16:0';second.placeholder=sp?'如 16:0':'如 18:1';
  names.acyl=sp?'N-酰基':'酰基碎片';$('acylTab').firstChild.nodeValue=names.acyl+' ';
  $('heads').innerHTML='';$('examples').innerHTML='';
  for(const [id,h] of Object.entries(sp?spClasses:rules.heads)){
    const btn=document.createElement('button');btn.dataset.head=id;btn.title=h.name;btn.textContent=id;
    btn.onclick=()=>{head=id;if(/Cer$/.test(id)&&id!=='Cer')tab='ead';routeOpen=false;selected="";refresh()};$('heads').appendChild(btn);
  }
  (sp?spExamples:presets).forEach(([id,a,b,text],i)=>{
    const btn=document.createElement('button');btn.className='example';
    btn.innerHTML='<strong>'+(b||sp?id:'L'+id)+' '+a+(b?(sp||/^[OP]-/.test(a)?'/':'_')+b:'')+'</strong><span>'+text+'</span>'+icon('arrow');
    btn.onclick=()=>usePreset(i);$('examples').appendChild(btn);
  });
  for(const [id,items] of [['optionsA',sp?bases:options],['optionsB',sp?[...options.slice(3),'h16:0','h18:0','h24:0']:options]]){
    $(id).innerHTML=items.map(v=>'<button>'+v+'</button>').join('');
  }
  const old=sp?savedSP:savedGP;
  if(!old){usePreset(0);return}
  head=old.head;selected=old.selected;bond=old.bond;lyso=old.lyso;tab=old.tab;first.value=old.a;second.value=old.b;ordered.checked=old.ordered;routeOpen=false;refresh();
}
function usePreset(i) {
  const [id,a,b,label]=(sp?spExamples:presets)[i];head=id;first.value=a;second.value=b||(sp?'16:0':'18:1');lyso=!sp&&!b;
  ordered.checked=false;tab=label.startsWith('EAD')?'ead':'product';routeOpen=false;bond='acyl';selected='';refresh();
}
$('familyGP').onclick=()=>setFamily(false);$('familySP').onclick=()=>setFamily(true);
$('gp').onclick=()=>{lyso=false;refresh()};
$('lyso').onclick=()=>{lyso=true;refresh()};
$('swap').onclick=()=>{[first.value,second.value]=[second.value,first.value];refresh()};
$('reset').onclick=()=>usePreset(0);
ordered.onchange=refresh;
all('[data-bond]').forEach(btn=>btn.onclick=()=>{
  bond=btn.dataset.bond;first.value=first.value.trim().replace(/^[PO]-/i,'');
  selected='';if(tab!=='ead')tab='product';refresh();
});
pickPre.onchange=()=>{selected=pickPre.value;refresh();pickPre.focus()};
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
  if(!sp)$('chainTitle').textContent=isEther?'链组成':'脂肪酰基链';
  if(isEther){ordered.checked=!single;ordered.parentNode.hidden=true}
  else if(!sp)ordered.parentNode.hidden=false;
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
        const value=chainWithPositions(!sp&&!i?prefix+input.value.trim():input.value,type);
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
  const ps=Object.entries(data.precursors).sort((a,b)=>b[1].z-a[1].z);
  pickPre.innerHTML=[1,-1].map(z=>'<optgroup label="'+(z===1?'ESI+ 正离子':'ESI− 负离子')+'">'+ps.filter(([,p])=>p.z===z).map(([key,p])=>
     '<option value="'+key+'">'+p.label+'  ·  '+p.mz+'</option>').join('')+'</optgroup>').join('');
  pickPre.value=selected;
  if(location.protocol!=='file:'){
    const lipidClass=data.name.split(' ')[0];
    const chainA=(sp?'':rules.ms2.bonds[bond])+first.value.trim();
    const chainB=second.disabled?'':(sp||data.ordered?'/':'_')+second.value.trim();
    mzmlLink.href='/mzml?target='+encodeURIComponent(lipidClass+' '+chainA+chainB);
  }
  $('lipid').textContent=data.name;$('formula').innerHTML=sub(data.formula);$('mass').textContent=data.neutral_mass;
  $('mass').title=data.exact_neutral_mass+' Da';$('classLabel').textContent=family;
  rows=makeRows(data);
  rows.product=data.ms2_by_precursor[selected];
  rows.ms.sort((a,b)=>b.z-a.z);
  for(const r of rows.ms)if(!r.hint)r.hint=pHints[r.id]||'理论参考';
  $('pathCSV').hidden=tab!=='product'||rows.product.length===0;
  Object.keys(rows).forEach(k=>$(k+'Tab').querySelector('span').textContent=rows[k].length);
  if(tab==='ead')updateEad();
  renderTable();drawGraph();
}
function makeRows(d) {
  const groups={acyl:[],ms:[],head:[],lcb:[]};
  if(d.family==='SP'){
    const base={...d.lcb_fragments[0],label:'[LCB+H]+'};
    groups.lcb=d.lcb_fragments.map(r=>({...r,chain:d.lcb.label,position:'LCB',route:r.loss_mass?base:null}));
    groups.acyl=d.acyl_fragments.map(r=>({...r,chain:d.n_acyl.label,position:'N-酰基',route:r.loss_mass?d.routes[0]:null,
      path:r.series||'',name:(r.series?r.series+' · ':'')+r.name}));
    const sm=d.head==='SM',sph=d.head==='SPH';
    const hints={H:'质子化',Na:'钠加合',K:'钾加合',NH4:'铵加合','-H':sm||sph?'通常较弱':'去质子化',
      HCOO:sph?'通常较弱':'甲酸根加合',CH3COO:sph?'通常较弱':'乙酸根加合'};
    groups.ms=Object.entries(d.precursors).map(([id,r])=>({...r,id,name:r.label,hint:hints[id]}));
    for(const r of d.source_ions){
      const delta=engine.mass(r.formula,1)-engine.mass(d.formula);
      groups.ms.splice(4,0,{...r,source:true,hint:r.name,offset:engine.fixed(delta),exact_offset:engine.fixed(delta,8)});
    }
    groups.head=d.head_fragments.slice().sort((a,b)=>b.z-a.z);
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
  const pc=d.head==='PC';
  const hints={H:['PE','PC'].includes(d.head)?'常见质子化峰':'质子化离子',Na:'钠加合',K:'钾加合',
    NH4:['PG','PI','PA'].includes(d.head)?'含铵流动相常见':'铵加合','-H':pc?'通常较弱':'常用母离子',
    HCOO:pc?'甲酸体系常用':'甲酸根加合',CH3COO:pc?'乙酸体系常用':'乙酸根加合'};
  groups.ms=Object.entries(d.precursors).map(([id,p])=>({...p,id,name:p.label,hint:hints[id]}));
  groups.head=d.head_fragments.slice().sort((a,b)=>b.z-a.z);
  return groups;
}
function routeBlock() {
  const r=data.routes[0];
  const note={demethylated:'先去甲基化',direct:'直接丢失',serine:'先脱丝氨酸残基'}[r.id];
  let content='';
  if(r.via.length) {
    for(const v of r.via) {
      const p=data.precursors[v.precursor];
      content+='<p>'+ionText(p.label)+' 丢失'+v.name+' '+sub(v.formula)+'（'+v.loss_mass+' Da）<br><code>'+p.exact_mz+' − '+v.exact_loss_mass+' = '+r.exact_mz+'</code></p>';
    }
  } else content='<p>由中性分子去质子形成 '+formula(r.formula,-1)+'，再分别减去'+(sp?'脂肪酰胺':'各链的脂肪酸')+'或烯酮质量。<br><code>'+data.exact_neutral_mass+' − '+data.precursors['-H'].exact_offset.slice(1)+' = '+r.exact_mz+'</code></p>';
  if(r.id==='serine')content+='<p>主路径的中间体等同于对应的 '+(data.lyso?'LPA':'PA')+' 去质子化离子。次路径直接从 '+ionText(data.routes[1].label)+' 丢失脂肪酸或烯酮。</p>';
  if(r.id==='demethylated')content+='<p>以上加合物均为去甲基化产物 '+formula(r.formula,-1)+' 的来源。后续只从该离子扣除'+(sp?'脂肪酰胺':'脂肪酸')+'或烯酮。</p>';
  const routeTag=(rt,i)=>'<span class="routeIon"><span>'+(data.routes.length>1?(i?'次路径 ':'主路径 '):'')+ionText(rt.label)+'</span><strong>'+rt.mz+'</strong></span>';
  return '<div class="route"><button id="routeToggle" class="routeTop" aria-controls="routeBody" aria-expanded="'+routeOpen+'">'+icon('route')+'<b>有效母离子 <i>m/z</i></b>'+data.routes.map(routeTag).join('')+
    (data.routes.length===1?'<span class="caption">'+note+'</span>':'')+icon('down')+'</button><div class="routeBody" id="routeBody" '+(routeOpen?'':'hidden')+'>'+content+'</div></div>';
}
function derivation(r) {
  const ion=formula(r.formula,r.z);
  if(tab==='product'){
    const origin=ionText(r.start_label);
    if(r.loss_mass)return origin+' 丢失 '+sub(r.loss_formula)+'（'+r.loss_mass+' Da），得到 '+ion+'。<br><code>'+r.exact_start_mz+' − '+r.exact_loss_mass+' = '+r.exact_mz+'</code>';
    return (r.position?r.position+' · '+r.chain+'　':'')+ion+'　<code>'+engine.fixed(engine.mass(r.formula),8)+(r.z===1?' − ':' + ')+rules.masses.e+' = '+r.exact_mz+'</code>';
  }
  if(tab==='ms'&&!r.source)return '中性质量加上经电子校正的离子质量偏移量。<br><code>'+data.exact_neutral_mass+(r.offset.startsWith('-')?' − ':' + ')+r.exact_offset.replace('-','')+' = '+r.exact_mz+'</code>';
  if(r.loss_mass) {
    const from=r.route||data.precursors[r.precursor];
    const label=from?ionText(from.label):'[RCOO]⁻';
    return label+' 丢失 '+sub(r.loss_formula)+'（'+r.loss_mass+' Da），得到 '+ion+'。<br><code>'+(from?from.exact_mz:r.from)+' − '+r.exact_loss_mass+' = '+r.exact_mz+'</code>'+(r.weak?'　溶血磷脂的烯酮丢失可能较弱，仅供理论参考。':'');
  }
  const atom=engine.fixed(engine.mass(r.formula),8);
  const hint=tab==='lcb'?'长链碱基质子化得到 ':sp&&tab==='acyl'?'由 N-酰基组成计算 ':r.kind==='rcoo'?'游离脂肪酸 '+sub(data.acyl_fragments[r.acylIndex??r.idx].fa_formula)+' 去质子形成 ':r.precursor?'来自 '+ionText(data.precursors[r.precursor].label)+' 的 ':'固定头基碎片 ';
  return hint+ion+'。<br><code>'+atom+(r.z===1?' − ':' + ')+rules.masses.e+' = '+r.exact_mz+'</code>';
}
function renderTable() {
  $('eadControls').hidden=tab!=='ead';
  $('eadCSV').hidden=$('eadJSON').hidden=true;
  if(tab==='ead'){
    $('precursorControl').hidden=true;
    $('pathCSV').hidden=true;
    $('tablePanel').classList.add('product');
    all('.tabs button').forEach(b=>{b.setAttribute('aria-selected',String(b.dataset.tab===tab));b.tabIndex=b.dataset.tab===tab?0:-1});
    $('tablePanel').setAttribute('aria-labelledby','eadTab');
    $('copy').disabled=!rows.ead?.length;
    renderEadTable();return;
  }
  const seq=rows[tab],byIon=tab==='product';
  $('tablePanel').classList.toggle('product',byIon);
  $('precursorControl').hidden=!byIon;
  $('pathCSV').hidden=!byIon||seq.length===0;
  $('copy').disabled=!seq.length;
  if(byIon){
    const p=data.precursors[selected],mid=seq.find(r=>r.kind==='intermediate');
    $('routeHint').innerHTML=selected==='-CH3'?'直接从去甲基化离子计算':mid?
      '先生成 <span class="formula">'+ionText(mid.name.includes('去甲基')?'[M-CH3]-':mid.name.includes('脱氨')?'[M+H]+':mid.name.includes('丝氨酸')?'[M-H-C3H5NO2]-':'[M-H]-')+' <b>'+mid.mz+'</b></span>':
      rules.ms2.metals.includes(selected)?'碱金属加合路径':p.z>0?'非金属加合路径':'负离子路径';
  }
  all('.tabs button').forEach(b=>{b.setAttribute('aria-selected',String(b.dataset.tab===tab));b.tabIndex=b.dataset.tab===tab?0:-1});
  $('tablePanel').setAttribute('aria-labelledby',tab+'Tab');
  const titles={product:['归属','碎片 / 路径','产物离子式','本步丢失 / Da','产物 m/z'],lcb:['模式','长链碱基碎片','产物离子式','中性丢失 / Da','产物 m/z'],acyl:['酰基链','碎片归属','产物离子式','中性丢失 / Da','产物 m/z'],
    ms:['模式','加合离子','离子式','质量偏移 / Da','母离子 m/z'],
    head:['模式','碎片归属','产物离子式','中性丢失 / Da','产物 m/z']}[tab];
  if(!seq.length){
    $('tablePanel').innerHTML='<p class="emptyData">本模型尚未为该加合物配置特征碎片。可切换到 [M+H]⁺ 查看非金属加合路径。</p>';return;
  }
  let html=tab==='acyl'?routeBlock():'';
  if(tab==='lcb'){
    const b=data.lcb;
    html='<div class="route"><div class="routeTop">'+icon('flask')+'<b>'+b.label+'</b><span>'+sub(b.formula)+'</span><strong>'+b.neutral_mass+' Da</strong><span>游离碱基 · '+b.hydroxyls+' 个羟基</span></div></div>';
  }
  if(tab==='ms'&&sp){titles[1]='离子形式';titles[4]='离子 m/z'}
  if(tab==='acyl'&&sp)titles[0]='N-酰基';
  html+='<div class="tableWrap"><table aria-label="'+names[tab]+'"><thead><tr>'+titles.map((t,i)=>'<th scope="col" class="'+(i>2?'num':'')+'">'+t+'</th>').join('')+'</tr></thead><tbody>';
  seq.forEach((r,i)=>{
    const group=byIon?(r.chain?'<span class="tag '+(r.position==='sn-2'||r.position==='链 B'?'b':'')+'">'+r.chain+'</span>':'<span class="mode '+(r.z===1?'pos':'')+'">'+(r.kind==='intermediate'?'中间体':r.kind.includes('head')?'头基':r.kind==='choline'?'胆碱':'母离子')+'</span>'):tab==='acyl'?(data.ordered?'<span class="chainId">'+r.position+'</span>':'')+'<span class="tag '+(r.idx?'b':'')+'">'+r.chain+'</span>':
      '<span class="mode '+(r.z===1?'pos':'')+'">ESI'+(r.z===1?'+':'−')+'</span>';
    const kind=byIon?r.name+(r.loss_mass&&r.start_label!==data.precursors[selected].label?'<span class="note">起点 '+ionText(r.start_label)+' · '+r.start_mz+'</span>':r.position?'<span class="note">'+r.position+'</span>':''):tab==='ms'?ionText(r.label)+'<span class="note">'+r.hint+'</span>':r.name+
      (r.kind==='rcoo'?'<span class="note">[RCOO]⁻</span>':'')+(r.path&&!r.series?'<span class="note">'+r.path+'</span>':'')+
      (r.weak?'<span class="weak">弱信号 / 理论参考</span>':'')+
      (r.precursor&&!r.route?'<span class="note">'+ionText(data.precursors[r.precursor].label)+'</span>':'');
    const val=tab==='ms'?(r.offset[0]==='-'?'−'+r.offset.slice(1):'+'+r.offset):r.loss_mass;
    const divider=i>0&&(r.z!==seq[i-1].z||r.idx!==seq[i-1].idx);
    html+='<tr class="dataRow'+(divider?' divider':'')+(picked===r.mz?' selected':'')+'" data-mz="'+r.mz+'" data-index="'+i+'"><td>'+group+'</td><td class="kind">'+kind+
      '</td><td class="ionFormula form">'+formula(r.formula,r.z)+'</td><td class="num numeric loss" data-mobile="'+(val?(tab==='ms'?'偏移 ':'丢失 '):'')+'">'+(val||minus)+'</td>'+
      '<td class="mz"><button aria-label="查看 '+r.mz+' 的计算过程" aria-expanded="false" aria-controls="detail'+i+'">'+r.mz+icon('down')+'</button></td></tr>'+
      '<tr class="calc" id="detail'+i+'" hidden><td colspan="5">'+derivation(r)+'</td></tr>';
  });
  html+='</tbody></table></div>';
  let notes=[];
  if(byIon){
    if(selected==='-CH3')notes.push('已选择 [M−CH₃]⁻，后续中性丢失不再扣减甲基。');
    if(rules.ms2.metals.includes(selected)&&rules.ms2.headgroups[head])notes.push('头基金属盐按头基少一个氢、加一个 '+selected+' 计算。协同丢失保留产物的正电荷。');
    if(data.ether)notes.push('sn-1 为醚链，不生成羧酸根、酰基正离子、脂肪酸或烯酮丢失。');
    if(sp&&head==='SM'&&selected==='Na')notes.push('磷酸胆碱与甲醛联合丢失的质量包含 CH₂O 的 30.0106 Da。');
    if(seq.some(r=>r.kind==='choline_fa'))notes.push('胆碱断裂与脂肪酸组合丢失为理论候选，需结合实测谱图确认。');
    if(head!=='PA'&&seq.some(r=>r.kind==='vinyl_ether'))notes.push('头基醇和烯基链醇按净增量各加一分子水计算，该组合为理论候选。');
    if(sp&&head==='SM'&&data.lcb.hydroxyls===1)notes.push('假定碱基 C₁ 有可连接头基的羟基，不适用于 1-脱氧碱基。');
  }else if(sp){
    if(tab==='ms')notes.push(data.ionization_note);
    if(tab==='acyl'){
      notes.push(head==='SM'?'先去甲基化，再计算 N-酰基丢失。S、T、U 为高碰撞能量下的候选离子。':'从去质子化母离子计算烯酮和脂肪酰胺丢失，同时列出再脱水的产物。');
      if(new Set(seq.map(r=>r.exact_mz)).size<seq.length)notes.push('部分产物的 m/z 相同。表格保留各项归属，图中重合峰共用一个位置。');
      if(data.n_acyl.hydroxy)notes.push('N-酰基含一个额外的氧，相关离子按保留 α-羟基计算。');
    }
    if(tab==='lcb'){
      if(head==='SM')notes.push('SM 的长链碱基碎片可能较弱，通常需要较高碰撞能量。');
      if(data.lcb.hydroxyls===1)notes.push('单羟基碱基仅列出元素组成允许的单脱水峰。');
      else notes.push('脱两分子水的产物 m/z 为 '+data.lcb_fragments[2].mz+'。脱水并丢失甲醛的通道假设碱基具有 C₁ 羟甲基。');
    }
    if(tab==='head')notes.push('SM 与 PC 共有磷酸胆碱离子 184.0733。此模型不列入 PC 的 224.0682、226.0839、224.0693 和 242.0799 甘油骨架碎片。');
    if(head==='SM'&&data.lcb.hydroxyls===1)notes.push('m 仅指定羟基数。此处假设 C₁ 有可连接头基的羟基，结果不适用于 1-脱氧碱基。');
  }else if(tab==='acyl'){
    if(data.lyso){
      const a=data.acyl_fragments[0], overlap=rows.head.find(h=>h.z===-1&&h.exact_mz===a.losses[0].exact_nl_fa_mz);
      notes.push((data.head==='PS'?'主路径中，':'')+'失去游离脂肪酸后不再含酰基'+(overlap?'，产物与'+overlap.name+'离子峰重合（m/z '+a.nl_fa_mz+'）。':'。'));
    }
    if(data.sn_note)notes.push(data.sn_note);
    if(data.acyl_fragments.some(a=>a.co2_loss_mz))notes.push('碳数 ≥ 20 且双键数 ≥ 4，已列出羧酸根再丢失 CO₂（'+data.co2_mass+' Da）的理论峰。');
  } else if(tab==='ms'){
    notes.push(head==='PC'?'负离子模式下优先参考甲酸根或乙酸根加合物。去甲基化后再计算酰基中性丢失。':'负离子模式下通常参考 [M−H]⁻。加合离子是否检出取决于流动相和离子源条件。');
  } else notes.push('标有母离子和中性丢失质量的行显示丢失后的产物 m/z。固定头基离子不随酰基链变化。');
  if(notes.length)html+='<div class="notes">'+notes.map(n=>'<p>'+n+'</p>').join('')+'</div>';
  $('tablePanel').innerHTML=html;
  if($('routeToggle'))$('routeToggle').onclick=()=>{
    routeOpen=!routeOpen;$('routeToggle').setAttribute('aria-expanded',String(routeOpen));$('routeBody').hidden=!routeOpen;
  };
  all('.dataRow').forEach(tr=>{
    tr.onclick=()=>{
      if(window.getSelection().toString()&&tr.contains(window.getSelection().anchorNode))return;
      const b=tr.querySelector('button'),detail=tr.nextElementSibling;
      const open=detail.hidden;detail.hidden=!open;b.setAttribute('aria-expanded',String(open));
      tr.classList.toggle('expanded',open);picked=open?tr.dataset.mz:null;markPicked();
    };
    tr.onmouseenter=()=>markPeak(tr.dataset.mz);tr.onmouseleave=()=>markPeak(picked);
  });
}
function markPeak(mz) {
  all('.peak').forEach(g=>g.classList.toggle('hot',g.dataset.mz===mz));
}
function markPicked(){
  all('.dataRow').forEach(tr=>tr.classList.toggle('selected',tr.dataset.mz===picked));markPeak(picked);
}
all('.tabs button').forEach((b,i,buttons)=>{
  b.onclick=()=>{tab=b.dataset.tab;picked=null;if(tab==='ead')updateEad();renderTable();drawGraph();markPicked()};
  b.onkeydown=e=>{
    if(!['ArrowLeft','ArrowRight','Home','End'].includes(e.key))return;
    e.preventDefault();const visible=buttons.filter(btn=>!btn.hidden),n=visible.length;
    const next=visible[e.key==='Home'?0:e.key==='End'?n-1:(visible.indexOf(b)+(e.key==='ArrowLeft'?n-1:1))%n];
    next.click();next.focus();
  }
});
function hideTip() {$('graphTip').hidden=true}
function getPeaks() {
  const map=new Map();
  function append(type,mz,label){
    if(!map.has(mz))map.set(mz,{type,mz,items:[]});
    map.get(mz).items.push({type,label});
  }
  if(tab==='ead'){
    for(const r of rows.ead||[])append(eadObserved?.matches[r.id]?'eff':r.source_chain?'acyl':'head',r.mz,r.name+(r.source_chain?' · '+r.source_chain:''));
    return [...map.values()].sort((a,b)=>Number(a.mz)-Number(b.mz));
  }
  if(tab==='product'){
    for(const r of rows.product)append(r.kind==='intermediate'?'eff':r.chain?'acyl':'head',r.mz,(r.chain?r.chain+' · ':'')+r.name);
    return [...map.values()].sort((a,b)=>Number(a.mz)-Number(b.mz));
  }
  if(sp&&tab!=='acyl'){
    for(const r of rows[tab])append(r.z===1?'acyl':'head',r.mz, (r.z===1?'ESI+ · ':'ESI− · ')+(tab==='ms'?ionText(r.label):r.name));
    return [...map.values()].sort((a,b)=>Number(a.mz)-Number(b.mz));
  }
  data.routes.forEach(r=>append('eff',r.mz,'有效母离子 '+ionText(r.label)));
  rows.acyl.forEach(r=>append('acyl',r.mz,r.position+' · '+r.chain+' '+r.name+(r.path?' · '+r.path:'')));
  if(!sp)rows.head.filter(r=>r.z===-1).forEach(r=>append('head',r.mz,r.name));
  return [...map.values()].sort((a,b)=>Number(a.mz)-Number(b.mz));
}
function drawGraph() {
  if(!data)return;
  hideTip();
  const host=$('graph'),w=host.clientWidth,h=host.clientHeight;
  if(!w)return;
  const mode=tab==='ead'?'EAD':tab==='product'?(data.precursors[selected].z===1?'ESI+':'ESI−'):!sp||tab==='acyl'?'ESI−':tab==='lcb'?'ESI+':'ESI±';
  $('graphTitle').textContent=mode+' 理论峰位'+(tab==='ead'&&eadResult?' · '+eadResult.precursor.label:tab==='product'?' · '+data.precursors[selected].label:sp?' · '+names[tab]:'');
  const legend=tab==='ead'?[['acyl','链 / 骨架'],['head','头基'],['eff','已匹配']].filter(([k])=>getPeaks().some(p=>p.type===k)):tab==='product'?[['acyl','链碎片'],['head','头基 / 丢失'],['eff','中间体']].filter(([k])=>getPeaks().some(p=>p.type===k)):sp?(tab==='acyl'?[['acyl','N-酰基碎片'],['eff','有效母离子']]:tab==='lcb'?[['acyl','长链碱基']]:[['acyl','ESI+'],['head','ESI−']]):[['acyl','酰基碎片'],['head','头基碎片'],['eff','有效母离子']];
  $('legend').innerHTML=legend.map(([c,s])=>'<span class="'+c+'">'+s+'</span>').join('');
  host.setAttribute('aria-label',mode+' 理论峰位，线高不代表丰度');
  const peaks=getPeaks();
  if(!peaks.length){host.innerHTML='<p class="noPeaks">暂无该路径的理论峰位</p>';return}
  const max=Number(peaks[peaks.length-1].mz);
  // Sphingolipid tabs show one ion family, often tightly grouped in m/z.
  const min=Number(peaks[0].mz), span=max-min;
  const zoom=(sp||tab==='product'||tab==='ead')&&span>=1&&max<1e6;
  const target=(zoom?span*1.1:max)/(w>680?8:w>420?6:4), power=Math.pow(10,Math.floor(Math.log10(target)));
  const step=[1,1.5,2,2.5,5,10].map(v=>v*power).find(v=>v>=target);
  const low=zoom?Math.max(0,Math.floor((min-span*.05)/step)*step):0;
  const end=Math.ceil((zoom?max+span*.05:max*1.025)/step)*step, start=zoom?17:11,right=w-32,base=h-24;
  const x=v=>start+(right-start)*(v-low)/(end-low);
  let svg='<svg width="'+w+'" height="'+h+'" aria-label="'+mode+' 理论质荷比分布"><line x1="'+start+'" x2="'+right+'" y1="'+base+'" y2="'+base+'" stroke="#8aacb5" opacity=".65"/>';
  for(let i=0;i<=Math.round((end-low)/step);i++){
    const value=low+i*step, xx=x(value),tick=value>=1000000?value.toExponential(0).replace('+',''):String(value);
    svg+='<line x1="'+xx+'" y1="11" x2="'+xx+'" y2="'+base+'" stroke="#bbdadf" stroke-opacity=".13" stroke-dasharray="3 5"/><text class="tick" text-anchor="middle" x="'+xx+'" y="'+(h-5)+'">'+tick+'</text>';
    if(value<end)for(let j=1;j<5;j++) {
      let q=x(value+j*step/5);
      svg+='<path d="M'+q+' '+base+'v-4" stroke="#acc7ce" stroke-opacity=".45"/>';
    }
  }
  svg+='<text class="tick" text-anchor="end" x="'+w+'" y="'+(base-3)+'">m/z</text>';
  // Labels occupy independent lanes. All stems terminate at the same height.
  const placed=[[],[],[]], top=base-36;
  for (const p of peaks.slice().sort((a,b)=>['eff','acyl','head'].indexOf(a.type)-['eff','acyl','head'].indexOf(b.type))) {
    const xx=x(+p.mz), len=p.mz.length*(w<500?6.5:7.15)+7;
    if(len>w/2)continue;
    for(const shift of [0,-.43,.43,-.8,.8]) {
      const cx=Math.min(w-len/2,Math.max(len/2,xx+len*shift));
      const lane=placed.findIndex(list=>list.every(([a,b])=>a>cx+len/2||b<cx-len/2));
      if(lane<0)continue;
      p.label={x:cx,y:top-10-lane*(w<500?16:19)};
      placed[lane].push([cx-len/2,cx+len/2]);break;
    }
  }
  // Draw leaders behind every text label, including labels of adjoining peaks.
  for (const p of peaks) {
    const xx=x(+p.mz),l=p.label;
    if(l&&(Math.abs(l.x-xx)>1||top-l.y>14)) {
      svg+='<path class="'+p.type+'" d="M'+xx+' '+(top-4)+' L'+l.x+' '+(l.y+4)+'" stroke="var(--mark)" stroke-opacity=".48" stroke-width="1" fill="none" pointer-events="none"/>';
    }
  }
  peaks.forEach((p,i)=>{
    const xx=x(+p.mz),l=p.label;
    const title=p.items.map(v=>v.label.replace(/<[^>]*>/g,'')).join('，');
    svg+='<g class="peak '+p.type+(p.mz===picked?' hot':'')+'" role="button" tabindex="0" aria-label="'+p.mz+' '+title+'" data-index="'+i+'" data-mz="'+p.mz+'">'+
      '<path class="stick" d="M'+xx+' '+base+' V'+top+'" stroke-width="2.3"/><circle cx="'+xx+'" cy="'+top+'" r="3"/>';
    if(l){
      svg+='<text text-anchor="middle" x="'+l.x+'" y="'+l.y+'">'+p.mz+'</text>';
    }
    svg+='<rect x="'+(xx-6)+'" y="'+(top-5)+'" width="12" height="'+(base-top+6)+'" fill="transparent"/></g>';
  });
  host.innerHTML=svg+'</svg>';
  all('.peak',host).forEach((g,i)=>{
    const p=peaks[i],show=()=>{
      const tip=$('graphTip');
      const close=peaks.filter(q=>q!==p&&Math.abs(x(+p.mz)-x(+q.mz))<3.5);
      tip.innerHTML=[p,...close].map(q=>'<b>m/z '+q.mz+'</b>'+q.items.map(v=>'<p>'+v.label+'</p>').join('')).join('<hr>');
      tip.hidden=false; const width=tip.offsetWidth;
      const left=host.offsetLeft+x(+p.mz);
      tip.style.left=Math.max(8,Math.min(host.parentNode.clientWidth-width-8,left+(left+width+22<host.parentNode.clientWidth?14:-width-14)))+'px';
    };
    g.onmouseenter=show;g.onmouseleave=hideTip;g.onfocus=show;g.onblur=hideTip;
    g.onclick=()=>{
      if(picked===p.mz){picked=null;markPicked();hideTip();return}
      picked=p.mz;if(!sp&&tab!=='product'&&tab!=='ead')tab=p.type==='head'?'head':'acyl';routeOpen=p.type==='eff';
      renderTable();markPicked();show();
    };
    g.onkeydown=e=>{if(e.key==='Enter'||e.key===' '){e.preventDefault();g.onclick()}};
  });
}
if(typeof ResizeObserver==='function')new ResizeObserver(drawGraph).observe($('graph'));
else window.addEventListener('resize',drawGraph);
function exportMatrix(only) {
  const result=[['脂质','中性分子式','中性质量 (Da)','类别','电离模式',sp?'碱基或酰基':'酰基链','位次/编号','归属','路径','起始离子','起始 m/z','中性丢失式','丢失质量 (Da)','离子式','电荷','m/z','未舍入 m/z','备注']];
  const add=(type,r,source,desc,note='')=>result.push([data.name,data.formula,data.neutral_mass,r.source?'源内脱水':names[type],r.z===1?'ESI+':'ESI-',r.chain||'',r.position||'',r.source?r.label:r.name||r.label,desc||'',
    source?source.label:'',source?source.mz:'',r.loss_formula||'',r.loss_mass||'',r.formula,r.z,r.mz,r.exact_mz,note]);
  for(const key of ['ms','eff','lcb','acyl','head']){
    if(only&&key!==only)continue;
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
  if(only==='ead'){
    return [['脂质','母离子','层','假设','链','断键左碳','离子式','电荷','奇电子','丢失式','丢失质量','理论 m/z','精确 m/z','实测 m/z','实测强度','误差 ppm'],
      ...(rows.ead||[]).map(r=>{
        const m=eadObserved?.matches[r.id];
        return [data.name,eadResult.precursor.label,r.layer,r.hypothesis||'',r.source_chain||'',r.bond||'',r.formula,r.z,r.radical,
          r.loss_formula||'',r.loss_mass||'',r.mz,r.exact_mz,m?.mz??'',m?.intensity??'',m?.error_ppm??''];
      })];
  }
  if(!only||only==='product'){
    for(const [id,products] of Object.entries(data.ms2_by_precursor)){
      if(only&&id!==selected)continue;
      for(const r of products)add('product',r,{label:r.start_label,mz:r.start_mz},data.precursors[id].label,r.kind);
    }
  }
  return result;
}
function download(ext,only=null) {
  if(!data)return;
  const isCSV=ext==='csv';
  const content=isCSV?'\uFEFF'+exportMatrix(only).map(r=>r.map(x=>'"'+String(x).replace(/"/g,'""')+'"').join(',')).join('\r\n'):
    JSON.stringify(only==='ead'?{...eadResult,observed:eadObserved}:data,null,2);
  const blob=new Blob([content],{type:isCSV?'text/csv;charset=utf-8':'application/json;charset=utf-8'});
  const a=document.createElement('a');a.href=URL.createObjectURL(blob);
  a.download=data.name.replace(/[ :/]/g,'-')+(only==='ead'?'-EAD-'+eadResult.adduct:only?'-'+selected:'')+'-LipidMS.'+ext;
  document.body.appendChild(a);a.click();a.remove();setTimeout(()=>URL.revokeObjectURL(a.href),10000);
  closeMenus();
}
$('eadCSV').onclick=()=>download('csv','ead');$('eadJSON').onclick=()=>download('json','ead');
$('pathCSV').onclick=()=>download('csv','product');
$('json').onclick=()=>download('json');$('csv').onclick=()=>download('csv');
$('copy').onclick=async()=>{
  const text=exportMatrix(tab).map(r=>r.join('\t')).join('\r\n');
  let ok=false;
  try{await navigator.clipboard.writeText(text);ok=true}catch(e){
    const tmp=document.createElement('textarea');tmp.value=text;tmp.style.cssText='position:fixed;left:0;top:0;opacity:0';document.body.appendChild(tmp);tmp.select();
    try{ok=document.execCommand('copy')}catch(ignored){}tmp.remove();$('copy').focus();
  }
  toast(ok?'已复制'+names[tab]+'表格':'浏览器未允许复制，请使用导出结果');
};
const eadLayers={headgroup:'头基',regio:'区域异构',lcb:'LCB / 酰基骨架',ladder:'碳链阶梯',triplet:'烯丙位伴峰'};
const eadClasses={E:'trans (E)',Z:'cis (Z)',indeterminate:'Z/E 混合或峰强不足',missing:'缺少独立匹配峰',energy_outside_range:'能量超出判别范围'};
function chainWithPositions(value, type) {
  if(!String(value).includes('(')) return value;
  return eadEngine.parseChain(value,type).label;
}
function updateEad() {
  if(!data)return;
  const raw=sp?first.value.trim():(rules.ms2.bonds[bond]+first.value.trim());
  const single=sp?head==='SPH':lyso;
  $('eadSnWrap').hidden=sp||!single||bond!=='acyl';
  const sn=$('eadSnWrap').hidden||!$('eadSn').value?null:Number($('eadSn').value);
  eadNotice='';
  try{
    eadResult=eadEngine.generate(head,single?[raw]:[raw,second.value],{adduct:$('eadAdduct').value,ordered:ordered.checked,sn_position:sn});
    const menu=$('eadHyp'),previous=menu.value;
    const ids=eadResult.hypotheses.map(h=>h.id);
    $('eadHypWrap').hidden=ids.length<2;
    menu.replaceChildren(new Option('全部假设',''),...eadResult.hypotheses.map(h=>new Option(
      h.chains.map(c=>'sn-'+c.sn_position+' '+c.label).join(' / '),h.id)));
    if(ids.includes(previous))menu.value=previous;
    eadObserved=null;
    if(eadPeaks){
      try{
        const energy=$('eadEnergy').value.trim();
        eadObserved=eadEngine.matchSpectrum(eadResult,eadPeaks,{tolerance:Number($('eadTolerance').value),
          unit:$('eadUnit').value,energy:energy?Number(energy):null,min_intensity:Number($('eadMin').value)});
        $('eadImportStatus').textContent=eadPeaks.length+' 个实测峰 · '+Object.keys(eadObserved.matches).length+' 条理论离子记录匹配';
      }catch(err){$('eadImportStatus').textContent=err.message;}
    }
    const layer=$('eadLayer').value,hyp=menu.value;
    rows.ead=eadResult.fragments.filter(f=>(!hyp||!f.hypothesis||hyp===f.hypothesis)&&(!layer||layer===f.layer||
      (layer==='diagnostic'&&['headgroup','regio','lcb'].includes(f.layer))||
      (layer==='triplet'&&f.role==='allylic_diagnostic_pair')));
    const comments=[...eadResult.notices];
    const numbered=eadResult.hypotheses[0].chains.filter(c=>c.db_positions?.length);
    if(numbered.length){
      const sites=numbered.map(c=>c.label+' · '+c.db_positions.map((k,i)=>'Δ'+k+(c.db_geometries[i]||'')+' (n-'+c.db_omega[i]+')').join(' / '));
      comments.unshift(sites.join('，')+'。');
    }
    if(eadResult.forbidden.length){
      const bonds=[...new Set(eadResult.forbidden.filter(f=>!hyp||f.hypothesis===hyp).map(f=>f.source_chain+' Δ'+f.bond))];
      if(bonds.length)comments.push('跳过 C=C 键 '+bonds.join('、')+'。');
    }
    if(eadResult.reference_mz.length)comments.push('附件 t18:1 低质量端参考 m/z '+eadResult.reference_mz.join(' / ')+'，组成待确认。');
    eadNotice=comments.join(' ');
  }catch(err){eadResult=null;eadObserved=null;rows.ead=[];eadNotice=err.message}
}
function renderEadTable() {
  const panel=$('tablePanel'),seq=rows.ead;
  $('eadNotice').textContent=eadNotice;
  $('eadCSV').hidden=$('eadJSON').hidden=!eadResult;
  const stat=$('eadGeometry');
  stat.textContent='';
  if(eadObserved){
    const geometry=eadObserved.geometry.filter(x=>!$('eadHyp').value||x.hypothesis===$('eadHyp').value);
    if(!geometry.length)stat.textContent='当前结构缺少可匹配的甲基侧烯丙位峰对。';
    else stat.innerHTML='<div class="ead-geometry">'+geometry.map(g=>'<div><strong>'+g.source_chain+' · Δ'+g.db_positions.join('/')+
      ' · n-'+g.omega+'</strong><span>D̄ '+(g.D===null?'—':g.D.toFixed(4))+' · '+eadClasses[g.classification]+'</span><small>'+
      'I(失氢) '+(g.h_loss?.intensity??'—')+' · I(自由基) '+(g.radical?.intensity??'—')+'</small></div>').join('')+'</div>';
  }
  if(!seq.length){panel.innerHTML='<p class="emptyData">当前条件下没有可显示的 EAD 碎片。</p>';return}
  const head='<thead><tr><th>归属</th><th>碎片 / 键位</th><th>离子式</th><th>中性丢失 / Da</th><th>产物 m/z</th></tr></thead>';
  const body=seq.map(f=>{
    const p=eadResult.precursor,observed=eadObserved?.matches[f.id];
    const source=f.source_chain?'<span class="note">'+f.hypothesis+' · '+f.source_chain+(f.chain?' · '+f.chain:'')+(f.bond?' · n-'+f.omega:'')+'</span>':'';
    const radical=f.radical?'·':'';
    const peak=observed?'<span class="ead-match">'+observed.mz.toFixed(4)+' 实测</span>':'';
    const detail=f.loss_formula?
      ionText(p.label)+' − '+sub(f.loss_formula)+'　<code>'+p.exact_mz+' − '+f.exact_loss_mass+' = '+f.exact_mz+'</code>':
      '<code>'+engine.fixed(engine.mass(f.formula),8)+' − '+rules.masses.e+' = '+f.exact_mz+'</code>';
    const obs=observed?'　实测误差 '+observed.error_ppm.toFixed(2)+' ppm，强度 '+observed.intensity:'';
    return '<tr class="dataRow '+(picked===f.mz?'selected':'')+'" data-mz="'+f.mz+'"><td><span class="mode">'+eadLayers[f.layer]+
      '</span></td><td class="kind">'+f.name+source+'</td><td class="ionFormula form">['+sub(f.formula)+']<sup>'+radical+
      '+</sup></td><td class="num numeric loss" data-mobile="丢失 ">'+(f.loss_mass??minus)+
      '</td><td class="mz"><button aria-label="展开 '+f.mz+' 计算过程" aria-expanded="false">'+f.mz+icon('down')+'</button>'+peak+
      '</td></tr><tr class="calc" hidden><td colspan="5">'+detail+'　'+(f.radical?'奇电子':'偶电子')+obs+'</td></tr>';
  }).join('');
  panel.innerHTML='<div class="tableWrap"><table aria-label="EAD 碎片">'+head+'<tbody>'+body+'</tbody></table></div>';
  all('.dataRow',panel).forEach(tr=>{
    const toggle=tr.querySelector('button');
    tr.onclick=()=>{
      const detail=tr.nextElementSibling;
      detail.hidden=!detail.hidden;toggle.setAttribute('aria-expanded',String(!detail.hidden));
      picked=detail.hidden?null:tr.dataset.mz;markPicked();
    };
    tr.onmouseenter=()=>markPeak(tr.dataset.mz);tr.onmouseleave=()=>markPeak(picked);
  });
}
function redrawEad() {picked=null;updateEad();renderTable();drawGraph()}
for(const id of ['eadAdduct','eadSn','eadLayer','eadHyp','eadTolerance','eadUnit','eadEnergy','eadMin'])
  $(id).onchange=redrawEad;
$('eadMatch').onclick=()=>{
  try{
    eadPeaks=eadEngine.parseSpectrum($('eadSpectrum').value);redrawEad();
  }catch(err){eadPeaks=null;redrawEad();$('eadImportStatus').textContent=err.message}
};
$('eadClear').onclick=()=>{
  $('eadSpectrum').value='';$('eadFile').value='';eadPeaks=null;
  $('eadImportStatus').textContent='';redrawEad();
};
$('eadFile').onchange=async event=>{
  const file=event.target.files[0];
  if(!file)return;
  try{
    const value=await file.text();
    if(event.target.files[0]!==file)return;
    $('eadSpectrum').value=value;$('eadMatch').click();
  }catch(err){$('eadImportStatus').textContent=err.message}
};

setFamily(false,true);
})();
