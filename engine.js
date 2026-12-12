'use strict';
// Integer units of 1e-8 Da. Molecular and ionic compositions stay separate
// from their presentation; masses are never subtracted after rounding.
function createLipidEngine(rules) {
  const elements = Object.keys(rules.masses).filter(k => k !== 'e');
  const weights = Object.fromEntries(Object.entries(rules.masses).map(([k, v]) => {
    if (!/^\d+\.\d{8}$/.test(v)) throw Error('原子质量应保留八位小数');
    return [k, BigInt(v.replace('.', ''))];
  }));
  function fixed(units, places = 4) {
    const n = units < 0n ? -units : units, div = 10n ** BigInt(8 - places);
    const s = String((n + div / 2n) / div).padStart(places + 1, '0');
    return (units < 0n ? '-' : '') + s.slice(0, -places) + '.' + s.slice(-places);
  }
  const full = u => fixed(u, 8);
  function parse(s) {
    const out = {}, sign = s.startsWith('-') ? -1 : 1;
    let raw = sign === 1 ? s : s.slice(1), used = '';
    for (const [whole, el, n] of raw.matchAll(/([A-Z][a-z]?)(\d*)/g)) {
      if (!elements.includes(el)) throw Error('未知元素 ' + el);
      out[el] = (out[el] || 0) + sign * Number(n || 1);
      used += whole;
    }
    if (used !== raw) throw Error('无效化学式 ' + s);
    return out;
  }
  const fmt = v => elements.filter(k => v[k]).map(k => k + (v[k] === 1 ? '' : v[k])).join('');
  function add(...items) {
    const out = {};
    for (const i of items) for (const [el, n] of Object.entries(typeof i === 'string' ? parse(i) : i)) {
      out[el] = (out[el] || 0) + n;
    }
    for (const n of Object.values(out)) if (n < 0 || !Number.isSafeInteger(n)) throw Error('元素数量无效或超出安全范围');
    return out;
  }
  const sub = (a,b) => add(a,Object.fromEntries(Object.entries(typeof b === 'string' ? parse(b) : b).map(([k,n])=>[k,-n])));
  const mass = (v,z=0) => Object.entries(typeof v === 'string' ? parse(v) : v)
    .reduce((total,[k,n]) => total + weights[k]*BigInt(n), -BigInt(z)*weights.e);
  function ion(v,z=-1) {
    const u = mass(v,z);
    return {formula:typeof v === 'string' ? v : fmt(v),z, mz:fixed(u), exact_mz:full(u)};
  }
  function chain(input) {
    const m = /^(\d+):(\d+)$/.exec(String(input).trim());
    if (!m) throw Error('请按 C:D 输入，例如 18:1');
    const C = Number(m[1]), D = Number(m[2]);
    if (![C,D].every(Number.isSafeInteger) || !Number.isSafeInteger(4*C+100)) throw Error('输入的数值过大');
    if (C < 2) throw Error('碳数至少为 2');
    if (D > Math.floor(C / 2) - 1) throw Error(C + ' 个碳最多可填 ' + (Math.floor(C/2)-1) + ' 个双键');
    const fa = {C,H:2*C-2*D,O:2};
    return {C,D,label:C+':'+D,fa,ketene:sub(fa,'H2O'),rcoo:sub(fa,'H')};
  }
  const spec = rules.sphingolipids;
  const cached = {};
  for (const [key,h] of Object.entries({...rules.heads,...spec.classes})) {
    cached[key] = h.diagnostics.map(d=>({name:d.name, ...ion(d.formula,d.z),
      precursor:d.precursor || null, loss_formula:null, loss_mass:null}));
  }
  function adducts(neutral,h) {
    const precursors = {};
    for (const [k,a] of Object.entries(rules.adducts)) {
      if(a.choline&&h.route!=='demethylated')continue;
      const v = add(neutral,a.delta), delta = mass(v,a.z)-mass(neutral);
      precursors[k] = {label:a.label,...ion(v,a.z),offset:fixed(delta),exact_offset:full(delta)};
    }
    return precursors;
  }
  function effective(neutral,h,precursors) {
    if(!h.route) return [];
    const deprot = precursors['-H'];
    const routes = [];
    if (h.route === 'demethylated') {
      const v = sub(neutral,rules.route_losses.demethylated);
      const via = ['HCOO','CH3COO','Cl'].map((p,i)=>{
        const loss = sub(precursors[p].formula,v);
        return {precursor:p, name:['甲酸甲酯','乙酸甲酯','氯甲烷'][i], formula:fmt(loss),
          loss_mass:fixed(mass(loss)), exact_loss_mass:full(mass(loss))};
      });
      routes.push({id:h.route,label:'[M-CH3]-',...ion(v),via});
    } else {
      if (h.route === 'serine') {
        const s = rules.route_losses.serine;
        routes.push({id:'serine',label:'[M-H-C3H5NO2]-',...ion(sub(deprot.formula,s)),
          via:[{precursor:'-H',name:'丝氨酸残基',formula:s,loss_mass:fixed(mass(s)),exact_loss_mass:full(mass(s))}]});
      }
      routes.push({id:'direct',label:deprot.label,...ion(deprot.formula),via:[]});
    }
    return routes;
  }
  function headProducts(head,h,precursors){
    const head_fragments = cached[head].map(d=>({...d}));
    for (const l of h.losses) {
      const p = precursors[l.precursor];
      head_fragments.push({name:l.name,...ion(sub(p.formula,l.formula),p.z),
        precursor:l.precursor,loss_formula:l.formula,loss_mass:fixed(mass(l.formula)),exact_loss_mass:full(mass(l.formula))});
    }
    return head_fragments;
  }
  function lcb(input) {
    const m = /^([mdt])(\d+:\d+)$/i.exec(String(input).trim());
    if(!m) throw Error('长链碱基应写为 m、d 或 t 加 C:D，例如 d18:1');
    const {C,D,label} = chain(m[2]), prefix = m[1].toLowerCase();
    if(C<3) throw Error('长链碱基至少需要 3 个碳');
    const k = spec.prefixes[prefix];
    return {label:prefix+label,k,v:{C,H:2*C+3-2*D,N:1,O:k}};
  }
  function nAcyl(input) {
    const m = /^(h)?(\d+:\d+)(\(2OH\))?$/i.exec(String(input).trim());
    if(!m || (m[1]&&m[3])) throw Error('请输入 16:0、h16:0 或 16:0(2OH)');
    const c=chain(m[2]), hydroxy=!!(m[1]||m[3]);
    const ketene=add(c.ketene,hydroxy?'O':'');
    return {label:(hydroxy?'h':'')+c.label,hydroxy,ketene,amide:add(ketene,'NH3'),rcoo:add(ketene,'HO')};
  }
  function product(name,v,z,loss=null,precursor=null) {
    return {name,...ion(v,z),precursor,
      loss_formula:loss?fmt(loss):null,loss_mass:loss?fixed(mass(loss)):null,
      exact_loss_mass:loss?full(mass(loss)):null};
  }
  function sphingolipid(head,inputs,ordered){
    if(ordered)throw Error('鞘脂不使用 sn 位次');
    if(inputs.length!==(head==='SPH'?1:2))throw Error('SPH 仅需长链碱基，Cer 和 SM 还需要一条 N-酰基');
    const b=lcb(inputs[0]),a=inputs.length===2?nAcyl(inputs[1]):null;
    const h=spec.classes[head],neutral=add(b.v,a?a.ketene:'',h.delta);
    const precursors=adducts(neutral,h),routes=effective(neutral,h,precursors);
    const base=add(b.v,'H'),lcb_fragments=[],acyl_fragments=[],source_ions=[];
    for(const [name,s] of spec.lcb){
      const loss=s?parse(s):null;
      if(loss&&loss.O>b.k)continue;
      lcb_fragments.push(product(name,loss?sub(base,loss):base,1,loss,loss?'LCB+H':null));
    }
    if(head!=='SM'){
      source_ions.push({...product('源内脱水',sub(precursors.H.formula,'H2O'),1,parse('H2O'),'H'),label:'[M+H-H2O]+'});
    }
    if(a){
      const amidate=sub(a.amide,'H');
      for(const [series,name,delta] of spec.series)
        acyl_fragments.push({...product(name,add(amidate,delta),-1),series});
      if(a.hydroxy&&head==='Cer')
        acyl_fragments.push({...product('α-羟基脂肪酸羧酸根',a.rcoo,-1),weak:true});
      for(const [name,key,water] of spec.losses){
        if(water&&head!=='Cer')continue;
        const loss=add(a[key],water?'H2O':'');
        acyl_fragments.push(product(name,sub(routes[0].formula,loss),-1,loss,routes[0].id));
      }
    }
    return {family:'SP',head,name:head+' '+b.label+(a?'/'+a.label:''),formula:fmt(neutral),
      neutral_mass:fixed(mass(neutral)),exact_neutral_mass:full(mass(neutral)),
      lcb:{label:b.label,hydroxyls:b.k,formula:fmt(b.v),neutral_mass:fixed(mass(b.v)),exact_neutral_mass:full(mass(b.v))},
      n_acyl:a?{label:a.label,hydroxy:a.hydroxy,ketene_formula:fmt(a.ketene),amide_formula:fmt(a.amide),
        ketene_mass:fixed(mass(a.ketene)),amide_mass:fixed(mass(a.amide))}:null,
      precursors,source_ions,routes,lcb_fragments,acyl_fragments,head_fragments:headProducts(head,h,precursors),
      ionization_note:h.note};
  }
  // An ion row has a selected precursor and, for multi-step losses, a separate start ion.
  function resolveMS2(d,key){
    const cfg=rules.ms2, p=d.precursors[key], z=p.z, head=d.head, sp=d.family==='SP';
    const chol=head==='PC'||head==='SM', hg=cfg.headgroups[head], rows=[];
    const links=sp?[]:d.acyl_fragments.map((a,i)=>({
      chain:a.acyl_label,position:d.ordered?'sn-'+(i+1+(d.ether?1:0)):'链 '+(i?'B':'A'),
      fa:a.fa_formula,ketene:a.ketene_formula,a
    }));
    const n=d.n_acyl?{chain:d.n_acyl.label,position:'N-酰基'}:null;
    const b=sp?{chain:d.lcb.label,position:'LCB'}:null;
    const ether=d.ether?{chain:d.ether.label,position:'sn-1'}:null;
    function emit(name,v,kind,link=null,loss=null,start=p){
      const atoms=typeof v==='string'?parse(v):v;
      // Reject impossible products, including metal losses on a one-chain lipid.
      const parent=parse(p.formula);
      if(!Object.values(atoms).some(Boolean)||Object.entries(atoms).some(([k,x])=>x<0||x>(parent[k]||0)))return;
      rows.push({...product(name,atoms,z,loss,key),kind,chain:link?link.chain:null,
        position:link?link.position:null,start_label:start.label,start_mz:start.mz,exact_start_mz:start.exact_mz});
    }
    function nl(name,items,link=null,start=p,kind='loss'){
      const loss=add(...items), v=parse(start.formula);
      for(const [k,x] of Object.entries(loss))v[k]=(v[k]||0)-x;
      emit(name,v,kind,link,loss,start);
    }
    const metal=cfg.metals.includes(key);
    if(z===1){
      if(metal){
        if(hg){
          emit('金属加合头基',add(hg,key),'metal_head');
          const salt=add(sub(hg,'H'),key);
          nl('丢失头基金属盐',[salt]);
          for(const l of links){
            nl('丢失头基金属盐与脂肪酸',[salt,l.fa],l);
            nl('丢失头基金属盐与烯酮',[salt,l.ketene],l);
          }
          if(chol){
            nl('丢失三甲胺',['C3H9N']);
            nl('丢失磷酸胆碱',[hg]);
          }
          if(head==='SM'&&key==='Na')nl('丢失磷酸胆碱与甲醛',[hg,'CH2O']);
        }
        if(head==='Cer'&&key==='Na')nl('丢失甲醛',['CH2O']);
        for(const f of d.head_fragments)if(f.z===1&&!f.loss_mass&&f.precursor===key)emit(f.name,f.formula,'head');
      } else {
        if(key==='NH4')nl('脱氨生成质子化离子',['NH3'],null,p,'intermediate');
        const h=d.precursors.H;
        for(const f of d.head_fragments){
          if(f.z!==1)continue;
          if(f.loss_mass&&f.precursor==='H')nl(f.name,[f.loss_formula],null,h);
          if(!f.loss_mass&&!f.precursor)emit(f.name,f.formula,'head');
        }
        if(sp){
          if(n){
            const amide=add(d.n_acyl.amide_formula,'H');
            emit('质子化脂肪酰胺',amide,'amide',n);
            emit('质子化乙烯基酰胺',add(amide,'C2H2'),'vinyl_amide',n);
          }
          const base={...d.lcb_fragments[0],label:'[LCB+H]+'};
          for(const f of d.lcb_fragments){
            if(f.loss_mass)nl(f.name,[f.loss_formula],b,base);
            else if(head!=='SPH')emit(f.name,f.formula,'lcb',b);
          }
        }else{
          for(const l of links)emit('酰基正离子 [RCO]⁺',add(l.ketene,'H'),'acylium',l);
        }
      }
      if(ether){
        const start=key==='NH4'?d.precursors.H:p;
        if(d.bond==='ether')emit('醚键断裂 R₁⁺',add(d.ether.delta,'H'),'ether',ether);
        else if(head==='PA')nl('丢失 sn-1 脂肪醇',[d.ether.alcohol],ether,start,'vinyl_ether');
        else nl('丢失头基醇与 sn-1 脂肪醇',[rules.heads[head].delta,'H2O',d.ether.alcohol],ether,start,'vinyl_ether');
      }
      return rows;
    }
    if(head==='SPH')return rows;
    const core=chol&&key!=='-H'?d.precursors['-CH3']:d.precursors['-H'];
    if(core.label!==p.label)nl(chol?'生成去甲基化离子':'生成去质子化离子',[sub(p.formula,core.formula)],null,p,'intermediate');
    for(const f of d.head_fragments){
      if(f.z!==-1)continue;
      if(f.loss_mass)nl(f.name,[f.loss_formula],null,core,'intermediate');
      else emit(f.name,f.formula,'head');
    }
    if(chol){
      for(const formula of cfg.choline_losses){
        nl('胆碱断裂 −'+formula,[formula],null,core,'choline');
        for(const l of links)nl('丢失 '+formula+' 与脂肪酸',[formula,l.fa],l,core,'choline_fa');
        if(n)nl('丢失 '+formula+' 与脂肪酸',[formula,d.n_acyl.ketene_formula,'H2O'],n,core,'choline_fa');
      }
      if(key==='-H')return rows;
    }
    if(sp){
      for(const f of d.acyl_fragments){
        if(f.loss_mass)nl(f.name,[f.loss_formula],n,core);
        else emit((f.series?f.series+' · ':'')+f.name,f.formula,'amide_anion',n);
      }
    }else for(const l of links){
      emit('羧酸根离子',l.a.rcoo_formula,'rcoo',l);
      if(l.a.co2_loss_mz)nl('羧酸根脱 CO₂',['CO2'],l,{...ion(l.a.rcoo_formula),label:'[RCOO]-'});
      for(const r of d.routes){
        const suffix=d.routes.length>1?(r.id==='serine'?'（主路径）':'（次路径）'):'';
        nl('丢失脂肪酸'+suffix,[l.fa],l,r);
        nl('丢失烯酮'+suffix,[l.ketene],l,r);
      }
    }
    return rows;
  }
  function calculate(head,inputs,ordered=false,precursor=null){
    const d=assemble(head,inputs,ordered);
    const keys=Object.keys(d.precursors).filter(k=>precursor==null||precursor===k||precursor===d.precursors[k].label);
    if(!keys.length)throw Error('所选母离子不适用于该脂质');
    d.ms2_by_precursor=Object.fromEntries(keys.map(k=>[k,resolveMS2(d,k)]));
    return d;
  }
  function assemble(head,inputs,ordered=false) {
    if (typeof head !== 'string' || !Array.isArray(inputs) || ![1,2].includes(inputs.length)) throw Error('请选择一条或两条酰基链');
    head = head.trim().toUpperCase();
    const sphHead=Object.keys(spec.classes).find(k=>k.toUpperCase()===head);
    if(sphHead)return sphingolipid(sphHead,inputs,ordered);
    const lyso = inputs.length === 1;
    if (head.startsWith('L')) {
      if (!lyso) throw Error('溶血磷脂只能有一条酰基链');
      head = head.slice(1);
    }
    const h = rules.heads[head];
    if (!h) throw Error('不支持的头基');
    const match=/^([OP])-([0-9]+:[0-9]+)$/i.exec(String(inputs[0]).trim());
    const bond=match?(match[1].toUpperCase()==='P'?'vinyl-ether':'ether'):'acyl';
    const chains = inputs.slice(match?1:0).map(chain), title = (lyso?'L':'') + head;
    let ether=null;
    if(match){
      const c=chain(match[2]),v={C:c.C,H:c.fa.H-(bond==='ether'?0:2)};
      ether={label:rules.ms2.bonds[bond]+c.label,delta:fmt(v),alcohol:fmt(add(v,'H2O'))};
      ordered=!lyso;
    }
    const neutral = add(rules.core,h.delta,ether?ether.delta:'',...chains.map(c=>c.ketene));
    const precursors=adducts(neutral,h),routes=effective(neutral,h,precursors);
    const head_fragments=headProducts(head,h,precursors);
    const acyl_fragments = chains.map(c=>{
      const decarb = c.C >= 20 && c.D >= 4 ? ion(sub(c.rcoo,'CO2')) : null;
      const losses = routes.map(r=>{
        const fa = ion(sub(r.formula,c.fa)), ke = ion(sub(r.formula,c.ketene));
        return {route:r.id,nl_fa_mz:fa.mz,nl_fa_formula:fa.formula, exact_nl_fa_mz:fa.exact_mz,
          nl_ketene_mz:ke.mz,nl_ketene_formula:ke.formula,exact_nl_ketene_mz:ke.exact_mz};
      });
      return {
        acyl_label:c.label, rcoo_mz:fixed(mass(c.rcoo,-1)), exact_rcoo_mz:full(mass(c.rcoo,-1)),rcoo_formula:fmt(c.rcoo),
        fa_mass:fixed(mass(c.fa)),exact_fa_mass:full(mass(c.fa)),fa_formula:fmt(c.fa),
        ketene_mass:fixed(mass(c.ketene)),exact_ketene_mass:full(mass(c.ketene)),ketene_formula:fmt(c.ketene),
        nl_fa_mz:losses[0].nl_fa_mz,nl_ketene_mz:losses[0].nl_ketene_mz,
        co2_loss_mz:decarb ? decarb.mz : null,co2_loss_formula:decarb ? decarb.formula : null,
        exact_co2_loss_mz:decarb ? decarb.exact_mz : null,
        ketene_note:lyso ? '可能为弱信号，仅供理论参考' : null,losses
      };
    });
    let sn_note = null;
    if (ordered && !lyso && !ether) {
      if (chains[0].label === chains[1].label) sn_note = '两条链组成相同，对应碎片重合，无法用这些峰区分 sn 位次。';
      else {
        const hint = {
          PS:'PS 先脱丝氨酸的路径中，sn-1 羧酸根可能更强。',
          PA:'PA 的 sn-2 中性丢失常较强，sn-1 羧酸根也可能更强。',
          PI:'PI 的 sn-2 中性丢失常较强，羧酸根相对强度随碰撞条件变化。'
        };
        sn_note = (hint[head] || '在部分低能 CID 条件下，sn-2 的羧酸根和中性丢失峰常较强。') +
          '丰度受仪器和碰撞能量影响，不能单凭峰强确定位次。';
      }
    }
    return {name:title+' '+[...(ether?[ether.label]:[]),...chains.map(c=>c.label)].join(ordered?'/':'_'),head,lyso,ordered:!!ordered&&!lyso,bond,ether,
      formula:fmt(neutral),neutral_mass:fixed(mass(neutral)),exact_neutral_mass:full(mass(neutral)),
      precursors,routes,acyl_fragments,head_fragments,sn_note,
      co2_mass:fixed(mass('CO2')),exact_co2_mass:full(mass('CO2'))};
  }
  return {calculate,assemble,chain,lcb,nAcyl,fixed,mass,parse,fmt};
}
if (typeof module !== 'undefined' && module.exports) module.exports = createLipidEngine;
