'use strict';
function createEadEngine(rules, core) {
  const {parse, fmt, mass, fixed} = core;
  const cfg = rules.ead;
  const electrons = {C:6,H:1,N:7,O:8,P:15,S:16,Na:11,K:19,Li:3,Cl:17};

  function parseChain(value, type) {
    const input = String(value).trim();
    const pattern = type === 'NAcyl' ? /^(h)?(\d+:\d+)((?:\([^()]*\))*)$/i :
      /^([mdt]|[OP]-)?(\d+:\d+)((?:\([^()]*\))*)$/i;
    const match = pattern.exec(input);
    if (!match) throw Error('链格式无效，例如 18:2(9Z,12Z)、d18:1(4E) 或 24:0(2OH)');
    const prefix = (match[1] || '').toLowerCase(), counts = core.chain(match[2]);
    const groups = Array.from(match[3].matchAll(/\(([^()]*)\)/g), m => m[1]);
    const hydroxyl = groups.filter(g => /^2OH$/i.test(g.trim()));
    const coord = groups.filter(g => !/^2OH$/i.test(g.trim()));
    const alpha = type === 'NAcyl' && (prefix === 'h' || hydroxyl.length > 0);
    if (coord.length > 1 || hydroxyl.length > 1 || (prefix === 'h' && hydroxyl.length) || (hydroxyl.length && !alpha)) throw Error('位置或 2OH 标记重复或不适用');
    let normalized = counts.label, known = null, geometry = [];
    const positions = prefix === 'p-' ? [1] : [];
    if (type === 'LCB') {
      if (!['m','d','t'].includes(prefix)) throw Error('长链碱基需要 m、d 或 t 前缀');
      normalized = core.lcb(prefix + normalized).label;
    } else if (type === 'NAcyl') {
      normalized = core.nAcyl((alpha ? 'h' : '') + normalized).label;
    } else {
      if (prefix && !['o-','p-'].includes(prefix)) throw Error('GP 链前缀仅支持 O- 和 P-');
      normalized = prefix.toUpperCase() + normalized;
    }
    if (coord.length) {
      const values = coord[0].split(/[,，]/).map(part => {
        const m = /^(?:(n|ω|w|Δ)\s*-?\s*)?(\d+)\s*([EZ])?$/i.exec(part.trim());
        if (!m) throw Error('请用 Δ9Z 或 n-9Z 输入双键，例如 18:2(9Z,12Z)');
        const distance = Number(m[2]);
        const delta = /^(n|ω|w)$/i.test(m[1] || '') ? counts.C - distance : distance;
        const min = type === 'LCB' || prefix === 'o-' ? 1 : prefix === 'p-' ? 3 : 2;
        if (delta < min || delta >= counts.C) throw Error('双键位置超出该链的可用范围');
        if (delta===counts.C-1 && m[3]) throw Error('末端双键没有 E/Z 标记');
        return [delta, (m[3] || '').toUpperCase() || null];
      }).sort((a,b) => a[0]-b[0]);
      if (values.length !== counts.D || new Set(values.map(x=>x[0])).size !== values.length) throw Error('双键位点数量应与 D 一致且不得重复');
      if (values.some((x,i)=>i && x[0] === values[i-1][0]+1)) throw Error('当前规则适用于独立或共轭双键，相邻累积双键不适用');
      known = values.map(x=>x[0]);
      geometry = values.map(x=>x[1]);
    } else if (!counts.D) known = [];
    if (known) positions.push(...known);
    if (counts.C > 256) throw Error('EAD 逐键计算支持每条链最多 256 个碳');
    if (type==='LCB' && prefix==='t' && counts.C<4) throw Error('t 型碱基至少需要 4 个碳');
    const hydroxyls = type==='LCB' ? ({m:null,d:[1,3],t:[1,3,4]}[prefix]) : alpha ? [2] : [];
    return {label:normalized, C:counts.C, D:counts.D, db_positions:known,
      db_omega:known?.map(k=>counts.C-k) ?? null, db_geometries:geometry, positions,
      linkage:prefix==='p-'?'alkenyl_P':prefix==='o-'?'alkyl_O':type==='LCB'?'lcb':type==='NAcyl'?'amide':'acyl',
      hydroxyl_type:type==='LCB'?prefix:null, hydroxyl_positions:hydroxyls, is_alpha_oh:alpha, sn_position:null};
  }

  function generate(head, chains, options={}) {
    const sp = /^(SPH|Cer|SM|HexCer|LacCer)$/i.test(head);
    const adduct = {'[M+H]+':'H','[M+Na]+':'Na'}[options.adduct] || options.adduct || 'H';
    if (!['H','Na'].includes(adduct)) throw Error('EAD 支持 [M+H]+ 和 [M+Na]+');
    const ordered = options.ordered ?? false, sn = options.sn_position ?? null;
    if (!Array.isArray(chains) || ![1,2].includes(chains.length)) throw Error('请输入一条或两条链');
    if (sn !== null && (sp || chains.length !== 1 || ![1,2].includes(sn))) throw Error('仅单链 GP 支持指定 sn 位点');
    const parsed = chains.map((s,i)=>parseChain(s,sp?(i?'NAcyl':'LCB'):'GP'));
    const d = core.assemble(head,parsed.map(c=>c.label),ordered);
    const p = d.precursors[adduct], parent = parse(p.formula), fragments=[], forbidden=[], triplets=[], notices=[];
    const hasEther = !sp && parsed[0].linkage!=='acyl';
    if (hasEther && sn===2) throw Error('当前模型中醚链位于 sn-1');
    const hypotheses = sp ? [{id:'SP',chains:parsed}] :
      parsed.length===1 ? (hasEther?[1]:sn?[sn]:[1,2]).map(i=>({id:'sn'+i,chains:[{...parsed[0],sn_position:i}]})) :
      (ordered||hasEther||JSON.stringify(parsed[0])===JSON.stringify(parsed[1])?[parsed]:[parsed,[parsed[1],parsed[0]]])
        .map((cs,i)=>({id:'GP'+(i+1),chains:cs.map((c,j)=>({...c,sn_position:j+1}))}));
    if(hypotheses.length>1)notices.push('位点未知，分别列出两种 sn 假设。');
    const ion = (name,v,layer,meta={},loss=null)=>{
      if (!Object.values(v).some(Boolean) || Object.entries(v).some(([k,n])=>n<0||n>(parent[k]||0)))return null;
      const m=mass(v,1);
      const radical=(Object.entries(v).reduce((n,[k,a])=>n+(electrons[k]||0)*a, -1)%2)!==0;
      const row={id:'f'+(fragments.length+1),name,layer,formula:fmt(v),z:1,electron_delta:-1,radical,
        mz:fixed(m),exact_mz:fixed(m,8),loss_formula:loss?fmt(loss):null,
        loss_mass:loss?fixed(mass(loss)):null,exact_loss_mass:loss?fixed(mass(loss),8):null,...meta};
      fragments.push(row);
      return row;
    };
    function sub(a,b) {
      const out={...a};
      for(const [k,n] of Object.entries(b))out[k]=(out[k]||0)-n;
      return out;
    }
    function sum(a,b) {
      const out={...a};
      for(const [k,n] of Object.entries(b))out[k]=(out[k]||0)+n;
      return out;
    }
    const loss=(name,v,layer,meta={})=>Object.values(v).some(n=>n<0)?null:ion(name,sub(parent,v),layer,meta,v);
    const headSlots=cfg.head[d.head]||[];
    for(const [name,formula] of headSlots)ion(name,parse(formula),'headgroup');
    if(adduct==='Na'&&cfg.sodium[d.head]){
      const {ions,losses}=cfg.sodium[d.head];
      for(const [name,formula] of ions)ion(name,parse(formula),'headgroup');
      for(const [name,formula] of losses)loss(name,parse(formula),'headgroup');
    }
    function ladder(c,source,hypothesis) {
      if(c.db_positions===null || c.hydroxyl_positions===null){
        notices.push(c.label+' · '+source+' 缺少双键或羟基位置，未生成碳链阶梯。');
        return;
      }
      if(!c.D && c.linkage!=='alkyl_O' && c.linkage!=='alkenyl_P')return;
      const positions=new Set(c.positions);
      const meta={source_chain:source,hypothesis,chain:c.label};
      for(let k=c.C-1;k>=2;k--){
        if(positions.has(k)){
          forbidden.push({...meta,bond:k,omega:c.C-k,forbidden_peak:true});
          continue;
        }
        const count=c.C-k;
        const db=c.positions.filter(j=>j>k).length;
        const v={C:count,H:2*count+1-2*db,O:c.hydroxyl_positions.filter(j=>j>k).length};
        const neighboring=c.db_positions.filter(j=>Math.abs(j-k)===1);
        const ally=neighboring.length>0;
        const site={...meta,bond:k,omega:count,role:ally?'allylic_diagnostic_pair':'methylene_step',weight:ally?3:1};
        const radical=loss('C'+k+'–C'+(k+1)+' 断裂',v,'ladder',site);
        if(!ally||!radical)continue;
        const hLoss=loss('烯丙位失氢',sum(v,{H:1}),'triplet',site);
        const hGain=loss('烯丙位得氢',sub(v,{H:1}),'triplet',site);
        if(hLoss&&hGain)triplets.push({...meta,bond:k,omega:count,db_positions:neighboring,
          methyl_side:neighboring.some(j=>k===j+1),radical_id:radical.id,h_loss_id:hLoss.id,h_gain_id:hGain.id});
      }
    }
    for(const h of hypotheses){
      if(sp){
        const [b,a]=h.chains, meta={hypothesis:h.id,source_chain:'LCB',chain:b.label};
        if(b.hydroxyl_type!=='m'){
          const base=parse(d.lcb.formula);
          for(const [name,k,keep,hh] of cfg.lcb[b.hydroxyl_type]){
            if(b.C<=k||b.positions.includes(k))continue;
            // Retained carbons with a specified C=C use two fewer H per bond.
            const retained=sub(parse(keep),{H:2*b.positions.filter(j=>j<k).length});
            loss(name,sum(sub(base,retained),parse(hh)),'lcb',meta);
          }
        }else notices.push(b.label+' 的羟基位点未指定，跳过羟基邻位断裂。');
        if(a?.is_alpha_oh && !a.positions.includes(1)){
          const nacyl=parse(d.n_acyl.ketene_formula);
          loss('N-酰基 α-羟基邻位断裂',sub(nacyl,parse('CHO')),'lcb',{hypothesis:h.id,source_chain:'NAcyl',chain:a.label});
        }
        ladder(b,'LCB',h.id);
        if(a)ladder(a,'NAcyl',h.id);
      }else{
        const first=h.chains.find(c=>c.sn_position===1);
        if(first){
          const v=first.linkage==='acyl'?core.chain(first.label).fa:parse(d.ether.alcohol);
          const meta={hypothesis:h.id,source_chain:'sn1',chain:first.label};
          if(h.chains.length===1 && first.linkage==='acyl')loss('sn-1 酯链丢失',v,'regio',meta);
          else loss('甘油 C1–C2 断裂',sum(v,parse('CH')),'regio',meta);
          if(adduct==='Na' && h.chains.length===2){
            loss(first.linkage==='acyl'?'甘油 C1–O 断裂':'C1–O 断裂 · 链醇丢失',v,'regio',meta);
            if(first.linkage==='acyl')loss('O–(C=O) 断裂',sub(v,parse('H2O')),'regio',meta);
          }
          if(first.linkage==='alkenyl_P' && first.C>2 && first.db_positions!==null && !first.positions.includes(2)){
            loss('烯基醚远端断裂 · 保留乙烯氧基',sub(v,parse('C2H2O')),'regio',{...meta,weight:3});
          }
        }else loss('游离 C1 羟甲基丢失',parse('CH3O'),'regio',{hypothesis:h.id,source_chain:'sn1'});
        for(const c of h.chains)ladder(c,'sn'+c.sn_position,h.id);
      }
    }
    const ref=sp?cfg.reference[parsed[0].label]||[]:[];
    return {name:d.name,formula:d.formula,adduct,precursor:{...p,electron_delta:-1},hypotheses,
      fragments,forbidden,triplets,reference_mz:ref,notices:[...new Set(notices)]};
  }
  function parseSpectrum(text) {
    const peaks=[];
    for(const [i,line] of String(text).replace(/^\uFEFF/,'').split(/\r?\n/).entries()){
      if(!line.trim()||/^\s*#/.test(line)||/^\s*["']?m[\s/]?z["']?\s*[,;\t ]/i.test(line))continue;
      const columns=line.trim().split(/[,\t; ]+/).map(s=>s.replace(/^"|"$/g,''));
      const [mz,intensity]=columns.map(Number);
      if(columns.length!==2||!Number.isFinite(mz)||mz<=0||!Number.isFinite(intensity)||intensity<0)throw Error('第 '+(i+1)+' 行需要正 m/z 和非负强度两列');
      peaks.push({mz,intensity});
    }
    if(!peaks.length)throw Error('谱图中没有峰列表');
    return peaks;
  }
  function matchSpectrum(result,peaks,{tolerance=10,unit='ppm',energy=null,min_intensity=0}={}) {
    if(!['ppm','Da'].includes(unit)||!Number.isFinite(tolerance)||tolerance<=0||!Number.isFinite(min_intensity)||min_intensity<0
        ||(energy!==null&&(!Number.isFinite(energy)||energy<=0)))throw Error('匹配容差、能量或强度门槛无效');
    const sorted=[...peaks].sort((a,b)=>a.mz-b.mz),limit=v=>unit==='ppm'?v*tolerance*1e-6:tolerance;
    const matches={};
    for(const f of result.fragments){
      const value=Number(f.exact_mz),delta=limit(value),min=value-delta,max=value+delta;
      let l=0,r=sorted.length,best=null;
      while(l<r){const m=(l+r)>>1;if(sorted[m].mz<min)l=m+1;else r=m}
      for(let i=l;i<sorted.length&&sorted[i].mz<=max;i++){
        const p=sorted[i];
        if(p.intensity<=0||p.intensity<min_intensity)continue;
        if(!best||Math.abs(p.mz-value)<Math.abs(best.mz-value)||(Math.abs(p.mz-value)===Math.abs(best.mz-value)&&p.intensity>best.intensity))best={...p,index:i};
      }
      if(best)matches[f.id]={...best,error_ppm:(best.mz-value)/value*1e6};
    }
    const geometry=result.triplets.filter(t=>t.methyl_side).map(t=>{
      const a=matches[t.h_loss_id],b=matches[t.radical_id];
      let classification='missing',D=null;
      if(a&&b&&a.index!==b.index){
        const m=Math.max(a.intensity,b.intensity);
        D=(a.intensity/m-b.intensity/m)/(a.intensity/m+b.intensity/m);
        classification=energy===null||energy<6||energy>16?'energy_outside_range':D>0.05+1e-14?'E':D< -0.10-1e-14?'Z':'indeterminate';
      }
      return {...t,D,classification,h_loss:a??null,radical:b??null};
    });
    return {tolerance,unit,energy,min_intensity,matches,geometry};
  }
  return {generate,parseChain,parseSpectrum,matchSpectrum};
}
if(typeof module!=='undefined'&&module.exports)module.exports=createEadEngine;