'use strict';

const $=id=>document.getElementById(id);
const states={result:null,feature:null,controller:null,spectrum:null,spectrumController:null,
  spectrumError:null,featurePage:0};
const featurePageSize=200;
const rawInput=/\.(?:mzml(?:\.gz)?|parquet)$/i;
const rawUploadHint='这是原始数据文件。请先双击 Start-Easylipid.cmd，再在“mzML 上传与分析”页面上传。';
const reviewFileHint='请选择 Easylipid 导出的完整分析 JSON。';

async function readJsonFile(file, message){
  if(!/\.json$/i.test(file.name))throw Error(rawInput.test(file.name)?rawUploadHint:message);
  try{return JSON.parse(await file.text())}
  catch(error){
    if(error instanceof SyntaxError)throw Error(message);
    throw error;
  }
}

async function readAnalysisResponse(response){
  const message='本地分析服务返回了非 JSON 响应（HTTP '+response.status+'）。请从 Start-Easylipid.cmd 打开的页面重试。';
  if(!/^application\/json(?:\s*;|$)/i.test(response.headers.get('Content-Type')||''))throw Error(message);
  try{return await response.json()}
  catch(error){
    if(error instanceof SyntaxError)throw Error(message);
    throw error;
  }
}
const offlineReview=document.body.hasAttribute('data-offline-review');
const rtOutlier=f=>f.rt_filter_status==='ecn_manifold_outlier';
const collapsed=f=>f.duplicate_status==='collapsed_secondary_rt';
const distantAdduct=f=>f.adduct_group_status==="distant_isobaric_ambiguity";
const suppressed=f=>collapsed(f)||rtOutlier(f)||distantAdduct(f);
const rawView=()=>$('resultView').value==='raw'||!('identified_lipids' in states.result);
function visibleRows(){
  const {features,identified_lipids}=states.result;
  if(rawView())return features.filter(f=>$('showRtOutliers').checked||!suppressed(f)).map(f=>[f,f]);
  return publishedRows(features,identified_lipids);
}
const visibleFeatures=()=>visibleRows().map(([feature])=>feature);
const rtFields=['predicted_rt_min','rt_residual_min','rt_filter_status','rt_sigma_min'];
const primaryFields=['is_primary_peak','peak_rank','duplicate_status','Primary_Peak_Score','primary_feature_id'];
const modeNames={ms2_triggered:'仅 MS2 触发峰',ms1_all:'全量 MS1 峰'};
const integrationNames={single_emg:'单峰积分',coupled_multi_emg:'耦合多峰 EMG',valley_drop_fallback:'波谷切分回退'};
const rtNames={pass:'通过',ecn_manifold_outlier:'RT 离群',insufficient_anchors:'锚点不足',
  borrowed_support:'借用斜率支持',outside_ecn_calibration:'超出校准范围',not_applicable:'不适用'};

function rtCells(feature){
  const badge=make('span',rtNames[feature.rt_filter_status]||'—',rtNames[feature.rt_filter_status]?'tag':'');
  badge.dataset.status=feature.rt_filter_status||'';
  return [fmt(feature.predicted_rt_min,3),fmt(feature.rt_residual_min,3),badge];
}
const ms2Count=f=>f.ms2_count??f.ms2_scans.length;
const sampleTargets='PC 16:0/18:2(9Z,12Z) @ H,Na\nLPC 16:0 @ H';
const prefill=new URLSearchParams(location.search).get('target');
$('targets').value=prefill||sampleTargets;

function text(node,value){$(node).textContent=value}
function fmt(value,n=4){return Number.isFinite(value)?value.toFixed(n):'—'}
function fmtConcentration(value){
  if(!Number.isFinite(value))return '—';
  return value!==0 && Math.abs(value)<0.0001?value.toExponential(4):fmt(value);
}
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
    const sphingolipid=/^(SPH|Cer|SM|HexCer|LacCer)$/i.test(match[1]);
    return {head:match[1],chains,ordered:!sphingolipid&&match[2].includes('/')&&chains.length===2,
      ...(sn?{sn_position:Number(sn[1])}:{}),...(adducts?{adducts:adducts.trim().split(/[\s,]+/)}:{})};
  });
}

const quantFields=['Calculated_Concentration','Concentration_Unit','Quant_Model_Used',
  'Effective_IS_Response','Isotopic_Correction_Factor','Quant_Flag'];

$('quantSource').onchange=async ()=>{
  const source=$('quantSource').value;
  $('quantPanel').hidden=!source;
  $('quantStandards').value='';
  $('quantFile').value='';
  if(source==='preset'){
    try{
      const response=await fetch('/rplc-standards.csv');
      if(!response.ok)throw Error('无法读取内标模板。');
      const csv=await response.text();
      if($('quantSource').value===source&&!$('quantStandards').value)$('quantStandards').value=csv;
    }catch(error){text('status',error.message);$('status').classList.add('bad')}
  }
};
$('quantFile').onchange=async ()=>{
  const file=$('quantFile').files[0];
  if(!file)return;
  if(file.size>256*1024){text('status','内标清单超过 256 KiB。');$('status').classList.add('bad');return}
  try{
    const contents=await file.text();
    if($('quantFile').files[0]===file)$('quantStandards').value=contents;
  }catch(error){text('status',error.message);$('status').classList.add('bad')}
};

function clearAnalysisResult(){
  states.spectrumController?.abort();
  states.result=null;states.feature=null;states.spectrum=null;
  $('results').hidden=true;$('exports').hidden=true;$('blank').hidden=false;
  text('title','LC–MS 数据提取与定量');
  text('subtitle','按输入目标提取 XIC、MS2 和峰面积');
  renderPathways(null);
}

$('file').addEventListener('change',()=>{
  clearAnalysisResult();
  text('status','');$('status').classList.remove('bad');
});
$('settings').onsubmit=async event=>{
  event.preventDefault();
  const file=$('file').files[0];
  if(!file||states.controller)return;
  clearAnalysisResult();
  const controller=new AbortController();
  states.controller=controller;
  $('status').classList.remove('bad');
  try{
    if(!rawInput.test(file.name))throw Error('请选择 .mzML、.mzML.gz 或 Easylipid .parquet 数据文件。');
    const cfg={targets:parseTargets($('targets').value),sample_id:$('sample').value||file.name,
      min_height:Number($('minimum').value),peak_picking_mode:$('peakPickingMode').value,
      fallback_mode:$('fallback').value||null,polarity:$('polarity').value?Number($('polarity').value):null,include_catalog:$('catalog').checked};
    if($('ms1').value)cfg.ms1_ppm=Number($('ms1').value);
    if($('ms2').value)cfg.ms2_ppm=Number($('ms2').value);
    $('run').disabled=true;$('file').disabled=true;$('cancel').hidden=false;
    text('status','正在读取扫描目录、提取色谱峰和关联 MS2…');
    const token=document.querySelector('meta[name=lipidms-token]').content;
    const headers={'X-LipidMS-Token':token,'X-LipidMS-Filename':encodeURIComponent(file.name)};
    cfg.identification=false;
    cfg.deconvolution_mode=$('deconvolutionMode').value;
    if($('identify').checked){
      const profile=$('fcgFile').files[0];
      const options=profile?await readJsonFile(profile,'请选择有效的 FCG 标定 JSON 文件。'):{};
      if(!options||typeof options!=='object'||Array.isArray(options))throw Error('FCG 标定文件须为 JSON 对象。');
      if($('fcgPpm').value)options.precursor_ppm=Number($('fcgPpm').value);
      if($('fcgEqual').checked)options.assume_equal_response=true;
      cfg.identification=options;
    }
    cfg.large_result_preview=true;
    if($('quantSource').value){
      const standards_text=$('quantStandards').value.trim();
      if(!standards_text)throw Error('请填写内标清单及加样浓度。');
      cfg.quantification={standards_text,type_i:$('quantTypeI').checked,type_ii:$('quantTypeII').checked,
        sum_adducts:$('quantSum').checked};
      cfg.include_quant_audit_csv=true;
    }
    const config=new TextEncoder().encode(JSON.stringify(cfg));
    headers['X-LipidMS-Config-Length']=String(config.byteLength);
    const body=new Blob([config,file]);
    const response=await fetch('/api/mzml',{method:'POST',body,headers,signal:controller.signal});
    const result=await readAnalysisResponse(response);
    if(!response.ok)throw Error(result.error||'分析失败。');
    states.result=result;states.feature=null;
    render(result);text('status','分析完成');
  }catch(error){
    if(error.name==='AbortError')text('status','已关闭等待。后台计算完成前无法提交下一文件。');
    else{text('status',error.message);$('status').classList.add('bad')}
  }finally{
    $('run').disabled=false;$('file').disabled=false;$('cancel').hidden=true;states.controller=null;
  }
};
$('cancel').onclick=()=>states.controller?.abort();
if(offlineReview){
  $('settings').hidden=true;$('offlineReview').hidden=false;
  document.querySelectorAll('header a').forEach(a=>a.hidden=true);
  $('blank').querySelector('h2').textContent='导入完整分析 JSON';
  $('blank').querySelector('p').textContent='可查看提峰、ECN 保留时间检查和定量结果。';
  $('reviewFile').onchange=async event=>{
    const file=event.target.files[0];
    if(!file)return;
    clearAnalysisResult();
    try{
      const result=await readJsonFile(file,reviewFileHint);
      if(!Array.isArray(result?.features)||!Array.isArray(result.xics)||result.download_id)
        throw Error(reviewFileHint);
      states.result=result;render(result);text('reviewStatus','已导入 '+file.name);
    }catch(error){clearAnalysisResult();text('reviewStatus',error.message)}
  };
}

function render(result){
  $('blank').hidden=true;$('results').hidden=false;$('exports').hidden=false;
  renderPathways(result);
  text('title',result.sample_id);
  text('subtitle',[result.metadata.instrument,result.metadata.index_source,
    'MS1 '+result.ms1_ppm+' ppm','MS2 '+result.ms2_ppm+' ppm',modeNames[result.peak_picking_mode]].filter(Boolean).join(' · '));
  const totals=[[result.scan_counts.MS1||0,'MS1 扫描'],[result.scan_counts.MS2||0,'MS2 扫描'],[result.clusters.length,'中性分子簇']];
  $('summary').replaceChildren(...totals.map(([n,label])=>{
    const div=make('div');div.append(make('strong',String(n)),make('small',label));return div;
  }));
  $('warnings').replaceChildren(...result.warnings.map(w=>make('p',w)));
  $('warnings').hidden=!result.warnings.length;
  const quant=result.quantification;
  document.querySelectorAll('[data-quant]').forEach(th=>{th.hidden=!quant});
  document.querySelectorAll('[data-fcg]').forEach(th=>{th.hidden=!('identified_lipids' in result)});
  $('quantReport').hidden=!quant;
  $('quantAuditCsv').hidden=!result.quant_audit_csv;
  if(quant){
    text('quantScope',quant.type_ii_scope==='configured_targets_and_internal_standards'?
      'Type-II 按已配置的目标与内标扣减。未配置的潜在供体按质量和 RT 筛查，估计干扰超过原 M0 面积的 5% 时暂缓定量。':'');
    const excluded=new Set(quant.qc_warnings.map(row=>row.is_name));
    simpleTable('quantQc',['内标','亚类','已知浓度 · µM','检出离子','状态'],quant.standards.map(s=>[
      s.is_name,s.lipid_class,fmtConcentration(s.concentration),[...new Set(s.features.map(f=>f.adduct))].join(', ')||'—',
      excluded.has(s.is_name)?'IS_QC_Warning':s.status]));
    simpleTable('quantCalibration',['校准','加合物','模型','内标 / 独立 RT','RT 范围 · min','双键数范围','QC'],
      quant.calibrations.filter(c=>c.used).map(c=>[
        c.id+' · '+c.lipid_class,c.adducts.join(', '),c.model,c.anchor_count+' / '+c.unique_rt_count,
        fmt(c.rt_min,3)+'–'+fmt(c.rt_max,3),c.db_min+'–'+c.db_max,c.qc_flags.join(' | ')||'—']));
  }
  const hidden=result.features.filter(suppressed);
  $('resultView').value='identified_lipids' in result?'identified':'raw';
  $('resultView').options[0].disabled=!('identified_lipids' in result);
  $('showRtOutliers').disabled=!rawView();
  text('rtOutlierCount',hidden.filter(collapsed).length+' 个次级峰 · '+hidden.filter(rtOutlier).length+' 个离群峰');
  const visible=visibleFeatures();
  const initial=visible.findIndex(f=>f.quantifier);
  states.featurePage=Math.floor(Math.max(0,initial)/featurePageSize);
  renderFeaturePage();
  $('xicPicker').replaceChildren(...result.xics.map((x,i)=>new Option(x.name+' · '+x.adduct+' · '+fmt(x.mz),i)));
  selectFeature(visible.find(f=>f.quantifier)||visible[0]||null);
}
function renderFeaturePage(){
  const result=states.result;
  const quant=result.quantification;
  const fcg='identified_lipids' in result;
  const start=states.featurePage*featurePageSize;
  const visible=visibleRows(),count=visible.length;
  $('featurePager').hidden=count<=featurePageSize;
  $('featurePrev').disabled=start===0;
  $('featureNext').disabled=start+featurePageSize>=count;
  text('featurePageRange',`${start+1}–${Math.min(start+featurePageSize,count)} / ${count}`);
  $('features').replaceChildren(...visible.slice(start,start+featurePageSize).map(([f,row])=>{
    const tr=make('tr');tr.dataset.id=f.id;
    tr.classList.toggle('active',f===states.feature);
    const identity=make('td');
    const button=make('button',(row.lipid_name||f.target_name)+' · '+row.adduct,'targetBtn');
    button.onclick=()=>selectFeature(f);identity.append(button);
    if((row.isf_status||f.isf_status)==='isf_suspected')identity.append(make('small','疑似 ISF','warn'));
    if(row.rt_selection_status==='RT_Ambiguity')identity.append(make('small','主 RT 有歧义','warn'));
    if(row.rt_sync_source==='anchored_by_sibling_adduct')identity.append(make('small','共洗脱锚定','tag'));
    if(distantAdduct(row))identity.append(make('small','远端同质量歧义','warn'));
    if(f.flags?.some(r=>r.flag==='Shared_Analyte_Signal'))identity.append(make('small','重复信号','warn'));
    if(collapsed(f))identity.append(secondaryBadge());
    tr.append(identity);
    if(quant)tr.append(make('td',fmtConcentration(row.lipid_name?row.concentration:row.Calculated_Concentration),'mono'));
    tr.append(make('td',fmt(row.rt_apex,3),'mono'),
      make('td',fmt(row.lipid_name?row.peak_area:row.area,2)+(row.quantifier?' ✓':''),'mono'),make('td',String(ms2Count(f))),...rtCells(row).map(cell));
    if(fcg)tr.append(make('td',row.lipid_name||row.Identified_Lipid||'未定性'),make('td',row.LSI_Confidence_Level?String(row.LSI_Confidence_Level):'—'),
      make('td',deconvolutionLabel(row)));
    if(quant)tr.append(make('td',row.Quant_Model_Used||'—'),
      make('td',fmt(row.Effective_IS_Response,3),'mono'),make('td',fmt(row.Isotopic_Correction_Factor),'mono'),
      make('td',row.Quant_Flag||'—'));
    return tr;
  }));
  if(!count){
    const tr=make('tr'),td=make('td','没有可显示的色谱特征。');td.colSpan=(quant?12:7)+(fcg?3:0);tr.append(td);$('features').append(tr);
  }
}

$('resultView').onchange=$('showRtOutliers').onchange=()=>{
  $('showRtOutliers').disabled=!rawView();
  states.featurePage=0;renderFeaturePage();
  const visible=visibleFeatures();
  selectFeature(visible.includes(states.feature)?states.feature:visible[0]||null);
};
$('featurePrev').onclick=()=>{states.featurePage--;renderFeaturePage()};
$('featureNext').onclick=()=>{states.featurePage++;renderFeaturePage()};

function showModes(spectrum){
  const modes=Object.keys(spectrum?.tracks||{});
  $('mode').replaceChildren(...(modes.length?modes.map(m=>new Option(m==='unknown'?'未知':m,m)):[new Option('无 MS2','')]));
}

async function loadSpectrum(f,result){
  const controller=new AbortController();
  states.spectrumController=controller;
  try{
    const response=await fetch('/api/results/'+result.download_id+'/'+f.id,{signal:controller.signal});
    if(!response.ok)throw Error('无法读取二级谱图，请重新分析或查看完整 JSON。');
    const spectrum=await readAnalysisResponse(response);
    if(states.feature!==f||states.result!==result)return;
    states.spectrum=spectrum;
    showModes(spectrum);
    renderSpectrum();
  }catch(error){
    if(error.name==='AbortError'||states.feature!==f||states.result!==result)return;
    states.spectrumError=error.message;
    renderSpectrum();
  }finally{
    if(states.spectrumController===controller)states.spectrumController=null;
  }
}

function fcgStatus(status){
  return ({
    Ambiguous_FCG_Margin:'谱图候选分差不足',MS1_Only_Unidentified:'仅 MS1，未定性',
    RT_Ambiguity:'主 RT 有歧义',No_MS2:'无二级谱',No_Supported_Candidate:'证据不足',Ambiguous_Class_or_Adduct:'类别或加合物未确定',
    Single_Supported_Candidate:'单一受支持候选',Aggregate_Annotation:'总组成或分子种',
    Unresolved_Mixture:'混合物无法拆分',
    Ambiguous_Species:'总组成有多个候选',Calibrated_Fragment_Response:'实测碎片响应',
    Equal_Fragment_Response_Assumed:'等碎片响应估计',resolved:'已拆分',unresolvable:'无法拆分',top1_only:'最高分对照'
  })[status]||status||'未定性';
}

const deconvolutionReasons={high_collinearity:'响应矩阵共线',low_diagnostic_snr:'诊断离子信噪比不足',
  high_relative_residual:'拟合残差过高',fit_failed:'求解失败',no_high_purity_apex_scan:'峰顶缺少高纯度扫描',
  ambiguous_fcg_margin:'谱图候选分差不足'};

function deconvolutionLabel(row){
  const reason=deconvolutionReasons[row.deconvolution_reason];
  const source={calibrated:'实测响应',default:'理论响应'}[row.response_source];
  return [fcgStatus(row.Deconvolution_Status),source,reason].filter(Boolean).join(' · ');
}

function renderDeconvolutionEvidence(feature){
  const panel=$('deconvolutionEvidence');
  const details=feature?.ead_db_diagnostics;
  const parts=[];
  if(details?.response_source)parts.push(details.response_source==='calibrated'?'实测响应矩阵':'默认理论响应矩阵');
  if(details?.candidate_scope==='closed_calibration_panel')parts.push('限定已标定候选');
  if(details?.diagnostic_scan_id)parts.push('EAD 扫描 '+details.diagnostic_scan_id+' · 纯度 '+fmt(details.diagnostic_scan_purity,2));
  if(Number.isFinite(details?.condition_number))parts.push('条件数 '+fmt(details.condition_number,2));
  if(Number.isFinite(details?.relative_residual))parts.push('相对残差 '+fmt(details.relative_residual,3));
  if(feature?.rt_sync_source)parts.push('共洗脱锚定 RT '+fmt(feature.rt_anchor_min,3)+' min');
  if(distantAdduct(feature||{}))parts.push('远端同质量歧义');
  if(feature?.undetected_sibling_adducts?.length)parts.push('锚点附近未检出 '+feature.undetected_sibling_adducts.join('、'));
  if(details?.reason)parts.push(deconvolutionReasons[details.reason]||details.reason);
  panel.replaceChildren(...parts.map(part=>make('span',part,'tag')));
  panel.hidden=!parts.length;
}

function secondaryBadge(){
  const badge=make('span','Secondary','tag');
  badge.dataset.status='collapsed_secondary_rt';
  return badge;
}

function renderSecondary(feature){
  const panel=$('secondaryPeaks');
  const peers=feature?states.result.features.filter(row=>row!==feature&&
    (row.primary_feature_id===feature.id||(distantAdduct(row)&&
      row.rt_anchor_feature_id===(feature.rt_anchor_feature_id||feature.id))||
      (row.fcg_assignments||[]).some(a=>collapsed(a)&&a.primary_feature_id===feature.id))):[];
  panel.hidden=!peers.length;panel.open=false;
  text('secondarySummary','已折叠 '+peers.length+' 个次级 RT');
  simpleTable('secondaryList',['RT · min','主峰排序分','状态'],peers.map(row=>{
    const button=make('button',fmt(row.rt_apex,3),'targetBtn');
    button.onclick=()=>selectFeature(row);
    return [button,fmt(row.Primary_Peak_Score,3),distantAdduct(row)?make("span","远端同质量歧义","tag"):secondaryBadge()];
  }));
}

function selectFeature(f){
  states.spectrumController?.abort();
  states.feature=f;
  states.spectrum=null;
  states.spectrumError=null;
  document.querySelectorAll('#features tr').forEach(tr=>tr.classList.toggle('active',tr.dataset.id===f?.id));
  if(f){
    const idx=states.result.xics.findIndex(x=>x.target_id===f.target_id&&(x.adduct===f.adduct||x.adduct==='target'));
    $('xicPicker').value=idx;
  }
  showModes(f);
  if(f?.ms2_count && !f.tracks && states.result.download_id)loadSpectrum(f,states.result);
  if(f){
    const i=f.isotope;
    simpleTable('isotope',['同位素','理论丰度比','实测丰度比','核验'],[
      ['M+1',fmt(i.M1.expected_ratio,3),fmt(i.M1.observed_ratio,3),i.M1.status],
      ['M+2',fmt(i.M2.expected_ratio,3),fmt(i.M2.observed_ratio,3),i.M2.status],
      ['M+0.5017','—',i.M0_intensity?fmt(i.half_spacing_intensity/i.M0_intensity,3):'—',i.possible_multicharge?'疑似多电荷':'—']]);
  }else $('isotope').replaceChildren();
  simpleTable('rtFeature',['实测 RT · min','预测 RT · min','ΔRT · min','ECN','主峰排序分','RT 状态'],
    f?[[fmt(f.rt_apex,3),...rtCells(f),fmt(f.Primary_Peak_Score,3),collapsed(f)?secondaryBadge():f.peak_rank===1?'Primary':'—']]:[]);
  renderSecondary(f);
  renderDeconvolutionEvidence(f);
  simpleTable('fcgResults',['鉴定脂质','证据级别','异构体占比','FCG 得分 [0, 1]','同级边际','预测 RT · min','ΔRT · min','ECN','分配状态','浓度 · µM','定量质控'],
    (f?.fcg_assignments||[]).map(a=>[a.Identified_Lipid,a.LSI_Confidence_Level,
      a.Isomer_Fraction==null?'—':fmt(a.Isomer_Fraction*100,1)+'%',
      fmt(a.FCG_Causal_Score,3),fmt(a.FCG_Margin,3),...rtCells(a),deconvolutionLabel(a),fmtConcentration(a.Calculated_Concentration),
      a.Quant_Flag||'—']));

  if(states.result.quantification){
    const q=f?.quant_integration;
    simpleTable('quantFeature',['积分方法','积分窗口 · min','原始 M0 面积','Type-II 扣除','校正 M0 面积','校正总面积','合并后总面积','定量加合物','积分 QC'],q?[[
      integrationNames[q.integration_method]?make('span',integrationNames[q.integration_method],'tag'):q.method,fmt(q.rt_start,3)+'–'+fmt(q.rt_end,3),fmt(q.area_m0,2),fmt(q.type_ii_removed,2),
      fmt(q.corrected_m0_area,2),fmt(q.corrected_total_area,2),fmt(f.quant_area_total,2),
      f.quant_adducts?.join(', ')||'—',q.qc_flags?.join(' | ')||'—']]:[]);
    const donors=[
      ...(q?.type_ii_donors||[]).map(d=>[d,'已扣减']),
      ...(q?.type_ii_potential_donors||[]).map(d=>[d,'潜在供体']),
    ];
    $('quantDonors').hidden=!donors.length;
    if(donors.length)simpleTable('quantDonors',['Type-II 供体','特征 ID','供体 m/z','RT · min','估计串峰面积'],
      donors.map(([d,status])=>[status,d.feature_id||'—',fmt(d.mz),fmt(d.rt_apex,3),fmt(d.estimated_area,2)]));
  }
  renderXic();renderSpectrum();
}

const MS2_FILTER_REASONS={
  low_isolation_purity:'低隔离纯度扫描',
  low_coelution_corr:'与母离子 XIC 相关性低且峰顶偏移',
  below_mode_and_window_topk:'低于该模式强度门槛且未获局部排名保护',
};
function plot(destination,points,{label,type,windows=[],log=false,rejected=[],overlay=[],evidence=[]}){
  const host=$(destination);
  host.replaceChildren();
  if(!points.length){host.append(make('p','无可绘制数据','note'));return}
  const w=Math.min(760,Math.max(280,host.clientWidth)),h=190,left=w<500?55:65,right=w-23,top=16,bottom=evidence.length?94:151;
  const min=evidence.reduce((bound,ion)=>Math.min(bound,ion.mz),
    Math.min(points[0][0],overlay[0]?.[0]??Infinity));
  const max=evidence.reduce((bound,ion)=>Math.max(bound,ion.mz),
    Math.max(points.at(-1)[0],overlay.at(-1)?.[0]??-Infinity));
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
    return el;
  }
  for(const [a,b,apex] of windows){
    part('rect',{x:x(a),y:top,width:Math.max(1,x(b)-x(a)),height:bottom-top,fill:'#dff3ed'});
    part('line',{x1:x(apex),x2:x(apex),y1:top,y2:bottom,stroke:'#149382','stroke-dasharray':'3 3'});
  }
  part('path',{d:'M'+left+' '+top+'V'+bottom+'H'+right,fill:'none',stroke:'#91a7b1'});
  const ticks=w<500?3:5;
  for(let i=0;i<=ticks;i++){
    const v=min+(max-min)*i/ticks,X=x(v);
    part('text',{x:X,y:evidence.length?161:bottom+19,'text-anchor':'middle'},fmt(v,type==='trace'?2:1));
  }
  part('text',{x:right,y:h-3,'text-anchor':'end'},label);
  part('text',{x:left-5,y:top+7,'text-anchor':'end'},upper.toExponential(1));
  if(type==='trace'){
    const path=points.map(([v,i],k)=>(k?'L':'M')+x(v).toFixed(2)+' '+y(i).toFixed(2)).join('');
    part('path',{d:path,fill:'none',stroke:'#08796e','stroke-width':2});
  }else{
    if(overlay.length){
      const mainBase=points.reduce((max,[,i])=>Math.max(max,i),0);
      const overlayBase=overlay.reduce((max,[,i])=>Math.max(max,i),0);
      const path=overlay.map(([m,i])=>'M'+x(m).toFixed(2)+' '+bottom+'V'+y(i*mainBase/overlayBase).toFixed(2)).join('');
      part('path',{d:path,fill:'none',stroke:'#be702d','stroke-opacity':.8,'stroke-width':3.2,'data-kind':'deconvoluted_overlay'});
    }
    if(evidence.length){
      const tested=new Map();
      for(const ion of evidence)if(!tested.has(ion.mz)||ion.cooperative)tested.set(ion.mz,ion);
      const measured=new Map(points);
      for(const ion of tested.values()){
        if(ion.mz<min||ion.mz>max)continue;
        const color=ion.cooperative?'#08796e':'#47679a';
        const stem=part('line',{x1:x(ion.mz),x2:x(ion.mz),y1:bottom,y2:bottom+(ion.cooperative?50:31),
          stroke:color,'stroke-width':2,'data-ion-role':ion.ion_role});
        const title=document.createElementNS(svg.namespaceURI,'title');
        title.textContent=fmt(ion.mz,4)+' · '+ion.name+' · '+ion.ion_role+
          (ion.support_mz.length?' · 共现 '+ion.support_mz.map(v=>fmt(v,4)).join(', '):'');
        stem.append(title);
        if(measured.has(ion.observed_mz)){
          part('line',{x1:x(ion.observed_mz),x2:x(ion.observed_mz),y1:bottom,
            y2:y(measured.get(ion.observed_mz)),stroke:color,'stroke-width':2.5,'data-kind':'fcg_match'});
        }
      }
    }
    const excluded=new Set(rejected.map(p=>p.mz));
    const path=points.filter(([m])=>!excluded.has(m)).map(([m,i])=>
      'M'+x(m).toFixed(2)+' '+bottom+'V'+y(i).toFixed(2)).join('');
    part('path',{d:path,fill:'none',stroke:'#698d9d','stroke-width':1});
    for(const peak of rejected){
      const px=x(peak.mz),py=Math.min(y(peak.intensity),bottom-4);
      const line=part('line',{x1:px,x2:px,y1:bottom,y2:py,stroke:'#778289',
        'stroke-width':1.4,'stroke-dasharray':'3 2','data-filter-reason':peak.filter_reason});
      const hover=part('line',{x1:px,x2:px,y1:bottom,y2:Math.min(py,bottom-6),stroke:'transparent','stroke-width':6});
      const description=fmt(peak.mz,4)+' m/z · '+fmt(peak.intensity,2)+' · '+(MS2_FILTER_REASONS[peak.filter_reason]||'未进入净化共识');
      for(const el of [line,hover]){
        const title=document.createElementNS(svg.namespaceURI,'title');
        title.textContent=description;
        el.append(title);
      }
    }
  }
  host.append(svg);
}
function renderXic(){
  const x=states.result?.xics[Number($('xicPicker').value)];
  const selection=states.feature;
  if(!x){plot('xic',[],{});return}
  text('xicHeading','提取离子色谱 · '+x.adduct+(x.full_points>x.rt.length?' · 预览':''));
  const windows=visibleFeatures().filter(f=>f.target_id===x.target_id&&(f.adduct===x.adduct||x.adduct==='target'));
  plot('xic',x.rt.map((t,i)=>[t,x.intensity[i]]),{label:'保留时间 / min',type:'trace',
    windows:(selection&&windows.includes(selection)?[selection]:windows).map(f=>{
      const q=f.quant_integration||f;
      return [q.rt_start,q.rt_end,f.rt_apex];
    })});
}

function cell(value){
  const td=make('td');
  if(value instanceof Node)td.append(value);
  else td.textContent=String(value??'—');
  return td;
}

function simpleTable(id,head,rows){
  const host=$(id);host.replaceChildren();
  if(!rows.length)return;
  const wrap=make('div',undefined,'tablewrap'),table=make('table'),thead=make('thead'),tr=make('tr'),tbody=make('tbody');
  head.forEach(h=>tr.append(make('th',h)));thead.append(tr);
  for(const row of rows){
    const line=make('tr');
    line.append(...row.map(cell));
    tbody.append(line);
  }
  table.append(thead,tbody);wrap.append(table);host.append(wrap);
}
function renderSpectrum(){
  const f=states.spectrum||states.feature,mode=$('mode').value,t=f?.tracks?.[mode],view=$('view').value;
  if(!t){
    text('msNote',states.spectrumError||(f?.ms2_count?'正在加载当前特征的二级谱…':'当前特征没有绑定的二级谱。'));
    $('compareControl').hidden=true;
    $('fcgMirrorControl').hidden=true;
    for(const id of ['spectrum','scanDetails'])$(id).replaceChildren();
    return;
  }
  const apex=view==='apex_single_scan'?t.apex_single_scan:null;
  const rejected=apex?apex.peaks.filter(p=>!p.retained_in_consensus):[];
  $('compareControl').hidden=!(apex||view==='raw_consensus')||!t.deconvoluted_consensus.length;
  const overlay=!$('compareControl').hidden&&$('compareConsensus').checked?t.deconvoluted_consensus:[];
  const spec=apex?apex.spectrum:t[view];
  const evidence=(states.feature?.fcg_assignments||[]).flatMap(a=>a.evidence[mode]||[]);
  $('fcgMirrorControl').hidden=!evidence.length;
  plot('spectrum',spec,{label:'m/z',type:'sticks',log:$('scale').value==='log',rejected,overlay,
    evidence:$('fcgMirror').checked?evidence:[]});
  const note=[t.scans+' 张谱'];
  if(evidence.length&&$('fcgMirror').checked)note.push('横轴下方为命中的理论碎片，绿色表示共现支持');
  if(t.low_mass_cutoff)note.push('离子阱低质量截止估算 '+fmt(t.low_mass_cutoff));
  if(t.deconvolution.feature?.status==='correlation_filtered')note.push('已核查碎片与母离子 XIC 共流出');
  if(overlay.length)note.push('橙色为净化共识，按各自基峰对齐强度');
  if(apex){
    note.push('峰顶单谱 '+apex.scan_id);
    if(rejected.length)note.push(rejected.length+' 个灰色虚线峰未进入净化共识，悬浮查看原因');
  }
  const scans=f.ms2_scans.filter(s=>s.mode===mode);
  if(scans.length>200)note.push('页面显示前 200 帧扫描记录，完整记录见 JSON');
  text('msNote',note.join(' · '));
  simpleTable('scanDetails',['扫描','模式','能量','隔离中心','回校 m/z','父 MS1','纯度','状态'],
    scans.slice(0,200).map(s=>[s.id,s.mode,s.energy.map(e=>e.kind+' '+e.values.join('/')+' '+e.unit).join(' · '),
      fmt(s.isolation_center),fmt(s.refined_mz),s.parent_id,fmt(s.purity,3),s.purity_flag]));
}
$('mode').onchange=$('view').onchange=$('scale').onchange=$('compareConsensus').onchange=$('fcgMirror').onchange=renderSpectrum;
$('xicPicker').onchange=renderXic;
let layoutFrame=0;
window.addEventListener('resize',()=>{
  if(!states.result)return;
  cancelAnimationFrame(layoutFrame);
  layoutFrame=requestAnimationFrame(()=>{renderXic();renderSpectrum()});
});
function save(name,body,type){
  const link=make('a');link.href=URL.createObjectURL(new Blob([body],{type}));link.download=name;link.click();
  setTimeout(()=>URL.revokeObjectURL(link.href),10000);
}
function saveCsv(name,content){
  save(name,content.startsWith('\uFEFF')?content:'\uFEFF'+content,'text/csv;charset=utf-8');
}
$('json').onclick=()=>{
  const {quant_audit_csv, ...result}=states.result;
  if(result.download_id){
    const link=make('a');
    link.href='/api/results/'+result.download_id;
    link.download='Easylipid-mzml.json';
    link.click();
    return;
  }
  save('Easylipid-mzml.json',JSON.stringify(result,null,2),'application/json');
};
$('quantAuditCsv').onclick=()=>saveCsv('Easylipid-quant-audit.csv',states.result.quant_audit_csv);
$('csv').onclick=()=>{
  const {identified_fields,identified_lipids,quantification}=states.result;
  const fields=rawView()
    ? ['sample_id','id','target_name','adduct','mz','rt_apex','area','height','ms2_count','isf_status',...rtFields,
       ...(quantification?quantFields:[])]
    : identified_fields;
  const rows=rawView()?visibleFeatures().map(f=>({...f,ms2_count:ms2Count(f)})):identified_lipids;
  const data=rows.map(row=>fields.map(key=>row[key]));
  saveCsv(rawView()?'Easylipid-raw-features.csv':'Easylipid-identified.csv',pathwayCsv([fields,...data]));
};


const lipidUnavailable='分析后可复制有证据支持的脂质名称';

$('pathwayDetails').onkeydown=event=>{
  if(event.key==='Escape'){
    $('pathwayDetails').open=false;
    $('pathwayToggle').focus();
  }
};

function openPathway(url){
  window.open(url,'_blank','noopener,noreferrer');
}

const pathwayCards=$('pathwayTools').querySelectorAll('[data-pathway-tool]');
for(const card of pathwayCards){
  const visit=card.querySelector('.pathway-site');
  visit.onclick=event=>{
    if(event.ctrlKey||event.metaKey||event.shiftKey||event.altKey)return;
    event.preventDefault();
    openPathway(visit.getAttribute('href'));
  };
}

async function copyPathwayText(content, label, url){
  $('pathwayCopyFallback').hidden=true;
  text('pathwayActionStatus','');
  try{
    if(!navigator.clipboard?.writeText)throw Error('clipboard');
    const pending=navigator.clipboard.writeText(content);
    if(url)openPathway(url);
    await pending;
    text('pathwayActionStatus','已复制'+label);
  }catch{
    const manual=$('pathwayManualCopy');
    manual.value=content;
    $('pathwayCopyFallback').hidden=false;
    manual.select();
    text('pathwayActionStatus','请手动复制'+label);
  }
}



function renderPathways(result){
  if(typeof pathwayExportAdapter!=='function'){
    text('pathwayActionStatus','导出模块未加载。可直接访问官网，重启 Easylipid 本地服务并刷新后可继续导出。');
    return;
  }
  const data=pathwayExportAdapter({
    extracted_peaks:result?.features?.map(f=>({mz:f.mz,rt:f.rt_apex,peak_area:f.area})),
    identified_lipids:result?.identified_lipids,
    sample_id:result?.sample_id,
  });
  // Keep the status accurate when a future provider supplies a list containing only rejected entries.
  const hasIdentification=Array.isArray(result?.identified_lipids) && result.identified_lipids.length>0;
  text('pathwayPeakStatus',data.peakCount?`已提取特征峰：${data.peakCount} 个（支持导出 m/z-RT 特征表）`:'已提取特征峰：0 个');
  text('pathwayLipidStatus',hasIdentification?`有效定性脂质：${data.lipidCount} 个`:
    result&&'identified_lipids' in result?'脂质鉴定结果：当前谱图证据不足':'脂质鉴定结果：等待分析');
  $('pathwayCopyMz').disabled=!data.peakCount;
  $('pathwayCopyMz').onclick=()=>copyPathwayText(data.mzList,' m/z 列表');
  $('pathwayLipidCsv').disabled=!data.lipidCsv;
  $('pathwayLipidCsv').onclick=()=>saveCsv('Easylipid-pathway-lipids.csv',data.lipidCsv);
  $('pathwayRtCsv').disabled=!data.lipidCsv;
  $('pathwayRtCsv').onclick=()=>saveCsv('Easylipid-pathway-rt.csv',data.lipidRtCsv);
  const concentration=pathwayExportAdapter({
    identified_lipids:result?.identified_lipids,sample_id:result?.sample_id,quantity:'concentration',
    concentration_unit:result?.identified_lipid_concentration_unit,
  });
  $('pathwayConcentrationCsv').disabled=!concentration.lipidCsv;
  $('pathwayConcentrationCsv').onclick=()=>saveCsv('Easylipid-pathway-lipids-concentration-uM.csv',concentration.lipidCsv);
  $('pathwayCopyFallback').hidden=true;
  text('pathwayActionStatus','');

  for(const card of pathwayCards){
    const exportPeaks=card.querySelector('[data-pathway-export]');
    exportPeaks.disabled=!data.peakCount;
    exportPeaks.onclick=()=>saveCsv('Easylipid-pathway-ms1.csv',data.peakCsv);
    const copy=card.querySelector('[data-pathway-copy]');
    copy.disabled=!data.lipidCount;
    copy.onclick=()=>copyPathwayText(data.lipidList,'已鉴定脂质列表',card.querySelector('.pathway-site').getAttribute('href'));
    const tooltip=copy.parentElement;
    if(copy.disabled){
      tooltip.title=hasIdentification?'当前鉴定数据中没有可导出的脂质名称':lipidUnavailable;
      tooltip.tabIndex=0;
      tooltip.setAttribute('aria-label',tooltip.title);
    }else{
      tooltip.removeAttribute('title');
      tooltip.removeAttribute('tabindex');
      tooltip.removeAttribute('aria-label');
    }
  }
}

renderPathways(null);
