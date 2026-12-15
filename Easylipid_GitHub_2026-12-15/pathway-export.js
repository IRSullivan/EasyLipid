'use strict';

const pathwayCsv = records => records.map(record => record.map(value => {
    const text = String(value ?? '');
    const safe = typeof value === 'string' && /^[=+@-]/.test(text.trimStart()) ? "'"+text : text;
    return /[,"\r\n]/.test(safe) ? '"'+safe.replaceAll('"','""')+'"' : safe;
  }).join(',')).join('\r\n')+'\r\n';

function publishedRows(features, records){
  const byId=new Map(features.map(feature=>[feature.id,feature]));
  return records.map(record=>[byId.get(record.feature_id),record]);
}

function pathwayExportAdapter({extracted_peaks=null, identified_lipids=null, sample_id=null, quantity='peak_area', concentration_unit=null}={}){
  const rows = value => Array.isArray(value) ? value : [];
  const name = value => typeof value === 'string' ? value.trim() : '';
  const number = value => {
    if(typeof value !== 'number' && !name(value)) return null;
    const result = Number(value);
    return Number.isFinite(result) && result >= 0 ? result : null;
  };


  const peaks = [];
  for(const row of rows(extracted_peaks)){
    const mz = number(row?.mz);
    const rt = number(row?.rt);
    const area = number(row?.peak_area ?? row?.intensity);
    if(mz > 0 && rt !== null && area !== null) peaks.push([mz,rt,area]);
  }

  // The analysis publishes its representative; the adapter only formats it.
  const samples = new Set();
  const lipids = new Map();
  const concentration = quantity === 'concentration';
  const toMicromolar = new Map([['M',1e6],['mM',1e3],['uM',1],['nM',1e-3],['pM',1e-6]]);
  function concentrationValue(row){
    const value = number(row.concentration);
    const unit = name(row.concentration_unit ?? concentration_unit).replace(/[µμ]/g,'u');
    const scale = toMicromolar.get(unit);
    const normalized = value === null || scale === undefined ? null : value * scale;
    return Number.isFinite(normalized) ? normalized : null;
  }
  const defaultSample = name(sample_id) || (concentration ? 'Concentration' : 'Peak_Area');
  for(const row of rows(identified_lipids)){
    const lipid = name(row?.lipid_name);
    if(!lipid || row.is_isf_artifact === true || row.pathway_selected === false ||
       row.adduct_group_status==="distant_isobaric_ambiguity") continue;
    const sample = name(row.sample_id) || defaultSample;
    samples.add(sample);
    if(!lipids.has(lipid)) lipids.set(lipid,new Map());
    const bySample = lipids.get(lipid);
    const area = number(row.peak_area);
    const value = concentration ? concentrationValue(row) : area;
    if(!bySample.has(sample))bySample.set(sample,{value,rt:row.rt_apex,adduct:row.adduct});
  }
  const columns = [...samples];
  const matrix = [...lipids].map(([lipid,bySample]) => [lipid,...columns.map(s => bySample.get(s)?.value ?? null)]);
  return {
    peakCount: peaks.length,
    peakCsv: pathwayCsv([['m.z','r.t','Peak_Area'],...peaks]),
    mzList: peaks.map(([mz]) => mz).join('\n'),
    lipidCount: lipids.size,
    quantityUnit: concentration ? 'µM' : null,
    lipidList: [...lipids.keys()].join('\n'),
    lipidRtCsv: pathwayCsv([['Lipid','Sample','Adduct','RT_min'],...[...lipids].flatMap(([lipid,bySample])=>
      [...bySample].map(([sample,row])=>[lipid,sample,row.adduct,row.rt]))]),
    lipidCsv: matrix.some(row => row.slice(1).some(value => value !== null)) ? pathwayCsv([['Lipid',...columns],...matrix]) : '',
  };
}

if(typeof module !== 'undefined' && module.exports) module.exports={pathwayExportAdapter,pathwayCsv,publishedRows};
