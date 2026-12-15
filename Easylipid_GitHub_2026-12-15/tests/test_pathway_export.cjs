'use strict';

const assert=require('node:assert/strict');
const {test}=require('node:test');
const {readFileSync}=require('node:fs');
const {join}=require('node:path');
const {pathwayExportAdapter}=require('../pathway-export.js');

for(const identified_lipids of [null,[],undefined]){
  test('MS1 export works with '+JSON.stringify(identified_lipids),()=>{
    const data=pathwayExportAdapter({
      extracted_peaks:[{mz:758.56943181,rt:8.5,peak_area:18182},{mz:496.3398,rt:3.2,intensity:800}],
      identified_lipids,
    });
    assert.equal(data.peakCount,2);
    assert.equal(data.peakCsv,'m.z,r.t,Peak_Area\r\n758.56943181,8.5,18182\r\n496.3398,3.2,800\r\n');
    assert.equal(data.mzList,'758.56943181\n496.3398');
    assert.equal(data.lipidCount,0);
    assert.equal(data.lipidList,'');
    assert.equal(data.lipidCsv,'');
  });
}

test('identified lipid exports filter artifacts and preserve separate samples',()=>{
  const identified_lipids=[
    {lipid_name:' PC 34:1 ',sample_id:'A',peak_area:100,concentration:2,pathway_selected:false},
    {lipid_name:'PC 34:1',sample_id:'A',peak_area:30,concentration:5,pathway_selected:true},
    {lipid_name:'PC 34:1',sample_id:'B',peak_area:25,concentration:4},
    {lipid_name:'PC 34:1',sample_id:'B',peak_area:999,is_isf_artifact:true},
    {lipid_name:'LPC 16:0',sample_id:'C',peak_area:500,is_isf_artifact:true},
    {lipid_name:'PE 36:2',sample_id:'B',peak_area:7},
  ];
  const area=pathwayExportAdapter({identified_lipids});
  assert.equal(area.lipidCount,2);
  assert.equal(area.lipidList,'PC 34:1\nPE 36:2');
  assert.equal(area.lipidCsv,'Lipid,A,B\r\nPC 34:1,30,25\r\nPE 36:2,,7\r\n');
  const concentration=pathwayExportAdapter({identified_lipids,quantity:'concentration',concentration_unit:'µM'});
  assert.equal(concentration.lipidCsv,'Lipid,A,B\r\nPC 34:1,5,4\r\nPE 36:2,,\r\n');
});

test('missing peak values and measured zero stay distinguishable',()=>{
  const data=pathwayExportAdapter({
    extracted_peaks:[null,{}, {mz:724.5,rt:0,peak_area:0},{mz:724.5,rt:'',peak_area:3}],
    identified_lipids:[null,{},{lipid_name:'PC "36:2",a',peak_area:0}],
    sample_id:'=Sample',
  });
  assert.equal(data.peakCsv,'m.z,r.t,Peak_Area\r\n724.5,0,0\r\n');
  assert.equal(data.lipidCsv,'Lipid,\'=Sample\r\n"PC ""36:2"",a",0\r\n');
});

test('five secure official links are present in the initial HTML',()=>{
  const html=readFileSync(join(__dirname,'../mzml.html'),'utf8');
  assert.match(html,/<details id="pathwayDetails"><summary id="pathwayToggle"/);
  const links=[...html.matchAll(/class="pathway-site" href="([^"]+)" target="_blank" rel="noopener noreferrer"/g)]
    .map(match=>match[1]);
  assert.deepEqual(links,[
    'https://lipidmaps.org/biopan','https://www.lipidontology.com','https://lipidone.eu',
    'https://lipidsig.bioinfomics.org','https://www.metaboanalyst.ca',
  ]);
});

test('concentration export converts known units and skips ambiguous units',()=>{
  const data=pathwayExportAdapter({quantity:'concentration',identified_lipids:[
    {lipid_name:'PC 34:1',sample_id:'甲',concentration:2500,concentration_unit:'nM'},
    {lipid_name:'PC 34:1',sample_id:'乙',concentration:0,concentration_unit:'μM'},
    {lipid_name:'PC 34:1',sample_id:'丙',concentration:8},
  ]});
  assert.equal(data.quantityUnit,'µM');
  assert.equal(data.lipidCsv,'Lipid,甲,乙,丙\r\nPC 34:1,2.5,0,\r\n');
  assert.equal(pathwayExportAdapter({quantity:'concentration',identified_lipids:[
    {lipid_name:'PC 34:1',concentration:2.5},
  ]}).lipidCsv,'');
});
