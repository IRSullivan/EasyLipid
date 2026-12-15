const assert=require('node:assert/strict');
const {chromium}=require('playwright');
const {spawn,execFileSync}=require('node:child_process');
const {readFile,mkdir,mkdtemp}=require('node:fs/promises');
const {resolve,join}=require('node:path');
const {tmpdir}=require('node:os');
const {pathToFileURL}=require('node:url');
const root=resolve(__dirname,'..');

async function verifyOfflineReview(browser, source){
  const page=await browser.newPage();
  const requests=[],errors=[];
  page.context().on('request',r=>{if(/^https?:/.test(r.url()))requests.push(r.url())});
  try{
    await page.goto(pathToFileURL(join(root,'Easylipid.html')).href);
    const upload=page.getByRole('link',{name:'mzML 上传与分析'});
    assert.ok(await upload.isVisible());
    assert.match(await upload.getAttribute('href'),/^http:\/\/127\.0\.0\.1:8765\/mzml\?target=/);
    const [review]=await Promise.all([page.context().waitForEvent('page'),page.click('#mzmlHelp')]);
    review.on('pageerror',e=>errors.push(e.message));
    await review.locator('#reviewFile').waitFor();
    const raw=resolve(root,'tests','benchmark_ead_hcd.mzML');
    await review.locator('#reviewFile').setInputFiles(raw);
    await review.locator('#reviewStatus').getByText(/这是原始数据文件/).waitFor();
    assert.equal(await review.locator('#results').isVisible(),false);
    assert.equal(await review.locator('#rawUpload').getAttribute('href'),'http://127.0.0.1:8765/mzml');
    await review.locator('#reviewFile').setInputFiles({name:'wrong.json',mimeType:'application/json',
      buffer:Buffer.from('<?xml version="1.0"?><mzML/>')});
    await review.locator('#reviewStatus').getByText(/请选择 Easylipid 导出的完整分析 JSON/).waitFor();
    const report=structuredClone(source);
    const outlier=report.features[0];
    Object.assign(outlier,{rt_filter_status:'ecn_manifold_outlier',predicted_rt_min:4,rt_residual_min:4.5,quantifier:false});
    const main=report.features[1];
    Object.assign(main,{is_primary_peak:true,peak_rank:1,duplicate_status:'primary'});
    report.features.push({...main,id:'F-secondary',rt_apex:14.5,is_primary_peak:false,peak_rank:2,
      duplicate_status:'collapsed_secondary_rt',primary_feature_id:main.id,Primary_Peak_Score:.25,quantifier:false});
    await review.locator('#reviewFile').setInputFiles({name:'review.json',mimeType:'application/json',
      buffer:Buffer.from(JSON.stringify(report))});
    const row=review.locator('#features tr').filter({hasText:'RT Outlier'});
    const secondary=review.locator('#features tr[data-id="F-secondary"]');
    assert.equal(await row.count(),0);
    assert.equal(await secondary.count(),0);
    await review.locator('#features tr[data-id="'+main.id+'"] button').click();
    await review.locator('#secondarySummary').click();
    assert.match(await review.locator('#secondaryList').innerText(),/14\.500[\s\S]*Secondary/);
    await review.locator('#showRtOutliers').check();
    assert.match(await secondary.innerText(),/Secondary/);
    await row.getByRole('button').click();
    assert.match(await review.locator('#rtFeature').innerText(),/4\.000[\s\S]*4\.500[\s\S]*RT Outlier/);
    await review.locator('#showRtOutliers').uncheck();
    assert.equal(await row.count(),0);
    assert.deepEqual(errors,[]);
    assert.deepEqual(requests,[]);
    await review.close();
  }finally{await page.close()}
}

async function verifyUnexpectedUploadResponse(browser,url){
  const page=await browser.newPage();
  try{
    let uploads=0;
    await page.route('**/api/mzml',route=>{
      uploads++;
      return route.fulfill({status:200,contentType:'application/xml',body:'<?xml version="1.0"?><mzML/>'});
    });
    await page.goto(new URL('/mzml',url).href);
    const raw=resolve(root,'tests','benchmark_ead_hcd.mzML');
    await page.locator('#file').setInputFiles(raw);
    await page.locator('#fcgFile').setInputFiles(raw);
    await page.click('#run');
    await page.locator('#status').getByText(/这是原始数据文件/).waitFor();
    assert.equal(uploads,0);
    await page.locator('#fcgFile').setInputFiles([]);
    await page.click('#run');
    await page.locator('#status').getByText(/本地分析服务返回了非 JSON 响应/).waitFor();
    assert.equal(uploads,1);
  }finally{await page.close()}
}

async function run(){
  const output=process.env.EASYLIPID_TEST_OUT||process.env.LIPIDMS_AUDIT_OUT;
  const dir=output?resolve(output):await mkdtemp(join(tmpdir(),'easylipid-ui-'));
  if(output)await mkdir(dir,{recursive:true});
  const python=process.env.EASYLIPID_PYTHON||'python';
  const proc=spawn(python,['-B','mzml_local.py','serve','--port','0','--no-browser'],
    {cwd:root,windowsHide:true,stdio:['ignore','pipe','pipe']});
  let browser;
  try{
    const url=await new Promise((ok,bad)=>{
      const timer=setTimeout(()=>bad(Error('Local service did not start')),5000);
      proc.once('error',err=>{clearTimeout(timer);bad(err)});
      proc.once('exit',code=>{clearTimeout(timer);bad(Error('Local service exited '+code))});
      proc.stdout.on('data',data=>{const m=String(data).match(/http:\/\/127\.0\.0\.1:\d+\//);if(m){clearTimeout(timer);ok(m[0])}});
    });
    proc.stderr.on('data',data=>process.stderr.write(data));
    const channel=process.env.EASYLIPID_TEST_BROWSER||process.env.LIPIDMS_BROWSER;
    const flags=channel?{channel}:{};
    browser=await chromium.launch({...flags,headless:true});
    const withoutScripts=await browser.newPage({javaScriptEnabled:false,viewport:{width:390,height:840}});
    try{
      await withoutScripts.goto(new URL('/mzml',url).href);
      assert.equal(await withoutScripts.locator('#pathwayPanel').isVisible(),false);
      await withoutScripts.click('#pathwayToggle');
      assert.equal(await withoutScripts.locator('#pathwayPanel').isVisible(),true);
      assert.equal(await withoutScripts.locator('.pathway-site:visible').count(),5);
      assert.equal(await withoutScripts.locator('#pathwayCopyMz').isDisabled(),true);
      await withoutScripts.click('#pathwayToggle');
      assert.equal(await withoutScripts.locator('#pathwayPanel').isVisible(),false);
    }finally{await withoutScripts.close()}
    const missingAdapter=await browser.newPage();
    try{
      const errors=[];
      missingAdapter.on('pageerror',error=>errors.push(error.message));
      await missingAdapter.route('**/pathway-export.js',route=>route.fulfill({status:404,body:'{}'}));
      await missingAdapter.goto(new URL('/mzml',url).href);
      await missingAdapter.click('#pathwayToggle');
      assert.match(await missingAdapter.locator('#pathwayActionStatus').innerText(),/导出模块未加载/);
      assert.equal(await missingAdapter.locator('.pathway-site:visible').count(),5);
      assert.deepEqual(errors,[]);
    }finally{await missingAdapter.close()}
    const page=await browser.newPage({viewport:{width:1360,height:960},acceptDownloads:true});
    const errors=[];
    page.on('pageerror',e=>errors.push(e.message));
    page.on('console',m=>{if(m.type()==='error')errors.push(m.text())});
    page.on('response',r=>{if(r.status()>=500)errors.push(r.url()+' '+r.status())});
    await page.addInitScript(()=>{
      window.__pathwayOpenCalls=[];
      window.open=(...args)=>{window.__pathwayOpenCalls.push(args);return null};
      Object.defineProperty(navigator,'clipboard',{value:{
        writeText:async value=>{window.__pathwayClipboard=value},
      },configurable:true});
      const original=window.fetch.bind(window);
      window.fetch=async (...args)=>{
        const response=await original(...args);
        if(String(args[0]).endsWith('/api/mzml')){
          const payload=await response.clone().json();
          if(window.__futureIdentifiedLipids){
            payload.identified_lipids=window.__futureIdentifiedLipids;
            window.__auditPayload=payload;
            return new Response(JSON.stringify(payload),{status:response.status,headers:response.headers});
          }
          window.__auditPayload=payload;
        }
        return response;
      };
    });
    await page.goto(url);
    assert.match(await page.title(),/^Easylipid ·/);
    assert.equal(await page.locator('.brand').textContent(),'Easylipid');
    await page.fill('#second','18:2(9Z,12Z)');
    await page.locator('#eadTab').click();
    await page.locator('#tablePanel .dataRow').first().waitFor();
    assert.match(await page.locator('#tablePanel').innerText(),/489\.3214/);
    assert.equal(await page.locator('#eadImport,#eadMatch,#eadGeometry').count(),0);
    await page.locator('#export').click();
    const theoryJson=await save('#eadJSON','ead-theoretical.json');
    const theory=JSON.parse(await readFile(theoryJson,'utf8'));
    assert.ok(theory.fragments.some(f=>f.mz==='489.3214'));
    assert.equal('observed' in theory,false);
    await page.click('#mzmlLink');
    assert.match(await page.title(),/· Easylipid$/);
    assert.equal(await page.locator('.brand').textContent(),'Easylipid');
    await page.waitForFunction(()=>document.getElementById('targets')?.value.includes('18:2(9Z,12Z)'));
    assert.match(await page.locator('#targets').inputValue(),/18:2\(9Z,12Z\)/);
    await page.click('#pathwayToggle');
    const tools=page.locator('.pathway-tool');
    assert.equal(await tools.count(),5);
    assert.match(await page.locator('#pathwayLipidStatus').innerText(),/脂质鉴定结果：等待分析/);
    assert.match(await page.locator('#pathwayPeakStatus').innerText(),/0 个/);
    assert.equal(await page.locator('#pathwayCopyMz').isDisabled(),true);
    assert.equal(await page.locator('#pathwayConcentrationCsv').isDisabled(),true);
    assert.ok((await tools.getByRole('button',{name:'导出当前特征表 CSV'}).evaluateAll(nodes=>nodes.map(n=>n.disabled))).every(Boolean));
    const links=await tools.getByRole('link',{name:'访问网站'}).evaluateAll(nodes=>nodes.map(a=>[a.getAttribute('href'),a.target,a.rel]));
    assert.deepEqual(links,[
      'https://lipidmaps.org/biopan','https://www.lipidontology.com','https://lipidone.eu',
      'https://lipidsig.bioinfomics.org','https://www.metaboanalyst.ca',
    ].map(url=>[url,'_blank','noopener noreferrer']));
    await page.locator('[data-pathway-tool="metaboanalyst"] .pathway-site').click();
    assert.deepEqual(await page.evaluate(()=>window.__pathwayOpenCalls.at(-1)),['https://www.metaboanalyst.ca','_blank','noopener,noreferrer']);
    assert.ok(await page.locator('#identify').isChecked());
    await page.locator('#identify').evaluate(el=>{el.checked=false});
    await page.fill('#targets','PC 16:0_18:2(9Z,12Z) @ H,HCOO\nLPC 16:0 @ H\nSM d18:1/16:0 @ H\nPC O-16:0/18:1(9Z) @ H');
    await page.locator('#catalog').check();
    await page.fill('#sample','脂质审计样本');

    async function analyze(file,polarity,ppm1,ppm2){
      await page.locator('#file').setInputFiles(resolve(root,'tests',file));
      await page.selectOption('#polarity',polarity);
      await page.fill('#ms1',String(ppm1));await page.fill('#ms2',String(ppm2));
      const [response]=await Promise.all([page.waitForResponse(r=>r.url().endsWith('/api/mzml')),page.click('#run')]);
      assert.equal(response.status(),200,JSON.stringify(await page.evaluate(()=>window.__auditPayload)));
      await page.locator('#status').getByText('分析完成',{exact:true}).waitFor();
      const json=await page.evaluate(()=>window.__auditPayload);
      assert.equal(json.ms1_ppm,ppm1);assert.equal(json.ms2_ppm,ppm2);
      return json;
    }
    async function save(button,name){
      const [download]=await Promise.all([page.waitForEvent('download'),page.click(button)]);
      assert.match(download.suggestedFilename(),/Easylipid/);
      const path=resolve(dir,name);await download.saveAs(path);return path;
    }
    assert.equal(await page.locator('#peakPickingMode').inputValue(),'ms2_triggered');
    const triggered=await analyze('benchmark_ead_hcd.mzML','1',10,20);
    assert.equal(triggered.peak_picking_mode,'ms2_triggered');
    assert.ok(triggered.features.length && triggered.features.some(f=>f.has_ms2));
    await page.selectOption('#peakPickingMode','ms1_all');
    const source=await analyze('benchmark_ead_hcd.mzML','1',10,20);
    assert.equal(source.peak_picking_mode,'ms1_all');
    assert.equal(source.features.length,5);
    assert.ok(!('identified_lipids' in source));
    assert.match(await page.locator('#pathwayPeakStatus').innerText(),/已提取特征峰：5 个/);
    const pendingCopy=tools.getByRole('button',{name:'复制已鉴定脂质列表'}).first();
    assert.equal(await pendingCopy.isDisabled(),true);
    assert.equal(await pendingCopy.evaluate(el=>getComputedStyle(el).opacity),'0.55');
    assert.match(await pendingCopy.locator('..').getAttribute('title'),/分析后可复制有证据支持的脂质名称/);
    const ms1Csv=await save('[data-pathway-tool="metaboanalyst"] .action > button','Easylipid-pathway-ms1.csv');
    const csvLines=(await readFile(ms1Csv,'utf8')).trimEnd().split(/\r?\n/);
    assert.equal(csvLines.shift(),'\uFEFFm.z,r.t,Peak_Area');
    assert.deepEqual(csvLines,source.features.map(f=>[f.mz,f.rt_apex,f.area].join(',')));
    await page.click('#pathwayCopyMz');
    assert.equal(await page.evaluate(()=>window.__pathwayClipboard),source.features.map(f=>f.mz).join('\n'));
    await page.click('#pathwayToggle');
    assert.ok(source.features.every(f=>f.polarity===1));
    await page.locator('#features button').filter({hasText:'PC 16:0_18:2'}).first().click();
    assert.equal(await page.locator('#xic svg').count(),1);
    assert.ok((await page.locator('#isotope').textContent()).includes('consistent'));
    const ead=source.features.find(f=>f.target_name.startsWith('PC 16:0_18:2')).tracks.EAD;
    assert.equal(ead.deconvolution.feature.ppm_tol,20);
    for(const view of ['raw_consensus','apex_single_scan','deconvoluted_consensus']){
      await page.selectOption('#view',view);
      assert.equal(await page.locator('#spectrum svg').count(),1);
    }
    assert.equal(await page.locator('#search,#view option[value="mirror"],#evidence,#geometry').count(),0);
    assert.equal('score' in ead || 'geometry' in ead || 'mirror' in ead,false);
    await page.getByText('扫描纯度、隔离窗与能量',{exact:true}).click();
    assert.match(await page.locator('#scanDetails').innerText(),/Clean_MS2/);
    await page.screenshot({path:resolve(dir,'audit-consensus.png'),fullPage:true});
    const both=await analyze('benchmark_audit_extended.mzML','',10,20);
    assert.ok(both.features.some(f=>f.target_name==='PC 16:0_18:2'&&f.tracks.HCD));
    assert.ok(both.features.every(f=>!('evidence_level' in f)&&!('lipid_name' in f)));
    const spikeFile=resolve(dir,'three-track-qa.mzML');
    execFileSync(python,['-B','test_mzml.py','--fixture',spikeFile],{cwd:root,windowsHide:true});
    const targets=await page.locator('#targets').inputValue();
    await page.fill('#targets','PC 16:0/18:2(9Z,12Z) @ H,Na');
    const spikeData=await analyze(spikeFile,'1',10,13);
    const eadFeature=spikeData.features.find(f=>f.adduct==='Na'&&f.tracks.EAD);
    assert.equal(eadFeature.tracks.EAD.deconvolution.feature.ppm_tol,13);
    await page.locator('#features tr[data-id="'+eadFeature.id+'"] button').click();
    await page.selectOption('#view','apex_single_scan');
    const apexPeak=eadFeature.tracks.EAD.apex_single_scan.peaks.find(p=>p.mz===735.1234);
    assert.ok(apexPeak.retained_in_consensus);
    assert.equal(apexPeak.filter_reason,null);
    await page.locator('#compareConsensus').check();
    assert.equal(await page.locator('#spectrum path[data-kind="deconvoluted_overlay"]').count(),1);
    await page.screenshot({path:resolve(dir,'apex-peak-trace.png'),fullPage:true});
    await page.fill('#targets',targets);
    const negative=await analyze('benchmark_audit_extended.mzML','-1',20,20);
    assert.equal(negative.features.length,1);
    assert.equal(negative.features[0].polarity,-1);
    assert.equal('consensus' in negative.features[0].tracks.HCD,false);
    assert.deepEqual(negative.features[0].tracks.HCD.deconvoluted_consensus.map(([m])=>Number(m.toFixed(4))),[168.0431,255.233,279.233,742.5392]);
    const jsonFile=await save('#json','audit-browser.json');
    const csvFile=await save('#csv','audit-browser.csv');
    assert.deepEqual(JSON.parse(await readFile(jsonFile,'utf8')),negative);
    const csv=await readFile(csvFile);
    assert.deepEqual(Array.from(csv.slice(0,3)),[239,187,191]);
    assert.match(csv.toString('utf8'),/802\.5604/);
    assert.match(csv.toString('utf8'),/脂质审计样本/);
    assert.doesNotMatch(csv.toString('utf8'),/"(?:interpretation_note|lipid_name|evidence_level)"/);
    await page.setViewportSize({width:390,height:840});
    assert.equal(await page.evaluate(()=>document.documentElement.scrollWidth),390);
    await page.screenshot({path:resolve(dir,'audit-mobile.png'),fullPage:true});
    await page.setViewportSize({width:1360,height:960});
    const rplcFile=resolve(dir,'rplc-qa.mzML');
    execFileSync(python,['-B','test_rplc_quant.py','--fixture',rplcFile],{cwd:root,windowsHide:true});
    await page.getByText('RPLC 内标定量设置',{exact:true}).click();
    await page.selectOption('#quantSource','preset');
    await page.waitForFunction(()=>document.getElementById('quantStandards').value.includes('Cer d18:1/24:0-d7'));
    assert.match(await page.locator('#quantStandards').inputValue(),/PC 13:0\/13:0-d7,PC,,uM/);
    await page.selectOption('#quantSource','custom');
    await page.locator('#quantFile').setInputFiles(resolve(dir,'rplc-qa.json'));
    await page.waitForFunction(()=>document.getElementById('quantStandards').value.includes('2500'));
    await page.locator('#quantSum').check();
    await page.fill('#targets','PC 8:0/8:0 @ H,Na\nPC 22:0/22:0 @ H,Na');
    const quant=await analyze(rplcFile,'1',6,20);
    assert.equal(quant.quantification.settings.sum_adducts,true);
    assert.equal(quant.quantification.standards.length,4);
    assert.ok(quant.quantification.standards.every(s=>s.status==='Detected'));
    const targetsQuant=quant.features.filter(f=>f.quantifier);
    assert.equal(targetsQuant.length,2);
    for(const feature of targetsQuant){
      assert.ok(Math.abs(feature.Calculated_Concentration-10)<.5);
      assert.equal(feature.Quant_Model_Used,'Multi-IS Ridge Curve');
      assert.ok((await page.locator('#features tr[data-id="'+feature.id+'"]').innerText()).includes(feature.Calculated_Concentration.toFixed(4)));
    }
    await page.locator('#features tr[data-id="'+targetsQuant.at(-1).id+'"] button').click();
    assert.match(await page.locator('#quantFeature').innerText(),/单峰积分/);
    const quantJson=await save('#json','audit-rplc.json');
    const quantCsv=await save('#csv','audit-rplc.csv');
    const {quant_audit_csv, ...quantData}=quant;
    assert.deepEqual(JSON.parse(await readFile(quantJson,'utf8')),quantData);
    const auditCsv=await save('#quantAuditCsv','quant-audit.csv');
    const auditText=await readFile(auditCsv,'utf8');
    assert.equal(auditText,quant_audit_csv);
    assert.ok(auditText.startsWith('\uFEFFRecord_Type,Sample'));
    assert.match(auditText,/Calibration_Anchor/);
    assert.match(auditText,/No_DB_Variation/);
    assert.match(await page.locator('#quantCalibration').innerText(),/4 \/ 4/);
    const quantText=await readFile(quantCsv,'utf8');
    for(const field of ['Calculated_Concentration','Quant_Model_Used','Effective_IS_Response','Isotopic_Correction_Factor','Quant_Flag']){
      assert.ok(quantText.includes(field));
    }
    for(const feature of targetsQuant)assert.ok(quantText.includes(String(feature.Calculated_Concentration)));
    await page.setViewportSize({width:390,height:840});
    assert.equal(await page.evaluate(()=>document.documentElement.scrollWidth),390);
    await page.screenshot({path:resolve(dir,'rplc-mobile.png'),fullPage:true});

    await page.setViewportSize({width:1360,height:960});
    await page.selectOption('#quantSource','');
    await page.fill('#targets',targets);
    await page.evaluate(()=>{
      window.__futureIdentifiedLipids=[
        {lipid_name:'PC 34:1',sample_id:'A',peak_area:10,pathway_selected:false},
        {lipid_name:'PC 34:1',sample_id:'A',peak_area:12,concentration:2500,concentration_unit:'nM'},
        {lipid_name:'PC 34:1',sample_id:'B',peak_area:8},
        {lipid_name:'LPC 16:0',sample_id:'A',is_isf_artifact:true,peak_area:40},
        {lipid_name:'PE 36:2',sample_id:'B',peak_area:5},
      ];
    });
    await analyze('benchmark_ead_hcd.mzML','1',10,20);
    await page.click('#pathwayToggle');
    assert.equal(await page.locator('#pathwayLipidStatus').innerText(),'有效定性脂质：2 个');
    const copy=page.locator('[data-pathway-tool="lion"]').getByRole('button',{name:'复制已鉴定脂质列表'});
    assert.equal(await copy.isEnabled(),true);
    await copy.click();
    assert.equal(await page.evaluate(()=>window.__pathwayClipboard),'PC 34:1\nPE 36:2');
    assert.deepEqual(await page.evaluate(()=>window.__pathwayOpenCalls.at(-1)),['https://www.lipidontology.com','_blank','noopener,noreferrer']);
    const lipidCsv=await save('#pathwayLipidCsv','Easylipid-pathway-lipids.csv');
    assert.equal(await readFile(lipidCsv,'utf8'),'\uFEFFLipid,A,B\r\nPC 34:1,12,8\r\nPE 36:2,,5\r\n');
    const concCsv=await save('#pathwayConcentrationCsv','lipid-concentration-uM.csv');
    assert.equal(await readFile(concCsv,'utf8'),'\uFEFFLipid,A,B\r\nPC 34:1,2.5,\r\nPE 36:2,,\r\n');
    await page.setViewportSize({width:390,height:840});
    assert.equal(await page.evaluate(()=>document.documentElement.scrollWidth),390);
    assert.equal(await page.evaluate(()=>fmtConcentration(0.000001)),'1.0000e-6');
    await page.setViewportSize({width:1360,height:960});
    if(await page.locator('#pathwayPanel').isVisible())await page.locator('#pathwayToggle').click();
    assert.deepEqual(errors,[]);
    await page.locator('#file').setInputFiles({
      name:'broken.mzML',mimeType:'application/xml',buffer:Buffer.from('<mzML><spectrum')
    });
    const failed=page.waitForResponse(r=>r.url().endsWith('/api/mzml'));
    await page.locator('#run').click();
    assert.equal((await failed).status(),400);
    await page.locator('#status.bad').waitFor();
    assert.equal(await page.locator('#exports').isVisible(),false);
    assert.equal(await page.locator('#results').isVisible(),false);
    assert.equal(await page.locator('#pathwayCopyMz').isDisabled(),true);
    const unexpectedErrors=errors.filter(message=>
      message!=='Failed to load resource: the server responded with a status of 400 (Bad Request)');
    assert.deepEqual(unexpectedErrors,[]);
    errors.length=0;
    await page.evaluate(()=>{window.__futureIdentifiedLipids=null});
    const fcgFile=resolve(dir,'fcg-qa.mzML');
    execFileSync(python,['-B','tests/test_fcg_isomer_deconv.py','--fixture',fcgFile],{cwd:root,windowsHide:true});
    await page.locator('#identify').evaluate(el=>{el.checked=true});
    await page.locator('#fcgFile').setInputFiles(resolve(dir,'fcg-qa.profiles.json'));
    await page.selectOption('#quantSource','custom');
    await page.locator('#quantFile').setInputFiles(resolve(dir,'fcg-qa.json'));
    await page.waitForFunction(()=>document.getElementById('quantStandards').value.includes('13:0'));
    await page.fill('#targets','PC 16:0/18:1 @ H');
    const identified=await analyze(fcgFile,'1',8,15);
    assert.equal(identified.identified_lipids.length,2);
    assert.equal(await page.locator('#resultView').inputValue(),'identified');
    assert.equal(await page.locator('#features tr').count(),2);
    assert.equal(identified.features[0].Deconvolution_Status,'Calibrated_Fragment_Response');
    const forward=identified.identified_lipids.find(x=>x.lipid_name==='PC 16:0/18:1');
    assert.ok(Math.abs(forward.concentration-6)<.6);
    assert.match(await page.locator('#fcgResults').innerText(),/PC 16:0\/18:1/);
    assert.ok(await page.locator('#spectrum [data-ion-role="sn2_cleavage"]').count());
    if(!(await page.locator('#pathwayPanel').isVisible()))await page.click('#pathwayToggle');
    assert.ok(await page.locator('#pathwayConcentrationCsv').isEnabled());
    const allocated=await save('#csv','fcg-allocations.csv');
    const text=await readFile(allocated,'utf8');
    assert.match(text,/Identified_Lipid/);
    assert.match(text,/PC 18:1\/16:0/);
    assert.deepEqual(errors,[]);
    await page.selectOption('#quantSource','');
    const largeFile=process.env.EASYLIPID_TEST_LARGE_FILE;
    if(largeFile){
      errors.length=0;
      await page.evaluate(()=>{window.__futureIdentifiedLipids=null});
      await page.fill('#targets',Array.from({length:128},(_,i)=>String(400+i*.25)).join('\n'));
      await page.locator('#catalog').check();
      await page.locator('#file').setInputFiles(largeFile);
      const [response]=await Promise.all([
        page.waitForResponse(r=>r.url().endsWith('/api/mzml'),{timeout:240000}),
        page.locator('#run').click(),
      ]);
      assert.equal(response.status(),200);
      await page.locator('#status').getByText('分析完成',{exact:true}).waitFor();
      const preview=await page.evaluate(()=>window.__auditPayload);
      assert.ok(preview.download_id);
      assert.equal(preview.catalog_in_download,true);
      assert.ok(preview.xics[0].full_points>preview.xics[0].rt.length);
      assert.ok(preview.features[0].ms2_count>0);
      assert.equal(preview.features[0].tracks,undefined);
      await page.locator('#spectrum svg').waitFor();
      assert.equal(await page.locator('#mode').inputValue(),'HCD');
      const complete=JSON.parse(await readFile(await save('#json','large-complete.json'),'utf8'));
      assert.equal(complete.features[0].id,preview.features[0].id);
      assert.equal(complete.features[0].area,preview.features[0].area);
      assert.equal(complete.features[0].ms2_scans.length,preview.features[0].ms2_count);
      assert.ok(complete.features[0].tracks.HCD.deconvoluted_consensus.length);
      assert.equal(complete.xics[0].rt.length,preview.xics[0].full_points);
      assert.equal(complete.catalog.length,complete.scan_counts.MS1+complete.scan_counts.MS2);
      const p=preview.xics[0],f=complete.xics[0];
      assert.equal(Math.max(...p.intensity),Math.max(...f.intensity));
      assert.deepEqual(errors,[]);
      console.log('PASS: large upload, preview, lazy MS2, full-resolution JSON and catalog download',complete.scan_counts);
    }
    await verifyOfflineReview(browser, source);
    await verifyUnexpectedUploadResponse(browser,url);
    console.log('Browser verification artifacts:',dir);
    console.log('PASS: positive/negative uploads, both ppm settings, three spectrum tracks, rejected apex annotation, consensus overlay, theoretical EAD, RPLC calibration, pre-upload and no-script pathway links, MS1 export and opt-in lipid exports, CSV and JSON, malformed upload clears prior results, no unexpected HTTP or frontend errors');
  }finally{
    if(browser)await browser.close();
    proc.kill();
  }
}
run().catch(e=>{console.error(e);process.exitCode=1});
