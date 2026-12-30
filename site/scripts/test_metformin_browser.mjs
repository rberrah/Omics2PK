import assert from 'node:assert/strict';
import './test_study_design.mjs';
import {createRequire} from 'node:module';
import {createServer} from 'node:http';
import {readFile,mkdir} from 'node:fs/promises';
import {resolve,extname,sep} from 'node:path';
const require=createRequire(resolve(process.env.OMICS2PK_BROWSER_DIR,'package.json'));
const {chromium}=require('playwright');
const AxeBuilder=require('@axe-core/playwright').default;
const root=resolve('site/dist'),output=resolve('site/browser-evidence');
await mkdir(output,{recursive:true});
const mime={'.html':'text/html;charset=utf-8','.js':'text/javascript','.mjs':'text/javascript','.css':'text/css','.woff2':'font/woff2','.svg':'image/svg+xml'};
const server=createServer(async(req,res)=>{
 try{
  let path=decodeURIComponent(new URL(req.url,'http://localhost').pathname);
  if(path.endsWith('/'))path+='index.html';
  const file=resolve(root,'.'+path);
  if(!file.startsWith(root+sep)){res.writeHead(403).end();return;}
  const bytes=await readFile(file);res.writeHead(200,{'Content-Type':mime[extname(file)]||'application/octet-stream'}).end(bytes);
 }catch{res.writeHead(404).end();}
});
await new Promise(r=>server.listen(0,'127.0.0.1',r));
const origin='http://127.0.0.1:'+server.address().port;
const browser=await chromium.launch();
const evidence=[];
try{
 for(const [width,lang,theme] of [[320,'fr','dark'],[390,'en','light'],[1440,'en','dark'],[1440,'fr','light']]){
  const context=await browser.newContext({viewport:{width,height:900},colorScheme:theme});
  await context.addInitScript(theme=>{localStorage.setItem('pk-theme',theme)},theme);
  await context.route('**/*',r=>new URL(r.request().url()).origin===origin?r.continue():r.abort());
  const page=await context.newPage(),errors=[];page.on('pageerror',e=>errors.push(String(e)));
  const go=page.locator('[data-case-next]'),prev=page.locator('[data-case-back]');
  const choice=(k,v)=>page.locator('[data-case-choice="'+k+'"][data-value="'+v+'"]');
  const feedbackPhrases={"target":{"auc":["cible PK adaptée","appropriate PK endpoint"],"clr":["autre cible PK valide","another valid PK endpoint"],"glucose":["pharmacodynamique","pharmacodynamic"]},"timing":{"predose":["respecte la temporalité","respects a priori prediction timing"],"postdose":["mesures futures","future measurements"]},"baseline":{"mean":["ignore les informations cliniques","ignores available clinical information"],"clinical":["gain incrémental","incremental molecular value"]},"preprocess":{"scaled":["sans consulter les sujets tests","without consulting test subjects"],"raw":["échelles très différentes","very different scales"]},"fold":{"local":["évite cette fuite","avoids that outcome leakage"],"all":["score LOPO peut devenir optimiste","LOPO score can be optimistic"]},"signal":{"null":["contrôle négatif fictif","fictional null scenario"],"present":["impose un signal","introduces a signal"]},"aucEvidence":{"gain":["le signe seul ne démontre pas","the sign alone does not establish"],"uncertain":["0,04 %","0.04%"],"harm":["plus faible, pas plus élevée","lower, not higher"]},"clrEvidence":{"gain":["la MAE augmente","MAE increases"],"uncertain":["2,64 %","2.64%"],"harm":["ne suffit pas à démontrer","does not establish deterioration"]},"conclusion":{"gain":["CLr se dégrade","CLr worsens"],"equivalent":["ne prouve pas l’équivalence","is not equivalence"],"uncertain":["compatible avec les deux critères","consistent with both endpoints"]}};
  async function checkChoices(key,finalValue){
   const choices=feedbackPhrases[key];
   const group=page.locator('[data-case-feedback^="'+key+':"]');
   assert.equal(await group.count(),Object.keys(choices).length);
   for(const [value,phrases] of Object.entries(choices)){
    const selected=choice(key,value);await selected.click();
    assert.equal(await selected.getAttribute('aria-pressed'),'true');
    const feedback=page.locator('[data-case-feedback="'+key+':'+value+'"]');
    assert.ok(await feedback.isVisible(),key+':'+value);
    assert.ok((await feedback.innerText()).includes(phrases[lang==='fr'?0:1]),key+':'+value+' explanation');
    for(const other of Object.keys(choices).filter(v=>v!==value))assert.ok(await page.locator('[data-case-feedback="'+key+':'+other+'"]').isHidden());
   }
   await choice(key,finalValue).click();
  }

  async function viewport(name,selector){
   const el=page.locator(selector);await el.waitFor({state:'visible'});
   await page.waitForFunction(selector=>{
    const el=document.querySelector(selector),header=document.querySelector('.site-header');
    if(!el||!header)return false;
    const r=el.getBoundingClientRect(),h=header.getBoundingClientRect();
    return r.top>=h.bottom-1&&r.top<innerHeight-24&&r.left>=-1&&r.right<=innerWidth+1;
   },selector,{timeout:5000});
   // A visible target during smooth scrolling is insufficient: require the actual
   // settled readout position near the sticky header, and the graph in view.
   if(['first-result','first-validation','real-results'].includes(name)){
    await page.waitForFunction(selector=>{
     const r=document.querySelector(selector).getBoundingClientRect(),h=document.querySelector('.site-header').getBoundingClientRect();
     const limit=Math.min(innerHeight-100,h.bottom+190);
     return r.top>=h.bottom-1&&r.top<=limit;
    },selector,{timeout:5000});
    if(name!=='real-results')await page.waitForFunction(()=>{
     const r=document.querySelector('.case-delta-plot').getBoundingClientRect();
     return r.top>=document.querySelector('.site-header').getBoundingClientRect().bottom-1&&r.top<innerHeight-100;
    },null,{timeout:5000});
   }
   const geometry=await el.evaluate(el=>{const r=el.getBoundingClientRect(),h=document.querySelector('.site-header').getBoundingClientRect();return {top:r.top,headerBottom:h.bottom,left:r.left,right:r.right,viewport:innerHeight}});
   evidence.push({width,lang,theme,step:'viewport-'+name,geometry});
   await page.screenshot({path:resolve(output,[width,lang,theme,'viewport-'+name].join('-')+'.png'),animations:'disabled'});
  }
  async function stage(i){
   const el=page.locator('[data-case-stage="'+i+'"]');await el.waitFor({state:'visible'});
   assert.equal(await page.locator('[data-case-stage]:visible').count(),1);
   assert.equal(await page.locator('[data-case-map][aria-current=step]').getAttribute('data-case-map'),String(i));
   assert.ok(await page.evaluate(()=>document.documentElement.scrollWidth<=innerWidth+1),'overflow');
   assert.equal(await page.locator('html').getAttribute('lang'),lang);
   if(width<=600)assert.equal(await page.locator('[data-case-map]:visible').count(),1);
   if(i>0)await viewport('stage-'+i,'[data-case-stage="'+i+'"] h2');
   const audit=await new AxeBuilder({page}).include('[data-testid=metformin-case]').withTags(['wcag2a','wcag2aa','wcag21a','wcag21aa','wcag22aa']).analyze();
   const violations=audit.violations.map(v=>({id:v.id,nodes:v.nodes.map(n=>n.target)}));
   evidence.push({width,lang,theme,step:i,violations});
   await page.screenshot({path:resolve(output,[width,lang,theme,i].join('-')+'.png'),animations:'disabled'});
   assert.deepEqual(violations,[]);
  }
  const run=page.locator('[data-case-run]'),freeze=page.locator('[data-case-validate]'),reveal=page.locator('[data-case-reveal]');
  const sim=page.locator('[data-case-sim-output]'),real=page.locator('[data-case-real]');
  const cell=k=>page.locator('[data-sim="'+k+'"]');
  async function evidenceAt(name){
   const audit=await new AxeBuilder({page}).include('[data-testid=metformin-case]').withTags(['wcag2a','wcag2aa','wcag21a','wcag21aa','wcag22aa']).analyze();
   const violations=audit.violations.map(v=>({id:v.id,nodes:v.nodes.map(n=>n.target)}));
   evidence.push({width,lang,theme,step:name,violations});
   await page.screenshot({path:resolve(output,[width,lang,theme,name].join('-')+'.png'),animations:'disabled'});
   assert.deepEqual(violations,[]);
   assert.ok(await page.evaluate(()=>document.documentElement.scrollWidth<=innerWidth+1),'overflow');
   const tables=await page.locator('.case-workspace .case-metrics table:visible, .case-workspace .metformin-explore table:visible').evaluateAll(tables=>tables.map(t=>({width:t.clientWidth,scroll:t.scrollWidth})));
   assert.ok(tables.every(t=>t.scroll<=t.width+2),'Game tables must fit without horizontal scrolling: '+JSON.stringify(tables));
  }
  async function plotCapture(name){
   const plot=page.locator('.case-delta-plot');
   await plot.scrollIntoViewIfNeeded();
   await plot.screenshot({path:resolve(output,[width,lang,theme,name+'-plot'].join('-')+'.png'),animations:'disabled'});
   const table=sim.locator('.case-metrics table').first();
   await table.screenshot({path:resolve(output,[width,lang,theme,name+'-table'].join('-')+'.png'),animations:'disabled'});
  }
  await page.goto(origin+'/game/?lang='+lang);await page.locator('[data-case-map][aria-current=step]').waitFor();
  await stage(0);assert.ok(await go.isDisabled());await checkChoices('target','glucose');assert.ok(await go.isEnabled());await go.click();
  await stage(1);await checkChoices('timing','postdose');assert.ok(await go.isEnabled());await go.click();
  await stage(2);await checkChoices('baseline','mean');await checkChoices('preprocess','scaled');await checkChoices('fold','all');await checkChoices('signal','null');await go.click();
  await stage(3);assert.ok(await sim.isHidden());assert.ok(await real.isHidden());await run.click();
  assert.ok(await sim.isVisible());await viewport('first-result','[data-case-sim-status]');assert.ok(await reveal.isHidden());assert.ok(await go.isDisabled());
  assert.match(await cell('external-delta').innerText(),/Non ouverte|Not opened/);assert.ok(await page.locator('[data-case-plot-row="external"]').isHidden());
  await freeze.click();assert.match(await page.locator('[data-case-validation-note]').innerText(),/^(Stratégie gelée|Strategy frozen)/);await viewport('first-validation','[data-case-validation-note]');assert.match(await cell('external-delta').innerText(),/Indisponible|Unavailable/);
  assert.match(await page.locator('[data-case-sim-feedback]').innerText(),/PD|post-dose|postdose/);
  await evidenceAt('postdose-invalid');await reveal.click();assert.ok(await real.isVisible());assert.ok(await go.isDisabled());assert.ok(await page.locator('[data-case-remaining]').isVisible());
  // Recovery: change upstream decisions and compare the preserved strategy history.
  await prev.click();await prev.click();await prev.click();await choice('target','auc').click();await go.click();
  await choice('timing','predose').click();await go.click();await choice('baseline','clinical').click();await choice('fold','all').click();await go.click();
  assert.ok(await sim.isHidden());assert.ok(await real.isHidden());await run.click();
  const cv=await cell('cv-delta').innerText();assert.ok(parseFloat(cv)<0);assert.match(await page.locator('[data-case-validation-note]').innerText(),/^(Analyse de sensibilité|Sensitivity analysis)/);
  await freeze.click();assert.match(await page.locator('[data-case-validation-note]').innerText(),/^(Analyse de sensibilité|Sensitivity analysis)/);const ext=await cell('external-delta').innerText();assert.ok(parseFloat(ext)>0);assert.ok(await page.locator('[data-case-plot-row="external"]').isVisible());
  assert.equal(await page.locator('[data-case-plot-row="external"] strong').innerText(),lang==='fr'?'Test fixe':'Fixed test');
  assert.equal(await freeze.innerText(),lang==='fr'?'Geler la stratégie et ouvrir le test fixe':'Freeze strategy and open fixed test');
  assert.equal(await page.locator('[data-case-history-rows] tr').count(),2);
  await evidenceAt('global-selection');await plotCapture('global-selection');
  // Locale/theme and reload must preserve data and frozen validation.
  const language=code=>page.locator('[data-set-lang="'+code+'"]');
  const menu=page.getByTestId('nav-toggle');
  const mobile=await menu.isVisible();
  if(mobile){await menu.click();assert.equal(await menu.getAttribute('aria-expanded'),'true');}
  const other=lang==='fr'?'en':'fr';
  await language(other).click();assert.equal(await page.locator('html').getAttribute('lang'),other);assert.equal(await cell('cv-delta').innerText(),cv);
  const themeToggle=page.getByTestId('theme-toggle');
  await themeToggle.click();assert.equal(await cell('external-delta').innerText(),ext);
  await themeToggle.click();await themeToggle.click();
  await language(lang).click();assert.equal(await page.locator('html').getAttribute('lang'),lang);
  if(mobile){await menu.click();assert.equal(await menu.getAttribute('aria-expanded'),'false');}
  await page.reload();await page.locator('[data-case-map][aria-current=step]').waitFor();
  assert.equal(await cell('external-delta').innerText(),ext);assert.ok(await freeze.isDisabled());assert.match(await page.locator('[data-case-validation-note]').innerText(),/^(Analyse de sensibilité|Sensitivity analysis)/);
  await prev.click();await choice('fold','local').click();await go.click();await run.click();assert.ok(parseFloat(await cell('cv-delta').innerText())>0);await freeze.click();
  assert.equal(await page.locator('[data-case-history-rows] tr').count(),3);
  await evidenceAt('local-selection');
  await prev.click();await choice('signal','present').click();await choice('preprocess','raw').click();await go.click();await run.click();await freeze.click();
  const rawDelta=parseFloat(await cell('external-delta').innerText());const rawMarker=await page.locator('[data-case-signature]').innerText();await evidenceAt('raw-scale');
  await prev.click();await choice('preprocess','scaled').click();await go.click();await run.click();await freeze.click();
  assert.ok(parseFloat(await cell('external-delta').innerText())<rawDelta);assert.notEqual(await page.locator('[data-case-signature]').innerText(),rawMarker);assert.equal(await page.locator('[data-case-history-rows] tr').count(),5);await evidenceAt('scaled-signal');await plotCapture('scaled-signal');
  const history=page.locator('details[data-case-history]');assert.equal(await history.getAttribute('open'),null);await history.locator('summary').click();assert.ok(await history.locator('table').isVisible());await evidenceAt('history-expanded');await history.locator('summary').click();assert.ok(await history.locator('table').isHidden());
  const method=page.locator('details.case-disclosure').filter({has:page.locator('[data-case-sim-plan]')});assert.equal(await method.getAttribute('open'),null);await method.locator('summary').click();assert.ok(await method.locator('[data-case-sim-plan]').isVisible());await method.locator('summary').click();
  await reveal.click();await viewport('real-results','[data-case-real]');const metrics=real.locator('.case-metrics > table');
  assert.equal(await metrics.getAttribute('tabindex'),'0');assert.ok(await metrics.locator('caption').isVisible());
  await metrics.focus();assert.ok(await metrics.evaluate(el=>document.activeElement===el),'PK metrics table must accept keyboard focus');
  await page.locator('label[for=game-metformin-clr]').click();assert.ok(await go.isEnabled());
  await page.reload();await page.locator('[data-case-map][aria-current=step]').waitFor();assert.ok(await page.locator('#game-metformin-clr').isChecked());assert.ok(await go.isEnabled());
  await evidenceAt('real-evidence');await go.click();await stage(4);const note='ΔMAE / interval / validation';await page.locator('[data-case-justification]').fill(note);await page.reload();await page.locator('[data-case-justification]').waitFor({state:'visible'});assert.equal(await page.locator('[data-case-justification]').inputValue(),note);await checkChoices('conclusion','equivalent');assert.ok(await go.isDisabled());await choice('conclusion','uncertain').click();assert.ok(await go.isDisabled());await checkChoices('aucEvidence','gain');await checkChoices('clrEvidence','uncertain');assert.ok(await go.isDisabled());await choice('aucEvidence','uncertain').click();await choice('clrEvidence','harm').click();assert.ok(await go.isDisabled());await evidenceAt('endpoint-misinterpretation');await choice('clrEvidence','uncertain').click();assert.ok(await go.isDisabled());
  const lossResult=page.locator('[data-loss-result]');
  assert.ok(await lossResult.isHidden());assert.deepEqual(await page.locator('[data-loss-rows] tr').evaluateAll(rows=>rows.map(r=>[...r.querySelectorAll('td')].map(c=>Number(c.textContent)))),[[6,1],[6,1],[6,1],[6,16]]);
  await choice('lossMae','clinical').click();assert.ok(await lossResult.isHidden());await choice('lossRmse','augmented').click();assert.ok(await lossResult.isVisible());assert.ok(await go.isDisabled());
  assert.match(await page.locator('[data-loss-selected]').innerText(),/6[,.]00.*8[,.]05/);assert.ok(await page.locator('[data-case-feedback="lossMae:clinical"]').isVisible());assert.ok(await page.locator('[data-case-feedback="lossRmse:augmented"]').isVisible());
  await evidenceAt('loss-tradeoff-wrong');await choice('lossMae','augmented').click();assert.ok(await go.isDisabled());await choice('lossRmse','clinical').click();assert.match(await page.locator('[data-loss-selected]').innerText(),/4[,.]75.*6[,.]00/);assert.ok(await go.isDisabled());
  const capResult=page.locator('[data-loss-cap-result]');assert.ok(await capResult.isHidden());
  await choice('lossConstraint','augmented-both').click();assert.ok(await go.isDisabled());assert.ok(await capResult.isVisible());
  assert.deepEqual(await page.locator('[data-loss-cap]').allTextContents(),['0/4','1/4','4/4','1/4']);
  assert.ok(await page.locator('[data-case-feedback="lossConstraint:augmented-both"]').isVisible());
  await page.reload();await capResult.waitFor({state:'visible'});assert.ok(await go.isDisabled());assert.equal(await choice('lossConstraint','augmented-both').getAttribute('aria-pressed'),'true');
  await evidenceAt('constraint-wrong');
  for(const wrong of ['clinical-augmented','none-both']){await choice('lossConstraint',wrong).click();assert.ok(await go.isDisabled());assert.ok(await page.locator('[data-case-feedback="lossConstraint:'+wrong+'"]').isVisible());}
  await choice('lossConstraint','clinical-none').click();assert.ok(await go.isEnabled());assert.ok(await page.locator('[data-case-feedback="lossConstraint:clinical-none"]').isVisible());
  await evidenceAt('constraint-revised');
  await page.reload();await lossResult.waitFor({state:'visible'});assert.ok(await go.isEnabled());await evidenceAt('endpoint-evidence');await go.click();await stage(5);assert.equal(await page.locator('[data-case-justification-text]').innerText(),note);
  assert.ok(await page.getByTestId('metformin-report').isVisible());assert.match(await page.locator('[data-loss-report]').innerText(),/2\/2/);assert.match(await page.locator('[data-loss-cap-report]').innerText(),/Choix initial révisé|Initial choice revised/);assert.match(await page.locator('[data-case-summary]').innerText(),/test fixe \(sensibilité\)|fixed test \(sensitivity\)/);assert.ok(await go.isDisabled());
  await page.locator('[data-case-reset]').click();await page.locator('[data-case-stage="0"]').waitFor({state:'visible'});assert.ok(await go.isDisabled());
  assert.equal(await page.evaluate(()=>localStorage.getItem('o2pk-metformin-test-attempted-v1')),'1');
  await page.reload();await page.locator('[data-case-stage="0"]').waitFor({state:'visible'});
  assert.equal(await page.evaluate(()=>JSON.parse(localStorage.getItem('o2pk-metformin-v4-study')).testAttempted),true);
  // Corrupt only the study save; the independent exposure marker must survive.
  await page.evaluate(()=>localStorage.setItem('o2pk-metformin-v4-study','{broken'));
  await page.reload();await page.locator('[data-case-stage="0"]').waitFor({state:'visible'});
  await choice('target','auc').click();await go.click();
  await choice('timing','predose').click();await go.click();
  await choice('baseline','clinical').click();await choice('preprocess','scaled').click();await choice('fold','local').click();await choice('signal','present').click();await go.click();
  await run.click();
  assert.match(await page.locator('[data-case-validation-note]').innerText(),/^(Analyse de sensibilité|Sensitivity analysis)/);
  await freeze.click();
  assert.match(await page.locator('[data-case-validation-note]').innerText(),/^(Analyse de sensibilité|Sensitivity analysis)/);
  assert.equal(await page.evaluate(()=>JSON.parse(localStorage.getItem('o2pk-metformin-v4-study')).replay),true);
  await evidenceAt('corrupt-save-replay');
  await page.goto(origin+'/game/?lang='+lang+'#interpret-results');await page.locator('[data-case-review]').waitFor({state:'visible'});assert.ok(await prev.isDisabled());assert.ok(await go.isDisabled());assert.ok(await real.isVisible());assert.ok(await page.locator('[data-case-simulation]').isHidden());
  await page.locator('label[for=game-metformin-clr]').click();assert.ok(await go.isEnabled());await go.click();await choice('conclusion','uncertain').click();assert.ok(await go.isDisabled());await choice('aucEvidence','uncertain').click();await choice('clrEvidence','uncertain').click();assert.ok(await go.isDisabled());await choice('lossMae','augmented').click();await choice('lossRmse','clinical').click();assert.ok(await go.isDisabled());await choice('lossConstraint','clinical-none').click();await go.click();assert.ok(await page.getByTestId('metformin-report').isVisible());assert.match(await page.locator('[data-loss-report]').innerText(),/Deux choix initiaux corrects|Both initial choices correct/);assert.match(await page.locator('[data-loss-cap-report]').innerText(),/Choix initial correct|Initial choice correct/);

  // Independent Tools entry, no Game progression or sensitive data entry.
  await page.goto(origin+'/analyze/?lang='+lang+'#study-design');
  const availability=page.getByTestId('availability-review'),outputAvailability=availability.locator('[data-availability-output]');
  await availability.locator('[data-availability-example]').click();assert.match(await outputAvailability.innerText(),lang==='fr'?/Le signe s’inverse/:/sign reverses/);assert.match(await outputAvailability.innerText(),/50/);
  const fieldsAvailability=availability.locator('[data-availability-input]');
  assert.equal(await fieldsAvailability.count(),5);
  await availability.locator('[data-availability-input=paired]').fill('7');assert.match(await outputAvailability.innerText(),lang==='fr'?/effectifs entiers positifs/:/positive integer counts/);
  await availability.locator('[data-availability-input=paired]').fill('3');
  await availability.locator('[data-availability-input=full]').fill('1');assert.match(await outputAvailability.innerText(),lang==='fr'?/incompatibles/:/inconsistent/);
  await availability.locator('[data-availability-example]').click();
  assert.ok(await availability.evaluate(el=>el.scrollWidth<=el.clientWidth+1));
  assert.equal((await new AxeBuilder({page}).include('[data-testid=availability-review]').withTags(['wcag2a','wcag2aa','wcag21a','wcag21aa','wcag22aa']).analyze()).violations.length,0);
  await availability.screenshot({path:resolve(output,[width,lang,theme,'availability-review'].join('-')+'.png'),animations:'disabled',style:'header.sticky, .mirror-header {visibility:hidden!important}'});
  await availability.locator('[data-availability-reset]').click();assert.deepEqual(await fieldsAvailability.evaluateAll(els=>els.map(e=>e.value)),['','','','','']);
  const tool=page.getByTestId('study-design-tool'),designStatus=tool.locator('[data-design-status]'),designActions=tool.locator('[data-design-actions]'),answers=tool.locator('[data-design-answer]');
  await designStatus.waitFor({state:'visible'});
  assert.equal(await answers.count(),6);
  assert.equal(await designActions.locator('li').count(),6);
  const evidencePanel=tool.locator('[data-design-evidence]');await evidencePanel.locator('summary').click();assert.equal(await evidencePanel.locator('[data-design-evidence-item]').count(),6);assert.match(await evidencePanel.innerText(),lang==='fr'?/Schéma de validation croisée imbriquée/:/Nested cross-validation diagram/);
  assert.match(await designStatus.innerText(),/Informations manquantes|Information is missing/);
  assert.equal(await page.locator('input[type=file],form').count(),0);
  const timing=tool.locator('[data-design-answer=timing]');
  await timing.focus();assert.ok(await timing.evaluate(el=>document.activeElement===el));
  await timing.selectOption('no');
  assert.match(await designStatus.innerText(),/corrigé|Revise/);
  assert.match(await designActions.innerText(),/post-dose/);
  if(await menu.isVisible())await menu.click();
  await language(other).click();assert.equal(await page.locator('html').getAttribute('lang'),other);
  assert.equal(await timing.inputValue(),'no');
  assert.match(await designActions.innerText(),other==='en'?/To revise:/:/À corriger :/);assert.match(await evidencePanel.innerText(),other==='fr'?/Schéma de validation croisée imbriquée/:/Nested cross-validation diagram/);
  await language(lang).click();
  if(await menu.isVisible()&&await menu.getAttribute('aria-expanded')==='true')await menu.click();
  async function toolEvidence(name){
   const audit=await new AxeBuilder({page}).include('[data-testid=study-design-tool]').withTags(['wcag2a','wcag2aa','wcag21a','wcag21aa','wcag22aa']).analyze();
   const violations=audit.violations.map(v=>({id:v.id,nodes:v.nodes.map(n=>n.target)}));
   assert.deepEqual(violations,[]);
   assert.ok(await page.evaluate(()=>document.documentElement.scrollWidth<=innerWidth+1),'Tools outer overflow');
   const geometry=await answers.evaluateAll(els=>els.map(el=>{const r=el.getBoundingClientRect();return {width:r.width,height:r.height,left:r.left,right:r.right}}));
   assert.ok(geometry.every(g=>g.height>=43&&g.left>=-1&&g.right<=width+1),'Tools control geometry');
   evidence.push({width,lang,theme,step:'design-'+name,violations,geometry});
   await designStatus.scrollIntoViewIfNeeded();
   await page.screenshot({path:resolve(output,[width,lang,theme,'design-'+name].join('-')+'.png'),animations:'disabled'});
  }
  await toolEvidence('revise');
  const scenario=tool.locator('[data-design-scenario]');
  assert.ok(await scenario.isHidden());
  await tool.locator('[data-design-example]').click();
  assert.ok(await scenario.isVisible());
  assert.match(await scenario.innerText(),/Exemple fictif|Fictional example/);
  assert.deepEqual(await designActions.locator('li').evaluateAll(els=>els.map(el=>el.dataset.designAction)),['baseline','leakage','evaluation','alignment']);
  await toolEvidence('fictional-protocol');
  const exportReview=async locale=>{
   const [download]=await Promise.all([page.waitForEvent('download'),tool.locator('[data-design-export]').click()]);
   assert.equal(download.suggestedFilename(),'omics2pk-study-design-'+locale+'.txt');
   return readFile(await download.path(),'utf8');
  };
  let report=await exportReview(lang);
  assert.match(report,lang==='fr'?/exemple pédagogique fictif/:/fictional training example/);
  const actionText=report.split(lang==='fr'?'ACTIONS PRIORITAIRES':'PRIORITY ACTIONS')[1];
  assert.deepEqual((actionText.match(/\[(target|timing|alignment|baseline|leakage|evaluation)\]/g)||[]).map(x=>x.slice(1,-1)),['baseline','leakage','evaluation','alignment']);
  if(!await language(other).isVisible()&&await menu.isVisible())await menu.click();
  await language(other).click();assert.equal(await page.locator('html').getAttribute('lang'),other);
  report=await exportReview(other);assert.match(report,other==='fr'?/DÉCLARATIONS/:/DECLARATIONS/);
  assert.equal(await timing.inputValue(),'yes');
  if(!await language(lang).isVisible()&&await menu.isVisible())await menu.click();
  await language(lang).click();assert.equal(await page.locator('html').getAttribute('lang'),lang);
  if(await menu.isVisible()&&await menu.getAttribute('aria-expanded')==='true')await menu.click();
  for(const id of ['baseline','leakage','evaluation'])await tool.locator('[data-design-answer='+id+']').selectOption('yes');
  assert.match(await designStatus.innerText(),/Informations manquantes|Information is missing/);
  assert.deepEqual(await designActions.locator('li').evaluateAll(els=>els.map(el=>el.dataset.designAction)),['alignment']);
  for(const answer of await answers.all())await answer.selectOption('yes');
  assert.ok(await designActions.isHidden());assert.ok(await evidencePanel.locator('[data-design-evidence-item=leakage]').isVisible());
  assert.match(await designStatus.innerText(),/ni validité du modèle ni gain prédictif|neither model validity nor predictive gain/);
  await toolEvidence('documented');
  report=await exportReview(lang);assert.match(report,lang==='fr'?/Aucune déclaration manquante ou négative/:/No missing or negative declarations/);
  assert.match(report,lang==='fr'?/non vérifiées indépendamment/:/not independently verified/);assert.match(report,lang==='fr'?/Schéma de validation croisée imbriquée/:/Nested cross-validation diagram/);
  await tool.locator('[data-design-reset]').click();
  assert.ok(await scenario.isHidden());
  assert.equal(await designActions.locator('li').count(),6);
  assert.ok(await answers.first().evaluate(el=>document.activeElement===el));
  await timing.selectOption('no');
  await page.reload();await designStatus.waitFor({state:'visible'});
  assert.equal(await timing.inputValue(),'unknown');
  assert.equal(await designActions.locator('li').count(),6);
  await toolEvidence('reset');
  report=await exportReview(lang);assert.match(report,lang==='fr'?/liste de contrôle déclarée/:/user-declared protocol checklist/);
  assert.equal((report.match(lang==='fr'?/Non renseigné/g:/Not documented/g)||[]).length,6);

  // Independent practice exercises: every choice explains its specific misconception.
  await page.goto(origin+'/practice/?lang='+lang);
  const practiceCases={
   endpoint:{activity:['Incorrect : cette mesure in vitro','Incorrect: this in vitro measurement'],auc:['Exact : l’AUC observée','Correct: observed AUC'],rna:['Incorrect : le score ARN','Incorrect: the RNA score']},
   gain:{negative:['inversé la soustraction','subtraction is reversed'],positive:['augmente d’environ 2,64 %','increases by about 2.64%'],relative:['pas un pourcentage','not a percentage']},
   'paired-gain':{universal:['personnes B et D','participants B and D'],bounded:['−0,5 unité fictive','−0.5 fictional units'],equivalent:['marge définie à l’avance','prespecified margin']},
   'paired-bootstrap':{separate:['[−3,0 ; 2,0]','[−3.0 ; 2.0]'],paired:['[−3,5 ; 2,5]','[−3.5 ; 2.5]'],fixed:['[−1,5 ; 0,5]','[−1.5 ; 0.5]']},
   leakage:{all:['informés par le sujet test','would use the test person'],train:['appliquez-les sans réestimation','apply them to the test person without refitting'],post:['état moléculaire induit','treatment-induced molecular state']},
   'nested-tuning':{prefit:['ont déjà influencé le prétraitement','already influenced preprocessing'],nested:['entièrement réservé jusqu’à l’évaluation','fully held out until evaluation'],outer:['réutilisé pour choisir k','reused to choose k']},
   'weighted-tuning':{fold:['même poids que le grand','same weight as the large fold'],person:['5,77 est inférieur à 6,84','5.77 is lower than 6.84'],outer:['utilise le test comme validation','uses the test as validation']},
   availability:{naive:['sujets différents','different people'],zero:['prédiction absente','missing prediction'],matched:['4 − 3 = +1','4 − 3 = +1']}
  };
  for(const [key,expected] of Object.entries(practiceCases)){
   const section=page.locator('[data-practice-case="'+key+'"]'),buttons=section.locator('[data-practice-choice]'),feedback=section.locator('[data-practice-feedback]');
   assert.equal(await buttons.count(),3);
   await buttons.first().waitFor({state:'visible'});
   await page.waitForFunction(k=>!document.querySelector('[data-practice-case="'+k+'"] [data-practice-choice]').disabled,key);
   assert.equal(await section.locator('[data-practice-feedback]:visible').count(),0);
   if(key==='paired-gain'){
    const table=section.locator('table.paired-errors'),input=section.locator('[data-paired-answer]'),check=section.locator('[data-paired-check]');
    assert.deepEqual(await table.locator('tbody tr').evaluateAll(rows=>rows.map(r=>[Number(r.dataset.pairClinical),Number(r.dataset.pairAugmented)])),[[8,3],[2,5],[6,4],[4,6]]);
    assert.ok(await table.evaluate(el=>el.scrollWidth<=el.clientWidth+1));
    await table.scrollIntoViewIfNeeded();
    await page.screenshot({path:resolve(output,[width,lang,theme,'practice-paired-data'].join('-')+'.png'),animations:'disabled'});
    for(const [value,outcome] of [['','invalid'],['0x4','invalid'],['0.5','sign'],['-10','percent'],['4.5','mean'],['2','other'],['−0,5','correct'],['-0.5','correct']]){
     await input.fill(value);await check.click();
     assert.equal(await section.locator('[data-paired-result]:visible').count(),1);
     assert.ok(await section.locator('[data-paired-result="'+outcome+'"]').isVisible());
    }
    await input.fill('1');assert.equal(await section.locator('[data-paired-result]:visible').count(),0);
    await input.fill('-0.5');await input.press('Enter');assert.ok(await section.locator('[data-paired-result=correct]').isVisible());
   }
   for(const [value,phrases] of Object.entries(expected)){
    const button=section.locator('[data-practice-choice="'+value+'"]');
    await button.focus();await page.keyboard.press('Enter');
    assert.equal(await button.getAttribute('aria-pressed'),'true');
    assert.equal(await section.locator('[data-practice-choice][aria-pressed=true]').count(),1);
    const selected=section.locator('[data-practice-feedback="'+value+'"]');
    assert.ok(await selected.isVisible());
    assert.ok((await selected.innerText()).includes(phrases[lang==='fr'?0:1]));
    assert.equal(await section.locator('[data-practice-feedback]:visible').count(),1);
    if(key==='availability'){
     const table=section.locator('[data-availability-table]'),figure=selected.locator('[data-availability-figure]');
     assert.deepEqual(await table.locator('tbody tr').evaluateAll(rows=>rows.map(r=>[Number(r.dataset.clinical),r.dataset.augmented===''?null:Number(r.dataset.augmented)])),[[1,3],[3,4],[5,5],[9,null],[9,null],[9,null]]);
     assert.deepEqual(await figure.locator('[data-availability-value]').evaluateAll(rows=>rows.map(r=>Number(r.dataset.availabilityValue))),[6,4,3,4]);
     assert.ok(await table.evaluate(el=>el.scrollWidth<=el.clientWidth+1));
     assert.ok(await figure.evaluate(el=>el.scrollWidth<=el.clientWidth+1));
     await figure.screenshot({path:resolve(output,[width,lang,theme,'availability-'+value].join('-')+'.png'),animations:'disabled',style:'header.sticky, .mirror-header {visibility:hidden!important}'});
    }
    if(key==='weighted-tuning'){
     const figure=selected.locator('[data-weighted-tuning]');
     const rows=await figure.locator('[data-weighted-value]').evaluateAll(els=>els.map(el=>[el.dataset.weightedMetric,Number(el.dataset.weightedK),Number(el.dataset.weightedValue)]));
     assert.deepEqual(rows.map(x=>x.slice(0,2)),[['fold_mean',1],['fold_mean',2],['person_mean',1],['person_mean',2]]);
     const expected=[5,7,212/31,179/31];rows.forEach((row,i)=>assert.ok(Math.abs(row[2]-expected[i])<1e-8));
     assert.ok(await figure.evaluate(el=>el.scrollWidth<=el.clientWidth+1));
     await figure.screenshot({path:resolve(output,[width,lang,theme,'weighted-tuning-'+value].join('-')+'.png'),animations:'disabled',style:'header.sticky, .mirror-header {visibility:hidden!important}'});
    }
    if(key==='nested-tuning'){
     const figure=selected.locator('[data-nested-figure]');
     const expected={prefit:[[25,6,0,0,6,0,25,6,0,0,0,1],1],nested:[[25,0,0,0,6,0,25,6,0,0,0,1],0],outer:[[25,6,0,0,0,1,25,6,0,0,0,1],2]}[value];
     const cells=figure.locator('[data-nested-stage]');
     assert.deepEqual(await cells.evaluateAll(els=>els.map(el=>Number(el.dataset.nestedCount))),expected[0]);
     assert.equal(await figure.locator('[data-nested-status=invalid]').count(),expected[1]);
     assert.ok(await figure.evaluate(el=>el.scrollWidth<=el.clientWidth+1));
     await figure.screenshot({path:resolve(output,[width,lang,theme,'nested-tuning-'+value].join('-')+'.png'),animations:'disabled',style:'header.sticky, .mirror-header {visibility:hidden!important}'});
    }
    if(key==='leakage'){
     const figure=selected.locator('[data-leakage-figure]');
     const counts={all:[32,1,0,1],train:[31,0,0,0],post:[93,0,62,2]}[value];
     assert.equal(await figure.getAttribute('data-fit'),String(counts[0]));
     assert.equal(await figure.getAttribute('data-heldout'),String(counts[1]));
     assert.equal(await figure.getAttribute('data-postdose'),String(counts[2]));
     assert.equal(await figure.locator('[data-fold-status=invalid]').count(),counts[3]);
     assert.equal(await figure.locator('[data-fold-status]').count(),6);
     assert.ok(await figure.evaluate(el=>el.scrollWidth<=el.clientWidth+1));
     await figure.screenshot({path:resolve(output,[width,lang,theme,'predose-fold-'+value].join('-')+'.png'),animations:'disabled',style:'header.sticky, .mirror-header {visibility:hidden!important}'});
    }
   }
   const audit=await new AxeBuilder({page}).include('[data-practice-case="'+key+'"]').withTags(['wcag2a','wcag2aa','wcag21a','wcag21aa','wcag22aa']).analyze();
   const violations=audit.violations.map(v=>({id:v.id,nodes:v.nodes.map(n=>n.target)}));assert.deepEqual(violations,[]);
   assert.ok(await page.evaluate(()=>document.documentElement.scrollWidth<=innerWidth+1),'practice overflow');
   const geometry=await buttons.evaluateAll(els=>els.map(el=>{const r=el.getBoundingClientRect();return {width:r.width,height:r.height,left:r.left,right:r.right}}));
   assert.ok(geometry.every(g=>g.height>=43&&g.left>=-1&&g.right<=width+1),'practice choice geometry');
   await section.locator('[data-practice-feedback]:visible').scrollIntoViewIfNeeded();
   await page.screenshot({path:resolve(output,[width,lang,theme,'practice-'+key].join('-')+'.png'),animations:'disabled'});
   evidence.push({width,lang,theme,step:'practice-'+key,violations,geometry});
   await section.locator('[data-practice-reset]').click();
   assert.equal(await section.locator('[data-practice-feedback]:visible').count(),0);
   assert.equal(await section.locator('[aria-pressed=true]').count(),0);
   if(key==='paired-gain'){
    assert.equal(await section.locator('[data-paired-answer]').inputValue(),'');
    assert.equal(await section.locator('[data-paired-result]:visible').count(),0);
    assert.ok(await section.locator('[data-paired-answer]').evaluate(el=>document.activeElement===el));
   }else assert.ok(await buttons.first().evaluate(el=>document.activeElement===el));
   await section.locator('details summary').click();assert.ok(await section.locator('details').evaluate(el=>el.open));
   if(key==='paired-bootstrap'){
    const plot=section.locator('details [data-bootstrap-plot]');
    assert.equal(await plot.locator('[data-bootstrap-row]').count(),3);
    const geometry=await plot.evaluate(el=>({width:el.clientWidth,scroll:el.scrollWidth,rows:[...el.querySelectorAll('[data-bootstrap-row]')].map(r=>[r.dataset.bootstrapRow,parseFloat(r.querySelector('.ci-line').style.left),parseFloat(r.querySelector('.ci-line').style.width),parseFloat(r.querySelector('.ci-dot').style.left)])}));
    assert.ok(geometry.scroll<=geometry.width+1);
    assert.deepEqual(geometry.rows,[['paired',6.25,75,43.75],['separate',12.5,62.5,43.75],['fixed',31.25,25,43.75]]);
    await plot.screenshot({path:resolve(output,[width,lang,theme,'bootstrap-comparison'].join('-')+'.png'),animations:'disabled'});
   }

  }
  const endpoint=page.locator('[data-practice-case=endpoint]');
  await endpoint.locator('[data-practice-choice=auc]').click();
  if(await menu.isVisible())await menu.click();
  await language(other).click();assert.equal(await page.locator('html').getAttribute('lang'),other);
  assert.equal(await endpoint.locator('[data-practice-choice=auc]').getAttribute('aria-pressed'),'true');
  assert.ok((await endpoint.locator('[data-practice-feedback=auc]').innerText()).includes(practiceCases.endpoint.auc[other==='fr'?0:1]));
  const bootstrap=page.locator('[data-practice-case=paired-bootstrap]');
  await bootstrap.locator('[data-practice-choice=paired]').click();
  assert.equal(await bootstrap.locator('[data-practice-feedback=paired]:visible [data-bootstrap-row=paired]').count(),1);
  assert.equal(await bootstrap.locator('[data-practice-feedback=separate]:visible [data-bootstrap-plot]').count(),0);

  assert.ok((await bootstrap.locator('[data-practice-feedback=paired]').innerText()).includes(practiceCases['paired-bootstrap'].paired[other==='fr'?0:1]));
  await page.reload();assert.equal(await page.locator('[data-practice-feedback]:visible').count(),0);
  assert.deepEqual(errors,[]);await context.close();
 }
}finally{await browser.close();await new Promise(r=>server.close(r));await (await import('node:fs/promises')).writeFile(resolve(output,'results.json'),JSON.stringify(evidence,null,2));}
console.log(evidence.length+' actual served metformin stage checks passed');
