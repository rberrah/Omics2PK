import assert from 'node:assert/strict';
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
  async function stage(i){
   const el=page.locator('[data-case-stage="'+i+'"]');await el.waitFor({state:'visible'});
   assert.equal(await page.locator('[data-case-stage]:visible').count(),1);
   assert.equal(await page.locator('[data-case-map][aria-current=step]').getAttribute('data-case-map'),String(i));
   assert.ok(await page.evaluate(()=>document.documentElement.scrollWidth<=innerWidth+1),'overflow');
   assert.equal(await page.locator('html').getAttribute('lang'),lang);
   const audit=await new AxeBuilder({page}).include('[data-testid=metformin-case]').withTags(['wcag2a','wcag2aa','wcag21a','wcag21aa','wcag22aa']).analyze();
   const violations=audit.violations.map(v=>({id:v.id,nodes:v.nodes.map(n=>n.target)}));
   evidence.push({width,lang,theme,step:i,violations});
   await page.screenshot({path:resolve(output,[width,lang,theme,i].join('-')+'.png'),animations:'disabled'});
   assert.deepEqual(violations,[]);
  }
  await page.goto(origin+'/game/?lang='+lang);await page.locator('[data-case-map][aria-current=step]').waitFor();
  await stage(0);assert.ok(await go.isDisabled());await choice('target','glucose').click();assert.ok(await go.isDisabled());
  await choice('target','pk').click();await go.click();await stage(1);
  await choice('timing','postdose').click();assert.ok(await go.isDisabled());await choice('timing','predose').click();await go.click();await stage(2);
  await choice('fold','all').click();assert.ok(await go.isDisabled());await choice('fold','local').click();await go.click();await stage(3);
  const metrics=page.locator('.case-metrics > table');
  assert.equal(await metrics.getAttribute('tabindex'),'0');
  assert.ok(await metrics.locator('caption').isVisible());
  await metrics.focus();assert.ok(await metrics.evaluate(el=>document.activeElement===el),'PK metrics table must accept keyboard focus');
  assert.ok(await go.isDisabled());await page.locator('label[for=game-metformin-clr]').click();assert.ok(await go.isEnabled());
  await page.reload();await page.locator('[data-case-map][aria-current=step]').waitFor();assert.ok(await page.locator('#game-metformin-clr').isChecked());assert.ok(await go.isEnabled());
  await go.click();await stage(4);await choice('conclusion','equivalent').click();assert.ok(await go.isDisabled());await choice('conclusion','uncertain').click();await go.click();await stage(5);
  assert.ok(await page.getByTestId('metformin-report').isVisible());assert.ok(await go.isDisabled());
  await prev.click();await prev.click();await prev.click();await choice('fold','all').click();assert.ok(await go.isDisabled());
  await page.goto(origin+'/game/?lang='+lang+'#interpret-results');await page.locator('[data-case-review]').waitFor({state:'visible'});assert.ok(await prev.isDisabled());assert.ok(await go.isDisabled());
  await page.locator('label[for=game-metformin-clr]').click();await go.click();await choice('conclusion','uncertain').click();await go.click();assert.ok(await page.getByTestId('metformin-report').isVisible());
  assert.deepEqual(errors,[]);await context.close();
 }
}finally{await browser.close();await new Promise(r=>server.close(r));await (await import('node:fs/promises')).writeFile(resolve(output,'results.json'),JSON.stringify(evidence,null,2));}
console.log(evidence.length+' actual served metformin stage checks passed');
