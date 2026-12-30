import assert from 'node:assert/strict';
import {checks,assess,mount,exampleAnswers,designReport,availabilityReview,availabilityText} from '../assets/study-design.mjs';
let n=0;
for(let i=0;i<3**checks.length;i++){
 let x=i;const a={};
 for(const c of checks){a[c.id]=['unknown','no','yes'][x%3];x=Math.floor(x/3)}
 const result=assess(a);
 assert.deepEqual(result.failed,checks.filter(c=>a[c.id]==='no').map(c=>c.id));
 assert.deepEqual(result.unknown,checks.filter(c=>a[c.id]==='unknown').map(c=>c.id));
 assert.equal(result.status,result.failed.length?'revise':result.unknown.length?'incomplete':'documented');
 for(const lang of ['fr','en']){
  const report=designReport(a,lang),[declarations,actions]=report.split(lang==='fr'?'ACTIONS PRIORITAIRES':'PRIORITY ACTIONS');
  assert.equal((declarations.match(/\[(target|timing|alignment|baseline|leakage|evaluation)\]/g)||[]).length,6);
  assert.deepEqual((actions.match(/\[(target|timing|alignment|baseline|leakage|evaluation)\]/g)||[]).map(x=>x.slice(1,-1)),[...result.failed,...result.unknown]);
 }
 n++;
}
assert.equal(assess({target:'invalid'}).unknown.length,checks.length);
assert.equal(assess().status,'incomplete');
assert.match(designReport(exampleAnswers,'fr',true),/exemple pédagogique fictif/);
assert.match(designReport(exampleAnswers,'en',true),/fictional training example/);
assert.match(designReport({target:'<private>'},'en'),/\[target\] Not documented/);
assert.ok(!designReport({target:'<private>'},'en').includes('<private>'));
assert.equal(new Set(checks.map(c=>c.id)).size,checks.length);
for(const c of checks){assert.ok(c.fr&&c.en&&c.fr!==c.en);assert.ok(c.evidenceFr&&c.evidenceEn&&c.evidenceFr!==c.evidenceEn);for(const lang of ['fr','en'])assert.ok(designReport({},lang).includes(lang==='fr'?c.evidenceFr:c.evidenceEn));}
console.log(n+' study-design states, invalid inputs and bilingual action coverage passed');

 // Minimal DOM double: actual mount, change/reset and locale observer callbacks.
 let observerCallback, observed, disconnected=false;
 globalThis.MutationObserver=class{
  constructor(fn){observerCallback=fn}
  observe(el,opts){observed=opts}
  disconnect(){disconnected=true}
 };
 const controls=checks.map(c=>({dataset:{designAnswer:c.id},value:'unknown',events:{},addEventListener(k,fn){this.events[k]=fn},focus(){this.focused=true}}));
 const status={textContent:''},actions={children:[],hidden:false,replaceChildren(){this.children=[]},append(el){this.children.push(el)}};
 const evidenceList={children:[],replaceChildren(){this.children=[]},append(el){this.children.push(el)}};
 const reset={addEventListener(k,fn){this.click=fn}},example={addEventListener(k,fn){this.click=fn}},scenario={hidden:true},exportButton={addEventListener(k,fn){this.click=fn}};
 let exportedBlob,downloadName,revoked=false;
 const doc={documentElement:{lang:'fr'},createElement(tag){return tag==='a'?{click(){downloadName=this.download},remove(){}}:{textContent:'',dataset:{}}},body:{append(){}},defaultView:{Blob,URL:{createObjectURL(blob){exportedBlob=blob;return 'blob:test'},revokeObjectURL(){revoked=true}},setTimeout(fn){fn()}}};
 const root={querySelectorAll(){return controls},querySelector(s){return {'[data-design-status]':status,'[data-design-actions]':actions,'[data-design-evidence-list]':evidenceList,'[data-design-reset]':reset,'[data-design-example]':example,'[data-design-scenario]':scenario,'[data-design-export]':exportButton}[s]}};
 const unmount=mount(root,doc);
 assert.equal(actions.children.length,6);
 assert.equal(evidenceList.children.length,6);assert.match(evidenceList.children[4].textContent,/Schéma de validation croisée imbriquée/);
 assert.ok(status.textContent.includes('Informations manquantes'));
 controls[1].value='no';controls[1].events.change();
 assert.ok(status.textContent.includes('corrigé'));
 assert.ok(actions.children[0].textContent.includes('post-dose'));
 doc.documentElement.lang='en';observerCallback();
 assert.ok(status.textContent.includes('Revise'));
 assert.ok(actions.children[0].textContent.startsWith('To revise:'));assert.match(evidenceList.children[4].textContent,/Nested cross-validation diagram/);
 assert.equal(controls[1].value,'no');
 example.click();
 assert.equal(scenario.hidden,false);
 assert.deepEqual(Object.fromEntries(controls.map(c=>[c.dataset.designAnswer,c.value])),exampleAnswers);
 assert.deepEqual(actions.children.map(c=>c.dataset.designAction),['baseline','leakage','evaluation','alignment']);
 assert.match(actions.children[0].textContent,/To revise:/);
 assert.match(actions.children[3].textContent,/To verify:/);
 exportButton.click();assert.equal(downloadName,'omics2pk-study-design-en.txt');assert.ok(revoked);
 assert.equal(await exportedBlob.text(),designReport(exampleAnswers,'en',true));
 const byId=id=>controls.find(c=>c.dataset.designAnswer===id);
 for(const id of ['baseline','leakage','evaluation']){byId(id).value='yes';byId(id).events.change()}
 assert.match(status.textContent,/Information is missing/);
 assert.deepEqual(actions.children.map(c=>c.dataset.designAction),['alignment']);
 assert.equal(scenario.hidden,false);
 for(const control of controls){control.value='yes';control.events.change()}
 assert.equal(actions.hidden,true);assert.equal(evidenceList.children.length,6);
 assert.ok(status.textContent.includes('neither model validity nor predictive gain'));
 reset.click();
 assert.equal(scenario.hidden,true);
 assert.equal(actions.children.length,6);
 assert.equal(controls[0].focused,true);
 assert.ok(controls.every(c=>c.value==='unknown'));
 doc.documentElement.lang='fr';observerCallback();exportButton.click();assert.equal(downloadName,'omics2pk-study-design-fr.txt');
 assert.equal(await exportedBlob.text(),designReport({},'fr',false));
 assert.deepEqual(observed.attributeFilter,['lang']);
 unmount();assert.equal(disconnected,true);
 console.log('Study-design UI double: missing, failed, locale, all documented, reset and observer lifecycle passed');

const availabilityExample={total:'6',paired:'3',full:'6',matched:'3',augmented:'4'};
const a=availabilityReview(availabilityExample);
assert.deepEqual(a,{status:'ok',coverage:.5,full:6,matched:3,augmented:4,naive:-2,delta:1,selection:-3,excluded:9});
assert.match(availabilityText(a,'fr').join(' '),/Le signe s’inverse/);
assert.match(availabilityText(a,'en').join(' '),/sign reverses/);
assert.equal(availabilityReview({...availabilityExample,paired:'0'}).status,'invalid');
assert.equal(availabilityReview({...availabilityExample,paired:'7'}).status,'invalid');
assert.equal(availabilityReview({...availabilityExample,paired:'3.5'}).status,'invalid');
assert.equal(availabilityReview({...availabilityExample,full:'0x6'}).status,'invalid');
assert.equal(availabilityReview({...availabilityExample,full:'-1'}).status,'invalid');
assert.equal(availabilityReview({...availabilityExample,full:'1'}).status,'inconsistent');
assert.equal(availabilityReview({...availabilityExample,paired:'6'}).status,'inconsistent');
assert.equal(availabilityReview({...availabilityExample,augmented:''}).status,'missing');
assert.equal(availabilityReview({...availabilityExample,augmented:'3,5'}).delta,.5);
assert.equal(availabilityReview({...availabilityExample,paired:'6',full:'3'}).excluded,null);
console.log('Aggregate availability review: 13 assertions passed');
