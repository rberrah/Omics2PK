import assert from 'node:assert/strict';
import {checks,assess,mount} from '../assets/study-design.mjs';
let n=0;
for(let i=0;i<3**checks.length;i++){
 let x=i;const a={};
 for(const c of checks){a[c.id]=['unknown','no','yes'][x%3];x=Math.floor(x/3)}
 const result=assess(a);
 assert.deepEqual(result.failed,checks.filter(c=>a[c.id]==='no').map(c=>c.id));
 assert.deepEqual(result.unknown,checks.filter(c=>a[c.id]==='unknown').map(c=>c.id));
 assert.equal(result.status,result.failed.length?'revise':result.unknown.length?'incomplete':'documented');
 n++;
}
assert.equal(assess({target:'invalid'}).unknown.length,checks.length);
assert.equal(assess().status,'incomplete');
assert.equal(new Set(checks.map(c=>c.id)).size,checks.length);
for(const c of checks)assert.ok(c.fr&&c.en&&c.fr!==c.en);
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
 const reset={addEventListener(k,fn){this.click=fn}};
 const doc={documentElement:{lang:'fr'},createElement(){return {textContent:''}}};
 const root={querySelectorAll(){return controls},querySelector(s){return {'[data-design-status]':status,'[data-design-actions]':actions,'[data-design-reset]':reset}[s]}};
 const unmount=mount(root,doc);
 assert.equal(actions.children.length,6);
 assert.ok(status.textContent.includes('Informations manquantes'));
 controls[1].value='no';controls[1].events.change();
 assert.ok(status.textContent.includes('corrigé'));
 assert.ok(actions.children[1].textContent.includes('post-dose'));
 doc.documentElement.lang='en';observerCallback();
 assert.ok(status.textContent.includes('Revise'));
 assert.ok(actions.children[1].textContent.startsWith('To revise:'));
 assert.equal(controls[1].value,'no');
 for(const control of controls){control.value='yes';control.events.change()}
 assert.equal(actions.hidden,true);
 assert.ok(status.textContent.includes('neither model validity nor predictive gain'));
 reset.click();
 assert.equal(actions.children.length,6);
 assert.equal(controls[0].focused,true);
 assert.ok(controls.every(c=>c.value==='unknown'));
 assert.deepEqual(observed.attributeFilter,['lang']);
 unmount();assert.equal(disconnected,true);
 console.log('Study-design UI double: missing, failed, locale, all documented, reset and observer lifecycle passed');
