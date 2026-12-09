import assert from 'node:assert/strict';
import {checks,assess} from '../assets/study-design.mjs';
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
