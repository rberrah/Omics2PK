import assert from 'node:assert/strict';
import {restore,choose,view,advance,back,canAdvance} from '../assets/metformin-game.mjs';
let n=0;const ck=(a,b)=>{assert.deepEqual(a,b);n++};
let s=restore(null);ck(s.step,0);ck(canAdvance(s),false);
s=choose(s,'target','glucose');ck(advance(s).step,0);s=choose(s,'target','pk');s=advance(s);ck(s.step,1);
s=choose(s,'timing','postdose');ck(advance(s).step,1);s=choose(s,'timing','predose');s=advance(s);ck(s.step,2);
s=choose(s,'fold','all');ck(advance(s).step,2);s=choose(s,'fold','local');s=advance(s);ck(s.step,3);
s=view(s,'auc');ck(advance(s).step,3);s=view(s,'clr');ck(s.seen,['auc','clr']);ck(s.endpoint,'clr');s=advance(s);ck(s.step,4);
for(const value of ['gain','equivalent']){s=choose(s,'conclusion',value);ck(advance(s).step,4)}
s=choose(s,'conclusion','uncertain');s=advance(s);ck(s.step,5);ck(restore(JSON.parse(JSON.stringify(s))).step,5);
s=back(back(back(s)));ck(s.step,2);s=choose(s,'fold','all');ck(s.seen,[]);ck(s.answers.conclusion,undefined);ck(advance(s).step,2);
ck(restore({step:5,answers:{target:'glucose'},seen:['auc','clr']}).step,0);
ck(restore({step:5,answers:{target:'pk',timing:'predose',fold:'local',conclusion:'uncertain'},seen:['auc']}).step,3);
let r=restore(null,'review');ck(r.step,3);ck(back(r).step,3);r=view(view(r,'auc'),'clr');r=advance(r);r=choose(r,'conclusion','uncertain');r=advance(r);ck(r.step,5);ck(restore(r,'review').step,5);ck(restore(r).step,0);
ck(choose(r,'target','pk'),r);ck(view(r,'auc'),r);console.log(n+' metformin journey contract assertions passed');
