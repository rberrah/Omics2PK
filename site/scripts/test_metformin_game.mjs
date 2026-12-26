import assert from 'node:assert/strict';
import {simulate} from '../assets/metformin-simulation.mjs';
import {restore,choose,view,justify,run,validate,reveal,advance,back,canAdvance,results,resetProgress,lossRows,lossMetrics,lossCapDecision} from '../assets/metformin-game.mjs';
let n=0;const ck=(a,b)=>{assert.deepEqual(a,b);n++};const ok=a=>{assert.ok(a);n++};
for(const target of ['auc','clr','glucose'])for(const baseline of ['clinical','mean'])for(const fold of ['local','all'])for(const timing of ['predose','postdose'])for(const signal of ['null','present'])for(const preprocess of ['scaled','raw']){
 const plan={target,baseline,fold,timing,signal,preprocess},r=simulate(plan);
 ck(r,simulate(plan));
 ck(r.cv.n,32);ok(Number.isInteger(r.selected)&&r.selected>=0&&r.selected<(timing==='postdose'?97:96));ok(r.selectionStability>=0&&r.selectionStability<=32);if(fold==='all')ck(r.selectionStability,32);ck(r.external===null,r.selected===96);ok(r.postdoseFolds>=0&&r.postdoseFolds<=32);if(timing==='predose')ck(r.postdoseFolds,0);
 if(r.external)ck(r.external.n,96);
 for(const v of [r.cv,r.external].filter(Boolean)){
  ok(v.mae.every(Number.isFinite)&&v.rmse.every(Number.isFinite)&&Number.isFinite(v.delta));
  ok(v.interval[0]<=v.interval[1]);
  ok(Math.abs(v.delta-(v.mae[1]-v.mae[0]))<1e-10);
  ok(v.rmse.every((x,j)=>x+1e-10>=v.mae[j]));
 }
 const closed=simulate({...plan,independent:false});ck(closed.external,null);ck(closed.cv,r.cv);
}
ck(lossRows,[[6,1],[6,1],[6,1],[6,16]]);
const [lc,la]=lossMetrics();ck(lc,{mae:6,rmse:6,max:6});ck(la.mae,4.75);ck(la.rmse,Math.sqrt(259/4));ck(la.max,16);ok(la.mae<lc.mae&&la.rmse>lc.rmse);
ck(lossCapDecision(10),{cap:10,exceed:[0,1],selected:'clinical'});
ck(lossCapDecision(5),{cap:5,exceed:[4,1],selected:'none'});
ck(lossCapDecision(6),{cap:6,exceed:[0,1],selected:'clinical'});
ck(lossCapDecision(16),{cap:16,exceed:[0,0],selected:'augmented'});
ck(lossCapDecision(1,[[1,1]]),{cap:1,exceed:[0,0],selected:'tie'});
assert.throws(()=>lossCapDecision(-1),RangeError);n++;
function solveLoss(s){return choose(choose(choose(s,'lossMae','augmented'),'lossRmse','clinical'),'lossConstraint','clinical-none')}
const global=simulate({fold:'all'}),local=simulate({fold:'local'}),signal=simulate({signal:'present'});
ok(global.cv.delta<0&&global.external.delta>0);
ok(local.cv.delta>global.cv.delta);ck(local.external,global.external);
ok(signal.external.delta<0&&signal.selected===0);
const rawSignal=simulate({signal:'present',preprocess:'raw'});ok(rawSignal.selected!==signal.selected);ok(rawSignal.external.delta>signal.external.delta);ok(rawSignal.selectionStability<signal.selectionStability);
const screened=simulate({signal:'present',preprocess:'raw',timing:'postdose'});ok(screened.selected<96&&screened.external!==null);ck(screened.postdoseFolds,0);
let s=restore(null);ck(s.step,0);ck(canAdvance(s),false);
s=choose(s,'target','glucose');s=advance(s);ck(s.step,1);
s=choose(s,'timing','postdose');s=advance(s);ck(s.step,2);
s=choose(s,'baseline','mean');s=choose(s,'preprocess','scaled');s=choose(s,'fold','all');ck(canAdvance(s),false);
s=choose(s,'signal','null');s=advance(s);ck(s.step,3);
ck(s.ran,false);ck(reveal(s),s);ck(validate(s),s);
s=run(s);ck(s.ran,true);ck(results(s).external,null);ck(s.validated,false);ck(canAdvance(s),false);
s=validate(s);ck(s.validated,true);ck(s.testAttempted,true);ck(s.replay,false);ck(s.history.length,1);ck(results(s).external,null);
s=reveal(s);ck(s.revealed,true);ck(canAdvance(s),false);s=view(s,'auc');ck(canAdvance(s),false);s=view(s,'auc');ck(canAdvance(s),false);s=view(s,'clr');ck(canAdvance(s),true);
s=advance(s);ck(s.step,4);s=justify(s,'AUC : intervalle traversant zéro.');ck(s.justification,'AUC : intervalle traversant zéro.');ck(justify(s,'x'.repeat(1300)).justification.length,1200);s=choose(s,'conclusion','equivalent');ck(canAdvance(s),false);
s=choose(s,'conclusion','uncertain');ck(canAdvance(s),false);s=choose(s,'aucEvidence','gain');s=choose(s,'clrEvidence','uncertain');ck(canAdvance(s),false);s=choose(s,'aucEvidence','uncertain');s=choose(s,'clrEvidence','harm');ck(canAdvance(s),false);s=choose(s,'clrEvidence','uncertain');ck(canAdvance(s),false);
ck(choose(s,'lossConstraint','clinical-none'),s);s=choose(s,'lossMae','clinical');ck(canAdvance(s),false);ck(s.lossFirst,null);
s=choose(s,'lossRmse','augmented');ck(s.lossFirst,['clinical','augmented']);ck(canAdvance(s),false);
s=choose(s,'lossMae','augmented');ck(canAdvance(s),false);s=choose(s,'lossRmse','clinical');ck(canAdvance(s),false);ck(s.lossFirst,['clinical','augmented']);
for(const option of ['augmented-both','clinical-augmented','none-both']){
 s=choose(s,'lossConstraint',option);ck(canAdvance(s),false);ck(s.constraintFirst,'augmented-both');ck(restore(JSON.parse(JSON.stringify(s))),s);
}
s=choose(s,'lossConstraint','clinical-none');ck(canAdvance(s),true);ck(s.constraintFirst,'augmented-both');s=advance(s);ck(s.step,5);
const old=restore({...s,answers:{...s.answers,lossConstraint:undefined},constraintFirst:undefined});ck(old.step,4);ck(canAdvance(old),false);ck(old.constraintFirst,null);
ck(restore(JSON.parse(JSON.stringify(s))),s);
s=back(back(back(back(back(s)))));ck(s.step,0);s=choose(s,'target','auc');ck(s.ran,false);ck(s.revealed,false);ck(s.answers.conclusion,undefined);ck(s.answers.aucEvidence,undefined);ck(s.answers.clrEvidence,undefined);ck(s.answers.lossMae,undefined);ck(s.answers.lossConstraint,undefined);ck(s.lossFirst,null);ck(s.constraintFirst,null);ck(s.justification,'');ck(s.testAttempted,true);ck(s.replay,false);ck(s.history.length,1);
s=advance(s);s=choose(s,'timing','predose');s=advance(s);s=choose(s,'baseline','clinical');s=advance(s);s=run(s);s=validate(s);ck(s.history.length,2);ck(s.testAttempted,true);ck(s.replay,true);ok(results(s).external.delta>0);
s=back(s);s=choose(s,'fold','local');ck(s.history.length,2);ck(s.validated,false);ck(s.ran,false);
s=advance(s);s=validate(run(s));ck(s.history.length,3);s=reveal(s);s=view(s,'auc');s=view(s,'clr');s=advance(s);s=choose(s,'aucEvidence','uncertain');s=choose(s,'clrEvidence','uncertain');s=choose(s,'conclusion','uncertain');s=solveLoss(s);s=advance(s);ck(s.step,5);
ck(restore({step:5,answers:{target:'glucose'},history:[{target:'fake'}],ran:true,validated:true,revealed:true,seen:['auc']}).step,1);
ck(restore(null).history,[]);
const reset=resetProgress(s);ck(reset.step,0);ck(reset.history,[]);ck(reset.testAttempted,true);ck(reset.replay,false);
const freshPlan={target:'auc',timing:'predose',baseline:'clinical',preprocess:'scaled',fold:'local',signal:'null'};
const replay=validate(run(restore({...reset,step:3,answers:freshPlan})));ck(replay.testAttempted,true);ck(replay.replay,true);ck(restore(JSON.parse(JSON.stringify(replay))),replay);
const legacy=restore({step:3,answers:freshPlan,ran:true,validated:true});ck(legacy.testAttempted,true);ck(legacy.replay,true);ck(restore(null).testAttempted,false);ck(restore(replay,'review').testAttempted,false);
let r=restore(null,'review');ck(r.step,3);ck(r.revealed,true);ck(back(r).step,3);ck(run(r),r);r=view(r,'clr');ck(canAdvance(r),false);r=view(r,'auc');r=advance(r);r=choose(r,'conclusion','uncertain');ck(canAdvance(r),false);r=choose(r,'aucEvidence','uncertain');r=choose(r,'clrEvidence','uncertain');ck(canAdvance(r),false);r=solveLoss(r);r=advance(r);ck(r.step,5);ck(r.lossFirst,['augmented','clinical']);ck(r.constraintFirst,'clinical-none');ck(restore({...r,answers:{...r.answers,lossMae:undefined,lossRmse:undefined}},'review').step,4);ck(restore(r,'review'),r);ck(restore({...r,seen:['clr']},'review').step,3);ck(restore({...r,answers:{conclusion:'uncertain'}},'review').step,4);ck(restore(r).step,0);ck(r.history,[]);
console.log(n+' metformin investigation and simulation assertions passed');
