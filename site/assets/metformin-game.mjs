import {simulate} from './metformin-simulation.mjs';
const groups=[['target'],['timing'],['baseline','preprocess','fold','signal'],[],['aucEvidence','clrEvidence','lossMae','lossRmse','lossConstraint','conclusion'],[]];
const options={target:['auc','clr','glucose'],timing:['predose','postdose'],baseline:['mean','clinical'],preprocess:['scaled','raw'],fold:['local','all'],signal:['null','present'],aucEvidence:['gain','uncertain','harm'],clrEvidence:['gain','uncertain','harm'],conclusion:['gain','equivalent','uncertain'],lossMae:['clinical','augmented'],lossRmse:['clinical','augmented'],lossConstraint:['clinical-none','augmented-both','clinical-augmented','none-both']};
const endpoints=['auc','clr'];
// Separate fictional decision case; never derived from the clinical benchmark.
export const lossRows=Object.freeze([[6,1],[6,1],[6,1],[6,16]].map(Object.freeze));
export function lossMetrics(rows=lossRows){
 return [0,1].map(j=>{
  const e=rows.map(row=>row[j]);
  return {mae:e.reduce((a,b)=>a+b,0)/e.length,rmse:Math.sqrt(e.reduce((a,b)=>a+b*b,0)/e.length),max:Math.max(...e)};
 });
}
// A fictional operational constraint: every observed absolute error must be <= cap.
// This is an observed test-set rule, not a population guarantee or a clinical margin.
export function lossCapDecision(cap,rows=lossRows){
 if(!Number.isFinite(cap)||cap<0)throw new RangeError('Invalid error cap');
 const metrics=lossMetrics(rows),exceed=[0,1].map(j=>rows.filter(r=>r[j]>cap).length);
 const eligible=[0,1].filter(j=>exceed[j]===0);
 const selected=eligible.length===0?'none':eligible.length===2&&metrics[0].mae===metrics[1].mae?'tie':eligible.sort((a,b)=>metrics[a].mae-metrics[b].mae)[0]===0?'clinical':'augmented';
 return {cap,exceed,selected};
}
const bothLoss=a=>Boolean(a.lossMae&&a.lossRmse);
const correctConstraint=a=>a.lossConstraint==='clinical-none';
const correctLoss=a=>a.lossMae==='augmented'&&a.lossRmse==='clinical';
const completeEvidence=a=>a.aucEvidence==='uncertain'&&a.clrEvidence==='uncertain'&&a.conclusion==='uncertain'&&correctLoss(a)&&correctConstraint(a);
const planKeys=['target','timing','baseline','preprocess','fold','signal'];
const planOf=a=>Object.fromEntries(planKeys.map(k=>[k,a[k]]));
const planId=a=>JSON.stringify(planOf(a));
const validPlan=a=>a&&planKeys.every(k=>options[k].includes(a[k]));
export function restore(raw,mode='study'){
 const x=raw&&typeof raw==='object'?raw:{},review=mode==='review',answers={};
 for(const [k,v] of Object.entries(options))if(v.includes(x.answers?.[k]))answers[k]=x.answers[k];
 let limit=review?3:0;
 if(!review)for(const group of groups.slice(0,3)){if(!group.every(k=>answers[k]))break;limit++;}
 const ran=!review&&limit>=3&&x.ran===true;
 const validated=ran&&x.validated===true;
 const revealed=review||(validated&&x.revealed===true);
 const history=review?[]:(Array.isArray(x.history)?x.history.filter(validPlan).map(planOf).slice(-8):[]);
 // The simulator regenerates the same seeded test subjects. Even a failed validation
 // attempt is conservatively remembered; older saves cannot establish first exposure.
 const testAttempted=!review&&(x.testAttempted===true||validated||history.length>0);
 const replay=validated&&(typeof x.replay==='boolean'?x.replay:true);
 const seen=revealed?endpoints.filter(e=>Array.isArray(x.seen)&&x.seen.includes(e)):[];
 if(limit===3&&revealed&&seen.length===endpoints.length)limit=completeEvidence(answers)?5:4;
 const lossFirst=revealed&&bothLoss(answers)&&Array.isArray(x.lossFirst)&&x.lossFirst.length===2&&x.lossFirst.every(v=>options.lossMae.includes(v))?x.lossFirst.slice():null;
 const constraintFirst=revealed&&bothLoss(answers)&&answers.lossConstraint&&options.lossConstraint.includes(x.constraintFirst)?x.constraintFirst:null;
 const min=review?3:0,step=Number.isInteger(x.step)?Math.max(min,Math.min(limit,x.step)):min;
 return {mode:review?'review':'study',step,answers,ran,validated,revealed,history,seen,testAttempted,replay,lossFirst,constraintFirst,justification:typeof x.justification==='string'&&revealed?x.justification.slice(0,1200):'',endpoint:endpoints.includes(x.endpoint)?x.endpoint:(answers.target==='clr'?'clr':'auc')};
}
export function canAdvance(s){
 if(s.step===5)return false;
 if(s.step===3)return s.revealed&&s.seen.length===endpoints.length;
 if(s.step===4)return completeEvidence(s.answers);
 return groups[s.step].every(k=>s.answers[k]);
}
export function choose(s,key,value){
 if(!groups[s.step].includes(key)||!options[key]?.includes(value)||s.answers[key]===value||(key==='lossConstraint'&&!bothLoss(s.answers)))return s;
 const answers={...s.answers,[key]:value};
 if(s.step<4)for(const k of groups[4])delete answers[k];
 const lossFirst=s.step<3?null:(s.lossFirst||(bothLoss(answers)?[answers.lossMae,answers.lossRmse]:null));
 const constraintFirst=s.step<3?null:(s.constraintFirst||(key==='lossConstraint'?value:null));
 return restore({...s,answers,lossFirst,constraintFirst,ran:s.step<3?false:s.ran,validated:s.step<3?false:s.validated,replay:s.step<3?false:s.replay,revealed:s.step<3?false:s.revealed,seen:s.step<3?[]:s.seen,justification:s.step<3?'':s.justification,endpoint:key==='target'?(value==='clr'?'clr':'auc'):s.endpoint},s.mode);
}
export function justify(s,text){return s.step===4&&typeof text==='string'?restore({...s,justification:text.slice(0,1200)},s.mode):s;}
export function run(s){return s.step===3&&s.mode==='study'?restore({...s,ran:true},s.mode):s;}
export function validate(s){if(s.step!==3||!s.ran||s.validated)return s;const plan=planOf(s.answers);return restore({...s,validated:true,testAttempted:true,replay:s.testAttempted,history:[...s.history.filter(a=>planId(a)!==planId(plan)),plan]},s.mode);}
export function reveal(s){return s.step===3&&s.validated?restore({...s,revealed:true},s.mode):s;}
export function view(s,endpoint){return s.step===3&&s.revealed&&endpoints.includes(endpoint)?restore({...s,seen:[...s.seen,endpoint],endpoint},s.mode):s;}
export function advance(s){return canAdvance(s)?restore({...s,step:s.step+1},s.mode):s;}
export function back(s){return restore({...s,step:s.step-1},s.mode);}
export function results(s){return simulate({...s.answers,independent:s.validated});}
export function resetProgress(s){return restore({testAttempted:s.testAttempted},s.mode);}
export function mount(root,win=window){
 const panels=[...root.querySelectorAll('[data-case-stage]')],map=[...root.querySelectorAll('[data-case-map]')];
 const buttons=[...root.querySelectorAll('[data-case-choice]')],feedback=[...root.querySelectorAll('[data-case-feedback]')];
 const get=q=>root.querySelector(q);
 const justification=get('[data-case-justification]');
 const next=get('[data-case-next]'),prev=get('[data-case-back]'),reset=get('[data-case-reset]');
 const radios=[...root.querySelectorAll('.metformin-choice')],remaining=get('[data-case-remaining]'),review=get('[data-case-review]');
 const storageKey=mode=>'o2pk-metformin-v4-'+mode;
 const modeFromHash=()=>win.location.hash==='#interpret-results'?'review':'study';
 const attemptKey='o2pk-metformin-test-attempted-v1';
 const read=mode=>{let raw=null,attempted=false;try{attempted=mode==='study'&&win.localStorage.getItem(attemptKey)==='1'}catch{}try{raw=JSON.parse(win.localStorage.getItem(storageKey(mode))||'null')}catch{}const saved=restore(raw,mode);return attempted?restore({...saved,testAttempted:true},mode):saved};
 let state=read(modeFromHash()),cacheKey='',cached=null;
 const bilingual=(el,fr,en)=>{el.setAttribute('data-fr',fr);el.setAttribute('data-en',en);el.textContent=root.ownerDocument.documentElement.lang==='en'?en:fr;};
 const fmt=x=>x.toFixed(3);
 const pair=(a,k)=>{const b=buttons.find(b=>b.dataset.caseChoice===k&&b.dataset.value===a[k]);const el=b?.querySelector('[data-fr][data-en]');return [el?.getAttribute('data-fr')||a[k]||'—',el?.getAttribute('data-en')||a[k]||'—'];};
 const planLabel=a=>[0,1].map(i=>planKeys.map(k=>pair(a,k)[i]).join(' · '));
 const historyCache=new Map();
 const loss=lossMetrics(),lossBody=get('[data-loss-rows]');
 lossRows.forEach((row,i)=>{
  const tr=root.ownerDocument.createElement('tr');
  const label=root.ownerDocument.createElement('th');label.scope='row';label.textContent=String(i+1);tr.append(label);
  row.forEach(value=>{const cell=root.ownerDocument.createElement('td');cell.textContent=String(value);tr.append(cell)});lossBody.append(tr);
 });
 const metricFR=x=>x.toFixed(2).replace('.',','),metricEN=x=>x.toFixed(2);
 const displayLoss=(i,k)=>{const x=loss[i][k];bilingual(get('[data-loss-value="'+i+'-'+k+'"]'),metricFR(x),metricEN(x));};
 for(let i=0;i<2;i++)for(const k of ['mae','rmse','max'])displayLoss(i,k);
 const focusReadout=el=>{el.focus({preventScroll:true});el.scrollIntoView({block:'start',behavior:'instant'});};
 const render=(focus=false)=>{
  if(state.step===3&&state.revealed)state=view(state,state.endpoint);
  panels.forEach((p,i)=>{p.hidden=i!==state.step});
  map.forEach((p,i)=>{if(i===state.step)p.setAttribute('aria-current','step');else p.removeAttribute('aria-current');p.classList.toggle('done',i<state.step&&(state.mode==='study'||i>=3))});
  buttons.forEach(b=>b.setAttribute('aria-pressed',String(state.answers[b.dataset.caseChoice]===b.dataset.value)));
  feedback.forEach(p=>{const [key,value]=p.dataset.caseFeedback.split(':');p.hidden=state.answers[key]!==value||(key.startsWith('loss')&&!bothLoss(state.answers))});
  const lossReady=bothLoss(state.answers);
  get('[data-loss-result]').hidden=!lossReady;
  get('[data-loss-cap-mission]').hidden=!lossReady;
  const constraintReady=lossReady&&Boolean(state.answers.lossConstraint);
  get('[data-loss-cap-result]').hidden=!constraintReady;
  if(constraintReady){
   for(const cap of [10,5]){
    const r=lossCapDecision(cap);
    for(let i=0;i<2;i++)get('[data-loss-cap="'+cap+'-'+i+'"]').textContent=r.exceed[i]+'/'+lossRows.length;
   }
   const first=state.constraintFirst||state.answers.lossConstraint;
   bilingual(get('[data-loss-cap-report]'),'Contrainte fictive : à 10, référence clinique ; à 5, aucun modèle admissible. '+(first==='clinical-none'?'Choix initial correct.':'Choix initial révisé.')+' Le respect de la limite sur quatre personnes ne garantit pas les erreurs futures.','Fictional cap: at 10, clinical baseline; at 5, neither model eligible. '+(first==='clinical-none'?'Initial choice correct.':'Initial choice revised.')+' Meeting a cap on four people does not guarantee future errors.');
  }
  if(lossReady){
   const f=state.lossFirst||[state.answers.lossMae,state.answers.lossRmse];
   const corrected=Number(f[0]!=='augmented')+Number(f[1]!=='clinical');
   const a=state.answers,mae=loss[a.lossMae==='clinical'?0:1].mae,rmse=loss[a.lossRmse==='clinical'?0:1].rmse;
   bilingual(get('[data-loss-selected]'),'Votre choix : MAE '+metricFR(mae)+' ; RMSE '+metricFR(rmse)+' (unités fictives).','Your choice: MAE '+metricEN(mae)+'; RMSE '+metricEN(rmse)+' (fictional units).');
   bilingual(get('[data-loss-report]'),'Arbitrage fictif : modèle enrichi pour minimiser la MAE (4,75 contre 6,00), référence clinique pour minimiser la RMSE (6,00 contre '+metricFR(loss[1].rmse)+'). '+(corrected?'Choix initiaux à corriger : '+corrected+'/2.':'Deux choix initiaux corrects.')+' Ces résultats ne sont pas ceux de Rotroff et ne constituent pas une indication clinique.','Fictional trade-off: augmented model to minimize MAE (4.75 versus 6.00), clinical baseline to minimize RMSE (6.00 versus '+metricEN(loss[1].rmse)+'). '+(corrected?'Initial choices requiring revision: '+corrected+'/2.':'Both initial choices correct.')+' These are not Rotroff results and are not a clinical recommendation.');
  }
  radios.forEach(r=>{r.checked=r.classList.contains(state.endpoint)});
  remaining.hidden=!state.revealed;review.hidden=state.mode!=='review';
  const missing=endpoints.filter(e=>!state.seen.includes(e));
  const names=missing.map(e=>e==='auc'?'AUC':'CLr').join(' / ');
  bilingual(remaining,missing.length?'Résultat à consulter avant la conclusion : '+names+'.':'Deux critères consultés : comparez maintenant leur différence de MAE et leur incertitude.',missing.length?'Result to inspect before concluding: '+names+'.':'Both endpoints inspected: now compare their MAE differences and uncertainty.');
  get('[data-case-simulation]').hidden=state.mode==='review';
  get('[data-case-sim-output]').hidden=!state.ran;
  get('[data-case-real]').hidden=!state.revealed;
  get('[data-case-reveal]').hidden=!state.validated;
  get('[data-case-validate]').disabled=state.validated;
  get('[data-case-run]').disabled=state.ran;
  if(state.ran){
   const key=planId(state.answers)+state.validated;if(key!==cacheKey){cached=results(state);cacheKey=key;}
   const r=cached;
   for(const [name,v] of [['cv',r.cv],['external',r.external]]){
    for(const k of ['mae','rmse','delta']){
     const el=get('[data-sim="'+name+'-'+k+'"]');
     if(name==='external'&&!state.validated){bilingual(el,'Non ouverte','Not opened');continue;}
     if(v===null){bilingual(el,'Indisponible','Unavailable');continue;}
     const str=k==='delta'?fmt(v.delta)+' ['+v.interval.map(fmt).join('; ')+']':v[k].map(fmt).join(' / ');
     bilingual(el,str,str);
    }
   }
   const displayed=[r.cv,r.external].filter(Boolean);
   const bound=Math.max(.1,...displayed.flatMap(v=>[Math.abs(v.delta),...v.interval.map(Math.abs)]))*1.12;
   const pos=x=>50+50*x/bound;
   get('[data-case-plot-min]').textContent='−'+fmt(bound);get('[data-case-plot-max]').textContent='+'+fmt(bound);
   for(const [name,v] of [['cv',r.cv],['external',r.external]]){
    const row=get('[data-case-plot-row="'+name+'"]');row.hidden=!v;
    if(v){const line=row.querySelector('.ci-line'),dot=row.querySelector('.ci-dot');line.style.left=pos(v.interval[0])+'%';line.style.width=(pos(v.interval[1])-pos(v.interval[0]))+'%';dot.style.left=pos(v.delta)+'%';}
   }
   const a=state.answers,fr=[],en=[];
   if(a.target==='glucose'){fr.push('Une AUC glycémique est une cible PD, pas une cible PK. Le calcul porte sur une réponse fictive distincte : même une bonne prédiction ne répond pas à la question PK.');en.push('Glucose AUC is a PD, not PK, endpoint. The calculation uses a distinct fictional response: even good prediction does not answer the PK question.');}
   if(a.preprocess==='raw'){fr.push('La covariance et la pénalisation dépendent de l’échelle : une intensité très variable peut dominer la sélection sans être plus informative. Comparez au centrage-réduction.');en.push('Covariance and penalization depend on scale: a high-variance intensity can dominate selection without being more informative. Compare with centering and scaling.');}
   if(a.fold==='all'){fr.push('La sélection globale a utilisé les résultats des 32 sujets, y compris les sujets tests : le score LOPO est contaminé.');en.push('Global selection used all 32 outcomes, including held-out people: the LOPO score is contaminated.');}
   if(a.timing==='postdose'){
    fr.push('La sélection a autorisé un signal post-dose dérivé de la cible. Il a été retenu dans '+r.postdoseFolds+'/32 plis.'+(r.postdoseFolds?' Ces prédictions ne sont pas prospectives.':' Aucun pli ne l’a retenu ici, mais la stratégie autorise une information indisponible avant la dose.'));
    en.push('Selection allowed an outcome-derived postdose signal. It was retained in '+r.postdoseFolds+'/32 folds.'+(r.postdoseFolds?' Those predictions are not prospective.':' No fold selected it here, but the strategy allows information unavailable before dosing.'));
    if(r.selected===96){fr.push('Le modèle final nécessite ce signal indisponible avant la dose : aucune validation prospective.');en.push('The final model requires this signal, unavailable before dosing: no prospective validation.');}
    else {fr.push('Le modèle final ne retient qu’un signal pré-dose : son évaluation sur le test fixe est réalisable, mais elle ne valide pas les prédictions post-dose des plis.');en.push('The final model retains only a predose signal: evaluation on the fixed test is feasible, but does not validate any postdose fold predictions.');}
   }
   if(a.baseline==='mean'){fr.push('Une moyenne est une référence faible ; un gain ne démontre pas une valeur ajoutée sur une référence clinique.');en.push('A mean is a weak baseline; improvement does not establish added value over a clinical reference.');}
   if(state.validated&&r.external&&r.cv.delta<0&&r.external.delta>=0){fr.push('Le gain apparent disparaît sur le test fixe.');en.push('The apparent gain disappears on the fixed test.');}
   if(state.validated&&r.external&&r.external.delta<0){fr.push('Une MAE plus faible est observée sur le test fixe dans ce scénario fictif ; examinez son intervalle et ne transposez pas ce résultat aux patients.');en.push('A lower MAE is observed on the fixed test in this fictional scenario; inspect its interval and do not extrapolate this result to patients.');}
   if(!fr.length){fr.push('Comparez le signe de ΔMAE et l’intervalle entre les deux évaluations.');en.push('Compare the sign and interval of ΔMAE across evaluations.');}
   bilingual(get('[data-case-sim-status]'),'Calcul reproductible sur sujets fictifs, aucune donnée clinique.','Reproducible calculation on fictional subjects, no clinical data.');
   bilingual(get('[data-case-sim-feedback]'),fr.join(' '),en.join(' '));
   const labels=planLabel(a);bilingual(get('[data-case-sim-plan]'),labels[0],labels[1]);
   const marker=r.selected===96?'B/C':'M'+String(r.selected+1).padStart(2,'0');
   const stability=r.selectionStability+'/32';
   bilingual(get('[data-case-signature]'),'Signature fictive sur le développement complet : '+marker+'. Retrouvée dans '+stability+' plis'+(a.fold==='all'?' (imposée globalement, ce n’est pas une preuve de stabilité).':'.'),'Fictional signature on full development data: '+marker+'. Recovered in '+stability+' folds'+(a.fold==='all'?' (globally imposed, not evidence of stability).':'.'));
   const validationNote=get('[data-case-validation-note]');
   if(state.replay||(!state.validated&&state.testAttempted))bilingual(validationNote,'Analyse de sensibilité : le test fixe de 96 sujets a déjà été sollicité (ou une ancienne session indique une tentative). Une nouvelle ouverture ne constitue pas une validation indépendante supplémentaire.','Sensitivity analysis: the fixed 96-person test has already been requested (or a legacy session records an attempt). Opening it again does not constitute additional independent validation.');
   else if(state.validated)bilingual(validationNote,'Stratégie gelée pour cette expérience. Toute révision après ouverture est une analyse de sensibilité.','Strategy frozen for this experiment. Any revision after opening is a sensitivity analysis.');
   else bilingual(validationNote,'Évaluez le développement, puis gelez votre stratégie avant de consulter la validation indépendante.','Evaluate development, then freeze your strategy before opening independent validation.');
  }
  const history=get('[data-case-history]'),body=get('[data-case-history-rows]');
  history.hidden=!state.history.length;body.replaceChildren();
  for(const plan of state.history){
   const id=planId(plan);if(!historyCache.has(id))historyCache.set(id,simulate(plan));
   const r=historyCache.get(id),tr=root.ownerDocument.createElement('tr'),labels=planLabel(plan);
   for(const [fr,en] of [labels,[fmt(r.cv.delta),fmt(r.cv.delta)],r.external?[fmt(r.external.delta),fmt(r.external.delta)]:['Indisponible','Unavailable']]){
    const cell=root.ownerDocument.createElement('td');bilingual(cell,fr,en);tr.append(cell);
   }
   body.append(tr);
  }
  if(state.mode==='review')bilingual(get('[data-case-summary]'),'Relecture indépendante du benchmark réel.','Independent review of the real benchmark.');
  else {
   const labels=planLabel(state.answers);
   let fr='Votre stratégie simulée : '+labels[0]+'. Le benchmark réel est distinct.',en='Your simulated strategy: '+labels[1]+'. The real benchmark is separate.';
   if(state.validated&&cached){const r=cached;fr+=' ΔMAE simulé LOPO : '+fmt(r.cv.delta)+(state.replay?' ; test fixe (sensibilité) : ':' ; indépendant : ')+(r.external?fmt(r.external.delta):'indisponible')+'.';en+=' Simulated LOPO ΔMAE: '+fmt(r.cv.delta)+(state.replay?'; fixed test (sensitivity): ':'; independent: ')+(r.external?fmt(r.external.delta):'unavailable')+'.';}
   if(state.answers.target==='glucose'){fr+=' Votre cible initiale ne répond pas à la question PK.';en+=' Your initial endpoint does not answer the PK question.';}
   bilingual(get('[data-case-summary]'),fr,en);
  }
  if(justification.value!==state.justification)justification.value=state.justification;
  get('[data-case-justification-report]').hidden=!state.justification.trim();
  get('[data-case-justification-text]').textContent=state.justification;
  next.disabled=!canAdvance(state);prev.disabled=state.step===(state.mode==='review'?3:0);
  try{if(state.mode==='study'&&state.testAttempted)win.localStorage.setItem(attemptKey,'1');win.localStorage.setItem(storageKey(state.mode),JSON.stringify(state))}catch{}
  if(focus){const h=panels[state.step].querySelector('h2');h.focus({preventScroll:true});h.scrollIntoView({block:'start',behavior:'instant'});}
 };
 justification.addEventListener('input',()=>{state=justify(state,justification.value);render()});
 buttons.forEach(b=>b.addEventListener('click',()=>{state=choose(state,b.dataset.caseChoice,b.dataset.value);render()}));
 radios.forEach(r=>r.addEventListener('change',()=>{if(r.checked){state=view(state,r.classList.contains('auc')?'auc':'clr');render()}}));
 get('[data-case-run]').addEventListener('click',()=>{state=run(state);render();focusReadout(get('[data-case-sim-status]'))});
 get('[data-case-validate]').addEventListener('click',()=>{state=validate(state);render();focusReadout(get('[data-case-validation-note]'))});
 get('[data-case-reveal]').addEventListener('click',()=>{state=reveal(state);render();focusReadout(get('[data-case-real]'))});
 next.addEventListener('click',()=>{state=advance(state);render(true)});
 prev.addEventListener('click',()=>{state=back(state);render(true)});
 reset.addEventListener('click',()=>{state=resetProgress(state);render(true)});
 win.addEventListener('hashchange',()=>{state=read(modeFromHash());render(true)});
 render();
}
if(typeof document!=='undefined'){const root=document.querySelector('[data-testid="metformin-case"]');if(root)mount(root);}
