import {simulate} from './metformin-simulation.mjs';
const groups=[['target'],['timing'],['primary','baseline','fold','signal'],[],['conclusion'],[]];
const options={target:['pk','glucose'],timing:['predose','postdose'],primary:['auc','clr'],baseline:['mean','clinical'],fold:['local','all'],signal:['null','present'],conclusion:['gain','equivalent','uncertain']};
const endpoints=['auc','clr'];
export function restore(raw,mode='study'){
 const x=raw&&typeof raw==='object'?raw:{},review=mode==='review',answers={};
 for(const [k,v] of Object.entries(options))if(v.includes(x.answers?.[k]))answers[k]=x.answers[k];
 let limit=review?3:0;
 if(!review)for(const group of groups.slice(0,3)){if(!group.every(k=>answers[k]))break;limit++;}
 const ran=!review&&limit>=3&&x.ran===true;
 const revealed=review||(ran&&x.revealed===true);
 const seen=revealed?endpoints.filter(e=>Array.isArray(x.seen)&&x.seen.includes(e)):[];
 if(limit===3&&revealed&&seen.length)limit=answers.conclusion==='uncertain'?5:4;
 const min=review?3:0,step=Number.isInteger(x.step)?Math.max(min,Math.min(limit,x.step)):min;
 return {mode:review?'review':'study',step,answers,ran,revealed,seen,endpoint:endpoints.includes(x.endpoint)?x.endpoint:answers.primary||'auc'};
}
export function canAdvance(s){
 if(s.step===5)return false;
 if(s.step===3)return s.revealed&&s.seen.length>0;
 if(s.step===4)return s.answers.conclusion==='uncertain';
 return groups[s.step].every(k=>s.answers[k]);
}
export function choose(s,key,value){
 if(!groups[s.step].includes(key)||!options[key]?.includes(value)||s.answers[key]===value)return s;
 const answers={...s.answers,[key]:value};
 if(s.step<4)delete answers.conclusion;
 return restore({...s,answers,ran:s.step<3?false:s.ran,revealed:s.step<3?false:s.revealed,seen:s.step<3?[]:s.seen,endpoint:key==='primary'?value:s.endpoint},s.mode);
}
export function run(s){return s.step===3&&s.mode==='study'?restore({...s,ran:true},s.mode):s;}
export function reveal(s){return s.step===3&&s.ran?restore({...s,revealed:true},s.mode):s;}
export function view(s,endpoint){return s.step===3&&s.revealed&&endpoints.includes(endpoint)?restore({...s,seen:[...s.seen,endpoint],endpoint},s.mode):s;}
export function advance(s){return canAdvance(s)?restore({...s,step:s.step+1},s.mode):s;}
export function back(s){return restore({...s,step:s.step-1},s.mode);}
export function results(s){return simulate({...s.answers,target:s.answers.primary});}
export function mount(root,win=window){
 const panels=[...root.querySelectorAll('[data-case-stage]')],map=[...root.querySelectorAll('[data-case-map]')];
 const buttons=[...root.querySelectorAll('[data-case-choice]')],feedback=[...root.querySelectorAll('[data-case-feedback]')];
 const get=q=>root.querySelector(q);
 const next=get('[data-case-next]'),prev=get('[data-case-back]'),reset=get('[data-case-reset]');
 const radios=[...root.querySelectorAll('.metformin-choice')],remaining=get('[data-case-remaining]'),review=get('[data-case-review]');
 const storageKey=mode=>'o2pk-metformin-v3-'+mode;
 const modeFromHash=()=>win.location.hash==='#interpret-results'?'review':'study';
 const read=mode=>{try{return restore(JSON.parse(win.localStorage.getItem(storageKey(mode))||'null'),mode)}catch{return restore(null,mode)}};
 let state=read(modeFromHash()),cacheKey='',cached=null;
 const bilingual=(el,fr,en)=>{el.setAttribute('data-fr',fr);el.setAttribute('data-en',en);el.textContent=root.ownerDocument.documentElement.lang==='en'?en:fr;};
 const fmt=x=>x.toFixed(3);
 const render=(focus=false)=>{
  if(state.step===3&&state.revealed)state=view(state,state.endpoint);
  panels.forEach((p,i)=>{p.hidden=i!==state.step});
  map.forEach((p,i)=>{if(i===state.step)p.setAttribute('aria-current','step');else p.removeAttribute('aria-current');p.classList.toggle('done',i<state.step&&(state.mode==='study'||i>=3))});
  buttons.forEach(b=>b.setAttribute('aria-pressed',String(state.answers[b.dataset.caseChoice]===b.dataset.value)));
  feedback.forEach(p=>{const [key,value]=p.dataset.caseFeedback.split(':');p.hidden=state.answers[key]!==value});
  radios.forEach(r=>{r.checked=r.classList.contains(state.endpoint)});
  remaining.hidden=true;review.hidden=state.mode!=='review';
  get('[data-case-simulation]').hidden=state.mode==='review';
  get('[data-case-sim-output]').hidden=!state.ran;
  get('[data-case-real]').hidden=!state.revealed;
  if(state.ran){
   const key=JSON.stringify(state.answers);if(key!==cacheKey){cached=results(state);cacheKey=key;}
   const r=cached;
   for(const [name,v] of [['cv',r.cv],['external',r.external]]){
    for(const k of ['mae','rmse','delta']){
     const el=get('[data-sim="'+name+'-'+k+'"]');
     if(v===null){bilingual(el,'Indisponible','Unavailable');continue;}
     const str=k==='delta'?fmt(v.delta)+' ['+v.interval.map(fmt).join('; ')+']':v[k].map(fmt).join(' / ');
     bilingual(el,str,str);
    }
   }
   const a=state.answers,fr=[],en=[];
   if(a.target==='glucose'){fr.push('Une AUC glycémique est une cible PD, pas une cible PK. Le calcul fictif porte ici sur la cible PK sélectionnée ; votre question initiale reste invalide.');en.push('Glucose AUC is a PD, not PK, endpoint. The fictional calculation uses your selected PK endpoint; the initial question remains invalid.');}
   if(a.fold==='all'){fr.push('La sélection globale a utilisé les résultats des 32 sujets, y compris les sujets tests : le score LOPO est contaminé.');en.push('Global selection used all 32 outcomes, including held-out people: the LOPO score is contaminated.');}
   if(a.timing==='postdose'){fr.push('Le signal post-dose est une conséquence simulée de la cible. Il est indisponible avant la dose : aucune validation prospective de cette stratégie.');en.push('The postdose signal is a simulated consequence of the target. It is unavailable before dosing: no prospective validation of this strategy.');}
   if(a.baseline==='mean'){fr.push('Une moyenne est une référence faible ; un gain ne démontre pas une valeur ajoutée sur une référence clinique.');en.push('A mean is a weak baseline; improvement does not establish added value over a clinical reference.');}
   if(r.external&&r.cv.delta<0&&r.external.delta>=0){fr.push('Le gain apparent disparaît sur les sujets indépendants.');en.push('The apparent gain disappears on independent subjects.');}
   if(r.external&&r.external.delta<0){fr.push('Le gain indépendant est possible dans ce scénario fictif ; examinez son intervalle et ne le transposez pas aux patients.');en.push('Independent improvement is possible in this fictional scenario; inspect the interval and do not extrapolate to patients.');}
   if(!fr.length){fr.push('Comparez le signe de ΔMAE et l’intervalle entre les deux évaluations.');en.push('Compare the sign and interval of ΔMAE across evaluations.');}
   bilingual(get('[data-case-sim-status]'),'Calcul reproductible sur sujets fictifs, aucune donnée clinique.','Reproducible calculation on fictional subjects, no clinical data.');
   bilingual(get('[data-case-sim-feedback]'),fr.join(' '),en.join(' '));
  }
  if(state.mode==='review')bilingual(get('[data-case-summary]'),'Relecture indépendante du benchmark réel.','Independent review of the real benchmark.');
  else {
   const a=state.answers;
   const pair=k=>{const b=buttons.find(b=>b.dataset.caseChoice===k&&b.dataset.value===a[k]);const el=b?.querySelector('[data-fr][data-en]');return [el?.getAttribute('data-fr')||a[k]||'—',el?.getAttribute('data-en')||a[k]||'—'];};
   const selected=['target','primary','timing','baseline','fold','signal'].map(pair);
   bilingual(get('[data-case-summary]'),'Votre stratégie simulée : '+selected.map(x=>x[0]).join(' · ')+'. Le benchmark réel est distinct.','Your simulated strategy: '+selected.map(x=>x[1]).join(' · ')+'. The real benchmark is separate.');
  }
  next.disabled=!canAdvance(state);prev.disabled=state.step===(state.mode==='review'?3:0);
  try{win.localStorage.setItem(storageKey(state.mode),JSON.stringify(state))}catch{}
  if(focus){const h=panels[state.step].querySelector('h2');h.focus({preventScroll:true});h.scrollIntoView({block:'start'});}
 };
 buttons.forEach(b=>b.addEventListener('click',()=>{state=choose(state,b.dataset.caseChoice,b.dataset.value);render()}));
 radios.forEach(r=>r.addEventListener('change',()=>{if(r.checked){state=view(state,r.classList.contains('auc')?'auc':'clr');render()}}));
 get('[data-case-run]').addEventListener('click',()=>{state=run(state);render()});
 get('[data-case-reveal]').addEventListener('click',()=>{state=reveal(state);render()});
 next.addEventListener('click',()=>{state=advance(state);render(true)});
 prev.addEventListener('click',()=>{state=back(state);render(true)});
 reset.addEventListener('click',()=>{state=restore(null,state.mode);render(true)});
 win.addEventListener('hashchange',()=>{state=read(modeFromHash());render(true)});
 render();
}
if(typeof document!=='undefined'){const root=document.querySelector('[data-testid="metformin-case"]');if(root)mount(root);}
