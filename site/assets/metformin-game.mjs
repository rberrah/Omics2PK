// Frozen evidence replay. No fitting, data upload, or patient records.
const keys=['target','timing','fold','conclusion'];
const options={target:['pk','glucose'],timing:['predose','postdose'],fold:['local','all'],conclusion:['gain','equivalent','uncertain']};
const correct={target:'pk',timing:'predose',fold:'local',conclusion:'uncertain'};
const stageKey=['target','timing','fold',null,'conclusion',null];
const endpoints=['auc','clr'];
export function restore(raw,mode='study'){
 const x=raw&&typeof raw==='object'?raw:{},review=mode==='review';
 const answers={};
 for(const k of keys)if(options[k].includes(x.answers?.[k]))answers[k]=x.answers[k];
 let limit=review?3:0;
 if(!review)for(const k of keys.slice(0,3)){if(answers[k]!==correct[k])break;limit++;}
 const seen=limit>=3?endpoints.filter(e=>Array.isArray(x.seen)&&x.seen.includes(e)):[];
 if(limit===3&&seen.length===2)limit=answers.conclusion===correct.conclusion?5:4;
 const min=review?3:0;
 const step=Number.isInteger(x.step)?Math.max(min,Math.min(limit,x.step)):min;
 return {mode:review?'review':'study',step,answers,seen,endpoint:seen.includes(x.endpoint)?x.endpoint:'auc'};
}
export function canAdvance(s){
 if(s.step===5)return false;
 return s.step===3?s.seen.length===2:s.answers[stageKey[s.step]]===correct[stageKey[s.step]];
}
export function choose(s,key,value){
 if(stageKey[s.step]!==key||!options[key]?.includes(value)||s.answers[key]===value)return s;
 const answers={...s.answers,[key]:value};
 for(const k of keys.slice(keys.indexOf(key)+1))delete answers[k];
 return restore({...s,answers,seen:s.step<3?[]:s.seen,endpoint:s.step<3?'auc':s.endpoint},s.mode);
}
export function view(s,endpoint){
 if(s.step!==3||!endpoints.includes(endpoint))return s;
 return restore({...s,seen:[...s.seen,endpoint],endpoint},s.mode);
}
export function advance(s){return canAdvance(s)?restore({...s,step:s.step+1},s.mode):s;}
export function back(s){return restore({...s,step:s.step-1},s.mode);}
export function mount(root,win=window){
 const panels=[...root.querySelectorAll('[data-case-stage]')],map=[...root.querySelectorAll('[data-case-map]')];
 const buttons=[...root.querySelectorAll('[data-case-choice]')],feedback=[...root.querySelectorAll('[data-case-feedback]')];
 const next=root.querySelector('[data-case-next]'),prev=root.querySelector('[data-case-back]'),reset=root.querySelector('[data-case-reset]');
 const radios=[...root.querySelectorAll('.metformin-choice')],remaining=root.querySelector('[data-case-remaining]'),review=root.querySelector('[data-case-review]');
 const storageKey=mode=>'o2pk-metformin-v2-'+mode;
 const modeFromHash=()=>win.location.hash==='#interpret-results'?'review':'study';
 const read=mode=>{try{return restore(JSON.parse(win.localStorage.getItem(storageKey(mode))||'null'),mode)}catch{return restore(null,mode)}};
 let state=read(modeFromHash());
 const render=(focus=false)=>{
  if(state.step===3)state=view(state,state.endpoint);
  panels.forEach((p,i)=>{p.hidden=i!==state.step});
  map.forEach((p,i)=>{if(i===state.step)p.setAttribute('aria-current','step');else p.removeAttribute('aria-current');p.classList.toggle('done',i<state.step&&(state.mode==='study'||i>=3))});
  buttons.forEach(b=>b.setAttribute('aria-pressed',String(state.answers[b.dataset.caseChoice]===b.dataset.value)));
  feedback.forEach(p=>{const [key,value]=p.dataset.caseFeedback.split(':');p.hidden=state.answers[key]!==value});
  radios.forEach(r=>{r.checked=r.classList.contains(state.endpoint)});
  remaining.hidden=state.seen.length===2;review.hidden=state.mode!=='review';
  next.disabled=!canAdvance(state);prev.disabled=state.step===(state.mode==='review'?3:0);
  try{win.localStorage.setItem(storageKey(state.mode),JSON.stringify(state))}catch{}
  if(focus){const h=panels[state.step].querySelector('h2');h.focus({preventScroll:true});h.scrollIntoView({block:'start'});}
 };
 buttons.forEach(b=>b.addEventListener('click',()=>{state=choose(state,b.dataset.caseChoice,b.dataset.value);render()}));
 radios.forEach(r=>r.addEventListener('change',()=>{if(r.checked){state=view(state,r.classList.contains('auc')?'auc':'clr');render()}}));
 next.addEventListener('click',()=>{state=advance(state);render(true)});
 prev.addEventListener('click',()=>{state=back(state);render(true)});
 reset.addEventListener('click',()=>{state=restore(null,state.mode);render(true)});
 win.addEventListener('hashchange',()=>{state=read(modeFromHash());render(true)});
 render();
}
if(typeof document!=='undefined'){const root=document.querySelector('[data-testid="metformin-case"]');if(root)mount(root);}
