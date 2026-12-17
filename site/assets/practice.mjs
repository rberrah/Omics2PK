// Scoped educational practice: no data storage, upload, network or model execution.
// One row per person; the same participants must be used for both model errors.
export function pairedResult(rows,raw){
 if(!rows.length||rows.some(row=>row.length!==2||row.some(v=>!Number.isFinite(v)||v<0)))throw new Error('Invalid paired absolute errors');
 const mean=i=>rows.reduce((sum,row)=>sum+row[i],0)/rows.length;
 const clinical=mean(0),augmented=mean(1),delta=augmented-clinical;
 const normalized=String(raw).trim().replace('−','-').replace(',','.');
 if(!/^[+-]?(?:\d+(?:\.\d+)?|\.\d+)$/.test(normalized))return 'invalid';
 const value=Number(normalized);
 if(!Number.isFinite(value))return 'invalid';
 const eq=n=>Number.isFinite(n)&&Math.abs(value-n)<1e-8;
 if(eq(delta))return 'correct';
 if(eq(-delta))return 'sign';
 if(clinical>0&&eq(delta/clinical*100))return 'percent';
 if(eq(clinical)||eq(augmented))return 'mean';
 return 'other';
}
export function mountPractice(root){
 const buttons=[...root.querySelectorAll('[data-practice-choice]')];
 const feedback=[...root.querySelectorAll('[data-practice-feedback]')];
 const reset=root.querySelector('[data-practice-reset]');
 const input=root.querySelector('[data-paired-answer]'),check=root.querySelector('[data-paired-check]');
 const outcomes=[...root.querySelectorAll('[data-paired-result]')];
 const rows=[...root.querySelectorAll('[data-pair-clinical]')].map(row=>[Number(row.dataset.pairClinical),Number(row.dataset.pairAugmented)]);
 function showCalculation(key){outcomes.forEach(p=>{p.hidden=p.dataset.pairedResult!==key})}
 if(input&&check){
  input.disabled=false;check.disabled=false;
  const calculate=()=>showCalculation(pairedResult(rows,input.value));
  check.addEventListener('click',calculate);
  input.addEventListener('keydown',e=>{if(e.key==='Enter'){e.preventDefault();calculate()}});
  input.addEventListener('input',()=>showCalculation(null));
 }
 function select(value){
  buttons.forEach(b=>b.setAttribute('aria-pressed',String(b.dataset.practiceChoice===value)));
  feedback.forEach(p=>{p.hidden=p.dataset.practiceFeedback!==value});
 }
 buttons.forEach(b=>{b.disabled=false;b.addEventListener('click',()=>select(b.dataset.practiceChoice))});
 reset.disabled=false;reset.addEventListener('click',()=>{select(null);if(input){input.value='';showCalculation(null);input.focus()}else buttons[0]?.focus()});
 select(null);
}
if(typeof document!=='undefined')document.querySelectorAll('[data-practice-case]').forEach(mountPractice);
