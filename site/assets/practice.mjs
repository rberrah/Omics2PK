// Scoped educational practice: no data storage, upload, network or model execution.
export function mountPractice(root){
 const buttons=[...root.querySelectorAll('[data-practice-choice]')];
 const feedback=[...root.querySelectorAll('[data-practice-feedback]')];
 const reset=root.querySelector('[data-practice-reset]');
 function select(value){
  buttons.forEach(b=>b.setAttribute('aria-pressed',String(b.dataset.practiceChoice===value)));
  feedback.forEach(p=>{p.hidden=p.dataset.practiceFeedback!==value});
 }
 buttons.forEach(b=>{b.disabled=false;b.addEventListener('click',()=>select(b.dataset.practiceChoice))});
 reset.disabled=false;reset.addEventListener('click',()=>{select(null);buttons[0]?.focus()});
 select(null);
}
if(typeof document!=='undefined')document.querySelectorAll('[data-practice-case]').forEach(mountPractice);
