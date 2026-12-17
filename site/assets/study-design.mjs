// Educational study-design triage, not a validated research or clinical analyzer.
// Answers stay in memory; no free-text, identifiers, uploads, storage or network.
export const checks=[
  {
    "id": "target",
    "fr": "Fixer la cible (p. ex. AUC ou clairance), ses unités, son mode de mesure et le moment de prédiction avant tout choix de modèle.",
    "en": "Prespecify the target (e.g. AUC or clearance), its units, measurement method and prediction time before model selection."
  },
  {
    "id": "timing",
    "fr": "Pour une prédiction a priori, exclure les omiques post-dose et toute information future ; une autre temporalité exige une question distincte.",
    "en": "For a priori prediction, exclude post-dose omics and future information; a different time point requires a separate question."
  },
  {
    "id": "alignment",
    "fr": "Vérifier les identifiants et fenêtres temporelles, les doublons et les appariements avant de construire la matrice d’analyse.",
    "en": "Verify identifiers and time windows, duplicates and matching before building the analysis matrix."
  },
  {
    "id": "baseline",
    "fr": "Définir une référence adaptée à la cible et aux données disponibles ; comparer sur les mêmes personnes, avec les mêmes partitions et critères.",
    "en": "Define a baseline appropriate to the target and available data; compare on the same people with the same splits and metrics."
  },
  {
    "id": "leakage",
    "fr": "Répéter l’imputation, la normalisation apprise, la sélection et le réglage dans les plis d’entraînement appropriés ; ne pas consulter le test pour les choisir.",
    "en": "Repeat imputation, learned scaling, selection and tuning in the appropriate training folds; do not use test data to choose them."
  },
  {
    "id": "evaluation",
    "fr": "Garder chaque personne dans une seule partition ; définir l’évaluation indépendante, les erreurs appariées et leur incertitude. Une validation externe reste nécessaire pour la transportabilité.",
    "en": "Keep each person in one partition; define independent evaluation, paired errors and their uncertainty. External validation remains necessary for transportability."
  }
];
// Fictional protocol: no patient data and no claim that a real analysis was run.
export const exampleAnswers=Object.freeze({
 target:'yes',timing:'yes',alignment:'unknown',baseline:'no',leakage:'no',evaluation:'no'
});
const valid=new Set(['unknown','no','yes']);
export function assess(answers={}){
 const failed=[],unknown=[];
 for(const check of checks){
  const value=answers[check.id];
  if(value==='no')failed.push(check.id);
  else if(value!=='yes')unknown.push(check.id);
 }
 return {failed,unknown,status:failed.length?'revise':unknown.length?'incomplete':'documented'};
}
const copy={
 fr:{revise:'Le plan doit être corrigé avant d’interpréter un gain omique.',incomplete:'Informations manquantes : le plan ne peut pas encore être évalué.',documented:'Les six conditions déclarées sont documentées. Cela ne démontre ni validité du modèle ni gain prédictif.',no:'À corriger : ',unknown:'À vérifier : '},
 en:{revise:'Revise the study design before interpreting an omics gain.',incomplete:'Information is missing: the design cannot yet be assessed.',documented:'All six declared conditions are documented. This establishes neither model validity nor predictive gain.',no:'To revise: ',unknown:'To verify: '}
};
export function mount(root,doc=document){
 const controls=Array.from(root.querySelectorAll('[data-design-answer]'));
 const status=root.querySelector('[data-design-status]'),actions=root.querySelector('[data-design-actions]');
 const reset=root.querySelector('[data-design-reset]');
 const example=root.querySelector('[data-design-example]'),scenario=root.querySelector('[data-design-scenario]');
 function render(){
  const lang=doc.documentElement.lang==='en'?'en':'fr',c=copy[lang];
  const values=Object.fromEntries(controls.map(el=>[el.dataset.designAnswer,valid.has(el.value)?el.value:'unknown']));
  const result=assess(values);
  status.textContent=c[result.status];
  actions.replaceChildren();
  // Known failures precede unresolved documentation, retaining the protocol order within each group.
  for(const [ids,prefix] of [[result.failed,c.no],[result.unknown,c.unknown]]){
   for(const id of ids){
    const item=checks.find(check=>check.id===id);
    const li=doc.createElement('li');
    li.dataset.designAction=id;
    li.textContent=prefix+item[lang];
    actions.append(li);
   }
  }
  actions.hidden=!result.failed.length&&!result.unknown.length;
 }
 controls.forEach(el=>{el.value='unknown';el.addEventListener('change',render)});
 example.addEventListener('click',()=>{
  controls.forEach(el=>{el.value=exampleAnswers[el.dataset.designAnswer]});
  scenario.hidden=false;render();controls[0]?.focus();
 });
 reset.addEventListener('click',()=>{controls.forEach(el=>{el.value='unknown'});scenario.hidden=true;render();controls[0]?.focus()});
 render();
 const observer=new MutationObserver(render);
 observer.observe(doc.documentElement,{attributes:true,attributeFilter:['lang']});
 return ()=>observer.disconnect();
}
if(typeof document!=='undefined'){
 const root=document.querySelector('[data-testid="study-design-tool"]');
 if(root)mount(root);
}
