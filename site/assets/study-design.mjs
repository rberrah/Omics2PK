// Educational study-design triage, not a validated research or clinical analyzer.
// Answers stay in memory; optional local text export only. No free-text, identifiers, uploads, storage or network.
export const checks=[
  {
    "id": "target",
    "evidenceFr": "Fiche de cible versionnée : définition, unité, méthode de mesure, moment de prédiction et usage prévu ; gelée avant comparaison.",
    "evidenceEn": "Versioned target specification: definition, unit, measurement method, prediction time and intended use; frozen before comparison.",
    "fr": "Fixer la cible (p. ex. AUC ou clairance), ses unités, son mode de mesure et le moment de prédiction avant tout choix de modèle.",
    "en": "Prespecify the target (e.g. AUC or clearance), its units, measurement method and prediction time before model selection."
  },
  {
    "id": "timing",
    "evidenceFr": "Table de disponibilité par variable : instant de prélèvement, délai analytique et instant de décision ; aucune information future dans les prédicteurs.",
    "evidenceEn": "Predictor-availability table: sampling time, assay turnaround and decision time; no future information among predictors.",
    "fr": "Pour une prédiction a priori, exclure les omiques post-dose et toute information future ; une autre temporalité exige une question distincte.",
    "en": "For a priori prediction, exclude post-dose omics and future information; a different time point requires a separate question."
  },
  {
    "id": "alignment",
    "evidenceFr": "Diagramme d’appariement et tableau agrégé des inclusions/exclusions : personnes, visites, doublons, fenêtres temporelles, données manquantes.",
    "evidenceEn": "Matching diagram and aggregate inclusion/exclusion table: people, visits, duplicates, time windows and missing data.",
    "fr": "Vérifier les identifiants et fenêtres temporelles, les doublons et les appariements avant de construire la matrice d’analyse.",
    "en": "Verify identifiers and time windows, duplicates and matching before building the analysis matrix."
  },
  {
    "id": "baseline",
    "evidenceFr": "Spécification des deux modèles et manifeste des partitions communes : populations comparées, covariables disponibles et même critère d’erreur. Documenter les effectifs de la cohorte cible évaluée et de la sous-cohorte appariée, les motifs de disponibilité et la MAE de référence dans chacune.",
    "evidenceEn": "Specifications of both models and a shared split manifest: compared populations, available covariates and identical error metric. Document the evaluated target-cohort and matched-subcohort counts, reasons for availability, and baseline MAE in each.",
    "fr": "Définir une référence adaptée à la cible et aux données disponibles ; comparer sur les mêmes personnes, avec les mêmes partitions et critères.",
    "en": "Define a baseline appropriate to the target and available data; compare on the same people with the same splits and metrics."
  },
  {
    "id": "leakage",
    "evidenceFr": "Schéma de validation croisée imbriquée et journal des étapes ajustées par pli : imputation, mise à l’échelle, sélection, hyperparamètres ; test externe au réglage.",
    "evidenceEn": "Nested cross-validation diagram and fold-wise fitting log: imputation, scaling, selection, hyperparameters; evaluation fold excluded from tuning.",
    "fr": "Répéter l’imputation, la normalisation apprise, la sélection et le réglage dans les plis d’entraînement appropriés ; ne pas consulter le test pour les choisir.",
    "en": "Repeat imputation, learned scaling, selection and tuning in the appropriate training folds; do not use test data to choose them."
  },
  {
    "id": "evaluation",
    "evidenceFr": "Manifeste de partitions par personne, prédictions hors échantillon appariées, différence d’erreur avec incertitude et plan de validation externe.",
    "evidenceEn": "Person-level split manifest, paired out-of-sample predictions, error difference with uncertainty and external validation plan.",
    "fr": "Garder chaque personne dans une seule partition ; définir l’évaluation indépendante, les erreurs appariées et leur incertitude. Une validation externe reste nécessaire pour la transportabilité.",
    "en": "Keep each person in one partition; define independent evaluation, paired errors and their uncertainty. External validation remains necessary for transportability."
  }
];
// Fictional protocol: no patient data and no claim that a real analysis was run.
export const exampleAnswers=Object.freeze({
 target:'yes',timing:'yes',alignment:'unknown',baseline:'no',leakage:'no',evaluation:'no'
});
const evidenceFor=(item,lang)=>lang==='en'?item.evidenceEn:item.evidenceFr;
const evidenceLabel=lang=>lang==='en'?'Evidence to document: ':'Preuve à documenter : ';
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
// Reproducible self-review report: status labels, all six declarations, ordered actions.
export function designReport(answers={},lang='fr',fictional=false){
 lang=lang==='en'?'en':'fr';const c=copy[lang],en=lang==='en';
 const a=Object.fromEntries(checks.map(ch=>[ch.id,valid.has(answers[ch.id])?answers[ch.id]:'unknown']));
 const r=assess(a),labels=en?{yes:'Yes, declared documented',no:'No',unknown:'Not documented'}:{yes:'Oui, déclaré documenté',no:'Non',unknown:'Non renseigné'};
 const lines=[en?'Omics2PK — declared study-design review':'Omics2PK — revue déclarative du plan d’étude',
  fictional?(en?'Context: fictional training example (possibly revised).':'Contexte : exemple pédagogique fictif (éventuellement révisé).'):(en?'Context: user-declared protocol checklist.':'Contexte : liste de contrôle déclarée par l’utilisateur.'),
  en?'Scope: preparation aid, not model validation, a clinical tool or a substitute for review. No patient data included.':'Portée : aide à la préparation, ni validation du modèle, ni outil clinique, ni substitut à une revue. Aucune donnée patient incluse.',
  '',c[r.status],en?'DECLARATIONS (not independently verified)':'DÉCLARATIONS (non vérifiées indépendamment)'];
 for(const check of checks)lines.push('['+check.id+'] '+labels[a[check.id]]+' — '+check[lang]+' '+evidenceLabel(lang)+evidenceFor(check,lang));
 lines.push('',en?'PRIORITY ACTIONS':'ACTIONS PRIORITAIRES');
 for(const [ids,prefix] of [[r.failed,c.no],[r.unknown,c.unknown]])for(const id of ids)lines.push('['+id+'] '+prefix+checks.find(ch=>ch.id===id)[lang]+' '+evidenceLabel(lang)+evidenceFor(checks.find(ch=>ch.id===id),lang));
 if(!r.failed.length&&!r.unknown.length)lines.push(en?'No missing or negative declarations. Independently document the evidence, protocol versions and evaluation before interpreting results.':'Aucune déclaration manquante ou négative. Documentez indépendamment les preuves, versions du protocole et évaluation avant d’interpréter les résultats.');
 lines.push('',en?'Keep this local review with the study protocol; revise and rerun the checklist after changes. No numerical validation score.':'Conservez cette revue locale avec le protocole ; révisez et relancez la liste après modification. Aucun score numérique de validation.');
 return lines.join('\n')+'\n';
}
export function mount(root,doc=document){
 const controls=Array.from(root.querySelectorAll('[data-design-answer]'));
 const status=root.querySelector('[data-design-status]'),actions=root.querySelector('[data-design-actions]'),evidenceList=root.querySelector('[data-design-evidence-list]');
 const reset=root.querySelector('[data-design-reset]'),exportButton=root.querySelector('[data-design-export]');
 const example=root.querySelector('[data-design-example]'),scenario=root.querySelector('[data-design-scenario]');
 const readValues=()=>Object.fromEntries(controls.map(el=>[el.dataset.designAnswer,valid.has(el.value)?el.value:'unknown']));
 function render(){
  const lang=doc.documentElement.lang==='en'?'en':'fr',c=copy[lang];
  const values=readValues();
  const result=assess(values);
  status.textContent=c[result.status];
  actions.replaceChildren();
  // Known failures precede unresolved documentation, retaining the protocol order within each group.
  for(const [ids,prefix] of [[result.failed,c.no],[result.unknown,c.unknown]]){
   for(const id of ids){
    const item=checks.find(check=>check.id===id);
    const li=doc.createElement('li');
    li.dataset.designAction=id;
    li.textContent=prefix+item[lang]+' '+evidenceLabel(lang)+evidenceFor(item,lang);
    actions.append(li);
   }
  }
  actions.hidden=!result.failed.length&&!result.unknown.length;
  if(evidenceList){evidenceList.replaceChildren();for(const item of checks){const li=doc.createElement('li');li.dataset.designEvidenceItem=item.id;li.textContent=item[lang]+' '+evidenceLabel(lang)+evidenceFor(item,lang);evidenceList.append(li);}}
 }
 controls.forEach(el=>{el.value='unknown';el.addEventListener('change',render)});
 example.addEventListener('click',()=>{
  controls.forEach(el=>{el.value=exampleAnswers[el.dataset.designAnswer]});
  scenario.hidden=false;render();controls[0]?.focus();
 });
 exportButton.addEventListener('click',()=>{
  const lang=doc.documentElement.lang==='en'?'en':'fr',win=doc.defaultView;
  const url=win.URL.createObjectURL(new win.Blob([designReport(readValues(),lang,!scenario.hidden)],{type:'text/plain;charset=utf-8'}));
  const link=doc.createElement('a');link.href=url;link.download='omics2pk-study-design-'+lang+'.txt';doc.body.append(link);link.click();link.remove();win.setTimeout(()=>win.URL.revokeObjectURL(url),1000);
 });
 reset.addEventListener('click',()=>{controls.forEach(el=>{el.value='unknown'});scenario.hidden=true;render();controls[0]?.focus()});
 render();
 const observer=new MutationObserver(render);
 observer.observe(doc.documentElement,{attributes:true,attributeFilter:['lang']});
 return ()=>observer.disconnect();
}

const availabilityKeys=['total','paired','full','matched','augmented'];
const aggregateNumber=v=>{const s=String(v??'').trim();return /^\d+(?:[.,]\d+)?$/.test(s)?Number(s.replace(',','.')):NaN;};
export function availabilityReview(input){
 if(availabilityKeys.some(k=>String(input?.[k]??'').trim()===''))return {status:'missing'};
 const [total,paired,full,matched,augmented]=availabilityKeys.map(k=>aggregateNumber(input[k]));
 if(!Number.isSafeInteger(total)||!Number.isSafeInteger(paired)||total<1||paired<1||paired>total||![full,matched,augmented].every(v=>Number.isFinite(v)&&v>=0))return {status:'invalid'};
 const coverage=paired/total;
 const diff=full-coverage*matched,tol=1e-10*Math.max(1,full,matched);
 if((paired===total&&Math.abs(full-matched)>tol)||(paired<total&&diff<-tol))return {status:'inconsistent'};
 const excluded=paired===total?null:Math.max(0,diff/(1-coverage));
 if(excluded!==null&&!Number.isFinite(excluded))return {status:'invalid'};
 return {status:'ok',coverage,full,matched,augmented,naive:augmented-full,delta:augmented-matched,selection:matched-full,excluded};
}
export function availabilityText(result,lang){
 const en=lang==='en',fmt=v=>new Intl.NumberFormat(en?'en':'fr',{maximumFractionDigits:4}).format(v);
 if(result.status==='missing')return en?'Enter all five aggregate fields to compare.':'Renseignez les cinq agrégats pour comparer.';
 if(result.status==='invalid')return en?'Enter positive integer counts (paired ≤ total) and finite nonnegative MAEs. Use decimal comma or point, without thousands separators.':'Renseignez des effectifs entiers positifs (appariés ≤ total) et des MAE finies non négatives. Virgule ou point décimal, sans séparateur de milliers.';
 if(result.status==='inconsistent')return en?'The clinical MAEs are inconsistent with the counts if treated as exact. Check the populations, units and rounding before interpreting.':'Les MAE cliniques sont incompatibles avec les effectifs si elles sont prises comme exactes. Vérifiez les populations, unités et arrondis avant d’interpréter.';
 const r=result,coverage=new Intl.NumberFormat(en?'en':'fr',{style:'percent',maximumFractionDigits:1}).format(r.coverage);
 return [
 (en?'Matched coverage: ':'Couverture appariée : ')+coverage+'.',
 (en?'Matched delta MAE (augmented − clinical): ':'ΔMAE appariée (enrichi − clinique) : ')+fmt(r.delta)+'. '+(r.delta<0?(en?'Lower observed MAE.':'MAE observée plus faible.'):r.delta>0?(en?'Higher observed MAE.':'MAE observée plus élevée.'):(en?'Identical observed MAE; this is not equivalence.':'MAE observée identique ; ce n’est pas une équivalence.')),
 (en?'Clinical MAE shift (matched − all): ':'Écart de MAE clinique (appariés − tous) : ')+fmt(r.selection)+'.',
 (r.excluded===null?(en?'All evaluated people are matched.':'Tous les sujets évalués sont appariés.'):(en?'Implied clinical MAE in excluded people (if inputs exact): ':'MAE clinique déduite des sujets exclus (si valeurs exactes) : ')+fmt(r.excluded)+'.'),
 (en?'Unmatched delta MAE: ':'ΔMAE non appariée : ')+fmt(r.naive)+'. '+(r.coverage===1?(en?'Same people if the declared matching is correct.':'Mêmes sujets si l’appariement déclaré est correct.'):(en?'Do not interpret this as incremental benefit: denominators differ.':'Ne pas interpréter comme un gain incrémental : les dénominateurs diffèrent.')),
 ...(r.coverage<1&&r.naive*r.delta<0?[en?'The sign reverses after matching.':'Le signe s’inverse après appariement.']:[])
 ];
}
export function mountAvailability(root,doc=document){
 const controls=Array.from(root.querySelectorAll('[data-availability-input]')),output=root.querySelector('[data-availability-output]');
 const render=()=>{
  const result=availabilityReview(Object.fromEntries(controls.map(el=>[el.dataset.availabilityInput,el.value]))),content=availabilityText(result,doc.documentElement.lang);
  output.replaceChildren();
  if(Array.isArray(content)){for(const line of content){const p=doc.createElement('p');p.textContent=line;output.append(p);}}
  else output.textContent=content;
 };
 controls.forEach(el=>{el.value='';el.addEventListener('input',render)});
 root.querySelector('[data-availability-example]').addEventListener('click',()=>{const example={total:'6',paired:'3',full:'6',matched:'3',augmented:'4'};controls.forEach(el=>el.value=example[el.dataset.availabilityInput]);render();});
 root.querySelector('[data-availability-reset]').addEventListener('click',()=>{controls.forEach(el=>el.value='');render();controls[0]?.focus();});
 render();const observer=new MutationObserver(render);observer.observe(doc.documentElement,{attributes:true,attributeFilter:['lang']});return ()=>observer.disconnect();
}
if(typeof document!=='undefined'){
 const root=document.querySelector('[data-testid="study-design-tool"]');
 if(root)mount(root);
 const availability=document.querySelector('[data-testid="availability-review"]');
 if(availability)mountAvailability(availability);
}
