"""Render the Omics2PK static research portal, same editorial design as PMx Explain.

No JavaScript framework, tracking, external fonts, data upload, or clinical claims.
Static project Pages paths: /Omics2PK/{demo,guide,analyze,ecosystem,disciplines,resources}/
The legacy /learn/ route is retained as a compatibility alias for the guided course.
"""
from __future__ import annotations
import argparse
import json
from itertools import product
from html import escape
from pathlib import Path

SITE_TITLE = "Omics2PK"
PMX = "https://rberrah.github.io/pharmacometrie/"
MAIN = "https://rberrah.github.io/"
MULTIOMICS = "https://rberrah.github.io/multiomics/"
REPO = "https://github.com/rberrah/Omics2PK"
ROOT = "https://rberrah.github.io/Omics2PK/"
ECOSYSTEM = json.loads((Path(__file__).parent / "ecosystem.json").read_text(encoding="utf-8"))

def ecosystem_links():
    links=[]
    for item in ECOSYSTEM:
        url=item["url"]+("?lang=fr" if item["localized"] else "")
        link=a(url,item["fr"],item["en"],base="",external=True)
        if item["localized"]:
            link=link.replace("<a ", '<a data-ecosystem-localized="true" ',1)
        links.append(link)
    return "".join(links)


def t(fr,en, tag="span", classes=""):
    attr = (" class='"+escape(classes,quote=True)+"'") if classes else ""
    return f'<{tag}{attr} data-fr="{escape(fr,quote=True)}" data-en="{escape(en,quote=True)}">{escape(fr)}</{tag}>'

def a(path,label_fr,label_en,*,base,external=False):
    href = path if external else base+path
    ext=' target="_blank" rel="noopener noreferrer"' if external else ""
    return f'<a href="{escape(href,quote=True)}"{ext} data-fr="{escape(label_fr,quote=True)}" data-en="{escape(label_en,quote=True)}">{escape(label_fr)}</a>'


# Inline original Lucide icon SVG paths, same glyphs and sizes used by the Svelte sites.
# Decorative icons contain no interactive handler and do not require a client bundle.
LUCIDE = {
    "learn": '<path d="M12 5v16"/><path d="M20.001 19A2 2 0 0022 17V5a2 2 0 00-1.999-2L16 3.002A5 5 0 0012 5a5 5 0 00-4-2H4a2 2 0 00-2 2v12a2 2 0 001.999 2H8a5 5 0 014 2 5 5 0 014-2z"/>',
    "analyze": '<path d="M12 16v5"/><path d="M16 14.639V21"/><path d="M20 10.656V21"/><path d="m22 3-8.646 8.646a.5.5 0 0 1-.708 0L9.354 8.354a.5.5 0 0 0-.707 0L2 15"/><path d="M4 18.463V21"/><path d="M8 14.656V21"/>',
    "disciplines": '<path d="m16 6 4 14"/><path d="M12 6v14"/><path d="M8 8v12"/><path d="M4 4v16"/>',
    "resources": '<path d="m16 6 4 14"/><path d="M12 6v14"/><path d="M8 8v12"/><path d="M4 4v16"/>',
    "explore": '<path d="M3 3h7v7H3z M14 3h7v7h-7z M3 14h7v7H3z M14 14h7v7h-7z"/>',
    "down": '<path d="m6 9 6 6 6-6"/>',
}

def lucide(name, size=16):
    return (f'<svg class="lucide-icon" width="{size}" height="{size}" '
            'viewBox="0 0 24 24" fill="none" stroke="currentColor" '
            'stroke-width="2" stroke-linecap="round" stroke-linejoin="round" '
            'aria-hidden="true">' + LUCIDE[name] + '</svg>')

def nav(base,page):
    groups = [
      ("learn","Apprendre","Learn",[
         ("game/","Omics2PK Game","Omics2PK Game",False),
         ("guide/","Cours","Learn",False),
         ("practice/","Exercices","Practice",False)
      ]),
      ("explore","Explorer","Explore",[
         ("demo/","Illustrations","Explore",False)
      ]),
      ("analyze","Analyser","Analyze",[
         ("analyze/","En cours de développement","In development",False)
      ]),
      ("disciplines","Écosystème","Ecosystem",[]),
      ("resources","Ressources","Resources",[
         ("resources/","Références et documentation","References and documentation",False),
         (REPO,"Code source et rapports ↗","Source code and reports ↗",True),
         (MAIN,"Site principal ↗","Main website ↗",True)
      ])
    ]
    details=[]
    for key,fr,en,links in groups:
        inner=ecosystem_links() if key=="disciplines" else "".join(a(path,lfr,len_,base=base,external=ext) for path,lfr,len_,ext in links)
        details.append('<details class="goal" name="site-objective" data-testid="goal-'+key+'">'
          '<summary'+(' class="active"' if (page==key or (key=="learn" and page in ("guide","learn","game","practice")) or (key=="explore" and page=="demo") or (key=="disciplines" and page=="ecosystem")) else '')+'>'+lucide(key,16)
          +t(fr,en)+lucide("down",13)+'</summary><div class="goal-links">'+inner+'</div></details>')
    return ('<header class="site-header"><a class="logo" href="'+base+'" data-testid="logo-link">'
        '<span class="mark" aria-hidden="true">oP</span><span class="word">Omics<em>2PK</em></span></a>'
        '<button class="burger" type="button" aria-label="Ouvrir le menu" aria-controls="site-nav" aria-expanded="false" data-testid="nav-toggle"><span></span><span></span><span></span></button>'
        '<nav id="site-nav" aria-label="Navigation principale" data-testid="primary-nav">'
        +''.join(details)
        +'<div class="tools"><div class="language-toggle" aria-label="Language" data-testid="language-toggle">'
        '<button type="button" data-set-lang="en" aria-pressed="false">EN</button>'
        '<button type="button" data-set-lang="fr" aria-pressed="true">FR</button></div>'
        '<button type="button" class="theme-toggle" id="theme-switch" title="Thème : système" aria-label="Thème : système" data-testid="theme-toggle">'
        '<svg viewBox="0 0 24 24" aria-hidden="true" fill="none" stroke="currentColor" stroke-width="1.7" stroke-linecap="round" stroke-linejoin="round">'
        '<rect x="3" y="4" width="18" height="13" rx="2"/><path d="M8 20h8"/></svg></button></div></nav></header>')

def card(kicker,title_fr,title_en,desc_fr,desc_en,href,link_fr,link_en,*,base):
    return ('<article class="card"><div class="card-kicker">'+escape(kicker)+'</div>'
        +t(title_fr,title_en,'h3')+t(desc_fr,desc_en,'p')
        +'<div class="card-link">'+a(href,link_fr+' →',link_en+' →',base=base,external=href.startswith('http'))+'</div></article>')

def home(base):
    return (
        '<section class="hero"><p class="eyebrow">Omics2PK · integrated learning &amp; research</p>'
        +t("Des omiques à la PK : une hypothèse à tester, pas une promesse.",
           "From omics to PK: a hypothesis to test, not a promise.",'h1')
        +t("Omics2PK demande si un état moléculaire mesuré chez un individu apporte une information pharmacocinétique au-delà des covariables cliniques et pharmacogénétiques. Le site sépare volontairement la question scientifique, la méthode pour y répondre et le futur outil d’analyse.",
           "Omics2PK asks whether an individual's measured molecular state adds pharmacokinetic information beyond clinical and pharmacogenetic covariates. The site deliberately separates the scientific question, the method used to test it, and the future analysis tool.",'p','lede')
        +'<div class="cta">'+a("game/","Jouer à Omics2PK Game","Play Omics2PK Game",base=base)
        +'<a class="btn btn-outline" href="'+base+'guide/" data-fr="Suivre la démo guidée" data-en="Follow the guided demo">Suivre la démo guidée</a></div>'
        +t("Recherche exploratoire — valeur ajoutée des omiques en PK non démontrée de façon générale ; aucun modèle de dose clinique validé.",
           "Exploratory research — general added value of omics for PK is not established; no clinically validated dosing model.",'p','hero-note')+'</section>'
        +'<section class="section"><p class="eyebrow">Connected disciplines</p>'
        +t('Relier deux disciplines','Connect two disciplines','h2')
        +'<div class="cards">'
        +card('OMICS','Omics Explain / MultiOmics','Omics Explain / MultiOmics','Comprendre les matrices moléculaires, le plan d’étude et les représentations omiques.','Understand molecular matrices, study design and omics representations.',MULTIOMICS,'Étudier les omiques','Learn omics',base=base)
        +card('PK','PMx Explain','PMx Explain','Comprendre la clairance, l’exposition et les modèles de population.','Understand clearance, exposure and population models.',PMX,'Étudier la pharmacométrie','Learn pharmacometrics',base=base)
        +card('APPLICATION','Omics2PK Game','Omics2PK Game','Relier les données moléculaires à une cible PK mesurée et évaluer leur valeur ajoutée.','Link molecular data to a measured PK endpoint and evaluate added value.','game/','Commencer le parcours intégré','Start the integrated journey',base=base)
        +'</div></section>'
        +'<section class="objectives" aria-labelledby="objective-title">'+t("Par où commencer ?", "Where should I start?",'h2').replace('<h2 ', '<h2 id="objective-title" ',1)+
        '<div class="objectives-grid">'+
        a('game/','Game · prendre des décisions','Game · make decisions',base=base)+
        a('guide/','Cours · concevoir une étude','Learn · design a study',base=base)+
        a('practice/','Exercices · résoudre des problèmes','Practice · solve problems',base=base)+
        a('analyze/','Outils · en développement','Tools · in development',base=base)+
        a('demo/','Illustrations · explorer les preuves','Explore · examine the evidence',base=base)+
        '</div></section><section class="section"><p class="eyebrow">Scientific status</p>'
        +t('Ce que les données actuelles permettent déjà de dire', 'What current evidence already allows us to say','h2')
        +'<div class="cards">'
        +card('WHY · biological plausibility','ARN hépatique et activité CYP','Liver RNA and CYP activity','Sur 100 foies humains, certains transcrits CYP ajoutent un signal prédictif de l’activité enzymatique au-delà de l’âge et du sexe. Cela justifie la question biologique, pas une conclusion de PK clinique.','In 100 human livers, some CYP transcripts add predictive signal for enzyme activity beyond age and sex. This supports the biological question, not a clinical PK conclusion.','demo/#epa','Comprendre pourquoi','Understand why',base=base)
        +card('WHY · functional protein','Protéine CYP et CLint mesurée','CYP protein and measured CLint','Chez 15 donneurs hépatiques, la quantité du CYP correspondant améliore la prédiction tenue à l’écart du CLint de certains substrats en hépatocytes, mais pas de façon universelle ni en PK clinique.','In 15 human liver donors, corresponding CYP abundance improves held-donor prediction of CLint for some substrates in hepatocytes, but not universally and not in clinical PK.','demo/#wegler','Voir la preuve fonctionnelle','See the functional evidence',base=base)
        +card('WHY · phenotype vs genotype','État fonctionnel et génotype','Functional state and genotype','Chez 13 volontaires CYP3A, un phénotype fonctionnel antérieur par sonde midazolam prédit mieux la PK ultérieure que le génotype dans ce petit jeu. Ce phénotype n’est toutefois pas une omique.','In 13 CYP3A volunteers, a prior midazolam functional phenotype predicts later PK better than genotype in this small dataset. That phenotype is not an omics measurement.','demo/#jarmusch','Voir la nuance','See the nuance',base=base)
        +card('WHY · clinical reality','Métabolome pré-dose → PK metformine','Predose metabolome → metformin PK','Premier benchmark humain Omics→PK authentique du dépôt : 32 personnes avec métabolomique pré-dose et AUC/CLr mesurées. L’ajout des omiques au modèle clinique n’améliore pas clairement la prédiction.','First authentic human Omics→PK benchmark in the repository: 32 people with predose metabolomics and measured AUC/CLr. Adding omics to the clinical model does not clearly improve prediction.','demo/#metformin','Voir le résultat','See the result',base=base)
        +'</div></section><section class="resource-band">'
        +'<div>'+t('Le projet est précisément intéressant parce que la réponse reste ouverte','The project matters precisely because the answer remains open','h2')+
        t('La plausibilité biologique existe, les contrats méthodologiques sont en place, mais la supériorité prédictive des omiques sur des références cliniques et PGx doit encore être démontrée sur des cohortes adaptées et indépendantes.',
        'Biological plausibility exists and methodological contracts are in place, but predictive superiority of omics over clinical and PGx references still has to be demonstrated in suitable independent cohorts.','p')+
        '</div>'+a('guide/','Voir comment le tester','See how to test it',base=base)+'</section>'
    )

def demo(base):
    metformin=REPO+'/blob/c7c8a3b0c1b3304fc921a1c564332139d3e93750/docs/E3_REAL_METFORMIN33_PREDOSE_384_OMICS_AUC_CLR_HELDOUT_20261018.md'
    epa=REPO+'/blob/main/docs/EPA_100_LIVER_EIGHT_CYP_BONFERRONI_REAL_RESULTS_20261017.md'
    jarmusch=REPO+'/blob/main/docs/JARMUSCH14_ORIGINAL_GNPS_BIOM_TO_REAL_MIDAZOLAM_PK_20261019.md'
    wegler=REPO+'/blob/main/docs/WEGLER_SOURCE_STRUCTURE_RESULTS_20261016.md'
    return ('<section class="small-hero"><p class="eyebrow">Apprendre · Objectif / Learn · Objective</p>'
        +t('Pourquoi Omics2PK ?', 'Why Omics2PK?','h1')
        +t('La question n’est pas « peut-on entraîner un modèle avec des omiques ? », mais « un état moléculaire mesuré avant l’exposition apporte-t-il une information PK utile au-delà de ce que l’on savait déjà ? »',
           'The question is not “can we train a model using omics?” but “does molecular state measured before exposure add useful PK information beyond what was already known?”','p','lede')+'</section>'
        '<section class="scientific-question" data-testid="central-hypothesis">'
        +t('Hypothèse centrale','Central hypothesis','p','eyebrow')
        +t('Chez les mêmes individus, une représentation omique pré-dose améliore-t-elle la prédiction tenue à l’écart d’une PK réellement mesurée par rapport à une référence clinique ± pharmacogénétique ?',
           'In the same people, does a predose omics representation improve held-out prediction of genuinely measured PK compared with a clinical ± pharmacogenetic reference?','h2')
        +t('Le mot important est « améliore ». Une association moléculaire ou une belle séparation de groupes ne suffit pas.',
           'The important word is “improve”. A molecular association or visually separated groups are not enough.','p')+'</section>'
        '<section class="evidence-step" id="epa"><div class="step-number">1</div><div>'
        +t('Première raison : la biologie rend l’hypothèse plausible','First reason: biology makes the hypothesis plausible','h2')
        +t('Dans une source U.S. EPA authentique, 100 foies humains possèdent ARN qPCR et activité enzymatique mesurée chez les mêmes donneurs. Après correction conservatrice pour huit CYP, trois comparaisons restent favorables à l’ARN : CYP1A2, CYP2B6 et activité CYP3A4.',
           'In an authentic U.S. EPA source, 100 human livers have matched qPCR RNA and measured enzyme activity. After conservative correction across eight CYP endpoints, three RNA comparisons remain favorable: CYP1A2, CYP2B6 and CYP3A4 activity.','p')
        +'<table><thead><tr><th>CYP</th><th>ΔMAE RNA − age/sex</th><th>Bonferroni 99.375%</th></tr></thead>'
        '<tbody><tr><td>CYP1A2</td><td>−5.589</td><td>[−10.310, −1.087]</td></tr>'
        '<tr><td>CYP2B6</td><td>−11.757</td><td>[−20.195, −3.224]</td></tr>'
        '<tr><td>CYP3A4 activity</td><td>−337.278</td><td>[−646.051, −37.048]</td></tr></tbody></table>'
        +'<div class="takeaway"><strong>'+t('Ce que cela montre','What this shows')+'</strong>'
        +t('Un état moléculaire peut contenir de l’information fonctionnelle. Cela ne prouve ni une AUC, ni une clairance systémique, ni une meilleure dose chez un patient.','Molecular state can contain functional information. This proves neither AUC, systemic clearance nor a better patient dose.','span')+'</div>'
        +a(epa,'Rapport source et multiplicité ↗','Source and multiplicity report ↗',base=base,external=True)
        +'</div></section>'
        '<section class="evidence-step" id="wegler"><div class="step-number">2</div><div>'
        +t('Deuxième raison : une couche moléculaire proche de la fonction peut devenir prédictive','Second reason: a molecular layer close to function can become predictive','h2')
        +t('Dans la source Wegler originale, 15 mêmes donneurs hépatiques ont des quantités de CYP et un CLint mesuré pour cinq substrats, en hépatocytes humains et microsomes. Omics2PK compare, médicament par médicament, une moyenne d’entraînement à un modèle utilisant uniquement la quantité du CYP correspondant, avec un donneur entièrement tenu à l’écart.',
           'In the original Wegler source, the same 15 human liver donors have CYP abundance and measured CLint for five substrates in human hepatocytes and microsomes. Omics2PK compares, drug by drug, a training mean with a model using only the corresponding CYP abundance while holding one donor fully out.','p')
        +'<table><thead><tr><th>HH · substrat</th><th>Δ log-MAE protéine − baseline</th><th>Bootstrap descriptif 95%</th></tr></thead><tbody>'
        '<tr><td>Midazolam</td><td>−0.2724</td><td>[−0.4603, −0.1115]</td></tr>'
        '<tr><td>Oméprazole</td><td>−0.4721</td><td>[−0.7624, −0.1496]</td></tr>'
        '<tr><td>Diclofénac</td><td>−0.0905</td><td>[−0.1624, −0.0110]</td></tr>'
        '<tr><td>Bupropion</td><td>−0.0124</td><td>[−0.0589, 0.0322]</td></tr>'
        '<tr><td>Bufuralol</td><td>+0.0347</td><td>[−0.0024, 0.0794]</td></tr></tbody></table>'
        +t('Dans les microsomes, l’amélioration poolée descriptive est presque nulle (Δ log-MAE −0,0084) et les cinq intervalles par médicament traversent zéro. Le signal dépend donc du substrat et du système expérimental.',
           'In microsomes, the pooled descriptive improvement is nearly null (Δ log-MAE −0.0084), and all five drug-specific intervals cross zero. The signal therefore depends on substrate and experimental system.','p','note')
        +'<div class="takeaway"><strong>'+t('Ce que cela montre','What this shows')+'</strong>'
        +t('La quantité protéique d’un CYP peut apporter une information fonctionnelle tenue à l’écart, surtout dans les hépatocytes intacts, mais elle n’est pas un substitut universel de la clairance. Cette preuve est in vitro : elle ne démontre ni clairance systémique ni bénéfice de dose chez le patient.','CYP protein abundance can add held-out functional information, especially in intact hepatocytes, but it is not a universal clearance surrogate. This evidence is in vitro: it demonstrates neither systemic clearance nor patient dosing benefit.','span')+'</div>'
        +a(wegler,'Benchmark Wegler donneur-protéine→CLint ↗','Wegler donor protein→CLint benchmark ↗',base=base,external=True)
        +'</div></section>'
        '<section class="evidence-step" id="jarmusch"><div class="step-number">3</div><div>'
        +t('Troisième raison : le potentiel génétique et l’état fonctionnel ne sont pas la même chose','Third reason: genetic potential and functional state are not the same thing','h2')
        +t('Dans 13 volontaires avec PK CYP3A répétée, une mesure fonctionnelle antérieure par sonde midazolam est numériquement meilleure que le génotype CYP disponible pour prédire la PK ultérieure : MAE 3,09465 contre 4,19763 sur l’échelle numérique source. L’intervalle descriptif du contraste est favorable, mais n13 reste très petit.',
           'In 13 volunteers with repeated CYP3A PK, a prior midazolam functional probe is numerically better than available CYP genotype for predicting later PK: MAE 3.09465 versus 4.19763 on the source numerical scale. The descriptive contrast interval is favorable, but n13 remains very small.','p')
        +t('Le même jeu fournit aussi une vraie métabolomique plasmatique pré-dose GNPS appariée à la PK et au CYP3A4/5. Quand 6 349 features MS1 sont résumées par deux composantes PCA apprises uniquement dans chaque train, elles n’améliorent pas la référence clinique + PGx.',
           'The same study also provides genuine predose GNPS plasma metabolomics paired with PK and CYP3A4/5. When 6,349 MS1 features are summarized by two PCA components learned only within each training fold, they do not improve the clinical + PGx reference.','p')
        +'<table><thead><tr><th>Midazolam</th><th>Clinique + PGx MAE</th><th>+ MS1 PCA2 MAE</th><th>ΔMAE omique</th></tr></thead><tbody>'
        '<tr><td>Jour 1 · n=13</td><td>7.343413</td><td>9.888019</td><td>+2.544607 (worse)</td></tr>'
        '<tr><td>Jour 9 · n=12</td><td>4.601193</td><td>4.748841</td><td>+0.147648 (worse)</td></tr></tbody></table>'
        +'<div class="takeaway"><strong>'+t('Pourquoi c’est utile','Why this matters')+'</strong>'
        +t('Le phénotype fonctionnel et le génotype ne sont pas interchangeables, mais une omique pré-dose authentique n’est pas automatiquement meilleure. Ici, la représentation globale MS1 dégrade la prédiction : Omics2PK conserve ce résultat négatif au lieu de sélectionner une histoire positive.','Functional phenotype and genotype are not interchangeable, but genuine predose omics are not automatically better. Here, the global MS1 representation worsens prediction: Omics2PK retains this negative result rather than selecting a positive story.','span')+'</div>'
        +a(jarmusch,'Benchmark Jarmusch omiques + PK + PGx ↗','Jarmusch omics + PK + PGx benchmark ↗',base=base,external=True)
        +'</div></section>'
        '<section class="evidence-step" id="metformin"><div class="step-number">4</div><div>'
        +t('Quatrième raison : quand on teste enfin Omics→PK chez de vrais patients, le résultat peut être négatif','Fourth reason: when Omics→PK is finally tested in real patients, the result may be negative','h2')
        +t('Le benchmark metformine relie 32 personnes à une métabolomique pré-dose authentique de 384 variables et à deux critères PK mesurés. Les PCA, normalisations et modèles sont réappris dans chaque pli laissé de côté. Le test primaire compare clinique + omiques contre clinique seule.',
           'The metformin benchmark links 32 people to authentic 384-feature predose metabolomics and two measured PK endpoints. PCA, normalization and models are refit inside each held-out fold. The primary test compares clinical + omics with clinical alone.','p')
        +metformin_explore(base,'demo-metformin')
        +t('Les unités physiques absolues de la table source doivent encore être vérifiées ; l’interprétation porte donc sur la comparaison des erreurs, pas sur leur unité clinique. Pour l’AUC, l’intervalle descriptif de ΔMAE traverse largement zéro ; pour CLr, l’ajout omique est numériquement moins bon.',
           'Absolute physical units in the source table still require verification; interpretation therefore concerns relative prediction errors rather than clinical units. For AUC, the descriptive ΔMAE interval widely crosses zero; for CLr, adding omics is numerically worse.','p','note')
        +'<div class="takeaway"><strong>'+t('Résultat scientifique','Scientific result')+'</strong>'
        +t('La valeur ajoutée moléculaire n’est pas confirmée dans cette cohorte. C’est un résultat utile : Omics2PK doit comparer équitablement les modèles, pas produire artificiellement une histoire positive.','Molecular added value is not confirmed in this cohort. That is useful evidence: Omics2PK must compare models fairly rather than manufacture a positive story.','span')+'</div>'
        +a(metformin,'Benchmark humain original ↗','Original human benchmark ↗',base=base,external=True)
        +'</div></section>'
        '<section class="conclusion-panel" id="conclusion">'
        +t('Alors, pourquoi continuer ?', 'So why continue?','h2')
        +t('Parce que les niveaux de preuve ne donnent pas la même réponse : l’ARN peut informer l’activité enzymatique ; la protéine CYP peut prédire certains CLint in vitro ; un état fonctionnel peut différer du génotype ; mais les benchmarks cliniques Jarmusch et metformine ne démontrent pas de gain incrémental de leurs représentations omiques globales. La question Omics→PK clinique reste donc ouverte.',
           'Because the evidence levels do not give the same answer: RNA can inform enzyme activity; CYP protein can predict some in-vitro CLint endpoints; functional state can differ from genotype; but the Jarmusch and metformin clinical benchmarks do not demonstrate incremental gain from their global omics representations. The clinical Omics→PK question therefore remains open.','p')
        +'<div class="decision-flow"><span>'+t('Plausible biologiquement','Biologically plausible')+'</span><b>→</b><span>'+t('Testable proprement','Can be tested rigorously')+'</span><b>→</b><span>'+t('Pas encore démontré en général','Not yet generally established')+'</span></div>'
        +'<div class="cta">'+a('guide/','Voir comment construire le test','See how to build the test',base=base)
        +'<a class="btn btn-outline" href="'+base+'analyze/" data-fr="État du futur outil Analyze" data-en="Status of the future Analyze tool">État du futur outil Analyze</a></div>'
        +'</section>')

def guide(base):
    return ('<section class="small-hero"><p class="eyebrow">Apprendre · Démo guidée / Learn · Guided demo</p>'
        +t('Comment construire une étude Omics→PK correcte ?', 'How do you build a valid Omics→PK study?','h1')
        +t('Ce parcours suit la décision scientifique dans l’ordre. L’objectif n’est pas de choisir immédiatement un algorithme, mais d’empêcher les erreurs d’identité, de temporalité, de comparaison et de validation qui rendraient le résultat impossible à interpréter.',
           'This course follows the scientific decision in order. The goal is not to choose an algorithm immediately, but to prevent identity, timing, comparison and validation errors that would make the result uninterpretable.','p','lede')+'</section>'
        '<section class="course-map" aria-label="Course sequence">'
        '<span>1 · Question</span><b>→</b><span>2 · PK</span><b>→</b><span>3 · Temps</span><b>→</b><span>4 · Identité</span><b>→</b><span>5 · Référence</span><b>→</b><span>6 · Omique</span><b>→</b><span>7 · Validation</span><b>→</b><span>8 · Interprétation</span></section>'
        '<section class="course-step"><div class="step-number">1</div><div>'
        +t('Formuler la question avant de regarder les omiques','Define the question before looking at omics','h2')
        +t('Question recommandée : « chez des individus tenus à l’écart, l’état moléculaire mesuré avant l’exposition améliore-t-il la prédiction d’une PK réellement mesurée au-delà d’un modèle clinique ± PGx ? »',
           'Recommended question: “in held-out people, does molecular state measured before exposure improve prediction of genuinely measured PK beyond a clinical ± PGx model?”','p')
        +'<div class="do-dont"><div><strong>'+t('Correct','Correct')+'</strong>'+t('Comparaison incrémentale sur les mêmes personnes et le même critère PK.','Incremental comparison on the same people and same PK endpoint.','p')+'</div><div><strong>'+t('À éviter','Avoid')+'</strong>'+t('Chercher d’abord les variables qui corrèlent le mieux à la PK puis appeler cela validation.','Selecting the variables most correlated with PK first and then calling that validation.','p')+'</div></div>'
        +'</div></section>'
        '<section class="course-step"><div class="step-number">2</div><div>'
        +t('Choisir une vraie cible PK','Choose a genuine PK target','h2')
        +t('Une preuve clinique Omics→PK exige une observation pharmacocinétique du médicament : AUC, CL/F, clairance, Cmax ou concentrations C(t) avec dose et temps. Une activité CYP, un métabolite formé in vitro ou un score de voie sont des preuves mécanistiques intermédiaires, pas de la PK clinique.',
           'Clinical Omics→PK evidence requires a pharmacokinetic observation of the drug: AUC, CL/F, clearance, Cmax, or C(t) concentrations with dose and time. CYP activity, in-vitro metabolite formation, or a pathway score are intermediate mechanistic evidence, not clinical PK.','p')
        +'<div class="method-note"><strong>'+t('Décision','Decision')+'</strong>'+t('Critère scalaire → comparaison prédictive simple possible. Concentrations–temps → passer à un modèle longitudinal/NLME distinct.','Scalar endpoint → a simpler predictive benchmark is possible. Concentration–time data → use a distinct longitudinal/NLME model.','span')+'</div>'
        +'</div></section>'
        '<section class="course-step"><div class="step-number">3</div><div>'
        +t('Verrouiller la temporalité','Lock the temporal order','h2')
        +t('L’omique utilisée comme prédicteur doit être mesurée avant la dose ou avant le landmark PK que l’on veut prédire. Une mesure post-dose peut déjà contenir l’effet du médicament : l’utiliser comme « covariable pré-dose » crée une fuite d’information biologique.',
           'Omics used as a predictor must be measured before the dose or before the PK landmark being predicted. A post-dose assay may already contain drug effects: using it as a “predose covariate” creates biological information leakage.','p')
        +'<div class="timeline"><span>'+t('Omique pré-dose','Predose omics')+'</span><b>→</b><span>'+t('Dose index','Index dose')+'</span><b>→</b><span>'+t('PK observée','Observed PK')+'</span></div>'
        +'</div></section>'
        '<section class="course-step"><div class="step-number">4</div><div>'
        +t('Prouver que ce sont les mêmes personnes','Prove that they are the same people','h2')
        +t('Le croisement doit utiliser un identifiant biologique authentifié ou un crosswalk source vérifié. Le tri des lignes, l’ordre des fichiers ou des labels ressemblants ne sont jamais une preuve d’identité. Les réplicats techniques restent attachés à la même personne.',
           'Joining datasets requires an authenticated biological identifier or source-verified crosswalk. Row order, file order or similar labels are never proof of identity. Technical replicates remain attached to the same person.','p')
        +'</div></section>'
        '<section class="course-step"><div class="step-number">5</div><div>'
        +t('Définir la référence que les omiques doivent battre','Define the baseline omics must beat','h2')
        +t('Au minimum, utilisez les covariables cliniques pertinentes réellement disponibles. Ajoutez la pharmacogénétique seulement si elle a été véritablement mesurée. Une absence de génotype doit être déclarée ; elle ne doit jamais être remplacée par un génotype simulé ou inféré sans validation.',
           'At minimum, use genuinely available relevant clinical covariates. Add pharmacogenetics only when it was actually measured. Missing genotype must be declared; it must never be replaced by simulated or unvalidated inferred genotype.','p')
        +'<div class="decision-grid"><article><strong>Baseline A</strong>'+t('Clinique','Clinical','p')+'</article><article><strong>Baseline B</strong>'+t('Clinique + PGx authentique','Clinical + authentic PGx','p')+'</article><article><strong>Test</strong>'+t('Référence + représentation omique','Baseline + omics representation','p')+'</article></div>'
        +'</div></section>'
        '<section class="course-step"><div class="step-number">6</div><div>'
        +t('Choisir la représentation omique sans regarder le test','Choose the omics representation without peeking at the test set','h2')
        +t('Options raisonnables : variables directes régularisées, PCA apprise uniquement sur le train, score biologique fixé à l’avance, réseau/SWEET préspécifié, ou fusion multi-omique. Toute normalisation, sélection de variables, PCA, tuning ou apprentissage de score doit être réestimé dans le train de chaque pli.',
           'Reasonable options include regularized direct features, training-only PCA, a prespecified biological score, a prespecified network/SWEET representation, or multi-omics fusion. Normalization, feature selection, PCA, tuning or learned scores must be refit inside each training fold.','p')
        +'<div class="representation-row"><span>Direct</span><span>PCA</span><span>'+t('Score fixé','Fixed score')+'</span><span>SWEET / réseau</span><span>Multi-omics</span></div>'
        +'</div></section>'
        '<section class="course-step"><div class="step-number">7</div><div>'
        +t('Valider au niveau de la personne, puis du site','Validate at the person level, then the site','h2')
        +t('Toutes les mesures d’un patient restent dans le même pli. Si plusieurs centres existent, une analyse leave-one-site-out teste mieux le transfert qu’un K-fold mélangeant les centres. Une cohorte externe réellement indépendante reste l’étape la plus forte.',
           'All measurements from one patient stay in the same fold. With multiple centers, leave-one-site-out better tests transportability than K-fold mixing centers. A genuinely independent external cohort remains the strongest step.','p')
        +'<p>'+a('practice/#predose-fold','Visualiser les lignes autorisées dans un pli','Visualize eligible rows in one fold',base=base)+' · '+a('practice/#nested-tuning','Tester le choix de k en validation imbriquée','Test selection of k in nested validation',base=base)+' · '+a('practice/#weighted-tuning','Comparer la pondération des erreurs internes','Compare weighting of inner validation errors',base=base)+'</p>'
        +'<div class="validation-ladder"><span>'+t('Patient tenu à l’écart','Held-out patient')+'</span><b>→</b><span>'+t('Centre tenu à l’écart','Held-out site')+'</span><b>→</b><span>'+t('Cohorte externe','External cohort')+'</span></div>'
        +'</div></section>'
        '<section class="course-step" id="interpret-gain"><div class="step-number">8</div><div>'
        +t('Interpréter le gain, y compris quand il n’existe pas','Interpret the gain, including when there is none','h2')
        +t('La sortie principale doit comparer les performances sur exactement les mêmes sujets : ΔMAE, ΔRMSE, biais, P20 et incertitude. Un modèle omique plus complexe qui n’améliore pas la référence est un résultat négatif informatif, pas un échec logiciel.',
           'The main output should compare performance on exactly the same people: ΔMAE, ΔRMSE, bias, P20 and uncertainty. A more complex omics model that does not improve the baseline is an informative negative result, not a software failure.','p')
        +'<div class="takeaway"><strong>'+t('Exemple réel du dépôt','Real repository example')+'</strong>'+t('Dans la cohorte metformine n32, clinique + métabolomique n’améliore pratiquement pas l’AUC et dégrade le MAE de CLr. La conclusion correcte est « valeur ajoutée non confirmée ».','In the n32 metformin cohort, clinical + metabolomics hardly changes AUC performance and worsens CLr MAE. The correct conclusion is “added value not confirmed”.','span')+'</div>'
        +'<div class="method-note"><strong>'+t('Quelle unité rééchantillonner ?','What is the resampling unit?')+'</strong>'
        +t('Pour une comparaison sur les mêmes personnes, calculez pour chacune dᵢ = erreur absolue enrichie − erreur absolue clinique, puis rééchantillonnez les personnes et leurs deux erreurs ensemble. L’intervalle de la moyenne des dᵢ conserve ainsi la dépendance des erreurs. Rééchantillonner les modèles séparément la détruit ; un intervalle plus étroit ne rend pas cette méthode valide. Si une personne a plusieurs visites, gardez son bloc de visites ensemble.',
           'For a comparison on the same people, compute each person’s dᵢ = augmented absolute error − clinical absolute error, then resample people together with both errors. The interval for the mean dᵢ thus preserves error dependence. Resampling models separately destroys it; a narrower interval does not make that method valid. If a person has multiple visits, keep their visit block together.','p')
        +t('Sur des prédictions hors pli déjà calculées, ce bootstrap est descriptif : il ne réestime pas les modèles et n’intègre pas toute l’incertitude d’apprentissage. Un intervalle contenant zéro ne démontre ni l’équivalence ni une absence de gain.',
           'For already-computed out-of-fold predictions, this bootstrap is descriptive: it does not refit models or capture all training uncertainty. An interval containing zero establishes neither equivalence nor absence of gain.','p')+'</div>'
        +'<p>'+a('practice/#paired-errors','Calculer la différence des erreurs appariées','Calculate the paired error difference',base=base)+' · '+a('practice/#paired-bootstrap','Comparer trois rééchantillonnages sur les mêmes données','Compare three resampling schemes on the same data',base=base)+' · '+a('practice/#availability','Détecter un faux gain par sélection des sujets','Detect false gain from participant selection',base=base)+'</p>' 
        +'</div></section>'
        '<section class="course-step"><div class="step-number">9</div><div>'
        +t('Ne passer au PopPK qu’après avoir une question et des données compatibles','Move to PopPK only when the question and data support it','h2')
        +t('Si les données contiennent doses, temps et concentrations répétées, la covariable omique peut ensuite entrer dans un modèle NLME/PopPK avec IIV, diagnostics et comparaison de modèles. Une régression sur une AUC pré-estimée ne devient pas automatiquement un modèle PopPK.',
           'If the data contain doses, times and repeated concentrations, the omics covariate can then enter an NLME/PopPK model with IIV, diagnostics and model comparison. Regression on a pre-estimated AUC does not automatically become a PopPK model.','p')
        +'</div></section>'
        '<section class="course-step" id="checklist"><div class="step-number">10</div><div>'
        +t('Passer de MultiOmics à Omics2PK sans perdre la provenance','Handoff from MultiOmics to Omics2PK without losing provenance','h2')
        +t('MultiOmics prépare les matrices, identifiants et métadonnées moléculaires. Omics2PK ajoute ensuite, dans un environnement autorisé, les données cliniques/PGx/PK des mêmes personnes. Le contrat technique ne remplace jamais la vérification scientifique de la source.',
           'MultiOmics prepares molecular matrices, identifiers and metadata. Omics2PK then adds clinical/PGx/PK data for the same people in an authorized environment. The technical contract never replaces scientific source verification.','p')
        +'<ul class="checklist"><li>'+t('Même personne et même visite vérifiées','Same person and visit verified')+'</li><li>'+t('Omique antérieure à l’index PK','Omics precede the PK index')+'</li><li>'+t('PK réellement mesurée et unité documentée','PK genuinely measured and unit documented')+'</li><li>'+t('Référence clinique/PGx définie avant comparaison','Clinical/PGx baseline defined before comparison')+'</li><li>'+t('Prétraitement et sélection confinés au train','Preprocessing and selection confined to training')+'</li><li>'+t('Validation patient/site/externe explicitement nommée','Patient/site/external validation explicitly named')+'</li></ul>'
        +'<div class="cta">'+a('demo/','Revoir pourquoi ces garde-fous comptent','Review why these safeguards matter',base=base)
        +'<a class="btn btn-outline" href="'+MULTIOMICS+'" target="_blank" rel="noopener noreferrer" data-fr="Préparer les omiques dans MultiOmics ↗" data-en="Prepare omics in MultiOmics ↗">Préparer les omiques dans MultiOmics ↗</a></div>'
        +'</div></section>')


# Public aggregate evidence from the original E3 report; no individual records.
METFORMIN = {
    'auc': ('AUClast 0–24', 2826.0472, 2825.0240, -1.023245, -592.810886, 681.066112),
    'clr': ('CLr', 115.1113, 118.1449, 3.033606, -11.968748, 21.604118),
}

def metformin_explore(base, prefix, show_interpretation=True):
    # Each endpoint has its own scale; native radio state is preserved by FR/EN and theme changes.
    out = '<fieldset class="metformin-explore" data-testid="metformin-explore"><legend>'+t('Explorer les résultats metformine','Explore the metformin results')+'</legend>'
    out += t('32 personnes, 384 variables pré-dose. Validation interne leave-one-person-out. Unités numériques de la source ; unités physiques non confirmées.','32 people, 384 predose features. Internal leave-one-person-out validation. Numeric source units; physical units unconfirmed.','p','note')
    for key in METFORMIN:
        out += f'<input type="radio" name="{prefix}-endpoint" id="{prefix}-{key}" class="metformin-choice {key}"'+(' checked' if key=='auc' else '')+'><label for="'+prefix+'-'+key+'">'+METFORMIN[key][0]+'</label>'
    for key,(label,clinical,augmented,delta,lo,hi) in METFORMIN.items():
        maxval=max(clinical,augmented)*1.12
        span=max(abs(lo),abs(hi))*1.12
        position=lambda x: 50+50*x/span
        out += f'<div class="metformin-panel {key}"><h3>{label}</h3>'
        for fr,en,val in [('Clinique','Clinical',clinical),('Clinique + omiques','Clinical + omics',augmented)]:
            out += '<div class="metric-row">'+t(fr,en)+f'<span>{val:.4f}</span><span class="mae-track" aria-hidden="true"><span style="width:{100*val/maxval:.4f}%"></span></span></div>'
        out += '<p>'+t('Différence de MAE (ajout − référence)','MAE difference (augmented − reference)')+f' : {delta:+.4f} ({100*delta/clinical:+.2f} %)</p>'
        out += '<div class="ci-track" aria-hidden="true"><span class="ci-zero"></span>'+f'<span class="ci-line" style="left:{position(lo):.4f}%;width:{position(hi)-position(lo):.4f}%"></span><span class="ci-dot" style="left:{position(delta):.4f}%"></span></div>'
        out += '<div class="ci-directions" aria-hidden="true">'+t('MAE plus faible','Lower MAE')+'<span>0</span>'+t('MAE plus élevée','Higher MAE')+'</div>'
        out += '<p>'+t('Intervalle bootstrap descriptif à 95 % de ΔMAE','Descriptive 95% bootstrap interval for ΔMAE')+f' : [{lo:.4f} ; {hi:.4f}]. '+t('La ligne verticale indique zéro.','The vertical line indicates zero.')+'</p>'
        if show_interpretation:
            out += t('L’intervalle traverse zéro ; une valeur ajoutée n’est pas démontrée.','The interval crosses zero; added value is not established.','p','note')
        out += '</div>'
    out += '<details class="method-note"><summary>'+t('Tableau des deux critères','Table of both endpoints')+'</summary><table><thead><tr><th scope="col">PK</th><th scope="col">'+t('Clinique','Clinical')+'</th><th scope="col">'+t('Clinique + omiques','Clinical + omics')+'</th></tr></thead><tbody>'
    for label,clinical,augmented,*_ in METFORMIN.values():out+=f'<tr><th scope="row">{label}</th><td>{clinical:.4f}</td><td>{augmented:.4f}</td></tr>'
    return out+'</tbody></table></details></fieldset>'

def game(base):
    # Synthetic investigation followed by a separately labelled frozen clinical replay.
    stages = [
        ('Question et cible PK','Question and PK endpoint'),
        ('Temporalité et appariement','Timing and matching'),
        ('Construire les modèles et valider','Build models and validate'),
        ('Expérimenter et confronter','Experiment and compare'),
        ('Interprétation','Interpretation'),
        ('Rapport et suite','Report and next steps'),
    ]
    def panel(i, body):
        return f'<section class="case-stage" data-case-stage="{i}"'+(' hidden' if i else '')+'><h2 tabindex="-1">'+t(*stages[i])+'</h2>'+body+'</section>'
    def choices(key, rows):
        out='<div class="case-choices">'
        for value,fr,en,ff,fe in rows:
            out+=f'<button type="button" data-case-choice="{key}" data-value="{value}" aria-pressed="false">'+t(fr,en)+'</button>'
        out+='</div><div class="case-feedback" role="status">'
        for value,fr,en,ff,fe in rows:
            out+=f'<p data-case-feedback="{key}:{value}" hidden>'+t(ff,fe)+'</p>'
        return out+'</div>'
    out='<section class="small-hero">'+a('','Retour à Omics2PK','Back to Omics2PK',base=base)+t('Omics2PK Game','Omics2PK Game','h1')+t('Dossier metformine : une mesure moléculaire avant la dose améliore-t-elle la prédiction de la PK ?','Metformin dossier: does a predose molecular measurement improve PK prediction?','p','lede')+'</section>'
    out+='<nav class="cta" aria-label="Game">'+a('game/#study-design','Préparer l’étude','Prepare the study',base=base)+' · '+a('game/#interpret-results','Interpréter les résultats','Interpret results',base=base)+'</nav>'
    out+='<section class="case-workspace" data-testid="metformin-case" id="study-design"><p class="eyebrow">MISSION · METFORMIN</p>'+t('Vous devez décider si un profil moléculaire disponible avant la prise de metformine mérite d’être ajouté à un modèle clinique. Testez votre stratégie sur des sujets fictifs, puis confrontez-la au benchmark réel Rotroff 2016 réanalysé par Omics2PK.','Decide whether a molecular profile available before metformin dosing deserves inclusion in a clinical model. Test your strategy on fictional subjects, then compare it with the real Rotroff 2016 benchmark reanalyzed by Omics2PK.','p','case-mission')
    out+='<p data-case-review hidden class="note">'+t('Mode relecture indépendante : vous examinez le protocole publié, sans prétendre l’avoir construit.','Independent review: inspect the published protocol without claiming to have designed it.')+'</p><ol class="case-map">'
    for i,(fr,en) in enumerate(stages):
        out+=f'<li data-case-map="{i}">'+t(f'{i+1} · {fr}',f'{i+1} · {en}')+'</li>'
    out+='</ol>'
    out+=panel(0,t('Un profil moléculaire est disponible avant une prise de metformine. Votre équipe doit décider si ce profil apporte une information utile sur le devenir du médicament. Le dossier contient trois types de mesures après la dose : exposition plasmatique, clairance rénale et réponse glycémique. Choisissez votre cible principale avant de construire les prédicteurs.','A molecular profile is available before a metformin dose. Your team must decide whether it informs the fate of the drug. The dossier contains three types of postdose measurements: plasma exposure, renal clearance and glucose response. Choose your primary endpoint before constructing predictors.','p')+choices('target',[
       ('auc','Exposition : AUClast 0–24 du médicament','Exposure: drug AUClast 0–24','L’AUC plasmatique décrit l’exposition au médicament : une cible PK adaptée. Elle ne mesure pas directement la clairance rénale ni la réponse glycémique.','Plasma AUC describes drug exposure: an appropriate PK endpoint. It does not directly measure renal clearance or glucose response.'),
       ('clr','Élimination : clairance rénale du médicament','Elimination: renal drug clearance','La clairance rénale décrit l’élimination par le rein, une autre cible PK valide. Elle n’est pas interchangeable avec l’exposition plasmatique ni avec la réponse glycémique.','Renal clearance describes elimination by the kidney, another valid PK endpoint. It is not interchangeable with plasma exposure or glucose response.'),
       ('glucose','AUC de la réponse glycémique','Glucose-response AUC','La glycémie décrit la réponse pharmacodynamique (PD), pas le devenir du médicament. Vous pouvez tester cette hypothèse distincte, mais elle ne répond pas à la question PK.','Glucose describes pharmacodynamic (PD) response, not the fate of the drug. You can test this distinct hypothesis, but it does not answer the PK question.')]))
    out+=panel(1,t('Chaque personne dispose d’un prélèvement A avant la dose et de prélèvements B/C après la dose. Les identifiants originaux relient les couches ; les lignes techniques ne sont pas des personnes.','Each person has sample A before dosing and B/C after dosing. Original identifiers link the layers; technical rows are not people.','p')+'<div class="case-flow"><div>'+t('A · Avant dose','A · Before dose','strong')+t('Prédicteurs candidats','Candidate predictors','p')+'</div><div>'+t('Dose index','Index dose','strong')+t('Temps zéro','Time zero','p')+'</div><div>'+t('B/C · Après dose','B/C · After dose','strong')+t('Réponse potentielle au traitement','Potential drug response','p')+'</div></div>'+choices('timing',[
       ('predose','Apparier par identifiant, utiliser A seul','Match by ID, use A only','Les mesures A sont disponibles avant la dose et appariées à la même personne. Cela respecte la temporalité de la prédiction a priori ; il faut encore vérifier leur qualité et leur valeur ajoutée.','Sample A measurements are available before dosing and matched to the same person. This respects a priori prediction timing; quality and added value still need assessment.'),
       ('postdose','Inclure les prélèvements post-dose B/C','Include postdose B/C samples','B/C peuvent refléter une réponse au médicament : ces mesures futures ne sont pas disponibles lors de la prescription. Testez le biais que leur inclusion peut introduire ; une question post-dose serait une autre étude.','B/C may reflect drug response: these future measurements are unavailable at prescribing time. Test the bias their inclusion can introduce; a postdose question would be a different study.')]))
    out+=panel(2,t('Choisissez une référence, un prétraitement, une règle de sélection et une hypothèse biologique. Le laboratoire fictif comporte 32 sujets de développement, 96 sujets indépendants, une variable clinique et 96 signaux moléculaires pré-dose dont les échelles varient fortement.','Choose a baseline, preprocessing, selection rule and biological hypothesis. The fictional lab has 32 development subjects, 96 independent subjects, one clinical variable and 96 predose molecular signals with widely differing scales.','p')+t('Quelle référence les omiques doivent-elles battre ?','Which baseline should omics beat?','h3')+choices('baseline',[
       ('mean','Moyenne des sujets d’apprentissage','Training-subject mean','La moyenne est un comparateur simple utile comme repère, mais ignore les informations cliniques déjà disponibles. Un gain face à elle ne prouve pas un gain face à une référence clinique.','The mean is a useful simple benchmark but ignores available clinical information. Improvement over it does not establish improvement over a clinical baseline.'),
       ('clinical','Variable clinique seule','Clinical variable alone','Cette référence utilise une information disponible avant la dose. Elle permet de tester le gain incrémental moléculaire ; une référence clinique réelle devrait aussi inclure les covariables pertinentes.','This baseline uses information available before dosing. It tests incremental molecular value; a real clinical baseline should also include relevant covariates.')])+t('Comment rendre les intensités moléculaires comparables ?','How should molecular intensities be made comparable?','h3')+choices('preprocess',[
       ('scaled','Centrer et réduire sur l’apprentissage','Center and scale using training data','Apprendre moyenne et écart-type sur l’entraînement rend les échelles comparables sans consulter les sujets tests. Cela n’assure pas que les variables retenues sont biologiquement utiles.','Learning means and standard deviations on training data makes scales comparable without consulting test subjects. It does not ensure the selected features are biologically useful.'),
       ('raw','Conserver les intensités brutes','Keep raw intensities','Ici, les intensités ont des échelles très différentes : la covariance et la pénalisation peuvent favoriser un signal très variable sans information supplémentaire. Comparez au scénario standardisé.','Here intensities have very different scales: covariance and penalization may favor a highly variable signal without extra information. Compare with the standardized scenario.')])+t('Quand sélectionner la signature moléculaire ?','When should the molecular signature be selected?','h3')+choices('fold',[
       ('local','Sélection dans chaque pli','Selection within each fold','Le sujet test ne participe pas à la sélection du signal. Cette séparation évite cette fuite de cible, mais une validation externe reste nécessaire pour évaluer la transportabilité.','The test subject does not participate in feature selection. This avoids that outcome leakage, but external validation is still needed to assess transportability.'),
       ('all','Sélection sur les 32 sujets avant validation','Selection on all 32 subjects before validation','La sélection utilise aussi les cibles des sujets qui seront ensuite laissés de côté. Même si la régression est réajustée dans chaque pli, le score LOPO peut devenir optimiste.','Selection also uses outcomes of the people subsequently held out. Even when regression is refitted within each fold, the LOPO score can be optimistic.')])+t('Quelle hypothèse souhaitez-vous mettre à l’épreuve dans le simulateur ?','Which hypothesis do you want to test in the simulator?','h3')+choices('signal',[
       ('null','Aucun signal moléculaire indépendant','No independent molecular signal','Ce scénario nul est un contrôle négatif fictif : un gain apparent peut venir du hasard ou d’une fuite. Il ne prouve pas que les omiques sont inutiles chez les patients.','This fictional null scenario is a negative control: apparent improvement may arise from chance or leakage. It does not prove that omics are useless in patients.'),
       ('present','Un signal moléculaire indépendant existe','An independent molecular signal exists','Ce scénario positif impose un signal dans la simulation pour tester si le pipeline sait le retrouver. Il ne démontre ni sa présence dans une cohorte réelle ni un mécanisme causal.','This positive scenario introduces a signal into the simulation to test whether the pipeline can recover it. It establishes neither its presence in a real cohort nor a causal mechanism.')]))
    detail='<div data-case-simulation><p class="eyebrow">'+t('SIMULATION PÉDAGOGIQUE — données entièrement fictives','TEACHING SIMULATION — entirely fictional data')+'</p>'+t('Comparez les erreurs de la référence et du modèle enrichi. Scores fictifs sans unité PK.','Compare baseline and enriched model errors. Fictional scores without PK units.','p')+'<button type="button" data-case-run>'+t('Exécuter ma stratégie','Run my strategy')+'</button><div data-case-sim-output hidden><p data-case-sim-status role="status" tabindex="-1"></p><p data-case-validation-note role="status" tabindex="-1"></p><div class="case-delta-plot" aria-hidden="true"><p><strong>'+t('Différences de MAE et incertitude','MAE differences and uncertainty')+'</strong></p><div data-case-plot-row="cv"><strong>LOPO</strong><div class="ci-track"><span class="ci-zero"></span><span class="ci-line"></span><span class="ci-dot"></span></div></div><div data-case-plot-row="external" hidden><strong>'+t('Test fixe','Fixed test')+'</strong><div class="ci-track"><span class="ci-zero"></span><span class="ci-line"></span><span class="ci-dot"></span></div></div><div class="ci-directions"><span data-case-plot-min></span><span>0</span><span data-case-plot-max></span></div><p>'+t('← amélioration de la MAE · dégradation de la MAE →','← lower MAE · higher MAE →')+'</p></div><div class="case-metrics"><table class="case-numeric" tabindex="0"><caption>'+t('Erreurs simulées appariées : référence / enrichi','Paired simulated errors: baseline / enriched')+'</caption><thead><tr><th scope="col">'+t('Mesure','Metric')+'</th><th scope="col">LOPO (32)</th><th scope="col">'+t('Test (96)','Test (96)')+'</th></tr></thead><tbody><tr><th scope="row">MAE</th><td data-sim="cv-mae"></td><td data-sim="external-mae"></td></tr><tr><th scope="row">RMSE</th><td data-sim="cv-rmse"></td><td data-sim="external-rmse"></td></tr><tr><th scope="row">ΔMAE<br>IC 95%</th><td data-sim="cv-delta"></td><td data-sim="external-delta"></td></tr></tbody></table></div>'+t('Les intervalles (999 rééchantillonnages) sont des bootstraps descriptifs des différences d’erreur absolue, sans réajustement. N’utilisez pas les 96 sujets indépendants pour choisir la stratégie ; revenez en arrière uniquement pour une expérience de sensibilité pédagogique.','Intervals (999 resamples) are descriptive bootstraps of paired absolute-error differences without refitting. Do not use the 96 independent subjects to select the strategy; go back only for a teaching sensitivity experiment.','p','note')+'<p data-case-signature></p><p data-case-sim-feedback></p><button type="button" data-case-validate>'+t('Geler la stratégie et ouvrir le test fixe','Freeze strategy and open fixed test')+'</button><button type="button" data-case-reveal hidden>'+t('Confronter au benchmark réel gelé','Compare with frozen real benchmark')+'</button><details data-case-history hidden class="case-disclosure"><summary>'+t('Journal des stratégies fictives','Fictional strategy log')+'</summary><div class="case-metrics"><table tabindex="0"><caption>'+t('ΔMAE des stratégies déjà gelées ; comparaisons de sensibilité','ΔMAE of previously frozen strategies; sensitivity comparisons')+'</caption><thead><tr><th scope="col">'+t('Stratégie','Strategy')+'</th><th scope="col">LOPO</th><th scope="col">'+t('Test','Test')+'</th></tr></thead><tbody data-case-history-rows></tbody></table></div></details><details class="case-disclosure"><summary>'+t('Stratégie et détails du modèle','Strategy and model details')+'</summary><p data-case-sim-plan></p>'+t('Les erreurs ci-dessous sont sans unité PK. Le modèle apprend une référence (moyenne ou régression clinique), sélectionne le signal ayant la covariance absolue maximale avec les résidus, puis ajuste une régression pénalisée. Le centrage-réduction est appris uniquement sur les données qui servent à chaque ajustement. La sélection globale utilise délibérément toutes les cibles de développement. Le scénario post-dose ajoute un signal fictif dérivé de la cible, analogue à une mesure de réponse après traitement. Aucun résultat de cette simulation n’est une observation clinique.','Errors below have no PK units. The model learns a baseline (mean or clinical regression), selects the signal with maximum absolute covariance with residuals, then fits penalized regression. Centering and scaling are learned only on the data used for each fit. Global selection deliberately uses all development outcomes. The postdose scenario adds a fictional outcome-derived signal, analogous to a response measurement after treatment. None of these simulated results is a clinical observation.','p')+'</details></div></div><div id="interpret-results" data-case-real hidden tabindex="-1"><p class="eyebrow">'+t('RÉANALYSE RÉELLE — résultats agrégés précalculés','REAL REANALYSIS — frozen aggregate results')+'</p>'+t('Rotroff et al. (2016), DOI 10.3389/fphar.2016.00135. 33 participants non diabétiques afro-américains, 32 avec les deux cibles PK et 384 variables pré-dose. Chiffres de la réanalyse Omics2PK, non d’un modèle publié par Rotroff et al. Référence âge, sexe, poids ; enrichi + 3 PC ; imputation, standardisation et ACP dans chaque pli ; Ridge alpha=1, log1p et retour aux unités numériques.','Rotroff et al. (2016), DOI 10.3389/fphar.2016.00135. 33 non-diabetic African American participants, 32 with both PK endpoints and 384 predose features. Figures from Omics2PK reanalysis, not a model published by Rotroff et al. Baseline age, sex, weight; enriched + 3 PCs; imputation, scaling and PCA within each fold; Ridge alpha=1, log1p and back-transform.','p')+'<div class="case-facts"><div><strong>33 → 32</strong>'+t('Personnes incluses → analysées','People enrolled → analyzed')+'</div><div><strong>384</strong>'+t('Variables pré-dose','Predose features')+'</div><div><strong>32 × 31</strong>'+t('Plis × sujets d’apprentissage','Folds × training subjects')+'</div></div>'+metformin_explore(base,'game-metformin',show_interpretation=False)
    detail+='<div class="case-metrics"><table class="case-numeric" tabindex="0"><caption>'+t('RMSE et P20 : référence clinique / référence + omiques','RMSE and P20: clinical baseline / clinical + omics')+'</caption><thead><tr><th scope="col">PK</th><th scope="col">AUC</th><th scope="col">CLr</th></tr></thead><tbody><tr><th scope="row">RMSE</th><td>3264.2271 / 3424.2538</td><td>131.2252 / 137.7472</td></tr><tr><th scope="row">P20</th><td>56.25% / 50.00%</td><td>37.50% / 37.50%</td></tr></tbody></table></div>'
    detail+=t('Les intervalles proviennent de 1 999 rééchantillonnages appariés des erreurs absolues déjà obtenues hors pli, sans réajustement des modèles. Les apprentissages des plis se recouvrent : ces intervalles sont descriptifs. Les deux critères ont des échelles distinctes.','Intervals use 1,999 paired resamples of already held-out absolute errors, without refitting. Training sets overlap across folds: these intervals are descriptive. The two endpoints use distinct scales.','p','note')+'<p data-case-remaining role="status">'+t('Comparez les deux critères PK avant de conclure.','Compare both PK endpoints before drawing a conclusion.')+'</p></div>'
    out+=panel(3,detail)
    evidence=''
    for key in ('auc','clr'):
        label,clinical,augmented,delta,lo,hi=METFORMIN[key]
        evidence+=t('Interpréter : '+label,'Interpret: '+label,'h3')
        evidence+=t('MAE référence / enrichi','Baseline / enriched MAE','strong')+f'<p>{clinical:.4f} / {augmented:.4f} · ΔMAE {delta:+.4f} [{lo:.4f} ; {hi:.4f}]</p>'
        if key=='auc':
            evidence+=choices('aucEvidence',[
                ('gain','Amélioration démontrée','Improvement established','Le ΔMAE est légèrement négatif, mais son intervalle traverse zéro : le signe seul ne démontre pas une amélioration.','The delta MAE is slightly negative, but its interval crosses zero: the sign alone does not establish improvement.'),
                ('uncertain','MAE légèrement plus faible, gain non établi','Slightly lower MAE, gain not established','Le gain ponctuel est faible (environ 0,04 %) et l’intervalle traverse zéro ; une valeur ajoutée reste incertaine.','The point improvement is small (about 0.04%) and the interval crosses zero; added value remains uncertain.'),
                ('harm','Dégradation démontrée','Deterioration established','La MAE ponctuelle est plus faible, pas plus élevée. L’intervalle traverse zéro et ne démontre pas non plus une dégradation.','The point MAE is lower, not higher. The interval crosses zero and does not establish deterioration either.')])
        else:
            evidence+=choices('clrEvidence',[
                ('gain','Amélioration démontrée','Improvement established','Le ΔMAE enrichi moins référence est positif : la MAE augmente, et non l’inverse. L’intervalle traverse zéro.','The enriched-minus-baseline delta MAE is positive: MAE increases, not decreases. The interval crosses zero.'),
                ('uncertain','MAE plus élevée, dégradation non établie','Higher MAE, deterioration not established','La MAE augmente d’environ 2,64 % mais l’intervalle traverse zéro. Ce résultat exploratoire ne démontre ni gain ni dégradation.','MAE increases by about 2.64% but the interval crosses zero. This exploratory result establishes neither improvement nor deterioration.'),
                ('harm','Dégradation démontrée','Deterioration established','La MAE ponctuelle augmente, mais l’intervalle descriptif traverse zéro ; cela ne suffit pas à démontrer une dégradation.','The point MAE increases, but the descriptive interval crosses zero; this does not establish deterioration.')])
    # Separate fictional decision case; the rows and all scores are populated from one JS fixture.
    loss=t('Arbitrer entre objectifs et contraintes','Choose between objectives and constraints','h3')+t('Cas de transfert fictif, distinct de la réanalyse Rotroff. Quatre personnes ont été évaluées avec deux modèles gelés. Comparez leurs erreurs absolues, sans unité PK. Aucun seuil clinique n’est utilisé.','Fictional transfer case, separate from the Rotroff reanalysis. Four people have been evaluated with two frozen models. Compare their absolute errors, without PK units. No clinical threshold is used.','p')
    loss+='<div class="case-metrics"><table class="case-numeric"><caption>'+t('Erreurs absolues appariées — données fictives','Paired absolute errors — fictional data')+'</caption><thead><tr><th scope="col">'+t('Personne','Person')+'</th><th scope="col">'+t('Clinique','Clinical')+'</th><th scope="col">'+t('Enrichi','Augmented')+'</th></tr></thead><tbody data-loss-rows></tbody></table></div>'
    loss+=t('Mission A : minimiser la moyenne des erreurs absolues. Quel modèle retenez-vous selon la MAE ?','Mission A: minimize mean absolute error. Which model do you select by MAE?','h3')+choices('lossMae',[
        ('clinical','Référence clinique','Clinical baseline','La référence répartit ses erreurs uniformément, mais sa MAE est plus élevée. Additionnez les quatre erreurs et divisez par quatre. Révisez le choix pour cet objectif.','The baseline spreads its errors evenly, but its MAE is higher. Add the four errors and divide by four. Revise this choice for the stated objective.'),
        ('augmented','Modèle enrichi','Augmented model','Correct : trois petites erreurs compensent la grande erreur lorsque chaque unité d’erreur est pénalisée linéairement.','Correct: three small errors offset the large error when each unit of error is penalized linearly.')])
    loss+=t('Mission B : pénaliser davantage les grandes erreurs. Quel modèle retenez-vous selon la RMSE ?','Mission B: penalize large errors more strongly. Which model do you select by RMSE?','h3')+choices('lossRmse',[
        ('clinical','Référence clinique','Clinical baseline','Correct : la mise au carré donne davantage de poids à la grande erreur du modèle enrichi ; la référence minimise ici la RMSE.','Correct: squaring gives more weight to the large error of the augmented model; the baseline minimizes RMSE here.'),
        ('augmented','Modèle enrichi','Augmented model','Une MAE inférieure ne garantit pas une RMSE inférieure. L’erreur de 16 contribue 256 à la somme des carrés. Révisez le choix pour cet objectif.','Lower MAE does not guarantee lower RMSE. The error of 16 contributes 256 to the sum of squares. Revise this choice for the stated objective.')])
    loss+='<div data-loss-result hidden class="case-feedback" role="status"><p data-loss-selected></p><div class="case-metrics"><table class="case-numeric"><caption>'+t('Conséquences des deux stratégies (unités fictives)','Consequences of both strategies (fictional units)')+'</caption><thead><tr><th scope="col">'+t('Mesure','Metric')+'</th><th scope="col">'+t('Clinique','Clinical')+'</th><th scope="col">'+t('Enrichi','Augmented')+'</th></tr></thead><tbody>'
    for metric,fr,en in [('mae','MAE','MAE'),('rmse','RMSE','RMSE'),('max','Erreur max.','Max error')]:
        loss+='<tr><th scope="row">'+t(fr,en)+'</th><td data-loss-value="0-'+metric+'"></td><td data-loss-value="1-'+metric+'"></td></tr>'
    loss+='</tbody></table></div>'+t('MAE = somme des erreurs absolues / 4. RMSE = racine carrée de la moyenne des erreurs au carré. Le classement s’inverse : le meilleur modèle dépend de la fonction de perte définie avant l’évaluation. Ne changez pas cette fonction après avoir vu les scores pour favoriser un modèle. Dans le benchmark réel AUC, le léger gain de MAE coexiste également avec une hausse de RMSE ; cela ne prouve pas qu’une seule personne explique l’écart réel.','MAE = sum of absolute errors / 4. RMSE = square root of the mean squared errors. The ranking reverses: the preferred model depends on the loss function specified before evaluation. Do not change the loss after seeing scores to favor a model. In the real AUC benchmark, a slight MAE gain also coexists with increased RMSE; this does not establish that one person explains the real discrepancy.','p')+'</div>'
    loss+='<div data-loss-cap-mission hidden>'+t('Mission C : quand faut-il renoncer ?','Mission C: when should we decline?','h3')+t('Le comité fictif fixe deux limites avant toute sélection : d’abord 10, puis 5 unités d’erreur absolue. Un modèle est admissible seulement si aucune des quatre erreurs observées ne dépasse la limite ; parmi les admissibles, minimisez la MAE. Ces nombres ne sont pas des seuils cliniques. Quel choix faites-vous pour les deux limites ?','The fictional committee specifies two limits before selection: first 10, then 5 absolute-error units. A model is eligible only if none of its four observed errors exceeds the cap; among eligible models, minimize MAE. These numbers are not clinical thresholds. What do you choose at each cap?','p')+choices('lossConstraint',[
        ('clinical-none','10 : clinique ; 5 : aucun','10: clinical; 5: neither','Correct : au seuil de 10, seule la référence clinique est admissible (max. 6). À 5, les deux modèles dépassent la limite au moins une fois : ne forcez pas de sélection.','Correct: at 10, only the clinical baseline is eligible (max 6). At 5, both models exceed the cap at least once: do not force a selection.'),
        ('augmented-both','10 et 5 : enrichi','10 and 5: augmented','Le modèle enrichi a la meilleure MAE (4,75), mais une erreur de 16 dépasse les deux limites. Une moyenne faible ne satisfait pas une contrainte individuelle.','The augmented model has the lowest MAE (4.75), but its error of 16 exceeds both caps. A low average does not satisfy an individual-error constraint.'),
        ('clinical-augmented','10 : clinique ; 5 : enrichi','10: clinical; 5: augmented','À 5, la référence échoue avec quatre erreurs de 6 et l’enrichi avec une erreur de 16. Trois erreurs de 1 ne rendent pas le modèle admissible.','At 5, the baseline fails with four errors of 6 and the augmented model with one error of 16. Three errors of 1 do not make a model eligible.'),
        ('none-both','10 et 5 : aucun','10 and 5: neither','À 10, les quatre erreurs de 6 de la référence respectent la limite. L’abstention est justifiée à 5 seulement.','At 10, the baseline’s four errors of 6 meet the cap. Abstention is justified only at 5.')])
    loss+='<div data-loss-cap-result hidden class="case-feedback" role="status"><div class="case-metrics"><table class="case-numeric"><caption>'+t('Erreurs dépassant la limite / nombre évalué','Errors exceeding cap / number evaluated')+'</caption><thead><tr><th scope="col">'+t('Limite','Cap')+'</th><th scope="col">'+t('Clinique','Clinical')+'</th><th scope="col">'+t('Enrichi','Augmented')+'</th></tr></thead><tbody>'
    for cap in (10,5):
        loss+='<tr><th scope="row">'+str(cap)+'</th><td data-loss-cap="'+str(cap)+'-0"></td><td data-loss-cap="'+str(cap)+'-1"></td></tr>'
    loss+='</tbody></table></div>'+t('Le choix s’appuie sur les quatre erreurs observées, pas sur une garantie individuelle future. Si aucun modèle ne satisfait une exigence prédéfinie, révisez le modèle ou le protocole et évaluez-le sur de nouvelles données ; ne relâchez pas la limite en fonction de ces résultats.','The choice is based on four observed errors, not a guarantee of future individual error. If neither model meets a prespecified requirement, revise the model or protocol and evaluate it on new data; do not relax the cap in response to these results.','p')+'</div></div>'
    out+=panel(4,evidence+loss+t('À partir du benchmark réel (et non de la simulation), quelle conclusion défendriez-vous devant un comité scientifique ? Identifiez la comparaison, son incertitude et la validation encore nécessaire.','Based on the real benchmark (not the simulation), which conclusion would you defend before a scientific committee? Identify the comparison, its uncertainty and the validation still needed.','p')+choices('conclusion',[
        ('gain','Les omiques améliorent la prédiction PK','Omics improve PK prediction','Un gain AUC négligeable ne justifie pas une conclusion générale ; CLr se dégrade.','Negligible AUC gain does not support a general conclusion; CLr worsens.'),
        ('equivalent','Les modèles sont équivalents','The models are equivalent','Absence de gain démontré ne prouve pas l’équivalence sans marge ni protocole dédié.','Absence of demonstrated improvement is not equivalence without a margin and dedicated design.'),
        ('uncertain','Valeur ajoutée non confirmée','Added value not established','Conclusion compatible avec les deux critères et leur incertitude.','Conclusion is consistent with both endpoints and their uncertainty.')])+'<div class="case-justification"><label for="metformin-justification">'+t('Votre justification scientifique (facultative)','Your scientific justification (optional)')+'</label>'+t('Comparez la référence au modèle enrichi, le ΔMAE et son intervalle, puis précisez la validation manquante. Votre texte reste dans ce navigateur : ne saisissez aucune donnée patient.','Compare baseline and enriched models, the delta MAE and its interval, then specify the missing validation. Your text stays in this browser: do not enter patient data.','p','note')+'<textarea id="metformin-justification" data-case-justification rows="5" maxlength="1200"></textarea></div>')
    out+=panel(5,'<div class="takeaway" data-testid="metformin-report"><p data-case-summary></p><p data-loss-report></p><p data-loss-cap-report></p><div data-case-justification-report hidden><strong>'+t('Votre justification','Your justification')+'</strong><p data-case-justification-text></p></div>'+t('Valeur ajoutée moléculaire non confirmée','Molecular added value not established','strong')+t('AUC : ΔMAE −1.023245 ; CLr : +3.033606 (unités numériques source). Ce résultat interne exploratoire ne démontre ni causalité, ni équivalence, ni utilité clinique. Les unités physiques des mesures doivent encore être confirmées. La référence âge-sexe-poids ne comprend pas la fonction rénale ; cette comparaison ne permet donc pas de conclure face à une référence clinique optimisée.','AUC: ΔMAE −1.023245; CLr: +3.033606 (numeric source units). This exploratory internal result establishes neither causality, equivalence nor clinical utility. Physical measurement units still require confirmation. The age-sex-weight baseline omits kidney function; this comparison does not establish performance against an optimized clinical baseline.','p')+t('Geler le pipeline et tester une cohorte indépendante','Freeze the pipeline and test an independent cohort','strong')+t('Comparer une référence clinique incluant la fonction rénale et une référence enrichie sur les mêmes personnes. La metformine est éliminée largement inchangée par voie rénale : filtration et transport tubulaire peuvent motiver des hypothèses mécanistiques. Une signature prédictive ne démontre ni l’activité d’un transporteur ni une relation causale. Exiger une cible PK authentique, des unités documentées et une validation indépendante.','Compare a clinical baseline including kidney function with an enriched baseline in the same people. Metformin is largely eliminated unchanged through the kidney: filtration and tubular transport can motivate mechanistic hypotheses. A predictive signature establishes neither transporter activity nor causality. Require authentic PK endpoints, documented units and independent validation.','p')+'</div>'+a(REPO+'/blob/c7c8a3b0c1b3304fc921a1c564332139d3e93750/docs/E3_REAL_METFORMIN33_PREDOSE_384_OMICS_AUC_CLR_HELDOUT_20261018.md','Protocole et résultats reproductibles ↗','Reproducible protocol and results ↗',base=base,external=True))
    out+='<div class="case-actions"><button type="button" data-case-back disabled>'+t('Précédent','Back')+'</button><button type="button" data-case-next disabled>'+t('Continuer','Continue')+'</button><button type="button" data-case-reset>'+t('Recommencer','Restart')+'</button></div><noscript>'+t('Activez JavaScript pour le parcours interactif ; les résultats restent consultables dans les illustrations.','Enable JavaScript for the interactive journey; results remain available in Illustrations.')+'</noscript></section>'
    return out+'<section class="section">'+t('Poursuivre','Continue','h2')+a('guide/','Étudier la méthode complète','Study the full method',base=base)+' · '+a('demo/#metformin','Consulter les preuves','Review the evidence',base=base)+' · '+a('practice/','S’exercer','Practice',base=base)+'</section>'


PAIRED_TEACHING_ERRORS = (('A',8,3),('B',2,5),('C',6,4),('D',4,6))

def paired_bootstrap_examples():
    """Exact enumeration of the empirical resampling distribution for four fictional pairs.
    The two counterexamples deliberately violate the scientific resampling unit.
    Linear interpolation of sorted statistics at rank (N-1)*p (type 7).
    """
    clinical = tuple(row[1] for row in PAIRED_TEACHING_ERRORS)
    augmented = tuple(row[2] for row in PAIRED_TEACHING_ERRORS)
    n = len(clinical)
    diffs = tuple(a-c for c,a in zip(clinical,augmented,strict=True))
    mean = lambda x: sum(x)/n
    pair = [mean(x) for x in product(diffs, repeat=n)]
    c_means = [mean(x) for x in product(clinical, repeat=n)]
    a_means = [mean(x) for x in product(augmented, repeat=n)]
    independent = [a-c for a in a_means for c in c_means]
    fixed = [a-mean(clinical) for a in a_means]
    def summarize(values):
        values.sort()
        def quantile(p):
            rank=(len(values)-1)*p
            i=int(rank)
            return values[i]+(rank-i)*(values[min(i+1,len(values)-1)]-values[i])
        return (len(values),quantile(.025),quantile(.975))
    return {'paired':summarize(pair),'separate':summarize(independent),'fixed':summarize(fixed)}

def paired_bootstrap_figure(boot, keys):
    """Common-scale display of exactly enumerated fictional resampling intervals."""
    delta=sum(augmented-clinical for _,clinical,augmented in PAIRED_TEACHING_ERRORS)/len(PAIRED_TEACHING_ERRORS)
    limit=max(1,abs(delta),*(abs(x) for key in boot for x in boot[key][1:]))
    bound=int(limit)+1
    pos=lambda v:100*(v+bound)/(2*bound)
    fmt=lambda v,fr: f"{v:.1f}".replace('-', '−').replace('.',',' if fr else '.')
    labels={
      'paired':('Personnes appariées — unité correcte','Paired people — correct unit'),
      'separate':('Modèles rééchantillonnés séparément — incorrect','Models resampled separately — incorrect'),
      'fixed':('Référence empirique fixe — incorrect','Fixed empirical baseline — incorrect')
    }
    out='<figure data-bootstrap-plot style="margin:.75rem 0;min-width:0;max-width:100%"><figcaption>'+t('ΔMAE enrichi − clinique (unités fictives)','Augmented minus clinical ΔMAE (fictional units)')+'</figcaption>'
    for key in keys:
        _,lo,hi=boot[key]
        out+=f'<div data-bootstrap-row="{key}" style="margin:.8rem 0;min-width:0">'
        out+=t(*labels[key],'strong')+'<div>'+t(f"[{fmt(lo,True)} ; {fmt(hi,True)}]",f"[{fmt(lo,False)} ; {fmt(hi,False)}]")+'</div>'
        out+=f'<div class="ci-track" aria-hidden="true"><span class="ci-zero"></span><span class="ci-line" style="left:{pos(lo):.4f}%;width:{pos(hi)-pos(lo):.4f}%"></span><span class="ci-dot" style="left:{pos(delta):.4f}%"></span></div></div>'
    out+=f'<div aria-hidden="true" style="display:flex;justify-content:space-between"><span>−{bound}</span><span>0</span><span>+{bound}</span></div>'
    out+=t('Point : différence observée (−0,5). Segment : quantiles 2,5 % et 97,5 % de la distribution rééchantillonnée. Trait vertical : zéro. Même échelle pour les trois méthodes. Un intervalle plus étroit n’est pas préférable si l’unité de rééchantillonnage est incorrecte.',
           'Dot: observed difference (−0.5). Segment: 2.5% and 97.5% quantiles of the resampling distribution. Vertical line: zero. Same scale for all three schemes. A narrower interval is not preferable when the resampling unit is wrong.','p')
    return out+'</figure>'


def paired_gain_calculation():
    rows = PAIRED_TEACHING_ERRORS
    table = '<table class="paired-errors"><caption>'+t('Erreurs absolues — unités fictives','Absolute errors — fictional units')+'</caption><thead><tr><th scope="col">'+t('Personne','Person')+'</th><th scope="col">'+t('Clinique','Clinical')+'</th><th scope="col">'+t('Enrichi','Augmented')+'</th></tr></thead><tbody>'
    for person,clinical,augmented in rows:
        table += f'<tr data-pair-clinical="{clinical}" data-pair-augmented="{augmented}"><th scope="row">{person}</th><td>{clinical}</td><td>{augmented}</td></tr>'
    table += '</tbody></table>'
    out = table+'<div class="paired-calculation">'
    out += '<label for="paired-delta">'+t('ΔMAE = MAE enrichie − MAE clinique (unité fictive, pas un %)','ΔMAE = augmented MAE − clinical MAE (fictional units, not %)')+'</label>'
    out += '<input type="text" inputmode="decimal" autocomplete="off" id="paired-delta" data-paired-answer disabled><button type="button" class="paired-check" data-paired-check disabled>'+t('Vérifier mon calcul','Check my calculation')+'</button><div class="practice-feedback" role="status" aria-live="polite" data-paired-feedback>'
    for key,fr,en in [
      ('invalid','Saisissez un nombre signé avec une virgule ou un point décimal, sans unité ni symbole %.','Enter a signed number with a comma or decimal point, without units or a % sign.'),
      ('correct','Exact : MAE clinique = 5 ; MAE enrichie = 4,5 ; ΔMAE = −0,5. La différence est négative. Interprétez maintenant ce résultat.','Correct: clinical MAE = 5; augmented MAE = 4.5; ΔMAE = −0.5. The difference is negative. Now interpret this result.'),
      ('sign','Vous avez inversé la soustraction. Pour mesurer la variation d’erreur, soustrayez la MAE clinique de la MAE enrichie.','The subtraction is reversed. To measure change in error, subtract clinical MAE from augmented MAE.'),
      ('percent','Vous avez calculé la variation relative. On demande ici la différence absolue des MAE, pas un pourcentage.','You calculated relative change. Here the question asks for the absolute difference in MAE, not a percentage.'),
      ('mean','Cette valeur correspond à la MAE d’un seul modèle. Calculez les deux moyennes puis soustrayez-les dans le bon ordre.','This is the MAE of one model. Calculate both means, then subtract them in the specified order.'),
      ('other','Reprenez les quatre erreurs de chaque modèle : additionnez-les, divisez chaque somme par quatre, puis calculez enrichi moins clinique.','Revisit the four errors from each model: sum them, divide each sum by four, then calculate augmented minus clinical.')
    ]:
        out += t(fr,en,'p').replace('<p ','<p hidden data-paired-result="'+key+'" ',1)
    return out+'</div></div>'


def predose_fold_counts(choice):
    """Illustrative 32-person outer fold: one predose and two postdose samples each.
    Counts are records used to FIT preprocessing, not records used for evaluation.
    """
    if choice not in ('all','train','post'):
        raise ValueError('Unknown preprocessing choice')
    fit = ((31, 1 if choice == 'all' else 0),
           (31 if choice == 'post' else 0, 0),
           (31 if choice == 'post' else 0, 0))
    return dict(fit=fit,total=sum(sum(row) for row in fit),
                heldout=sum(row[1] for row in fit),postdose=sum(sum(row) for row in fit[1:]))


def predose_fold_figure(choice):
    data = predose_fold_counts(choice)
    out = f'<figure data-leakage-figure="{choice}" data-fit="{data["total"]}" data-heldout="{data["heldout"]}" data-postdose="{data["postdose"]}" style="margin:.75rem 0;min-width:0;max-width:100%">'
    out += '<figcaption>'+t('Un seul pli externe fictif : quelles lignes apprennent la PCA ?', 'One fictional outer fold: which rows fit the PCA?')+'</figcaption>'
    out += t('31 personnes d’apprentissage et une personne entièrement réservée. Chaque personne a un prélèvement avant dose et deux après dose.', '31 training people and one fully held-out person. Each person has one predose and two postdose samples.','p')
    out += '<div style="display:grid;grid-template-columns:repeat(2,minmax(0,1fr));gap:.5rem;margin:.75rem 0">'
    out += '<div style="font-weight:600;overflow-wrap:anywhere">'+t('Apprentissage (31)','Training (31)')+'</div><div style="font-weight:600;overflow-wrap:anywhere">'+t('Test (1)','Held out (1)')+'</div>'
    for i,row in enumerate(data['fit']):
        label = [('Avant dose','Predose'),('Après dose 1','Postdose 1'),('Après dose 2','Postdose 2')][i]
        out += '<div style="grid-column:1/-1;font-weight:600;margin-top:.35rem">'+t(*label)+'</div>'
        for group,count in enumerate(row):
            available = 31 if group==0 else 1
            invalid = count>0 and (i>0 or group==1)
            status = ('invalid' if invalid else 'fit' if count else 'excluded')
            color = '#b45309' if invalid else '#0e7490' if count else 'currentColor'
            out += f'<div data-fold-time="{i}" data-fold-group="{group}" data-fold-status="{status}" style="min-width:0;border:1px solid currentColor;border-inline-start:4px solid {color};border-radius:.3rem;padding:.45rem;overflow-wrap:anywhere">'
            out += f'<strong>{count} / {available}</strong>'
            status_text = ('Fuite : inclus','Leakage: included') if invalid else ('Ajustement autorisé','Eligible fit') if count else ('Non utilisé pour ajuster','Not used to fit')
            out += t(*status_text,'p')+'</div>'
    out += '</div><div style="border-top:1px solid currentColor;padding-top:.45rem">'
    out += t('Nombre de prélèvements utilisés pour apprendre : '+str(data['total']), 'Samples used to fit: '+str(data['total']),'strong')
    out += t(f'Dont {data["heldout"]} chez la personne test et {data["postdose"]} après dose.', f'Including {data["heldout"]} from the held-out person and {data["postdose"]} postdose.','p')
    out += t('La ligne pré-dose du sujet test sert uniquement à la projection finale avec les transformations figées ; son résultat PK sert à l’évaluation. Aucun score prédictif ni PCA réelle n’est calculé.', 'The held-out predose row is only projected using the frozen transformations; its PK outcome is used for evaluation. No predictive score or actual PCA is computed.','p')
    return out+'</div></figure>'


def nested_tuning_plan(choice):
    """One fictional inner split of a 32-person outer holdout; no fitted model."""
    if choice not in ('prefit','nested','outer'):
        raise ValueError('Unknown tuning choice')
    fit = (25,0,0) if choice == 'nested' else (25,6,0)
    tune = (0,0,1) if choice == 'outer' else (0,6,0)
    stages = (fit,tune,(25,6,0),(0,0,1))
    invalid = ((0,1),) if choice == 'prefit' else ((1,2),(3,2)) if choice == 'outer' else ()
    return dict(stages=stages,invalid=invalid)


def nested_tuning_figure(choice):
    plan = nested_tuning_plan(choice)
    labels = [('Ajuster avant le choix de k','Fit before choosing k'),('Comparer les k candidats','Compare candidate k values'),('Réajuster avec k fixé','Refit with fixed k'),('Évaluer le test externe','Evaluate outer test')]
    groups = [('Train interne (25)','Inner train (25)'),('Validation interne (6)','Inner validation (6)'),('Test externe (1)','Outer test (1)')]
    out = f'<figure data-nested-figure="{choice}" data-nested-invalid="{len(plan["invalid"])}" style="margin:.75rem 0;min-width:0;max-width:100%">'
    out += '<figcaption>'+t('Un pli externe, une partition interne fictive','One outer fold, one fictional inner split')+'</figcaption>'
    out += t('25 + 6 = 31 personnes d’apprentissage externe ; une personne reste réservée. Chaque ligne représente l’utilisation des personnes à une étape.', '25 + 6 = 31 outer training people; one person remains held out. Each row represents how people are used at a stage.','p')
    out += '<div style="display:grid;grid-template-columns:repeat(3,minmax(0,1fr));gap:.3rem;margin:.5rem 0">'
    for fr,en in groups:
        out += '<div style="font-size:.9em;font-weight:600;min-width:0;overflow-wrap:break-word">'+t(fr,en)+'</div>'
    for i,counts in enumerate(plan['stages']):
        out += '<div style="grid-column:1/-1;font-weight:600;margin-top:.4rem">'+t(*labels[i])+'</div>'
        for j,count in enumerate(counts):
            invalid=(i,j) in plan['invalid']
            color='#b45309' if invalid else '#0e7490' if count else 'currentColor'
            out += f'<div data-nested-stage="{i}" data-nested-group="{j}" data-nested-count="{count}" data-nested-status="{"invalid" if invalid else "used" if count else "excluded"}" style="min-width:0;padding:.35rem;border:1px solid currentColor;border-inline-start:4px solid {color};border-radius:.3rem;overflow-wrap:break-word">'
            out += f'<strong>{count}</strong>'
            out += '<div style="font-size:.85em">'+t(*(('Fuite','Leakage') if invalid else ('Utilisé','Used') if count else ('Exclu','Excluded')) )+'</div></div>'
    out += '</div>'
    out += t('Dans une validation imbriquée complète, on répète les partitions internes en apprenant tous les prétraitements sur chaque train interne ; le choix de k se fonde sur les erreurs internes. On réajuste ensuite sur les 31 personnes, puis on évalue une seule fois la personne externe. Les effectifs sont fictifs : ni PCA, ni MAE, ni gain prédictif n’est calculé.', 'In full nested validation, inner splits are repeated, with all learned preprocessing fitted on each inner training set; k is chosen from inner errors. The model is then refitted on all 31 people, and the outer person is evaluated once. Counts are fictional: no PCA, MAE, or predictive gain is calculated.','p')
    return out+'</figure>'


def weighted_tuning_rows():
    """Fictional inner validation errors, for the same 31 people in two disjoint folds."""
    counts = (6,25)
    return tuple(dict(k=k,maes=maes,fold_mean=sum(maes)/2,person_mean=sum(n*m for n,m in zip(counts,maes))/sum(counts)) for k,maes in [(1,(2,8)),(2,(9,5))])


def weighted_tuning_figure(choice):
    """Common scale reveals reversal between two estimands; no fitted models."""
    if choice not in ('fold','person','outer'):
        raise ValueError('Unknown weighting choice')
    out = '<figure data-weighted-tuning="'+choice+'" style="margin:.75rem 0;max-width:100%;min-width:0"><figcaption>'+t('Même validation interne, deux agrégations (unités fictives)','Same inner validation, two aggregations (fictional units)')+'</figcaption>'
    for metric,labels in [('fold_mean',('Moyenne des deux plis','Mean of two folds')),('person_mean',('MAE par personne (31)','Per-person MAE (31)'))]:
        out += '<p><strong>'+t(*labels)+'</strong></p>'
        for row in weighted_tuning_rows():
            value=row[metric]
            out += f'<div data-weighted-metric="{metric}" data-weighted-k="{row["k"]}" data-weighted-value="{value:.9f}" style="margin:.35rem 0;min-width:0"><div style="display:flex;justify-content:space-between;gap:.5rem"><span>k = {row["k"]}</span><strong>'+t(f'{value:.2f}'.replace('.',','),f'{value:.2f}')+'</strong></div>'
            out += f'<div aria-hidden="true" style="border:1px solid currentColor;height:1rem;border-radius:.2rem"><div style="width:{value/10*100:.6f}%;height:100%;background:#0e7490"></div></div></div>'
        out += '<div aria-hidden="true" style="display:flex;justify-content:space-between;font-size:.85em"><span>0</span><span>5</span><span>10</span></div>'
    out += t('Échelle commune 0–10. La moyenne des plis favorise k = 1 (5 contre 7) ; la MAE par personne favorise k = 2 (5,77 contre 6,84). Le critère doit être fixé avant de regarder le test externe. Aucun ajustement ni score externe n’est calculé ici.','Common 0–10 scale. The mean of folds favors k = 1 (5 versus 7); per-person MAE favors k = 2 (5.77 versus 6.84). Prespecify the criterion before inspecting the outer test. No fitting or outer score is calculated here.','p')
    return out+'</figure>'


def matched_availability_rows():
    """Synthetic held-out absolute errors; absent omics predictions stay absent."""
    return tuple(zip("ABCDEF", (1,3,5,9,9,9), (3,4,5,None,None,None)))


def matched_availability_metrics():
    rows = matched_availability_rows()
    matched = [r for r in rows if r[2] is not None]
    return (sum(r[1] for r in rows)/len(rows),
            sum(r[1] for r in matched)/len(matched),
            sum(r[2] for r in matched)/len(matched))


def matched_availability_table():
    out = '<table class="paired-errors" data-availability-table><caption>'+t('Erreurs absolues hors apprentissage (unités fictives)','Held-out absolute errors (fictional units)')+'</caption><thead><tr>'
    for fr,en in [('Sujet','Person'),('Clinique','Clinical'),('Clinique + omiques','Clinical + omics')]:
        out += '<th scope="col">'+t(fr,en)+'</th>'
    out += '</tr></thead><tbody>'
    for person,clinical,augmented in matched_availability_rows():
        out += f'<tr data-person="{person}" data-clinical="{clinical}" data-augmented="{augmented if augmented is not None else ""}"><th scope="row">{person}</th><td>{clinical}</td><td>'
        out += str(augmented) if augmented is not None else t('Non disponible','Unavailable')
        out += '</td></tr>'
    return out+'</tbody></table>'


def matched_availability_figure():
    all_clinical, matched_clinical, matched_augmented = matched_availability_metrics()
    out = '<figure data-availability-figure style="margin:.75rem 0;min-width:0"><figcaption>'+t('Même échelle, deux comparaisons : MAE (unités fictives)','Same scale, two comparisons: MAE (fictional units)')+'</figcaption>'
    for label, rows in [(('Comparaison non appariée (6 contre 3)','Unmatched comparison (6 versus 3)'), [('all',all_clinical,('Clinique (n = 6)','Clinical (n = 6)')),('augmented',matched_augmented,('Enrichi (n = 3)','Augmented (n = 3)'))]), (('Comparaison appariée (A, B, C)','Matched comparison (A, B, C)'), [('matched',matched_clinical,('Clinique (n = 3)','Clinical (n = 3)')),('augmented',matched_augmented,('Enrichi (n = 3)','Augmented (n = 3)'))])]:
        out += '<p><strong>'+t(*label)+'</strong></p>'
        for key,value,names in rows:
            out += f'<div data-availability-metric="{key}" data-availability-value="{value:g}" style="margin:.35rem 0"><div style="display:flex;justify-content:space-between;gap:.5rem"><span>'+t(*names)+f'</span><strong>{value:g}</strong></div><div aria-hidden="true" style="border:1px solid currentColor;height:1rem;border-radius:.2rem"><div style="width:{value/6*100:.6f}%;height:100%;background:#0e7490"></div></div></div>'
        out += '<div aria-hidden="true" style="display:flex;justify-content:space-between"><span>0</span><span>3</span><span>6</span></div>'
    return out+t('ΔMAE : 4 − 6 = −2 (non apparié) ; 4 − 3 = +1 (apparié). La seconde comparaison est valide pour les trois sujets ayant des omiques, pas pour l’ensemble des six.','ΔMAE: 4 − 6 = −2 (unmatched); 4 − 3 = +1 (matched). The second comparison is valid for the three people with omics, not for all six.','p')+'</figure>'


def practice(base):
    boot = paired_bootstrap_examples()
    def interval(key,fr):
        count,lo,hi=boot[key]
        fmt=lambda v: str(v).replace('-', '−').replace('.',',' if fr else '.')
        return '['+fmt(lo)+' ; '+fmt(hi)+']'
    exercises = [
      ('Débutant','Beginner','Identifier la cible PK','Identify the PK endpoint',
       'Dans une étude, vous mesurez l’activité CYP sur hépatocytes, l’AUC du médicament chez des volontaires et un score ARN. Quelle mesure constitue une cible PK clinique ?',
       'A study measures CYP activity in hepatocytes, drug AUC in volunteers and an RNA score. Which measurement is a clinical PK endpoint?',
       'L’AUC du médicament mesurée chez les volontaires. L’activité CYP est un intermédiaire mécanistique ; le score ARN est un prédicteur candidat.',
       'Drug AUC measured in volunteers. CYP activity is a mechanistic intermediate; the RNA score is a candidate predictor.'),
      ('Intermédiaire','Intermediate','Calculer un gain incrémental','Calculate incremental gain',
       'Dans le benchmark metformine public, le MAE de CLr est de 115,1113 avec les covariables cliniques et de 118,1449 avec les omiques en plus. Calculez la différence et interprétez son signe.',
       'In the public metformin benchmark, CLr MAE is 115.1113 with clinical covariates and 118.1449 with added omics. Calculate the difference and interpret its sign.',
       '118,1449 − 115,1113 = +3,0336 (environ +2,64 %). Le MAE augmente ; la valeur ajoutée n’est pas démontrée. Unités numériques de la source ; unités physiques non confirmées.',
       '118.1449 − 115.1113 = +3.0336 (about +2.64%). MAE increases; added value is not established. Numeric source units; physical units unconfirmed.'),
      ('Suite : application','Follow-up: application','Comparer des erreurs appariées','Compare paired errors',
       'Exemple entièrement fictif, distinct du benchmark metformine. Voici les erreurs absolues de deux modèles pour les mêmes quatre personnes du test. Calculez la différence des MAE, puis choisissez la conclusion défendable.',
       'Entirely fictional example, distinct from the metformin benchmark. These are absolute errors from two models for the same four test participants. Calculate the difference in MAE, then choose the defensible conclusion.',
       'MAE clinique = (8 + 2 + 6 + 4)/4 = 5 ; MAE enrichie = (3 + 5 + 4 + 6)/4 = 4,5. Les différences appariées sont −5, +3, −2, +2 ; leur moyenne est −0,5 unité fictive (−10 % par rapport à la référence). Deux personnes s’améliorent et deux se dégradent. L’avantage moyen observé ne suffit pas pour conclure à un gain généralisable : évaluez l’incertitude de la différence appariée, par exemple en rééchantillonnant les personnes, et confirmez sur une cohorte indépendante.',
       'Clinical MAE = (8 + 2 + 6 + 4)/4 = 5; augmented MAE = (3 + 5 + 4 + 6)/4 = 4.5. Paired differences are −5, +3, −2, +2; their mean is −0.5 fictional units (−10% relative to baseline). Two participants improve and two worsen. The observed mean advantage does not establish a generalizable gain: assess uncertainty in the paired difference, e.g. by resampling participants, and confirm in an independent cohort.'),
      ('Avancé','Advanced','Préserver l’appariement dans le bootstrap','Preserve pairing in the bootstrap',
       'Reprenez les quatre personnes fictives A–D : erreurs cliniques 8, 2, 6, 4 ; enrichies 3, 5, 4, 6. ΔMAE = −0,5 unité fictive. Pour obtenir un intervalle descriptif de ΔMAE, quelle stratégie de rééchantillonnage choisissez-vous ? Comparez son résultat aux deux alternatives.',
       'Use the same four fictional people A–D: clinical errors 8, 2, 6, 4; augmented errors 3, 5, 4, 6. ΔMAE = −0.5 fictional units. Which resampling scheme gives a descriptive interval for ΔMAE? Compare its result with the two alternatives.',
       f"Chaque tirage de quatre personnes avec remise conserve les paires et leurs différences (−5, +3, −2, +2). Il y a 4⁴ = {boot['paired'][0]} tirages ordonnés équiprobables. Les quantiles 2,5 et 97,5 % de leur moyenne (interpolation linéaire au rang (N−1)p) donnent {interval('paired',True)}. Zéro est inclus : le gain moyen observé n’est pas établi au-delà de cet échantillon. Avec quatre personnes, cet intervalle est seulement une illustration descriptive ; ce n’est ni une garantie de couverture ni un test d’équivalence.",
       f"Each draw of four people with replacement preserves pairs and their differences (−5, +3, −2, +2). There are 4⁴ = {boot['paired'][0]} equally likely ordered resamples. The 2.5th and 97.5th percentiles of their means (linear interpolation at rank (N−1)p) give {interval('paired',False)}. Zero is included: the observed mean gain is not established beyond this sample. With four people, this interval is only a descriptive illustration, neither a coverage guarantee nor an equivalence test."),
      ('Avancé','Advanced','Éviter la fuite temporelle et statistique','Avoid temporal and statistical leakage',
       'Dans un plan fictif avec 32 participants, un prélèvement avant dose et deux après dose par personne, et validation leave-one-person-out, quelles lignes peuvent apprendre une PCA pré-dose ?',
       'In a fictional 32-person study with one predose and two postdose samples per person and leave-one-person-out validation, which rows may be used to fit a predose PCA?',
       'Utiliser uniquement les prélèvements pré-dose des 31 personnes d’apprentissage. Imputation, normalisation et PCA sont apprises dans ce pli ; le sujet laissé de côté est projeté sans réestimation.',
       'Use only predose samples from the 31 training people. Fit imputation, scaling and PCA within this fold; project the held-out person without refitting.'),
      ('Avancé','Advanced','Choisir le nombre de composantes sans réutiliser le test','Choose component count without reusing the test set',
       'Même pli externe : 31 personnes pré-dose pour apprendre, une personne réservée. Une partition interne contient 25 sujets d’apprentissage et 6 de validation. Le nombre de composantes k de la PCA doit être choisi à partir d’erreurs de prédiction PK. Quelle stratégie conserve une évaluation externe indépendante ?',
       'Same outer fold: 31 predose people for training, one held-out person. An inner split contains 25 training and 6 validation people. PCA component count k is chosen from PK prediction errors. Which strategy preserves independent outer evaluation?',
       'Apprendre la PCA et le modèle dans chaque train interne, prédire les validations internes sans réestimation et choisir k avec leurs erreurs. Réapprendre sur les 31 sujets avec k fixé, puis prédire le sujet externe une seule fois. La validation interne n’est pas le test externe.',
       'Fit PCA and the model within each inner training set, predict inner validation people without refitting, and choose k using their errors. Refit on all 31 with fixed k, then predict the outer person once. Inner validation is not the outer test.'),
      ('Suite : application','Follow-up: application','Choisir k selon le critère préspécifié','Choose k using the prespecified criterion',
       'Exemple fictif : les 31 personnes d’apprentissage externe sont réparties en deux plis internes de validation de 6 et 25 personnes. Après ajustement dans leurs trains respectifs, k = 1 donne des MAE de 2 et 8 ; k = 2 donne 9 et 5, dans des unités fictives. Chaque personne doit avoir le même poids dans la MAE de sélection. Quel k retenir avant le test externe ?',
       'Fictional example: the 31 outer-training people are divided into two inner validation folds of 6 and 25 people. After fitting in their respective training sets, k = 1 gives MAEs of 2 and 8; k = 2 gives 9 and 5, in fictional units. Each person must have equal weight in the selection MAE. Which k should be chosen before outer testing?',
       'k = 2. La MAE pondérée par personne vaut (6 × 2 + 25 × 8)/31 = 6,84 pour k = 1 et (6 × 9 + 25 × 5)/31 = 5,77 pour k = 2. La moyenne non pondérée donne 5 et 7 : elle compare un autre objectif. Un même poids par personne est le critère fixé ici ; les données et erreurs sont fictives.',
       'k = 2. Per-person MAE is (6 × 2 + 25 × 8)/31 = 6.84 for k = 1 and (6 × 9 + 25 × 5)/31 = 5.77 for k = 2. The unweighted mean gives 5 and 7: it targets a different objective. Equal person weight is the prespecified criterion here; data and errors are fictional.'),
      ('Avancé','Advanced','Détecter un faux gain lié à la disponibilité omique','Detect a false gain due to omics availability',
       'Six sujets réservés ont une erreur clinique ; seuls A, B et C ont aussi une prédiction enrichie. Les erreurs sont absolues et fictives. Quel ΔMAE (enrichi − clinique) répond à la question de la valeur ajoutée sur les mêmes sujets ?',
       'Six held-out people have clinical errors; only A, B and C also have augmented predictions. These are fictional absolute errors. Which delta MAE (augmented minus clinical) addresses incremental value in the same people?',
       'Sur A, B et C, la MAE clinique est (1 + 3 + 5)/3 = 3 et la MAE enrichie (3 + 4 + 5)/3 = 4 : ΔMAE = +1 unité. Comparer à la MAE clinique des six (6) donne −2, mais confond performance et sélection des sujets. Le résultat apparié ne démontre ni une dégradation généralisable ni la performance chez D, E et F ; étudier la disponibilité omique et valider sur une population cible indépendante.',
       'In A, B and C, clinical MAE is (1 + 3 + 5)/3 = 3 and augmented MAE is (3 + 4 + 5)/3 = 4: delta MAE = +1 unit. Comparing to clinical MAE in all six (6) gives −2 but confounds performance with participant selection. The matched result establishes neither generalizable deterioration nor performance in D, E and F; investigate omics availability and validate in an independent target population.')
    ]
    out = '<section class="small-hero">'+a('','Retour à Omics2PK','Back to Omics2PK',base=base)+t('Exercices','Practice','h1')+t('Résolvez chaque problème indépendamment avant de consulter sa correction.','Solve each problem independently before revealing its worked answer.','p','lede')+'</section>'
    choices = [
      ('endpoint', [
        ('activity', 'Activité CYP sur hépatocytes', 'CYP activity in hepatocytes',
         'Incorrect : cette mesure in vitro peut éclairer un mécanisme de clairance, mais ce n’est pas une exposition ou une clairance clinique mesurée chez le volontaire.',
         'Incorrect: this in vitro measurement can inform a clearance mechanism, but is not clinical exposure or clearance measured in the volunteer.'),
        ('auc', 'AUC du médicament chez les volontaires', 'Drug AUC in volunteers',
         'Exact : l’AUC observée décrit l’exposition systémique du médicament. Le score ARN peut être testé comme prédicteur de cette cible.',
         'Correct: observed AUC describes systemic drug exposure. The RNA score can be tested as a predictor of this endpoint.'),
        ('rna', 'Score ARN', 'RNA score',
         'Incorrect : le score ARN est une variable moléculaire candidate. Une association avec l’AUC ne transforme pas le score en mesure PK clinique.',
         'Incorrect: the RNA score is a candidate molecular predictor. Association with AUC does not turn the score into a clinical PK measurement.')
      ]),
      ('gain', [
        ('negative', '−3,0336 : amélioration', '−3.0336: improvement',
         'Incorrect : vous avez inversé la soustraction. Pour ΔMAE = MAE enrichi − MAE clinique, 118,1449 − 115,1113 est positif.',
         'Incorrect: the subtraction is reversed. For delta MAE = enriched minus clinical MAE, 118.1449 − 115.1113 is positive.'),
        ('positive', '+3,0336 : erreur plus grande', '+3.0336: higher error',
         'Exact : l’erreur absolue moyenne augmente d’environ 2,64 %. Le signe ne démontre ni une dégradation généralisable ni une équivalence ; il faut aussi considérer l’incertitude.',
         'Correct: mean absolute error increases by about 2.64%. The sign establishes neither generalizable deterioration nor equivalence; uncertainty must also be considered.'),
        ('relative', '+3,0336 % : gain', '+3.0336%: gain',
         'Incorrect : 3,0336 est une différence dans les unités numériques source, pas un pourcentage. Le changement relatif est 3,0336 / 115,1113 × 100, soit environ +2,64 % d’erreur.',
         'Incorrect: 3.0336 is a difference in numeric source units, not a percentage. Relative change is 3.0336 / 115.1113 × 100, about +2.64% error.')
      ]),
      ('paired-gain', [
        ('universal', 'Le modèle enrichi améliore la prédiction de chaque personne et son gain est prouvé.', 'The augmented model improves every person’s prediction and its gain is proven.',
         'Incorrect : les erreurs augmentent pour les personnes B et D. Une moyenne plus faible sur quatre personnes ne prouve pas un bénéfice individuel ni un gain généralisable.',
         'Incorrect: errors increase for participants B and D. A lower mean across four people proves neither individual benefit nor generalizable gain.'),
        ('bounded', 'Avantage moyen observé sur ces quatre personnes ; incertitude et validation indépendante nécessaires.', 'Mean advantage observed among these four people; uncertainty and independent validation are needed.',
         'Exact : la différence appariée moyenne est −0,5 unité fictive. Les deux modèles ont été comparés sur les mêmes personnes ; il faut encore quantifier l’incertitude et confirmer le gain hors de cet échantillon.',
         'Correct: the mean paired difference is −0.5 fictional units. Both models were compared on the same people; uncertainty and gain outside this sample still need assessment.'),
        ('equivalent', 'Deux personnes s’améliorent et deux se dégradent : les modèles sont équivalents.', 'Two people improve and two worsen: the models are equivalent.',
         'Incorrect : compter les améliorations ne tient pas compte de leur amplitude. Une équivalence nécessiterait une marge définie à l’avance et une analyse adaptée ; elle ne découle pas de ce décompte.',
         'Incorrect: counting improvements ignores their magnitude. Equivalence would require a prespecified margin and an appropriate analysis; it does not follow from these counts.')
      ]),
      ('paired-bootstrap', [
        ('separate','Tirer séparément quatre erreurs cliniques et quatre erreurs enrichies','Independently draw four clinical and four augmented errors',
         f"Incorrect : l’intervalle {interval('separate',True)} ({format(boot['separate'][0], ',').replace(',', ' ')} combinaisons) est plus étroit ici, mais les erreurs d’une même personne ne restent plus ensemble. Ce n’est pas la distribution de la comparaison appariée.",
         f"Incorrect: interval {interval('separate',False)} ({boot['separate'][0]:,} combinations) is narrower here, but one person’s errors are no longer kept together. This is not the distribution of the paired comparison."),
        ('paired','Tirer quatre personnes avec remise, en conservant leurs deux erreurs','Draw four people with replacement, keeping both errors',
         f"Exact : {boot['paired'][0]} tirages donnent {interval('paired',True)}. Cette distribution conserve les différences par personne ; zéro est inclus. L’intervalle est descriptif, sans réajustement ni preuve d’équivalence.",
         f"Correct: {boot['paired'][0]} resamples give {interval('paired',False)}. This distribution preserves person-level differences; zero is included. The interval is descriptive, with no refitting or equivalence claim."),
        ('fixed','Garder la MAE clinique fixe et rééchantillonner les erreurs enrichies seules','Hold clinical MAE fixed and resample only augmented errors',
         f"Incorrect : l’intervalle {interval('fixed',True)} ({boot['fixed'][0]} tirages) traite la référence empirique comme connue exactement. Sa variabilité et sa dépendance avec le modèle enrichi sont perdues.",
         f"Incorrect: interval {interval('fixed',False)} ({boot['fixed'][0]} draws) treats the empirical baseline as known exactly. Its variability and dependence on the augmented model are lost.")
      ]),
      ('leakage', [
        ('all', 'Pré-dose des 32 personnes', 'Predose samples from all 32 people',
         'Incorrect : la PCA est non supervisée, mais son centrage et ses axes seraient informés par le sujet test. Apprenez-les seulement sur les 31 personnes d’entraînement.',
         'Incorrect: PCA is unsupervised, but its centering and axes would use the test person. Fit them using only the 31 training people.'),
        ('train', 'Pré-dose des 31 personnes d’entraînement', 'Predose samples from the 31 training people',
         'Exact : apprenez imputation, normalisation et axes dans le pli d’entraînement, puis appliquez-les sans réestimation à la personne test.',
         'Correct: fit imputation, scaling and axes within the training fold, then apply them to the test person without refitting.'),
        ('post', 'Tous les temps des 31 personnes', 'All time points from the 31 people',
         'Incorrect : même si les personnes sont séparées, une PCA apprise sur des prélèvements post-dose peut incorporer un état moléculaire induit par le traitement. Pour cette PCA pré-dose, excluez ces mesures.',
         'Incorrect: even with person-level separation, PCA fitted on postdose samples can incorporate a treatment-induced molecular state. Exclude these measurements for this predose PCA.')
      ]),
      ('nested-tuning', [
        ('prefit','Apprendre la PCA sur les 31 personnes avant de construire les plis internes','Fit PCA on all 31 before constructing the inner folds',
         'Incorrect : les six personnes de validation interne ont déjà influencé le prétraitement. Même sans leur cible PK, cette PCA met la sélection de k dans une situation différente d’une prédiction réellement hors échantillon interne.',
         'Incorrect: the six inner validation people already influenced preprocessing. Even without their PK outcomes, this PCA makes selection of k different from genuinely held-out inner prediction.'),
        ('nested','Apprendre et évaluer dans les plis internes, réajuster sur les 31 avec k fixé','Fit and evaluate within inner folds, refit on all 31 with k fixed',
         'Exact : le sujet externe est entièrement réservé jusqu’à l’évaluation. Les six validations internes servent au choix de k, pas à l’ajustement de leur propre PCA. Après choix, les 31 peuvent servir au réajustement.',
         'Correct: the outer person is fully held out until evaluation. The six inner validation people inform selection of k, not fitting their own PCA. After selection, all 31 can be used for refitting.'),
        ('outer','Choisir k avec l’erreur de la personne réservée, puis rapporter cette erreur','Choose k using the held-out person’s error, then report that error',
         'Incorrect : le test externe est réutilisé pour choisir k et pour évaluer ce choix. Le score peut être optimiste ; il faut une nouvelle évaluation indépendante.',
         'Incorrect: the outer test is reused to choose k and evaluate that choice. The score can be optimistic; a new independent evaluation is required.')
      ]),
      ('weighted-tuning', [
        ('fold','k = 1 : moyenner les deux MAE des plis','k = 1: average the two fold MAEs',
         'À revoir : 5 contre 7 est correct pour une moyenne des plis, mais le petit pli reçoit alors le même poids que le grand. Ce n’est pas le critère par personne demandé.',
         'Review: 5 versus 7 is correct for a fold average, but the small fold receives the same weight as the large fold. This is not the requested per-person criterion.'),
        ('person','k = 2 : pondérer les MAE par les effectifs','k = 2: weight fold MAEs by participant counts',
         'Exact : 5,77 est inférieur à 6,84 pour la MAE par personne. Fixer k = 2 puis réajuster sur les 31 personnes avant de tester.',
         'Correct: 5.77 is lower than 6.84 for per-person MAE. Lock k = 2 then refit on the 31 people before testing.'),
        ('outer','Choisir k selon l’erreur du sujet externe','Choose k using the held-out person’s error',
         'À revoir : cela utilise le test comme validation et rend son évaluation dépendante du choix de k. La MAE de sélection doit provenir des plis internes.',
         'Review: this uses the test as validation and makes its evaluation depend on the choice of k. Selection MAE must come from the inner folds.')
      ])
      ,('availability', [
         ('naive','−2 : gain de l’enrichissement','−2: benefit from augmentation',
          'Incorrect : les deux moyennes portent sur des sujets différents. Une baisse apparente ne démontre pas un gain incrémental.',
          'Incorrect: the two means concern different people. An apparent reduction does not demonstrate incremental benefit.'),
         ('zero','−4 : remplacer les erreurs manquantes par zéro','−4: replace missing errors with zero',
          'Incorrect : une prédiction absente n’est pas une prédiction parfaite. (3 + 4 + 5)/6 = 2 donne −4 face à 6, mais cette imputation ne mesure pas la performance.',
          'Incorrect: a missing prediction is not a perfect prediction. (3 + 4 + 5)/6 = 2 gives −4 versus 6, but this imputation does not measure performance.'),
         ('matched','+1 : erreur moyenne plus grande sur A, B et C','+1: higher mean error in A, B and C',
          'Exact : 4 − 3 = +1 sur les trois mêmes sujets. Aucun gain observé sur ce sous-groupe ; aucune conclusion directe pour les trois autres.',
          'Correct: 4 − 3 = +1 in the same three people. No observed benefit in this subgroup; no direct conclusion for the other three.')
       ])
    ]
    orders = ((0,1,2),(1,2,0),(2,0,1),(2,0,1),(2,0,1),(2,0,1),(2,0,1),(1,0,2))
    for (lfr,len_,hfr,hen,qfr,qen,afr,aen),(key,options),order in zip(exercises,choices,orders,strict=True):
        options = [options[i] for i in order]
        anchor = ' id="paired-errors"' if key == 'paired-gain' else (' id="paired-bootstrap"' if key == 'paired-bootstrap' else (' id="predose-fold"' if key == 'leakage' else (' id="nested-tuning"' if key == 'nested-tuning' else (' id="weighted-tuning"' if key == 'weighted-tuning' else ''))))
        if key == 'availability':
            anchor = ' id="availability"'
        out += '<section class="course-step"'+anchor+' data-practice-case="'+key+'"><div class="step-number">?</div><div>'+t(lfr,len_,'p')+t(hfr,hen,'h2')+t(qfr,qen,'p')
        if key == 'paired-gain':
            out += paired_gain_calculation()
        if key == 'availability':
            out += matched_availability_table()
        out += '<div class="practice-choices" role="group" aria-labelledby="practice-'+key+'-prompt">'+t('Choisissez une réponse','Choose an answer','p').replace('<p ', '<p id="practice-'+key+'-prompt" ',1)
        for value,ofr,oen,ffr,fen in options:
            out += '<button type="button" disabled aria-pressed="false" data-practice-choice="'+value+'">'+t(ofr,oen)+'</button>'
        out += '</div><div class="practice-feedback" role="status" aria-live="polite">'
        for value,ofr,oen,ffr,fen in options:
            if key == 'paired-bootstrap':
                out += '<div hidden data-practice-feedback="'+value+'">'+t(ffr,fen,'p')+paired_bootstrap_figure(boot,(value,))+'</div>'
            elif key == 'leakage':
                out += '<div hidden data-practice-feedback="'+value+'">'+t(ffr,fen,'p')+predose_fold_figure(value)+'</div>'
            elif key == 'nested-tuning':
                out += '<div hidden data-practice-feedback="'+value+'">'+t(ffr,fen,'p')+nested_tuning_figure(value)+'</div>'
            elif key == 'weighted-tuning':
                out += '<div hidden data-practice-feedback="'+value+'">'+t(ffr,fen,'p')+weighted_tuning_figure(value)+'</div>'
            elif key == 'availability':
                out += '<div hidden data-practice-feedback="'+value+'">'+t(ffr,fen,'p')+matched_availability_figure()+'</div>'
            else:
                out += t(ffr,fen,'p').replace('<p ', '<p hidden data-practice-feedback="'+value+'" ',1)
        out += '</div><button type="button" disabled class="practice-reset" data-practice-reset>'+t('Réessayer','Try again')+'</button><details class="method-note"><summary>'+t('Voir la correction','Reveal worked answer')+'</summary>'+t(afr,aen,'p')
        if key == 'paired-bootstrap':
            out += paired_bootstrap_figure(boot,('paired','separate','fixed'))
        if key == 'leakage':
            out += predose_fold_figure('train')
        if key == 'nested-tuning':
            out += nested_tuning_figure('nested')+'<p>'+t('Principe méthodologique :','Methodological principle:')+' <a href="https://doi.org/10.1186/1471-2105-7-91">Varma &amp; Simon (2006)</a>.</p>'
        if key == 'weighted-tuning':
            out += weighted_tuning_figure('person')
        if key == 'availability':
            out += matched_availability_figure()
        out += '</details>'
        if key in ('paired-gain','paired-bootstrap','availability'):
            out += '<p>'+a('guide/#interpret-gain','Revoir la méthode d’interprétation du gain','Review the method for interpreting gain',base=base)+'</p>'
        out += '</div></section>'
    out += '<noscript>'+t('Activez JavaScript pour vérifier les calculs et répondre aux choix ; les corrections détaillées restent disponibles.','Enable JavaScript to check calculations and select answers; worked answers remain available.')+'</noscript>'
    return out+'<section class="section">'+a('guide/','Revoir le cours','Review the course',base=base)+' · '+a('demo/#metformin','Consulter le benchmark public','Review the public benchmark',base=base)+' · '+a('analyze/#study-design','Vérifier l’appariement dans un protocole','Check pairing in a study design',base=base)+'</section>'

def learn(base):
    # Legacy route kept for old links; the navigation now points to /guide/.
    return guide(base)

def availability_review_tool(base):
    fields = [('total','Nombre de sujets évalués par la référence clinique','People evaluated by clinical baseline'),('paired','Nombre de sujets évalués par les deux modèles','People evaluated by both models'),('full','MAE clinique : tous les sujets','Clinical MAE: all people'),('matched','MAE clinique : sujets appariés','Clinical MAE: matched people'),('augmented','MAE enrichie : mêmes sujets appariés','Augmented MAE: same matched people')]
    controls = ''.join('<div class="design-check"><label for="avail-'+key+'">'+t(fr,en)+'</label><input id="avail-'+key+'" data-availability-input="'+key+'" type="text" inputmode="'+('numeric' if key in ('total','paired') else 'decimal')+'" autocomplete="off"></div>' for key,fr,en in fields)
    return ('<section id="availability-review" class="construction study-design" data-testid="availability-review">'+t('Comparer les performances sur une cohorte appariée','Compare performance on a matched cohort','h2')
      +t('Outil pratique : utilisez uniquement des effectifs agrégés et des MAE hors apprentissage calculées dans les mêmes unités, sur la même cible et les mêmes partitions pertinentes. Ne saisissez ni identifiant ni donnée individuelle. Rien n’est envoyé ni enregistré.','Practical tool: enter only aggregate counts and held-out MAEs computed in the same units, for the same endpoint and relevant splits. Enter no identifier or individual data. Nothing is sent or stored.','p')
      +'<div class="design-controls">'+controls+'</div><div class="actions"><button type="button" class="btn btn-outline" data-availability-example>'+t('Charger l’exemple fictif','Load fictional example')+'</button> <button type="button" class="btn btn-outline" data-availability-reset>'+t('Réinitialiser','Reset')+'</button></div><div role="status" aria-live="polite" data-availability-output></div>'
      +t('La couverture est celle de l’échantillon évalué, pas de la population cible. Le calcul ne vérifie ni les identifiants, ni l’indépendance, ni l’incertitude ; une différence descriptive n’établit pas un bénéfice généralisable. Utilisez des MAE calculées par personne, non une moyenne non pondérée de plis.','Coverage concerns the evaluated sample, not the target population. The calculation does not verify identities, independence or uncertainty; a descriptive difference does not establish generalizable benefit. Use person-weighted MAEs, not an unweighted fold mean.','p')
      +'<p>'+a('practice/#availability','Comprendre le piège du gain apparent','Understand the apparent-gain pitfall',base=base)+'</p><noscript>'+t('JavaScript est requis pour calculer les agrégats.','JavaScript is required to calculate aggregates.')+'</noscript></section>')


def study_design_tool(base):
    rows = [
      [
        "target",
        "La cible PK et l’usage prévu sont-ils fixés avant l’analyse ?",
        "Are the PK target and intended use fixed before analysis?"
      ],
      [
        "timing",
        "Les prédicteurs seront-ils disponibles au moment de la prédiction ?",
        "Will predictors be available at prediction time?"
      ],
      [
        "alignment",
        "Les données PK et omiques correspondent-elles aux mêmes personnes et visites pertinentes ?",
        "Do PK and omics data match the same people and relevant visits?"
      ],
      [
        "baseline",
        "Le comparateur clinique/PGx et le modèle enrichi utilisent-ils les mêmes personnes et partitions ?",
        "Do the clinical/PGx baseline and augmented model use the same people and splits?"
      ],
      [
        "leakage",
        "Prétraitement, sélection et réglage sont-ils appris uniquement dans les données d’entraînement ?",
        "Are preprocessing, feature selection and tuning learned only from training data?"
      ],
      [
        "evaluation",
        "L’évaluation est-elle séparée au niveau patient, avec comparaison appariée et incertitude ?",
        "Is evaluation separated at patient level, with paired comparison and uncertainty?"
      ]
    ]
    controls = []
    for key, fr, en in rows:
        controls.append('<div class="design-check"><label for="design-'+key+'">'+t(fr,en)+'</label>'
            '<select id="design-'+key+'" data-design-answer="'+key+'">'
            +t('Non renseigné','Not documented','option').replace('<option ','<option value="unknown" ',1)
            +t('Non','No','option').replace('<option ','<option value="no" ',1)
            +t('Oui, documenté','Yes, documented','option').replace('<option ','<option value="yes" ',1)
            +'</select></div>')
    return ('<section id="study-design" class="construction study-design" data-testid="study-design-tool">'
        +t('Vérifier un plan d’étude Omics→PK','Check an Omics→PK study design','h2')
        +t('Outil pratique de préparation d’un protocole : répondez à partir de votre plan d’étude, sans données patients. Les réponses ne sont ni enregistrées ni envoyées ; vous pouvez exporter une revue déclarative locale. Aucun score de validation n’est calculé.','Practical protocol preparation tool: answer from your study plan, without patient data. Answers are neither stored nor sent; you can export a local self-review. No validation score is calculated.','p')
        +'<button type="button" class="btn btn-outline" data-design-example>'+t('Charger un exemple fictif','Load a fictional example')+'</button>'
        +'<div data-design-scenario hidden>'+t('Exemple fictif — dossier à corriger','Fictional example — protocol to revise','h3')
        +t('Objectif fixé : prédire l’AUC à partir de données pré-dose. Les prélèvements sont pré-dose, mais leur appariement aux visites PK reste à vérifier. Le modèle clinique et le modèle enrichi utilisent des personnes différentes ; la PCA est apprise avant la séparation et plusieurs visites d’une même personne peuvent se retrouver dans le test. Modifiez le plan ci-dessous à mesure que vous proposez des corrections : les réponses déclarées ne prouvent pas que les corrections ont été réalisées.',
           'Prespecified objective: predict AUC from predose data. Samples are predose, but matching to PK visits remains undocumented. Clinical and augmented models use different people; PCA is fitted before splitting, and visits from the same person can enter the test set. Revise the plan below as you propose corrections: declared answers do not prove that the corrections were performed.','p')+'</div>'
        +'<div class="design-controls">'+''.join(controls)+'</div>'
        +'<p role="status" aria-live="polite" data-design-status></p><ul data-design-actions></ul>'
        +'<details data-design-evidence><summary>'+t('Quelles preuves joindre au protocole ?','What evidence should accompany the protocol?')+'</summary>'
        +t('Exemples de documents à préparer, y compris pour les réponses « oui ». Ce sont des suggestions méthodologiques, pas une certification ; ne saisissez aucune donnée patient ici.','Examples of records to prepare, including for yes answers. These are methodological suggestions, not certification; do not enter any patient data here.','p')
        +'<ul data-design-evidence-list></ul></details>'
        +'<div class="actions"><button type="button" class="btn btn-outline" data-design-export>'+t('Exporter la revue (.txt)','Export review (.txt)')+'</button> <button type="button" class="btn btn-outline" data-design-reset>'+t('Réinitialiser','Reset')+'</button></div>'
        +'<p>'+a('guide/#checklist','Consulter le protocole méthodologique','Review the methodological protocol',base=base)+' · '+a('demo/#metformin','Comparer les erreurs PK dans l’exemple metformine','Compare PK errors in the metformin example',base=base)+'</p>'
        +'<noscript>'+t('JavaScript est nécessaire pour afficher les points à vérifier.','JavaScript is required to display the items needing review.','p')+'</noscript>'
        +'</section>')


def analyze(base):
    return ('<section class="small-hero"><p class="eyebrow">Analyze · en cours / in development</p>'
        +t('L’outil d’analyse Omics2PK n’est pas encore publié','The Omics2PK analysis tool is not published yet','h1')
        +t('Le dépôt contient déjà des moteurs, contrats, tests et benchmarks de recherche. Mais les exposer comme un outil web prêt à analyser des données réelles serait prématuré : le workflow public ne doit ni accepter des données patients, ni donner l’impression qu’une validation Omics→PK générale est acquise.',
           'The repository already contains research engines, contracts, tests and benchmarks. But exposing them as a web tool ready for real data would be premature: the public workflow must neither accept patient data nor imply that general Omics→PK validation has been achieved.','p','lede')+'</section>'
        +study_design_tool(base)+availability_review_tool(base)
        +'<section class="construction" data-testid="analyze-in-progress">'
        '<div class="status-pill">'+t('En cours de développement','In development')+'</div>'
        +t('Ce que devra faire Analyze','What Analyze will eventually do','h2')
        +'<div class="cards">'
        +card('01','Importer un échange MultiOmics qualifié','Import a qualified MultiOmics exchange','Conserver identités, couches, échelles, chronologie et provenance sans recopier les données cliniques protégées dans le site public.','Preserve identities, layers, scales, timing and provenance without copying protected clinical data into the public site.','guide/#checklist','Voir le contrat','See the contract',base=base)
        +card('02','Ajouter la référence PK dans un environnement autorisé','Add PK reference data in an authorized environment','Relier uniquement les mêmes personnes à des covariables cliniques, PGx et PK réellement mesurées.','Link only the same people to clinical covariates, PGx and genuinely measured PK in an authorized environment.','guide/','Voir la méthode','See the method',base=base)
        +card('03','Comparer équitablement les modèles','Compare models fairly','Rapporter le gain incrémental des représentations omiques contre les références sur les mêmes partitions patient/site.','Report incremental performance of omics representations against baselines on identical patient/site partitions.','demo/','Voir les preuves actuelles','See current evidence',base=base)
        +'</div>'
        +'<div class="callout">'+t('Pour l’instant, aucune zone de dépôt de données et aucun bouton « lancer l’analyse » ne sont affichés. Les utilisateurs de recherche avancés peuvent consulter le code et les protocoles reproductibles dans le dépôt GitHub.',
             'For now, no data-upload area and no “run analysis” button are shown. Advanced research users can inspect the reproducible code and protocols in the GitHub repository.','p')+'</div>'
        +'<div class="cta">'+a('demo/','Démo scientifique','Scientific demo',base=base)
        +'<a class="btn btn-outline" href="'+base+'guide/" data-fr="Démo guidée" data-en="Guided demo">Démo guidée</a>'
        +'<a class="btn btn-outline" href="'+REPO+'" target="_blank" rel="noopener noreferrer" data-fr="Code de recherche ↗" data-en="Research code ↗">Code de recherche ↗</a></div>'
        +'</section>')

def disciplines(base):
    return ('<section class="small-hero"><p class="eyebrow">Ecosystem / Écosystème</p>'
         +t('Les plateformes Explain','The Explain platforms','h1')
         +t('Choisissez votre question scientifique : les disciplines sont complémentaires, pas une succession obligatoire.','Choose your scientific question: disciplines are complementary, not a mandatory sequence.','p','lede')+'</section>'
         +'<nav class="cta section" data-testid="ecosystem-links" aria-label="Ecosystem">'+ecosystem_links()+'</nav>'
         +'<section class="ecosystem-boundary">'+t('Application de MultiOmics : Omics2PK','An application of MultiOmics: Omics2PK','h2')
         +t('Une intégration moléculaire traçable doit encore être confrontée aux doses, concentrations, chronologies et covariables authentiques chez les mêmes sujets. La compatibilité technique ne démontre ni gain PK ni validité clinique.','Traceable molecular integration still needs genuine dose, concentration, timing and covariate data in the same subjects. Technical compatibility demonstrates neither PK gain nor clinical validity.','p')
         +a('demo/','Voir les preuves actuelles','Review current evidence',base=base)+'</section>')

def resources(base):
    refs=[
        ('Clinical Omics→PK: metformin n32 predose metabolomics + measured AUC/CLr',REPO+'/blob/main/docs/E3_REAL_METFORMIN33_PREDOSE_384_OMICS_AUC_CLR_HELDOUT_20261018.md'),
        ('Clinical Omics→PK+PGx: Jarmusch predose GNPS MS1 + measured midazolam PK',REPO+'/blob/main/docs/JARMUSCH14_ORIGINAL_GNPS_BIOM_TO_REAL_MIDAZOLAM_PK_20261019.md'),
        ('Same-donor functional E2: Wegler CYP protein → measured in-vitro CLint',REPO+'/blob/main/docs/WEGLER_SOURCE_STRUCTURE_RESULTS_20261016.md'),
        ('100 human livers – original U.S. EPA paired RNA/activity','https://doi.org/10.23719/1519197'),
        ('Original EPA source and multiplicity-corrected numerical results',REPO+'/blob/main/docs/EPA_100_LIVER_EIGHT_CYP_BONFERRONI_REAL_RESULTS_20261017.md'),
        ('Fair single- vs multi-omics → observed PK protocol',REPO+'/blob/main/docs/MULTIMODAL_PK_ABLATION_SOFTWARE_QUALIFICATION_20261019.md'),
        ('Native MultiOmics → Omics2PK exchange contract',REPO+'/blob/main/docs/NATIVE_MULTIOMICS_INTEGRATION.md'),
        ('Research reproducibility and PK protocol',REPO+'/blob/main/docs/E2_NCA_E3_POPPK_PBPK_E4_VALIDATION_PROTOCOL_20261016.md'),
        ('Mavoglurant longitudinal NLME pilot and its limits',REPO+'/blob/main/docs/MAVOGLURANT_2C_NLME_IIV_CL_PILOT.md'),
        ('Source code / license',REPO),
    ]
    return ('<section class="small-hero"><p class="eyebrow">Resources</p>'
      +t('Sources, protocoles et reproductibilité','Sources, protocols and reproducibility','h1')
      +t('Chaque démonstration renvoie à sa source et à son statut de preuve. Aucun fichier individuel protégé n’est redistribué.',
         'Every demonstration links back to its source and evidence status. No protected individual records are redistributed.','p','lede')+'</section><section class="section"><ol class="references">'
      +''.join('<li><a href="'+escape(url,quote=True)+'" target="_blank" rel="noopener noreferrer">'+escape(name)+' ↗</a></li>' for name,url in refs)
      +'</ol></section>')

def document(page,body,base):
    titles={'home':'Omics2PK – omiques vers pharmacocinétique',
            'demo':'Objectif – Omics2PK',
            'game':'Omics2PK Game – Omics2PK',
            'practice':'Exercices – Omics2PK',
            'guide':'Démo guidée – Omics2PK',
            'learn':'Démo guidée – Omics2PK',
            'analyze':'Analyze – en cours – Omics2PK',
            'ecosystem':'Ecosystem – Omics2PK','disciplines':'Ecosystem – Omics2PK','resources':'Resources – Omics2PK'}
    canonical_page={'home':'','learn':'guide'}.get(page,page)
    canonical_url=ROOT+(canonical_page+'/' if canonical_page else '')
    return ('<!doctype html><html lang="fr"><head>'
       '<meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">'
       '<meta name="theme-color" content="#fbfaf8"><meta name="referrer" content="strict-origin-when-cross-origin">'
       '<meta name="description" content="Omics2PK : démonstration scientifique et méthodologie guidée pour tester rigoureusement les liens entre omiques et pharmacocinétique.">'
       '<title>'+titles[page]+'</title><link rel="canonical" href="'+canonical_url+'"><link rel="stylesheet" href="'+base+'assets/styles.css">'
       '<script defer src="'+base+'assets/app.js"></script>' + ('<script type="module" src="'+base+'assets/metformin-game.mjs"></script>' if page=='game' else '') + ('<script type="module" src="'+base+'assets/study-design.mjs"></script>' if page=='analyze' else '') + ('<script type="module" src="'+base+'assets/practice.mjs"></script>' if page=='practice' else '') + '</head><body>'
       '<a href="#content" class="skip-link" data-fr="Aller au contenu" data-en="Skip to content">Aller au contenu</a>'
       '<div class="app">'+nav(base,page)+'<main id="content" class="page-shell">'+body+'</main>'
       '<footer class="site-footer"><div class="footer-shell"><div><strong>Omics2PK</strong>'
       +t('Tester rigoureusement si l’état moléculaire améliore la compréhension ou la prédiction PK.','Rigorously test whether molecular state improves PK understanding or prediction.','p')
       +'</div><nav aria-label="Liens de pied de page">'+a(PMX,'PMx Explain','PMx Explain',base=base,external=True)
       +a(MULTIOMICS,'MultiOmics','MultiOmics',base=base,external=True)
       +a(REPO,'Code source ↗','Source code ↗',base=base,external=True)
       +'</nav></div></footer><div class="disclaimer" role="note">'
       +t('Plateforme de recherche exploratoire — aucun outil clinique de dose.',
          'Exploratory research platform — no clinical dosing tool.','span')
       +'</div></div></body></html>')

def render(out):
    out=Path(out)
    mapping={'home':(Path('index.html'),'.',home),
             'demo':(Path('demo/index.html'),'..',demo),
             'game':(Path('game/index.html'),'..',game),
             'practice':(Path('practice/index.html'),'..',practice),
             'guide':(Path('guide/index.html'),'..',guide),
             'learn':(Path('learn/index.html'),'..',learn),
             'analyze':(Path('analyze/index.html'),'..',analyze),
             'ecosystem':(Path('ecosystem/index.html'),'..',disciplines),
             'disciplines':(Path('disciplines/index.html'),'..',disciplines),
             'resources':(Path('resources/index.html'),'..',resources)}
    for page,(path,depth,func) in mapping.items():
        base='./' if depth=='.' else '../'
        dest=out/path
        dest.parent.mkdir(parents=True,exist_ok=True)
        dest.write_text(document(page,func(base),base),encoding='utf-8')
    asset=Path(__file__).resolve().parent/'assets'
    import shutil
    shutil.copytree(asset,out/'assets',dirs_exist_ok=True)
    (out/'.nojekyll').write_text('',encoding='utf-8')
    (out/'robots.txt').write_text('User-agent: *\nAllow: /\n',encoding='utf-8')
    canonical=('','demo','game','practice','guide','analyze','ecosystem','disciplines','resources')
    (out/'sitemap.xml').write_text(
      '<?xml version="1.0" encoding="UTF-8"?>'
      '<urlset xmlns="http://www.sitemaps.org/schemas/sitemap/0.9">'
      +''.join('<url><loc>'+ROOT+(page+'/' if page else '')+'</loc></url>' for page in canonical)
      +'</urlset>',encoding='utf-8')

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--out',default='site/dist')
    render(parser.parse_args().out)
