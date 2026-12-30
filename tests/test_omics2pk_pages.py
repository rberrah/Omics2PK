"""Static site contract: scientific demo, guided course, in-progress Analyze page."""
import importlib.util
import re
import tempfile
import unittest
from pathlib import Path


class Omics2PKPagesTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        path=Path(__file__).resolve().parents[1]/"site"/"build_site.py"
        spec=importlib.util.spec_from_file_location("omics2pk_site_build",path)
        module=importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        cls.module=module
        cls.generated=tempfile.TemporaryDirectory()
        cls.root=Path(cls.generated.name)
        module.render(cls.root)

    @classmethod
    def tearDownClass(cls):
        cls.generated.cleanup()

    def pages(self):
        return ["index.html","demo/index.html","guide/index.html","learn/index.html",
                "analyze/index.html","ecosystem/index.html","disciplines/index.html",
                "resources/index.html","game/index.html","practice/index.html"]

    def test_static_pages_declare_their_public_canonical_url(self):
        origin="https://rberrah.github.io/Omics2PK/"
        for path in self.pages():
            html=(self.root/path).read_text(encoding="utf-8")
            route=path.replace("index.html","")
            if route=="learn/":
                route="guide/"
            expected=origin+route
            self.assertEqual(html.count('rel="canonical"'),1,path)
            self.assertIn(f'<link rel="canonical" href="{expected}">',html,path)

    def test_pages_keep_shared_navigation_and_learn_subpages(self):
        for page in self.pages():
            html=(self.root/page).read_text(encoding="utf-8")
            self.assertEqual(html.count('<details class="goal"'),5,page)
            for goal in ("learn","explore","analyze","disciplines","resources"):
                self.assertIn('data-testid="goal-'+goal+'"',html,page)
            self.assertIn('data-fr="Apprendre"',html,page)
            self.assertIn('data-fr="Analyser"',html,page)
            self.assertIn('data-fr="Explorer"',html,page)
            learn=html.split('data-testid="goal-learn"',1)[1].split('</details>',1)[0]
            explore=html.split('data-testid="goal-explore"',1)[1].split('</details>',1)[0]
            self.assertEqual(len(re.findall(r'<a\b',learn)),3,page)
            self.assertNotIn('demo/',learn,page)
            self.assertIn('demo/',explore,page)
            self.assertIn('data-fr="Écosystème"',html,page)
            self.assertIn('data-fr="Ressources"',html,page)
            for fr,en in (("Cours","Learn"),("Exercices","Practice"),("Illustrations","Explore"),("Omics2PK Game","Omics2PK Game")):
                self.assertIn(f'data-fr="{fr}" data-en="{en}"',html,page)
            for route in ("game/","guide/","practice/","demo/","analyze/"):
                self.assertRegex(html, r'href="(?:\./|\.\./)'+re.escape(route)+'"')
            self.assertIn("site-header",html)
            self.assertIn('data-testid="logo-link"',html)
            self.assertIn('data-testid="language-toggle"',html)
            self.assertIn('data-testid="theme-toggle"',html)
            self.assertIn('data-testid="nav-toggle"',html)
            self.assertIn('rel="noopener noreferrer"',html)
            self.assertIn('id="content"',html)
            self.assertIn('data-fr=',html)
            self.assertIn('data-en=',html)
            self.assertNotIn("<form",html.lower())

    def test_local_routes_really_resolve_from_each_page(self):
        for page in self.pages():
            html=(self.root/page).read_text(encoding="utf-8")
            for href in re.findall(r'href="([^"]+)"',html):
                if href.startswith(('http:', 'https:', '#')):
                    continue
                clean=href.split("#")[0].split("?")[0]
                if not clean:
                    continue
                target=(self.root/Path(page).parent/clean).resolve()
                self.assertTrue(target.is_relative_to(self.root.resolve()), (page,href))
                self.assertTrue(target.is_file() or (target.is_dir() and (target/"index.html").exists()),
                                (page,href))
            for path in re.findall(r'src="([^"]+)"',html):
                target=(self.root/Path(page).parent/path).resolve()
                self.assertTrue(target.exists(), (page,path))

    def test_scientific_demo_answers_why_without_overclaiming(self):
        demo=(self.root/"demo/index.html").read_text(encoding="utf-8")
        self.assertIn('data-testid="central-hypothesis"',demo)
        for term in ("−5.589","−11.757","−337.278",
                     "−0.2724","−0.4721","−0.0905","−0.0084",
                     "3,09465","4,19763",
                     "7.343413","9.888019","4.601193","4.748841",
                     "2826.0472","2825.0240","115.1113","118.1449"):
            self.assertIn(term,demo)
        self.assertIn("valeur ajoutée moléculaire n’est pas confirmée",demo)
        self.assertIn("Omics2PK conserve ce résultat négatif",demo)
        self.assertIn('id="wegler"',demo)
        self.assertIn("Benchmark Wegler donneur-protéine→CLint",demo)
        self.assertIn("elle n’est pas un substitut universel",demo)
        self.assertIn("Pourquoi Omics2PK",demo)
        self.assertIn("Apprendre · Objectif",demo)
        self.assertNotIn("lancer l’analyse",demo.lower())

    def test_guided_course_teaches_how_in_scientific_order(self):
        guide=(self.root/"guide/index.html").read_text(encoding="utf-8")
        legacy=(self.root/"learn/index.html").read_text(encoding="utf-8")
        for term in ("Comment construire une étude Omics→PK correcte",
                     "Verrouiller la temporalité",
                     "Prouver que ce sont les mêmes personnes",
                     "Définir la référence que les omiques doivent battre",
                     "Valider au niveau de la personne, puis du site",
                     "Ne passer au PopPK"):
            self.assertIn(term,guide)
        self.assertIn('id="checklist"',guide)
        self.assertIn("Même personne et même visite vérifiées",guide)
        self.assertIn("Apprendre · Démo guidée / Learn · Guided demo",guide)
        self.assertIn("Apprendre · Démo guidée / Learn · Guided demo",legacy)

    def test_analyze_is_explicitly_in_progress_and_has_no_analyzer(self):
        analyze=(self.root/"analyze/index.html").read_text(encoding="utf-8")
        self.assertIn('data-testid="analyze-in-progress"',analyze)
        self.assertIn("En cours de développement",analyze)
        self.assertIn("n’est pas encore publié",analyze)
        self.assertIn("aucune zone de dépôt de données",analyze)
        self.assertNotIn("<form",analyze.lower())
        self.assertNotIn('type="file"',analyze.lower())
        self.assertNotIn('type="submit"',analyze.lower())

    def test_study_design_tool_is_separate_from_unpublished_analyzer(self):
        html=(self.root/"analyze/index.html").read_text(encoding="utf-8")
        self.assertIn('data-testid="analyze-in-progress"',html)
        self.assertEqual(html.count('data-testid="study-design-tool"'),1)
        self.assertEqual(html.count('data-design-answer="'),6)
        for key in ("target","timing","alignment","baseline","leakage","evaluation"):
            self.assertIn('for="design-'+key+'"',html)
            self.assertIn('id="design-'+key+'" data-design-answer="'+key+'"',html)
        for value in ("unknown","no","yes"):
            self.assertEqual(html.count('<option value="'+value+'"'),6)
        self.assertIn('role="status" aria-live="polite" data-design-status',html)
        self.assertIn('data-design-example',html)
        self.assertIn('data-design-export',html)
        self.assertIn('Export review (.txt)',html)
        self.assertIn('data-design-scenario hidden',html)
        self.assertIn('data-design-evidence-list',html)
        self.assertEqual(html.count('data-testid="availability-review"'),1)
        self.assertEqual(html.count('data-availability-input='),5)
        self.assertIn('practice/#availability',html)
        self.assertIn('Quelles preuves joindre au protocole ?',html)
        self.assertIn('What evidence should accompany the protocol?',html)
        self.assertIn('Fictional example',html)
        self.assertIn('declared answers do not prove',html)
        self.assertIn('assets/study-design.mjs',html)
        self.assertNotIn('type="file"',html)
        self.assertNotIn('<form',html)
        self.assertTrue((self.root/"assets/study-design.mjs").is_file())
        for route in ("game","demo","guide","practice"):
            self.assertNotIn('assets/study-design.mjs',(self.root/route/"index.html").read_text(encoding="utf-8"))

    def test_ecosystem_destinations_and_common_registry(self):
        import json
        from html.parser import HTMLParser
        expected=json.loads((Path(__file__).resolve().parents[1]/"site/ecosystem.json").read_text(encoding="utf-8"))
        urls=[row["url"]+("?lang=fr" if row["localized"] else "") for row in expected]
        self.assertEqual(urls,[
            "https://rberrah.github.io/ecosystem/?lang=fr",
            "https://rberrah.github.io/pharmacometrie/?lang=fr",
            "https://rberrah.github.io/multiomics/?lang=fr",
            "https://rberrah.github.io/stats/",
            "https://rberrah.github.io/Omics2PK/?lang=fr",
            "https://rberrah.github.io/pgx/?lang=fr",
            "https://rberrah.github.io/aih/?lang=fr",
            "https://rberrah.github.io/biomarkers/?lang=fr",
        ])
        for page in ("index.html","ecosystem/index.html","disciplines/index.html"):
            html=(self.root/page).read_text(encoding="utf-8")
            group=html.split('data-testid="goal-disciplines"',1)[1].split('</details>',1)[0]
            positions=[group.index('href="'+url+'"') for url in urls]
            self.assertEqual(positions,sorted(positions))
            self.assertEqual(group.count('href="'),len(urls))
            self.assertEqual(group.count('data-ecosystem-localized="true"'),sum(row["localized"] for row in expected))
        ecosystem=(self.root/"ecosystem/index.html").read_text(encoding="utf-8")
        self.assertIn('data-testid="ecosystem-links"',ecosystem)
        self.assertIn('../demo/',ecosystem)
        self.assertIn('data-ecosystem-localized="true"',ecosystem)

    def test_independent_results_interpretation_journey(self):
        html=(self.root/"game/index.html").read_text(encoding="utf-8")
        self.assertIn('id="interpret-results"',html)
        self.assertIn('The models are equivalent',html)
        self.assertIn('Freeze the pipeline and test an independent cohort',html)

    def test_theme_css_and_behavior_and_no_tracking(self):
        css=(self.root/"assets/styles.css").read_text()
        js=(self.root/"assets/app.js").read_text()
        for token in ("#fbfaf8","#14161a","#a4441f","#e8845c",
                      "59px","@media(max-width:1100px)",
                      ".evidence-step",".course-step",".status-pill"):
            self.assertIn(token,css)
        self.assertIn("prefers-reduced-motion",css)
        self.assertIn("localStorage",js)
        self.assertIn("Escape",js)
        for name in ("inter-latin-wght-normal.woff2", "source-serif-4-latin-wght-normal.woff2", "jetbrains-mono-latin-wght-normal.woff2"):
            self.assertIn(name,css)
        self.assertIn("pharmacometrie-language",js)
        self.assertIn("pk-theme",js)
        self.assertIn("modes = ['system', 'light', 'dark']",js)
        self.assertNotIn("fetch(",js)
        self.assertNotIn("google-analytics",css+js)

    def test_practice_feedback_is_bilingual_scoped_and_preserves_worked_answers(self):
        html=(self.root/"practice/index.html").read_text(encoding="utf-8")
        self.assertIn('assets/practice.mjs',html)
        self.assertEqual(html.count('data-practice-case="'),8)
        self.assertEqual(html.count('data-practice-choice="'),24)
        self.assertEqual(html.count('hidden data-practice-feedback="'),24)
        self.assertEqual(html.count('class="practice-reset"'),8)
        self.assertEqual(html.count('data-fr="Voir la correction"'),8)
        self.assertEqual(html.count('class="practice-feedback" role="status"'),9)
        for key in ("endpoint","gain","paired-gain","paired-bootstrap","leakage","nested-tuning","weighted-tuning","availability"):
            self.assertIn('data-practice-case="'+key+'"',html)
            self.assertIn('id="practice-'+key+'-prompt"',html)
        self.assertTrue((self.root/"assets/practice.mjs").is_file())
        for route in ("game","demo","guide","analyze"):
            self.assertNotIn('assets/practice.mjs',(self.root/route/"index.html").read_text(encoding="utf-8"))

    def test_predose_fold_record_selection_and_figure(self):
        expected={'all':(32,1,0,((31,1),(0,0),(0,0))),
                  'train':(31,0,0,((31,0),(0,0),(0,0))),
                  'post':(93,0,62,((31,0),(31,0),(31,0)))}
        for key,(total,heldout,postdose,fit) in expected.items():
            value=self.module.predose_fold_counts(key)
            self.assertEqual(value,dict(total=total,heldout=heldout,postdose=postdose,fit=fit))
            figure=self.module.predose_fold_figure(key)
            self.assertEqual(figure.count('data-fold-status='),6)
            self.assertIn(f'data-fit="{total}"',figure)
            self.assertIn(f'data-heldout="{heldout}"',figure)
            self.assertIn(f'data-postdose="{postdose}"',figure)
        with self.assertRaises(ValueError):
            self.module.predose_fold_counts('invalid')
        practice=(self.root/"practice/index.html").read_text(encoding="utf-8")
        guide=(self.root/"guide/index.html").read_text(encoding="utf-8")
        self.assertIn('id="predose-fold"',practice)
        self.assertIn('practice/#predose-fold',guide)
        card=practice.split('data-practice-case="leakage"',1)[1].split('</section>',1)[0]
        self.assertEqual(card.count('data-leakage-figure='),4)
        self.assertEqual(card.count('data-leakage-figure="train"'),2)

    def test_matched_availability_reverses_naive_gain(self):
        rows = self.module.matched_availability_rows()
        self.assertEqual(len(rows), 6)
        self.assertEqual([r[2] for r in rows], [3,4,5,None,None,None])
        full, matched, augmented = self.module.matched_availability_metrics()
        self.assertEqual((full,matched,augmented),(6,3,4))
        self.assertEqual((augmented-full,augmented-matched),(-2,1))
        html = (self.root/"practice/index.html").read_text(encoding="utf-8")
        card = html.split('data-practice-case="availability"',1)[1].split('</section>',1)[0]
        self.assertEqual(card.count('data-availability-figure'),4)
        self.assertEqual(card.count('data-augmented=""'),3)
        self.assertIn('practice/#availability',(self.root/"guide/index.html").read_text(encoding="utf-8"))

    def test_weighted_tuning_reverses_selection_without_external_data(self):
        rows=self.module.weighted_tuning_rows()
        self.assertEqual([row['fold_mean'] for row in rows],[5,7])
        self.assertAlmostEqual(rows[0]['person_mean'],212/31)
        self.assertAlmostEqual(rows[1]['person_mean'],179/31)
        self.assertLess(rows[1]['person_mean'],rows[0]['person_mean'])
        for key in ('fold','person','outer'):
            fig=self.module.weighted_tuning_figure(key)
            self.assertEqual(fig.count('data-weighted-metric='),4)
            self.assertIn('data-weighted-tuning="'+key+'"',fig)
            self.assertIn('No fitting or outer score is calculated here.',fig)
        with self.assertRaises(ValueError):
            self.module.weighted_tuning_figure('invalid')
        practice=(self.root/"practice/index.html").read_text(encoding="utf-8")
        guide=(self.root/"guide/index.html").read_text(encoding="utf-8")
        self.assertIn('practice/#weighted-tuning',guide)
        card=practice.split('data-practice-case="weighted-tuning"',1)[1].split('</section>',1)[0]
        self.assertEqual(card.count('data-weighted-tuning='),4)
        self.assertEqual(card.count('data-weighted-tuning="person"'),2)

    def test_nested_tuning_roles_and_reuse(self):
        expected={
            'nested':(((25,0,0),(0,6,0),(25,6,0),(0,0,1)),()),
            'prefit':(((25,6,0),(0,6,0),(25,6,0),(0,0,1)),((0,1),)),
            'outer':(((25,6,0),(0,0,1),(25,6,0),(0,0,1)),((1,2),(3,2)))
        }
        for key,(stages,invalid) in expected.items():
            self.assertEqual(self.module.nested_tuning_plan(key),dict(stages=stages,invalid=invalid))
            figure=self.module.nested_tuning_figure(key)
            self.assertEqual(figure.count('data-nested-stage='),12)
            self.assertEqual(figure.count('data-nested-status="invalid"'),len(invalid))
            for i,counts in enumerate(stages):
                for j,count in enumerate(counts):
                    self.assertIn(f'data-nested-stage="{i}" data-nested-group="{j}" data-nested-count="{count}"',figure)
        with self.assertRaises(ValueError):
            self.module.nested_tuning_plan('invalid')
        practice=(self.root/"practice/index.html").read_text(encoding="utf-8")
        guide=(self.root/"guide/index.html").read_text(encoding="utf-8")
        self.assertIn('practice/#nested-tuning',guide)
        card=practice.split('data-practice-case="nested-tuning"',1)[1].split('</section>',1)[0]
        self.assertEqual(card.count('data-nested-figure='),4)
        self.assertEqual(card.count('data-nested-figure="nested"'),2)
        self.assertIn('10.1186/1471-2105-7-91',card)

    def test_exact_paired_bootstrap_and_misleading_alternatives(self):
        expected={'paired':(256,-3.5,2.5),'separate':(65536,-3.0,2.0),'fixed':(256,-1.5,.5)}
        self.assertEqual(self.module.paired_bootstrap_examples(),expected)
        practice=(self.root/"practice/index.html").read_text(encoding="utf-8")
        guide=(self.root/"guide/index.html").read_text(encoding="utf-8")
        self.assertIn('id="paired-bootstrap"',practice)
        self.assertIn('practice/#paired-bootstrap',guide)
        card=practice.split('data-practice-case="paired-bootstrap"',1)[1].split('</section>',1)[0]
        self.assertEqual(card.count('data-practice-choice="'),3)
        for fr,en in (("[−3,5 ; 2,5]","[−3.5 ; 2.5]"),("[−3,0 ; 2,0]","[−3.0 ; 2.0]"),("[−1,5 ; 0,5]","[−1.5 ; 0.5]")):
            self.assertIn(fr,card)
            self.assertIn(en,card)
        for term in ("4⁴ = 256","ordered resamples","no refitting or equivalence claim","empirical baseline as known exactly"):
            self.assertIn(term,card)
        self.assertEqual(card.count('data-bootstrap-plot'),4)
        for key in expected:
            self.assertEqual(card.count(f'data-bootstrap-row="{key}"'),2)
        for left,width in ((6.25,75),(12.5,62.5),(31.25,25)):
            self.assertIn(f'left:{left:.4f}%;width:{width:.4f}%',card)
        self.assertIn('left:43.7500%',card)
        self.assertIn("Same scale for all three schemes",card)
        self.assertIn("it does not refit models",guide)
        self.assertIn("keep their visit block together",guide)

    def test_game_and_practice_use_real_aggregate_evidence_and_distinct_formats(self):
        game=(self.root/"game/index.html").read_text(encoding="utf-8")
        practice=(self.root/"practice/index.html").read_text(encoding="utf-8")
        for value in ("2826.0472","2825.0240","115.1113","118.1449"):
            self.assertIn(value,game)
        self.assertIn("physical units unconfirmed",game)
        self.assertIn("3,0336",practice)
        self.assertIn("31 personnes",practice)
        self.assertEqual(practice.count('data-fr="Voir la correction"'),8)
        self.assertEqual(practice.count('data-pair-clinical="'),4)
        self.assertEqual(practice.count('hidden data-paired-result="'),6)
        self.assertIn('data-paired-answer disabled',practice)
        self.assertIn('Entirely fictional example',practice)
        self.assertIn('−0.5 fictional units',practice)
        self.assertIn('id="paired-errors"',practice)
        self.assertIn('guide/#interpret-gain',practice)
        guide=(self.root/"guide/index.html").read_text(encoding="utf-8")
        self.assertIn('id="interpret-gain"',guide)
        self.assertIn('practice/#paired-errors',guide)
        self.assertEqual(game.count('data-case-stage="'),6)
        self.assertIn('data-testid="metformin-case"',game)
        self.assertIn('assets/metformin-game.mjs',game)
        self.assertEqual(game.count('data-case-choice="'),30)
        self.assertEqual(game.count('data-case-feedback="'),30)
        for key in ("aucEvidence","clrEvidence"):
            self.assertEqual(game.count('data-case-choice="'+key+'"'),3)
            for value in ("gain","uncertain","harm"):
                self.assertIn('data-case-feedback="'+key+':'+value+'"',game)
        for key in ("lossMae","lossRmse"):
            self.assertEqual(game.count('data-case-choice="'+key+'"'),2)
            for value in ("clinical","augmented"):
                self.assertIn('data-case-feedback="'+key+':'+value+'"',game)
        self.assertEqual(game.count('data-case-choice="lossConstraint"'),4)
        for value in ("clinical-none","augmented-both","clinical-augmented","none-both"):
            self.assertIn('data-case-feedback="lossConstraint:'+value+'"',game)
        self.assertIn('data-loss-cap-mission hidden',game)
        self.assertIn('data-loss-cap-result hidden',game)
        self.assertIn('data-loss-cap-report',game)
        self.assertIn('data-loss-result hidden',game)
        self.assertIn('data-loss-report',game)
        self.assertIn('Fictional transfer case, separate from the Rotroff reanalysis',game)
        self.assertIn('Slightly lower MAE, gain not established',game)
        self.assertIn('Higher MAE, deterioration not established',game)
        for marker in ('data-case-run','data-case-validate','data-case-reveal','data-case-sim-output','data-case-history-rows','data-case-real','data-case-justification'):
            self.assertIn(marker,game)
        self.assertIn('TEACHING SIMULATION',game)
        self.assertIn('REAL REANALYSIS',game)
        self.assertTrue((self.root/'assets/metformin-simulation.mjs').is_file())
        self.assertIn('data-case-next disabled',game)
        self.assertIn('3264.2271 / 3424.2538',game)
        self.assertIn('137.7472',game)
        self.assertIn("data-en=",game)
        self.assertIn("data-en=",practice)

    def test_metformin_component_reused_in_game_and_demo(self):
        for route,prefix in (("game","game-metformin"),("demo","demo-metformin")):
            html=(self.root/route/"index.html").read_text(encoding="utf-8")
            self.assertEqual(html.count('data-testid="metformin-explore"'),1)
            for key in ("auc","clr"):
                self.assertIn('id="'+prefix+'-'+key+'"',html)
                self.assertIn('for="'+prefix+'-'+key+'"',html)
            for value in ("2826.0472","2825.0240","115.1113","118.1449","-592.8109","681.0661","-11.9687","21.6041"):
                self.assertIn(value,html)
            self.assertIn("Descriptive 95% bootstrap interval",html)
        self.assertIn(".metformin-choice.auc:checked",(self.root/"assets/styles.css").read_text())

    def test_home_navigation_is_non_linear_and_has_heading_label(self):
        html=(self.root/"index.html").read_text(encoding="utf-8")
        self.assertIn('id="objective-title"',html)
        self.assertNotIn('aria-label="Omics2PK, accueil"',html)
        for label in ("01 · PK","02 · OMICS","03 · INTEGRATE"):
            self.assertNotIn(label,html)

    def test_built_site_sitemap_uses_canonical_new_routes(self):
        self.assertTrue((self.root/".nojekyll").exists())
        sitemap=(self.root/"sitemap.xml").read_text()
        self.assertEqual(sitemap.count("<loc>"),9)
        self.assertIn("https://rberrah.github.io/Omics2PK/game/",sitemap)
        self.assertIn("https://rberrah.github.io/Omics2PK/practice/",sitemap)
        self.assertIn("https://rberrah.github.io/Omics2PK/demo/",sitemap)
        self.assertIn("https://rberrah.github.io/Omics2PK/guide/",sitemap)
        self.assertIn("https://rberrah.github.io/Omics2PK/analyze/",sitemap)
        self.assertIn("https://rberrah.github.io/Omics2PK/ecosystem/",sitemap)
        self.assertNotIn("https://rberrah.github.io/Omics2PK/learn/",sitemap)


if __name__ == "__main__":
    unittest.main()
