"""Build a coauthor review package from the frozen scientific revision (no refitting)."""
import hashlib, json, os, re, shutil, subprocess, zipfile
from pathlib import Path
import cairosvg
from docx import Document
from docx.shared import Inches, Pt, RGBColor, Cm
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.enum.section import WD_ORIENT
from pptx import Presentation
from pptx.util import Inches as PI, Pt as PP
from pptx.dml.color import RGBColor as PC
from pptx.enum.shapes import MSO_SHAPE
from pptx.enum.text import PP_ALIGN, MSO_ANCHOR
from PIL import Image

ROOT=Path.cwd()
PIN="802639d0b83597c194ed4e83d8bb858653686511"
REL=Path("docs/publication_20261206")
SRC=ROOT/REL
OUT=ROOT/"review_package"
QA=ROOT/"review_qa"
OUT.mkdir(exist_ok=True)
QA.mkdir(exist_ok=True)
for p in ["Figures","Sources"]:
    (OUT/p).mkdir(exist_ok=True)
MAIN="manuscript_when_why_20261210.md"
SUP="supporting_information_complete_20261215.md"
BASE="https://github.com/rberrah/Omics2PK/blob/"+PIN+"/"
FIGS={"when_why_figure1_simulation.svg":"Figure_1",
"when_why_figure2_specificity.svg":"Figure_2",
"when_why_figure3_clinical.svg":"Figure_3",
"when_why_figure4_tucatinib.svg":"Figure_4",
"figureS1_supervised_EPA.svg":"Figure_S1",
"figureS2_supervised_metformin.svg":"Figure_S2"}
def git(*args):
    return subprocess.check_output(["git",*args])
# Verify every scientific source is byte-identical to frozen revision.
for f in SRC.rglob("*"):
    if f.is_file():
        frozen=git("show",PIN+":"+str(f.relative_to(ROOT)))
        assert f.read_bytes()==frozen, f"Source changed: {f}"
shutil.copytree(SRC,OUT/"Sources"/"publication_20261206",dirs_exist_ok=True)
for src,name in FIGS.items():
    p=SRC/"figures"/src
    shutil.copyfile(p,OUT/"Figures"/(name+".svg"))
    cairosvg.svg2png(url=str(p),write_to=str(OUT/"Figures"/(name+".png")),output_width=2400)
    with Image.open(OUT/"Figures"/(name+".png")) as im:
        im.save(OUT/"Figures"/(name+".png"),dpi=(300,300))
    cairosvg.svg2pdf(url=str(p),write_to=str(OUT/"Figures"/(name+".pdf")))

def refdoc(path,landscape=False):
    d=Document()
    sec=d.sections[0]
    sec.page_width=Cm(29.7 if landscape else 21)
    sec.page_height=Cm(21 if landscape else 29.7)
    if landscape: sec.orientation=WD_ORIENT.LANDSCAPE
    sec.top_margin=Cm(1.8);sec.bottom_margin=Cm(1.8)
    sec.left_margin=Cm(1.9);sec.right_margin=Cm(1.9)
    sec.header_distance=Cm(.7);sec.footer_distance=Cm(.7)
    for name in ["Normal","Body Text","First Paragraph","Compact","Bibliography","Caption","Table Caption","Image Caption"]:
        if name not in d.styles: continue
        st=d.styles[name];st.font.name="Arial";st.font.size=Pt(10.5 if landscape else 11)
        st.paragraph_format.space_after=Pt(6)
    for i in range(1,7):
        st=d.styles[f"Heading {i}"];st.font.name="Arial";st.font.color.rgb=RGBColor.from_string("17445A");st.font.size=Pt(16 if i==1 else 12 if i==2 else 11)
        st.paragraph_format.space_before=Pt(12);st.paragraph_format.space_after=Pt(5)
    st=d.styles["Title"];st.font.name="Arial";st.font.size=Pt(20);st.font.color.rgb=RGBColor.from_string("17445A")
    hp=sec.header.paragraphs[0];hp.text="OMICS2PK  |  AUTHOR REVIEW  •  15 DECEMBER 2026";hp.runs[0].font.size=Pt(8);hp.runs[0].font.color.rgb=RGBColor.from_string("52727D")
    fp=sec.footer.paragraphs[0];fp.alignment=2
    fp.add_run("Author-review version  |  ").font.size=Pt(8)
    fld=OxmlElement("w:fldSimple");fld.set(qn("w:instr"),"PAGE");fp._p.append(fld)
    d.save(path)

def source_link(target):
    from posixpath import normpath
    path,sep,frag=target.partition("#")
    if not path:return target
    return BASE+normpath(str(REL)+"/"+path)+(sep+frag if sep else "")
def prepare(text,landscape=False):
    # Preserve text; resolve relative cross-reference links to the frozen GitHub source.
    # Images use the exact vector source rasterized for Word compatibility.
    for src,name in FIGS.items():
        w=8.8 if landscape else 6.5
        from PIL import Image
        im=Image.open(OUT/"Figures"/(name+".png"))
        w=min(w,(5.6 if landscape else 7.5)*im.width/im.height)
        text=re.sub(r"!\[([^\]]*)\]\(figures/"+re.escape(src)+r"\)",lambda m:"!["+m.group(1)+"]("+str(OUT/"Figures"/(name+".png"))+"){width="+str(round(w,2))+"in}",text)
    text=re.sub(r"(?<!!)\[([^\]]+)\]\(([^)]+)\)",lambda m:m.group(0) if re.match(r"(https?://|#|mailto:)",m.group(2)) else "["+m.group(1)+"]("+source_link(m.group(2))+")",text)
    # Display the two key analytical identities as editable Word equations.
    text=text.replace("ΔR = E[(E[Y | B,M] − E[Y | B])²].                                      (1)",r"$$\Delta R=\mathbb{E}\left[\left(\mathbb{E}[Y\mid B,M]-\mathbb{E}[Y\mid B]\right)^2\right].\tag{1}$$".replace(r"\tag{1}",r"\qquad (1)"))
    text=text.replace("ΔR = s² v²/(v + τ²) = s² × v × v/(v + τ²).                            (2)",r"$$\Delta R=\frac{s^2v^2}{v+\tau^2}=s^2\times v\times\frac{v}{v+\tau^2}.\qquad (2)$$")
    return text

def make_docx(source,filename,landscape=False):
    orig=(SRC/source).read_text()
    assert orig.strip()
    ref=QA/("ref_landscape.docx" if landscape else "ref_portrait.docx")
    refdoc(ref,landscape)
    inp=QA/(source+".render.md");inp.write_text(prepare(orig,landscape))
    dest=OUT/filename
    subprocess.run(["pandoc",str(inp),"-f","markdown+tex_math_dollars","-t","docx","--reference-doc",str(ref),"-o",str(dest)],check=True)
    d=Document(dest)
    for t in d.tables:
        t.autofit=True
        for ri,row in enumerate(t.rows):
            pr=row._tr.get_or_add_trPr()
            el=OxmlElement("w:cantSplit");pr.append(el)
            if ri==0:
                el=OxmlElement("w:tblHeader");pr.append(el)
            for cell in row.cells:
                for pp in cell.paragraphs:
                    pp.paragraph_format.space_after=Pt(3)
                    pp.paragraph_format.space_before=Pt(2)
                    for run in pp.runs:
                        run.font.name="Arial";run.font.size=Pt(9 if landscape else 8.5)
                        if ri==0:run.bold=True;run.font.color.rgb=RGBColor.from_string("17445A")
                if ri==0:
                    sh=OxmlElement("w:shd");sh.set(qn("w:fill"),"E8F0F2");cell._tc.get_or_add_tcPr().append(sh)
    for p in d.paragraphs:
        if p._p.xpath(".//w:drawing"):
            p.alignment=1
    d.core_properties.title="Omics2PK | "+("Supporting Information" if landscape else "When and why can molecular phenotypes improve pharmacokinetic prediction?")
    d.core_properties.subject="Author review; frozen scientific source "+PIN
    d.save(dest)
    return dest

main=make_docx(MAIN,"01_Omics2PK_Manuscript.docx")
sup=make_docx(SUP,"02_Omics2PK_Supporting_Information.docx",True)
# Slides: short detailed plan for scientific coauthor discussion, in French.
prs=Presentation();prs.slide_width=PI(13.333);prs.slide_height=PI(7.5)
NAVY="163D50"; TEAL="197B80"; PALE="EAF3F3"; DARK="18323E"; GRAY="536B74"; WHITE="FFFFFF"; GOLD="AC7739"
def rect(sl,x,y,w,h,fill,edge=None):
    s=sl.shapes.add_shape(MSO_SHAPE.RECTANGLE,PI(x),PI(y),PI(w),PI(h));s.fill.solid();s.fill.fore_color.rgb=PC.from_string(fill);s.line.fill.background()
    if edge:s.line.color.rgb=PC.from_string(edge)
    return s
def tx(sl,x,y,w,h,text,size=20,color=DARK,bold=False,align=None):
    t=sl.shapes.add_textbox(PI(x),PI(y),PI(w),PI(h));tf=t.text_frame;tf.word_wrap=True;tf.margin_left=PI(.03);tf.margin_right=PI(.03);tf.margin_top=PI(.02);tf.margin_bottom=PI(.02)
    for i,line in enumerate(text.split("\n")):
        p=tf.paragraphs[0] if i==0 else tf.add_paragraph()
        p.text=line;p.font.name="Arial";p.font.size=PP(size);p.font.bold=bold;p.font.color.rgb=PC.from_string(color);p.space_after=PP(5)
        if align is not None:p.alignment=align
    return t
def page(title,sub):
    s=prs.slides.add_slide(prs.slide_layouts[6]);s.background.fill.solid();s.background.fill.fore_color.rgb=PC.from_string(WHITE)
    rect(s,0,0,.14,7.5,TEAL);tx(s,.55,.27,12.15,.42,"OMICS2PK  /  PLAN DE RELECTURE SCIENTIFIQUE",11,TEAL,True)
    tx(s,.55,.78,12.15,.8,title,29,NAVY,True)
    tx(s,.58,1.66,12.1,.55,sub,16,GRAY)
    rect(s,.56,7.08,12.1,.015,"D4E1E3")
    tx(s,.58,7.18,11,.24,"15.12.2026  •  Version auteur  •  PR&P : cible provisoire",10,GRAY)
    tx(s,12.02,7.15,.65,.26,str(len(prs.slides)).zfill(2),11,TEAL,True,PP_ALIGN.RIGHT)
    return s
def panel(sl,x,y,w,h,heading,body):
    rect(sl,x,y,w,h,PALE);tx(sl,x+.19,y+.18,w-.38,.45,heading,19,TEAL,True)
    tx(sl,x+.19,y+.75,w-.38,h-.85,body,17,DARK)
def bullets(sl,items,x=.72,y=2.38,w=11.8,step=.86,size=20):
    for i,item in enumerate(items):
        rect(sl,x,y+i*step+.12,.075,.29,TEAL)
        tx(sl,x+.23,y+i*step,w-.25,step-.07,item,size)
def call(sl,text,y=6.18):
    rect(sl,.6,y,12.1,.71,NAVY);tx(sl,.8,y+.12,11.7,.45,text,17,WHITE,True)
def picture(sl,path,x,y,w,h):
    with Image.open(path) as im: a=im.width/im.height
    ww=min(w,h*a);hh=ww/a
    sl.shapes.add_picture(str(path),PI(x+(w-ww)/2),PI(y+(h-hh)/2),width=PI(ww),height=PI(hh))
def tab(sl,headers,rows,x,y,widths,rowh=.56):
    for ri,row in enumerate([headers]+rows):
        xx=x
        for ci,(v,w) in enumerate(zip(row,widths)):
            rect(sl,xx,y+ri*rowh,w-.015,rowh-.015,NAVY if ri==0 else (PALE if ri%2 else "F5F8F8"))
            tx(sl,xx+.1,y+ri*rowh+.09,w-.2,rowh-.12,str(v),15,WHITE if ri==0 else DARK,ri==0)
            xx+=w
s=page("Quand et pourquoi les omiques aident-elles la PK ?","Évaluation multi-cohortes, mécanistiquement informée — recherche exploratoire.")
panel(s,.6,2.4,5.9,3.35,"Question","Peut-on anticiper la valeur ajoutée d’un marqueur moléculaire au-delà des informations déjà disponibles ?")
panel(s,6.7,2.4,6,3.35,"Contribution","Relier la pertinence biologique, l’information conditionnelle et la sensibilité PK, puis confronter ces composantes à des données réelles.")
call(s,"Objectif : comprendre et qualifier les biomarqueurs, pas démontrer une supériorité universelle.")
s=page("1 / Le problème scientifique","L’association biologique ne suffit pas pour garantir une valeur prédictive additionnelle.")
panel(s,.6,2.35,3.9,3.45,"Pertinence","Le marqueur reflète-t-il le bon processus, le bon tissu et la bonne fenêtre temporelle ?")
panel(s,4.72,2.35,3.9,3.45,"Information","Reste-t-il une variabilité inexpliquée après clinique, biologie, PGx et éventuellement TDM ?")
panel(s,8.84,2.35,3.89,3.45,"Sensibilité PK","Le processus influence-t-il suffisamment le paramètre PK ou l’exposition visés ?")
call(s,"Un marqueur pertinent peut être redondant, bruité ou pharmacocinétiquement peu influent.")
s=page("2 / Cadre quantitatif","Réduction oracle de la MSE sous des hypothèses linéaires et gaussiennes.")
rect(s,.6,2.35,12.1,1.18,PALE);tx(s,.85,2.6,11.6,.7,"ΔR = s² × v × v / (v + τ²)",37,NAVY,True,PP_ALIGN.CENTER)
panel(s,.6,3.8,3.9,1.97,"s²","Sensibilité de l’endpoint à l’activité de la voie.")
panel(s,4.72,3.8,3.9,1.97,"v","Variance d’activité non expliquée par la référence.")
panel(s,8.84,3.8,3.89,1.97,"v/(v+τ²)","Fiabilité conditionnelle du marqueur.")
call(s,"Ce n’est ni un nouvel axiome statistique, ni une formule de MAE, ni une preuve causale.")
s=page("3 / Matériel et méthodes","Analyses secondaires, simulations contrôlées et comparaisons sur les mêmes donneurs.")
tab(s,["Niveau","Jeu de données","Question évaluée"],[
["Simulation","72 scénarios × 200 rép.","Sensibilité, bruit, taille d’échantillon"],
["Fonction hépatique","EPA n=92 ; HLC n≈400","Pertinence et sélection des transcrits"],
["Protéine / activité","Wegler ; Latham n=21","Mesure fonctionnelle et pondération"],
["PK clinique","Rotroff n=32 ; ARIANA n=47","Valeur ajoutée et référence clinique"],
["PK clinique","Jarmusch n=13 / 12","Résultat négatif ; mêmes sujets"]],.6,2.33,[2.45,3.9,5.75],.59)
call(s,"Ridge fixe, prétraitements sur entraînement, validation par donneur ; pas de cohorte externe.")
s=page("4 / Simulations : le gain dépend du contexte","Exemple : R² de référence = 0,75 ; bruit du marqueur = 0,5 ; n=32.")
picture(s,OUT/"Figures/Figure_1.png",.6,2.28,7.65,3.62)
panel(s,8.5,2.36,4.2,3.42,"Fréquence de gain","f=0,2 : 52,5 %\nf=0,8 : 94,5 %\n\nPour f=0,2, passer à n=400 : 99,5 %.")
call(s,"La sensibilité, le bruit et la taille de l’étude gouvernent le gain réalisable.")
s=page("5 / EPA : pertinence et anticipation","92 donneurs ; 8 activités CYP × 8 transcrits ; comparaisons dépendantes.")
picture(s,OUT/"Figures/Figure_2.png",.6,2.31,7.65,3.54)
panel(s,8.5,2.36,4.2,3.42,"Résultats clés","MAE : −9,58 % (transcrit correspondant) vs −2,29 % (alternatifs).\nSpearman global : 0,887 ; 20/64 gains négatifs.")
call(s,"Le proxy anticipe des classements internes, mais surestime 62/64 gains.")
s=page("6 / Sélection des marqueurs : nouveau test","92 donneurs EPA ; cinq folds externes ; choix des marqueurs sur entraînement seul.")
tab(s,["Stratégie","Gain log-MSE","Réduction MAE"],[
["Aucun marqueur","0,00 %","0,00 %"],
["Transcrit correspondant","13,58 %","8,94 %"],
["Univariée","14,46 %","9,67 %"],
["Conditionnelle","14,01 %","9,41 %"],
["CV interne + abstention","14,51 %","9,83 %"]],.6,2.32,[6.1,3,3],.56)
call(s,"Pas de supériorité démontrée de la sélection conditionnelle ; mécanisme compétitif.")
s=page("7 / Application clinique : une utilité incertaine","Metformine : signal rénal ; métoprolol : marqueurs du CYP2D6.")
panel(s,.6,2.37,5.9,3.42,"Metformine (n=32)","Créatinine métabolomique : MAE AUC −15,0 % vs démographie.\nPas de comparateur de fonction rénale predose vérifié ; pas de spécificité OCT2/MATE établie.")
panel(s,6.72,2.37,5.98,3.42,"ARIANA (n=47)","Clinique+PGx+poids : MAE 47,92 ng/mL ; +OH 43,13 ; +SSDA 36,89.\nP20 : 6/47, 9/47, 16/47.\nIncertitude importante ; SSDA secondaire.")
call(s,"Les plages de réestimation clinique incluent zéro ; pas de bénéfice clinique validé.")
s=page("8 / Tucatinib : sensibilité et pondération","21 donneurs de microsomes hépatiques ; prior recombinant CYP2C8/CYP3A4 27/73.")
picture(s,OUT/"Figures/Figure_4.png",.6,2.29,7.65,3.62)
panel(s,8.5,2.36,4.2,3.42,"Résultat","MAE 1,735 vs 2,091 µL/min/mg (poids égaux).\n−17,0 % en estimation ponctuelle.\nPlage descriptive ΔMAE : −1,050 à +0,240.")
call(s,"La pondération est plausible, mais le prior ne représente pas une fraction individuelle validée.")
s=page("9 / Discussion : ce que l’article apporte","Un cadre de qualification, plutôt qu’un classement universel des couches omiques.")
bullets(s,["Avant acquisition : pertinence mécanistique, compartiment, temporalité et sensibilité PK.",
"Étude pilote : quantifier l’information conditionnelle et comparer des stratégies simples.",
"Validation : tester un choix figé sur de nouveaux sujets, au-delà d’une référence crédible.",
"Multi-omique : mesurer l’incrément d’une couche conditionnellement à la première."],step=.85,size=19)
call(s,"Les trois déterminants n’ont pas été validés conjointement sur une cohorte indépendante.")
s=page("10 / Décision de soumission et points à valider","Pharmacology Research & Perspectives — cible réaliste proposée, non confirmée.")
panel(s,.6,2.37,5.9,3.48,"Ce qui est prêt","Manuscrit + 4 figures + 2 tableaux.\nSuppléments S1–S15 ; méthodes S1–S4.\nRésultats agrégés et provenance d’exécution.")
panel(s,6.72,2.37,5.98,3.48,"Relecture des coauteurs","Originalité et interprétation ; droits des données et sources historiques ; adéquation éditoriale ; politique IA ; financement open access.")
call(s,"Ne pas attendre systématiquement de nouvelles données ; ne pas revendiquer une validation absente.")
prs.save(OUT/"03_Omics2PK_Plan_scientifique_FR.pptx")

readme="""# Omics2PK — dossier de relecture des coauteurs

Version scientifique gelée : 15 décembre 2026, commit 802639d0b83597c194ed4e83d8bb858653686511 (PR #151).

- 01 : article anglais complet (Word éditable, 34 références, 2 tableaux, 4 figures).
- 02 : Supporting Information (Word éditable, S1–S15, méthodes S1–S4, figures S1–S2).
- 03 : présentation française en 11 diapositives, plan scientifique détaillé mais synthétique.
- Figures : quatre figures principales et deux figures supplémentaires, SVG original, PNG haute résolution et PDF vectoriel.
- Sources : fichiers Markdown et résultats agrégés exacts du dossier scientifique, y compris les protocoles et les réponses aux reviews. Les liens externes au dossier renvoient au dépôt.
  
Le contenu scientifique provient du commit gelé, sans nouvelle analyse ni modification numérique. Les Word sont des conversions mises en forme pour relecture, pas des versions validées par une revue. La présentation est une synthèse, pas un remplacement de l’article. Cible proposée : Pharmacology Research & Perspectives. Avant soumission : confirmation par les coauteurs, droits de réutilisation, politique éditoriale et IA, frais de publication, mise en forme et vérification des sources historiques non rejouées. Pas de validation externe ni de preuve d’utilité clinique. Aucun enregistrement individuel exporté.

Provenance : https://github.com/rberrah/Omics2PK/pull/151
Dernière analyse : https://github.com/rberrah/Omics2PK/actions/runs/49571236098
"""
(OUT/"README_FR.md").write_text(readme)
# Validate core structural contents and render documents and slides for QA.
for f in [main,sup,OUT/"03_Omics2PK_Plan_scientifique_FR.pptx"]:
    subprocess.run(["libreoffice","-env:UserInstallation=file:///tmp/omics2pk_lo_review","--headless","--convert-to","pdf","--outdir",str(QA),str(f)],check=True)
    pdf=QA/(f.stem+".pdf")
    assert pdf.exists() and pdf.stat().st_size>10000,f"Rendering failed: {f}"
    subprocess.run(["pdftotext","-layout",str(pdf),str(QA/(f.stem+".txt"))],check=True)
    subprocess.run(["pdftoppm","-r","85","-png",str(pdf),str(QA/f.stem)],check=True)
d=Document(main); ds=Document(sup)
assert len(d.tables)==2, len(d.tables)
assert len(d.inline_shapes)==4, len(d.inline_shapes)
assert len(ds.inline_shapes)==2, len(ds.inline_shapes)
assert len(prs.slides)==11
assert "Fold-wise comparison of marker selection strategies" in (QA/(main.stem+".txt")).read_text()
assert "S15" in (QA/(sup.stem+".txt")).read_text()
manifest={str(f.relative_to(OUT)):hashlib.sha256(f.read_bytes()).hexdigest() for f in sorted(OUT.rglob("*")) if f.is_file()}
(OUT/"SHA256SUMS.txt").write_text("\n".join(f"{h}  {p}" for p,h in manifest.items())+"\n")
dest=ROOT/"Omics2PK_Dossier_Relecture_20261215.zip"
with zipfile.ZipFile(dest,"w",zipfile.ZIP_DEFLATED) as z:
    for f in sorted(OUT.rglob("*")):
        if f.is_file():z.write(f,str(f.relative_to(OUT)))
with zipfile.ZipFile(dest) as z:
    assert z.testzip() is None
print(json.dumps({"status":"PACKAGE_VERIFIED","source_commit":PIN,"archive":dest.name,"bytes":dest.stat().st_size,"files":len(manifest)+1,"main_tables":len(d.tables),"main_figures":len(d.inline_shapes),"supplement_tables":len(ds.tables),"supplement_figures":len(ds.inline_shapes),"slides":len(prs.slides),"rendered_pages":{f.stem:len(list(QA.glob(f.stem+"-*.png"))) for f in [main,sup,OUT/"03_Omics2PK_Plan_scientifique_FR.pptx"]}},indent=2))
