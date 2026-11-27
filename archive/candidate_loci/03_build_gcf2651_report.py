from pathlib import Path
import csv
from PIL import Image, ImageChops
from docx import Document
from docx.enum.table import WD_CELL_VERTICAL_ALIGNMENT, WD_TABLE_ALIGNMENT
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.shared import Cm, Inches, Pt, RGBColor

PROJECT = Path(__file__).resolve().parents[1]
GCF_OUT = PROJECT / "01_GCF_RiPP基因簇"
EVIDENCE = GCF_OUT
PFAM = GCF_OUT
RASTER_ARCHIVE = PROJECT / "07_旧图和预览缓存"
IMAGE_SOURCE = Path(r"C:\Users\ASUS\AppData\Local\Temp\codex-clipboard-d6e2946d-77de-4a73-900b-6c49a9ca54d6.png")
OUTPUT = GCF_OUT / "01_GCF2651_RiPP_analysis_report.docx"

def read_tsv(path):
    with path.open(encoding="utf-8-sig", errors="replace", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))

def set_cell_shading(cell, fill):
    tc_pr = cell._tc.get_or_add_tcPr()
    shd = tc_pr.find(qn("w:shd"))
    if shd is None:
        shd = OxmlElement("w:shd")
        tc_pr.append(shd)
    shd.set(qn("w:fill"), fill)

def set_cell_margins(cell, top=90, start=100, bottom=90, end=100):
    tc_pr = cell._tc.get_or_add_tcPr()
    tc_mar = tc_pr.first_child_found_in("w:tcMar")
    if tc_mar is None:
        tc_mar = OxmlElement("w:tcMar")
        tc_pr.append(tc_mar)
    for margin, value in (("top", top), ("start", start), ("bottom", bottom), ("end", end)):
        node = tc_mar.find(qn(f"w:{margin}"))
        if node is None:
            node = OxmlElement(f"w:{margin}")
            tc_mar.append(node)
        node.set(qn("w:w"), str(value))
        node.set(qn("w:type"), "dxa")

def set_repeat_table_header(row):
    tr_pr = row._tr.get_or_add_trPr()
    tbl_header = OxmlElement("w:tblHeader")
    tbl_header.set(qn("w:val"), "true")
    tr_pr.append(tbl_header)

def apply_font(run, name="Microsoft YaHei", size=10.5, bold=None, color="000000", italic=None):
    run.font.name = name
    rpr = run._element.get_or_add_rPr()
    rpr.rFonts.set(qn("w:eastAsia"), name)
    rpr.rFonts.set(qn("w:ascii"), "Arial")
    rpr.rFonts.set(qn("w:hAnsi"), "Arial")
    run.font.size = Pt(size)
    run.font.color.rgb = RGBColor.from_string(color)
    if bold is not None:
        run.bold = bold
    if italic is not None:
        run.italic = italic

def add_paragraph(doc, text="", bold_lead=None, style=None, align=None):
    p = doc.add_paragraph(style=style)
    if align is not None:
        p.alignment = align
    if bold_lead and text.startswith(bold_lead):
        r1 = p.add_run(bold_lead)
        apply_font(r1, bold=True)
        r2 = p.add_run(text[len(bold_lead):])
        apply_font(r2)
    else:
        r = p.add_run(text)
        apply_font(r)
    return p

def add_bullet(doc, text):
    p = doc.add_paragraph(style="List Bullet")
    r = p.add_run(text)
    apply_font(r)
    return p

def add_number(doc, text):
    p = doc.add_paragraph(style="List Number")
    r = p.add_run(text)
    apply_font(r)
    return p

def add_table(doc, headers, rows, widths=None, font_size=8.5, alignments=None):
    table = doc.add_table(rows=1, cols=len(headers))
    table.alignment = WD_TABLE_ALIGNMENT.CENTER
    table.autofit = False
    table.style = "Table Grid"
    header = table.rows[0]
    set_repeat_table_header(header)
    for idx, text in enumerate(headers):
        cell = header.cells[idx]
        cell.text = str(text)
        set_cell_shading(cell, "1F4E78")
        set_cell_margins(cell)
        cell.vertical_alignment = WD_CELL_VERTICAL_ALIGNMENT.CENTER
        p = cell.paragraphs[0]
        p.alignment = WD_ALIGN_PARAGRAPH.CENTER
        for run in p.runs:
            apply_font(run, size=font_size, bold=True, color="FFFFFF")
        if widths:
            cell.width = widths[idx]
    for ridx, values in enumerate(rows):
        row = table.add_row()
        for cidx, value in enumerate(values):
            cell = row.cells[cidx]
            cell.text = "" if value is None else str(value)
            set_cell_margins(cell)
            if ridx % 2 == 1:
                set_cell_shading(cell, "EEF4F8")
            cell.vertical_alignment = WD_CELL_VERTICAL_ALIGNMENT.CENTER
            p = cell.paragraphs[0]
            p.alignment = alignments[cidx] if alignments else (WD_ALIGN_PARAGRAPH.LEFT if cidx == 0 else WD_ALIGN_PARAGRAPH.CENTER)
            for run in p.runs:
                apply_font(run, size=font_size)
            if widths:
                cell.width = widths[cidx]
    doc.add_paragraph().paragraph_format.space_after = Pt(0)
    return table

def set_document_styles(doc):
    normal = doc.styles["Normal"]
    normal.font.name = "Microsoft YaHei"
    normal._element.rPr.rFonts.set(qn("w:eastAsia"), "Microsoft YaHei")
    normal.font.size = Pt(10.5)
    normal.font.color.rgb = RGBColor(0, 0, 0)
    normal.paragraph_format.line_spacing = 1.15
    normal.paragraph_format.space_after = Pt(6)
    title = doc.styles["Title"]
    title.font.name = "Microsoft YaHei"
    title._element.rPr.rFonts.set(qn("w:eastAsia"), "Microsoft YaHei")
    title.font.size = Pt(18)
    title.font.bold = True
    title.font.color.rgb = RGBColor(0, 0, 0)
    title.paragraph_format.space_after = Pt(12)
    for style_name, size, before, after in (("Heading 1", 14, 14, 7), ("Heading 2", 11.5, 10, 5), ("Heading 3", 10.5, 8, 4)):
        style = doc.styles[style_name]
        style.font.name = "Microsoft YaHei"
        style._element.rPr.rFonts.set(qn("w:eastAsia"), "Microsoft YaHei")
        style.font.size = Pt(size)
        style.font.bold = True
        style.font.color.rgb = RGBColor(0, 0, 0)
        style.paragraph_format.space_before = Pt(before)
        style.paragraph_format.space_after = Pt(after)
        style.paragraph_format.keep_with_next = True
    caption = doc.styles["Caption"]
    caption.font.name = "Microsoft YaHei"
    caption._element.rPr.rFonts.set(qn("w:eastAsia"), "Microsoft YaHei")
    caption.font.size = Pt(9)
    caption.font.italic = False
    caption.font.color.rgb = RGBColor(0, 0, 0)

def parse_domtblout(path, target_region):
    rows = []
    with path.open(encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.split(maxsplit=22)
            if len(fields) < 22:
                continue
            protein = fields[3]
            if not protein.startswith(target_region + "|"):
                continue
            rows.append({"domain":fields[0],"accession":fields[1],"protein":protein.split("|",1)[1] if "|" in protein else protein,"i_evalue":fields[12],"score":fields[13],"ali_from":fields[17],"ali_to":fields[18]})
    unique = {}
    for row in rows:
        unique[(row["protein"],row["domain"],row["accession"])]=row
    return sorted(unique.values(), key=lambda x:(x["protein"],x["domain"]))

def crop_image(source, target):
    image = Image.open(source).convert("RGB")
    diff = ImageChops.difference(image, Image.new("RGB", image.size, "white"))
    bbox = diff.getbbox()
    if bbox:
        left, upper, right, lower = bbox
        margin = 18
        image = image.crop((max(0,left-margin),max(0,upper-margin),min(image.width,right+margin),min(image.height,lower+margin)))
    image.save(target)

regions = read_tsv(EVIDENCE / "GCF2651_regions_summary.tsv")
short_peptides = read_tsv(EVIDENCE / "GCF2651_short_peptide_candidates.tsv")
domains = parse_domtblout(PFAM / "GCF2651_PFAM_domains.domtblout", "X00050_1.region003")
crop_path = RASTER_ARCHIVE / "GCF2651_clinker_cropped.png"
crop_image(IMAGE_SOURCE, crop_path)

doc = Document()
set_document_styles(doc)
for section in doc.sections:
    section.page_width = Cm(21.0)
    section.page_height = Cm(29.7)
    section.top_margin = Cm(1.8)
    section.bottom_margin = Cm(1.8)
    section.left_margin = Cm(1.8)
    section.right_margin = Cm(1.8)
doc.core_properties.title = "GCF2651 YcaO Radical SAM RiPP基因簇分析记录"
doc.core_properties.subject = "Colwellia_A GCF2651基因组挖掘和证据评估"

title = doc.add_paragraph(style="Title")
title.alignment = WD_ALIGN_PARAGRAPH.CENTER
apply_font(title.add_run("GCF2651 YcaO Radical SAM RiPP基因簇分析记录"), size=18, bold=True)
subtitle = doc.add_paragraph(); subtitle.alignment = WD_ALIGN_PARAGRAPH.CENTER
apply_font(subtitle.add_run("Colwellia_A谱系富集候选的基因组证据整理"), size=11, color="444444")
date_p = doc.add_paragraph(); date_p.alignment = WD_ALIGN_PARAGRAPH.CENTER
apply_font(date_p.add_run("整理日期 2026年9月28日"), size=9.5, color="666666")
doc.add_paragraph()
add_paragraph(doc, "本报告汇总GCF2651的BiG-SCAPE分群、antiSMASH分类、region完整性、Pfam HMMER结构域、短肽候选和clinker共线性结果，目的是为后续论文撰写和实验设计提供可追溯的分析记录。当前证据支持GCF2651是一个在Colwellia_A中富集、由YcaO和自由基SAM相关蛋白构成的保守RiPP生物合成基因簇家族，但尚不足以将其确定为高置信度经典thiopeptide BGC，更不能据此认定已经发现新的thiopeptide化合物。")

doc.add_heading("一 研究问题与主要结论", level=1)
add_paragraph(doc, "研究问题是GCF2651能否从antiSMASH的thiopeptide或RiPP-like计算预测，进一步升级为高置信度thiopeptide生物合成基因簇。判定重点包括BGC是否完整、是否存在前体肽、YcaO及辅助修饰酶是否保守，以及是否存在经典thiopeptide脱水和中央杂环形成系统。")
add_paragraph(doc, "主要结论：", bold_lead="主要结论：")
for text_item in ["GCF2651包含14个region，10个被antiSMASH标记为thiopeptide，4个为RiPP-like。","14个region均含YcaO；其中10个还含PF04055自由基SAM结构域，说明该家族具有稳定的肽类翻译后修饰潜力。","仅X00050_1.region003不位于contig边缘，其余13个region可能存在不同程度的序列截断。","当前未识别到明确前体肽、RRE PqqD、经典脱水酶或TclM-like中央环形成酶。","因此当前最稳妥的分类是可能新颖的YcaO和Radical SAM相关RiPP BGC家族，而不是已经确认的经典thiopeptide BGC。"]: add_bullet(doc,text_item)

doc.add_heading("二 数据来源与分析产物", level=1)
source_rows=[["GCF成员与完整性","GCF2651_regions_summary.tsv","14个region的antiSMASH分类、contig edge和核心证据矩阵"],["CDS注释","GCF2651_CDS_annotation.tsv","各region CDS位置、产物注释、长度和初步功能标签"],["专属Pfam结果","GCF2651_PFAM_domains.domtblout","对GCF2651蛋白重新运行hmmscan得到的结构域结果"],["蛋白序列","GCF2651_proteins.faa","14个region中的全部已注释蛋白序列"],["短肽候选","GCF2651_short_peptide_candidates.tsv","已注释CDS中长度较短且Cys Ser Thr比例较高的候选"],["共线性图","GCF2651_clinker.html","14个BGC区域的基因顺序和同源蛋白比较"]]
add_table(doc,["数据层级","文件","用途"],source_rows,widths=[Cm(3.5),Cm(6.0),Cm(7.0)],font_size=8.8,alignments=[WD_ALIGN_PARAGRAPH.LEFT]*3)

doc.add_heading("三 GCF2651成员组成与完整性", level=1)
add_paragraph(doc, "GCF2651共有14个成员，全部来自Colwellia_A相关基因组。antiSMASH在10个成员中预测thiopeptide，在4个短region中仅给出RiPP-like预测。4个RiPP-like成员的区域长度和CDS数量均明显偏小，并且均位于contig边缘，说明分类差异很可能至少部分来自组装截断，而不一定代表完全不同的生物合成类型。")
status_rows=[[r["region"],r["antiSMASH_product"],r["contig_edge"],r["CDS_count"],r["YcaO_count"],r["PF04055_count"],r["preliminary_call"]] for r in regions]
add_table(doc,["Region","antiSMASH","Contig edge","CDS","YcaO","Radical SAM","初步判定"],status_rows,widths=[Cm(4.0),Cm(2.3),Cm(2.0),Cm(1.1),Cm(1.1),Cm(1.6),Cm(5.0)],font_size=7.8,alignments=[WD_ALIGN_PARAGRAPH.LEFT,WD_ALIGN_PARAGRAPH.CENTER,WD_ALIGN_PARAGRAPH.CENTER,WD_ALIGN_PARAGRAPH.CENTER,WD_ALIGN_PARAGRAPH.CENTER,WD_ALIGN_PARAGRAPH.CENTER,WD_ALIGN_PARAGRAPH.LEFT])

doc.add_heading("四 核心生物合成证据", level=1)
evidence_rows=[[r["region"],r["RRE_PqqD_count"],r["dehydratase_count"],r["dehydrogenase_count"],r["thiopeptide_cyclase_count"],r["annotated_precursor_count"],r["short_CST_rich_protein_count"]] for r in regions]
add_table(doc,["Region","RRE PqqD","脱水酶","脱氢酶","Thiopeptide cyclase","已注释前体肽","CST短肽"],evidence_rows,widths=[Cm(4.0),Cm(1.8),Cm(1.5),Cm(1.5),Cm(2.5),Cm(2.3),Cm(1.6)],font_size=7.8)
add_paragraph(doc, "表中的0表示当前自动注释和关键词筛选没有识别到相应功能，不等同于基因组中绝对不存在。thiopeptide环化酶和小型前体肽可能缺乏明确Pfam注释，必须结合小ORF搜索、结构预测和与已知BGC蛋白的同源比较进一步判断。")

doc.add_heading("五 代表性完整region分析", level=1)
add_paragraph(doc, "X00050_1.region003是14个成员中唯一contig_edge为False的region，长度约33.6 kb，包含26个已注释CDS，因此是判断GCF2651真实完整结构的首要参考。该region同时包含显著的YcaO、YcaO C端和自由基SAM结构域。")
key_domains={"YcaO":"参与ATP依赖的肽骨架修饰，但并非thiopeptide专属","YcaO_C":"支持YcaO蛋白结构完整","Radical_SAM_N":"自由基SAM酶N端结构域，支持复杂自由基修饰","Radical_SAM":"PF04055，自由基SAM核心结构域","ATP-grasp_3":"可能参与ATP依赖的连接或肽骨架修饰","RimK":"ATP依赖的谷氨酸连接相关酶家族","Rimk_N":"RimK相关N端结构域","GSH-S_ATP":"ATP依赖连接反应相关结构域","G_glu_transpept":"可能参与谷氨酰基转移或肽加工","Peptidase_S9":"丝氨酸肽酶，可能参与前体或产物加工","Peptidase_S15":"肽酶结构域，可能参与蛋白水解加工","Zn_protease":"锌依赖蛋白酶，可能参与肽加工","Rhomboid":"膜内丝氨酸蛋白酶家族","Dus":"黄素依赖还原酶相关结构域"}
domain_rows=[]; seen=set()
for r in domains:
    if r["domain"] in key_domains and r["domain"] not in seen:
        seen.add(r["domain"]); domain_rows.append([r["domain"],r["accession"],r["i_evalue"],key_domains[r["domain"]]])
add_table(doc,["结构域","Pfam accession","i-Evalue","解释"],domain_rows,widths=[Cm(3.2),Cm(3.0),Cm(2.5),Cm(8.0)],font_size=8.5,alignments=[WD_ALIGN_PARAGRAPH.LEFT,WD_ALIGN_PARAGRAPH.CENTER,WD_ALIGN_PARAGRAPH.CENTER,WD_ALIGN_PARAGRAPH.LEFT])
add_paragraph(doc, "这些结构域共同支持该区域具有肽类合成和翻译后修饰能力，但其中多数并非经典thiopeptide专属。特别是PF04055对应Radical SAM，而不是thiopeptide特异标志。YcaO与Radical SAM的稳定组合可能指向非典型thiopeptide、thioamidated RiPP、自由基交联RiPP或尚未准确分类的RiPP途径。")

doc.add_heading("六 短肽与前体肽候选", level=1)
if short_peptides:
    short_rows=[[r.get("region",""),r.get("protein_id",""),r.get("length_aa",""),r.get("CST_count",""),r.get("CST_fraction",""),r.get("product","")] for r in short_peptides]
    add_table(doc,["Region","Protein","长度 aa","CST数","CST比例","现有注释"],short_rows,widths=[Cm(3.6),Cm(4.0),Cm(1.5),Cm(1.3),Cm(1.5),Cm(5.0)],font_size=8.2,alignments=[WD_ALIGN_PARAGRAPH.LEFT,WD_ALIGN_PARAGRAPH.LEFT,WD_ALIGN_PARAGRAPH.CENTER,WD_ALIGN_PARAGRAPH.CENTER,WD_ALIGN_PARAGRAPH.CENTER,WD_ALIGN_PARAGRAPH.LEFT])
else: add_paragraph(doc,"在已注释CDS中没有筛选到符合当前阈值的Cys Ser Thr富集短蛋白。")
add_paragraph(doc, "当前短肽筛选只覆盖已经被基因预测程序识别的CDS。RiPP前体肽通常较短，可能位于未注释区域，因此仍需对X00050_1.region003及其他成员进行六框翻译、小ORF预测和跨region保守性搜索。")

doc.add_heading("七 Clinker共线性图", level=1)
pic_p=doc.add_paragraph(); pic_p.alignment=WD_ALIGN_PARAGRAPH.CENTER
pic_p.add_run().add_picture(str(crop_path),width=Inches(6.35))
caption=doc.add_paragraph(style="Caption"); caption.alignment=WD_ALIGN_PARAGRAPH.CENTER
apply_font(caption.add_run("图1 GCF2651中14个BGC区域的基因组成和共线性比较"),size=9)

doc.add_heading("八 Clinker图解读", level=1)
figure_points=["每一条横向基因箭头轨道代表一个antiSMASH region，左侧粗体为region编号，下方为该region在图中的核苷酸范围。箭头方向表示基因转录方向，箭头长度大致反映基因长度。","相同颜色的箭头属于同一个同源蛋白组。图例中的Group 0到Group 24是clinker根据序列相似性划分的同源组编号，不代表YcaO、Radical SAM或其他特定功能类别。功能必须结合GBK注释和Pfam结果确定。","不同region之间的黑色或灰色连接带表示同源蛋白之间的序列对应关系。底部Identity刻度显示连接带颜色与序列一致性的关系，颜色越接近深黑，蛋白序列一致性通常越高。","X00040_59、X00041_56和X00042_93只有约6.8到6.9 kb，并且三个region结构高度一致；它们均位于contig边缘，对应antiSMASH的RiPP-like预测，最可能代表同一核心模块的截短版本。","X00036_50与X00037_57约24 kb，基因顺序和同源连接高度一致，说明它们是高度保守的完整度较高成员，但两者仍位于contig边缘。","X00043_73、X00044_52、X00049_118和X00050_1.region003约32到35 kb，形成最清晰的长共线性骨架。X00050是唯一不在contig边缘的成员，因此这组共线结构最接近GCF2651的真实完整BGC架构。","X00047_52保留中央保守模块，但两侧存在较多灰色或缺少连接的基因，提示其可能具有不同的侧翼基因、扩展区域或更高的序列分化。","图中的多处交叉连接不一定表示水平转移或复杂重排。部分交叉来自基因转录方向、局部顺序差异以及各region在图中的排列方式，需要结合具体基因ID进一步判断。"]
for item in figure_points: add_number(doc,item)
add_paragraph(doc, "该图能够证明GCF2651成员之间具有稳定的同源基因骨架，并解释短region为何可能只是长region的截断版本。但是，clinker图本身不能证明最终产物是thiopeptide，因为同源性和共线性只说明这些region属于同一基因簇家族。")

doc.add_heading("九 证据等级评估", level=1)
assessment_rows=[["GCF2651是一个真实且保守的BGC家族","强","14个成员具有保守YcaO，clinker显示稳定同源骨架"],["GCF2651与RiPP生物合成有关","中到强","YcaO、Radical SAM及多种肽加工相关酶共同支持"],["GCF2651属于经典thiopeptide","弱到中","antiSMASH多数支持，但缺少前体肽、RRE和明确中央环形成酶"],["GCF2651具有新颖性","中","与已知BGC整体相似度低且结构组合特殊，但需要系统比较"],["GCF2651产生新的thiopeptide化合物","尚无证据","缺少表达、代谢组、分离纯化和结构鉴定"]]
add_table(doc,["判断","当前证据等级","依据"],assessment_rows,widths=[Cm(6.2),Cm(2.7),Cm(7.5)],font_size=8.8,alignments=[WD_ALIGN_PARAGRAPH.LEFT,WD_ALIGN_PARAGRAPH.CENTER,WD_ALIGN_PARAGRAPH.LEFT])

doc.add_heading("十 论文可用表述", level=1)
add_paragraph(doc,"建议中文表述：",bold_lead="建议中文表述：")
add_paragraph(doc,"我们在Colwellia_A基因组中鉴定到一个显著富集的GCF2651。该家族包含14个成员，具有高度保守的YcaO蛋白，并在多数成员中同时编码自由基SAM相关蛋白。antiSMASH将其中10个成员预测为thiopeptide，其余4个预测为RiPP-like。共线性分析显示不同成员共享稳定的核心基因骨架，但多数region位于contig边缘，且目前尚未识别到明确前体肽和经典thiopeptide中央环形成酶。因此，GCF2651更适合定义为一个可能新颖的YcaO和Radical SAM相关RiPP生物合成基因簇家族。")
add_paragraph(doc,"建议英文表述：",bold_lead="建议英文表述：")
add_paragraph(doc,"GCF2651 represents a conserved and potentially novel YcaO- and radical-SAM-containing RiPP biosynthetic gene cluster family enriched in Colwellia_A. Although most members were classified as thiopeptide BGCs by antiSMASH, the absence of an identifiable precursor peptide and a clearly annotated thiopeptide macrocyclization enzyme currently precludes a definitive assignment as a canonical thiopeptide pathway.")
add_paragraph(doc,"目前不建议写成：",bold_lead="目前不建议写成：")
add_bullet(doc,"We discovered a novel thiopeptide compound."); add_bullet(doc,"GCF2651 is a fully confirmed novel thiopeptide BGC.")

doc.add_heading("十一 下一步验证顺序", level=1)
steps=["以X00050_1.region003为首要对象，对完整region进行六框翻译和20到150 aa小ORF搜索。","将候选小ORF通过tblastn或序列比对投射到其余13个region，寻找位置和序列均保守的前体肽。","在clinker图中定位YcaO和Radical SAM基因，提取上下游各5到10个保守蛋白并进行HHpred或Foldseek结构同源搜索。","重点搜索TclM-like中央环形成酶、TfuA-like YcaO辅助蛋白以及未被Pfam识别的前体识别蛋白。","构建GCF2651 YcaO与已知thiopeptide、bottromycin、thioamidation及其他RiPP YcaO的系统发育树。","若找到完整前体肽和核心酶组合，再开展转录检测、LC-MS/MS和异源表达或基因敲除验证。"]
for step in steps: add_number(doc,step)

doc.add_heading("附录 X00050完整Pfam结构域清单",level=1)
all_domain_rows=[[r["protein"],r["domain"],r["accession"],r["i_evalue"],f'{r["ali_from"]}-{r["ali_to"]}'] for r in domains]
add_table(doc,["Protein","Domain","Accession","i-Evalue","蛋白比对区间"],all_domain_rows,widths=[Cm(5.0),Cm(3.5),Cm(3.0),Cm(2.5),Cm(2.4)],font_size=7.5,alignments=[WD_ALIGN_PARAGRAPH.LEFT,WD_ALIGN_PARAGRAPH.LEFT,WD_ALIGN_PARAGRAPH.CENTER,WD_ALIGN_PARAGRAPH.CENTER,WD_ALIGN_PARAGRAPH.CENTER])
doc.save(OUTPUT)
print(OUTPUT)
