# -*- coding: utf-8 -*-
import base64, os, html
ROOT="/home/user/ClaudeCode"
def img64(rel):
    p=os.path.join(ROOT,rel)
    if not os.path.exists(p): return None
    with open(p,"rb") as f: return base64.b64encode(f.read()).decode()

# ---------------- module data ----------------
# each: num, id, title, domain, prio, data, method, results(list of (label,val) or str bullets), boundary, fig(rel), caption
M = [
 dict(num="01", id="molqtl", title="分子 QTL 因果定位(祖源泛化)", domain="顺式/反式分子 QTL", prio="A",
   data="GEUVADIS 淋巴细胞系 eQTL(EUR 373 / YRI 89)+ PredictDB GTEx v8 弹性网络权重 + 150 个真实 LD 区段模拟真值 + 1p13(SORT1)×LDL GWAS",
   method="cis-eQTL 定位(留出人群)→ SuSiE 精细定位 → coloc/MR;表达预测用预训练权重",
   res=[("留出欧洲人 eQTL 复现","77.3%"),("换非洲 YRI 复现","33.3%"),("SORT1 共定位 PP.H4","1.000")],
   boundary="同祖源内定位/共定位可靠;换祖源复现率腰斩、效应量中位缩到 0.59;用错祖源 LD 做精细定位基本全错;共定位分不清高度连锁变异、不能单独指认因果基因。",
   fig="molqtl_benchmark/results/fig3_sort1_coloc.png", cap="SORT1 位点 GWAS/eQTL 共定位(阳性对照)"),
 dict(num="02", id="molqtlc", title="分子 QTL 深挖:eQTL→SuSiE→pQTL", domain="因果基因锁定", prio="A",
   data="15 个已克隆 LDL 因果基因位点;GTEx 肝 eQTL、GEUVADIS 真 LD、deCODE/AGES 血浆 pQTL(PMID 35078996)",
   method="每位点全基因 coloc.abf;多信号 coloc.susie;cis-pQTL vs LDL GWAS 共定位",
   res=[("eQTL 共定位唯一锁定因果基因","2 / 15"),("pQTL 救回 PCSK9 (eQTL 0.04→)","1.00"),("SuSiE 多信号位点判对","77% vs 65%")],
   boundary="eQTL 共定位单用不足以锁定因果基因;pQTL 能救回蛋白机制基因(PCSK9/APOE),但有自身盲区(LDLR/HMGCR 血浆无 cis-pQTL)和表位假象(APOB 强 cis-pQTL 却 PP.H3≈1)。",
   fig="molqtl_causal_benchmark/results/fig3_pqtl_coloc.png", cap="eQTL vs pQTL 共定位:pQTL 独家救回 PCSK9/APOE"),
 dict(num="03", id="pqtlepi", title="pQTL 蛋白标志物表位假象排雷", domain="蛋白标志物质控", prio="A",
   data="UKB-PPP(Sun 2023, Olink)cis-pQTL + Ensembl VEP(GRCh38),一个编号区块 56 个蛋白",
   method="判定 cis-pQTL 主效变异是否为该基因的蛋白改变变异(PAV:错义/终止/移码/剪接)",
   res=[("全基因组显著 cis-pQTL","28"),("主效为 PAV(表位假象候选)","3 (≈11%)"),("与 UKB-PPP 原文 cis-PAV 率","一致")],
   boundary="端到端跑通并复现已知 ~10% cis-PAV 率;被标记候选效应量明显偏大(符合结合失败特征)。但覆盖小(56 蛋白),为概念验证;假象确认需抗体/质谱正交平台(受控访问)。",
   fig="pqtl_epitope_benchmark/results/fig1_pqtl_epitope.png", cap="cis-pQTL 主效变异后果分布与表位假象候选"),
 dict(num="04", id="reqtl", title="刺激/药物响应型 reQTL 预警", domain="精准用药 GxE", prio="A",
   data="eQTL Catalogue 同供体多刺激:单核(naive/LPS/R848/流感/Pam3CSK4)、巨噬(naive/IFNγ)",
   method="逐条件 cis-eQTL;鉴定静息态无、刺激后获得的响应型 eGene;功能富集",
   res=[("每种刺激响应获得型 eGene","1,000–1,450"),("占受刺激 eGene","22–38%"),("IFN/病毒类 reQTL 干扰素基因富集 OR","1.7–2.0")],
   boundary="约 77–81% 响应 eQTL 基线确无效应、刺激后 1.5–2 倍;IFN 类富集、非 IFN 的 TLR2 刺激不富集(OR 0.9),生物学自洽。只用静息态数据做响应预测会系统性漏掉这些 GxE 变异。",
   fig="reqtl_benchmark/results/fig1_reqtl.png", cap="响应获得型 reQTL 数量与功能富集"),
 dict(num="05", id="neo", title="新抗原呈递与免疫受体筛选", domain="免疫肿瘤", prio="S",
   data="MHCflurry 2.0 预训练呈递模型 + IEDB T 细胞实测 46,799 肽-等位对 + 蛋白组诱饵(按年份切分防泄漏)",
   method="呈递/结合预测 vs 真实免疫原性标签(模型从不用免疫原性训练)",
   res=[("呈递预测 AUROC","0.945"),("免疫原性预测 AUROC","0.50–0.59"),("强结合肽非免疫原性比例","≈73%")],
   boundary="矩阵标注的边界被完全证实:结合≠免疫原性。呈递预测很强可用于初筛,但不能当作 T 细胞杀伤的证据;下游需功能验证。",
   fig="neoantigen_benchmark/results/fig1_presentation_vs_immunogenicity.png", cap="呈递预测很强、免疫原性预测≈抛硬币"),
 dict(num="06", id="risk", title="疾病风险分层与临床标志物面板", domain="PRS / 预后面板", prio="S",
   data="1000G 2504 人 + PGS Catalog 权重(T2D/LDL/CAD/身高);TCGA 泛癌表达 + 生存(LUAD/LUSC/KIRC/BRCA)",
   method="PRS 跨祖源分布漂移;锁定预后面板在独立样本/跨癌种的 C 指数",
   res=[("欧洲阈值把东亚判为 T2D 高风险","90.9%"),("预后面板独立样本 C 指数","0.53–0.72"),("跨癌种迁移","≈抛硬币")],
   boundary="打分能做、验证不能(证实边界)。公开 PRS 权重跨祖源完全不可移植(东亚 T2D PRS 整体高 2.76 SD 为假象);锁定面板常不如年龄+分期。",
   fig="risk_biomarker_benchmark/results/fig1_prs_ancestry.png", cap="同一 PRS 权重换祖源即不可解释"),
 dict(num="07", id="noncoding", title="顺式调控与非编码变异效应", domain="剪接/调控变异", prio="S",
   data="SpliceAI 五模型集成预训练权重 + ClinVar GRCh37(chr1/2/17)1,883 个变异 + Ensembl 参考序列",
   method="零样本预测剪接变异效应,对 ClinVar 致病/良性真值",
   res=[("致病典型剪接 vs 良性 AUROC","0.998"),("全部致病 vs 良性 AUROC","0.905"),("非典型/深内含子致病漏检","≈85%")],
   boundary="零样本预测只在模型擅长的变异类别(典型剪接位点破坏)成立;信号随离剪接位点距离迅速衰减,离开语法就基本失明。Enformer/Borzoi 等需 GPU 未测。",
   fig="noncoding_benchmark/results/fig1_spliceai.png", cap="典型剪接近乎完美、非典型漏检"),
 dict(num="08", id="mrna", title="小核酸与 mRNA / UTR 构建设计", domain="5′UTR→翻译效率", prio="A",
   data="Optimus 5-Prime 预训练 CNN(Sample 2019)+ 随机 50nt 文库 MRL(GSE114002)+ 41,862 条真实人源 5′UTR",
   method="零样本预测核糖体负载(MRL),对随机/内源真值;ViennaRNA 基线对照",
   res=[("随机文库留出 r²","0.934"),("真实人源 5′UTR r²","0.746"),("高深度子集 r²","0.804")],
   boundary="少数'基本兑现'的一行:泛化到没见过的真实 5′UTR 仍强,并学到 uAUG 降翻译的机制。但预测的是 TE 非蛋白产量;50nt、HEK293 语境专用,换细胞/长度/读出需重训。",
   fig="mrna_utr_benchmark/results/fig1_mrl.png", cap="预训练 TE 模型泛化到内源 5′UTR"),
 dict(num="09", id="admet", title="小分子活性、ADMET 与 RNA 结合", domain="QSAR / ADMET", prio="A",
   data="ADMET-AI 预训练 D-MPNN 集成 + TDC 8 终点(官方骨架划分)+ RDKit 指纹 QSAR 基线",
   method="多终点 ADMET 基准;检验单点 SAR、终点混训、适用域三条边界",
   res=[("1 个客户点学 SAR(Spearman)","0"),("亲脂性 vs 溶解度标签相关","−0.55"),("溶解度 随机→骨架划分","0.81→0.54")],
   boundary="预训练工具在标准基准很强(多终点 0.9+),但三条边界全坐实:单点学不出 SAR(需数百~上千点);不同终点严禁混训;换骨架明显掉。",
   fig="admet_qsar_benchmark/results/fig1_admet_qsar.png", cap="换骨架掉、终点负相关、单点无 SAR"),
 dict(num="10", id="protein", title="蛋白/抗体设计:零样本变异排序", domain="蛋白设计打分", prio="A",
   data="ESM-2(35M/150M/650M 开放权重)+ ProteinGym DMS 3 个 assay(β-内酰胺酶/GB1/GFP)+ BLOSUM62 基线",
   method="零样本变异效应(masked-marginal)对实测适应度 Spearman,规模缩放",
   res=[("酶活 β-内酰胺酶 ρ(650M)","0.73"),("结合 GB1 ρ","0.28"),("荧光 GFP ρ(<BLOSUM 0.25)","0.05")],
   boundary="按表型分层:酶活/稳定性可用且受益于规模;结合亲和力弱、缩放停滞;折叠阈值主导的荧光上预训练模型反被平凡 BLOSUM 击败——真实边界。",
   fig="protein_design_benchmark/results/fig1_esm_dms.png", cap="ESM-2 按性状分层:酶活强、结合弱、荧光失败"),
 dict(num="11", id="pheno", title="表型命中反推与实验模型匹配", domain="靶点反推 / MoA", prio="A",
   data="PRISM Repurposing 药敏(531 单靶点药)+ DepMap CRISPR 依赖(18,443 基因 × 403 细胞系)",
   method="药敏谱 vs 基因依赖谱相关,反推真实靶点排名;最近邻药物 MoA 共享率",
   res=[("真实靶点全基因组中位排名","10,636 / 18,443"),("最近邻药物共享 MoA","65.7%"),("随机期望","3.8%")],
   boundary="反推'机制类'有效(MoA 65.7% vs 随机 3.8%),但反推'物理靶点'基本失败(比随机还差)。矩阵边界被强力坐实:表型指纹相似≠直接结合靶点。",
   fig="phenotype_target_benchmark/results/fig1_phenotype_target.png", cap="MoA 可反推、物理靶点不可反推"),
 dict(num="12", id="sc", title="单细胞身份 / 干性 / 衰老分型", domain="参考映射注释", prio="S",
   data="HCA 骨髓图谱(52,891 细胞)预训练 scVI/scANVI;跨平台测试集 Triana 2021、Tabula Sapiens;删除 pDC/浆细胞查未知群预警",
   method="scANVI+scArches 标签迁移;CytoTRACE2 干性;SenCID 衰老;未知群检测",
   res=[("跨平台粗分类 Acc/F1","0.87 / 0.79"),("换平台(测试集 B)","0.65 / 0.63"),("未知群预警(分类器置信度)","不可用")],
   boundary="大谱系注释可用,细亚群不稳且跨平台掉;干性排序可用、绝对值不可比;'未知群预警'不能用分类器置信度做(需专门的 OOD 方法)。",
   fig="sc_identity_benchmark/results/fig2_novelty_roc.png", cap="跨平台注释与未知群检测"),
 dict(num="13", id="senes", title="衰老分型深挖:特征擂台 × 跨诱导", domain="衰老评分", prio="B",
   data="GSE115301(RAS 衰老单细胞)+ Casella 2019(复制/阿霉素/辐射多诱导 bulk);7 个公开衰老特征集",
   method="各特征集 AUROC 擂台;跨诱导迁移;衰老亚型可分性",
   res=[("SenMayo AUROC","0.91"),("Reactome 通路集 AUROC","0.51"),("衰老亚型(现成基因集)","分不开")],
   boundary="'衰老分数'不是一回事:同数据不同特征集 AUROC 0.51→0.91。SenMayo+核心标记+增殖缺失稳健可跨诱导;通路级/部分文献集不可用也不迁移;亚型需专门方法。",
   fig="senescence_benchmark/results/fig1_senescence.png", cap="衰老特征擂台与跨诱导迁移"),
 dict(num="14", id="amr", title="微生物耐药(AMR)基因型→表型", domain="AMR 精准用药", prio="A",
   data="BV-BRC 肺炎克雷伯菌实测药敏(~10 万条)+ NDARO/AMRFinderPlus 获得性耐药基因;2,355 基因组 × 12 药",
   method="携带耐药基因→实测耐药的灵敏度/特异度/PPV/漏检",
   res=[("blaKPC+ → meropenem 耐药","98%"),("任意碳青霉烯酶+ → 耐药","96%"),("耐药菌不带任何已知碳青霉烯酶","≈70%")],
   boundary="基因型适合'排除用药(rule-in)',不适合'确认可用(rule-out)':'没查到耐药基因'≠敏感,70% 碳青霉烯耐药靠孔蛋白缺失/外排/突变,基因检测看不到(危险漏检)。",
   fig="amr_benchmark/results/fig1_amr.png", cap="耐药基因阳性预测准、阴性不可靠"),
 dict(num="15", id="viru", title="微生物毒力位点与基因组酶潜能", domain="毒力 / 药代潜能", prio="B",
   data="BV-BRC 2,186 个肺炎克雷伯菌基因组(按分离部位分层)+ sp_gene 毒力/代谢酶目录",
   method="hvKp 铁载体位点在侵袭 vs 非侵袭的富集;肠道药物代谢酶基因组普查",
   res=[("yersiniabactin 侵袭富集 OR","1.72"),("salmochelin OR","1.72"),("总毒力因子数区分侵袭","几乎不区分")],
   boundary="毒力预测要看具体位点(铁载体),不是毒力基因总数(被共有菌毛/荚膜/LPS 主导)。药代层只做了基因组酶潜能普查(金标准活性数据在付费墙后);基因存在≠活性。",
   fig="virulence_drugmetab_benchmark/results/fig1_virulence.png", cap="hvKp 铁载体位点富集、总数不区分"),
 dict(num="16", id="microbiome", title="肠道菌群药物代谢(五层贯通)", domain="药物代谢转化", prio="S",
   data="Zimmermann 2019 Nature 原始数据(figshare, 271 药 × 76 肠菌)+ 代谢基因 BLAST + 非靶质谱 + 28 粪便群落",
   method="结构→代谢(RF CV)、基因→菌株(BLAST GBM)、Δm→生物转化、群落 ShortBRED 预测",
   res=[("结构预测代谢(锐化)AUROC","0.79"),("基因→哪株菌代谢 AUROC","0.84"),("质量差富集于已知生物转化","89×")],
   boundary="五层贯通:结构 0.68/0.79 中等 → 基因层 0.84(真>随机 p=1.5e-5)最强 → 产物 Δm 89× 富集且官能团自洽 → 群落外推显著但中等、与分类学共线。基因≠活性;冗余通路失灵;单 Δm≠单反应。",
   fig="microbiome_drugmetab_benchmark/results/fig2_gene_pred.png", cap="基因 BLAST 同源预测哪株菌代谢(真>随机)"),
 dict(num="17", id="hybrid", title="玉米杂交种基因组预测", domain="杂种表现预测", prio="A",
   data="Technow 2014 玉米 Dent×Flint(123+86 系,35,478 标记,1,254 杂交种)",
   method="杂交种 A/D 关系 GBLUP(BGLR),加性 vs 加性+显性,T0/T1/T2 CV",
   res=[("T0 干物质/产量","0.93 / 0.87"),("T1 一亲本新","0.80"),("T2 双亲皆新","0.59–0.65")],
   boundary="双亲已测时高精度;随亲本未见急剧下降(T2 高方差)——部署核心边界。显性/SCA 只带 +0.01:杂交表现主要加性(GCA≫SCA)。",
   fig="hybrid_prediction_benchmark/results/fig1_hybrid.png", cap="玉米杂交预测 T0→T1→T2 递减"),
 dict(num="18", id="rice", title="水稻杂种优势预测", domain="杂种优势", prio="A",
   data="Xie 2022 Genome Biology(265 品种 × 2 测验种,3K-RGP SNP,390 杂交种,F1 与中亲杂种优势)",
   method="杂交种 A/D 关系 GBLUP,预测 F1 表现 vs 杂种优势本身,留出品种 CV",
   res=[("F1 穗粒数 / 产量","0.73 / 0.57"),("产量杂种优势 MPH","0.21→0.31"),("显性对产量杂种优势","+50%")],
   boundary="F1 表现可预测但比玉米低(留出整品种+跨籼粳);杂种优势本身难得多(非加性残差)。显性只在产量杂种优势上显著有用——与玉米(GCA≫SCA)相反,印证水稻非加性主导产量杂种优势。",
   fig="rice_heterosis_benchmark/results/fig1_rice_heterosis.png", cap="F1 可预测、杂种优势难;显性只助产量杂种优势"),
]

THEMES=[
 ("A","分子遗传因果与精准用药",["molqtl","molqtlc","pqtlepi","reqtl"]),
 ("B","临床基因组、免疫与风险",["neo","risk","noncoding"]),
 ("C","单细胞身份与衰老",["sc","senes"]),
 ("D","分子设计(蛋白/核酸/小分子)",["mrna","admet","protein"]),
 ("E","表型命中与靶点反推",["pheno"]),
 ("F","微生物组:耐药/毒力/药物代谢",["amr","viru","microbiome"]),
 ("G","育种:杂交与杂种优势",["hybrid","rice"]),
]
byid={m["id"]:m for m in M}

def esc(s): return html.escape(str(s))
def results_html(res):
    cells="".join(f'<div class="kv"><span class="kv-l">{esc(l)}</span><span class="kv-v">{esc(v)}</span></div>' for l,v in res)
    return f'<div class="kvs">{cells}</div>'

mods_html=[]
for m in M:
    b=img64(m["fig"]); imgtag=f'<figure class="fig"><img alt="{esc(m["cap"])}" src="data:image/png;base64,{b}"><figcaption>{esc(m["cap"])}</figcaption></figure>' if b else ""
    mods_html.append(f'''
<section class="mod" id="{m['id']}">
  <div class="mod-head">
    <div class="mod-num">{m['num']}</div>
    <div>
      <div class="mod-tags"><span class="tag tag-dom">{esc(m['domain'])}</span><span class="tag tag-prio prio-{m['prio']}">优先级 {m['prio']}</span></div>
      <h3>{esc(m['title'])}</h3>
    </div>
  </div>
  <div class="mod-body">
    <div class="mod-left">
      <div class="field"><div class="field-l">数据(全部公开)</div><div class="field-v">{esc(m['data'])}</div></div>
      <div class="field"><div class="field-l">方法</div><div class="field-v">{esc(m['method'])}</div></div>
      {results_html(m['res'])}
      <div class="boundary"><div class="boundary-l">诚实边界</div><div class="boundary-v">{esc(m['boundary'])}</div></div>
    </div>
    <div class="mod-right">{imgtag}</div>
  </div>
</section>''')

theme_sections=[]
for tid,tname,ids in THEMES:
    inner="".join(mods_html[[x["id"] for x in M].index(i)] for i in ids)
    theme_sections.append(f'<div class="theme"><div class="theme-bar"><span class="theme-id">{tid}</span><h2>{esc(tname)}</h2></div>{inner}</div>')

# ---------------- full productized modules (uploaded reports) ----------------
def tbl(headers, rows, hl=None):
    th="".join(f"<th>{esc(h)}</th>" for h in headers)
    trs=""
    for i,r in enumerate(rows):
        cls=' class="hl"' if hl is not None and i in hl else ''
        tds="".join(f"<td>{c}</td>" for c in r)
        trs+=f"<tr{cls}>{tds}</tr>"
    return f'<table class="dt"><thead><tr>{th}</tr></thead><tbody>{trs}</tbody></table>'

FULL=[]

# ---- 19 · CGP ----
cgp_dash=tbl(["生物标志物","值","人群位置 / 说明"],[
 ["TMB(全外显子)","<b>48.4</b> mut/Mb","同癌种第 94.9 百分位(138 例 COADREAD 参照)"],
 ["MSI 状态","<b>MSI-H</b>","同源聚合物 indel 8.26/Mb · 第 98.6 百分位"],
 ["HRD 签名(SBS3)","阴性 / 不确定","SBS3 暴露 0.009 · indeterminate"],
 ["MMR 签名负荷","<b>0.64</b>","SBS6/15/20/26/44 合计占比"],
])
cgp_tier=tbl(["分级","含义","变异数"],[
 ['<span class="pill pA">Tier I</span>',"具强临床意义(本癌种 A/B 级)","1"],
 ['<span class="pill pA2">Tier II</span>',"具潜在临床意义(跨癌种/低等级)","12"],
 ['<span class="pill pN">Tier III</span>',"致癌候选(热点/TSG失活/模型预测)","137"],
 ['<span class="pill pN">Tier IV</span>',"良性或可能良性","1,690"],
])
cgp_var=tbl(["基因","蛋白改变","VAF","热点","AlphaMissense","分级"],[
 ["BRAF","V600E","0.35","是","0.993",'<span class="pill pA">Tier I</span>'],
 ["GNAQ","R183Q","0.30","是","0.997",'<span class="pill pA2">Tier II</span>'],
 ["BRCA2","T2515Nfs*24","0.31","否","—",'<span class="pill pA2">Tier II</span>'],
 ["ATM","R337H","0.36","是","0.293",'<span class="pill pA2">Tier II</span>'],
 ["ARID1A","Q766Pfs*51","0.34","否","—",'<span class="pill pA2">Tier II</span>'],
],hl={0})
cgp_evi=tbl(["标志物","分子特征","相关药物","方向","等级","疾病背景","出处"],[
 ["MSI-H/dMMR","MSI-H","Pembrolizumab / Dostarlimab","Sensitivity","A (FDA tissue-agnostic)","实体瘤","rule"],
 ["TMB-H","TMB≥10","Pembrolizumab","Sensitivity","A (FDA tissue-agnostic)","实体瘤","rule"],
 ["BRAF V600E","BRAF V600E","Encorafenib + Cetuximab","Sensitivity","A","结直肠癌","EID9851"],
 ["ATM R337H","ATM Mutation","Olaparib","Sensitivity","A","去势抵抗前列腺癌(跨癌种)","EID8505"],
])
cgp_perf=tbl(["验证项","数值","口径"],[
 ["TMB 与 cBioPortal 公布值一致性","<b>0.990</b>","Spearman ρ"],
 ["模拟 panel TMB vs 全外显子","0.807","Spearman ρ"],
 ["TMB≥10 阈值判定一致率","0.942","PPA/NPA"],
 ["MSI 判别(vs MANTIS≥0.4)","<b>0.968</b>","AUROC"],
 ["HRD 签名(SBS3 vs BRCA1/2 失活)","0.676","AUROC(弱)"],
])
FULL.append(dict(num="19",id="cgp",title="肿瘤综合基因组分析(CGP)· 体细胞变异分级与生物标志物",domain="临床基因组 · 单样本",prio="S",
 verdict="三条 A 级(FDA tissue-agnostic + CRC 适应症)生物标志物命中:MSI-H / TMB-H / BRAF V600E",
 vclass="ok",
 data="TCGA-A6-5665-01(COADREAD,场景 CRC_MSI_H)· 全外显子体细胞突变 · tumor–normal 配对 · 795 例 TCGA 参照队列",
 method="TMB/MSI/突变签名(COSMIC SBS v3.4)+ AMP/ASCO/CAP 四级变异分级 + CIViC 证据检索 + ClinicalTrials.gov 匹配",
 tables=[("01 · 生物标志物看板",cgp_dash),("02 · 变异分级汇总",cgp_tier),
         ("03 · Tier I/II 关键变异(节选)",cgp_var),("04 · 知识库证据(节选)",cgp_evi),
         ("07 · 分析性能(795 例队列实测)",cgp_perf)],
 boundary="仅供研究使用,未经 CAP/CLIA/NMPA 验证,不可用于诊疗。仅覆盖体细胞 SNV/Indel(无 CNV/融合/重排);胚系未区分(本例为配对样本,tumor-only 需额外胚系过滤);HRD 判定弱(AUROC 0.68);MSI 为同源聚合物 indel 密度代理指标,临床判读需 PCR/IHC;证据匹配为字符串规则,等级与适应症以原始知识库为准。"))

# ---- 20 · SORT1 GWAS2Gene ----
s_coloc=tbl(["基因","PP.H4","PP.H3","H4/H3","eQTL 主变异","eQTL p"],[
 ["SORT1 ← 送检","<b>1.000</b>","0.000","1.7e+08","rs12740374","3.25e-54"],
 ["PSRC1","1.000","0.000","6.3e+05","rs12740374","7.77e-37"],
 ["CELSR2","1.000","0.000","5.6e+03","rs12740374","1.87e-37"],
 ["STRIP1","0.388","0.055","7.07","rs17035665","1.50e-03"],
],hl={0})
s_mr=tbl(["环节","值"],[
 ["工具变量","rs12740374(效应等位 T)"],
 ["暴露:SORT1 表达","+1.324 SD/allele(p=3.25e-54)"],
 ["结局:LDL 胆固醇","−0.148 SD/allele(p<1e-300)"],
 ["Wald 比值","<b>−0.112</b>(p=2.37e-100)· SORT1 ↑ → LDL ↓"],
])
s_pqtl=tbl(["基因","eQTL PP.H4","蛋白是否被检测","pQTL PP.H4","说明"],[
 ["SORT1 ← 送检","1.000","是","0.021","主效 pQTL 为 indel,被 GWAS 丢弃 → 跨层共定位未真正评估"],
 ["CELSR2","1.000","<b>平台未检测</b>","—","SomaScan 无探针"],
 ["PSRC1","1.000","<b>平台未检测</b>","—","SomaScan 无探针"],
])
FULL.append(dict(num="20",id="sort1",title="GWAS-to-Gene · SORT1 @ 1p13.3 × LDL 胆固醇",domain="靶点因果证据 · 单位点",prio="A",
 verdict="支持 SORT1 为因果基因:PP.H4=1.000、eQTL p=3.25e-54、MR 方向可判(Wald p=2.37e-100)",
 vclass="ok",
 data="GLGC 2021 LDL-C GWAS(EUR N=1.32M)· GTEx v8 肝 eQTL(QTD000266)· 1000G EUR LD · Sun 2018 INTERVAL SomaScan pQTL · 窗口内 41 基因 / 992 共享变异",
 method="coloc.abf 全基因扫描 + SuSiE-RSS 精细定位 + 单工具 MR(Wald)+ pQTL 跨层共定位与表位假象筛查",
 tables=[("02 · 共定位(窗口内全基因,按 PP.H4)",s_coloc),("04 · 效应方向(MR)",s_mr),
         ("0B · 蛋白层 pQTL 与表位假象筛查",s_pqtl)],
 boundary="阳性对照(Musunuru 2010 已证 rs12740374 调控 SORT1),流程复现已知答案。但统计共定位≠生物因果:SORT1/PSRC1/CELSR2 三基因共享同一变异、coloc 全判 PP.H4=1.0 分不开,需 MPRA/CRISPRi 锁定。样本外 LD 使 SuSiE 可信集系统性压缩为单变量(过度自信)。pQTL 主变异为 indel 被 GWAS 丢弃 → 不能误读为「分子层不支持」。"))

# ---- 21 · HMGCR GWAS2Gene ----
h_coloc=tbl(["基因","PP.H4","PP.H1","eQTL 主变异","eQTL p"],[
 ["POLK","0.417","0.422","rs6453133","2.12e-04"],
 ["POC5","0.320","0.540","rs11741997","4.53e-04"],
 ["HMGCR ← 送检(排名第10)","<b>0.060</b>","<b>0.877</b>","rs143528459","1.33e-02"],
],hl={2})
h_sqtl=tbl(["数据集","样本量","置换 p_beta","主变异","文献对应"],[
 ["GEUVADIS / LCL","445","<b>4.4e-08</b>","rs12916","HMGCR 3′UTR(LDL GWAS 主变异)"],
 ["GTEx / esophagus_mucosa","493","1.08e-05","rs3846662","外显子13跳跃(文献机制)"],
 ["GTEx / lung","510","3.03e-02","rs3846662","外显子13跳跃"],
])
h_sc=tbl(["数据集","共享变异","PP.H4","PP.H3","主变异"],[
 ["GTEx / esophagus_mucosa","1124","<b>0.796</b>","0.204","rs3846662"],
 ["GEUVADIS / LCL","1467","0.127","0.873","rs3846662"],
])
FULL.append(dict(num="21",id="hmgcr",title="GWAS-to-Gene · HMGCR @ 5q13.3 × LDL(阴性结论的正确读法)",domain="靶点因果证据 · 单位点",prio="A",
 verdict="判定:证据不足(肝脏稳态表达层无 cis-eQTL 信号,PP.H1=0.877)——但换分子层+换组织,剪接 QTL 真实存在",
 vclass="warn",
 data="同 SORT1 资源 + eQTL Catalogue 四分子层(ge/exon/txrev/leafcutter)+ 跨 20 个剪接数据集扫描 · HMGCR 是他汀靶点",
 method="肝脏四分子层置换检验 → 跨组织 sQTL 扫描 → 剪接信号与 LDL GWAS 共定位(检验「机制走剪接、eQTL 看不到」这一可证伪假设)",
 tables=[("02 · 肝脏 coloc(送检基因排名第10)",h_coloc),("A2 · 跨组织 sQTL 扫描(7/20 显著)",h_sqtl),
         ("A3 · 剪接信号 × LDL 共定位",h_sc)],
 boundary="肝脏「证据不足」判定维持不变,但读法关键:HMGCR 机制以外显子13跳跃(剪接)为主,cis-eQTL 衡量稳态总表达、看不到它;叠加 GTEx 肝 n=208 功效限制。换到样本量足够的组织,sQTL 真实存在(食管 PP.H4=0.796,rs3846662)。教训:对这类靶点仅「加一层 sQTL」不够,必须「加样本量足够的 sQTL」;且跨组织剪接-LDL 共定位≠该组织是效应组织(剪接常跨组织共享)。"))

def render_full(m):
    vcls="vok" if m["vclass"]=="ok" else "vwarn"
    tabs="".join(f'<div class="dtwrap"><div class="dt-cap">{esc(t)}</div>{html_tbl}</div>' for t,html_tbl in m["tables"])
    return f'''
<section class="mod full" id="{m['id']}">
  <div class="mod-head">
    <div class="mod-num">{m['num']}</div>
    <div><div class="mod-tags"><span class="tag tag-dom">{esc(m['domain'])}</span><span class="tag tag-prio prio-{m['prio']}">优先级 {m['prio']}</span></div>
    <h3>{esc(m['title'])}</h3></div>
  </div>
  <div class="verdict {vcls}"><span class="verdict-l">判定</span>{esc(m['verdict'])}</div>
  <div class="field"><div class="field-l">数据(全部公开)</div><div class="field-v">{esc(m['data'])}</div></div>
  <div class="field"><div class="field-l">方法</div><div class="field-v">{esc(m['method'])}</div></div>
  {tabs}
  <div class="boundary"><div class="boundary-l">诚实边界</div><div class="boundary-v">{esc(m['boundary'])}</div></div>
</section>'''

theme_H='<div class="theme"><div class="theme-bar"><span class="theme-id">H</span><h2>成品交付模块 · 单样本 / 单位点 RUO 报告(融入上传报告)</h2></div>'+ \
  '<p class="lead" style="margin:4px 0 10px">以下三个模块是上传的成品报告的完整复原——与前 18 条「横向能力×边界」项目线互补,它们是「纵向单样本/单位点交付」。CGP 对应临床基因组新域;SORT1/HMGCR 对应项目线 01/02/03 的产品化版本,并带来 sQTL 跨组织救援与 pQTL/indel 陷阱的增量。</p>'+ \
  "".join(render_full(m) for m in FULL)+"</div>"
theme_sections.append(theme_H)

# overview rows
ov_rows="".join(f'''<tr><td><a href="#{m['id']}">{m['num']}</a></td><td>{esc(m['title'])}</td><td>{esc(m['domain'])}</td><td><span class="prio-pill prio-{m['prio']}">{m['prio']}</span></td><td class="ov-metric">{esc(m['res'][0][1])}<span class="ov-metric-l"> · {esc(m['res'][0][0])}</span></td></tr>''' for m in M)
ov_rows+="".join(f'''<tr class="ov-full"><td><a href="#{m['id']}">{m['num']}</a></td><td>{esc(m['title'])}</td><td>{esc(m['domain'])}</td><td><span class="prio-pill prio-{m['prio']}">{m['prio']}</span></td><td class="ov-metric ov-verdict">{esc(m['verdict'][:38])}…</td></tr>''' for m in FULL)

HTML=f'''<!DOCTYPE html>
<html lang="zh-CN"><head><meta charset="UTF-8"><meta name="viewport" content="width=device-width, initial-scale=1.0">
<title>开源预训练资产 × 公开真值:生物医药决策矩阵逐行实测总报告</title>
<link rel="preconnect" href="https://fonts.googleapis.com"><link rel="preconnect" href="https://fonts.gstatic.com" crossorigin>
<link href="https://fonts.googleapis.com/css2?family=JetBrains+Mono:wght@400;500&family=Noto+Sans+SC:wght@400;500;600;700&family=Plus+Jakarta+Sans:wght@500;600;700;800&display=swap" rel="stylesheet">
<style>
:root{{--paper:#fff;--ink:#111827;--ink2:#374151;--mute:#4B5563;--hair:#D1D5DB;--accent:#0D9488;--accent-text:#0B5D56;--accent2:#2563EB;--accent2-text:#1E40AF;--band:#0F172A;--band-ink:#F8FAFC;--band-ink2:#CBD5E1;--band-acc:#5EEAD4;--warn:#B45309;--warn-bg:#FEF3C7}}
*,*::before,*::after{{box-sizing:border-box}}
html{{font-size:16px;-webkit-font-smoothing:antialiased}}
body{{margin:0;background:var(--paper);color:var(--ink);font-family:'Plus Jakarta Sans','Noto Sans SC',-apple-system,BlinkMacSystemFont,sans-serif;line-height:1.7}}
a{{color:var(--accent-text);text-decoration:none}}a:hover{{color:var(--accent2-text)}}
.page{{padding:48px clamp(20px,6vw,88px) 80px;max-width:1280px;margin:0 auto}}
.hero{{padding-bottom:34px;border-bottom:2px solid var(--ink)}}
.eyebrow{{font-family:'JetBrains Mono',monospace;font-size:12.5px;letter-spacing:.08em;color:var(--accent-text);text-transform:uppercase;margin-bottom:14px}}
h1{{margin:0 0 16px;font-size:clamp(30px,4vw,48px);line-height:1.14;font-weight:800;letter-spacing:-.025em;text-wrap:balance}}
.deck{{margin:0;font-size:17.5px;color:var(--ink2);max-width:70ch}}
.hero-metrics{{display:flex;flex-wrap:wrap;gap:34px;margin-top:30px}}
.hm{{border-left:3px solid var(--accent);padding-left:16px}}
.hm-n{{font-size:clamp(30px,4vw,44px);font-weight:800;line-height:1;color:var(--accent-text);letter-spacing:-.03em}}
.hm-l{{font-size:13px;color:var(--mute);margin-top:6px}}
.ruo{{margin-top:26px;background:var(--warn-bg);border:1px solid #FDE68A;border-radius:10px;padding:14px 18px;font-size:13.5px;color:#7c4a03}}
.sec{{margin-top:58px;padding-top:30px;border-top:1px solid var(--hair)}}
.sec-k{{font-family:'JetBrains Mono',monospace;font-size:12.5px;letter-spacing:.06em;color:var(--mute);text-transform:uppercase;margin-bottom:8px}}
h2.sech{{margin:0 0 20px;font-size:25px;font-weight:800;letter-spacing:-.02em}}
p.lead{{font-size:16.5px;color:var(--ink2);max-width:74ch}}
table.ov{{width:100%;border-collapse:collapse;font-size:13.8px;margin-top:8px}}
table.ov th{{text-align:left;padding:9px 10px;border-bottom:2px solid var(--ink);font-size:12px;letter-spacing:.03em;color:var(--mute);text-transform:uppercase}}
table.ov td{{padding:9px 10px;border-bottom:1px solid var(--hair);vertical-align:top}}
table.ov tr:hover td{{background:#F0FDFA}}
.ov-metric{{font-family:'JetBrains Mono',monospace;font-weight:600;color:var(--accent-text);white-space:nowrap}}
.ov-metric-l{{font-family:'Plus Jakarta Sans';font-weight:400;color:var(--mute)}}
.prio-pill,.tag-prio{{font-family:'JetBrains Mono',monospace;font-weight:600;font-size:11.5px;padding:2px 8px;border-radius:999px}}
.prio-S{{background:#CCFBF1;color:#0B5D56}}.prio-A{{background:#DBEAFE;color:#1E40AF}}.prio-B{{background:#F3F4F6;color:#4B5563}}
.theme{{margin-top:52px}}
.theme-bar{{display:flex;align-items:center;gap:14px;margin:0 0 6px;padding:10px 0;border-bottom:2px solid var(--accent)}}
.theme-id{{font-family:'JetBrains Mono',monospace;font-weight:700;font-size:15px;color:#fff;background:var(--accent);width:30px;height:30px;display:flex;align-items:center;justify-content:center;border-radius:7px}}
.theme-bar h2{{margin:0;font-size:21px;font-weight:800;letter-spacing:-.02em}}
.mod{{padding:26px 0;border-bottom:1px solid var(--hair)}}
.mod-head{{display:flex;gap:16px;align-items:flex-start;margin-bottom:14px}}
.mod-num{{font-family:'JetBrains Mono',monospace;font-size:20px;font-weight:700;color:var(--accent-text);min-width:38px}}
.mod-tags{{display:flex;gap:8px;margin-bottom:5px;flex-wrap:wrap}}
.tag{{font-size:11.5px;padding:2px 9px;border-radius:999px;font-weight:600}}
.tag-dom{{background:#F0FDFA;color:#0B5D56;border:1px solid #99F6E4}}
h3{{margin:0;font-size:19.5px;font-weight:700;letter-spacing:-.01em}}
.mod-body{{display:grid;grid-template-columns:1fr 1fr;gap:28px}}
.field{{margin-bottom:12px}}
.field-l{{font-size:12px;font-weight:600;color:var(--mute);text-transform:uppercase;letter-spacing:.03em;margin-bottom:3px}}
.field-v{{font-size:14.5px;color:var(--ink2)}}
.kvs{{display:flex;flex-wrap:wrap;gap:10px;margin:14px 0}}
.kv{{background:#F8FAFC;border:1px solid var(--hair);border-radius:9px;padding:9px 13px;min-width:120px}}
.kv-l{{display:block;font-size:11.5px;color:var(--mute);margin-bottom:3px}}
.kv-v{{display:block;font-family:'JetBrains Mono',monospace;font-size:19px;font-weight:600;color:var(--accent-text)}}
.boundary{{margin-top:12px;background:var(--warn-bg);border-left:3px solid var(--warn);border-radius:0 8px 8px 0;padding:11px 15px}}
.boundary-l{{font-size:12px;font-weight:700;color:var(--warn);text-transform:uppercase;letter-spacing:.04em;margin-bottom:3px}}
.boundary-v{{font-size:14px;color:#78350F}}
.fig{{margin:0}}
.fig img{{width:100%;border:1px solid var(--hair);border-radius:8px;display:block}}
.fig figcaption{{font-size:12.5px;color:var(--mute);margin-top:7px}}
.band{{background:var(--band);color:var(--band-ink);border-radius:16px;padding:38px clamp(22px,4vw,48px);margin-top:58px}}
.band .sec-k{{color:var(--band-acc)}}
.band h2{{color:#fff;margin:0 0 18px;font-size:24px;font-weight:800}}
.band p,.band li{{color:var(--band-ink2);font-size:15.5px}}
.band strong{{color:#fff}}
.band ul{{padding-left:20px}}
.band li{{margin-bottom:10px}}
.intg{{display:grid;grid-template-columns:repeat(auto-fit,minmax(260px,1fr));gap:16px;margin-top:18px}}
.intg-card{{background:#0b1324;border:1px solid var(--band-hair,#334155);border-radius:12px;padding:18px}}
.intg-card h4{{margin:0 0 8px;color:var(--band-acc);font-size:15.5px}}
.intg-card p{{margin:0;font-size:14px}}
.snap{{width:100%;border-collapse:collapse;font-size:13.5px;margin-top:10px}}
.snap th,.snap td{{text-align:left;padding:8px 10px;border-bottom:1px solid var(--hair)}}
.snap th{{font-size:12px;color:var(--mute);text-transform:uppercase;border-bottom:2px solid var(--ink)}}
.foot{{margin-top:50px;padding-top:22px;border-top:1px solid var(--hair);font-size:13px;color:var(--mute)}}
.mod.full{{padding:30px 0}}
.verdict{{display:flex;gap:12px;align-items:baseline;border-radius:10px;padding:13px 17px;margin:6px 0 16px;font-size:15.5px;font-weight:600}}
.verdict-l{{font-family:'JetBrains Mono',monospace;font-size:11.5px;font-weight:700;letter-spacing:.05em;padding:2px 9px;border-radius:999px;white-space:nowrap}}
.vok{{background:#ECFDF5;border:1px solid #A7F3D0;color:#065F46}}.vok .verdict-l{{background:#10B981;color:#fff}}
.vwarn{{background:var(--warn-bg);border:1px solid #FDE68A;color:#78350F}}.vwarn .verdict-l{{background:var(--warn);color:#fff}}
.dtwrap{{margin:14px 0 4px}}
.dt-cap{{font-family:'JetBrains Mono',monospace;font-size:12px;letter-spacing:.04em;color:var(--mute);text-transform:uppercase;margin-bottom:6px}}
table.dt{{width:100%;border-collapse:collapse;font-size:13.4px}}
table.dt th{{text-align:left;padding:7px 10px;border-bottom:2px solid var(--ink);font-size:11.5px;color:var(--mute);text-transform:uppercase;letter-spacing:.02em;white-space:nowrap}}
table.dt td{{padding:7px 10px;border-bottom:1px solid var(--hair);vertical-align:top}}
table.dt tr.hl td{{background:#F0FDFA;font-weight:600}}
table.dt td b{{color:var(--accent-text);font-family:'JetBrains Mono',monospace}}
.pill{{font-family:'JetBrains Mono',monospace;font-size:11px;font-weight:600;padding:1px 8px;border-radius:999px;white-space:nowrap}}
.pA{{background:#CCFBF1;color:#0B5D56}}.pA2{{background:#DBEAFE;color:#1E40AF}}.pN{{background:#F3F4F6;color:#4B5563}}
@media(max-width:820px){{.mod-body{{grid-template-columns:1fr}}table.dt{{font-size:12px}}}}
</style></head><body><div class="page">

<header class="hero">
  <div class="eyebrow">Research-Use-Only · 跨域实测总报告 · 2026-11-30</div>
  <h1>开源预训练资产 × 公开真值:一张生物医药决策矩阵的逐行实测</h1>
  <p class="deck">同一套方法论贯穿 18 条项目线:公开数据库与预训练模型做「固定资产」,把一份未参与训练的留出数据投影进去,输出客制化结果,再用公开真值复算验证一遍。每个数字都是本会话实际跑出来的,不是引用的宣称值。核心交付物不只是「能做」,而是「在哪成立、在哪失效」。</p>
  <div class="hero-metrics">
    <div class="hm"><div class="hm-n">18<span style="font-size:.5em">+3</span></div><div class="hm-l">项目线 + 成品交付模块</div></div>
    <div class="hm"><div class="hm-n">8</div><div class="hm-l">主题域</div></div>
    <div class="hm"><div class="hm-n">100%</div><div class="hm-l">公开可复现数据</div></div>
    <div class="hm"><div class="hm-n">0</div><div class="hm-l">宣称值(全部实算)</div></div>
  </div>
  <div class="ruo"><strong>仅供研究使用(Research Use Only)。</strong> 本报告为方法学可行性与边界评估,所有结论为统计学/计算层面的实测,未经临床或监管验证,不构成诊断、治疗、用药或育种决策建议。每条项目线的「诚实边界」与原始 README/脚本可逐条复核。</div>
</header>

<section class="sec">
  <div class="sec-k">00 · Overview</div>
  <h2 class="sech">项目线一览与关键验证指标</h2>
  <p class="lead">每条项目线都跑通「公开预训练/预计算资产 → 单客户/留出样本 → 客制化输出 → 公开真值复算」。优先级 S/A/B 表示该能力在实测中「兑现程度 × 可部署性」的综合判断。点击编号跳到详情。</p>
  <table class="ov"><thead><tr><th>#</th><th>项目线</th><th>域</th><th>优先级</th><th>头条验证指标</th></tr></thead><tbody>{ov_rows}</tbody></table>
</section>

<div class="band">
  <div class="sec-k">贯穿全局的一个发现</div>
  <h2>能力在模型擅长的语境内成立;换语境就系统性衰减</h2>
  <p>把 18 条线放在一起,最稳的规律不是某个模型多强,而是<strong>每个能力都有一条清晰的「语境边界」</strong>,跨过去精度就掉,甚至不如平凡基线:</p>
  <ul>
    <li><strong>换祖源</strong> → eQTL 复现 77%→33%;PRS 跨祖源完全不可移植(东亚 T2D 被欧洲阈值判 91% 高风险)。</li>
    <li><strong>换平台 / 细胞语境</strong> → 单细胞注释跨平台 0.87→0.65;衰老分数随特征集 0.51↔0.91。</li>
    <li><strong>换化学骨架 / 性状</strong> → QSAR 0.81→0.54;蛋白语言模型在荧光上(0.05)反被 BLOSUM(0.25)击败。</li>
    <li><strong>换亲本 / 组织</strong> → 杂交预测 T0(0.9)→T2(0.6);HMGCR 肝脏 eQTL 阴性,换组织 sQTL 才见信号。</li>
    <li><strong>换证据层级</strong> → 结合≠免疫原性(0.95 vs 0.55);表型指纹能反推 MoA(65.7%)却反不出物理靶点(排名 10,636/18,443);基因型能 rule-in 耐药却不能 rule-out。</li>
  </ul>
  <p>因此交付的价值在于<strong>把「在哪成立、在哪失效、下一步补哪层证据」写清楚</strong>——而不是给一个脱离语境的分数。</p>
</div>

{''.join(theme_sections)}

<div class="band">
  <div class="sec-k">融入:上传的成品报告如何对接</div>
  <h2>上传报告已复原为完整模块(19–21);与九业务线 CRO 的对接地图</h2>
  <p>你上传的三份成品 RUO 报告现已作为<strong>完整模块</strong>整合在上方主题 H:<a href="#cgp" style="color:var(--band-acc)">19 肿瘤 CGP</a>、<a href="#sort1" style="color:var(--band-acc)">20 SORT1</a>、<a href="#hmgcr" style="color:var(--band-acc)">21 HMGCR</a>——含各自的生物标志物看板/共定位/MR/sQTL 救援等原始数据表。它们与前 18 条项目线是同一方法论的两种粒度:横向「逐行能力×边界」地图 ↔ 纵向「单样本/单位点成品交付」。与 Illumina 九业务线 CRO 报告的映射:</p>
  <div class="intg">
    <div class="intg-card"><h4>已覆盖 · D4 / D6</h4><p>D4 肿瘤 CGP ↔ 模块 19;D6 多组学 QTL 因果定位 ↔ 模块 20/21 + 项目线 01/02/03。结果与验证指标直接复用(MSI AUROC 0.97、SORT1 PP.H4=1.0)。</p></div>
    <div class="intg-card"><h4>相邻 · 已有基线</h4><p>D5 签名关联药物重定位 ↔ 项目线 11(表型反推);D8 甲基化分型 ↔ 单细胞主题;D1 星号等位/SV ↔ 可复用 1000G 流程。</p></div>
    <div class="intg-card"><h4>可补白行 · 外部验证设计已就位</h4><p>D2 非编码 AI 致病性(PrimateAI-3D/SpliceAI,本矩阵项目线 07 已起步)· D7 PRS 填充 · D9 CRISPR 脱靶——三条可继续补,验证真值与设计已在 CRO 报告给出。</p></div>
  </div>
</div>

<section class="sec">
  <div class="sec-k">08 · Snapshot</div>
  <h2 class="sech">数据与资源快照(节选)</h2>
  <table class="snap"><thead><tr><th>资源</th><th>用途</th><th>出现于</th></tr></thead><tbody>
  <tr><td>eQTL Catalogue(GTEx v8 等,远程 tabix)</td><td>eQTL/sQTL/reQTL 分子表型</td><td>01·02·04</td></tr>
  <tr><td>GLGC 2021 LDL-C GWAS · deCODE/AGES pQTL · UKB-PPP</td><td>结局性状 / 蛋白层</td><td>01·02·03</td></tr>
  <tr><td>ProteinGym DMS · ESM-2 开放权重</td><td>蛋白变异效应真值/模型</td><td>10</td></tr>
  <tr><td>TDC · ADMET-AI · RDKit</td><td>小分子 ADMET/QSAR</td><td>09</td></tr>
  <tr><td>MHCflurry 2.0 · IEDB</td><td>呈递模型 / 免疫原性真值</td><td>05</td></tr>
  <tr><td>SpliceAI · ClinVar · Optimus 5-Prime · GEO</td><td>变异效应 / 翻译效率</td><td>07·08</td></tr>
  <tr><td>DepMap/PRISM · TCGA/UCSC Xena · 1000G · PGS Catalog</td><td>靶点反推 / 预后 / PRS</td><td>06·11</td></tr>
  <tr><td>CELLxGENE/HCA · scVI/scANVI · SenCID · SenMayo</td><td>单细胞注释 / 衰老</td><td>12·13</td></tr>
  <tr><td>BV-BRC(PATRIC) · NDARO/AMRFinderPlus</td><td>微生物耐药/毒力</td><td>14·15</td></tr>
  <tr><td>Zimmermann 2019(figshare) 271药×76菌 全量</td><td>肠菌药物代谢五层</td><td>16</td></tr>
  <tr><td>Technow 2014(sommer) · Xie 2022(figshare) · 3K-RGP</td><td>玉米/水稻杂交基因组预测</td><td>17·18</td></tr>
  </tbody></table>
</section>

<section class="sec">
  <div class="sec-k">09 · Limits</div>
  <h2 class="sech">总体局限与适用边界</h2>
  <p class="lead">① 全部为 CPU 可算的方法;需 GPU 的大序列模型(Enformer/Borzoi/AlphaGenome)未纳入,相关结论仅覆盖 CPU 可跑的子集。② 多处用样本外 LD / 单平台 / 单组织,结论会偏乐观,已在各线边界标注。③ 「公开真值」本身有噪声与选择偏差;统计一致不等于生物学因果或临床效用。④ 本报告是方法学地图,非任一具体项目的交付文件;落地需各自的正交验证与合规流程。</p>
</section>

<div class="foot">开源预训练资产 × 公开真值 · 生物医药决策矩阵逐行实测 · 18 项目线 / 7 主题域 · 生成于 2026-11-30 · 仅供研究使用,不用于临床/育种决策。所有脚本、数据指针与逐行 README 存于代码库 <code>claude/wizardly-sagan-tabjm6</code> 分支。</div>

</div></body></html>'''

out=os.path.join(ROOT,"synthesis_report","matrix_validation_report.html")
with open(out,"w") as f: f.write(HTML)
print("written",out,"size",os.path.getsize(out))
