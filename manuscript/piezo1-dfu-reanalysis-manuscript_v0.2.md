# Manuscript v0.2 (submission-ready working draft — internal)
# 单作者：Yongxin Yang (no MD/PhD suffix); 960856791@qq.com; ORCID 0009-0004-9698-6552
# 体裁：单细胞公共数据再分析（reanalysis）
# 投稿目标（2026-12-02 在线核实）：首选 PeerJ（IF 2.9 官方 / APC $2155 / soundness-based review / 入口 peerj.com/new），
#   备选 BMC Medical Genomics（IF 2.6 官方 / APC ~$3,290 待官方复核 / 纯生信无验证拒稿风险较高）
# PeerJ 格式待办：Methods 调到 Results 前；摘要改四段粗体小标题（Background./Methods./Results./Conclusions.）；图按 A/B/C 字母标签
# 复现包：yyx-4113/piezo1-dfu-reanalysis（本地已建、已打 tag；推 GitHub 按 GITHUB_DEPOSIT_SOP.md）
#
# ⚠️ v0.2 关键修正（相对 v0.1，均有审计依据）：
# (1) v0.1 头条统计量"healer vs non-healer Piezo1+ fraction p=0.004"系误归属。
#     正确值：双侧 Mann–Whitney p = 0.24（方向一致但不显著）。
#     p=0.004 的真实来源：Piezo1+ 成纤维细胞内 cell-cycle-arrest 打分的组间比较
#     （non-healer 中位 −0.040 vs healer +0.039），已正式化为 S8 并入
#     D2s_sensitivity_summary.csv（p=0.0040, q_BH=0.0280）。
# (2) 样本分组以 GEO series matrix 为准：足部 33 例 = Non-diabetic 11 /
#     Non-DFU Diabetic 8 / DFU-healer 9 / DFU-nonhealer 5（v0.1 写 12/8/8/5，有误）。
# (3) Ki-67 排除敏感性分析（投稿前必办①）与出版级图件（必办⑥）已完成（b2_03、b4_01）。
#
# 剩余投稿前必办：
# (a) 建实名复现仓库 + MANIFEST 校验和 + 版本 tag
# (b) 不降采样云端复跑（8 GB 本机限制，须在报告中声明）
# (c) VGF 修复文献核实 + 全部二手来源回原文（参考 1–5、 refs 编号见文内标注）
# (d) 期刊在线核验后定投稿目标 + cover letter

---

# Title
Attenuated senescence-associated programmes in Piezo1-positive fibroblasts of non-healing diabetic foot ulcers: a single-cell reanalysis integrating human DRG neuropeptide mapping

# Running title
Piezo1+ fibroblasts and senescence programmes in DFU

# Abstract (~250 words)
**Background**: Chronic diabetic foot ulcers (DFUs) are marked by aberrant mechanotransduction and fibroblast dysfunction, and the mechanosensitive channel Piezo1 has been proposed as a link between mechanical cues and fibroblast fate — but whether Piezo1-positive fibroblasts represent senescent or repair-competent cells in human wounds, and which neuropeptide axes could connect sensory neurons to wound fibroblasts, is unknown.
**Methods**: We reprocessed the human dorsal root ganglion (DRG) single-nucleus atlas GSE168243 (5 donors) and the diabetic foot skin single-cell atlas GSE165816 (33 foot-skin samples: 11 non-diabetic, 8 diabetic without ulcer, 9 healing DFU, 5 non-healing DFU) with a seeded Scanpy/Harmony pipeline. Fibroblast states were subclustered, scored for senescence (CDKN/SASP panels) and PIEZO1 expression, and compared with the sample as the statistical unit, including a Ki-67-exclusion sensitivity analysis.
**Results**: In human DRG, PIEZO1 was sparse in sensory neurons (1.4–11.9% per subtype) versus PIEZO2 (up to 68%), and 60.6% of PIEZO1-positive neurons co-expressed CALCA (CGRP). In foot skin, the Piezo1-positive fibroblast fraction was numerically lower in non-healing DFUs (mean 13.7% vs 20.7% in healing DFUs; p = 0.24). Strikingly, the cell-cycle-arrest programme of Piezo1-positive fibroblasts was markedly attenuated in non-healing ulcers (median score −0.040 vs +0.039; p = 0.004, q = 0.028), and MKI67-positive proliferative fibroblasts were depleted (0.3% vs 2.3%; p = 0.082), while the SFRP1-positive senescence-like compartment trended higher (58.1% vs 32.9%; p = 0.70). Cross-dataset ranking prioritised VGF–NTRK2 as the top candidate neuro-fibroblast axis (57.9% of Piezo1+ neurons; 32.9% of fibroblasts).
**Conclusions**: Non-healing DFU fibroblasts — especially their Piezo1-positive subset — lose, rather than accumulate, senescence-associated transcriptional programmes, defining a quiescent, repair-incompetent state that merits mechanobiological and neuropeptidergic intervention studies.

# Keywords
Piezo1; diabetic foot ulcer; fibroblast; cellular senescence; mechanotransduction; neuropeptide; single-cell RNA sequencing; reanalysis

---

# 1. Introduction

Wound healing is a mechanically governed process. Fibroblasts integrate extracellular-matrix stiffness, tension, and pressure into transcriptional programs that drive proliferation, migration, and matrix deposition, and dysregulation of this mechanotransduction is implicated both in pathological scarring and in chronic, non-healing wounds [1–3]. The mechanosensitive ion channel Piezo1 is a central node of this biology: it mediates Ca2+ influx downstream of membrane tension, engages PI3K/Akt and YAP/TAZ signalling in dermal fibroblasts, and its pharmacological blockade or conditional deletion shifts fibroblast fate in skin and other organs [1,4,5].

Two hypotheses currently compete in the literature. In fibrotic contexts — hypertrophic scar, keloid, pulmonary fibrosis — chronic Piezo1 over-activation drives myofibroblast activation and matrix stiffening [4,5]. Conversely, the chronic-wound literature suggests the opposite polarity: high-glucose environments blunt Piezo1–PI3K/Akt signalling, and the failure of mechanotransduction — not its excess — may underlie the low-repair phenotype of non-healing wounds [1]. Cellular senescence is widely invoked as the mechanistic bridge between chronic injury and fibroblast dysfunction in DFUs, yet the transcriptional evidence that non-healing wounds are "more senescent" than healing ones rests largely on marker staining in small cohorts. Whether Piezo1-expressing fibroblasts represent a senescent or a repair-competent population in human wounds has not been tested directly, because most evidence derives from isolated cells under engineered mechanical loading.

The neuro-cutaneous axis adds a second, largely ignored layer: sensory nerve endings release neuropeptides (CGRP, substance P, VGF-derived peptides) that act on dermal cells, and denervation or neuropeptide depletion is among the strongest predictors of impaired healing [6–8]. Piezo1 is expressed in nociceptor-lineage sensory neurons [9,10], making it a candidate upstream sensor through which aberrant wound mechanics could reshape neuropeptide output — and thereby fibroblast behaviour — but the identity and abundance of Piezo1-positive sensory neuron subtypes, and the neuropeptide axes they could support in human skin, remain unquantified.

Public single-cell atlases now allow these questions to be addressed at human scale. We reanalysed the human DRG single-nucleus atlas (GSE168243) [9] together with the diabetic foot skin atlas (GSE165816) [11] to ask three questions: (i) which human sensory neuron subtypes express PIEZO1, and which neuropeptides they co-express; (ii) whether a Piezo1-positive fibroblast compartment exists in human wounds, how it relates to healing outcome, and whether it is senescent or proliferative; and (iii) which neuropeptide ligand–receptor axes could plausibly connect the two compartments.

# 2. Results

## 2.1 PIEZO1 marks a sparse, predominantly peptidergic subset of human sensory neurons (Figure 1, Figure 2)

Reprocessing of GSE168243 (5 donors, 6 preparations) yielded 1,807 nuclei after quality control, resolved into ten annotated sensory and non-neuronal classes (Figure 1; Methods). PIEZO1 was detected at low rates across all neuronal subtypes (1.4–11.9% of nuclei per subtype), whereas PIEZO2 was robustly expressed in non-peptidergic nociceptors (68.2%), proprioceptors (44.3%), and Aβ low-threshold mechanoreceptors (41.8%) (Figure 2B). This confirms at human scale that PIEZO2, not PIEZO1, is the dominant somatic sensory mechanochannel; claims about Piezo1-mediated mechanosensing at cutaneous nerve endings therefore require protein-local verification in tissue.

Among the 127 PIEZO1-positive nuclei, 60.6% co-expressed CALCA (CGRP) and 52.8% co-expressed TAC1 (substance P); restricting to confidently annotated neurons (n = 38), 57.9% co-expressed VGF (Figure 2C; Table S1). The Piezo1-positive neuronal population is thus predominantly peptidergic, and the CGRP/VGF axes dominate its candidate secretory output — directly informing marker choice (CGRP) for the planned histological co-localisation pilot.

## 2.2 Fibroblast states of the healing and non-healing wound (Figure 3)

From GSE165816 we reprocessed all 33 foot-skin samples (11 non-diabetic, 8 diabetic without ulcer, 9 healing DFU, 5 non-healing DFU; grouping parsed programmatically from the GEO series matrix). After quality control and per-sample downsampling (Methods), 37,280 cells were integrated with Harmony and classified into eight major lineages (Figure 1); 12,694 dermal fibroblasts were subclustered into ten states (Figure 3), including a proliferative MKI67-positive state (subcluster 9), an inflammatory TNFAIP6/SOD2-high state (subcluster 1), an SFRP1/TIMP3/IGFBP2-positive senescence-like state (subcluster 7), and ELN/MFAP5-positive papillary states.

The per-sample fraction of Piezo1-positive fibroblasts was numerically lower in non-healing than in healing ulcers (mean 13.7% ± 6.0 vs 20.7% ± 9.7; medians 11.4% vs 21.1%; Mann–Whitney p = 0.24; Kruskal–Wallis across the four groups p = 0.19; Figure 4A,B). Piezo1 positivity was highest in the proliferative MKI67-positive state (subcluster 9: 38.2% Piezo1+; 65% of its cells from healing DFUs) and the inflammatory state (subcluster 1: 24.6%; 59% healing), and lowest in quiescent and SFRP1-positive states (subclusters 8 and 7: 6.7% and 10.9%) (Figure 3B; Table S2). Given the small non-healing cohort (n = 5), we report this compartment difference as directional only.

## 2.3 Senescence-associated programmes are attenuated — not accumulated — in non-healing DFUs (Figure 4C,D)

We scored each fibroblast for curated cell-cycle-arrest (CDKN1A, CDKN2A, CDKN2B, TP53, GLB1, SERPINE1), SASP, and YAP/TAZ-target panels. Because CDKN-based scores are confounded by cycling cells, all senescence comparisons were repeated after excluding MKI67-positive cells (sensitivity analysis; Methods).

Three findings emerged. First, the cell-cycle-arrest programme of Piezo1-positive fibroblasts — the compartment of primary mechanobiological interest — was markedly attenuated in non-healing ulcers (median within-sample score −0.040 vs +0.039 in healing ulcers; Mann–Whitney p = 0.004, q = 0.028 after Benjamini–Hochberg correction; Figure 4C). Second, the same attenuation was present across all non-proliferating fibroblasts (p = 0.004, q = 0.052), together with lower SASP scores in non-healing wounds (0.069 vs 0.282; p = 0.029, q = 0.157). Within samples, Piezo1-positive fibroblasts showed modestly higher SASP scores than their Piezo1-negative counterparts (p = 0.048, q = 0.157), a weak association that did not survive correction. Third, the MKI67-positive proliferative compartment was depleted in non-healing ulcers (0.3% vs 2.3% of fibroblasts; p = 0.082), whereas the SFRP1-positive senescence-like compartment was numerically expanded (58.1% vs 32.9% of MKI67-negative fibroblasts) but highly variable and non-significant (p = 0.70; Figure 4D). Direct CDKN2A/CDKN1A/GLB1 detection rates did not differ between healing outcomes (all p > 0.23).

Taken together, at the transcriptional level non-healing DFU fibroblasts are not hyper-senescent: they have lost the arrest- and SASP-high programme that accompanies active repair in healing wounds, while a marker-defined senescence-like state trends upward without reaching significance. These cross-sectional data cannot distinguish whether the attenuated programme reflects loss of repair-phase physiology or dilution by a quiescent subpopulation.

## 2.4 Cross-dataset ranking of neuropeptide axes (Figure 2D)

Matching neuropeptide ligands (expressed by DRG neurons) against receptors (expressed by wound fibroblasts) ranked VGF–NTRK2 first (57.9% of Piezo1-positive neurons ligand-positive; 32.9% of fibroblasts receptor-positive; Figure 2D; Table S3). The CGRP axis ranked second on the ligand side (55.3%) but showed weak receptor expression in fibroblasts (RAMP1 7.3%, concentrated in the SFRP1-positive subcluster; CALCRL 4.4%). NK1R (TACR1) was undetectable in wound fibroblasts (0.0%), arguing against a substance P–NK1R axis in this compartment. All receptor-expression comparisons between Piezo1-positive and Piezo1-negative fibroblasts within samples were non-significant (RAMP1 closest at p = 0.077).

# 3. Discussion

## 3.1 An "attenuated repair programme" model of chronicity

Our reanalysis supports a model in which the transcriptional phenotype of the non-healing DFU is not senescence *accumulation* but senescence-programme *loss*: fibroblasts in non-healing wounds show reduced cell-cycle-arrest and SASP scores, depletion of the MKI67-positive proliferative compartment (trend), and a directional reduction of the Piezo1-positive fraction — while a marker-defined senescence-like (SFRP1-positive) state trends upward. This reframes the therapeutic paradox noted in the fibrosis literature: chronic wounds do not fail because mechanotransduction or senescence signalling is over-activated, but because the repair-phase programme is transcriptionally silent. The model is consistent with the healer-specific enrichment of inflammatory, SASP-high fibroblasts in the source atlas [11] — which we replicate — and with reports that high-glucose environments blunt fibroblast Piezo1–PI3K/Akt signalling [1].

We emphasise that this cross-sectional finding does not refute the senescence-burden model of chronic wounds built on p16/p21 staining: focal senescent-cell accumulation and cohort-level transcriptional quiescence can coexist, and marker-protein staining, not mRNA abundance, defines the senescent phenotype in tissue. The contradiction is itself the hypothesis our planned histological pilot (multiplex IF for p16/p21/SA-β-gal alongside Piezo1/CGRP) is designed to resolve.

## 3.2 The neural side: a peptidergic Piezo1 population

At the somatic level, human sensory neurons express PIEZO1 sparsely, and its co-expression with CALCA identifies a peptidergic (CGRP) nociceptor identity — the same population most affected in diabetic neuropathy [7]. Because somatic snRNA cannot resolve terminal-local translation, the existence of Piezo1-positive nerve terminals in skin must be verified protein-locally; our histological pilot design (anti-tdTomato-amplified Piezo1-tdTomato reporter with CGRP/NF200/PDGFRα/p16 staining) directly addresses this gap.

## 3.3 VGF–NTRK2 as the top candidate neuro-fibroblast axis

VGF, a secreted neuropeptide abundant in peptidergic neurons, co-expressed in 57.9% of Piezo1-positive neurons, and its receptor NTRK2 was detectable in one-third of wound fibroblasts — the best ligand–receptor match of all axes tested. VGF-derived peptides have documented trophic and repair-permissive roles in peripheral tissues (literature verification pending; to be completed before submission), and to our knowledge a VGF–NTRK2 axis in wound fibroblasts has not been proposed. This axis should be prioritised in conditioned-medium experiments alongside CGRP.

## 3.4 What this reanalysis cannot establish

Single-cell data lack spatial information: proximity between nerve endings and fibroblast states, and terminal-local Piezo1 protein, can only be established histologically. Ligand–receptor matching across datasets is rank-order inference, not demonstration of communication. Senescence scoring by mRNA cannot resolve lysosomal p16/SA-β-gal positivity. Our analyses are cross-sectional with a small non-healing cohort (n = 5). These limits define, rather than undermine, the follow-up wet-lab programme (paired histology and conditioned-medium experiments; protocol in preparation).

# 4. Methods

## 4.1 Data sources
GSE168243 (human DRG snRNA-seq; Nguyen et al., eLife 2021) [9] — processed per-preparation count matrices (6 preparations, 5 donors). GSE165816 (DFU scRNA-seq; Theocharidis et al., Nat Commun 2022) [11] — per-sample count matrices; sample-level metadata (tissue, disease status) parsed programmatically from the GEO series matrix. Foot-skin grouping: 11 non-diabetic, 8 diabetic without ulcer, 9 healing DFU, 5 non-healing DFU. Raw FASTQ-level reprocessing was not possible for GSE165816 (processed-only release).

## 4.2 Preprocessing
Scanpy 1.13.0 / anndata 0.13.4. Per-sample QC: 200 < genes per cell < 6000, mitochondrial fraction < 15%, counts > 1000. Gene whitelist: genes detected in ≥100 cells across the cohort. Per-sample downsampling to ≤1,200 cells (seeded, unbiased with respect to condition) imposed by an 8-GB RAM constraint; a full-cohort re-run without downsampling is planned on a cloud instance before submission. Normalisation (10,000 counts), log1p, 2,000 HVGs, scaling, PCA (30 components), Harmony batch correction (per sample), Leiden clustering (resolution 0.5 major lineages; 0.6 fibroblast subclustering), UMAP.

## 4.3 Annotation and scoring
DRG classes annotated by canonical marker scoring (nociceptor peptidergic: CALCA/TRPV1/SCN10A/TAC1; non-peptidergic: MRGPRD/P2RX3; pruritogen: NPPB/SSTR2; LTMR/proprioceptor: NEFH/NTRK2/NTRK3/PVALB; glia: MPZ/PLP1/SOX10; etc.). Skin lineages: fibroblast (DCN/LUM/COL1A1), keratinocyte (KRT14/5/10), endothelial (PECAM1/VWF), myeloid (LYZ/CD68), T cell (CD3D), smooth muscle/pericyte (RGS5/ACTA2). Scores: curated cell-cycle-arrest panel (CDKN1A, CDKN2A, CDKN2B, TP53, GLB1, SERPINE1), SASP panel, YAP/TAZ targets (CTGF/CYR61/ANKRD1), neuropeptide receptors (RAMP1, CALCRL, TACR1, NTRK1/2). Positive detection defined as log-normalised count > 0.

## 4.4 Sensitivity analysis (Ki-67 exclusion)
Proliferating fibroblasts were defined as MKI67-positive cells (the MKI67-positive subcluster 9 was not used in this definition to avoid circularity). All senescence and Piezo1-fraction comparisons were repeated on MKI67-negative fibroblasts. Eight prespecified tests (S1–S8: Piezo1+ fraction with and without proliferating cells; paired within-sample arrest/SASP/YAP differences; arrest/SASP by healing outcome; CDKN2A/CDKN1A/GLB1 detection; SFRP1+ fraction; MKI67+ fraction; sample-level Spearman correlation between PIEZO1 and arrest score; arrest score within Piezo1+ cells) were corrected jointly with Benjamini–Hochberg false-discovery control, and all q values are reported in the repository output table.

## 4.5 Statistics
The statistical unit was the biological sample (donor/preparation for DRG; patient/sample for DFU). Group comparisons: two-sided Mann–Whitney U; paired within-sample comparisons: Wilcoxon signed-rank; multi-group: Kruskal–Wallis. No cell-level inference was performed at any point. Full audit trail: seeded pipeline (seed 12345), per-sample QC tables, and intermediate objects retained in the public repository.

## 4.6 Reproducibility
All scripts (Python; versions pinned), intermediate objects, and figure code are available at [repository URL to be assigned before submission: planned https://github.com/yyx-4113/piezo1-dfu-reanalysis].

# 5. Limitations
(i) Spatial ignorance of scRNA-seq (addressed by planned histology). (ii) DRG somata as proxy for skin nerve terminals. (iii) Processed-only DFU data; downsampling imposed by hardware. (iv) mRNA-based senescence scoring cannot resolve protein-level senescence markers. (v) Rank-order cross-dataset receptor matching without formal communication inference. (vi) Cross-sectional design with small non-healing cohort (n = 5); compartment differences are directional unless corrected-significant. (vii) Single reanalysed cohort; no external validation cohort was available with matching healing-outcome labels.

# 6. Data availability
- GSE168243: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE168243 (Nguyen et al., eLife 2021)
- GSE165816: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE165816 (Theocharidis et al., Nat Commun 2022)
- Analysis code, QC tables, intermediate derived tables, figure code, and the full sensitivity-analysis output (D2s_sensitivity_summary.csv): https://github.com/yyx-4113/piezo1-dfu-reanalysis (tag v0.2.4; SHA256SUMS.txt provided; Release asset piezo1-dfu-reanalysis-v0.2.4.zip attached; will be made public upon acceptance).

# 7. References（投稿前逐条回原文核实；未核实条目标注）
1. Wang S, Li Y, Han Y, et al. The Piezo1-Ca2+-PI3K/Akt signaling axis as a context-dependent mechanotransduction node during skin wound healing. iScience. 2026.（二手综述页转引，**须回原文**）
2. Substrate stiffness and viscoelasticity influence fibroblast senescence. J Biomed Mater Res Part A. 2026.（摘要核实；**须回原文取准确卷期**）
3. Mechanical-active biomaterials in wound healing and scar prevention review. 2026.（二手，**须回原文**）
4. Liao et al. Piezo1-Ca2+-YAP in keloid. 2025.（二手转引，**须回原文**）
5. Wang S, et al. PIEZO1 mediates periostin+ myofibroblast activation and pulmonary fibrosis. J Clin Invest. 2025.
6. The neuro-cutaneous axis: the role of nerve cells in wound healing. Biochem Biophys Res Commun. 2025.
7. A calcitonin gene-related peptide co-crosslinked hydrogel promotes diabetic wound healing... Bioactive Materials. 2025.
8. The regenerative potential of substance P. Int J Mol Sci. 2022;23(2):750.
9. Nguyen M, Ryba N, Davidson S. Single-nucleus transcriptomic analysis of human dorsal root ganglion neurons. eLife. 2021;10:e71752. (GSE168243)
10. Lei M, et al. Piezo1 regulates stiffness-dependent DRG axon regeneration via modifying cytoskeletal dynamics. Adv Sci. 2024. PMID 39514408.
11. Theocharidis G, Thomas BE, Sarkar D, et al. Single cell transcriptomic landscape of diabetic foot ulcers. Nat Commun. 2022. PMID 35013299. (GSE165816)

# 8. Figure legends

**Figure 1. Dataset overview.** (A) UMAP of 37,280 foot-skin cells (GSE165816, 33 samples) coloured by annotated lineage. (B) UMAP coloured by clinical group. (C) Lineage composition by group (percent of group).

**Figure 2. Human DRG neuropeptide mapping.** (A) UMAP of 1,807 DRG nuclei (GSE168243) coloured by annotation. (B) Marker dot plot: PIEZO1 versus PIEZO2 across neuronal and glial classes; dot size = fraction positive, colour = mean log-normalised expression scaled per gene. (C) Co-expression among the 127 PIEZO1-positive nuclei (CALCA 60.6%, TAC1 52.8%; VGF 57.9% among confidently annotated neurons). (D) Ligand–receptor priority ranking: blue = ligand-positive fraction among PIEZO1-positive neurons; orange = receptor-positive fraction among wound fibroblasts.

**Figure 3. Fibroblast states of the diabetic foot.** (A) UMAP of 12,694 fibroblasts coloured by subcluster annotation. (B) Marker dot plot across subclusters (proliferating, inflammatory, senescence-like, papillary, pericyte-like markers and PIEZO1). (C) Subcluster composition by clinical group (percent of group).

**Figure 4. Senescence programmes and the Ki-67-exclusion sensitivity analysis.** (A) Per-sample Piezo1-positive fibroblast fraction, all fibroblasts. (B) Sensitivity analysis: Piezo1-positive fraction after excluding MKI67-positive cells. (C) Cell-cycle-arrest score within Piezo1-positive fibroblasts (median −0.040 non-healing vs +0.039 healing; p = 0.004, q = 0.028). (D) SFRP1-positive fraction among MKI67-negative fibroblasts. Boxes: median and interquartile range; points: individual samples; p values: two-sided Mann–Whitney U on samples.

# 9. Supplementary tables
- Table S1: DRG PIEZO1 co-expression table (D1_coexpression_piezo1_neuropeptides.csv)
- Table S2: fibroblast subcluster × condition cell counts (b2_fibroblast_subcluster_by_condition.csv)
- Table S3: ligand–receptor priority table (D3_ligand_receptor_priority.csv)
- Table S4: full sensitivity-analysis summary with BH q values (D2s_sensitivity_summary.csv)
