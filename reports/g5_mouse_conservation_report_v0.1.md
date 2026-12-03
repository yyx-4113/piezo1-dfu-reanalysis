# G5 决策报告：跨物种保守性（GSE326622 小鼠创面 scRNA）

> 状态：已完成（2026-12-03）
> 数据：**GSE326622**（Berryman KS et al., *J Invest Dermatol* 2026 Oct;146(10):2872-2885；PMID 41997300；Gurtner 组，亚利桑那大学）。C57BL/6 小鼠全层切除创面 scRNA-seq，3 组 × POD0/2/7/30：N-DB（WT 非糖尿病）/ P-DB（高脂饮食糖尿病）/ G-DB（leptin 受体缺陷糖尿病），12 样本，Cell Ranger 7.0，mm10（32,295 基因）。
> 下载：`GSE326622_RAW.tar` 1,132,769,280 字节（与 GEO 标称一致；c0 串行 ~80 KB/s 不可行，新增 `g5_00_parallel_fetch.py` 8 段并行 Range 下载，2417 s 完成）。
> **数据集更正**：原计划用 GSE280992（c3 计划表标 "mouse"）——实测其为**大鼠 bulk RNA-seq**（PRP 大鼠模型，9 样本，HiSeq 2500，补充文件仅 3.8 MB abundance xlsx + 13 KB counts），不具 scRNA 单细胞分辨率。本分析改用上述数据集；c3 计划文档（存档）中的物种标注错误在此更正，不回改存档。
> 性质：**保守性描述 + 样本内配对检验**——该数据集无愈合结局标签，不支持任何"愈合 vs 非愈合"推断。

---

## 0. 闸门

- **物种闸门 PASS**：12/12 样本 `Cdkn2a` 存在、`CDKN2A` 不存在、`mt-` 前缀存在（mm10 符号系统）。
- QC：200<n_genes<6000、mito<15%（与 b2/c3 一致）；成纤维细胞（marker max-score 判定）12 样本共 ~57,000 个（POD2/7 高细胞量样本过万）。

## 1. 核心结果：Piezo1–Serpine1 耦合跨物种保守，且严格同向

### 1.1 样本内配对（非增殖成纤维，Piezo1⁺ vs Piezo1⁻ 的 Serpine1 均值）

| 判据 | 结果 |
|---|---|
| 方向一致样本数 | **12/12 全部为 Piezo1⁺ 更高** |
| Wilcoxon signed-rank | stat=0, **p=0.0005**（12 样本理论最小值） |
| 极差示例 | GDB_POD0：0.851 vs 0.403；NDB_POD30：0.246 vs 0.171 |

### 1.2 逐细胞 Spearman（非增殖成纤维，12 样本）

| 基因对 | 正向样本数 | 中位 r |
|---|---|---|
| Piezo1 × **Serpine1** | **12/12** | **+0.142** |
| Piezo1 × Cdkn1a | 12/12 | +0.096 |
| Piezo1 × Cdkn2a | 10/12 | +0.028 |

### 1.3 人类对照（发现队列，同口径：非增殖成纤维，n=12,450，33 样本池化）

| 基因对 | Spearman r | p |
|---|---|---|
| PIEZO1 × **SERPINE1** | **+0.149** | 1.9e-62 |
| PIEZO1 × CDKN2A | +0.046 | 3.3e-07 |
| PIEZO1 × CDKN1A | +0.032 | 4.2e-04 |

**结论**：Piezo1⁺ 状态与 Serpine1 表达的正耦合在**小鼠（3 个糖尿病模型 × 4 个愈合时相）与人类 DFU 中方向完全一致、量级相当**（中位 r +0.142 vs 池化 +0.149）。Cdkn2a 耦合在两物种都很弱——与 G1 的发现（p16/p21 不承载信号）互为独立证据：**Piezo1–Serpine1 轴是跨物种保守的，Piezo1–Cdkn2a 轴不成立**。

## 2. 描述性观察（不作检验，无结局标签）

- Piezo1⁺ 成纤维比例呈时相性：POD2/7（增殖期）低（0.10–0.27），POD30（重塑期）高（0.35–0.55），三种模型一致。
- G-DB（基因型糖尿病）整体 Piezo1⁺ 比例偏高（POD30 达 0.49），P-DB/NDB 的 POD7 均低（0.14）——提示 Piezo1⁺ 状态与"创面成熟度/重塑"的关系比与"糖尿病"的关系更直接，但此为无结局标签下的描述，**不得写入任何因果或结局性表述**。
- 该文献本身的结论（FAK/MAPK 力学转导通路在两种糖尿病模型的成纤维中耗竭）与本项目"力学感知异常轴"假说同向，可作为立项背景引用（PMID 41997300）。

## 3. 对湿实验设计的意义汇总

| 项目 | 结论 |
|---|---|
| 动物轨 IHC 面板 | 可以沿用人类证据链：**Piezo1 + PAI-1/Serpine1 共染**（跨物种保守），而非 p16/p21 |
| 种属转换风险 | 小鼠（GSE326622, mm10）→ 大鼠模型（db/db 亦为大鼠常用）时 Serpine1/Pai-1 抗体需种属验证，案头核实待办 |
| 时相设计 | POD2/7 与 POD30 的 Piezo1⁺ 比例差异提示取样时相会影响共定位检出率——动物实验应覆盖增殖期与重塑期两个窗口 |
| 不支持的说法 | 不得声称"小鼠中验证了衰老累积"——本数据集无愈合结局，且 Cdkn2a 耦合弱 |

## 4. Provenance

- tar 结构为平铺 `GSM*_LABEL_{barcodes,features,matrix}.gz`（36 文件），按 GSM 前缀归目录后逐样本读取；features col1=gene symbol（实测确认 Piezo1/Cdkn2a/Serpine1 在面板）。
- 产物 `bioinfo/output/g5/`：species gate、QC、per-sample fibroblast 表、逐样本 Spearman、配对表、人类池化/逐样本对照、summary.txt、run.log（全 LF）。
- `g5_human_pooled_spearman.csv` 首版含占位字符串，已修正并同步脚本（数值不变）。
