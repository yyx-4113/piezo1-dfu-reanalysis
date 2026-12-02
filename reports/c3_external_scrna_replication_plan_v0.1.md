# C3 方案：独立单细胞队列外部复核（GSE231643）

版本 v0.3 · 2026-12-03 · 状态：**主分析已执行（UNCERTAIN，点估计近零）**
关联：稿件 3.3（唯一统计主张）、4.4（局限）、回复审稿人时的 external validation

> v0.2 变更（相对 v0.1）：
> 1. G0 闸门已实测执行，结果写入第四节；物种红旗（元数据 mm10）已排除。
> 2. 修正族群描述：H5 登记为 White-Hispanic，其余 7 例为 African American，v0.1 的"非裔美国人队列"表述不准确。
> 3. 取消每样本 1,200 细胞降采样（理由见 4.3）。
> 4. 闸门确认数据可及，检验力下限由"估计"变为"实测 5 vs 3，最小可达 p = 0.0357"。

---

## 一、要复核的到底是什么

**唯一主张**：非愈合 DFU 的**非增殖成纤维细胞**，其 cell-cycle-arrest 程序得分低于愈合 DFU
（发现队列：GSE165816，9 例愈合 vs 5 例非愈合，per-sample median，Mann–Whitney p = 0.0040，
q = 0.028，rank-biserial = −0.91）。注意主检验是**区室级**（S3），不是 Piezo1+ 亚群（S8）——
二者秩等价（ρ = 0.87），亚群特异性已在 v0.5.1 撤回，复核不得再把 S8 当主终点。

**不算复核的四件事**（避免把别的研究偷换成本研究的验证）：
1. 同一数据集的重新聚类 / 换随机种子 / 换降采样；
2. GSE165816 的 leave-one-out 或 split-half（属内部稳健性，不是独立队列）；
3. bulk 队列（已做完，三个队列全阴性，见 3.5）；
4. 把 GSE245703 / GSE223964（DFU vs 非糖尿病足溃疡）当作愈合结局复核——它们**没有愈合结局**。

---

## 二、候选队列核查结果（2026-12-03 实测，非记忆）

GEO 检索式 `(DFU OR "diabetic foot" OR "diabetic ulcer") AND ("single cell" OR scRNA)` 命中 9 条，
逐条核对后：

| 数据集 | 物种 | n | 分组 | 能否复核 | 结论 |
|---|---|---|---|---|---|
| **GSE231643** | human | 8 | **H1–H5（5 愈合）/ NH1、NH2、NH4（3 非愈合）** | **能**：有愈合结局、独立机构（Emory）、独立来源（7/8 African American，H5 为 White-Hispanic） | **唯一候选** |
| GSE165816 | human | 33 | 11/8/9/5 | 否 | 发现队列本身 |
| GSE245703 | human | 12 | 慢性 DFU vs 慢性非糖尿病足溃疡 | 否 | 无愈合结局标签 |
| GSE223964 | human | 8 | 同上 | 否 | 无愈合结局标签 |
| GSE248247 | human | 2 | DFU | 否 | n=2 |
| GSE265972 | human | 9 | 静脉性溃疡 4 vs 健康皮肤 5 | 否（可比性差） | 对照是完整皮肤，不是"愈合" |
| GSE280992 | mouse | 9 | PRP 治疗 | 否 | 物种不符 |

GSE231643 出处：Choi D, Bakhtiari M, Pilcher W, et al. *J Invest Dermatol* 2025;145:678–690.
doi:10.1016/j.jid.2024.07.017。10x 3′v3.1，去焦痂清创组织，`GSE231643_RAW.tar` = 371,927,040 B（372 MB），
另有 series matrix（3.1 KB，含 tissue/race 字段）。样本分组只能从**样本标题**（H/NH 前缀）读取，
series matrix 的 characteristics 未单列愈合状态——这一点必须在 Methods 里写明来源。

**结论：全人类公共数据里，可用的独立单细胞复核队列只有这一个，且是 5 vs 3。**

---

## 三、检验力现实（先算清再动手）

| 设计 | 精确双侧 MWU 最小 p | 达到 p<0.05 的条件 |
|---|---|---|
| 5 vs 3（本队列） | **0.036** | **完全分离**（8/8 无错位） |
| 9 vs 5（发现队列） | 0.0010 | 允许 1 例错位（实际 13/14，p=0.0040） |

推论（必须写进方案与稿件）：
- 在 5 vs 3 下，**只有完美分离才能过 0.05**。真实效应哪怕 rb = 0.9，完全分离的概率也只有约六到七成。
- 因此**阴性结果不构成反证**：它只说明"3 例非愈合不足以判别"。这一点若不预先声明，事后会被读成"第二次未复现"。
- 反过来，**若出现完全分离**，那是有意义的外部支持（独立机构、独立血统、独立平台），价值高于任何内部重抽样。

---

## 三·五、G0 闸门实测结果（2026-12-03 00:55，已执行）

脚本：`bioinfo/scripts/c3_00_gate.py` → `output/c3/c3_gate_report.txt`、`c3_gate_species_check.csv`、
`c3_gate_per_sample.csv`、`c3_gate_qc_per_sample.csv`、`c3_run.log`。**闸门内不含任何分组比较、不输出 p 值。**

### 3.5.1 物种红旗：解除，矩阵是人类

`data_processing` 字段写 `Assembly: mm10`，但矩阵实证 8/8 为人类，四重判据同向：

| 判据 | 结果（8 样本完全一致） | 含义 |
|---|---|---|
| Ensembl ID 前缀 | ENSG = 36,601；ENSMUSG = 0 | 只有人类注释是 ENSG |
| 基因数 | 36,601 | 等于 Cell Ranger GRCh38 人类参考基因数（小鼠 mm10 为 32,285） |
| 线粒体命名 | `MT-` = 13 个；`mt-` = 0 | 人类为大写前缀 |
| 面板/管家基因 | CDKN1A 有、Cdkn1a 无；PIEZO1 有、Piezo1 无；ACTB 有 | 大小写是人类符号 |
| 平台登记 | GPL18573，`Series_platform_organism = Homo sapiens` | GEO 侧独立佐证 |

**结论：mm10 是提交者的元数据笔误，非矩阵物种。** 该错误需在稿件中如实提及（审稿人若自行下载会看到同一矛盾），
并给出上述四项实测证据；这反而是"我们检查过"的加分项。

### 3.5.2 数据可及性：全部通过

| 指标 | 结果 |
|---|---|
| tar 完整性 | 371,927,040 B，8 路分块下载拼接；24/24 文件 `gzip -t` 通过 |
| 原始细胞 | 35,655（1,715–6,996/样本） |
| QC 后细胞 | 23,979（67.2% 通过；阈值与 b2_01 相同） |
| 成纤维细胞 | 8,678（8 样本） |
| 每样本 MKI67− 成纤维细胞 | **318–2,620，8/8 均 ≥ 50**（闸门阈值） |
| 面板基因检出 | **8/8 样本 6/6 基因均有检出**（CDKN2A 最弱，NH1 为 1.8%；SERPINE1 最强，最高 85.5%） |
| 有效设计 | **5 愈合 vs 3 非愈合，最小可达双侧精确 p = 0.0357** |

逐样本：H1 576、H2 1811、H3 1184、H4 2620、H5 521（MKI67− 成纤维细胞）；
NH1 628、NH2 318、NH4 627。

**GATE VERDICT: PASS** → 可进入主分析。

### 3.5.3 闸门阶段做出的两项修正

1. **取消每样本 1,200 细胞降采样。** 发现队列的上限源于 8 GB RAM + dense CSV 的内存约束，
   不是设计选择；本队列每样本仅 1.7–7.0k 细胞，内存无压力。照抄上限会把 H1 的 MKI67− 成纤维细胞
   从 576 压到 149、H2 从 1811 压到 443（已在 `c3_gate_per_sample.csv` 的 `mki67_neg_fib_at_1200cap`
   列留档），对 5 vs 3 的小样本是纯粹的功效损失。正式分析用全部 QC 通过细胞。
2. **样本族裔描述修正**：H5 为 White-Hispanic，其余 7 例 African American。此前"非裔美国人队列"的说法
   不准确，已改。

### 3.5.4 一个需要在讨论中交代的可比性差异

本队列 MKI67+ 成纤维细胞比例为 2.3–10.2%，明显高于发现队列（healer 2.3%、nonhealer 0.3%）。
两者取材不同（新鲜/冻存活细胞解离 vs 皮肤活检），增殖比例不可直接比较；但主终点是
**MKI67− 细胞内的 arrest 得分**，已排除增殖细胞，故该差异不直接污染主检验。仍应在 4.4 写明。

---

## 四、预注册分析计划（G0 已通过，本节为执行口径）

### 4.1 数据
```bash
mkdir -p bioinfo/data/GSE231643 && cd bioinfo/data/GSE231643
python ../c0_fetch_range.py "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE231nnn/GSE231643/suppl/GSE231643_RAW.tar" GSE231643_RAW.tar
tar -xf GSE231643_RAW.tar && for f in *.gz; do gzip -t "$f" || echo "BAD $f"; done
```
下载后**第一步不是分析，而是两条完整性断言**：
1. `features.tsv` 基因为人类符号（`CDKN1A`、`PIEZO1` 存在；`Cdkn1a` 不存在）——该 series 的
   data_processing 字段误写 "mm10"，需实测证伪，若真是小鼠矩阵则整项作废；
2. 每样本 `barcodes` 数 ≥ 300，否则该样本不进入分析（事先规定，不看分组）。

### 4.2 与发现队列完全一致的参数（这是可比性的全部）
| 环节 | 设定 | 来源 |
|---|---|---|
| 细胞 QC | `200 < n_genes_by_counts < 6000`，`pct_counts_mt < 15` | `b2_01_load_qc.py` L37–39 |
| 成纤维细胞定义 | 与 `b2_02` **同一套 8 类谱系 marker**（Fibroblast: DCN/LUM/COL1A1/COL1A2/PDGFRA；Keratinocyte、Endothelial、Melanocyte、Myeloid、T_cell、Smooth_muscle_Pericyte、Neuronal），各类 `score_genes` 后取 argmax，max score < 0.5 记为 Unclear | `b2_02_fibroblast_senescence.py` L33–42（**不使用**作者注释，避免 label transfer 偏倚） |
| 增殖排除 | `MKI67 > 0` 的细胞剔除 | 与 S3 一致 |
| arrest 面板 | CDKN1A, CDKN2A, CDKN2B, TP53, GLB1, SERPINE1 | `b2_02` SENESCENCE_PANEL |
| SASP 面板 | IL6, CXCL8, CCL2, CXCL1, CXCL2, MMP1, MMP3, MMP10, MMP14, TIMP1, TIMP2, IGFBP3, IL1B, TNFRSF1B | 同上 |
| 归一化与打分 | 合并后 `normalize_total(1e4)` + `log1p`（与 b2_01 一致），再 `sc.tl.score_genes`（默认 `ctrl_size=50`），最后按样本取中位数 | 同上 |

> 关键：**逐样本打分取中位数**，不先做 Harmony 整合再打分。整合会按批次重排表达，等于把
> 我们要检验的组间差异先抹掉一部分；发现队列的 S3 也是逐样本分数。

### 4.3 主检验（单一，不校正）
- 单位：样本（8 个）。
- 统计量：per-sample median `s_cell_cycle_arrest`（MKI67− 成纤维细胞）。
- 检验：双侧精确 Mann–Whitney（5 vs 3），报告全部 8 个点 + rank-biserial + 精确 p。
- 不设多重校正（只有一个主终点）；SASP、PIEZO1+ 比例、PIEZO1 表达均为**次要/描述性**，明确标注未校正。

### 4.4 判定规则（三档，先定后算）
| 结果 | 判定 | 稿件动作 |
|---|---|---|
| 方向一致（rb < 0）且 **完全分离**（p = 0.036） | **外部支持** | 3.3 增一句 + 新增补充表；摘要加 "replicated in an independent 8-sample cohort" |
| 方向一致但未分离（rb < 0，p > 0.05） | **不确定**（检验力不足） | 写进 4.4 局限：单队列发现，独立队列 5v3 无法判别；不写"复现"也不写"未复现" |
| 方向相反（rb > 0） | **反证** | 必须下调主张：arrest 衰减降为探索性观察，标题需要再改一次 |

### 4.5 可行性闸门（**已执行，2026-12-03 00:55，PASS**）

结果见第三·五节与 `output/c3/c3_gate_report.txt`。判定规则（事先设定）：
每样本 MKI67− 成纤维细胞 ≥ 50 且面板基因检出 ≥ 4/6，否则终止、不做结局比较。
实测 8/8 通过（最小 318 个 MKI67− 成纤维细胞，面板 6/6）。
先看"能不能算"再看"分不分得开"，
是为了避免"看了结果再决定做不做"的选择性偏倚。

---

## 五、产物与工作量

| 项 | 内容 |
|---|---|
| 闸门脚本（已完成） | `bioinfo/scripts/c3_00_gate.py` → `output/c3/c3_gate_report.txt`、`c3_gate_species_check.csv`、`c3_gate_per_sample.csv`、`c3_gate_qc_per_sample.csv`、`c3_gate_lineage_by_sample.csv`、`c3_run.log` |
| 主分析脚本（待写） | `bioinfo/scripts/c3_01_replication.py`（复用闸门的读入与 lineage 逻辑，加 per-sample median 与精确 MWU） |
| 主分析表（待产） | `output/c3/c3_sample_scores.csv`、`c3_primary_test.csv`、`c3_secondary_descriptive.csv`、`c3_summary.txt` |
| 图 | 可选 `FigS1_external_replication.png`（8 点散点 + 组间线），不入正文图集 |
| 下载（已完成） | 371,927,040 B；8 路分块，9 min 57 s；24/24 `gzip -t` 通过 |
| 计算（闸门） | 43 s |
| 风险 | ①元数据 mm10（**已排除**）②清创组织 + 7/8 非裔来源，与发现队列取材不同，方向一致更能说明稳健性，相反则难以归因 |

---

## 六、如果判定为"不确定"或不执行

不要把"未复现"写成结论，也不要用措辞掩盖。两条替代路径：

1. **蛋白级独立验证**（原计划，最有价值）：同一患者愈合过程中 Piezo1/p16/p21 多重 IF，
   配对设计直接回答"程序是否随愈合动态变化"，不受 mRNA 队列稀缺限制。周期以月计。
2. **维持现稿定位**：单队列发现 + 三 bulk 阴性 + 明确局限，投 soundness 类期刊（PeerJ）。
   这是当前证据量能支撑的最强版本，不需要再加数据即可投。

---

## 七、执行前的判断（保留备查）

**G0 已通过**：矩阵是人类（四重判据 8/8）、数据完整、8/8 样本 MKI67− 成纤维细胞 318–2,620 个（远超 50 阈值）、
面板 6/6 全部检出，有效设计确认为 **5 vs 3，最小可达双侧精确 p = 0.0357**。

技术上完全可做，成本约半天（下载已完成，闸门 43 s）；**科学上的期望值仍是中等偏低**——
唯一可用队列只有 5 vs 3，最大功效是"完全分离"，而阴性不可解释。建议执行主分析，但把目标定为
"方向 + 效应量的一致性检验"，并严格按 4.4 的三档判定写稿，而不是等结果出来再措辞。

---

## 八、主分析结果（2026-12-03 01:10 执行）

脚本 `bioinfo/scripts/c3_01_replication.py`；产物 `output/c3/c3_summary.txt`、`c3_sample_scores.csv`、
`c3_primary_and_secondary.csv`、`c3_sensitivity.csv`、`c3_sample_scores_1200cap.csv`、
`FigS1_external_replication.png/pdf`、`c3_01_run.log`。组装阶段设硬校验：QC 后细胞数与成纤维细胞数
必须与 G0 落盘值逐一相等（23,979 / 8,678），通过后才允许进入统计。

### 8.1 主终点：点估计近零

样本级统计量 = mean(`s_cell_cycle_arrest`)，限于 MKI67− 成纤维细胞（n = 8,285）；
5 愈合 vs 3 非愈合，双侧精确 Mann–Whitney。

| 量 | 值 |
|---|---|
| healer mean（n=5） | **−0.0390** |
| nonhealer mean（n=3） | **−0.0416** |
| U（healer / nonhealer，max 15） | **8 / 7** |
| 精确 p | **1.0000** |
| rank-biserial | **+0.067**（95% bootstrap CI −1.000 至 +1.000） |
| 发现队列同一检验 | rb = **+0.911**（U_nonhealer = 2/45） |

八点（mean）：H1 −0.0943、H2 +0.0468、H3 −0.0058、H4 −0.0665、H5 −0.0751；
NH1 +0.0278、NH2 −0.0118、NH4 −0.1407。

**判读**：秩和 8:7 意味着两组在秩上几乎可互换。方向仅符号一致（rb > 0），量级与发现队列相差 0.84；
更关键的是换成 median 聚合后**符号翻转**（healer −0.0665 vs nonhealer −0.0118）。
因此这不是"弱信号"，而是**在这个队列里看不到信号**。

### 8.2 三档判定的执行结果

按预注册规则（rb > 0 且 p ≥ 0.05 → UNCERTAIN）：**UNCERTAIN**。
但必须连同量级一起陈述，否则"UNCERTAIN"会被误读为"可能一致"。允许的措辞与禁止的措辞已写入
`c3_summary.txt`；简言之不得写 replicated / consistent with / a trend towards。

### 8.3 次要指标（未校正，仅描述）

| 指标 | healer | nonhealer | p | rb | 与发现队列方向 |
|---|---|---|---|---|---|
| SASP score | 0.516 | 0.281 | 0.143 | +0.733 | **一致**（healer 更高） |
| PIEZO1+ 比例 | 42.6% | 34.7% | 0.393 | +0.467 | **一致** |
| PIEZO1 平均表达 | 0.316 | 0.251 | 0.393 | +0.467 | 一致 |
| MKI67+ 比例 | 4.65% | 5.98% | 0.571 | −0.333 | **相反** |

值得注意的是 SASP 与 PIEZO1+ 比例方向一致，而主终点（arrest）不一致。一个可解释的假设是：
清创 + 活细胞解离会诱导应激反应，压制或改写细胞周期相关转录本；SASP 与 PIEZO1 相对稳健。
但这只是假说，n = 3 且未校正，不能作为证据使用。

### 8.4 敏感性（post hoc）

| 分析 | p | rb |
|---|---|---|
| S-a median 聚合 | 1.0000 | +0.067 |
| S-b 照抄 1,200/样本上限 | 1.0000 | +0.067 |
| S-c 排除 H5（White-Hispanic，4 vs 3） | 0.8571 | +0.167 |

三项都不改变结论；S-c 在 4 vs 3 下最小可达 p = 0.114，本身不可能显著。

### 8.5 顺带查出的稿件表述问题（须在下一版修订）

`b2_03_sensitivity.py` L106 的样本级统计量是 **mean**（`groupby(...).mean()`），
`D2s_sensitivity_summary.csv` 的 `median_*` 列只是描述性展示。但稿件摘要与 3.3 写作
"median within-sample score −0.040 vs +0.039（Mann–Whitney p = 0.004）"，
读起来像是用 median 做的检验，实际检验基于 mean。
**这不是数据错误，是表述不准确**，修订时应改为
"per-sample mean scores (medians shown for description)"，并在 Methods 2.4 指明聚合方式。

---

## 九、结论更新

1. 外部复核**未获支持**，且点估计近零（rb +0.07 vs 发现队列 +0.91）；该队列只有 3 例非愈合，
   设计上只能检出完全分离，故形式上"不可判别"，实质上"无信号"。
2. 稿件不得声称复现。诚实写法：单队列发现 + 三个 bulk 队列阴性 + 一个独立单细胞队列未支持，
   把 arrest 差异定位为"单队列、未经独立验证的观察"。
3. 这一结果**强化**而非削弱湿实验的必要性：mRNA 层面的唯一统计主张已连续在两个方向
   （bulk、独立单细胞）得不到支持，蛋白/原位层面的动态测量才是决定性的。
4. 若把本节写入稿件（建议写入 4.4 并附表 S7），是主动披露而非被审稿人问出，属加分项；
   若不写入，则必须删除任何暗示"独立验证"的措辞。
