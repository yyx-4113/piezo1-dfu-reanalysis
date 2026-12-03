# G1 决策报告：打分语义审计（基因集替换稳健性）

> 状态：已完成（2026-12-03）
> 输入：`bioinfo/output/b2/DFU_fibroblasts_annotated.h5ad`（主分析=降采样版，27,065 成纤维细胞）
> 脚本：`bioinfo/scripts/g1_01_gene_set_robustness.py`、`g1_00_export_genesets.R`
> 权威表断言：q 一律取自 `bioinfo/output/b2/D2s_sensitivity_summary.csv`（S3 行 U=2, p=0.003996, q=0.028），脚本内断言通过。
> 性质：**假设审计（hypothesis audit）**，非新发现声明。

---

## 0. 复现门（V0）— PASS

- 从 `DFU_fibroblasts_annotated.h5ad` 的 X 用 `score_genes(ctrl_size=50, random_state=0)` 重算原 6 基因 arrest 分：**maxabsdiff = 0**（与存档 `s_cell_cycle_arrest` 逐位一致），ρ=1.0。
- 9H vs 5NH 精确双侧 MWU：U=2, p=0.003996，与存档 S3 完全一致。审计基线成立。

## 1. 三套独立衰老基因集（V1–V3）— 方向一致，均不显著

| 变体 | 来源 | 数据内基因数 | p（9v5 精确） | rb | q（变体族 BH） |
|---|---|---|---|---|---|
| **orig6**（存档） | b2_02 SENESCENCE_PANEL | 6 | **0.0040** | **+0.911** | **0.016** |
| SenMayo 125 | MSigDB v2023.2（Saul 2022, PMID 35974106） | 92/125 | 0.518 | +0.244 | 0.691 |
| GOBP_CELLULAR_SENESCENCE | msigdbr 7.5.1（GO:0090398） | 67/91 | 0.240 | +0.422 | 0.480 |
| REACTOME_CELLULAR_SENESCENCE | msigdbr 7.5.1 | 120/196 | 0.699 | +0.156 | 0.699 |

- **方向 3/3 同向**（healer 偏高），但 **0/3 显著**，量级远小于 orig6（rb 0.16–0.42 vs 0.91）。
- 判读：广义衰老/SASP 程序**不**解释愈合结局差异；效应集中在 orig6 这个特定小签名。

## 2. Leave-one-out（V4–V9）— 信号由 SERPINE1 单基因承载

| 变体 | p | rb |
|---|---|---|
| 完整 6 基因 | 0.0040 | +0.911 |
| 去 CDKN1A | 0.000999（完全分离） | +1.000 |
| 去 CDKN2A | 0.0040 | +0.911 |
| 去 CDKN2B / GLB1 | 0.0070 | +0.867 |
| 去 TP53 | 0.019 | +0.778 |
| **去 SERPINE1** | **0.364** | **+0.333**（塌缩） |

**单基因检验**（`g1_single_gene_supplement.csv`）：

| 基因 | 单基因 p | healer 均值 | nonhealer 均值 |
|---|---|---|---|
| **SERPINE1** | **0.0070** | 0.354 | 0.126 |
| CDKN1A | 0.898 | 0.325 | 0.274 |
| CDKN2A | 0.797 | 0.027 | 0.022 |
| CDKN2B | 0.797 | 0.038 | 0.036 |
| TP53 | 0.438 | 0.148 | 0.117 |
| GLB1 | 0.699 | 0.174 | 0.159 |

- 6 基因中 **只有 SERPINE1 单基因显著**；其余 5 个（含 p16/p21）完全不分离。
- CDKN1A 单独还**稀释**信号（去掉后完全分离 p=0.001）。

## 3. 随机零分布（N1）— orig6 不是随机 6 基因的典型结果

- 200 个 size-matched 随机签名（检出率 ≥1% 池、排除原 6 基因、seed 12345）：
  - null rb 95% 分位 = 0.689 < orig6 的 0.911；
  - 双侧经验 p = **0.020**，同侧 p = 0.015。
- 判读：orig6 的分离程度超出随机 6 基因签名的 97.5% 分位——6 基因结果本身不是统计噪声，但其内容**决定**了结果。

## 4. 判定门结果

| 门 | 预设 | 结果 | 判定 |
|---|---|---|---|
| GO1 方向 | ≥2/3 独立集同向 | 3/3 同向（healer 高） | PASS |
| GO2 显著性 | ≥2/3 独立集 p<0.05 | 0/3 | **FAIL** |
| GO3 非零效应 | 随机零分布经验 p<0.05 | 0.020 | PASS（但见 LOO） |
| LOO 稳健性 | 任一基因去除不塌缩 | **去 SERPINE1 即塌缩** | **FAIL** |

## 5. 结论

1. **稿件中"arrest 程序在非愈合 DFU 降低"（q=0.028）的语义需要收窄**：该信号实质是 **SERPINE1（PAI-1）驱动的签名**，不是 CDKN1A/CDKN2A 为主的细胞周期停滞程序，也不是广义衰老程序（SenMayo/GO/Reactome 均不分离）。SERPINE1 是衰老相关/SASP/ECM 基因，称它 "arrest programme" 有过度解读风险。
2. **对湿实验设计的直接影响**：
   - 若 Pilot 1 的主终点是 p16/p21 蛋白共定位来"验证"该发现——**转录组层面并不支持 p16/p21 存在组间差异**（单基因 p≈0.8），该终点与现有证据不匹配；
   - 与证据匹配的蛋白级终点是 **PAI-1/SERPINE1**（IHC 可行、商品化抗体成熟），以及 SASP 分泌组；
   - 任何以 6 基因分数为依据的湿实验解读，都应写明"SERPINE1 主导"。
3. **对稿件的建议（供作者决策，未擅自改动）**：
   - Discussion 4.1/3.3 措辞可补一句敏感性声明：分数由 SERPINE1 主导（LOO），独立衰老签名不分离（本审计）；
   - 或者保留现措辞、但在 Methods 2.3 声明分数构成（已有）+ 把 G1 报告入复现包作为 supplementary audit。
4. **未做的延伸（避免未预注册的多重检验）**：SERPINE1 在三个 bulk 队列中的组间检验属于**事后**（post-hoc）验证——若要做，须明标 exploratory，不作确认性证据。此项并入 G2 报告时按此口径处理。

## 6. Provenance

- SenMayo：MSigDB `SAUL_SEN_MAYO` v2023.2（125 基因，含 CCL3L1）与 v2025.1（124，缺 CCL3L1，MSigDB 符号整理）双版本 sha256 已留档（`gene_sets/`）；官方 125 基因数与 Saul D. et al., *Nat Commun* 2022（PMID 35974106, DOI 10.1038/s41467-022-32552-1）一致，采用 v2023.2。
- GO/Reactome：msigdbr 7.5.1 离线数据（MSigDB 官方）。
- 全部产物 LF 行尾；`g1_provenance.json` 含 V0 复现、断言、null 参数。
