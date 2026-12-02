# 云端全量重跑（去掉每样本降采样）

这套脚本把本地 8 GB 内存约束下的 `MAX_PER_SAMPLE = 1200` 去掉，用 GSE165816 全部足部皮肤细胞重跑 B1→B4 流程。**它不改、也不覆盖**已投稿的降采样版产物（`bioinfo/output/`、复现包 tag `v0.2.4`）；所有输出写到本目录下的 `output_full/`。

---

## 1. 目录布局（云端部署时照此摆放）

```
deploy/
├── data/
│   ├── GSE168243/
│   │   └── GSM51345*_prep*.csv.gz          # 6 个文件，共 9.3 MB
│   ├── GSE165816/
│   │   └── GSM5050*_...counts.csv.gz       # 50 个文件（其中 33 个足部皮肤被分析）
│   └── GSE165816_series_matrix.txt.gz
└── cloud_fullrun/
    ├── config.py
    ├── preflight.py
    ├── run_all.sh
    ├── requirements.txt
    ├── README_CLOUD.md
    └── scripts/
        ├── b1_01_load_qc.py
        ├── b1_02_piezo1_quantify.py
        ├── b2_01_load_qc.py
        ├── b2_02_fibroblast_senescence.py
        ├── b2_03_sensitivity.py
        ├── b3_01_ligand_receptor.py
        └── b4_01_figures.py
```

- 33 个足部皮肤样本压缩文件合计约 **232.6 MB**；DRG 数据约 **9.3 MB**。
- 不需要上传已有的 `hDRG_annotated.h5ad`（828 MB）——B1 会在云端从原始 CSV 重新生成。
- 如果你的 `data/` 不在 `cloud_fullrun/` 的上一级，用环境变量指定：

```bash
export PIEZO1_DATA_DIR=/abs/path/to/data
export PIEZO1_OUTPUT_DIR=/abs/path/to/output_full
```

---

## 2. 机器要求

| 项目 | 要求 |
|---|---|
| Python | 3.11–3.13（本机验证 3.13.12） |
| RAM | **≥32 GB 推荐**；Linux 上 <24 GB 时 preflight 会拒绝（Harmony + HVG densify + PCA 会吃内存）；Windows 不自动检测，需自行确认 |
| 磁盘 | ≥20 GB 可用（h5ad + 临时文件） |
| CPU | 8 核以上更稳；瓶颈在 Harmony 迭代和 neighbors/UMAP |
| 网络 | 仅上传约 242 MB 输入；结果 h5ad/图导出视需要下载 |

---

## 3. 一键运行

```bash
cd cloud_fullrun

# 若镜像里已装好依赖，可跳过安装：
# SKIP_PIP_INSTALL=1 bash run_all.sh

bash run_all.sh
```

`run_all.sh` 依次执行：依赖安装 → preflight → b1_01 → b1_02 → b2_01 → b2_02 → b2_03 → b3_01 → b4_01。

单独跑某一步：

```bash
python scripts/b2_01_load_qc.py
```

---

## 4. 预计耗时

基于本机降采样版的实测日志（37,280 细胞，b2_01 14分49秒；b2_02 1分14秒）：

| 阶段 | 全量预计 |
|---|---:|
| b1_01 + b1_02（DRG，不变） | 2–5 分钟 |
| b2_01 读数据/QC（两遍法） | 8–12 分钟 |
| b2_01 Harmony + 聚类 + UMAP | 15–25 分钟 |
| b2_02 成纤维亚聚类 + 打分 | 3–6 分钟 |
| b2_03 敏感性 + b3_01 LR | 2–4 分钟 |
| b4_01 出图 | 1–3 分钟 |
| **纯计算合计** | **约 30–60 分钟** |
| 加上上传/下载 | **墙钟约 45–75 分钟；按 1–1.5 小时预留** |

---

## 5. 输出清单

```
output_full/
├── b1/  hDRG_qc_clustered.h5ad, hDRG_annotated.h5ad, D1_*.csv, UMAP/dotplot
├── b2/  DFU_foot_integrated.h5ad, DFU_fibroblasts_annotated.h5ad,
│        b2_qc_per_cell.csv, b2_qc_per_sample.csv, b2_gene_whitelist.csv,
│        D2_*.csv, D2s_*.csv, D3_receptor_expr_per_sample.csv, UMAP
├── b3/  D3_ligand_receptor_priority.csv, D3_receptor_by_subcluster_piezo1.csv,
│        D3_receptor_paired_per_sample.csv
└── figures/  Fig1–Fig4 (.png 300 dpi + .pdf)
```

**关键对比文件**：`output_full/b2/D2s_sensitivity_summary.csv` 与降采样版 `bioinfo/output/b2/D2s_sensitivity_summary.csv`。全量版出来后，先比较 S1–S8 的 p/q 和方向是否一致，再决定是否更新稿件。

---

## 6. 与降采样版的差异（写 Methods/Response 时必须说明）

1. **细胞数**：本地版每样本随机抽 ≤1,200 个细胞，共 37,280；全量版保留所有 QC 通过的细胞（原始 94,292，预计 QC 后约 77,000–85,000）。
2. **统计单位不变**：仍然是样本（gsm/patient），没有细胞级推断。
3. **随机种子不变**：12345；两遍法基因白名单、PCA/Harmony/Leiden 参数不变（`config.py` 集中管理）。
4. **结果仍为 hypothesis-generating**：cross-dataset LR 只是排序；无空间/蛋白证据；non-healing 仍只有 n=5。
5. **潜在变化**：亚簇比例、Piezo1⁺ 比例、S8 q 值可能因样本权重改变而移动。**在核对之前不要替换 v0.4 稿中的任何数字**。

---

## 7. 故障排查

- `PREFLIGHT FAILED: Missing count file for GSM...`：确认 33 个足部样本的 CSV.gz 都在 `data/GSE165816/`，文件名保持 `GSMxxxxxxx_...counts.csv.gz`。
- `MemoryError` / 进程被 OOM killer 杀死：换 ≥32 GB 实例。**不要**私下把 `MAX_PER_SAMPLE` 改回去还当成全量结果；若必须降采样，改后在输出目录名和 Methods 中如实标注。
- `KeyError: 'title'`：本脚本按 GSM 前缀解析文件，不依赖 `!Sample_title`，正常情况下不会出现；若出现说明 series matrix 格式异常，检查 preflight 输出。
- 行尾/校验和：所有 `to_csv` 均带 `lineterminator="\n"`；若在 Windows 重跑，CI SHA256 不会因 CRLF 漂移。

---

## 8. 一句话

上传约 242 MB、开一台 ≥32 GB 内存的云主机、`bash run_all.sh`，约 1 小时后拿到不降采样的 B1–B4 全套结果与 Fig1–Fig4；先对比 S1–S8，再决定要不要动稿。
