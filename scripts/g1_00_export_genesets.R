# ============================================================
# g1_00_export_genesets.R — G1 打分语义审计：基因集导出
# 从 msigdbr（MSigDB 官方 R 数据包）导出候选衰老基因集，
# 供 g1_01_gene_set_robustness.py 使用。
# 来源纪律：基因列表一律来自 msigdbr 打包的 MSigDB 官方版本，
# 不手抄文献附录；provenance（包版本、集名、基因数）落盘 JSON。
# 运行：Rscript g1_00_export_genesets.R
# ============================================================

suppressPackageStartupMessages(library(msigdbr))
suppressPackageStartupMessages(library(jsonlite))

PROJ <- Sys.getenv("PIEZO1_DFU_PROJ", unset = file.path(dirname(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), "bioinfo"))
if (!dir.exists(PROJ)) PROJ <- normalizePath(file.path(dirname(script_path <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), ".."), mustWork = FALSE)
# 稳健回退：直接用脚本位置推 bioinfo/
if (!dir.exists(PROJ)) {
  args <- commandArgs(FALSE)
  f <- sub("^--file=", "", grep("^--file=", args, value = TRUE))
  if (length(f) == 1) PROJ <- normalizePath(file.path(dirname(f), ".."))
}
OUT <- file.path("C:/Users/Administrator/AppData/Local/Temp", "g1_export", "gene_sets")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
# 中文路径在 Windows R 下会乱码：本脚本只写 ASCII 临时目录，
# 由调用方（bash）复制回项目 bioinfo/output/g1/gene_sets/。

cat("msigdbr version:", as.character(packageVersion("msigdbr")), "\n")
d <- msigdbr(species = "Homo sapiens")
cat("total rows:", nrow(d), "\n")
symcol <- intersect(c("gene_symbol", "human_gene_symbol"), names(d))[1]

# ---- 候选集（主清单；缺哪个如实记录，不硬造） ----
WANTED <- c(
  "SAUL_SEN_MAYO",                      # SenMayo (Saul et al. 2022 Nat Commun)
  "GOBP_CELLULAR_SENESCENCE",           # GO:0090398
  "REACTOME_CELLULAR_SENESCENCE",       # Reactome pathway
  "GOBP_REGULATION_OF_CELLULAR_SENESCENCE",
  "GOBP_CELLULAR_QUIESCENCE",           # 语义对照：静息 vs 衰老
  "GOBP_NEGATIVE_REGULATION_OF_CELL_PROLIFERATION"  # 语义对照
)
found <- WANTED[WANTED %in% unique(d$gs_name)]
missing <- setdiff(WANTED, found)
if (length(missing)) cat("MISSING from msigdbr:", paste(missing, collapse = ", "), "\n")

keep <- intersect(c("gs_name", "gs_cat", "gs_subcat", symcol, "gs_collection_name", "collection_name"), names(d))
sub <- d[d$gs_name %in% found, keep]
names(sub)[names(sub) == symcol] <- "gene_symbol"
out <- unique(sub[order(sub$gs_name, sub$gene_symbol), ])
out_file <- file.path(OUT, "gene_sets_from_msigdbr.csv")
write.table(out, out_file, sep = ",", row.names = FALSE, quote = TRUE, eol = "\n")

prov <- list(
  msigdbr_version = as.character(packageVersion("msigdbr")),
  species = "Homo sapiens",
  exported = sort(unique(out$gs_name)),
  missing_requested = sort(missing),
  n_genes_per_set = as.list(table(out$gs_name)),
  exported_at = format(Sys.time(), tz = "UTC", usetz = TRUE),
  note = "Gene symbols as packaged by msigdbr (MSigDB official). No manual curation."
)
write_json(prov, file.path(OUT, "provenance.json"), pretty = TRUE, auto_unbox = TRUE)

cat("sets exported:", paste(names(table(out$gs_name)), collapse = ", "), "\n")
for (nm in names(table(out$gs_name))) cat(" ", nm, ":", table(out$gs_name)[[nm]], "genes\n")
cat("CSV:", out_file, "\n")
