# GitHub 归档操作手册（piezo1-dfu-reanalysis）

> 本地复现包已就绪并打好 tag。本手册指导把仓库推到 GitHub `yyx-4113/piezo1-dfu-reanalysis` 并发布 Release。
> 全程约 10 分钟。注意：**用科研账号 `yyx-4113`，不要用早年课程作业账号 `yongxinyang`**。

## 前置条件

- 浏览器已登录 GitHub 账号 `yyx-4113`
- 本机 git 已配置（或按第 3 步临时指定 author）

## 1. 在 GitHub 网页创建空仓库

1. 打开 https://github.com/new
2. Repository name: `piezo1-dfu-reanalysis`
3. 选 **Private**（投稿前先私有；接受后或装订 MANIFEST 校验和时转 Public）
4. **不要**勾选任何初始化选项（README/.gitignore/license 都不勾——本地已有）
5. Create repository

## 2. 本地推送（在 `piezo1-dfu-reanalysis/` 目录下执行）

```bash
cd "D:/2026.11/机械应力下神经成纤维细胞，伤口难愈合/piezo1-dfu-reanalysis"
git remote add origin https://github.com/yyx-4113/piezo1-dfu-reanalysis.git
git push -u origin main
git push origin v0.2.0
```

若 git 未配置身份，加 `-c` 参数或先全局配置：

```bash
git config --global user.name "Yongxin Yang"
git config --global user.email "960856791@qq.com"
```

## 3. 验证 Release 工作流

1. 推送 tag 后打开 https://github.com/yyx-4113/piezo1-dfu-reanalysis/actions
2. "Release artifacts" 工作流应运行 ~30 秒后变绿
3. 到 Releases 页确认 zip 附件已挂上（含 scripts/output/manifest/manuscript）
4. 若工作流失败：进 Actions 查看日志，常见原因是 `SHA256SUMS.txt` 与文件不一致——重新执行第 4 步的校验和生成后再推

## 4. 校验和维护

```bash
# 校验当前文件与清单一致（应全部 OK）
sha256sum -c SHA256SUMS.txt

# 修改任何文件后重新生成清单并提交
sha256sum $(git ls-files) > SHA256SUMS.txt
git add -A && git commit -m "update artifacts"
git tag v0.2.x   # 递增版本号
git push origin main --tags
```

## 4b. Zenodo 版本 DOI（v0.9.0 实战教训）

GitHub↔Zenodo 集成授权一次建立后持续有效（concept DOI 10.5281/zenodo.24758671 下各版本自动归档）。**每个新版本打 Release 前，必须先更新 `.zenodo.json`**：`version`、`notes`（"Version X corresponds to git tag vX"）、`description`（数字与稿件正文逐字同源，只写稿件有的数字；稿件没有的分析不得写入）。

- 2026-12-03 教训：v0.9.0 Release 触发 Zenodo 归档时 `.zenodo.json` 仍停在 0.8.9，导致版本 DOI（10.5281/zenodo.24773809）的 `metadata.version` 与 notes 显示旧版号。文件名和关联 URL 正确（自动取自 Release tag），但元数据需手工修正。
- **已发布记录的元数据可以在 Zenodo 网页端编辑**（Records → 打开该版本 → Edit → 保存；DOI 不变，metadata 更新）。
- 铸好版本 DOI 后：记入 `CITATION.cff` 的 `identifiers`（description 标注对应 tag），重新生成 SHA256SUMS 并提交推送。
- 核查版本 DOI 是否已铸：`https://zenodo.org/api/records/<concept_recid>` 看 `files[].key` 中的 zip 名与 `related_identifiers` 的 tree URL（curl 走代理访问 zenodo.org 可能 502，用浏览器直开即可）。

## 4c. SHA256SUMS 必须与 tag 树逐条对齐（v0.9.1 实战教训）

`SHA256SUMS.txt` 是"文件清单"，不是"我跑过 sha256sum"的纪念品。**每次打 tag 前重生成，并断言条目数等于 tag 树文件数减一（减去清单自身）**，否则清单会漏掉在它之后提交的文件。

- 2026-12-03 教训：tag **v0.9.0** 的清单完整（201 条 / 树内 202 文件），但 **v0.9.1** 的清单只有 201 条，而树内已有 209 个文件——g6 四项产物、g6 脚本、稿件 v0.9.1 的 md 与 docx 共 7 项是清单重生成之后才提交的。清单本身没错，但"每个跟踪文件都在清单里"这句话在 v0.9.1 上不成立，而 `.zenodo.json` 的 notes 恰好这么写。
- 后果面：审稿人若按名单核验不会报错（少列 ≠ 校验失败），**必须靠条目数比对才能发现**；因此这句话的可信度只能由计数门保证。
- 打 tag 前的检查（两条都要过）：

```bash
git ls-files | grep -v '^SHA256SUMS.txt$' | xargs -d '\n' sha256sum > SHA256SUMS.txt
test "$(grep -c . SHA256SUMS.txt)" -eq "$(($(git ls-tree -r --name-only HEAD | grep -c .) - 1))" && echo MANIFEST_COUNT_OK
git status --short        # SHA256SUMS.txt 应已在同一提交内
```

- 已发布的 tag 不重写（Zenodo 已归档快照）。清单不全只能靠**下一个版本**修正，并让手稿 DAS 与 cover letter 都指向那个版本；在修正前，任何对外文本都**不要写具体文件数**。

## 4d. 清单必须按"提交内容"（blob）算哈希，不能按工作区文件算（v0.9.2 实战教训）

v0.9.2 的 Release 工作流在第一步就红了：`sha256sum -c SHA256SUMS.txt` 失败，只有一条不符——`output/g6/g6_run.log`。

根因：本机 `core.autocrlf=true`，该日志在磁盘上是 CRLF、在仓库里是 LF。旧清单用 `git ls-files | xargs sha256sum` 直接从**工作区**算哈希，于是把 CRLF 的哈希写进了清单；而 CI 与 Zenodo 归档 checkout 出来的是 LF，怎么算都对不上。计数门（4c）照样通过——**计数只证明"行数够"，不证明"哈希对"**，这正是"门禁自洽≠内容正确"的又一实例。

正确做法（仓库根目录，已提供 `make_sums.py`）：

```bash
git add -A
python make_sums.py     # 按 index blob 计算，并同时跑计数门与逐条哈希门
git add SHA256SUMS.txt
```

`make_sums.py` 用 `git cat-file blob :<path>`（索引里的规范化内容），并断言每条哈希都能对上它所命名的 blob；两道门都打印 `MANIFEST_COUNT_OK` / `MANIFEST_HASHES_OK`。

附带教训：**任何"校验门"都要用它能捕获的错误类型去验证一次**。清单只在 Windows 工作区自洽，换一台机器做 checkout 就会炸——这不是运气问题，是哈希对象选错了。

## 5. 手稿数据可用性声明（DAS）联动

投稿时手稿 §6 Data availability 写入**实名仓库 URL**：

```
https://github.com/yyx-4113/piezo1-dfu-reanalysis (tag v0.2.0, SHA256SUMS.txt provided)
```

- 禁止写 "available on request"
- 接受后：仓库转 Public + 确认 Release zip 完整 + 如期刊要求再补 Zenodo DOI（Zenodo 会给独立 DOI，引用时仓库 URL 与 Zenodo DOI 并列）

## 6. 投稿目标（2026-12-02 在线核实）

| | 首选 PeerJ | 备选 BMC Medical Genomics |
|---|---|---|
| IF (2025, 官方) | 2.9（peerj.com 官方页） | 2.6（官方页） |
| 分区 | 中科院生物学 3 区 / JCR Q2（第三方转引） | 中科院医学 4 区 / JCR Q2（第三方转引） |
| APC | $2155（官方页） | ~$3,290（JournalCompass/Crossref 转引，**官方页未见直接数字，投稿前在 Publishing model 页复核**） |
| 评审取向 | 官方明确"按方法学严谨性而非新颖性/影响力评审"——与再分析稿完全契合 | BMC 系列"科学有效即可发表"，但社区反馈纯生信无验证队列拒稿风险较高 |
| 摘要限制 | 500 词 / 3000 字符，须 **Background. / Methods. / Results. / Conclusions.** 粗体分段 | APA 式结构化摘要 |
| 投稿入口 | **https://peerj.com/new/**（官方页 Submit article 按钮直达，2026-12-02 实测） | 经期刊主页 Submit manuscript 按钮（BMC 系列已迁 SNAPP；URL 以下单后登录页自述刊名为准） |
| 格式要点 | 图须单独文件上传、分图标 A/B/C（字母）；Methods 在 Results 之前（**v0.2 手稿需调序**）；参考文献样式随意 | 图单独文件；Methods 前置同上 |

**投稿顺序建议**：PeerJ（若被拒按审稿意见升级敏感性分析/外部验证后转 BMC Medical Genomics）。

## 7. 投稿前最后检查清单（本仓库范围内）

- [ ] `sha256sum -c SHA256SUMS.txt` 全部 OK
- [ ] Release 工作流绿色，zip 附件可下载
- [ ] 手稿 §6 已填实名仓库 URL + tag
- [ ] v0.2 手稿调序：Methods 移到 Results 前（PeerJ 标准节序）
- [ ] 摘要改写为 PeerJ 四段粗体小标题格式（当前 ~250 词 < 500 上限，够用）
- [ ] 图文件按 `Figure1.png`… 命名上传、分图标签 A/B/C
- [ ] VGF 修复文献核实 + 参考文献 1–5 回原文（手稿内已标注）
