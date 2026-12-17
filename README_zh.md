# Colwellia 论文代码包 v1

整理日期：2026-11-20。对应 `Colwellia_submission_v27_20261119`，用于保存论文分析代码、匹配输入和来源记录。原稿、原始分析目录及投稿表未修改。

## 从哪里开始

- `scripts/`：可移植的核对入口，以及当前 spacer/flank 分析脚本。
- `modules/gene_content/`：现有 Fig. 2 分析模块，保留相对路径、输入矩阵和参考输出。
- `archive/`：按候选基因、关联、群体、系统发育调和和绘图等主题整理的原始脚本，字节未改。
- `data/manuscript/`：v27 的 Table 1、S1–S3 原工作簿及逐 sheet TSV；表下注释另存，未混入数据行。
- `data/inputs/`、`data/reference/`：核对所需输入和历史参考结果。
- `docs/analysis_map.tsv`：论文分析—代码—输入/输出—复现状态的对应索引。
- `provenance/source_manifest.tsv`：每份原始文件的本地出处、用途和 SHA-256。
- `verification/`：本次实际执行的日志与结果；可重建。

## 一条命令核对

在本文件所在目录，用 Python 3.10 或更新版本和 NumPy 运行：

```bash
python3 scripts/run_checks.py
```

如环境尚无 NumPy，可先在自行选择的 Python 环境中安装 `requirements-verification.txt`。入口不会自动安装软件，也不会运行历史目录中的工作流。核对不需要 R、HMMER、IQ-TREE、PopCOGenT 或 AleRax。

四组核对均已在本次整理中执行通过：

1. 投稿表计数、主 Fisher 检验、项目剔除、四组 BH 校正范围及原始文件完整性。
2. cphAB、长 spacer 和海冰状态的 999 次置换；全部 Fitch 得分与 Sankoff 独立计算一致。
3. 三属分层 Mantel–Haenszel OR 与齐性模型的 IPF 复算。
4. 从 FastANI 输出重建 ANI95/99 分组、76/104 个代表株和八项敏感性比较；核对 86 对基因组上全部 30 行候选一致性模型。

冻结文件完整性检查：

```bash
python3 scripts/verify_integrity.py
```

`SHA256SUMS` 不包括可重建的 `verification/` 输出。软件版本见 `data/manuscript/S3a_Software_versions.tsv`；本次核对环境见 `verification/run_summary.json`。完整分析依赖列表只是安装参考，不是已验证的锁定环境。

## 单独运行 spacer/flank 分析

当前脚本支持参数；须提供与原分析一致、保留原 contig 标识的 34 份基因组 FASTA，文件名为 locus 表的 `matrix_name` 加 `.fna`：

```bash
python3 scripts/spacer_flank_analysis.py   --loci data/inputs/cyanophycin_34_loci_sequence_verified.tsv   --genomes /path/to/01Colwellia_113   --replicates 999 --seed 20261116   --out verification/spacer_flank
```

原始基因组校验和保存在 `data/reference/spacer_flank/summary.json` 的 `genome_sha256`。本包包含原分析结果，未包含这些 FASTA，也未在本次整理中重跑这一分析。

## 使用前必须了解的版本差异

- 图 6 使用的完整转移表为 `data/reference/transfer_edges.tsv.gz`。其中 `donor_habitat` 和 `recipient_habitat` 两列已同步至 Table 1 的 66 个冷生境和 47 个温带生境基因组。内部节点采用 `data/reference/reconciliation/pastml_ancestral_states.tsv` 的祖先状态，同时保留两种状态的节点记为 `ambiguous`。与提交 `87e7cd6` 相比，仅更新了这两列，全部 661,791 条记录的端点、基因家族和期望转移权重均保持一致。

- 当前 ANI 表采用八项 BH 校正；历史 `seaice_sensitivity.tsv` 的 51 项校正只作来源证据。主 Fisher、phyloglm、ANI、一致性检验分别为 13、2、8、15 项校正，不能混用。
- 当前 spacer/flank 是方向对齐、按基因组抽取区块的 999 次随机化版本，不能替换为旧 315 对窗口背景。
- 若旧文件名带 `65cold_48temperate` 或 `53cold_60temperate`，不代表现稿标签。现稿以 Table 1/S1a 的 66/47 为准；旧 PCoA 坐标仅用于坐标轴方向。
- `archive/` 主要保留旧 VM 的绝对路径；不是即开即用的完整工作流。`fixed_topology_tests.py.txt` 含历史进程终止逻辑，特意保存为文本，不在入口中执行。
- 最终六张图有后期排版和标注修订；本包不承诺重现最终 PDF 的每一个像素。

本包是**代码整理和部分可运行复核包**，尚不是从下载基因组到全部主图的一键复现包。缺失环节、真实运行参数和文件改动范围见 `docs/reproducibility_limits.md`。未创建公开仓库，未替作者指定开源许可证。
