# VaxScope 中文使用指南

[English README](../README.md) · [算法说明](Methods.md) · [多组学文档](Omics.md) · [下载 ZIP](https://github.com/yuleiliu2000-gif/VaxScope/archive/refs/heads/main.zip) · [引用信息](../CITATION.cff) · [MIT License](../LICENSE)

**VaxScope** 是一个面向疫苗系统免疫学研究的开源 Python 命令行与算法框架，覆盖从**原始 FASTQ / 表达计数矩阵**到**三层免疫转录模块工程**、**多任务跨队列抗体预测**（高/低应答分类、峰值滴度回归、长期持久性建模）、**锁定模型单人（`n = 1`）零重训预测**以及**独立四层多组学机理解析**的完整流程。

**v0.5.0 版本**以**纯 RNA（RNA-only）**为主工作流，同时保留可选的基线滴度锚定（`--anchor`）与临床协变量（`--use-clinical` / `clinical__*`）兼容接口。本仓库中的所有示例都在本地生成合成数据运行，无需真实患者数据、预训练临床权重、GPU 或外部服务器。本软件仅用于科研评估，不构成个体临床建议。

<p align="center">
  <img src="images/flowchart.png" alt="VaxScope v0.5.0 流程图" width="96%">
</p>

---

## 目录

1. [功能总览：内置功能与可选功能](#1-功能总览内置功能与可选功能)
2. [安装](#2-安装)
3. [快速开始：端到端合成示例](#3-快速开始端到端合成示例)
4. [核心工作流详解](#4-核心工作流详解)
5. [命令行参考](#5-命令行参考)
6. [输入数据规范](#6-输入数据规范)
7. [输出文件](#7-输出文件)
8. [Python API](#8-python-api)
9. [命令行实操示例](#9-命令行实操示例)
10. [可选多组学分析与绘图](#10-可选多组学分析与绘图)
11. [配套研究：验证与基准摘要](#11-配套研究验证与基准摘要)
12. [可复现性、测试与环境](#12-可复现性测试与环境)
13. [局限与负责任使用](#13-局限与负责任使用)
14. [常见问题排查](#14-常见问题排查)
15. [引用与许可](#15-引用与许可)

---

## 1. 功能总览：内置功能与可选功能

### 1.1 基础安装即可用的内置功能

基础安装（`pip install .`）只依赖 NumPy、pandas、SciPy、scikit-learn 与 threadpoolctl。

| 领域 | 已实现能力 | 主要入口 |
|---|---|---|
| **端到端数据接入** | FASTQ 样本表 → `fastp` + `Salmon` 或 `STAR`/`featureCounts` 可复现流程；paired-end 自动使用 `-p --countReadPairs`；解析 `quant.sf`（可选 `--tx2gene`）与 `featureCounts.txt`；也支持直接输入基因×样本 counts/TPM 矩阵 | `vaxscope prep` |
| **表达归一化** | 基因符号聚合、CPM 文库归一化、低表达过滤（`<1 CPM` 且少于 `--min-samples` 样本）、样本内百分位秩、配对基线与随访 Δ-rank 编码 | `vaxscope prep`、`vaxscope score` |
| **三层模块工程** | Tier-1 先验 BTM（`module__*`）、Tier-2 训练折内单样本聚类（`sclust__SC*`）、Tier-3 训练折内多样本共表达簇（`mclust__MC*`）；complete-linkage 聚类、150 基因硬上限、低表达/低秩过滤 | `vaxscope.modules`、`examples/`、`prep --modules` |
| **自动功能注释** | GO BP / Reactome / BTM 单侧超几何富集；在**完整 module × term 网格**（含 0/1 基因重叠）上做全局 Benjamini–Hochberg FDR，再按重叠阈值筛选 | `annotate_modules`、`vaxscope evidence` |
| **应答标签** | 3-tier 高/低应答：High ≥4×、Low <2×、2–4× 中间态排除；返回计数、可评估性及不可评估原因 | `make_response_labels` |
| **建模** | 分类与连续回归（峰值滴度、持久性）；`Core`（正则线性 + ExtraTrees 50/50）、`Best`（内层 CV 7 家族选优）、`Consensus`（7 家族聚合）；每个 inner split 重新拟合预处理与 `SelectKBest` | `vaxscope.engine`、`fit`、`rna`、`fast`、`benchmark` |
| **防泄漏验证** | 按 study / assay_platform / vaccine_platform / virus 整组留出；单队列 within 重复 CV；所有填补、标准化、模块发现与特征筛选严格限定在训练折内 | `core/engine/rna/fast/benchmark` |
| **锁定部署** | `fit` 导出 `.pkl + .json` 便携模型包；`predict` 支持队列及单人（`n = 1`）零重训推理；保存 `best_name` 与可选锁定基因集 | `vaxscope fit`、`vaxscope predict` |
| **独立多组学** | 配对差异、定向基因集富集、多层基因一致性、bigWig 浏览器轨道、TSS 链方向可及性曲线、`.hic` 接触矩阵；与模型训练解耦 | `vaxscope omics`、`vaxscope evidence` |
| **可复现 CLI/API** | 合成示例、经验证的 CLI 用例、`run.json` 运行清单、Python API 与自动化测试 | `vaxscope demo`、`tests/` |

### 1.2 可选功能（参数开关或可选依赖）

| 可选功能 | 启用方式 | 说明 |
|---|---|---|
| **建模模式选择** | `fit --mode core｜best｜consensus｜all` | 默认 `all`；`core` 最快（亚秒级）；`best`/`consensus` 使用 7 家族模型库 |
| **基线锚定** | `fit --anchor <列>` 或 `fast --anchor <列>` | 训练 post−pre 残差并在推理时加回基线；仅建议在基线滴度同尺度可测时使用，默认是直接 RNA-only 回归 |
| **临床兼容模式** | `fit --use-clinical`（配合 `clinical__*` 列）；`vaxscope fast` 双视图比较 | 默认关闭；严格 RNA-only 仍是主分析 |
| **锁定基因集 / 原始基因 n=1** | `fit --gene-sets <json/csv>` | 保存 feature→成员基因映射；`predict` 可直接接收原始基因表达，按样本排序后即时打分 |
| **输入后端** | `prep --counts <matrix>` 或 FASTQ + `--quantifier salmon｜star` | FASTQ 执行需要 `PATH` 中有 `fastp` 及 `salmon` 或 `STAR`/`featureCounts`；`--dry-run` 只导出可审计脚本 |
| **过滤与配准** | `prep --min-cpm`、`--min-samples`、`--baseline-visit`、`--followup-visit` | 默认 1.0 CPM、1 个样本、D0、D7 |
| **划分与 learner 选择** | `--axis`、`--k`、`--seed`、`--folds`、`--repeats`、`--learners`、`--linear-only` | `benchmark --learners` 可传内置 7 家族的逗号分隔子集 |
| **多组学面板与绘图** | `omics --analyses`、`--plots`、`--formats`；`--track`、`--sites`、`--region`、`--assembly`、`--hic`、`--resolution`、`--normalization` | 统计面板不依赖绘图库；绘图需 `matplotlib`，bigWig 需 `pyBigWig`，Hi-C 需 `hictkpy` |
| **可选依赖** | `pip install ".[omics]"` | 安装 `matplotlib`、`pyBigWig`、`hictkpy`；部分基因组示例可能还需要 `pyarrow` |

### 1.3 当前版本不包含的功能

- 预训练临床模型或个体临床建议；
- 前瞻性临床试验/真实临床结局验证；
- GPU 加速或生存/时间-事件模型；
- 公共队列自动下载；
- 配套论文中 10 个外部已发表工具的完整对标脚本（这些属于研究脚本；`vaxscope benchmark` 比较的是内置 learner 家族）；
- 多组学分析不会自动重训或更新预测模型。

---

## 2. 安装

推荐使用 Python 3.10–3.12。克隆仓库或解压 [源码 ZIP](https://github.com/yuleiliu2000-gif/VaxScope/archive/refs/heads/main.zip) 后执行：

**macOS 或 Linux**

```bash
git clone https://github.com/yuleiliu2000-gif/VaxScope.git
cd VaxScope
python3 -m venv .venv
source .venv/bin/activate
python -m pip install .
vaxscope --version
```

**Windows PowerShell**

```powershell
git clone https://github.com/yuleiliu2000-gif/VaxScope.git
Set-Location VaxScope
py -3.12 -m venv .venv
.\.venv\Scripts\Activate.ps1
python -m pip install .
vaxscope --version
```

终端输出 `vaxscope 0.5.0` 即表示安装成功。如需绘图、读取 bigWig 或 `.hic`，安装可选依赖：

```bash
python -m pip install ".[omics]"
```

部分本地基因组示例可能额外需要 `pyarrow`（例如 `python -m pip install "pyarrow>=19,<23"`）。

---

## 3. 快速开始：端到端合成示例

以下命令完整串联计数矩阵接入（`prep`）+ FASTQ 干跑脚本生成 → 三层模块与自动功能注释 → 6 项研究留一验证（分类与直接/锚定回归，`core`/`best`/`consensus`）→ 锁定模型 `n = 1` 单人推理：

```bash
python examples/unified_v05_demo.py --out results/v05_demo \
  --plot results/v05_demo/summary.png \
  --samples-plot results/v05_demo/samples.png
```

仅安装基础包（未安装 Matplotlib）时，省略 `--plot` / `--samples-plot` 即可。随机种子 42 的实测输出摘要：

```text
1. Prep: 144 participants x 160 genes; Tier-1 BTM pass: 10/10; FASTQ dry-run cmds (3 subjects): 12
2. 3-Tier Labels (>=4x High / <2x Low): High=53, Low=54, Excluded 2-4x=37 (evaluable=True)
3. Top Tier-3 Module Annotation: MC2 -> GO:Type_I_Interferon_Signaling (overlap=12/12, BH q=1.158e-14)
6. Locked Single-Subject (n=1) Inference (S6_P01, true=High):
   Core P(High)=0.6529 | Consensus P(High)=0.7982 | Votes=7/7 | Class=High | Latency=17.3 ms
```

| 任务与模式 | 模型 | AUROC ↑ | Brier ↓ | MAE ↓ (log₂ HAI) | Spearman ρ ↑ |
|---|---|---:|---:|---:|---:|
| RNA-only 高/低应答 LOSO | `baseline` | 0.5000 | 0.2535 | — | — |
| RNA-only 高/低应答 LOSO | `core` | **0.9866** | 0.0520 | — | — |
| RNA-only 高/低应答 LOSO | `best`（7 家族） | 0.9761 | 0.0535 | — | — |
| RNA-only 高/低应答 LOSO | `consensus`（7 家族） | **0.9892** | **0.0474** | — | — |
| 峰值滴度直接回归 | `baseline` / `core` | — | — | 1.3756 / **1.0237** | — / **0.6188** |
| 峰值滴度锚定回归（`--anchor`） | `baseline` / `core` / `consensus` | — | — | 1.0441 / 0.4906 / **0.4824** | 0.6406 / 0.9100 / **0.9100** |

<p align="center">
  <img src="images/example_demo_summary.png" alt="VaxScope v0.5.0 合成端到端示例结果" width="96%">
</p>
<p align="center">
  <img src="images/example_sample_predictions.png" alt="锁定模型示例样本推理结果" width="96%">
</p>

> 合成示例仅用于校验软件安装和流程完整性，不具有真实生物学含义。

---

## 4. 核心工作流详解

### 4.1 数据接入（`vaxscope prep`）

`prep` 接受样本表，要求包含 `id`、`sample_id`、`visit`，并包含 `r1`/`r2` FASTQ 路径或计数列。支持两条路径：

1. **FASTQ 路径**（不传 `--counts`）：生成 `fastp` + `Salmon` 或 `STAR`/`featureCounts` 脚本与 `run_fastq_pipeline.sh` / `prep_plan.json`；`--dry-run` 只导出计划；非 dry-run 会执行命令并解析 `quant.sf`（可经 `--tx2gene` 聚合）或 `featureCounts.txt` 为 `counts_matrix.csv`。
2. **计数/TPM 矩阵路径**（`--counts <csv>`）：跳过比对，直接进入相同的下游归一化流程。

下游步骤：
- 按基因符号聚合，CPM 归一化并按 `--min-cpm`、`--min-samples` 过滤低表达基因；
- 同一 `(id, visit)` 的技术重复取均值；
- 同时存在基线与随访时构建参与者级 `Δrank` 特征，否则使用单时间点样本内百分位秩；
- 提供 `--modules` 时计算 Tier-1 BTM 覆盖率 QC（`coverage.csv`）与模块评分；
- 输出参与者级 `modeling_table.csv`，可直接用于 `fit`/`predict`。

### 4.2 三层模块、评分与注释

- **Tier-1 先验 BTM**（`module__*`）：覆盖度 ≥60% 且观察到 ≥5 个基因的预定义集合；按成员秩（或配对 Δ-rank）均值打分。
- **Tier-2 单样本簇**（`sclust__SC*`）：在每个训练折内进行无标签单样本聚类，再按跨供体共聚类亲和力用 complete-linkage 聚类为锁定集合，每模块硬上限 150 基因。
- **Tier-3 多样本共表达**（`mclust__MC*`）：训练折内基因–基因 Pearson 相关距离经 complete-linkage 聚类为锁定共表达模块，同样受 150 基因上限约束。
- **注释**（`annotate_modules`）：GO/Reactome/BTM 单侧超几何检验；在完整 module × term 网格上计算 BH FDR 后再做 overlap 过滤。
- **独立评分/富集**：`vaxscope score` 对 baseline/follow-up 表做模块打分；`vaxscope evidence` 对基因集做全局 BH 校正的超几何富集。

### 4.3 建模、标签与验证

- **3-tier 应答标签**（`make_response_labels`）：High ≥4×，Low <2×，2–4× 排除；可配置 fold 阈值与每类最小样本数（默认 `min_per_class = 5`），并返回可评估状态及原因。
- **连续终点**：峰值滴度（如 log₂ HAI、IgG、EC50/IC50）与持久性；默认直接 RNA-only，可选 `--anchor <基线列>` 做残差基线锚定。
- **引擎**：
  - `core`：L2 正则 Logistic/Ridge 与 32 棵 ExtraTrees（`min_samples_leaf=5`）50/50 集成；
  - `best`：在 7 家族中按内层 CV 损失（分类用 Brier，回归用 MAE）选优，每个 inner split 重新拟合预处理与 `SelectKBest`；
  - `consensus`：7 家族分类概率均值 + 多数投票（≥4/7 判 High），或回归中位数。
- **防泄漏**：中位数填补、方差过滤、标准化、Tier-2/3 无监督模块发现及 Top-$k$ $F$ 统计筛选均只在训练折内拟合；分组留出可按 study / assay_platform / vaccine_platform / virus 清除重叠队列。
- **指标**：AUROC、AUPRC、Brier、MAE、RMSE、Spearman、ranking AUC、期望校准误差 ECE。

### 4.4 锁定部署与原始基因 n=1

`vaxscope fit` 保存带版本的 `.pkl` 模型包及可读 `.json` 清单，包含锁定特征列、预处理步骤、`best_name`、拟合模型与可选锁定基因集。`vaxscope predict` 可对整个队列或单个受试者（`n = 1`）零重训预测。若输入包含原始基因列且 bundle 中存有锁定基因集，VaxScope 会在每个样本内做 0–1 百分位秩并即时给锁定基因集打分；预打分特征更快（配套研究单人预打分中位约 44 ms，原始基因即时打分中位约 4.1 s）。

### 4.5 连续、兼容与基准命令

- `vaxscope rna`：纯 RNA 连续预测；跨队列留出（`--axis study|assay_platform|vaccine_platform|virus`）或单队列重复 CV（`--axis within --folds 5 --repeats 5`）。
- `vaxscope fast`：临床-only 与临床+RNA 联合的解耦双视角基准（兼容模式），支持可选 `--anchor` 与 `--linear-only`。
- `vaxscope benchmark`：跨 learner 家族与特征块的嵌套内层留一比较，可用 `--learners` 选择子集。
- `vaxscope demo`：生成合成 6 研究数据，用于验证流程。

### 4.6 独立多组学

`vaxscope omics` 支持配对差异（`--paired`）、预计算效应（`--effects`）、模块富集（`--sets`）、多层基因一致性（`joint`）、bigWig 浏览器轨道（`browser`）、TSS 链方向可及性曲线（`profile`）与本地 `.hic` 接触矩阵（`hic`）。可选绘图面板：`volcano`、`dot`、`scatter`、`cluster`、`browser`、`profile`、`hic`；输出格式：`pdf`、`png`、`svg`。输入假设与统计注意事项见 [Omics.md](Omics.md)。

---

## 5. 命令行参考

每次运行建议使用**新建或空**的 `--out` 目录，以免覆盖已有结果；评估类子命令会拒绝覆盖。所有子命令均支持 `--help`。

| 子命令 | 功能说明 | 主要可选项 |
|---|---|---|
| `vaxscope prep` | FASTQ（`fastp` + `salmon`/`STAR`+`featureCounts`）或计数矩阵 → 解析 counts → `modeling_table.csv` | `--samples`, `--counts`, `--quantifier {salmon,star}`, `--tx2gene`, `--index`, `--gtf`, `--modules`, `--baseline-visit D0`, `--followup-visit D7`, `--min-cpm 1.0`, `--min-samples 1`, `--min-coverage 0.6`, `--threads`, `--dry-run` |
| `vaxscope score` | 样本内百分位秩或配对 Δ-rank 模块打分 | `--followup`, `--baseline`（可选）, `--modules`, `--min-coverage 0.6` |
| `vaxscope fit` | 拟合并导出锁定 `.pkl` + `.json` 便携模型包 | `--task {classification,regression}`, `--mode {core,best,consensus,all}`, `--k 10`, `--seed 42`, `--anchor <列>`, `--use-clinical`, `--gene-sets <json/csv>` |
| `vaxscope predict` | 基于锁定模型包进行队列或单人（`n = 1`）零重训预测 | `--model <vaxscope_model.pkl>`, `--out` |
| `vaxscope rna` | 纯 RNA 连续滴度预测 | `--axis {study,assay_platform,vaccine_platform,virus,within}`, `--folds 5`, `--repeats 1`, `--k 10`, `--seed 42` |
| `vaxscope fast` | 临床 + RNA 解耦双视角快速基准 | `--task {classification,regression}`, `--axis`, `--anchor <列>`, `--linear-only`, `--k 10`, `--seed 42` |
| `vaxscope benchmark` | 嵌套内层留一验证，跨 learner 家族比较 | `--task`, `--axis`, `--learners all\|logit,lda,nb,rf,extra,boost,mlp\|ridge,enet,svr,rf,extra,boost,mlp`, `--k 10`, `--seed 42` |
| `vaxscope demo` | 生成合成 6 项研究数据并执行验证 | `--axis`, `--learners`, `--k 10`, `--seed 42` |
| `vaxscope evidence` | 独立基因集超几何富集与全局 BH FDR 校正 | `--modules`, `--evidence` |
| `vaxscope omics` | 独立多组学差异、富集、联合、profile、browser 与 Hi-C 分析/绘图 | `--paired`, `--effects`, `--sets`, `--analyses`, `--plots`, `--formats`, `--alpha`, `--top`, `--track`, `--sites`, `--flank`, `--bins`, `--region`, `--assembly`, `--hic`, `--resolution`, `--normalization` |

---

## 6. 输入数据规范

输入表为 UTF-8 编码 CSV，每人一行，每次运行固定一个结局与预测/结局时间窗（多毒株时每个毒株单独运行）。受试者级输入与 out-of-fold 预测请妥善离线保管。

| 列名 | 要求 |
|---|---|
| `id`, `study` | 全局唯一受试者 ID 与独立队列/研究 ID。 |
| 分组列 | 将 `--axis` 从 `study` 切换时，需要提供 `assay_platform`、`vaccine_platform` 或 `virus`。 |
| `assay`, `tissue`, `endpoint` | 每次运行恒定单值（`fast`/`benchmark` 必需；`rna` 需要 `endpoint`）。 |
| `predict_day`, `outcome_day` | 每次运行恒定数值；预测时间必须早于结局时间（`predict_day < outcome_day`）。 |
| `label_source`, `target` | `measured` 或 `synthetic`；分类为二值 `{0,1}`，回归为有限连续值（如 log₂ HAI）。 |
| RNA 特征 | 至少一种前缀：`module__*`、`sclust__*`、`mclust__*` 或 `gene__*`（`benchmark` 中还可有 `cell__*`）。 |
| 可选临床/锚定 | `fit`/`predict` 可选 `clinical__*`（配合 `--use-clinical`）；`--anchor <列>` 开启回归残差基线锚定。 |
| 锁定原始基因预测 | `fit --gene-sets` 接受 JSON 映射 `{feature: [genes]}` 或 CSV（列 `feature,genes`，基因用 `;` 分隔）；`predict` 输入需包含这些原始基因列。 |

`prep` 的样本表需包含 `id,sample_id,visit`，以及 `r1[,r2]`（FASTQ）或 `--counts` 中的计数列；其他元数据列会带入建模表。`score` 的 baseline/follow-up 表为参与者×基因矩阵；`evidence` 的模块与证据表都必须包含完整受测基因集合（只有命中基因、没有背景基因的表会被拒绝）。

---

## 7. 输出文件

| 文件 | 说明 |
|---|---|
| `modeling_table.csv` | `prep` 生成的参与者级元数据 + `gene__*`/`module__*` 特征表。 |
| `counts_matrix.csv` | 从 FASTQ 定量结果解析得到的基因×样本计数矩阵（或输入 counts）。 |
| `coverage.csv` | 提供 `--modules` 时的 Tier-1 模块覆盖率/QC 汇总。 |
| `run_fastq_pipeline.sh`, `prep_plan.json` | `prep` 生成的可审计 FASTQ 计划与元数据（dry-run 亦可输出）。 |
| `benchmark.csv` | 各留出组等权平均指标（Brier/MAE/RMSE 越低越好；AUROC/AUPRC/`ranking_auc` 越高越好）。 |
| `by_group.csv` / `by_fold.csv` | 分组/分折指标与样本数。 |
| `predictions.csv` | out-of-fold 队列预测或锁定 `n = 1` 预测（`core`、7 家族成员、`consensus`、`consensus_votes_high`、`predicted_class`）。 |
| `vaxscope_model.pkl` + `.json` | `vaxscope fit` 导出的便携锁定模型包与可读清单。 |
| `run.json` | 软件版本、划分轴、随机种子与完整 CLI 配置，便于复现。 |
| `scores.csv`、`choices.csv`、`module_selection.csv`、`module_frequency.csv`、`selected.csv`、`timing_and_modules.csv` | 不同子命令生成的模块选择、评分和选择记录。 |
| `module_annotations.csv`、`enrichment.csv` 等 | 模块功能注释与富集结果（取决于运行入口）。 |
| `omics` 输出 | 差异/富集/一致性表、profile/contact CSV 及所请求的图件。 |

---

## 8. Python API

```python
from vaxscope.modules import (
    fit_single_sample_modules,   # Tier 2：训练折内单样本聚类（sclust__SC*）
    fit_multi_sample_modules,    # Tier 3：训练折内多样本共表达簇（mclust__MC*）
    score_gene_sets,             # 对 rank 或 delta-rank 矩阵给 Tier 1/2/3 模块打分
    load_gmt, annotate_modules,  # GO/Reactome/BTM 全网格 BH-FDR 自动注释
)
from vaxscope.engine import (
    make_response_labels,        # High >=4x / Low <2x 标签，排除 2-4x
    fit_predict_engines,         # 折级 Core、Best（7 家族）、Consensus 调度
    fit_bundle, predict_bundle,  # 便携锁定模型包与 n=1 零重训推理
    load_bundle, save_bundle,
)
```

示例：拟合带原始基因支持的锁定 bundle，并预测新个体：

```python
import pandas as pd
from vaxscope.engine import fit_bundle, save_bundle, load_bundle, predict_bundle

train = pd.read_csv("train.csv")
gene_sets = {"module__IFN": ["ISG15", "MX1", "OAS1", "IFIT1", "IFIT3"]}  # 也可用 load_gene_sets_file(...)
bundle = fit_bundle(
    train, task="classification", mode="all", k=10, seed=42,
    locked_gene_sets=gene_sets, inner_groups=train["study"].astype(str).to_numpy(),
)
save_bundle(bundle, "bundle/vaxscope_model.pkl")

new_subject = pd.read_csv("one_subject_raw_genes.csv")  # 包含原始基因列
pred = predict_bundle(load_bundle("bundle/vaxscope_model.pkl"), new_subject)
```

---

## 9. 命令行实操示例

### 9.1 生成模拟数据、评估并执行锁定 `n = 1` 推理

```bash
vaxscope demo --out results/demo
vaxscope fast results/demo/synthetic.csv --out results/fast_cls
vaxscope fit results/demo/synthetic.csv --task classification --mode all --out results/bundle
head -n 2 results/demo/synthetic.csv > results/one_subject.csv
vaxscope predict results/one_subject.csv --model results/bundle/vaxscope_model.pkl --out results/pred_n1
```

seed 42 的验证结果：
- `demo`（`benchmark.csv`）：`clinical` AUROC **0.4769**（Brier **0.2530**）vs `selected_RNA` AUROC **0.7465**（Brier **0.2121**）。
- `fast`（`benchmark.csv`）：`clinical` AUROC **0.4711**（Brier **0.2523**）、`joint` AUROC **0.7384**（Brier **0.2198**）、`blend` AUROC **0.7269**（Brier **0.2335**）。
- `fit` + `predict`（`n = 1`，受试者 `demo-0-0`）：`core = 0.3272`、`consensus = 0.1686`、`consensus_votes_high = 0/7`、`predicted_class = Low`。

### 9.2 跨平台留出与配对表达矩阵回归（直接 vs 基线锚定）

```bash
vaxscope benchmark results/demo/synthetic.csv --axis assay_platform --learners logit,lda --out results/platform

python examples/prepare.py results/demo/synthetic.csv --out results/input
vaxscope score --baseline results/input/d0.csv --followup results/input/d7.csv --modules results/input/modules.csv --out results/btm
python examples/join_scores.py results/input/participants.csv results/btm/scores.csv --out results/regression.csv

vaxscope fast results/regression.csv --task regression --out results/direct
vaxscope fast results/regression.csv --task regression --anchor clinical__baseline --out results/anchor
vaxscope fast results/regression.csv --task regression --anchor clinical__baseline --linear-only --out results/linear
```

- **直接回归**：适用于初免抗原或存在检测上下限截断的体系（如初次 SARS-CoV-2 接种、MMR 截断滴度）。
- **可选 `--anchor`**：预测接种前后滴度差值并在推理时加回基线，仅在预测时刻已知且与结局同尺度/同单位的基线滴度下使用。

### 9.3 纯 RNA 连续滴度预测

```bash
python examples/rna_demo.py --out results/toy_rna
vaxscope rna results/toy_rna/training.csv --out results/toy_held_out
# 或单队列内部重复 CV：
vaxscope rna results/toy_rna/training.csv --axis within --folds 5 --repeats 5 --out results/toy_within
```

### 9.4 FASTQ 计划、基因集证据与多组学

```bash
# 只导出可审计 FASTQ 脚本，不执行比对
vaxscope prep --samples sample_sheet.csv --quantifier salmon --index /path/to/salmon_idx --dry-run --out results/fastq_plan

# 全局 BH FDR 的基因集重叠
vaxscope evidence --modules results/input/modules.csv --evidence results/input/evidence.csv --out results/evidence

# 多组学示例（需可选依赖；基因组示例可能还需 pyarrow）
python -m pip install ".[omics]" "pyarrow>=19,<23"
python examples/omics_demo.py --out results/toy_omics --genome
vaxscope omics --paired results/toy_omics/pairs.csv --sets results/toy_omics/sets.csv \
  --analyses differential,enrichment,joint --plots volcano,dot,scatter,cluster --formats pdf,png --out results/molecular
vaxscope omics --analyses browser,profile,hic --track ATAC=results/toy_omics/ATAC.bw --track ChIP=results/toy_omics/ChIP.bw \
  --sites results/toy_omics/sites.csv --assembly mock --region chrDemo:0-40000 --hic results/toy_omics/demo.hic \
  --resolution 1000 --plots all --formats svg,pdf --out results/locus
```

---

## 10. 可选多组学分析与绘图

`vaxscope omics` 与模型训练完全解耦，只做探索性分子分析。完整输入格式与统计假设见 [Omics.md](Omics.md)。

- **差异**：`--paired`（gene,layer,donor,before,after）做配对差值的双侧单样本 t 检验；或 `--effects`（gene,layer,effect,p）接收上游模型结果。
- **富集**：`--sets`（module,gene），按层使用完整受测背景做单侧超几何检验并全局 BH 校正。
- **联合**：多层基因一致性描述性排序（完整交集上的 Spearman 相关；不生成合并 P 值）。
- **基因组**：`--track LABEL=local.bw`、`--sites gene,chrom,tss,strand`、`--flank`、`--bins`、`--region`、`--assembly`；`browser`/`profile` 面板。
- **Hi-C**：本地 `.hic`、`--resolution`、`--normalization NONE|<已存储权重>`；热图显示 ln(1+contact)，CSV 保留请求矩阵。
- **绘图**：`volcano`、`dot`、`scatter`、`cluster`、`browser`、`profile`、`hic`；格式 `pdf`、`png`、`svg`。程序不执行比对、peak calling、liftover 或跨研究批次校正。

---

## 11. 配套研究：验证与基准摘要

配套研究覆盖 9 个流感微阵列队列（$n = 246$，4 平台）、7 个独立 Bulk RNA-seq 队列（季节性流感、SARS-CoV-2 mRNA/腺病毒、Priorix MMR）与 6 个泛疫苗持久性队列（$n = 145$，D100–D365）。主要结果：

| 验证场景 | 队列/疫苗范围 | 任务与协议 | VaxScope 表现 |
|---|---|---|---|
| **9 项流感发现队列** | 9 个 ImmPort TIV 队列（$n = 246$，H1/H3/B） | 9 研究 LOSO RNA-only 高/低 Brier | **0.2399**（0.259 s；最低平均 Brier；Brier–耗时比较中唯一 Pareto 最优） |
| **9 项研究锚定滴度回归** | 9 个 ImmPort TIV 队列（$n = 246$，H1/H3/B） | 9 研究 LOSO MAE（`--anchor`，log₂ HAI） | **1.4615**（19/27 折优于临床，P=0.021；23/27 折优于未锚定，P=0.0011） |
| **泛疫苗持久性** | 6 种疫苗（$n = 145$：RTS,S、MPSV4、H5N1、BNT162b2、Flu CHI、Flu D7） | 留一队列（LOCO）AUROC | 未加权均值 **0.719** vs RandomForest 0.643（加权 0.647 vs 0.610；最大队列 Flu D7 0.467 vs 0.531） |
| **1 年期 MMR RNA-seq 持久性** | Priorix MMR 全血 3′ mRNA-seq（$n = 39$，D365） | 临床+RNA 兼容回归（ρ） | Measles **0.75**、Mumps **0.73**、Rubella **0.85** |
| **锁定 `n = 1` 推理审计** | 外部供体单人投影（25 次单人运行） | 零重训 `predict_bundle` 耗时 | **约 44 ms/人**（预打分；中位 44.3 ms）；**4.14 s**（原始基因锁定集打分） |

### 11.1 软件基准（9 项研究 LOSO，单线程 CPU）

| 赛道 | 流程 | 平均损失（↓） | 中位 9 折耗时 | Core 加速比 | Pareto 状态 |
|---|---|---:|---:|---:|---|
| **RNA-only 分类** | **VaxScope Core** | **0.2399**（Brier） | **0.26 s** | **1.0×** | **Brier–耗时意义下唯一 Pareto 最优（支配 10/10）** |
| RNA-only 分类 | glmnet（ENet/Logit） | 0.2417 | 2.76 s | 10.7× | 被 Core 支配 |
| RNA-only 分类 | AutoML-7（SIMON；≡ VaxScope_Best） | 0.2432 | 29.87 s | **115.4×** | 被 Core 支配 |
| RNA-only 分类 | XGBoost | 0.2468 | 9.43 s | 36.4× | 被 Core 支配 |
| RNA-only 分类 | MLP | 0.2474 | 71.60 s | **276.7×** | 被 Core 支配 |
| RNA-only 分类 | Prevalence baseline | 0.2481 | 0.001 s | — | 参考 |
| RNA-only 分类 | GBM | 0.2486 | 28.11 s | 108.6× | 被 Core 支配 |
| RNA-only 分类 | LightGBM | 0.2496 | 4.95 s | 19.1× | 被 Core 支配 |
| RNA-only 分类 | PLS（mixOmics） | 0.2500 | 2.87 s | 11.1× | 被 Core 支配 |
| RNA-only 分类 | RandomForest | 0.2505 | 54.33 s | **209.9×** | 被 Core 支配 |
| RNA-only 分类 | SVM（RBF） | 0.2521 | 4.31 s | 16.6× | 被 Core 支配 |
| RNA-only 分类 | VaxScope Consensus | 0.2569 | 4.62 s | 17.9× | 被 Core 支配 |
| RNA-only 分类 | CART | 0.2724 | 1.16 s | 4.5× | 被 Core 支配 |
| **锚定滴度回归** | **VaxScope** | **1.4615**（MAE） | **0.45 s** | **1.0×** | **MAE–耗时意义下 Pareto 最优（支配 9/10）** |
| 锚定滴度回归 | randomForest | 1.5325 | 17.74 s | **39.4×** | 被 VaxScope 支配 |
| 锚定滴度回归 | glmnet | 1.5375 | 0.22 s | 0.5× | Pareto 前沿（MAE 更高） |
| 锚定滴度回归 | AutoML-7（SIMON-style） | 1.5503 | 57.67 s | **128.2×** | 被 VaxScope 支配 |

**重要解读限制**：相对 `AutoML-7` 的配对折级 ΔBrier 为 `+0.0010`（95% CI `[−0.0051, +0.0074]`，Wilcoxon `P = 0.92`），因此相对最强 AutoML/elastic-net 的校准优势是温和而非显著的；`VaxScope Core` 平均 AUROC 为 0.5825（12 个 ML 方法中第 8），`Consensus` AUROC 0.6093 但 Brier 更高（0.2569）。`VaxScope_Best` 与 `AutoML-7 (SIMON)` 使用同一 7 家族内层 CV 搜索，故只报告一次。外部流程均采用嵌套内层 LOSO，并在每个 inner split 重新拟合预处理与 `SelectKBest`（约 57 fits/fold vs Core 2 fits/fold）。配对 bootstrap CI 与 Wilcoxon 检验见配套研究的 `server_rna_cls_software_paired_stats.csv`。

### 11.2 生物学摘要与证据边界

- 多组学审计支持**双轴**结构：早期峰值/浆母细胞–有丝分裂轴（`M8`、`S3`、`M6`、`M15`）与长期血小板/ECM 持久性轴（`M2.0`、`M2.1`、`M63`、`M140`、`M85`）。
- 在 28 个共享模块上，持久性与 D28 峰值轴近正交（Spearman ρ = −0.17，P = 0.391）；这受公共汇总表仅提供 28 个模块所限，不能替代完整约 340-BTM 检验。
- `S3` 血浆细胞表面程序在流感/MMR 与初次 COVID-19 之间的差异与跨病毒迁移悬崖相关，属于假说生成机制而非因果证明。
- 独立 scRNA-seq（7,704 个 QC 细胞；ASC 0.36%→1.59%，OR=4.42，P=2.21×10⁻⁸）、ATAC-seq（4 名供体；2,043 peaks；M8/M6/M15/S3 开放性双侧 P=2.74×10⁻⁵）与 bulk RNA 分析均与预测模型拟合解耦。

---

## 12. 可复现性、测试与环境

- **发布参考环境**：Python 3.12.2、NumPy 1.26.4、pandas 2.2.2、SciPy 1.12.0、scikit-learn 1.6.1、threadpoolctl 3.x；配套基准脚本另使用了 LightGBM 4.x 与 XGBoost 2.x。
- **防泄漏控制**：外层训练折内拟合预处理/筛选；内层 CV 的预处理与 `SelectKBest` 在每个 inner-training split 重新拟合；嵌套消融在每个外层训练折内进行，并与随机 5 模块零对照比较；功能注释在完整 module × term 网格上做全局 BH FDR。
- **测试命令**：

```bash
python -m pip install -e .
python -m pytest -q tests/
```

当前状态：`25 passed, 1 skipped`（跳过项为需要可选 `.[omics]` 依赖的多组学 browser/contact-matrix 测试）。

- **代码可用性**：GitHub `https://github.com/yuleiliu2000-gif/VaxScope`（MIT 许可）。归档版本 DOI（Zenodo）预留为 `10.5281/zenodo.XXXXXXX`，将从 v0.5.0 tagged release 铸造。
- **数据可用性**：本仓库示例只使用合成数据；配套手稿使用的公共队列 accession 列于手稿 Reporting Summary。

---

## 13. 局限与负责任使用

- VaxScope 是**科研评估框架**，不是医疗器械或个体临床决策工具。
- 预测目标是**实验室体液免疫原性**（抗体应答类别/滴度/持久性），不是感染或疾病保护效力。
- 许多连续 RNA-only 终点未能超过训练折均值基线；性能依赖队列和终点，标签阈值显著影响 AUROC。
- `n = 1` 对预打分特征很快（约 44 ms），但原始基因输入需要即时排序与打分（约 4.1 s）；跨检测平台（如 HAI → 微中和）的概率漂移需要按检测平台重新校准。
- 多组学分析为探索性、观察性结果；scRNA-seq 为 7,704 个 QC 细胞（其中 ASC 仅 65 个且存在残余单核细胞 ambient RNA），ATAC-seq 仅 4 名供体，共享持久性模块面板仅 28 个。
- 外部流程基准脚本属于研究专用脚本，未打包进 pip 包；包内 `benchmark` 比较的是内置 learner 家族。

---

## 14. 常见问题排查

- **提示命令不存在**：激活虚拟环境，或使用 `python -m vaxscope.cli --help`。
- **输出目录被占用**：始终传入新建或空 `--out` 目录。
- **模块覆盖为 0 或覆盖率低**：检查基因 ID 规范与 `coverage.csv`，确认 counts 表与模块表中的基因符号一致。
- **绘图 / bigWig / Hi-C 报错**：安装 `python -m pip install ".[omics]"`；基因组 demo 另需检查 `pyarrow`。
- **FASTQ 执行失败**：先用 `--dry-run` 检查 `run_fastq_pipeline.sh`，并确认 `fastp` 及 `salmon` 或 `STAR`/`featureCounts` 在 `PATH` 中。
- **原始基因预测缺少基因集**：在 `fit` 时传入 `--gene-sets`，或改用预打分特征表。

---

## 15. 引用与许可

若在发表工作中使用 VaxScope，请参考 [CITATION.cff](../CITATION.cff) 中的软件元数据引用。VaxScope 遵循 [MIT License](../LICENSE) 开源。
