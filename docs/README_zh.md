# VaxScope 中文使用指南

[English README](../README.md) · [算法说明](Methods.md) · [多组学文档](Omics.md) · [下载 ZIP](https://github.com/yuleiliu2000-gif/VaxScope/archive/refs/heads/main.zip) · [引用信息](../CITATION.cff) · [MIT License](../LICENSE)

**VaxScope** 是一个面向疫苗系统免疫学研究的开源 Python 命令行与算法框架，覆盖从**原始 FASTQ / 表达计数矩阵**到**三层免疫转录模块工程**、**多任务跨队列抗体预测**（高/低应答分类、峰值滴度回归、长期持久性建模）、**锁定模型单人（`n = 1`）零重训预测**以及**独立四层多组学机理解析**的完整流程。

**v0.5.0 版本**以**纯 RNA（RNA-only）**为主工作流，同时保留可选的基线滴度锚定（`--anchor`）与临床协变量（`--use-clinical` / `clinical__*`）兼容接口。本仓库中的所有示例都在本地生成合成数据运行，无需真实患者数据、预训练临床权重、GPU 或外部服务器。本软件仅用于科研评估，不构成个体临床建议。

<p align="center">
  <img src="images/flowchart.png" alt="VaxScope v0.5.0 流程图" width="96%">
</p>

---

## 快速开始（最简路径）

### 1）安装

```bash
# 在仓库根目录执行（Python 3.10–3.12）
python -m pip install .
# 可选：绘图 + bigWig + Hi-C 支持
python -m pip install ".[omics]"
```

### 2）一条命令运行完整合成示例

```bash
python examples/unified_v05_demo.py --out results/v05_demo \
  --plot results/v05_demo/summary.png \
  --samples-plot results/v05_demo/samples.png
```

随机种子 42 的预期控制台摘要：

```text
Prep: 144 participants x 160 genes; Tier-1 BTM pass: 10/10; FASTQ dry-run cmds: 12
3-Tier Labels: High=53, Low=54, Excluded 2-4x=37 (evaluable=True)
Top Tier-3 Module Annotation: MC2 -> GO:Type_I_Interferon_Signaling (BH q=1.158e-14)
Locked n=1 (S6_P01, true=High): Core P(High)=0.6529 | Consensus P(High)=0.7982 | Votes=7/7 | Class=High | 17.3 ms
```

本次运行的关键结果：

| 任务 | Baseline | Core | Best | Consensus |
|---|---:|---:|---:|---:|
| RNA-only 高/低应答 LOSO AUROC | 0.5000 | 0.9866 | 0.9761 | 0.9892 |
| RNA-only 高/低应答 LOSO Brier | 0.2535 | 0.0520 | 0.0535 | 0.0474 |
| 峰值滴度直接回归 MAE | 1.3756 | 1.0237 | — | — |
| 峰值滴度锚定回归 MAE（`--anchor`） | 1.0441 | 0.4906 | — | 0.4824 |

输出文件位于 `results/v05_demo/`：`summary.png`、`samples.png`、`sample_predictions.csv`、`loso_classification_summary.csv`、`loso_regression_summary.csv`、`n1_prediction.csv`、`module_annotations.csv`。

### 3）最简 CLI 流程（`demo` → `fit` → `predict`）

```bash
vaxscope demo --out results/demo
vaxscope fit results/demo/synthetic.csv --task classification --mode all --out results/bundle
head -n 2 results/demo/synthetic.csv > results/one_subject.csv
vaxscope predict results/one_subject.csv --model results/bundle/vaxscope_model.pkl --out results/pred_n1
```

预期输出：
- `demo`：`clinical` AUROC **0.4769** / Brier **0.2530**；`selected_RNA` AUROC **0.7465** / Brier **0.2121**。
- `fit`：`Saved locked classification bundle (10 features, n=144)`。
- `predict`：`core = 0.3272`、`consensus = 0.1686`、`consensus_votes_high = 0/7`、`predicted_class = Low`。

> 合成示例只用于验证安装和流程完整性，不具有真实生物学含义。使用自己的数据请看[第 6 节](#6-输入数据规范)；所有参数说明见[第 5 节](#5-完整命令行参数参考)。

---

## 目录

- [快速开始（最简路径）](#快速开始最简路径)
1. [功能总览：内置功能与可选功能](#1-功能总览内置功能与可选功能)
2. [安装](#2-安装)
3. [详细合成示例与示例图](#3-详细合成示例与示例图)
4. [核心工作流详解](#4-核心工作流详解)
5. [完整命令行参数参考](#5-完整命令行参数参考)
6. [输入数据规范](#6-输入数据规范)
7. [输出文件](#7-输出文件)
8. [Python API 与参数参考](#8-python-api-与参数参考)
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

## 3. 详细合成示例与示例图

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

## 5. 完整命令行参数参考

**全局规则**

- `vaxscope --version` 输出版本号；`vaxscope <子命令> --help` 输出帮助。
- `--out <dir>` 对所有子命令都是**必填**，且必须是**新建或空目录**；CLI 会拒绝已存在的非空目录。
- 输入为 UTF-8 编码、带表头的 CSV；每次运行每个受试者一行，`id` 必须唯一。
- `--axis` 可取 `study`、`assay_platform`、`vaccine_platform`、`virus`；`rna` 额外支持 `within`。
- `--task` 可取 `classification` 或 `regression`；`--k` 是 `SelectKBest` 保留的特征数；`--seed` 控制所有随机状态。
- 除非特别说明，需满足 `predict_day < outcome_day`，且一次运行中 `assay`、`tissue`、`endpoint`、`predict_day`、`outcome_day` 均为单值。

### 5.1 全局选项

| 参数 | 必填 | 默认值 | 含义 |
|---|---|---|---|
| `--version` | 否 | — | 输出 `vaxscope 0.5.0` 后退出（仅顶层命令）。 |
| `-h`, `--help` | 否 | — | 显示命令帮助（顶层和所有子命令均支持）。 |
| `--out <dir>` | **是**（所有子命令） | — | 输出目录；必须新建或为空。 |
| `<csv>`（位置参数） | `fit`、`predict`、`rna`、`fast`、`benchmark` **必填** | — | 输入 CSV 路径。 |

### 5.2 `vaxscope prep` — FASTQ / 计数矩阵 → 建模表

样本表需要 `id`、`sample_id`、`visit`，并包含 `r1`（FASTQ；paired-end 可加 `r2`）或与 `--counts` 对应的计数列。提供 `--counts` 可跳过比对。

| 参数 | 必填 | 默认值 | 含义 |
|---|---|---|---|
| `--samples <csv>` | **是** | — | 样本表，包含 `id,sample_id,visit` 及 FASTQ/计数元数据。 |
| `--counts <csv>` | 否 | `None` | 预计算的基因×样本 counts/TPM 矩阵；提供后跳过 FASTQ 比对。 |
| `--quantifier {salmon,star}` | 否 | `salmon` | 未提供 `--counts` 时的 FASTQ 定量后端。 |
| `--index <path>` | 否 | `None` | Salmon 或 STAR 索引目录；实际执行 FASTQ 流程时需要（dry-run 缺失时写占位符）。 |
| `--gtf <path>` | 否 | `None` | STAR/featureCounts 的基因注释 GTF；实际执行 `star` 流程时必需。 |
| `--modules <csv>` | 否 | `None` | 包含 `module,gene` 列的 CSV；会计算 Tier-1 模块评分并输出 `coverage.csv`。 |
| `--tx2gene <csv/tsv>` | 否 | `None` | 用于聚合 Salmon `quant.sf` 的转录本→基因表（仅 Salmon）；支持带列名的 CSV/TSV 或前两列。 |
| `--min-coverage <float>` | 否 | `0.6` | 模块成员基因在数据中被观察到的最低比例（配合 `--modules` 使用）。 |
| `--min-cpm <float>` | 否 | `1.0` | 低表达过滤：在不足 `--min-samples` 个样本中 CPM 低于该值的基因删除（设 `0` 关闭）。 |
| `--min-samples <int>` | 否 | `1` | 保留基因至少需要多少个样本满足 `CPM ≥ --min-cpm`。 |
| `--baseline-visit <label>` | 否 | `D0` | 配对 Δ-rank 特征的基线 visit 标签。 |
| `--followup-visit <label>` | 否 | `D7` | 随访 visit 标签；若数据只有一个 visit，则直接对该时间点打分。 |
| `--threads <int>` | 否 | `4` | 传给 `fastp`、Salmon、STAR 和 featureCounts 的线程数。 |
| `--dry-run` | 否 | 关闭 | 只写 `run_fastq_pipeline.sh` 和 `prep_plan.json`，不执行 FASTQ 命令。 |

输出：`modeling_table.csv`；可选 `counts_matrix.csv`、`coverage.csv`；FASTQ 模式下还包括 `run_fastq_pipeline.sh`、`prep_plan.json`。

### 5.3 `vaxscope score` — 独立模块打分

| 参数 | 必填 | 默认值 | 含义 |
|---|---|---|---|
| `--modules <csv>` | **是** | — | 包含 `module,gene` 的成员关系表。 |
| `--followup <csv>` | **是** | — | 随访/单时间点的参与者×基因矩阵。 |
| `--baseline <csv>` | 否 | `None` | 可选配对基线矩阵；提供后按 `followup rank − baseline rank` 打分，ID 与基因列必须完全一致。 |
| `--min-coverage <float>` | 否 | `0.6` | 模块成员基因最低观测比例。 |

输出：`scores.csv`（参与者×`module__*`）、`coverage.csv`（module/total/observed/coverage/eligible）。该路径当前只检查 coverage；如需 `min_genes` 过滤请使用 `score_gene_sets`。

### 5.4 `vaxscope fit` — 拟合并导出锁定模型包

| 参数 | 必填 | 默认值 | 含义 |
|---|---|---|---|
| `<csv>` | **是** | — | 建模表，包含 `id`（建议）、`target` 和特征列；至少有一种特征前缀：`module__*`、`sclust__*`、`mclust__*`、`gene__*`。 |
| `--task {classification,regression}` | 否 | `classification` | 任务类型；分类需同时包含两类样本。 |
| `--mode {core,best,consensus,all}` | 否 | `all` | `core` 只拟合 Core；`best` 增加 7 家族内层 CV 选优；`consensus` 增加 7 家族共识；`all` 两者都包含。 |
| `--k <int>` | 否 | `10` | `SelectKBest` 保留的特征数（超过可用特征数时自动截断）。 |
| `--seed <int>` | 否 | `42` | 树模型、模型和 inner CV 的随机种子。 |
| `--anchor <column>` | 否 | `None` | 仅回归使用：作为残差锚定的基线列（`target − anchor`）；分类任务忽略。 |
| `--use-clinical` | 否 | 关闭 | 将 `clinical__*` 列也纳入模型特征。 |
| `--gene-sets <json/csv>` | 否 | `None` | 原始基因预测的锁定基因集：JSON `{feature: [genes]}` 或 CSV `feature,genes`（基因用 `;` 分隔）。 |

输出：`vaxscope_model.pkl`（完整 bundle）和 `vaxscope_model.json`（可读元数据：选定特征、`best_name`、内层 CV 损失、锁定基因集 key、任务、seed 等）。

### 5.5 `vaxscope predict` — 队列或 `n = 1` 预测

| 参数 | 必填 | 默认值 | 含义 |
|---|---|---|---|
| `<csv>` | **是** | — | 新受试者表，包含锁定特征列；若 bundle 含锁定基因集，也可只包含原始基因列。`id` 可选（缺省用行号）；不需要 `target`。 |
| `--model <pkl>` | **是** | — | `vaxscope fit` 生成的锁定 bundle。 |
| `--out <dir>` | **是** | — | 输出目录。 |

输出 `predictions.csv` 包含 `id`、`core`、7 家族成员预测（如存在）、`consensus`、`consensus_votes_high`、`predicted_class`（分类）或中位共识（回归），以及 `best`（若 bundle 存在选定 learner）。分类概率阈值固定为 `0.5`；投票数为成员概率 `≥0.5` 的数量。

### 5.6 `vaxscope rna` — 纯 RNA 连续预测

| 参数 | 必填 | 默认值 | 含义 |
|---|---|---|---|
| `<csv>` | **是** | — | 单个终点的数据，含 `module__*` 或 `gene__*` 特征；必需列：`id`、`study`、`--axis` 列、`target`、`endpoint`、`predict_day`、`outcome_day`。 |
| `--axis {study,assay_platform,vaccine_platform,virus,within}` | 否 | `study` | 分组留出轴；`within` 为单队列内 K 折 CV（要求恰好一个 study）；其他轴至少需要 2 个组。 |
| `--folds <int>` | 否 | `5` | `--axis within` 的 CV 折数（2–20）。 |
| `--repeats <int>` | 否 | `1` | `--axis within` 的重复 CV 次数（1–20）；非 `within` 时 `>1` 会报错。 |
| `--k <int>` | 否 | `10` | 每折 `SelectKBest(f_regression)` 选择的 Top-k 特征数。 |
| `--seed <int>` | 否 | `42` | 随机种子（也用于每次 repeat 的偏移）。 |

输出：`predictions.csv`、`by_fold.csv`、`selected.csv`、`benchmark.csv`、`run.json`。基线模型：`mean`、`ridge_all`、`forest`、`ridge_top`、`vaxscope_rna`。

### 5.7 `vaxscope fast` — 临床+RNA 双视角兼容基准

| 参数 | 必填 | 默认值 | 含义 |
|---|---|---|---|
| `<csv>` | **是** | — | 输入表需同时包含 `clinical__*` 和 `module__*`，并满足 `core.check` 的元数据列：`id`、`study`、`--axis` 列、`target`、`endpoint`、`label_source`、`predict_day`、`outcome_day`、`assay`、`tissue`。 |
| `--task {classification,regression}` | 否 | `classification` | 任务类型。 |
| `--axis` | 否 | `study` | 分组留出轴（`study`、`assay_platform`、`vaccine_platform`、`virus`）。 |
| `--linear-only` | 否 | 关闭 | 禁用 ExtraTrees，两个视图都只用线性模型。 |
| `--anchor <column>` | 否 | `None` | 仅回归：基线锚定列；分类时使用会报错。 |
| `--k <int>` | 否 | `10` | 每折保留的 Top-k 特征数。 |
| `--seed <int>` | 否 | `42` | 随机种子。 |

输出：`benchmark.csv`、`by_group.csv`、`predictions.csv`、`timing_and_modules.csv`、`run.json`；模型为 `clinical`、`joint`（临床+RNA 特征）和 `blend`（两者等权平均）。

### 5.8 `vaxscope benchmark` — 嵌套内层留一 learner 比较

| 参数 | 必填 | 默认值 | 含义 |
|---|---|---|---|
| `<csv>` | **是** | — | 表需包含 `clinical__*`，以及 `module__*`、`gene__*`、`cell__*` 中至少一种；可选 `ref__*`（至多 1 个）和 `panel__*`（若存在必须恰好 12 个）；同时需要与 `fast` 相同的元数据列。 |
| `--task {classification,regression}` | 否 | `classification` | 任务类型。 |
| `--axis` | 否 | `study` | 分组留出轴。 |
| `--learners <list>` | 否 | `all` | `all` 或逗号分隔的名称。分类：`logit,lda,nb,rf,extra,boost,mlp`；回归：`ridge,enet,svr,rf,extra,boost,mlp`。未知名称会报错并列出可用 learner。 |
| `--k <int>` | 否 | `10` | 每折保留的 Top-k 特征数。 |
| `--seed <int>` | 否 | `42` | 随机种子。 |

输出包括 `benchmark.csv`、`by_group.csv`、`predictions.csv`、`choices.csv`、`module_selection.csv`、`module_frequency.csv`、`warnings.csv`、`run.json`。

### 5.9 `vaxscope demo` — 合成基准

| 参数 | 必填 | 默认值 | 含义 |
|---|---|---|---|
| `--axis` | 否 | `study` | 合成 6 研究数据的留出轴。 |
| `--learners <list>` | 否 | `logit,lda` | 合成基准使用的 learner 子集。 |
| `--k <int>` | 否 | `10` | 每折保留的 Top-k 特征数。 |
| `--seed <int>` | 否 | `42` | 随机种子。 |

输出 `synthetic.csv` 及基准结果；`demo` 不接受输入 CSV。

### 5.10 `vaxscope evidence` — 基因集重叠富集

| 参数 | 必填 | 默认值 | 含义 |
|---|---|---|---|
| `--modules <csv>` | **是** | — | 包含 `module,gene` 的成员关系表。 |
| `--evidence <csv>` | **是** | — | 包含 `modality,contrast,gene,hit` 的表；每个 `modality × contrast` 必须同时包含命中基因（`hit=1`）和完整背景（`hit=0`）；只给命中基因的表会被拒绝。 |

输出：`enrichment.csv`（逐对比的超几何检验与全局 BH FDR）。

### 5.11 `vaxscope omics` — 可选多组学分析与绘图

| 参数 | 必填 | 默认值 | 含义 |
|---|---|---|---|
| `--analyses <list>` | **是** | — | 逗号分隔子集：`differential,enrichment,joint,profile,browser,hic`。 |
| `--plots <list>` | 否 | `none` | `none`、`all` 或逗号分隔的激活面板：`volcano,dot,scatter,cluster,browser,profile,hic`；面板必须对应激活的分析。 |
| `--formats <list>` | 否 | `pdf` | 逗号分隔输出格式：`pdf,png,svg`。 |
| `--paired <csv>` | 分子分析需与 `--effects` 二选一 | `None` | `gene,layer,donor,before,after`；每个基因/层至少 3 个独立供体且差值有变化；对配对差值做双侧单样本 t 检验。 |
| `--effects <csv>` | 分子分析需与 `--paired` 二选一 | `None` | `gene,layer,effect,p`；接收上游模型预计算效应；与 `--paired` 互斥。 |
| `--sets <csv>` | `enrichment` **必需**；`joint` 可选 | `None` | `module,gene` 基因集，用于富集及可选的 joint 高亮/聚类。 |
| `--alpha <float>` | 否 | `0.05` | FDR/方向显著性阈值；必须在 0 与 1 之间。 |
| `--top <int>` | 否 | `20` | dot/joint/cluster 结果展示或选择的基因/行数上限；2–100。 |
| `--track <LABEL=file.bw>` | `browser`/`profile` 需要 | `[]` | 可重复的 label=本地 bigWig 轨道（最多 8 个；label 以字母开头）。 |
| `--sites <csv>` | `profile` 需要 | `None` | `gene,chrom,tss,strand`，TSS 为 0-based，strand 为 `+`/`-`。 |
| `--flank <int>` | 否 | `2000` | TSS 两侧各取多少碱基作为 profile 窗口。 |
| `--bins <int>` | 否 | `80` | profile 分箱数；2–5000。 |
| `--region <chr:start-end>` | `browser` 需要 | `None` | 0-based、半开区间坐标。 |
| `--assembly <name>` | 请求 `browser`/`profile`/`hic` 时 **必填** | `None` | 所有位置输入的共享基因组版本名称。 |
| `--hic <path>` | `hic` 需要 | `None` | 本地 `.hic` 接触矩阵文件。 |
| `--resolution <int>` | 否 | `5000` | 已存储的 Hi-C 分辨率（bp）。 |
| `--normalization <name>` | 否 | `NONE` | `NONE` 表示原始计数，或已存储的归一化名称（如 `KR`）。 |

输出随分析组合变化：`effects.csv`、`enrichment.csv`、`correlations.csv`、`joint.csv`、`cluster.csv`、`browser.csv`、`profiles.csv`、`profile_mean.csv`、接触矩阵和所请求的图件，以及 `run.json`。输入假设与统计注意事项见 [Omics.md](Omics.md)。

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

## 8. Python API 与参数参考

CLI 是这些函数的轻量封装；需要调整 CLI 未暴露的模块发现或标签阈值时，可直接使用 Python API。

### 8.1 模块与基因集函数（`vaxscope.modules`）

#### `score_gene_sets(rank_mat, gene_sets, prefix="module__", min_genes=5, min_coverage=0.6)`

| 参数 | 默认值 | 含义 |
|---|---:|---|
| `rank_mat` | 必填 | 参与者×基因的样本内秩或 Δ-rank 矩阵。 |
| `gene_sets` | 必填 | `{name: [genes]}` 映射（可由 `load_gmt` 读取）。 |
| `prefix` | `"module__"` | 输出列前缀。 |
| `min_genes` | `5` | 至少观察到多少成员基因才可打分。 |
| `min_coverage` | `0.6` | 观测到的成员基因占原始集合的最低比例。 |

返回 `(scored_df, qc_df)`，其中 `qc_df` 列为 `module,total,observed,coverage,eligible`。

#### `fit_single_sample_modules(train_rank, train_base_rank=None, max_genes=1000, per_sample_k=8, n_modules=16, min_genes=5, seed=42, max_cluster_size=150, min_mean_rank=0.05)`

| 参数 | 默认值 | 含义 |
|---|---:|---|
| `train_rank` | 必填 | 训练折参与者×基因秩矩阵（随访或单时间点）。 |
| `train_base_rank` | `None` | 可选基线秩矩阵；提供时每个样本按 `(rank_D0, Δrank)` 聚类。 |
| `max_genes` | `1000` | 每个训练折最多保留的候选基因数。 |
| `per_sample_k` | `8` | 每个样本的 KMeans 簇数；实际 `k = max(2, min(per_sample_k, n_genes // 5))`。 |
| `n_modules` | `16` | 目标锁定共享模块数。 |
| `min_genes` | `5` | 模块最小基因数；更小的簇丢弃。 |
| `seed` | `42` | 随机种子；第 `i` 个样本使用 `seed + i`。 |
| `max_cluster_size` | `150` | 单模块基因数硬上限；超大簇递归拆分。 |
| `min_mean_rank` | `0.05` | 候选基因平均秩下限。 |

候选基因辅助函数默认参数：`max_genes=1200`（内部默认；`fit_*` 调用时传 `1000`）、`min_std=1e-8`、`min_mean_rank=0.05`。要求候选基因数 ≥ `max(15, min_genes*2)`，聚类至少需要 `max(2, min_genes)` 个基因。

#### `fit_multi_sample_modules(train_rank, max_genes=1000, n_modules=16, min_genes=5, max_cluster_size=150, min_mean_rank=0.05)`

| 参数 | 默认值 | 含义 |
|---|---:|---|
| `train_rank` | 必填 | 训练折参与者×基因秩矩阵。 |
| `max_genes` | `1000` | 候选基因上限。 |
| `n_modules` | `16` | 目标模块数。 |
| `min_genes` | `5` | 模块最小基因数。 |
| `max_cluster_size` | `150` | 单模块硬上限。 |
| `min_mean_rank` | `0.05` | 低秩基因过滤阈值。 |

在 Pearson 相关距离（`1 − r`）上使用 complete-linkage 层次聚类；要求训练样本 ≥4 且候选基因 ≥ `max(15, min_genes*2)`。

#### `single_sample_cluster_assignments(sample_profiles, n_clusters=8, seed=42)`

| 参数 | 默认值 | 含义 |
|---|---:|---|
| `sample_profiles` | 必填 | 形状 `(n_genes, d)`；`d=1` 单时间点，`d=2` 配对 `(rank_D0, Δrank)`。 |
| `n_clusters` | `8` | 请求簇数；会被限制为 `max(2, min(n_clusters, n_genes // 5))`。 |
| `seed` | `42` | KMeans 随机种子。 |

#### `annotate_modules(modules, reference_sets, universe, min_overlap=2, top_n=3)`

| 参数 | 默认值 | 含义 |
|---|---:|---|
| `modules` | 必填 | `{module_name: genes}`。 |
| `reference_sets` | 必填 | `{term: genes}`（GO/Reactome/BTM）；在 universe 中少于 3 个基因的条目会被跳过。 |
| `universe` | 必填 | 完整受测基因背景。 |
| `min_overlap` | `2` | 全局 BH 校正后报告的最小重叠基因数（BH 在完整 module×term 网格上计算）。 |
| `top_n` | `3` | 每个模块最多报告的条目数。 |

#### `load_gmt(path)`

将标准 GMT 文件解析为 `{set_name: set(genes)}`。

### 8.2 引擎与模型包函数（`vaxscope.engine`）

#### `make_response_labels(pre_titre, post_titre, high_fold=4.0, low_fold=2.0, already_log2=False, floor=None, min_per_class=5)`

| 参数 | 默认值 | 含义 |
|---|---:|---|
| `pre_titre`, `post_titre` | 必填 | 配对滴度，数值型 Series。 |
| `high_fold` | `4.0` | 高应答阈值（倍数变化 ≥ `high_fold`）。 |
| `low_fold` | `2.0` | 低应答阈值（倍数变化 < `low_fold`）。 |
| `already_log2` | `False` | 为 True 时输入是 log₂ 滴度，用差值计算倍数变化；否则用比值。 |
| `floor` | `None` | 计算 log 比值前对 pre/post 滴度的可选下限截断值。 |
| `min_per_class` | `5` | 判定 `evaluable=True` 所需的高/低两类最小样本数。 |

返回 `(labels, summary)`；labels 为 `1.0` High、`0.0` Low、`NaN` 排除；summary 包含 `n_valid`、`n_high`、`n_low`、`n_excluded_mid`、`evaluable`、`reason`。

#### `learner_pool(task, seed=42)`

返回 7 家族模型库：分类 `logit, lda, nb, rf, extra, boost, mlp`；回归 `ridge, enet, svr, rf, extra, boost, mlp`。

#### `compute_metrics(y_true, y_pred, task)` / `expected_calibration_error(y_true, y_prob, n_bins=5)`

计算任务指标 / 分箱期望校准误差（仅分类概率）。

#### `fit_predict_engines(xtr, ytr, xte, task="classification", k=10, seed=42, learners=None, vote_threshold=4, anchor_tr=None, anchor_te=None, inner_groups=None)`

| 参数 | 默认值 | 含义 |
|---|---:|---|
| `xtr`, `ytr`, `xte` | 必填 | 训练特征/目标与留出特征。 |
| `task` | `"classification"` | `classification` 或 `regression`。 |
| `k` | `10` | `SelectKBest` 保留的 Top-k 特征数。 |
| `seed` | `42` | 随机种子。 |
| `learners` | `None` | `None` 表示全部 7 家族，也可传子集列表。 |
| `vote_threshold` | `4` | 共识 High 投票所需的 `≥0.5` 成员概率数量。 |
| `anchor_tr`, `anchor_te` | `None` | 基线数组；回归时两者均提供则拟合 `y − anchor` 并加回基线。 |
| `inner_groups` | `None` | 用于 `best` 内层 CV 分组留出的可选分组标签。 |

返回 `(preds_dict, kept_feature_indices, best_name, mean_inner_loss)`。

#### `fit_bundle(frame, task="classification", k=10, seed=42, mode="core", anchor_col=None, use_clinical=False, feature_prefixes=("module__","sclust__","mclust__","gene__"), locked_gene_sets=None, inner_groups=None, locked_gene_set_min_genes=5, locked_gene_set_min_coverage=0.6)`

| 参数 | 默认值 | 含义 |
|---|---:|---|
| `frame` | 必填 | 建模表；需要 `target` 和合法特征列。 |
| `task` | `"classification"` | `classification` 或 `regression`。 |
| `k` | `10` | 保留在 bundle 中的 Top-k 特征数。 |
| `seed` | `42` | 随机种子。 |
| `mode` | `"core"`（**API 默认**；CLI 默认 `all`） | `core`、`best`、`consensus` 或 `all`。 |
| `anchor_col` | `None` | 回归残差锚定的基线列。 |
| `use_clinical` | `False` | 是否纳入 `clinical__*` 列。 |
| `feature_prefixes` | `("module__","sclust__","mclust__","gene__")` | 识别为 RNA 特征的前缀。 |
| `locked_gene_sets` | `None` | 原始基因打分用的 `{feature: [genes]}` 映射。 |
| `inner_groups` | `None` | 内层 CV 的分组标签。 |
| `locked_gene_set_min_genes` | `5` | 原始基因锁定集至少匹配的基因数。 |
| `locked_gene_set_min_coverage` | `0.6` | 原始基因锁定集最低匹配比例。 |

返回 bundle 字典；用 `save_bundle(bundle, "vaxscope_model.pkl")` 写出 `.pkl` + `.json`。

#### `predict_bundle(bundle, frame)`

没有可调阈值参数：使用锁定的转换/选择器/模型、固定概率阈值 `0.5` 以及 bundle 中保存的锁定基因集阈值。支持预打分特征或原始基因列（存在锁定基因集时）。返回逐受试者预测 DataFrame（如包含家族成员则一并输出）。

#### `save_bundle(bundle, path)`、`load_bundle(path)`、`load_gene_sets_file(path)`

`save_bundle` 写 pickle 与 JSON 清单；`load_gene_sets_file` 支持 `.json`（`{feature: [genes]}`）或 `.csv`（`feature,genes`，基因用 `;` 分隔）。

### 8.3 预处理辅助函数（`vaxscope.prep`）

- `load_tx2gene(path)`：读取 CSV/TSV 映射；识别 `transcript/transcript_id/tx/tx_id/name` 与 `gene/gene_id/gene_name/symbol`，否则按前两列处理。
- `parse_salmon_quant(quant_dir, sample_ids=None, tx2gene=None, abundance="NumReads")`：读取 `quant/<sample>/quant.sf`；`abundance` 可为 `NumReads` 或 `TPM`；可选 `tx2gene` 聚合。
- `parse_featurecounts(path, sample_ids=None)`：解析 `featureCounts.txt`（跳过注释/注释列，保留指定样本）。
- `counts_to_table(counts, sheet, modules_df=None, baseline_visit="D0", followup_visit="D7", min_coverage=0.6, min_cpm=1.0, min_samples=1)`：返回 `(modeling_table, coverage_qc)`，完成过滤、CPM 归一化、rank/Δ-rank 编码及可选模块打分。
- `build_fastq_commands(sheet, out, quantifier, index, gtf, threads)`：根据样本表生成 `fastp`/`salmon`/`STAR`/`featureCounts` 命令列表；`quantifier` 为 `salmon` 或 `star`；`index`/`gtf` 可为 `None`（dry-run 模式下写占位符）。

### 8.4 生物学辅助函数（`vaxscope.biology`）

- `score(before, after, modules, min_coverage=0.6)`：样本内秩（或配对秩差，若提供 `before`）模块打分；只检查 coverage。
- `enrich(modules, evidence)`：超几何富集，要求 `modality,contrast,gene,hit` 且包含完整背景（`hit=0` 行）；全局 BH 校正。

### 8.5 基准辅助函数

- `core.run(d, out, axis="study", task="classification", learners="all", k=10, seed=42)`：`vaxscope benchmark`/`demo` 使用的嵌套临床/RNA 基准；`d` 需要 `clinical__*` 及至少一种 RNA 特征家族；`learners="all"` 或逗号分隔名称；输出 `benchmark.csv`、`by_group.csv`、`predictions.csv`、`choices.csv`、`module_selection.csv`、`module_frequency.csv`、`warnings.csv`、`run.json`。
- `fast.evaluate(d, out, axis="study", task="classification", k=10, seed=42, trees=True, anchor=None)`：`vaxscope fast` 使用的 `clinical`/`joint`/`blend` 双视角基准；`trees=False` 对应 `--linear-only`；`anchor` 仅用于回归的基线列。
- `rna.evaluate(frame, axis="study", folds=5, repeats=1, k=10, seed=42)`：纯 RNA 连续预测评估；`folds`（2–20）和 `repeats`（1–20）仅在 `axis="within"` 时生效；返回 `(predictions, metrics, selected_features)` 三个 DataFrame。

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
