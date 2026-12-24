# VaxScope 0.5.0 中文使用指南

[英文首页](../README.md) · [算法说明](Methods.md) · [多组学文档](Omics.md) · [下载 ZIP](https://github.com/yuleiliu2000-gif/VaxScope/archive/refs/heads/main.zip) · [引用信息](../CITATION.cff)

**VaxScope** 是一款面向疫苗系统免疫学研究的开源 Python 命令行与算法框架，覆盖从原始 **FASTQ / 表达计数矩阵** 到 **三层免疫转录模块工程**、**多任务跨队列抗体预测（峰值高低应答分类、峰值滴度回归、长期持久性建模）**、**锁定模型单人（`n = 1`）零重训预测** 以及 **独立四层多组学机理解析** 的完整流程。

**v0.5.0 版本** 以 **纯 RNA（RNA-only）** 为主工作流，同时保留可选的基线滴度锚定（`--anchor`）与临床协变量（`--use-clinical` / `clinical__*`）兼容接口。本仓库中的所有示例均在本地生成合成数据运行，无需真实患者数据、GPU 或外部服务器。本软件仅用于科研评估，不构成个体临床建议。

<p align="center">
  <img src="images/flowchart.png" alt="VaxScope v0.5.0 流程图" width="96%">
</p>

---

## v0.5.0 核心升级

1. **端到端数据接入（`vaxscope prep`）**：支持从原始 FASTQ 样本表自动生成/运行 `fastp + salmon` 或 `STAR + featureCounts` 定量流程（paired-end 自动启用 `-p --countReadPairs`；支持 `--dry-run` 仅导出可复现脚本），并解析生成的 `quant.sf`（可选 `--tx2gene` 转录本→基因聚合）或 `featureCounts.txt` 为基因×样本矩阵；也支持直接读取计数/TPM 矩阵（`--counts`）。默认过滤 `<1 CPM` 的低表达基因，再完成 CPM 归一化与样本内秩编码。
2. **三层免疫模块工程与自动功能注释（`vaxscope.modules`）**：
   - **Tier 1**：先验血液转录模块（BTM，`module__*`）；
   - **Tier 2**：训练折内无监督单样本聚类并按跨供体共聚类亲和力锁定的模块（`sclust__SC*`）；
   - **Tier 3**：训练折内无监督多样本共表达聚类并锁定的模块（`mclust__MC*`）；
   - **簇大小与低表达控制**：complete-linkage 聚类 + 每模块硬上限 150 基因 + 低表达/低秩基因过滤，避免巨型 artifact 簇；
   - **自动注释**：基于超几何检验并在 **完整 module × term 网格**（含 0/1 基因重叠）上做全局 Benjamini–Hochberg FDR 校正（`annotate_modules`）。
3. **三轨统一引擎与 `n = 1` 便携部署（`vaxscope.engine`, `fit`, `predict`）**：
   - **Core 引擎**：L2 正则线性模型与 32 棵 ExtraTrees 的 50/50 集成，9 项研究留一验证仅需 **0.26–0.45 秒**，在 10 个已发表 ML/AutoML 外部工具对比中居于 **Pareto 最优前沿**（唯一 Pareto 最优；配对折级 Brier 差异与 95% CI 见研究基准一节）；
   - **7 家族 Best / Consensus 引擎**：涵盖线性/判别/贝叶斯/随机森林/极端随机树/梯度提升/多层感知机 7 大家族，支持内层 CV 自动选优（`best`）与多算法投票/概率共识（`consensus`）；
   - **锁定包与单人预测**：`vaxscope fit` 导出 `.pkl + .json` 锁定模型包（保存 `best_name` 与锁定基因集），`vaxscope predict` 支持对新队列或单个受试者（`n = 1`）零重训实时预测（预打分特征中位约 **44 ms/人**；原始基因表达即时排序与锁定基因集打分约 **4.1 s/人**）。
4. **严格防泄漏分组验证**：支持按 `study`、`assay_platform`、`vaccine_platform`、`virus` 整组留出及单队列 `within` 重复交叉验证，所有填补、标准化、无监督聚类和特征筛选均严格限定在训练折内完成；`best` 内层 CV 中每个 inner split 重新拟合预处理与 `SelectKBest`。
5. **独立多组学审计（`vaxscope omics`, `evidence`）**：支持配对差异分析、定向富集、多层基因一致性排序、bigWig 基因组轨道、TSS 链向开放性曲线及 `.hic` 接触热图，与预测模型完全解耦。

---

## 一、下载与安装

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

终端输出 `vaxscope 0.5.0` 即表示安装成功。如需绘图、读取 bigWig 或 `.hic` 文件，可安装附加依赖：

```bash
python -m pip install ".[omics]"
```

---

## 二、一键运行 v0.5.0 端到端合成示例

以下命令完整串联计数矩阵接入（`prep`）+ FASTQ 干跑脚本生成 $\rightarrow$ 三层模块与自动功能注释 $\rightarrow$ 6 项研究留一验证（分类与直接/锚定回归，`core`/`best`/`consensus`）$\rightarrow$ 锁定模型 `n = 1` 单人推理：

```bash
python examples/unified_v05_demo.py --out results/v05_demo \
  --plot results/v05_demo/summary.png \
  --samples-plot results/v05_demo/samples.png
```

如仅安装了基础包（未安装 Matplotlib），省略 `--plot` 参数即可。随机种子 42 的实测输出摘要：

- **数据接入**：144 名模拟受试者 $\times$ 160 基因；Tier-1 先验 BTM 覆盖通过 10/10；3 名受试者 FASTQ 干跑命令 12 条。
- **三层应答标签（High $\ge 4\times$，Low $< 2\times$，排除 $2\text{–}4\times$ 中间态）**：High = 53，Low = 54，排除中间态 = 37。
- **Tier-3 自动注释**：`MC2 -> GO:Type_I_Interferon_Signaling`（重叠 12/12，BH $q = 1.158 \times 10^{-14}$）。
- **纯 RNA 分类 6 项研究留一均值**：`baseline` AUROC 0.5000（Brier 0.2535） $\rightarrow$ `core` **0.9866**（0.0520）、`best` 0.9761（0.0535）、`consensus` **0.9892**（**0.0474**）。
- **峰值滴度回归留一 MAE**：纯 RNA 直接模式 `baseline` 1.3756 $\rightarrow$ `core` **1.0237**；可选 `--anchor` 基线锚定 `baseline` 1.0441 $\rightarrow$ `core` 0.4906、`consensus` **0.4824**（$\rho = 0.9100$）。
- **锁定 `n = 1` 单人预测（`S6_P01`，真实高应答）**：`Core P(High) = 0.6529`，`Consensus P(High) = 0.7982`，7 家族投票 **7/7**，判定 **High**（耗时 ~17 ms）。

<p align="center">
  <img src="images/example_demo_summary.png" alt="VaxScope v0.5.0 合成端到端示例结果" width="96%">
</p>
<p align="center">
  <img src="images/example_sample_predictions.png" alt="锁定模型示例样本推理结果" width="96%">
</p>

> 合成示例仅用于校验软件安装和流程完整性，不具有真实生物学含义。

---

## 三、命令行子命令与可选项总览

每次运行都必须指定 **新建或空目录** 作为 `--out`，防止覆盖已有结果。所有子命令均支持 `--help`。

| 子命令 | 功能说明 | 常用可选项 |
|---|---|---|
| `vaxscope prep` | FASTQ 样本表或计数矩阵转为标准建模表（解析 `quant.sf`/`featureCounts.txt`，paired-end 自动 `-p --countReadPairs`） | `--samples`, `--counts`, `--quantifier {salmon,star}`, `--tx2gene`, `--index`, `--gtf`, `--modules`, `--baseline-visit D0`, `--followup-visit D7`, `--min-cpm 1.0`, `--min-samples 1`, `--threads`, `--dry-run` |
| `vaxscope score` | 样本内百分位秩或配对 $\Delta$ 秩模块打分 | `--followup`, `--baseline`（可选）, `--modules`, `--min-coverage 0.6` |
| `vaxscope fit` | 拟合並导出锁定便携模型包（自动识别 `module__*`, `sclust__*`, `mclust__*`, `gene__*`；可选锁定基因集支持原始基因表达 `n=1` 推理） | `--task {classification,regression}`, `--mode {core,best,consensus,all}`, `--gene-sets <json/csv>`, `--k 10`, `--seed 42`, `--anchor <列>`（可选）, `--use-clinical`（可选） |
| `vaxscope predict` | 基于锁定模型包进行队列或单人（`n = 1`）零重训预测 | `--model <vaxscope_model.pkl>`, `--out` |
| `vaxscope rna` | 纯 RNA 连续滴度预测（跨研究留出或单队列重复 CV） | `--axis {study,assay_platform,vaccine_platform,virus,within}`, `--folds 5`, `--repeats 1`, `--k 10`, `--seed 42` |
| `vaxscope fast` | 临床 + RNA 解耦双视角快速基准（兼容模式） | `--task`, `--axis`, `--anchor <列>`, `--linear-only`, `--k 10`, `--seed 42` |
| `vaxscope benchmark` | 嵌套内层留一验证，跨模型家族与特征块对比 | `--task`, `--axis`, `--learners all\|logit,lda,nb,rf,extra,boost,mlp\|ridge,enet`, `--k 10`, `--seed 42` |
| `vaxscope demo` | 生成 6 项模拟研究（144 人）并执行嵌套分类基准 | `--axis`, `--learners`, `--k 10`, `--seed 42` |
| `vaxscope evidence` | 独立基因集超几何富集与全局 BH FDR 校正 | `--modules`, `--evidence` |
| `vaxscope omics` | 独立多组学差异、富集、联合排序、基因组轨道、TSS 曲线与 Hi-C 绘图 | `--paired`, `--effects`, `--sets`, `--analyses`, `--plots`, `--formats`, `--track`, `--sites`, `--assembly`, `--region`, `--hic`, `--resolution` |

---

## 四、常用命令行实操示例

### 1. 生成模拟数据、评估并执行锁定 `n = 1` 推理

```bash
vaxscope demo --out results/demo
vaxscope fast results/demo/synthetic.csv --out results/fast_cls
vaxscope fit results/demo/synthetic.csv --task classification --mode all --out results/bundle
head -n 2 results/demo/synthetic.csv > results/one_subject.csv
vaxscope predict results/one_subject.csv --model results/bundle/vaxscope_model.pkl --out results/pred_n1
```

### 2. 跨平台留出与配对表达矩阵回归（直接 vs 基线锚定）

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

### 3. 纯 RNA 滴度回归与多组学独立分析

```bash
python examples/rna_demo.py --out results/toy_rna
vaxscope rna results/toy_rna/training.csv --out results/toy_held_out

# FASTQ 干跑脚本导出
vaxscope prep --samples sample_sheet.csv --quantifier salmon --index /path/to/salmon_idx --dry-run --out results/fastq_plan

# 多组学示例（需安装 ".[omics]" 与 pyarrow）
python examples/omics_demo.py --out results/toy_omics --genome
vaxscope omics --paired results/toy_omics/pairs.csv --sets results/toy_omics/sets.csv \
  --analyses differential,enrichment,joint --plots volcano,dot,scatter,cluster --formats pdf,png --out results/molecular
```

---

## 五、配套研究基准与生物学发现摘要

- **软件性能基准（9 项流感研究单线程留一验证）**：
  - **纯 RNA 高/低应答分类重跑**：`VaxScope Core` 均 Brier **0.2399**、中位 9 折耗时 **0.26 秒**，在 10 个外部软件（`AutoML-7/SIMON` ≡ `VaxScope_Best`、`glmnet`、`RandomForest`、`XGBoost`、`LightGBM`、`GBM`、`SVM`、`MLP`、`CART`、`mixOmics PLS`）中为**唯一 Pareto 最优解（10/10 严格支配）**，较 `AutoML-7` 快 **115 倍**，较 `RandomForest` 快 **210 倍**，较 `MLP` 快 **277 倍**。配对折级 ΔBrier 对 `AutoML-7` 为 +0.0010（95% CI [−0.0051, +0.0074]，Wilcoxon $P = 0.92$），因此相对最强 AutoML/elastic-net 的校准优势是温和而非显著的；`Core` 平均 AUROC 0.5825（12 个 ML 方法中第 8），`Consensus` AUROC 0.6093 但 Brier 更高（0.2569）。
  - **基线锚定滴度回归**：`VaxScope` 均 MAE **1.4615**（0.45 秒），显著优于临床基线（19/27 折胜出，$P = 0.021$）与未锚定方案（23/27 折胜出，$P = 0.0011$），较 `AutoML-7` 快 **128 倍**，较 `randomForest` 快 **39 倍**。
- **双轴生物学解耦**：跨 6 种疫苗（$n = 145$，D100–D365）留一队列持久性预测平均 AUROC **0.719**（RandomForest 0.643；样本量加权 0.647 vs 0.610），一年期 MMR RNA-seq 临床+RNA 兼容回归相关性达 $\rho = 0.73\text{–}0.85$；短期峰值（第 7 天浆母细胞/有丝分裂轴 `M8/S3/M6/M15`）与长期持久性（血小板/细胞外基质轴 `M2.0/M2.1/M63/M140/M85`）在 28 个共享模块上呈近正交（Spearman $\rho=-0.17, P=0.391$，受公共汇总表仅提供 28 个模块所限）。

---

## 六、输入规范、测试与引用

- 真实科研数据与受试者级 `predictions.csv` 请妥善离线保管，勿上传公开仓库。
- 输入表为 UTF-8 编码 CSV，每人一行，每次运行固定一个结局与预测/结局时间窗（`predict_day < outcome_day`）；特征列按前缀识别（`module__*`、`sclust__*`、`mclust__*`、`gene__*`、可选 `clinical__*`）。
- 本地测试命令：

```bash
python -m pip install -e .
python -m pytest -q tests/
```

当前测试状态：`25 passed, 1 skipped`（跳过项为需要可选 `.[omics]` 依赖的多组学浏览器/接触矩阵测试）。

引用本软件请参考 [CITATION.cff](../CITATION.cff)，源码遵循 [MIT 许可证](../LICENSE)。
