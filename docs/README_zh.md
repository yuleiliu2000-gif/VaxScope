# VaxScope 0.4.0 中文使用指南

[英文首页](../README.md) · [下载 ZIP](https://github.com/yuleiliu2000-gif/VaxScope/archive/refs/heads/main.zip) · [算法说明](Methods.md) · [引用信息](../CITATION.cff)

VaxScope 是一款用于疫苗抗体应答研究的 Python 命令行工具，可用 bulk RNA 表达或血液转录模块预测后续抗体滴度。软件会轮流留出整项研究或指定分组，并输出每组的预测误差和逐人预测记录。使用者需要提供已知结局。软件不含临床预训练模型。

## 用 bulk RNA 预测抗体滴度

输入为一人一行，每次分析只包含一种终点。保留 `id,study,endpoint,predict_day,outcome_day,target` 与 `module__` 或 `gene__` 特征列。滴度可先按方案转为 log₂。直接输入表达时需要统一特征与单位。对单时间点表达评分时只给 `--followup`，成对分析时再给 `--baseline`。用参与者 ID 将分数与滴度表合并。

这两条命令可直接运行合成表达与滴度的完整示例。

```bash
python examples/rna_demo.py --out toy_rna
vaxscope rna toy_rna/training.csv --out toy_held_out
```

使用自己的文件时可运行以下命令。

```bash
vaxscope score --followup day7.csv --modules membership.csv --out day7_scores
vaxscope rna joined.csv --out held_studies
vaxscope rna single_cohort.csv --axis within --folds 5 --repeats 5 --out internal_cv
```

`rna` 只使用表达和转录模块。缺失值填补、标准化和特征筛选在训练折内完成。比较对象包括训练折均值、岭回归及随机森林。可查看逐人折外预测、误差及入选特征。单队列重复交叉验证与留整项研究的评估分开解释。

## 一、下载与安装

建议使用 Python 3.10–3.12。可以用 Git 下载，也可以点击上方的 ZIP 链接，解压后进入包含 `pyproject.toml` 的目录。下载 ZIP 的用户跳过下面各段前两行。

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

显示 `vaxscope 0.4.0` 即安装成功。pip 会安装 NumPy、pandas、SciPy、scikit-learn 和 threadpoolctl。首次安装通常需要联网。运行示例无需服务器、GPU 或真实样本。

以下命令按顺序在项目根目录执行。**每次运行都要选择新的或空的输出目录**。如需重跑，请同步更改后续命令所引用的文件路径。示例合成数据仅供测试，模块编号无生物学含义。

## 可选多组学分析和绘图

安装基础包即可生成配对差异、富集及联合分析表。绘图、bigWig 和本地 .hic 文件需要附加依赖。以下示例使用合成数据，建议在 macOS 或 Linux 上用 Python 3.12 运行。生成示例 .hic 时还需 PyArrow。

```bash
python -m pip install ".[omics]" "pyarrow>=19,<23"
python examples/omics_demo.py --out toy --genome
vaxscope omics --paired toy/pairs.csv --sets toy/sets.csv --analyses differential,enrichment,joint --plots volcano,dot,scatter,cluster --formats pdf,png --out molecular
vaxscope omics --analyses browser,profile,hic --track ATAC=toy/ATAC.bw --track ChIP=toy/ChIP.bw --sites toy/sites.csv --assembly mock --region chrDemo:0-40000 --hic toy/demo.hic --resolution 1000 --plots all --formats svg,pdf --out locus
```

用 `--analyses` 选任务，用 `--plots` 独立选图。默认只生成表格和参数记录。仅做差异分析时运行 `vaxscope omics --paired toy/pairs.csv --analyses differential --out effects_only`。基础安装生成示例时请省略 `--genome`。

| 分析 | 图形 | 输入及结果 |
|---|---|---|
| differential | volcano 火山图 | `--paired` 输入 gene,layer,donor,before,after 或 `--effects` 输入 gene,layer,effect,p，输出 effects.csv |
| enrichment | dot 富集点图 | `--sets` 输入 module,gene。按层内受测基因作为背景，对上调、下调分别检验，输出 enrichment.csv |
| joint | scatter 联合散点、cluster 聚类热图 | 按基因名取所有层的交集，输出 joint.csv、correlations.csv、cluster.csv |
| browser | browser 浏览器轨道 | 每个 `--track` 给出名称和 bigWig 文件，输出 browser.csv |
| profile | profile 开放性曲线和热图 | `--sites` 输入 gene,chrom,tss,strand。负链反向，输出 profiles.csv 和 profile_mean.csv |
| hic | hic 接触热图 | `--hic` 输入本地文件。区间两端按分辨率对齐，默认原始计数，可用 `--normalization KR` 读取文件内已有的归一化数据 |

基因组坐标采用从 0 开始、左闭右开区间。请确保基因注释、bigWig 和 Hi-C 来自相同参考基因组。配对输入须预先完成标准化，不能直接把原始计数当作连续信号。多组学候选排序是探索性结果。细胞系参考轨道不能证明接种后发生了染色质调控。详细方法见 [Omics.md](Omics.md)。

## 二、用两条命令完成分类评估

```bash
vaxscope demo --out results/demo
vaxscope fast results/demo/synthetic.csv --out results/classification
```

第一条命令生成 6 项模拟研究、144 名模拟参与者的数据，并用逻辑回归和线性判别分析完成嵌套验证。第二条命令用固定模型逐项留出研究。打开 `results/classification/benchmark.csv`，可看到以下三种结果。表中为随机种子 42 的一次示例运行，依赖版本可能导致末位差异。

| 模型 | 输入或组合方式 | AUROC ↑ | Brier ↓ |
|---|---|---:|---:|
| clinical | 仅临床变量 | 0.4711 | 0.2523 |
| joint | 临床变量加训练折选出的模块 | 0.7384 | 0.2198 |
| blend | 以上两种模型的预测等权平均 | 0.7269 | 0.2335 |

AUROC 衡量区分能力，Brier 分数衡量预测概率与真实标签的均方误差。每个留出组在汇总时权重相同。可打开 `by_group.csv` 确认提升是否集中在个别研究。

## 三、跨平台比较模型

```bash
vaxscope benchmark results/demo/synthetic.csv --axis assay_platform --learners logit,lda --out results/platform
```

此例有两个平台。每轮留出一个平台，训练集排除该平台涉及的全部研究。随后在训练集内部按研究留一，比较分类的 Brier 分数或回归的 MAE。在 `choices.csv` 中查看每轮选出的模型，在 `benchmark.csv` 中比较 `clinical` 与 `selected_RNA`。

| 参数 | 可选值或默认值 |
|---|---|
| `--axis` | 默认按 `study` 留出，也支持 `assay_platform`、`vaccine_platform`、`virus` |
| `--task` | 默认 `classification`，连续结局用 `regression` |
| `--k`、`--seed` | 默认每折最多选 10 个模块，随机种子为 42 |
| `benchmark --learners` | 默认为 `all`。分类可选 `logit,lda,nb,rf,extra,boost,mlp`，回归可选 `ridge,enet`。子集用英文逗号连接，中间不加空格 |

## 四、从配对表达矩阵到回归预测

### 生成输入并计算模块分数

```bash
python examples/prepare.py results/demo/synthetic.csv --out results/input
vaxscope score --baseline results/input/d0.csv --followup results/input/d7.csv --modules results/input/modules.csv --out results/btm
python examples/join_scores.py results/input/participants.csv results/btm/scores.csv --out results/regression.csv
```

[prepare.py](../examples/prepare.py) 根据内置合成数据生成以下文件。实际分析可直接准备同格式文件，跳过第一条命令。

| 文件 | 格式 |
|---|---|
| `d0.csv`、`d7.csv` | 首列为 `id`，其余每列一个基因。两表的参与者集合和基因集合必须相同，表达值须为有限数值。 |
| `modules.csv` | 两列 `module,gene`，每行表示一个模块和一个成员基因的对应关系。研究数据需自备模块定义。 |
| `participants.csv` | 每人一行，包含临床特征、分组、时间和结局，字段见下表。 |
| `evidence.csv` | 每行一个受检基因，按检测类型和比较条件区分，供第五节使用。 |

`score` 在每份样本内部计算基因的百分位秩，取随访减去基线的秩差，再对每个模块实际测到的基因取均值。先查看 `coverage.csv`，覆盖率达到 `--min-coverage 0.6` 的模块才进入 `scores.csv`。本例保留 6 个模块。[join_scores.py](../examples/join_scores.py) 按 `id` 一对一合并，会拒绝重复编号、样本集合不一致、同名字段和覆盖已有文件。

### 比较直接回归、基线锚定与线性模式

```bash
vaxscope fast results/regression.csv --task regression --out results/direct
vaxscope fast results/regression.csv --task regression --anchor clinical__baseline --out results/anchor
vaxscope fast results/regression.csv --task regression --anchor clinical__baseline --linear-only --out results/linear
```

- 直接回归预测目标值。基线锚定先预测目标值与基线的差，再加回该参与者的基线。
- 锚定列须在预测时已知、数值完整，并与结局使用相同单位和变换。禁止将目标列或未来信息作为锚定值。应在留出评估前确定模式。
- `--linear-only` 关闭两套模型中的 ExtraTrees。比较三个目录的 `benchmark.csv`，MAE 和 RMSE 越小越好。本例 `blend` 的 MAE 依次约为 0.3313、0.2772 和 0.2758，仅用于核对流程。

## 五、独立基因集富集分析

```bash
vaxscope evidence --modules results/input/modules.csv --evidence results/input/evidence.csv --out results/evidence
```

输入表包含 `modality,contrast,gene,hit`。每个检测类型和比较条件下，每个受检基因只能出现一次。命中填 1，其余背景基因填 0。只提供命中基因会被拒绝。原始测序文件需先处理成基因级结果表。

打开 `enrichment.csv`。示例中 24 个基因有 5 个命中，模块 A 的 4 个成员中有 3 个命中。单侧超几何检验 P 约为 0.0184，对本次全部有效检验进行 Benjamini–Hochberg 校正后 q 约为 0.1101，未达到 0.05 阈值。

## 六、换成自己的数据

按 `results/demo/synthetic.csv` 或 `results/regression.csv` 的结构准备 UTF-8 CSV。每次分析固定一个结局、一套检测和一个时间窗。多个毒株请分表评估。

| 字段 | 要求 |
|---|---|
| `id`、`study` | 参与者全局唯一编号、独立研究编号 |
| 分组列 | 修改 `--axis` 时补充同名字段 |
| `assay`、`tissue`、`endpoint` | 每列在同一次运行中只能有一个值 |
| `predict_day`、`outcome_day` | 每列取固定数值，预测日早于结局日 |
| `label_source`、`target` | 实测填 `measured`，模拟填 `synthetic`。分类同时包含 0 和 1，回归提供有限数值 |
| `clinical__*` | 至少一列预测时可用的数值型临床变量 |
| `module__*` | `fast` 至少需要一列模块分数 |
| 其他特征 | `benchmark` 至少需要 `module__*`、`gene__*`、`cell__*` 中的一类，可增加一列 `ref__*` 或恰好 12 列 `panel__*` 作为对照 |

至少需要两个留出组。每次排除测试组涉及的研究后，训练集至少保留两项独立研究，因此按研究留一时总计至少需要三项研究。内层训练集至少四人，结局存在变异，分类时每类至少两人。两种评估命令都会检查这些条件。

## 七、输出、排错与引用

- `predictions.csv` 包含参与者编号、真实结局和留出预测，须与真实输入一起妥善保管。不要上传至公开仓库。
- `rna` 的 `benchmark.csv` 另含 `ranking_auc`。它用连续预测值区分高于和低于中位滴度的参与者，中位值本身不计入，重复预测按参与者平均。随机排序的 AUC 为 0.5。这是连续模型的排序摘要，不是另训的分类器。
- `run.json` 记录软件版本、分组和参数。`fast` 的 `timing_and_modules.csv` 记录每折运行时间和入选模块。
- `benchmark` 的 `module_selection.csv` 和 `module_frequency.csv` 分别记录各折模块与选择频率，拟合警告见 `warnings.csv`。
- 找不到命令时，确认虚拟环境已激活，或运行 `python -m vaxscope.cli --help`。模块缺失时先核对基因命名和覆盖率。分组失败时检查每个训练折的研究数和类别分布。
- 运行 `python -m unittest discover -s tests -v` 检查本机安装。引用软件请使用 [CITATION.cff](../CITATION.cff)。代码采用 [MIT 许可证](../LICENSE)。

合成示例用于验证软件。论文中的参与者数据、完整研究模块集、外部软件对照流程和制图源表未随软件发布。
