# VaxScope 中文使用说明（v0.2.0）

**面向跨队列人类疫苗抗体应答预测、长期持久性建模与多组学机制验证的防泄露亚秒级计算框架。**

## 快速安装与三步试用

推荐 Python 3.10–3.12：

```bash
git clone https://github.com/yuleiliu2000-gif/VaxScope.git
cd VaxScope
python -m venv .venv
source .venv/bin/activate
python -m pip install .
vaxscope --version
```

运行合成数据验证与单元测试：

```bash
python -m unittest discover -s tests -v
vaxscope demo --out results/demo
vaxscope fast results/demo/synthetic.csv --task classification --out results/fast_cls
```

## 核心命令说明

- **基线锚定定量滴度回归（适合存在连续既往免疫基线的队列，如季节性流感 HAI）**：
  ```bash
  vaxscope fast measured.csv --task regression --anchor clinical__base --out results/titre_anchored
  ```
- **直接定量回归（适合初免/检测下限或上限截断队列，如初免新冠 mRNA 或 MMR IgG）**：
  ```bash
  vaxscope fast measured.csv --task regression --out results/titre_direct
  ```
- **样本内 BTM 秩差特征提取（无需跨队列 ComBat 批次校正）**：
  ```bash
  vaxscope score --baseline d0.csv --followup d7.csv --modules modules.csv --out results/btm
  ```
- **7 算法嵌套留出基准与多组学富集审计**：
  ```bash
  vaxscope benchmark measured.csv --axis study --learners all --out results/bench
  vaxscope evidence --modules modules.csv --evidence evidence.csv --out results/multiomics
  ```

> **注意**：请勿将 `vaxscope demo` 合成数据结果用于科研报告；含受试者级数据的输入表与 `predictions.csv` 请妥善保存在代码仓库之外。本软件包采用 MIT 开源协议（见根目录 `LICENSE`）。
