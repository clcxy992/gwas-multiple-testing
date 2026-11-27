# GWAS 多重检验校正比较

这个生物信息学课程项目比较四条常见的 GWAS 显著性判定规则。我们对 Yengo 等（2022）的公开身高 GWAS 汇总统计使用同一套 SNP 检验，观察规则改变后选中了多少 SNP、结果在哪里重叠。随后用真值已知的模拟估计每种规则的假阳性风险和检验效能，并用块内相关近似局部连锁不平衡（LD）。 [身高 GWAS 原论文](https://pmc.ncbi.nlm.nih.gov/articles/PMC9605867/)

## 主要结果

### 真实数据中的发现数

公开欧洲祖源身高数据包含 **1,372,608 个有效 SNP 检验**。四条规则都使用这一检验族。

| 方法 | 实际原始 P 值界线 | 显著 SNP 数 | 占全部检验 |
|---|---:|---:|---:|
| 未校正 | < 0.05 | 495,788 | 36.12% |
| Bonferroni | ≤ 3.64270 × 10⁻⁸ | 114,054 | 8.31% |
| Benjamini–Hochberg（BH），q = 0.05 | ≤ 0.0139467 | 382,875 | 27.89% |
| 固定 GWAS 阈值 | < 5 × 10⁻⁸ | 116,180 | 8.46% |

固定阈值比这份数据的 Bonferroni 阈值稍宽，额外筛出 **2,126** 个 SNP，两组发现的 Jaccard 相似度为 **0.9817**。BH 比 Bonferroni 多筛出 **268,821** 个 SNP，其原始 P 值界线由这份数据的排序决定。LD 会让一个关联信号对应多个显著 SNP。真实身高数据提供的是 SNP 层面的发现集合，错误率和效能的估计来自模拟。 [发现数](results/height_discovery_counts.tsv) · [两两重叠](results/height_overlap.tsv)

![身高 GWAS Manhattan 图，含 Bonferroni 和固定阈值的局部比较](results/height_manhattan.png)

### 已知真值时的表现

下表对应混合 LD 基线。每轮模拟 100,000 个检验，其中 100 个含真实边际信号，块内检验统计量相关系数为 0.8，共重复 1,000 轮。

| 方法 | FWER | FDR | Power | 平均 TP | 平均 FP |
|---|---:|---:|---:|---:|---:|
| 未校正 | 100.0% | 98.04% | 99.86% | 99.86 | 4,994.224 |
| Bonferroni | 3.4% | 0.15% | 48.69% | 48.69 | 0.062 |
| BH | 86.9% | 5.02% | 81.05% | 81.05 | 4.470 |
| 固定 GWAS 阈值 | 0.4% | 0.02% | 32.23% | 32.23 | 0.007 |

BH 在此场景平均检出 **81.05%** 的真实边际信号。逐轮假发现比例的均值为 **5.02%**，同时有 **86.9%** 的重复出现至少一个假阳性。Bonferroni 将后一类风险降至 **3.4%**，Power 为 **48.69%**。独立全零场景下，四条规则的理论 FWER 均落在各自的 95% Wilson 区间内。 [场景汇总](results/simulation_summary.tsv) · [理论校准](results/simulation_calibration.tsv)

![七个模拟场景中的 FWER、FDR 与 Power](results/simulation_performance.png)

## 数据来源和检验族

输入为 GWAS Catalog accession **GCST90245992** 的原始 GRCh37 汇总统计 `GCST90245992_buildGRCh37.tsv`。EBI 元数据标注欧洲祖源样本量 **1,597,374**，具体 SNP 的样本量可随行变化。源文件为 **95,239,009 字节**，官方 MD5 为 `9fb7ecdc658f4067a17584efaaf6eea5`。复现时从 EBI 获取原始文件，`src/height.py` 会在读入前检查 MD5。 [EBI 下载目录](https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90245001-GCST90246000/GCST90245992/) · [发布元数据](https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90245001-GCST90246000/GCST90245992/GCST90245992_buildGRCh37.tsv-meta.yaml) · [官方校验值](https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90245001-GCST90246000/GCST90245992/md5sum.txt)

脚本纳入 1–22 号常染色体上有有效坐标、不同的两个 A/C/G/T 等位基因以及合法边际 P 值的记录。完全相同的记录去重，同一染色体、坐标及等位基因对存在冲突时则报错。此版本的全部 **1,372,608** 行均通过。399 个 P 值在源文本中为正数，读为双精度浮点数时发生下溢。它们小于所有实际判定界线，绘制 −log₁₀(P) 时使用原始十进制值。 [处理记录与软件版本](results/height_manifest.json)

## 统计方法

连续性状 GWAS 常用线性回归检验每个 SNP 的加性效应，以等位基因剂量为自变量，并按研究设计纳入协变量。本项目直接读取原研究的边际 P 值，再对同一组 P 值应用四条规则。 [PLINK 2.0 关联模型文档](https://www.cog-genomics.org/plink/2.0/assoc)

| 规则 | 如何计算 | 目标和条件 |
|---|---|---|
| 未校正 | 选取 P < 0.05 | 对有效 P 值，控制单项真零假设的误拒率，作为全项目基准。 |
| Bonferroni | 选取 P ≤ 0.05 / m，m 为检验数 | 对有效 P 值，在检验相关时仍以并集上界控制 FWER。 |
| BH | 将 P 值升序排列，取满足 P₍ₖ₎ ≤ kq / m 的最大 k，保留前 k 项 | 在独立性或特定正依赖条件下控制 FDR。真实 GWAS 的 LD 并不足以单独判定这些条件是否成立。 |
| 固定 GWAS | 选取 P < 5 × 10⁻⁸ | 源自早期对常见变异的全基因组检验负担估计，数值对应 0.05 / 1,000,000。实际 FWER 取决于检验族及依赖结构。 |

模拟中 m = 100,000，Bonferroni 界线是 5 × 10⁻⁷，固定 GWAS 线严十倍。真实身高数据的 m 超过 100 万，两条界线的相对顺序随之反转。 [BH 原论文](https://academic.oup.com/jrsssb/article/57/1/289/7035855) · [BH 依赖条件](https://doi.org/10.1214/aos/1013699998) · [全基因组检验负担估计](https://doi.org/10.1002/gepi.20303)

### 模拟设计

每轮生成 5,000 个独立块，每块 20 个双侧检验。一个 SNP 的 Z 统计量由三部分相加，即边际均值 μ、乘以 √ρ 的块共享标准正态噪声，以及乘以 √(1−ρ) 的 SNP 独立标准正态噪声。对每个统计量计算 P = 2Φ(−|Z|)。零效应 SNP 的 μ = 0，有信号 SNP 的 μ = √N × b。每轮按预设比例抽取整块作为有信号 SNP。重复编号和种子 `20261115` 共同生成随机数，同轮场景共享基底噪声与区块次序，减少比较时的随机波动。

| 场景 | 块内相关 ρ | 信号比例 | N | 标准化效应 b |
|---|---:|---:|---:|---:|
| Null independent | 0 | 0 | 10,000 | 0 |
| Null LD | 0.8 | 0 | 10,000 | 0 |
| Mixed independent | 0 | 0.1% | 10,000 | 0.05 |
| Mixed LD | 0.8 | 0.1% | 10,000 | 0.05 |
| Smaller N | 0.8 | 0.1% | 2,500 | 0.05 |
| More signals | 0.8 | 1% | 10,000 | 0.05 |
| Larger effect | 0.8 | 0.1% | 10,000 | 0.065 |

模拟直接规定每个 SNP 的边际信号真值。块结构是对局部相关的近似，结果取决于这里的相关强度、效应和信号比例。模拟中的 Power 表示边际信号检出比例，真实关联峰中的因果变异需要额外的证据来定位。

### 如何读错误率

令 FP 为一轮误拒的真零假设数，TP 为正确检出的非零信号数。

- **第一类错误率（FPR）**是 FP 除以真零假设数，再对各轮取平均。
- **FWER** 是至少出现一个 FP 的重复比例，以二项 Wilson 区间衡量蒙特卡洛不确定性。
- **FDR** 是逐轮 FP / (FP + TP) 的平均值。无发现的轮次记为 0。在全零场景，只要有发现，该轮的比例就是 1，因此 FDR 和 FWER 相同。
- **Power** 是 TP 除以信号总数的逐轮平均值。全零场景没有信号可检出，表中记为 `NA`。性能图对混合场景的 FDR 与 Power 使用均值 ± 1.96 个蒙特卡洛标准误，全零 FDR 沿用 Wilson 区间。

## 从头复现

需要 Git、Python 3.10 和约 100 MB 下载空间用于原始数据。程序实际使用 Python 3.10.10，NumPy、pandas、SciPy 和 Matplotlib 的版本固定在 [requirements.txt](requirements.txt)。以下命令在 Windows PowerShell 中运行，把新结果写入 `reproduced/` 供核对。

```powershell
git clone https://github.com/clcxy992/gwas-multiple-testing.git
cd gwas-multiple-testing
python -m venv .venv
$python = '.\.venv\Scripts\python.exe'
& $python -m pip install -r requirements.txt

New-Item -ItemType Directory -Force data | Out-Null
$url = 'https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90245001-GCST90246000/GCST90245992/GCST90245992_buildGRCh37.tsv?download=1'
curl.exe --fail --location --output data/GCST90245992_buildGRCh37.tsv $url
if ($LASTEXITCODE -ne 0) { throw 'Download from EBI failed.' }
& $python -B src/height.py --input data/GCST90245992_buildGRCh37.tsv --out reproduced
& $python -B src/simulate.py --replicates 1000 --out reproduced
& $python -B src/plot_simulation.py --out reproduced
```

在 macOS 或 Linux 上使用 `python3 -m venv .venv` 和 `.venv/bin/python`，用 `mkdir -p data` 创建下载目录，并把 `curl.exe` 换成 `curl`。单独复现模拟可直接运行后两条 Python 命令。可将模拟轮数改为 `100` 作快速检查，并将模拟与绘图的输出目录同时改为 `reproduced/pilot`。本项目 100 轮试跑约 11 秒，正式 1,000 轮约 103 秒，实际耗时随电脑变化。

复现后可核对 `height_manifest.json` 的 MD5 和 `m`、`height_discovery_counts.tsv` 的四组计数，以及 `simulation_replicates.tsv` 的 28,000 条数据。原始文件若校验失败，可先检查下载大小和 EBI 发布版本。 [正式结果目录](results/)

## 文件导航

| 文件 | 用途 |
|---|---|
| [height.py](src/height.py) | 校验并读取原始汇总统计，输出发现数、重叠表和四张实证图 |
| [thresholds.py](src/thresholds.py) | 实证和模拟共用的四条判定规则 |
| [simulate.py](src/simulate.py) | 生成七种模拟场景，记录逐轮真阳性、假阳性和检验指标 |
| [plot_simulation.py](src/plot_simulation.py) | 生成模拟性能图和全零 QQ 图 |
| [height_discoveries.png](results/height_discoveries.png) · [height_sensitivity.png](results/height_sensitivity.png) | 真实数据的发现数和阈值敏感性 |
| [height_qq.png](results/height_qq.png) · [simulation_null_qq.png](results/simulation_null_qq.png) | 真实和模拟 P 值与均匀零分布的对照。模拟图采用第 1 轮 |
| [simulation_replicates.tsv](results/simulation_replicates.tsv) | 每轮的发现数 `discoveries`、真阳性 `tp`、假阳性 `fp`、假发现比例 `fdp` 及其他指标 |
| [simulation_summary.tsv](results/simulation_summary.tsv) · [simulation_calibration.tsv](results/simulation_calibration.tsv) | 每个场景和方法的汇总估计、蒙特卡洛误差及独立全零的理论校准 |

Manhattan 图保留所有达到任一规则的点，其余点按染色体抽样。主图纵轴在 12 以内为线性刻度，以上为对数刻度。QQ 图用于查看观测 P 值与零假设下均匀分布的偏离，真实数据中的偏离可来自真实多基因信号或模型因素。 [Manhattan 图](results/height_manhattan.png) · [身高 QQ 图](results/height_qq.png)
