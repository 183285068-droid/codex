# 肝细胞癌增殖型巨噬细胞 PGAM5、ALCAM 与 T 细胞 CD6

[矢量图](PGAM5_ALCAM_CD6.pdf) · [样本明细](matched.csv) · [共表达表](coexpression.csv) · [关联分析](association.csv) · [完整复算包](PGAM5_ALCAM_CD6.zip)

![共检出和跨细胞群表达关联](PGAM5_ALCAM_CD6.png)

## 主要发现

365 个增殖型巨噬细胞中 31 个双阳性（8.49%），12 个仅检出 PGAM5，145 个仅检出 ALCAM，177 个均未检出。两个队列中 PGAM5 检出组的 ALCAM 检出率均较高。

|原簇|PGAM5 检出组中 ALCAM 检出|未检出组中 ALCAM 检出|未分层 OR|双侧 Fisher P|患者及深度分层 P|
|---|---|---|---:|---:|---:|
|GSE149614 M1|12/19 (63.2%)|70/189 (37.0%)|2.91|0.0461|0.0203|
|GSE202642 M8|19/24 (79.2%)|75/133 (56.4%)|2.94|0.0425|0.1397|
|合并|31/43 (72.1%)|145/322 (45.0%)|3.15|0.00101|0.00385|

ALCAM 从前期 322 个候选中选出，沿用原筛选的 BH 校正。合并 Fisher q=0.0522，按队列、患者及深度分层 q=0.6202。未分层 OR 的常规 95% CI 1.56–6.36 未处理患者内相关。PGAM5 检出组测序更深，未检出不等于未表达。对每个样本，分别计算两组的 ALCAM 单细胞 log(1+CP10k) 平均值。可配对的 15 个样本中 8 个升高、6 个降低、1 个持平，双侧配对 Wilcoxon P=0.638。两个簇内连续标准化表达的细胞级 Spearman ρ 分别为 0.157、0.077。结果提示共检出趋势，不能认定稳定共调控。

## 巨噬细胞与 T 细胞的配对分析

[原始数据 GSE149614](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE149614) 和 [GSE202642](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE202642) 仅取 HCC 肿瘤。沿用仓库提交 c2e8d45 中 results/GSE149614_primaryT_hierarchical_clustering/allcell_cell_annotations.csv.gz 与 results/GSE202642_HCC_allcell_annotation/cell_annotations.csv.gz 的 T cells 标签，排除独立 NK 及混合标签。T 细胞各 5,248 和 16,123 个，其中 CD6 检出 1,206 和 3,249 个。通过条码核对 T 细胞总计数及原增殖簇 ALCAM、PGAM5 计数。以原患者标签配对，GSE202642 沿用七个样本名作为独立单位，未另核实供者身份。

分别在每个样本的原增殖簇及 T 细胞中汇总原始计数，以 log2(1+每百万总计数中的目标基因数) 表示 ALCAM 和 CD6 表达。每个样本只贡献一个点。主分析要求至少 5 个增殖型巨噬细胞及 30 个 T 细胞，排除 HCC05、HCC06、1a-0629。14 个样本共 357 个增殖型巨噬细胞和 13,489 个 T 细胞。各队列内计算 Spearman 相关，按样本数加权平均两个相关系数，穷举两队列内独立排列的联合分布，双侧检验。加权值不等于直接混合计算的相关系数。

|分析|GSE149614 ρ|GSE202642 ρ|加权 ρ|双侧 P|
|---|---:|---:|---:|---:|
|主分析（8+6）|−0.190|0.314|0.026|0.935|
|全部（10+7）|−0.274|0.321|−0.029|0.915|
|至少 10 个巨噬细胞（6+3）|0.086|−0.500|−0.110|0.812|
|两侧改用检出率|0.000|−0.029|−0.012|0.971|
|T 细胞另要求 CD3D、CD3E、TRAC 任一检出|−0.238|0.314|−0.001|1.000|
|双阳性占增殖簇比例与 T 细胞 CD6 表达|0.317|−0.371|0.022|0.944|

敏感性检验均为探索性，未跨方案校正。样本量有限，无法排除细胞构成、测序深度和样本差异的影响。未观察到稳定跨样本相关性，不排除局部 ALCAM–CD6 互作。单细胞转录组不能确认蛋白结合、空间接触或因果作用。

## 复现

保留目录结构，在 ALCAM_CD6 目录使用 Python 3.12 和 Noto Sans CJK JP 字体，运行以下命令。

```bash
python -m pip install -r requirements.txt
python analyze.py
python plot.py
```

T1.csv.gz 和 T8.csv.gz 是两队列的 T 细胞目标基因原始计数。上级目录提供 M1_input.csv.gz、M8_input.csv.gz 和 unstratified/unstratified.csv，用于核对计数和复用筛选校正值。matched.csv 的 P、A、PA 分别表示 PGAM5、ALCAM 和两者共同检出的巨噬细胞数。图中文字针对当前队列。

extract.py 是可选的上游提取脚本，复算不需要运行。其输入目录含上述注释重命名的 anno1.gz 和 anno8.gz、GSE202642 的 matrix.mtx.gz、features.tsv.gz、barcodes.tsv.gz（移除 GEO 前缀），以及 GSE149614 按 site=Tumor 保持原矩阵顺序的细胞表 cells.csv（Cell 列）、基因列表 genes 和细胞×基因 CSR 计数 sc.npz。原始大矩阵不包含在包内。
