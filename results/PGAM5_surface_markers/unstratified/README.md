# PGAM5 与膜表面候选基因共检出分析（不分层）

[322 个候选基因完整结果](unstratified.csv) · [原分层分析](../README.md) · [分层结果表](../results.csv)

合并 GSE149614 的 M1 和 GSE202642 的 M8，共 365 个增殖型巨噬细胞。PGAM5 检出 43 个，未检出 322 个。按原始计数大于零定义检出。每种方法分别对 322 项检验进行 BH 校正。

|方法|结果列前缀|P < 0.05|q < 0.05|
|---|---|---:|---:|
|按队列、患者、测序深度分层|combined|12|0|
|仅按队列分层|cohort|43|0|
|完全合并，双侧等尾检验|pool_equal_tail|53|0|
|完全合并，双侧 Fisher 精确检验|pool_Fisher|64|5|

仅合并 Fisher 检验中，CD81、ACVRL1、TGFA、CD46 和 NRROS 通过校正。PGAM5 检出组和未检出组的 UMI 中位数分别为 11,501 和 7,732。同一患者的细胞存在相关性，测序深度也影响检出率。结果对检验方法敏感，仅供探索，无法确认膜蛋白表达或成药性。

在本目录运行以下命令。脚本读取上级目录已有的两份计数矩阵和分层结果表，仅在本目录生成结果。

```bash
python -m pip install -r ../requirements.txt
python unstratified.py
```
