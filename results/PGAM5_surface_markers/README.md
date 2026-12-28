# 肝细胞癌增殖型巨噬细胞中 PGAM5 与膜表面候选基因的共检出

**322 个候选均未通过 BH 多重校正，最低 q = 0.618。** CD166、CD40、CD39 可作为后续验证线索。单细胞 RNA 共检出不能证明膜蛋白表达、PGAM5 调控或药物疗效。

[完整结果](results.csv) · [下载分析包](PGAM5_surface_markers.zip)

## 队列与结果

[GSE149614](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE149614) M1 簇 208 个细胞中有 19 个检出 PGAM5，[GSE202642](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE202642) M8 簇为 24/157。M1 和 M8 为原聚类编号。下表每列百分数依次为 PGAM5 检出组和未检出组中的候选基因检出率。试验链接仅说明靶向开发先例。

|候选|M1|M8|合并 P|BH q|临床研究|
|---|---|---|---:|---:|---|
|CD81|94.7% / 64.6%|100% / 88.0%|0.0019|0.618|细胞特异性有限|
|ALCAM / CD166|63.2% / 37.0%|79.2% / 56.4%|0.0039|0.620|[CX-2009](https://clinicaltrials.gov/study/NCT03149549)|
|ACVRL1|26.3% / 7.4%|37.5% / 13.5%|0.0101|0.691|—|
|ADAM9|47.4% / 32.3%|91.7% / 67.7%|0.0107|0.691|—|
|CD46|42.1% / 25.4%|87.5% / 57.1%|0.0171|0.920|[FOR46](https://clinicaltrials.gov/study/NCT03575819)|
|CD40|63.2% / 35.4%|58.3% / 30.8%|0.0210|0.965|[APX005M](https://clinicaltrials.gov/study/NCT03214250)|
|ENTPD1 / CD39|42.1% / 24.9%|79.2% / 54.9%|0.0265|1.000|[TTX-030](https://clinicaltrials.gov/study/NCT03884556)|
|CD47|84.2% / 61.9%|79.2% / 63.2%|0.0550|1.000|[Hu5F9-G4](https://clinicaltrials.gov/study/NCT02216409)|
|FCGR1A / CD64|57.9% / 48.7%|45.8% / 42.9%|0.2634|1.000|两增殖簇均富集，簇内关联较弱|
|TREM2|84.2% / 68.8%|75.0% / 70.7%|0.2769|1.000|[PY314](https://clinicaltrials.gov/study/NCT04691375)|

ALCAM–CD6 和 CD40–CD40LG 可用于提出免疫细胞互作假设，CD39 可用于研究胞外核苷酸代谢。以上分析未直接检验这些机制。

## 方法与复现

候选来源为 [GO 人类注释](https://current.geneontology.org/annotations/goa_human.gaf.gz) 的 GO:0009986 和 GO:0009897 条目（排除 NOT）与脚本中的补充面板。两个队列均须至少 10 个细胞检出。按患者及其内部总计数秩的上下半区分层，在各层固定边际，卷积超几何分布并取双侧等尾 P 值，合并时保留队列分层。另提供仅按患者分层的结果。检出定义为原始计数大于零，未检出可能来自测序稀疏。细胞层面分析不能替代患者级外部验证。

用 Python 3.12 在本目录运行以下命令。

```bash
python -m pip install -r requirements.txt
python reproduce.py
```

脚本从两份 input.csv.gz 计数矩阵重算共检出统计，合并前期增殖簇相对于其他巨噬细胞的 DE.csv 结果，生成 recomputed.csv 并与 results.csv 逐列核对。yes 和 no 为对应组内检出该基因的细胞数，delta 为检出率差，excess 为实际共检出数减条件期望值。combined_q 为 322 项合并检验的 BH 校正结果。BH_q 和 log2FC 分别来自前期簇间差异分析，与簇内共检出检验分开解释。
