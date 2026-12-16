# 结果验收与 Cytoscape 交接

## 验收顺序

1. 核对 00_logs 中的 status、参数、来源及计数。COMPLETE 表示所选流程结束，还须查看未映射、结构缺失和未选模块。FAILED 的半成品不能作最终结论。将旧例迁入新环境前，可运行 `python -B scripts/selftest.py`，用模拟文件离线测试映射、边界和输出保护。
2. 01_compounds 与 02_drug_targets 区分化合物、预测行、拆分关联、唯一登录号与实测记录。未启用 chembl 时忽略空的实验表。03_standardized 的 confirmed 可能包含实验来源登录号，正式预测集合以 predicted.txt 为准。缺失、冲突、一对多要回看源记录。
3. 04_disease 先查主阈值，再看全部编码记录的待核项。05_intersection 中 common.txt 是预测交集。双向追溯表对重复记录逐一展开，行数可大于基因数。抽查原始表物理行号，包含表头与版权行。敏感性分析每次只改变一侧。未启用实测时不报告实测命中数。
4. 06_network 中每条边两端均应存在，度值总和为无向边数的两倍。分开检查缺失的网络、已计算无边和真实孤立节点。所有共同基因纳入富集。孤立节点不得因绘图被移出分析。
5. 07_enrichment 各类别按 FDR 从小到大、命中数从大到小、ID 字典序排列。命中基因是交集子集。Rich factor 是命中数除以通路背景数。API 未给 Strength 和 Signal 时保留空值。表头存在但无显著条目，应如实报告。没有来源时不写零。
6. 回读 08_reports/report.md 和 09_figures/figures.json，按 [八图流程](figures.md) 核对图件、计数、标签和展示范围。检查每页 reason。空结果说明页不计入有效科研图。查阅输出中的缺失高亮提示和截取范围，并检查渲染后的中文与长标签。

## 本地 Cytoscape

交付网络表时不要求安装 Cytoscape。需要使用真实软件时，先确定独立空白会话和新工程名，不改动已有工程。读取 Cytoscape_nodes.csv 的 ID 作为主键，Label 用于显示。导入 Cytoscape_edges.csv 时按 Interaction 分组。

- STRING 进入纯无向 PPI，保留全部 Gene 节点，补入无边节点。其余 contains、predicted_target、KEGG_member 形成异质网络。切勿用混合网的度值给 PPI 排名。
- 真正调用 NetworkAnalyzer 时按无向图分析，与 PPI_topology.csv 逐节点比对。使用 MCODE 时另存参数、评分和最终成员表。起始点可能不属于最终成员。
- 若用户要求 cytoHubba，在插件面板选择纯 PPI，点击 Calculate，保存独立 .cys。运行 `python -B scripts/hubba.py /project/runs/batch-01 /project/new.cys --top 10`。脚本只读工程，要求项目结果与工程的 PPI 节点、边和 Degree 一致，并且只能有一张匹配的 HubbaTable。对未支持的工程版本，保留插件原表并说明限制。
- scores.csv 为真实插件分数。ranks.csv 使用竞争排名，名次等于 1 加严格更高分数的基因数。hits 排除 ClusteringCoefficient，hits_all 纳入所有数值列。并列可能使 Top N 实际入选超过 N 个。小网络应同时报告具体度值和各项得分。

## 研究解释

比较文献时分别列出疾病检索词、数据库快照、物种、阈值、复合物处理、背景及校正方式。因疾病筛选而富集的疾病通路不能充当独立验证。写出关键通路的具体命中基因、FDR、共享成员和证据缺口。需要更深入的生物学解释时另查原始文献，不凭网络排名推断临床有效性。
