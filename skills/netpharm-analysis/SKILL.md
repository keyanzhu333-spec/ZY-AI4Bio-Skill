---
name: netpharm-analysis
description: "人源小分子、天然产物及多成分网络药理学分析、复现核查和课程同款八图绘制。处理 STP、GeneCards、UniProt 和 HGNC，分析 STRING、GO、KEGG、Cytoscape 及 cytoHubba。支持仅从已有批次离线重绘、导出 PNG、矢量 PDF 和 SVG。"
---

# 人源网络药理学分析

用户可以只要求一个环节。先查已有配置、原始文件和研究范围，按需要选择步骤，避免对已有结果无条件重算。用中文解释口径和局限。

## 选择入口

- **生成八图或单独重绘**：按 [八图流程](references/figures.md) 执行。新分析默认出图。已有批次只重绘时用 `scripts/plots.py`，不用重新请求数据库。引用当前课题的成分、疾病和阈值，不套用其他案例的模块或疾病通路。用户只需表格时可设 `plots: false`。

- **新课题**：读 [字段与参数](references/inputs.md)，在用户课题目录建立 JSON 配置。按每个唯一研究成分提供一张 STP 表，疾病使用 GeneCards 原表，标准化使用人源 UniProt 和 HGNC。对照单列。遇到缺失来源时说清具体缺哪一列或哪个文件，先完成独立可做的部分。禁止用示例冒充真实分析。
- **课堂试跑**：使用 [双成分模拟数据](assets/demo/project.json)。它仅验证数据流，不能用于生物学结论。
- **已有结果或本地 Cytoscape**：读 [复核和交付](references/review.md)。优先核对现有批次的来源及计数。要求 cytoHubba 排名时使用真实插件工程。

## 执行

以下路径从本 SKILL.md 所在目录解析。实际调用时传入脚本绝对路径，配置和输出使用用户工作区内的路径。输出须为新目录。脚本使用 Python 3.10+。先检查 [依赖清单](scripts/requirements.txt)。离线模拟案例可生成全套八图，需要安装绘图与结构处理依赖。只运行本地交集且无结构时，关闭绘图后可只用标准库。

```bash
python -B scripts/run.py assets/demo/project.json --out /path/to/new-demo
python -B scripts/run.py /project/study.json --out /project/runs/batch-01 --online
python -B scripts/run.py /project/study.json --out /project/runs/replay --cache /project/runs/batch-01/00_logs/api
python -B scripts/plots.py /project/runs/batch-01 --out /project/figures-v2
```

默认离线。仅在任务允许联网时传入 `--online`，它允许查询缺失的公开接口，查询项包括结构标识、登录号和共同基因名。不要对外发送原表。缓存按完整请求 URL 和内容 SHA-256 校验。切换数据源时保留旧批次。受登录或导出限制的数据库使用用户提供的文件。

## 研究边界

1. 人源 9606、Reviewed、HGNC Approved。复合物拆分保留原始行号和原评分，消歧失败的条目不猜测补齐。实测与预测分别统计。化合物结构和疾病检索词应与原表对应。
2. 默认主分析取研究成分预测靶点的并集与疾病集合的交集。多成分保留真实边。若用户指定其他主分析，先调整方案和报告，不能将内置预测交集改名充当实测集合。
3. 只在纯 PPI 网络排名，完整交集进入富集。预先确定阈值，单侧敏感性分析单列。不得为配合文献数字倒推主阈值。
4. 看 `00_logs/status.json` 后核对 [验收清单](references/review.md)，再交付简要结论、路径、关键计数、异常和实际使用的软件。明确未查询、无命中、无显著条目和执行失败的区别。预测与富集仅支持假说。没有直接证据时不写激活、抑制、结合或疗效。

脚本不执行分子对接、动力学或真实实验。默认不操作已打开的 Cytoscape 会话。
