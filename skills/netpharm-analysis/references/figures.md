# 八图复用与独立重绘

## 按任务选命令

以下命令从技能目录运行。新课题先在项目目录准备 [配置与原表](inputs.md)，按实际研究问题设置 title、disease、研究药或对照、预测文件和阈值。命令中的输出目录必须是新路径。

```bash
python -B scripts/run.py assets/demo/project.json --out /project/demo
python -B scripts/run.py /project/study.json --figures --out /project/run1 --online
python -B scripts/plots.py /project/run1 --out /project/figures2
python -B scripts/plots.py /project/run1 --out /project/figures3 --mcode /project/modules.csv --highlight hsa00010
```

- 第一条用虚构关联与示例结构离线演示。第二条允许访问配置要求的公开 API，只有在联网授权范围内使用。配置为 string=online 才会请求 STRING。离线方案使用 string=files 加来源一致的原表。
- 新版默认 plots=true。旧配置如果写了 false，可加 --figures 覆盖本次开关。只重绘时传入一个完整结果目录，不要传原始表文件夹。重绘不访问数据库、不覆盖旧工程。更换研究对象要用对应的新输入重算，不能只改标题。
- 研究成分使用短且唯一的 id，完整名称写在 name。对照药可省略。成分指定 cid 时按 PubChem 结果绘制，也可只提供 smiles 离线绘制。ChEMBL 查询仍需 cid。
- 在图 03 展示真实 MCODE 结果时传入该批次的模块表，列为 rank、score、nodes、edges、members，成员用竖线分隔。脚本也会查找结果目录内 06_network/MCODE_modules.csv。先核对来源工程和网络，再检查模块成员与边数。没有插件表时显示网络统计，不推测模块。
- highlight_pathway 配置或 --highlight 指定 KEGG ID，只有显著命中时才着色。示例 ID 仅示范参数。未命中时检查 figures.json 的 highlight_missing，不降低阈值补齐。
- 原课程目录可用同一命令重绘，需存在 netpharm.case.json、旧版标准结果表和来源一致的网络表。通用运行目录读取 00_logs/parameters.json。不要将两个课题的结果混用。

## 展示约定

| 图 | 实际使用的数据和展示规则 |
|---|---|
| 01 化学结构 | RDKit 绘制母体结构，列出分子式、摩尔质量及可用的 SwissADME 预测。最多展示 12 个分子，研究药优先 |
| 02 Venn | 药物侧和疾病侧的唯一标准基因，按集合及重叠数确定圆面积。百分比分母为并集。极窄区域和子集改用外部标注 |
| 03 蛋白关联网络 | 以全网度值控制节点颜色，STRING 分数控制边宽。超过 32 个节点用紧凑布局，最多展示 360 个节点及 6000 条边 |
| 04 度与介数 | 采用原始度值和无向归一化介数，最多前 25 个。此图不受富集 top_n 限制 |
| 05 GO | BP、MF、CC 按 FDR 排序，每类取 top_n，紫、珊瑚橙、绿表示类别。横轴为命中数，右侧附 Count 和 FDR |
| 06 KEGG | 取 top_n 条通路，按成员画流带，气泡位置为命中数除以背景数，面积编码命中数，颜色编码负对数 FDR。超过 42 个基因、240 条关系或 30 条展示通路时采用气泡视图 |
| 07 药物与靶点 | 每个成分与基因对取最高预测概率，有复合物记录时加星号。单成分至多 20 对用星形图，其他情况用最多 25 对的分组条形图。highlight_gt 默认 0.1，只用于视觉强调 |
| 08 三层网络 | 使用真实成分边和通路成员关系。优先展示全量关系，最多 24 个成分、36 个靶点、32 条通路。超限后标明子网范围。特定通路的高亮不代表独立验证 |

最终交付包括 Figures.pdf（带书签）、Images.zip（8 组 300 DPI PNG、PDF、SVG）、独立图和 figures.json。遇到缺少结构、交集为空、未运行富集或零显著条目时，保留图号并用说明页明确原因。不得把说明页称为阳性结果。真实全量数据以各阶段表格为准。

在交付前核查新课题规模下的布局，检查实时生成的标签、长通路名称、图例和源表行。中文环境可使用微软雅黑、黑体、Noto Sans CJK SC 或苹方。未安装中文字体时使用经确认的英文显示名称。
