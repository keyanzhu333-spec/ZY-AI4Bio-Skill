# 课题配置与原表

把 [单成分起始配置](../assets/study.json) 复制到新课题，修改课题名称、疾病检索词、药物身份和路径。所有输入路径相对配置文件解析。文件用 UTF-8 或 UTF-8 BOM，CSV 用逗号，TSV 和 HGNC TXT 用制表符。数值不附百分号，先确认原始单位。

## 模式选择

| 目标 | 配置 |
|---|---|
| 离线完成标准化、交集和网络制表 | 沿用模板。以实际人源表替换模板文件，保留 uniprot 数组 |
| 人源 UniProt 在线核对 | 删除 uniprot 键，调用时加 --online，或提供已匹配的 --cache |
| 查询 PubChem | 在成分内增加已核对的整数 cid。指定即尝试查询母体及 3D SDF，离线无缓存时应先移除该字段或补齐来源 |
| 本地结构与类药性 | 每个对象可提供 smiles 或 cid，二选一。smiles 直接离线绘制二维结构，不获取 3D。额外指定顶层 swissadme 文件时按 RDKit 母体 InChIKey 匹配。无唯一记录时不代填 |
| ChEMBL 实测补充 | 每个研究成分提供 cid，设 chembl 为 true。此选项独立于 STRING |
| 联网计算网络和富集 | string 设为 online，另加 --online。离线重放相同调用只传 --cache。超过 250 个输入基因时改用整批文件 |
| 离线复用 STRING | string 设为 files，给出 string_genes、source_score、network、enrichment，见下表 |
| 生成八图 | plots 默认 true。按 [八图流程](figures.md) 检查结构和网络输入。highlight_gt 只控制图 7 的概率高亮，highlight_pathway 只标记已命中的 KEGG ID。中文名称需要可用的中文字体 |

项目可包含多个研究成分。每个对象提供唯一 id、name 和 stp，role 默认为 study。来自多味药材时写 herbs 数组。相同成分合并来源后再运行，禁止借用另一成分的预测表。若存在对照，单独写入含 id、name、role 为 control 的对象，可给 cid，不传 stp。示例见 [课题配置](../assets/demo/project.json)。可用顶层 notes 记录检索日期、数据库版本、功能注释判据和用户给定阈值理由。

## 输入表头

| 键 | 内容或必需字段 |
|---|---|
| compounds 内的 stp | STP 原表含 Uniprot ID、Probability*，建议保留 Target。复合物按 & 拆分 |
| genecards | Symbol、Type、Relevance Score，可选 UniProt ID。程序定位表头并跳过版权行。Protein Coding 不等同于有实验功能注释 |
| hgnc | symbol、hgnc_id、status，建议完整保留 prev_symbol、alias_symbol、uniprot_ids。多值用竖线 |
| uniprot | 一个或多个 TSV 路径，含 Entry、Reviewed、Organism (ID)、Gene Names (primary)。Reviewed 值为 reviewed。提供足够覆盖所有来源的登录号 |
| swissadme | Canonical SMILES、MW、TPSA、BBB permeant、GI absorption、Lipinski #violations、PAINS #alerts |
| string_genes | 生成两张 STRING 表时实际提交的基因清单，一行一个，无表头。必须与本批次交集相等。禁止把当前交集伪装成历史输入 |
| source_score | 原网络最低分数，使用 0 到 1 标度，不能高于本次 score |
| network | STRING API network TSV，含 preferredName_A、preferredName_B、ncbiTaxonId、score |
| enrichment | STRING API enrichment TSV，含 category、term、description、ncbiTaxonId、preferredNames、number_of_genes、number_of_genes_in_background、fdr、p_value，可选 inputGenes |

网页导出的分类型九列富集文件与 API 表头不同，不能直接当作 enrichment 输入。优先使用完整 API 响应。离线模式要核实数据库版本、背景和原始显著性截断，没有被导出的数据无法恢复。禁止拆批计算富集或把多个子图简单拼成整张 PPI。

## 参数语义

- 示例采用 STP 严格大于 0、GeneCards 蛋白编码且评分严格大于 10、STRING 功能关联分数大于等于 0.400，FDR 严格小于 0.05。这些是课程默认值，不代表所有课题的最佳阈值。STRING API 返回范围可能已截断，放宽阈值前先核查可用范围。
- 满足指定 ChEMBL 探索性条件的记录采用人源单蛋白、结合或功能实验、标准值为精确等号且 0 < 数值 ≤ 10000 nM 的 Ki、Kd、IC50 或 EC50，排除异常、疑似重复、失活及结论不明。保留单条读数和筛除原因，跨测定类型不做均值。
- 对 SDF 需分开检查连接性与立体构型。valid_3d 表示坐标和母体连接性检查通过，stereo_difference 为 1 时需额外核验立体信息。缺少 3D 数据时保留异常说明。
- 只查询授权范围内的公开接口，按请求保存响应及元数据。受限原表保留在用户有权限的目录，不装入技能分发包。
