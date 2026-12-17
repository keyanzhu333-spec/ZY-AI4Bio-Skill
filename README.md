# ZY-AI4Bio

**微信：keyanzhu999｜相关科研工作台后续更新。**

**面向结构生物学与药物发现的 Codex 技能集。** ZY-AI4Bio 支持单体和多成分网络药理学（网药）分析，可从药物与疾病原表追溯共同靶点，构建蛋白质相互作用（PPI）网络，开展 GO/KEGG 富集分析，并自动生成八张科研图。它还支持蛋白和配体准备、分子对接、虚拟筛选、复合物建模、相互作用分析、分子动力学与文献检索。

ZY-AI4Bio 是工作流入口，不是新的对接算法或实验验证方法。仓库提供技能说明和脚本；科学软件、模型权重、API 凭据及大型化合物库需另行准备。

[下载最新版完整技能包](https://github.com/keyanzhu333-spec/ZY-AI4Bio-Skill/releases/latest) · [技能列表](#能做什么) · [安装与更新](#安装) · [实例画廊](#实例画廊)

[![06 · 胡芦巴碱与阿尔茨海默病共同候选基因的 KEGG 桑基气泡图](docs/figures/06-kegg.png)](docs/figures/06-kegg.png)

**如何读这张图**　从左侧基因沿色带向右，可以看到它们共同命中的通路。气泡越大，命中基因越多。第一行的 5-羟色胺能突触命中 6 个基因，横坐标为 6/112，颜色表示 −log₁₀(FDR)。本图展示 19 条显著通路中的前 10 条。

## 能做什么

| 研究任务 | 仓库内技能 | 需要另行准备 |
| --- | --- | --- |
| 人源网络药理学、共同靶点溯源、PPI 与 GO/KEGG 八图 | [`netpharm-analysis`](skills/netpharm-analysis/SKILL.md) | Python 3.10+、技能依赖及本课题原表，支持离线模拟 |
| 蛋白-小分子盲对接 | `diffdock` | NVIDIA DiffDock API 凭据 |
| 已知口袋对接、CNN 复评分、互作图 | `gnina-dock` | GNINA；绘图和互作分析需 PyMOL、PLIP |
| 小分子库 GPU 虚拟筛选 | `unidock-vscreen` | UniDock-Pro `udp`、受体和配体 PDBQT |
| 一个小分子对多个蛋白的反向筛选 | `reverse-target-vscreen` | Open Babel、UniDock-Pro、靶点与口袋清单；后续步骤按需配置 |
| 蛋白-蛋白、蛋白-DNA/RNA 对接 | `lightdock` | LightDock 和可用的结构文件 |
| 蛋白互作候选库筛选 | `ppi-vscreen` | LightDock；Chai-1 等复核工具按需配置 |
| 有实验约束的蛋白-核酸对接 | `haddock3-nucleic-acid` | HADDOCK3 |
| 序列驱动的复合物结构预测 | `chai1-complex` | Chai-1 和模型权重 |
| 五类体系的分子动力学与绘图 | `gromacs-md` | GROMACS；配体或金属参数化工具按体系配置 |
| 抗体 Fab 结构预测 | `igfold` | IgFold 和模型权重 |
| 文献 RSS/Atom 跟踪 | `literature-skill` | 可访问的文献源 |
| Windows 环境检测与 WSL2 准备 | `zy-ai4bio-wsl2-setup` | 首次安装或转换 WSL 时需 Windows 管理员权限，可能需要重启 |

`zy-ai4bio` 是上述技能的统一路由。数据库查询、序列查看和结构查看还可与 Codex 中另行安装的生命科学数据库、文献和查看器技能协同使用；这些插件不随本仓库安装。

## 分子对接与 LigPlot+ 二维相互作用图

GNINA 对接和 DiffDock 构象分析会自动检测本机 LigPlot+（LigPlus），为选定的蛋白–小分子姿势绘制二维相互作用图。已有的 SDF 或带 Meeko 原子映射的 Vina PDBQT 也可直接补图。软件及许可证由用户自行准备，详见[本地配置、输入和结果说明](docs/ligplus.md)。

```bash
python scripts/ligplus.py --check
python scripts/ligplus.py --receptor receptor.pdb --ligand docked.sdf --pose-state 1 --out-dir interactions
```

## 网络药理学与八图绘制

用 `$netpharm-analysis` 分析药物和疾病的共同候选基因，或从已完成的批次离线重绘。可处理单体和多成分，保留每条预测的来源、筛选阈值和原表行号。Windows 原生 Python 即可运行。

在仓库根目录用独立 Python 环境试跑随附的模拟数据。输出目录必须是新目录。

```bash
python -m pip install -r skills/netpharm-analysis/scripts/requirements.txt
python -B skills/netpharm-analysis/scripts/run.py skills/netpharm-analysis/assets/demo/project.json --out results/netpharm-demo
```

在 `results/netpharm-demo/09_figures/` 打开 `Figures.pdf` 查看八页图集，`Images.zip` 包含 300 DPI PNG、矢量 PDF 和 SVG。真实课题请按[输入规范](skills/netpharm-analysis/references/inputs.md)准备本课题的药物、疾病及网络数据。缺少结构或没有显著通路时，对应图页会说明原因。详见[八图绘制与重绘](skills/netpharm-analysis/references/figures.md)。

## Windows 用户

Codex 本身可在 Windows 原生运行，并非必须安装 Ubuntu。需要运行本仓库使用 Linux 命令行的分子对接、筛选或分子动力学工具时，推荐让 Codex 在 WSL2 中执行。打开仓库后，可让 Codex 按 [`zy-ai4bio-wsl2-setup`](skills/zy-ai4bio-wsl2-setup/SKILL.md) 检测系统；也可在 Windows PowerShell 中从仓库根目录运行：

```powershell
& .\skills\zy-ai4bio-wsl2-setup\scripts\ensure_wsl2.ps1
# 确认需要新建或转换，且已了解管理员权限、重启等影响后：
& .\skills\zy-ai4bio-wsl2-setup\scripts\ensure_wsl2.ps1 -Apply
```

已有 WSL2 就复用，只有未安装时才新建 Ubuntu；若只有 WSL1，则优先转换现有发行版，不重置数据。安装或转换可能要求管理员权限、重启和首次创建 Linux 用户。

WSL2 准备完成后，在 Windows 版 Codex 设置中将 **Agent environment** 切换为 **Windows Subsystem for Linux** 并重启应用。随后在 WSL 中克隆本仓库，运行 `bash skills/zy-ai4bio-wsl2-setup/scripts/bootstrap_wsl.sh`，安装缺失的技能文件并检查当前环境能找到哪些科学软件。WSL2 不会自动提供 GROMACS、GNINA、UniDock-Pro、模型权重或化合物库；这些依赖仍需按实际任务配置。

## 安装

可以直接从 [Releases](https://github.com/keyanzhu333-spec/ZY-AI4Bio-Skill/releases) 下载带版本号的完整技能包 ZIP，解压后进入包含 `scripts` 和 `skills` 的目录，运行 `python scripts/install_skills.py`。已有安装请使用 `python scripts/install_skills.py --update`。也可以按下方命令使用 Git。

需要 Python 3.10 或更新版本和 Codex。以下命令在 Linux 或 WSL2 的 shell 中运行；Windows 环境准备见上节：

```bash
git clone https://github.com/keyanzhu333-spec/ZY-AI4Bio-Skill.git
cd ZY-AI4Bio-Skill
python3 scripts/install_skills.py --list
python3 scripts/install_skills.py --dry-run
python3 scripts/install_skills.py
```

先运行统一环境检查，可看到当前电脑上每个外部工具是否可用：

```bash
python3 scripts/check_environment.py --versions --json environment-report.json
```

报告默认隐藏本机绝对路径，不显示 API Key 的内容；本机排查时可加 `--private-paths`。
可执行程序路径可通过
[`config/tools.example.env`](config/tools.example.env) 中的环境变量覆盖；大型数据库、
模型权重和缓存建议放在仓库外的 `ZY_AI4BIO_DATA`，并参考
[`config/resources.example.json`](config/resources.example.json) 记录来源、许可证、格式和校验和。

安装器默认复制到 `${CODEX_HOME:-$HOME/.codex}/skills`，遇到已存在的同名技能会停止并保留原文件。也可以用 `--skills zy-ai4bio diffdock gnina-dock` 只安装所需技能，或用 `--target` 指定测试目录。安装技能文件后，还需按上表配置实际计算软件。UniDock-Pro 路径可用 `UNIDOCK_PRO_BIN` 指定，或通过 `--udp` 传入。

已安装的用户可在仓库目录运行 `git pull --ff-only`，再运行
`python3 scripts/install_skills.py --update`。更新前自动备份旧技能，保留本机运行时和
私有配置；下一轮 Codex 对话即可使用更新后的技能。

查看[历次版本与更新说明](https://github.com/keyanzhu333-spec/ZY-AI4Bio-Skill/releases)或[维护者发布指南](docs/releases/README.md)。

完整的跨电脑部署、Windows/WSL2、外部数据和隐私规则见
[可移植安装说明](docs/portable-installation.md)。

每次发布前自动运行离线回归测试和可移植性检查。仓库还提供 Linux/Windows
自动测试配置模板，以及可单独运行的 GROMACS 小水盒实跑测试。
测试方法和各技能的软件安装入口均在上述说明中。
安装技能文件与安装科学软件是两个步骤；运行前请在所选环境中检查依赖。

## 从研究问题开始

在 Codex 中可以这样描述任务：

> 用我的 SwissTargetPrediction 和 GeneCards 原表做网络药理学分析，核对人源基因映射，输出共同靶点、STRING 网络和 GO、KEGG 富集图。

> 用 EGFR 蛋白和阿司匹林探索可能的结合构象，保存结构、相互作用图和计算参数。

> 用准备好的受体 PDBQT 和配体库 `ligand_index.txt` 运行 UniDock-Pro 筛选，列出得分靠前的候选物与失败记录。

> 对一个蛋白-DNA 复合物使用实验约束进行 HADDOCK3 对接；检查约束满足情况和界面残基。

> 为蛋白-小分子复合物建立 GROMACS 模拟项目，先检查拓扑并做短程测试，再分析轨迹。

不同任务采用不同的结果目录。UniDock-Pro 筛选项目使用 `inputs/`、`docking/`、`report/`；分子动力学项目使用 `inputs/`、`simulation/`、`analysis/`。详见各技能的 `SKILL.md`。

## 实例画廊

下图来自同一组胡芦巴碱（TGN）与阿尔茨海默病（AD）教学案例。前八张由 [netpharm-analysis](skills/netpharm-analysis/SKILL.md) 绘制，第 06 张 KEGG 桑基气泡图见页首。点击图片可查看原图。

| 01 · 化合物结构与预测性质 | 02 · 药物和疾病的共同基因 |
|---|---|
| [![胡芦巴碱与参照药多奈哌齐的结构](docs/figures/01-structures.png)](docs/figures/01-structures.png) | [![108 个预测基因与 307 个疾病基因交集为 14 个](docs/figures/02-overlap.png)](docs/figures/02-overlap.png) |

**从原表到交集**　这个案例保留 SwissTargetPrediction 概率大于 0 的预测，以及 GeneCards 评分大于 10 的蛋白编码基因。两侧都按人源标准基因符号去重。图中 14 个共同基因占并集 401 个基因的 3.5%。

| 03 · STRING 网络与 MCODE 模块 | 04 · 度与介数中心性 |
|---|---|
| [![14 个节点、30 条关联边与两个 MCODE 模块](docs/figures/03-ppi.png)](docs/figures/03-ppi.png) | [![按度值排序的中心性比较](docs/figures/04-centrality.png)](docs/figures/04-centrality.png) |

**如何选候选靶点**　PTGS2、PPARG 和 ACHE 的度值分别为 9、8 和 7。度值统计网络中的直接邻居，不能用来推断配体结合强度。右图还显示了节点在最短路径上的作用。

| 05 · GO 功能富集 | 07 · 胡芦巴碱的预测靶点 |
|---|---|
| [![GO 生物过程与分子功能的基因数及 FDR](docs/figures/05-go.png)](docs/figures/05-go.png) | [![共同基因的 SwissTargetPrediction 概率](docs/figures/07-targets.png)](docs/figures/07-targets.png) |

**检查阈值的影响**　当药物端概率阈值提高到 0.1 以上，交集只剩 MAOB 和 PARP1。复合物亚基旁的星号表示它沿用了复合物的预测分值。GO 的细胞组分没有条目通过本次 FDR 筛选。

### 08 · 从成分追踪到通路

[![胡芦巴碱、14 个共同基因和 19 条 KEGG 通路的成员关系](docs/figures/08-pathways.png)](docs/figures/08-pathways.png)

图中保留了没有命中显著通路的 TTR。紫色标出阿尔茨海默病通路，命中 PTGS2、AGER 和 NOS1。连线表示预测关联或通路成员关系，不能据此判断通路被激活还是抑制。

### 对接实例 · 胡芦巴碱与人源 PPARG

| 09 · PyMOL 整体构象 | 10 · 同一构象的局部接触 |
|---|---|
| [![PPARG 配体结合域与胡芦巴碱的预测姿势](docs/figures/09-complex.png)](docs/figures/09-complex.png) | [![Ser289 和 Tyr473 附近的候选氢键](docs/figures/10-pocket.png)](docs/figures/10-pocket.png) |

结构来自 [PDB 5YCP](https://www.rcsb.org/structure/5YCP) 的 A 链。用 AutoDock Vina 1.2.7 和随机种子 42 得到首位姿势后，用 PyMOL 绘制整体和局部视图。原配体罗格列酮三次首位重对接的重原子 RMSD 为 2.32–2.61 Å，均高于本例的 2 Å 标准。该姿势仅用于演示候选接触的判读。

### 11 · LigPlot+ 二维相互作用

<a href="docs/figures/11-ligplot.png"><img src="docs/figures/11-ligplot.png" width="520" alt="LigPlot+ 绘制的胡芦巴碱与 PPARG 候选接触"></a>

绿色虚线旁的数字为供受体距离（Å）。Ser289 和 Tyr473 在 HBPLUS 与 PLIP 中均被识别为候选氢键。Tyr327 仅被 HBPLUS 判为氢键，需结合氢位置和几何判据复核。

## 仓库结构

```text
zy-ai4bio/                Codex 工作流路由
skills/                   13 个可独立安装的子技能
scripts/install_skills.py 安装器
scripts/check_environment.py 跨机器运行环境诊断
config/                   工具路径与外部资源配置样例（不含密钥）
docs/                     公众号文案与本地筛选库接入说明
SKILL.md + scripts/       早期 ZYDock 接口，保留兼容
```

大型筛选库的 SDF、PDBQT、SQLite 和原始下载文件不包含在 Git 仓库中。已有本地库可通过 `ligand_index.txt` 接入 UniDock-Pro；数据准备、来源和质量控制见[虚拟筛选库说明](docs/virtual-screening-library.md)。

## 如何解读结果

DiffDock 置信度描述候选构象，GNINA 和 UniDock-Pro 分数用于同一设置下的候选排序。它们不是实验结合亲和力；跨靶点比较需要校准。分子动力学结果依赖力场、参数、采样长度与收敛情况，MM/PBSA 仅在体系和轨迹通过检查时作为可选分析。计算结论应与结构证据、文献及实验结果分别报告。

项目介绍可参考[公众号文案](docs/zy-ai4bio-public-account.md)。仓库代码采用 [MIT License](LICENSE)；外部软件和数据遵循各自许可证。
