# 使用本机 LigPlot+ 画二维相互作用图

在已有对接构象上运行本地 LigPlot+ 的 HBADD、HBPLUS 和 LIGPLOT。工具只读取本地文件，不上传结构，也不改变对接分数。

## 准备

- 使用已按许可安装的 LigPlot+。根目录内应有 `lib/params/ligplot.prm` 及相应平台的 `lib/exe_win`、`lib/exe_linux64` 等目录。仓库不附带软件、许可或化学字典。Windows 版本在原生 Windows Python 中调用。WSL 中的 Python 需要可执行的 Linux 版本。
- 在执行脚本的 Python 环境中安装 RDKit 和 PyMuPDF，例如 `python -m pip install rdkit pymupdf`。使用 Ghostscript 控制台程序将原生 PostScript 转为 PDF 和 PNG。PyMuPDF 提供紧凑裁边及 SVG 导出。
- 通过 `--ligplus-home` 或 `LIGPLUS_HOME` 指定根目录，也可在用户目录下的 `.config/zy-ai4bio/ligplus.json` 保存 `{"home":"D:/path/to/LigPlus"}`。Ghostscript 使用 PATH 中的 gswin64c 或 gs，也可用 `LIGPLUS_GS` 指向可执行文件。用 `python scripts/ligplus.py --check` 检查。
- 仓库根目录或安装后子技能目录均提供下列入口。安装子技能时请使用仓库的 `scripts/install_skills.py`，以带上共享绘图脚本。

## 已有对接结果

```bash
python scripts/ligplus.py --receptor receptor.pdb --ligand docked.sdf --pose-state 1 --out-dir interactions
```

输入为同一坐标系的蛋白 PDB 和已对接配体。可传多构象 SDF 或保留 Meeko SMILES 和原子索引的 Vina PDBQT，序号从 1 开始。单构象 MOL、MOL2 亦可。不要将未对接的 PubChem 坐标与受体拼接。

受体也支持 PDBQT，优先使用原始 PDB。绘图用重原子 ATOM 记录，忽略 HETATM 水、离子、辅因子和其他配体，替代位置取空白或 A。涉及金属配位、水桥、共价配体、多组分配体时需另行复核。临时绘图副本内配体编号为 L 链 501，可用 `--ligand-code ABC` 指定三位标签。

## 随对接运行

- GNINA 的 `run_gnina_pipeline.py` 按 `--pose-state` 选择 docked.sdf 中的记录。优先使用 `--receptor-pdb`。在库筛选时序号指 SDF 记录位置，先核对分子与构象。
- DiffDock 在 `analyze_interactions.py` 接收选中的 pose SDF 或 MOL2 时运行。只补二维图用 `--ligplus-only`，无需运行 PLIP、PyMOL 或云端对接。
- 两个入口均默认 `--ligplus auto`。缺软件或无法可靠绘制时记录状态并继续其他步骤。指定 `--ligplus required` 要求成功导出 PDF、PNG；`--ligplus off` 关闭。独立入口默认 required。
- 本机 Vina 的 Meeko 输出可直接作为独立入口的 `--ligand docked.pdbqt`。其他 PDBQT 若缺原子映射，应从原始工具导出含键级的对接 SDF。

## 验收

结果位于 `ligplus_pose1/` 等独立目录。重跑保留旧目录，实际路径见日志。检查 manifest.json 的 status 和 bonds_verified。complete 表示成功，ps_only 表示仅有原生 PS，unavailable 表示未定位安装，failed 表示本次转换或校验失败。键表不一致时不发布图像。

- ligplot.ps、ligplot.pdf、ligplot.png（300 DPI），安装 PyMuPDF 时另有 ligplot.svg。
- contacts.csv 含候选氢键、非键接触、供体方、原子和距离（Å），并保留 ligplot.hhb、ligplot.nnb、ligplot.sum 及计算日志。
- 从所选姿势构建局部 CIF 字典，逐一核对最终配体重原子的共价连接和键级。原子名由绘图副本生成，原始次序见清单。坐标取自输入，LigPlot 的二维布局不能用来测量三维距离。
- 距离上限采用供受体 3.35 Å、氢到受体 2.70 Å、非键接触 3.90 Å。HBPLUS 根据重原子重新判断氢键几何。与 PLIP 比较时分开报告氢位置、判据及来源差异。接触预测不能证明实验结合或疗效。
