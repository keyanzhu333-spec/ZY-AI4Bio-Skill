# 发布 ZY-AI4Bio Skill

整套技能的正式版本号由 [总入口](../../zy-ai4bio/SKILL.md) 头部的 `version` 唯一确定。各子技能可保留自己的版本号。每次正式版本更新，按以下方式发版。

1. 将总入口的版本号递增为新的 `X.Y.Z`，不要加 v。一次合入一个版本。
2. 同步新增 `docs/releases/vX.Y.Z.md`。第一行使用 `# ZY-AI4Bio Skill vX.Y.Z｜本次主题`，正文用中文写清新增和修复内容、影响、安装或更新方式，列出必要依赖及已知限制。附完整包链接，文件名为 `ZY-AI4Bio-Skill-vX.Y.Z.zip`。示例见 [v1.0.0](v1.0.0.md)。
3. 有新图时先确认可公开分享，检查图内内容及元数据，将审核过的 PNG 放在 `docs/figures/`，把 SHA-256 和文件名按两空格分隔写入该目录的 SHA256SUMS。在正文中用 `../figures/图片名.png` 引用，文件名用英文小写、连字符和数字。发布时自动改写为对应提交的原图链接。
4. 将版本号和说明一起合入 main。GitHub Actions 自动检查可移植性、运行回归测试、从提交生成完整 ZIP、解压试装并发布 GitHub Release，同时附上校验文件。普通提交不产生新版本，同一版本不会重复发布。

在 [Actions](https://github.com/keyanzhu333-spec/ZY-AI4Bio-Skill/actions/workflows/release.yml) 查看进度。若版本说明缺失，补齐后提交即可重新触发。其他失败修复后可手动运行该工作流，选择 main。遇到已有草稿或标签冲突时先核对原提交和附件，不覆盖已发布版本。

在干净的已提交版本上运行 `python scripts/build_release.py --out ../release-preview` 可本地试装并检查包内文件和生成的发布正文，不会上传。
