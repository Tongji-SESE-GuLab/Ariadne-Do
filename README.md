# Ariadne Do 0.3.0

[English](README.en.md) · **简体中文**

单晶结构解析、反射预处理、双晶联合精修与 checkCIF 复核工具。一个可执行文件提供 Rust CLI、交互式 TUI 和 MCP stdio。默认使用 AriadneXL 的结构与观测模型，兼容 CIF、SHELX INS/RES、HKLF 4/5、FCF、MTZ、XDS ASCII 和 Scalepack。

[下载 v0.3.0](https://github.com/Tongji-SESE-GuLab/Ariadne-Do/releases/tag/v0.3.0)　[macOS · Apple Silicon](https://github.com/Tongji-SESE-GuLab/Ariadne-Do/releases/download/v0.3.0/ariadne-do-0.3.0-macos-arm64.zip) · [Linux · CUDA](https://github.com/Tongji-SESE-GuLab/Ariadne-Do/releases/download/v0.3.0/ariadne-do-0.3.0-linux-x86_64-cuda.tar.gz) · [源码](https://github.com/Tongji-SESE-GuLab/Ariadne-Do/releases/download/v0.3.0/ariadne-do-0.3.0-source.tar.gz) · [MCP 手册](agent.md)

![Ariadne Do 终端主界面](docs/screens/home.png)

[主界面](docs/screens/home.png) · [80×24](docs/screens/small.png) · [紧凑窗口](docs/screens/thin.png) · [晶胞投影](docs/screens/summary.png) · [告警复核](docs/screens/review.png)

## 安装和首次使用

从上方选择对应平台的发行包并解压。macOS 版面向 Apple Silicon，使用 Accelerate。Linux CUDA 版面向 x86-64，构建目标为 `sm_86`，需要 glibc 2.39 或更新版本、OpenBLAS、libmvec、CUDA 12、cuBLAS 12 和 cuSOLVER 11。其他环境见[构建说明](docs/BUILD.md)。安装脚本将程序放在用户目录，同名旧安装会保存在带时间的目录中。

Mac 上可直接双击 `Ariadne Do.command` 进入示例目录。安装后在任意项目目录输入 `ariadne-do` 会打开主界面，`ariadne-do tui 文件名` 直接读入数据。

```sh
./install.sh
A="$HOME/CrystallographyPrograms/ariadne-do"
DO="$A/bin/ariadne-do"
"$DO" tui "$A/examples/NaCl.cif"
```

默认命令链接为 `~/.local/bin/ariadne-do`。也可直接运行发行包中的 `bin/ariadne-do`，或指定 `./install.sh --prefix "$HOME/apps/ariadne-do" --no-link`。

## 从首页进入工作台

| 位置 | 快捷键与操作 |
|---|---|
| 首页 | `↑` `↓` 选择，`Enter` 打开，`p` 输入或粘贴路径，`o` 浏览目录，`Backspace` 上一级 |
| 全局 | `h` 返回首页，`1`–`9` 或 `Tab` 切换页面，`/` 搜索，`?` 看帮助，`q` 退出 |
| 结构摘要 | `Space` 切换斜视及沿 a、b、c 轴观察，`t` 切换实空间和倒易晶胞 |
| 告警 | `A` `B` `C` `G` 按等级筛选，`0` 显示全部，`u` 按问题分组，`w` 写答复，`e` 导出 |
| 数据集 | 按 `9`，用空格标记附加数据，`y` 比较强度，`l` 定标合并，`p` 导出 |
| 计算 | `:` 打开命令栏，输入 `view -o "结构 3D.html"` 生成离线结构视图 |

答复先保存在当前会话中。退出前按 `e` 输入新目录名，写出完整报告包。双击启动时相对输出路径从个人主目录开始。终端颜色可用 `ARIADNE_TUI_COLORS=256` 或 `ARIADNE_TUI_COLORS=truecolor` 指定。

导出界面快照可选 `--tui-page home`、`summary`、`alerts` 或页码。文件采用终端缓冲区内可见字符与颜色，`.html` 可在浏览器中离线缩放。

```sh
ariadne-do tui "$A/examples" --snapshot --term-size 124x36 -o home.html
ariadne-do tui review/report.json --tui-page alerts --snapshot --term-size 132x32 -o alerts.html
```

## 由结构到报告

```sh
ariadne-do check model.cif --fcf data.fcf --mode experiment --deep --json
ariadne-do report model.cif --fcf data.fcf --mode experiment --deep --out-dir review
ariadne-do read checkcif.html --out-dir original
ariadne-do catalog PLAT232_ALERT_2_B --pretty
```

`review/report.html` 可筛选和逐条填写答复。`report.json` 和 `alerts.csv` 保留每次出现的告警，`responses.json` 供后续补充，`reply.cif` 保存 VRF 答复。加 `--pdf` 后调用本机 Chrome/Chromium 输出 PDF。命令退出码 0 表示未触发指定等级，1 表示发现告警，2 表示输入或计算失败。批处理可选 `--fail-on none`，仍保留所有发现。

| 想得到的结果 | 选项 |
|---|---|
| 用原始精度和周期连接图独立检查 | `--rules scientific`，默认 |
| 对照本机 PLATON 习惯 | `--rules current --mode experiment --deep` |
| 按历史时期复核已发表材料 | `--rules archive --as-of 2012-06`，省略月份时读出版信息 |
| 按 IUCr 原报告出表并附本地差异 | `--engine checkcif --reference checkcif.html --rules archive` |
| 调用已安装的 PLATON | `--engine platon` |

```sh
ariadne-do report model.cif --fcf data.fcf --mode experiment --deep \
  --engine checkcif --reference checkcif.html --rules archive --out-dir reconciled
ariadne-do review model.cif --fcf data.fcf --mode experiment --deep --pretty
ariadne-do read checkcif.html --responses responses.json --format vrf -o reply.cif
```

日常检查和参考报告导入在本地完成。主动运行 `official model.cif --submit` 时才会把指定 CIF 提交至 IUCr。正式引用 IUCr 结果时请保留原始 HTML 及其日期。

## AriadneXL 输入与双晶精修

```sh
ariadne-do inspect model.cif --hkl data.hkl --json
ariadne-do prepare model.cif --hkl data.hkl --out-dir xl-input
ariadne-do prepare model.res --hkl data.hkl --target shelx --out-dir shelx-copy
ariadne-do refine model.cif --hkl data.hkl --out-dir fit
ariadne-do evidence fit --topic review --json
```

`prepare` 默认生成 `model.cif`、`model.json`、`experiment.json`、请求和观测数据。HKLF 5 的一次总强度与多个晶畴贡献在 `observations.json` 中保持关联。SHELX 约束和限制可用 `--shelx-controls` 显式翻译，结果中列出各条指令的处理方式。

公开的 Ni 双晶算例如下。两个晶畴共用同一结构，坐标、位移参数和晶畴分数联合求解。

```sh
D="$HOME/CrystallographyPrograms/ariadne-do/examples/hklf5"
ariadne-do refine "$D/model.cif" --hkl "$D/overlap.hkl" --hklf 5 \
  --same-phase --domain-fractions 0.58962,0.41038 --refine-fractions \
  --joint-backend cpu --out-dir nickel-fit
ariadne-do evidence nickel-fit --topic observations --group 813 --pretty
ariadne-do tui nickel-fit
```

Linux 的 NVIDIA GPU 上可选择 `--joint-backend cuda` 或 `cuda-mixed`。`auto` 根据问题规模和会话状态选择。`--same-phase` 是晶畴共用一个结构模型的物理假设。改变权重或起点时，应单独检查秩、分数标准不确定度、残差和独立反射族。

## 反射、对称性与几何

```sh
ariadne-do xprep data.mtz --columns I,SIGI --merge -o merged.hkl
ariadne-do xprep XDS_ASCII.HKL --merge -o merged.mtz
ariadne-do reduce data.hkl --meta experiment.json --pretty
ariadne-do newsym model.cif --sg auto --hkl data.hkl --out-dir projected
ariadne-do geometry model.cif --hbond-ha 2.7 --hbond-da 3.5 --hbond-angle 120 \
  --normalize-dh N=1.015,O=0.983 --json
ariadne-do coordination model.cif --full --json
ariadne-do void model.cif --probe 1.2 --grid 0.2 --json
ariadne-do view model.cif --format html -o crystal.html
```

自定义氢键检索在局部坐标中调整 D–H 长度。输出同时给出原始几何和归一化后的位置，检查输入结构的坐标保持原值。

## MCP 与更多资料

```sh
ariadne-do mcp --root "$PWD"
ariadne-do mcp --root "$PWD" --agent --allow-write
```

默认只读。`--agent` 精简工具列表，`--allow-write` 开启任务目录和报告写出。配置示例见 [MCP 手册](agent.md)。安装不启动常驻服务。

- [目标与交付](docs/GOALS.md)
- [602 个告警编号与源码、历史对照记录](docs/alert-coverage.csv)
- [PLATON 与 XPREP 操作对照](docs/CAPABILITIES.md)
- [验证方法、开发记录与计时](docs/RESULTS.md)
- [从源码构建与平台依赖](docs/BUILD.md)
- [公开双晶输入及来源](examples/hklf5/README.md)
- [许可证和第三方数据](THIRD_PARTY.md)
