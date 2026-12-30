# Ariadne Do 0.3.0 的目标与交付

让单晶结构研究者从反射与结构模型出发，在同一个项目中完成数据预处理、精修、诊断、答复和出报告。CLI、终端工作台和 MCP 共享输入、物理模型、告警和证据。

| 工作目标 | 交付入口 | 判断依据 |
|---|---|---|
| 核查单晶模型 | `check`、`geometry`、`symmetry`、`newsym`、`void`、`squeeze` | 追溯至原子、对称操作、晶胞平移、测量与不确定度，详见 [操作对照](CAPABILITIES.md) |
| 反射预处理 | `xprep`、`reduce`、`transform`、`absorption`、`substructure` | 记录输入列、变换矩阵、消光、定标、分箱和合并统计 |
| 默认生成 AriadneXL 输入 | `inspect`、`prepare`、`phase`、`solve`、`refine` | 原始总强度与晶畴贡献关联，兼容 INS、RES、HKLF 4/5，保留约束转换和任务清单 |
| 加速联合精修 | `--joint-backend cpu`、`cuda`、`cuda-mixed` | 同一组数据、同一主机、相等计时范围内比较。公开 Ni 双晶开发算例的 CUDA 混合精度中位数为 253.91 ms，相对 AriadneXL 约 168.7 倍。[原始记录](RESULTS.md) |
| 对照官方报告 | `read`、`report`、`compare`、`catalog` | 保留重复条目、类型与等级，区分原始记录、本地计算和各轮差异。可追溯编号见 [完整目录](alert-coverage.csv) |
| 交互复核 | `ariadne-do`、`tui`、`view` | 支持窄终端、中文路径、实空间与倒易晶胞、逐条答复及离线导出。[主界面](screens/home.html) |
| 程序化使用 | `mcp`、`workflow`、`evidence` | stdio、只读默认、按需写出、条件步骤、分页与任务目录回读。[MCP 手册](../agent.md) |

本版随附 macOS arm64、Linux x86-64 CUDA 和源码三种发行包。开发阶段的记录与本版代码索引分开保存。接口按需启动，终端安装与 MCP 客户端配置相互独立。
