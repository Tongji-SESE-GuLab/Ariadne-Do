# 许可证与数据出处

Ariadne Do 沿用 checkcif-cli 0.2.2 的 [MIT 许可](LICENSE)。下列数据、字体设计和依赖各按原作者的许可使用。

| 内容 | 来源与许可 |
|---|---|
| `assets/groups.json`、`assets/elements.json` | [Gemmi 0.7.5](https://github.com/project-gemmi/gemmi/tree/v0.7.5)，[MPL 2.0](licenses/Gemmi-MPL-2.0.txt)。由 `tools/make_tables.py` 生成，包含空间群设置、倒易不对称单元、元素性质、IT92 和 Cromer–Liberman 数据 |
| `assets/xray.json` | [xraylib 4.3.0](https://github.com/tschoonj/xraylib) 的 `CSb_Total` 和吸收边，按 [BSD 许可](licenses/xraylib-BSD.txt) 使用。异常散射项来自 Gemmi。生成脚本为 `tools/make_xray_tables.py` |
| 键价参数 | I. David Brown，McMaster University。[2011-06-01 原表及声明](licenses/bvparm2011.cif) 随附。版权人允许保留原声明、免费、非营利使用和分发。修订须登记在 `_audit_update_record`。其他用途请联系版权人 |
| 终端标题 | 由 Playfair Display 的字形制作静态点阵字标。Copyright 2017 The Playfair Display Project Authors，[SIL Open Font License 1.1](licenses/Playfair-Display-OFL.txt) |
| Rust 第三方库 | [依赖及许可全文](licenses/Rust-dependencies.txt)。由源码包中的 `packaging/notices.py` 根据锁定版本和本地依赖目录整理 |

## 晶体数据

- [HKLF 4](examples/hklf4/README.md) 来自 Batirbay Torambetov 等发表的 [YZ2080](https://doi.org/10.1107/S2056989026005335)。示例说明列出原始观测、元数据来源和起始坐标的生成方法。
- [HKLF 5](examples/hklf5/README.md) 来自 Sarah E. Ruiz、Hadi D. Arman 和 Rafael A. Adrian 发表的 [Ni 配合物](https://doi.org/10.1107/S2414314624000889)，按 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) 提供。示例说明列出观测提取和起始模型的整理过程。
- [终端摘要](docs/screens/summary.html) 与 [告警页](docs/screens/review.html) 显示 [PMC10088326](https://doi.org/10.1107/S2056989023001718) 关联的公开结构及已导入的归档检查结果。批量开发记录按 PMCID 和参考来源索引。
- 告警编号、类型和帮助入口沿用 [IUCr checkCIF](https://checkcif.iucr.org/) 公开命名。原生实现与计算依据见 [功能对照](docs/CAPABILITIES.md) 和 [计算记录](docs/RESULTS.md)。

## 外部程序

系统 Accelerate、OpenBLAS、CUDA、cuBLAS、cuSOLVER 由目标环境提供。AriadneXL、Ariadne Pro Twins、PLATON、SHELX 以及 PDF 渲染程序由用户本机安装。包内附带调用接口和示例，第三方可执行文件和各自的许可由原项目分发。
