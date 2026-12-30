# 计算记录与证据索引

本页汇编开发期间保存的结果。每张表链接到对应轮次的原始记录。交付构建完成了 macOS arm64 和 Linux x86-64 CUDA 编译。封包阶段沿用已有运行数据。

## 联合双晶精修

算例取自 [Ruiz、Arman 与 Adrian 的 Ni 配合物](../examples/hklf5/README.md)，11,492 组总强度，14,574 个晶畴贡献，632 个独立参数。对第 g 组一次观测，预测强度由各贡献的 |F|² 按晶畴分数加和，再施加整体尺度和选定校正。组内贡献共享同一条观测残差及其标准差。分数之和为 1。

**同机配对**。RTX 3070 Ti Laptop，WSL Linux，MCP stdio，预热 CUDA。每个后端 3 次，表内取中位数。计时从客户端提交一次精修到收到结果，包含任务准备、求解、终态协方差、验证和写出。服务启动单独计 1.787 秒。[原始计时](../benchmark/verified/paired-rtx/timings.json)

| 同一轮后端 | 耗时 | 相对 AriadneXL |
|---|---:|---:|
| AriadneXL 0.8.0 外部接口 | 42,823.45 ms | 1.0× |
| Rust CPU FP64 | 687.50 ms | 62.3× |
| CPU 混合精度 | 619.90 ms | 69.1× |
| CUDA FP64 | 336.41 ms | 127.3× |
| CUDA 混合精度 | 253.91 ms | **168.7×** |

[混合精度核对](../benchmark/verified/paired-rtx/cuda-mixed-accuracy.json)记录满秩 632，终态晶畴分数 0.58957815 与 0.41042185，各自标准不确定度 0.00008656。相对外部接口终态，分数最大绝对差 3.45×10⁻⁸，坐标最大差 2.16×10⁻⁵ Å。同参数下逐组预测强度最大绝对差 1.28×10⁻⁹，协方差最大绝对差 2.54×10⁻¹⁷。该轮 81 条告警的签名和对象相同。

**进一步优化的开发记录**。每种后端 5 次交替调用，报告中位数。两台机器的启动与测量分开。

| 机器 | CPU FP64 | CPU 混合 | CUDA FP64 | CUDA 混合 | 会话启动 |
|---|---:|---:|---:|---:|---:|
| [RTX 3070 Ti Laptop 所在主机](../benchmark/verified/performance/rtx-session.json) | 520.48 ms | 452.83 ms | 310.78 ms | **203.91 ms** | 1,733.30 ms |
| [Apple M5](../benchmark/verified/performance/m5-session.json) | 276.93 ms | 251.71 ms | — | — | 1,177.20 ms |

早期 [M5 每次新建 CLI 进程](../benchmark/verified/hklf5-m5-paired.json) 的 3 次中位数为 883.68 ms，AriadneXL 为 66,247.16 ms，约 75.0×。先前提及的 82.65 秒来自另一运行条件。以上各组按本组原始日志计算比值。

### 计算量和数据传输

- 按独立 HKL 复用相位、散射和固定原子项。中心对称的操作成对折叠，保留异常散射的实部和虚部。
- 结构因子、分组强度、导数和正规矩阵在设备上计算。重用设备表格、页锁定主机缓存和变动数据块。直接回传需要的标量、向量或打包的下三角矩阵，省去完整雅可比矩阵回传。
- 混合精度用于迭代预条件矩阵乘积，终态推断使用双精度。大规模满秩模型先作谱检查再作 Cholesky 反演。弱秩或欠定模型保留奇异值和零空间，使用 LQ/SVD 路径。终态统计和协方差分块写出。
- [固定参数预测](../benchmark/verified/performance/joint-kernel.json) 从逐组 120,673.56 ms 降至批处理 297.55 ms，405.55×，该例强度最大绝对差为 0。[周期短接触](../benchmark/verified/performance/contacts.jsonl) 在 8,320–9,000 个位点上为 1,057–1,924×，对照发现相同。两项均为单算子计时。

## checkCIF 与 PLATON

`catalog` 收录 602 个编号。`tools/validation_inventory.py` 根据原生发出位置、动态编号和内部代码映射生成索引。本版有 471 个编号可定位至原生计算路径。开发记录中实际发出 258 个，251 个在至少一份对照报告中匹配编号、类型与等级。每个条目的 `source` 指向源码，`development` 给出开发数据的 TP、FP 和 FN。对照表另保留带点的 Ariadne 内部诊断编码。

[逐编号索引](alert-coverage.csv) 可在表格软件中筛选。`native_source` 为 1 表示定位到本版代码，`dev_emitted` 和 `dev_typed_match` 取自已保存的开发轮次。另有 131 个编号只列入目录和参考报告读取。开发列留空表示该来源的存量表没有对应记录。`source_files` 列的路径相对于源码包根目录。

本机 PLATON 230426 使用 check.def 260330，归档来自各论文关联的 IUCr HTML。对照按结构分别比较重复项，多重集合取交集后求和。typed 匹配编号、等级和类型，object 再匹配可提取的原子、反射或其他对象。F1 = 2TP / (2TP + FP + FN)。归档原文导入与原生预测分开记账。

| 开发轮次与参考 | 结构数 | 导入签名 | typed F1 | object F1 |
|---|---:|---:|---:|---:|
| [早一轮 · 本机 PLATON](../benchmark/verified/development/earlier/summary.json) | 153 | 3,188 | 0.9745 | 0.9695 |
| [早一轮 · IUCr](../benchmark/verified/development/earlier/summary.json) | 101 | 1,452 | 0.9027 | 0.8789 |
| [新增几何检查后 · 本机 PLATON](../benchmark/verified/development/summary.json) | 153 | 3,188 | 0.9766 | 0.9716 |
| [新增几何检查后 · IUCr](../benchmark/verified/development/summary.json) | 101 | 1,452 | 0.8850 | 0.8619 |

后一轮导入的 4,640 条原始签名与独立解析序列一致。原生计算中，异种金属间的长接触产生 66 条额外的 PLAT774，来自 PMC4051103 的 64 条和 PMC4051007 的 2 条。交付代码按金属组合和历史时期处理，同时加入共享质子识别、平面六元环、衰减系数与色散复核。随后的变更还包括按实际轴设置检查晶胞度量、特殊位置占位率、Uiso 与 Ueq、坐标标准不确定度、精修指令和反演双晶。上表保存修改前的实测记录。预留集 65 份结构及其中 58 份 IUCr 报告保持封存。

- [逐例对照](../benchmark/verified/development/structures.csv) · [逐编号计数](../benchmark/verified/development/by-code.csv) · [原始异同和数值公差](../benchmark/verified/development/differences-and-quantities.csv)
- 201 种帮助链接与归档 HTML 中的 IUCr 跳转目标相符。对照保留原始反射指数、等价指数、显示舍入和手性差异。验证程序见源包的 `tools/reconcile.py`、`tests/catalog.py`、`tests/packing_codes.py`。
- 空间群设置表含 564 个设置和 230 个参考群。开发算例的指定目标群投影为 230/230，从 P1 自动搜索为 229/229 个非平凡群。见 [空间群记录](../benchmark/verified/symmetry.txt)。
- [像素拟合](../benchmark/verified/modes/pixels.txt)、[化学约束](../benchmark/verified/chemistry/ariadnexl.json)、[单畴结构实例](../benchmark/verified/chemistry/yz2080.json) 和 [结构因子对照](../benchmark/verified/modes/) 分别保存独立计算依据。
