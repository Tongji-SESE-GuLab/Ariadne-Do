# 常用工作流与实现位置

Ariadne Do 采用统一的晶体学模型。分数坐标和仿射操作在实空间组合，反射用倒易变换，输出保留操作、晶胞平移与源行。下表记录已实现的计算路径和对照入口。每行的英文名称便于从原软件习惯查找命令。

## PLATON 工作流

| 工作 | Ariadne Do 原生入口 | 计算与输出 |
|---|---|---|
| VALID、CHECK、CIF | `check`、`analyze`、`catalog`、`review` | 模型、实验和投稿检查，适用时期，按对象分组，原始行、数值证据与等级 |
| CALC ALL、INTRA、INTER、GEOM | `geometry`、`measure` | 周期键图、接触、分子内外关系、键角、扭角、配位与距离分布 |
| HBOND、DOAC | `geometry`、`table hbonds` | D–H···A、共享质子与网络维数，`--hbond-ha`、`--hbond-da`、`--hbond-angle` 和 `--normalize-dh` 调整几何搜索 |
| LIST、INFO、RADII | `list`、`table` | 元素半径、晶胞、对称、原子、Uij、几何和出版表格 |
| JOIN、DETACH | `--join`、`--detach`、`--bond-radii` | 指定晶体学镜像和整组对称等价键，记录增删操作 |
| DIST、ANGL、TORS、LSPL、LINE、FIT | `measure`、`plane`、`line`、`fit`、`centroid` | 直线、平面、叠合、滑移与误差传播，支持带镜像的原子选择 |
| RING、ORGANIC | `ring`、`geometry`、`stereo` | Cremer–Pople 参数、跨晶胞闭环、芳环平面与键长、分支手性和有向体积 |
| INORG、COORDN、METAL | `coordination` | 周期配位多面体、形状、键价、配体和占位 |
| LEPAGE、ADDSYM、NONSYM、NEWSYM | `reduce`、`symmetry`、`nonsym`、`newsym` | 度量与附加操作、缺失对称性、重定原点、坐标与 ADP 投影、消光证据 |
| TMA、热运动 | `tls`、`geometry` | TLS 拟合、位移张量、刚性键检验、键长修正 |
| FCF、MAP、Twin 检查 | `reflections`、`map`、`contour`、`twin`、`absolute` | 结构因子、Friedel 对、完整度、异常反射、差值图、孪晶律与绝对结构 |
| SOLV、SQUEEZE | `void`、`squeeze` | 周期滚动探针、孔袋并集、通道维数、掩膜内差值密度迭代、电子数和 FAB |
| ABSG、ABST | `absorption` | 以晶面和射线求路径长度，解析、Gaussian 积分与 ψ 扫描校正 |
| ORTEP、NEWMAN、PLUTON、PLOT | `draw`、`view` | 椭球、堆积、配位多面体、Newman 投影、倒易点阵、交互式 HTML 和 SVG |
| TABLE、SAVE、CONVERT | `table`、`convert`、`transform` | CIF、INS/RES、AriadneXL、XYZ、PDB、SPF、HKL、可编辑表格 |
| 终端与导出 | `tui`、`report`、`compare`、`read` | 数据集、分析、关联复核、原始和重算结果对照、VRF、CSV、HTML 和 PDF |

## XPREP 工作流

| 菜单任务 | 对应入口 | 输出 |
|---|---|---|
| 数据集选择、排序、合并与定标 | `xprep`、`--combine`、`--merge`、`--merge-identical` | 多来源各自元数据、列、晶轴变换、公共强度、尺度和合并统计 |
| 批次、各向异性、σ 归一化、分辨率截断 | `xprep` | 拟合尺度、方向项、批次诊断、分辨率分箱、I/σ、Rint、CC½ |
| Rfree 标志 | `--free-column`、`--free-from`、`--free-value`、`--work-only` | 跨索引变换保留测试标志，训练、选择和审计反射族分离 |
| 读写与重指标 | `xprep`、`transform`、`reduce` | XDS、HKLF、SCA、CIF、MTZ、CSV、AriadneXL，方向余弦、逆变换和 P1 展开 |
| 晶格、Bravais、Laue、晶胞、空间群 | `reduce`、`symmetry`、`xprep`、`newsym` | 原胞、Niggli、度量对称、整数变换、系统消光和候选群 |
| 晶胞内容、起始文件 | `prepare`、`list`、`phase`、`solve` | 组成、密度、F(000)、AriadneXL 请求、SHELX 和 Twins 兼容输入 |
| Patterson 截面、自旋转、倒易空间 | `patterson`、`rotation`、`contour`、`view` | 强度矢量峰、CCP4、截面图和三维反射 |
| 异常、等晶置换和亚结构 | `substructure`、`xprep --amplitudes` | SAD、MAD、SIR、SIRAS、RIP、异常配对、French–Wilson 振幅和子结构数据 |
| 吸收与粉末 | `absorption`、`powder` | 面索引、多种积分、ψ 扫描、结构模型或实测反射的粉末图 |
| 相关性、异常商、孪晶 | `--correlate`、`absolute`、`twin`、`refine` | 自相关和互相关、Parsons 商、反演分数、度量候选、重叠强度联合拟合 |
| 数据集管理 | `tui` 第 9 页 | 空格标记，`y` 比较，`l` 定标合并，`t` 切换模型，`p` 导出，`n` 改名，`x` 关闭，`z` 撤销 |

## 从一条观测回到结构

```sh
ariadne-do evidence fit --topic observations --group 813 --pretty
ariadne-do evidence fit --topic covariance --parameters Ni1.x,Ni1.y --pretty
ariadne-do evidence fit --topic starts --pretty
ariadne-do evidence fit --topic performance --pretty
ariadne-do evidence fit --topic alerts --level AB --limit 10 --pretty
```

`integrate` 联合估计像素背景、峰和强度，输出白化残差及带相关性的观测。`compare-fits` 使用一致的反射族，比较选择集得分、对单个反射族的敏感度和独立审计结果。`workflow` 可重放处理顺序，在前置步骤缺数据时记录受阻原因。`agent.json` 保留任务输入、结果索引、拟合状态和复查提示。

## 独立程序与资料

`ariadne-do platon ...` 将参数交给已安装的 PLATON，供原始命令脚本、图形环境和外部原算法使用。`ariadne-do twins ...` 对应 Ariadne Pro Twins。`--joint-backend ariadnexl` 使用 AriadneXL 外部数值接口。三条调用路径与原生 Rust/CUDA 运算分别记录。

功能对照依据为本机 PLATON 230426 的帮助菜单、A. L. Spek 的 [CIF validation](https://platonsoft.nl/CIF-VALIDATION.pdf)、SHELX 站点的 [XPREP 教程](https://shelx.uni-goettingen.de/shelxcde_tutorial_mitxprep.pdf)、[SHELXC/D/E 讲义](https://shelx.uni-goettingen.de/SHELXCDE_ACA2016.pdf) 和 [IUCr checkCIF](https://checkcif.iucr.org/help.html)。逐项证据及差异见 [计算记录](RESULTS.md)。
