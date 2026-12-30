# 构建与安装

## 二进制包

| 平台标识 | 运行环境 | 数值库 |
|---|---|---|
| `macos-arm64` | Apple Silicon，Mach-O 声明最低 macOS 11.0 | 系统 Accelerate |
| `linux-x86_64-cuda` | x86-64 Linux，glibc 2.39 或更新，NVIDIA 驱动，构建目标 `sm_86` | LP64 OpenBLAS、libmvec、CUDA 12、cuBLAS 12、cuSOLVER 11 |

解压后可直接使用 `bin/ariadne-do`。Mac 上双击 `Ariadne Do.command`，默认显示内置示例，按 `p` 打开自己的文件。通过终端启动可直接选择工作目录。

```sh
./install.sh
ariadne-do
ariadne-do tui /absolute/path/to/project
```

安装脚本在 `~/CrystallographyPrograms/ariadne-do` 放置程序、示例、文档、许可和开发记录，在 `~/.local/bin` 创建命令链接。安装不同版本时，带标记的旧版本保存在相邻目录。已有同名用户文件会保留。自选路径示例如下。

```sh
./install.sh --prefix "$HOME/apps/ariadne-do" --bin-dir "$HOME/bin"
./install.sh --prefix "$HOME/apps/ariadne-do-0.3.0" --no-link
```

若当前终端未将 `~/.local/bin` 加入 `PATH`，可以用 `"$HOME/CrystallographyPrograms/ariadne-do/bin/ariadne-do"`。双击启动时相对导出路径以个人主目录为基准。终端启动时相对导出路径以启动时的工作目录为基准。报告文件和精修目录请使用新名称。

Linux CUDA 包加载 `libopenblas.so.0`、`libmvec.so.1`、`libcusolver.so.11`、`libcublas.so.12`、`libcudart.so.12`、`libstdc++.so.6` 和系统运行库。CUDA 组件也应能定位各自依赖的 cuBLASLt、cuSPARSE 等库。系统使用其他 glibc 或 GPU 架构时可在目标机从源码构建。

## Rust 构建

使用 Rust 1.88 或更新版、Cargo、系统链接器和 C 工具链。`Cargo.lock` 固定依赖版本。首次构建由 Cargo 获取依赖。离线机器可预置缓存后增加 `--offline`。

```sh
cargo build --release --locked
./install.sh
```

默认产物为 `target/release/ariadne-do`。使用自定义 `CARGO_TARGET_DIR` 时，从所选目录的 `release/` 取程序。Apple Silicon 构建直接链接 Accelerate。Linux 上默认 CPU 后端使用 nalgebra，可安装 LP64 OpenBLAS 开发包并启用 `blas`。

```sh
cargo build --release --locked --features blas
```

### Linux 与 CUDA

```sh
export CUDA_HOME=/usr/local/cuda
export CUDA_ARCH=sm_86
export PATH="$CUDA_HOME/bin:$PATH"
export LD_LIBRARY_PATH="$CUDA_HOME/lib64:$LD_LIBRARY_PATH"
cargo build --release --locked --features blas,cuda,libmvec
```

`cuda` 用 nvcc 编译 `cuda/joint.cu`。`CUDA_ARCH` 传给 nvcc 的 `-arch` 参数，应与目标 GPU 匹配。`libmvec` 在 GNU/Linux x86-64 上编译矢量三角函数，运行时选择支持的指令集。非系统目录可配置以下变量。

| 变量 | 用途 |
|---|---|
| `NVCC`、`CC`、`CXX` | CUDA、C 和 CUDA 宿主 C++ 编译器 |
| `CUDA_INCLUDE_DIRS`、`CUDA_LIB_DIRS` | 用冒号分隔的额外头文件和链接库目录 |
| `OPENBLAS_LIB_DIR` | LP64 OpenBLAS 链接目录 |
| `LD_LIBRARY_PATH` | Linux 运行时动态链接器的补充查找路径 |
| `OPENBLAS_NUM_THREADS`、`OMP_NUM_THREADS` | 控制每次计算的 CPU 并行度 |

## 本机程序集成

原生检查使用随程序编译的表格。外部计算通过环境变量或 `~/CrystallographyPrograms` 下的标准路径查找，也可以从 `PATH` 解析。

| 变量 | 对应程序 |
|---|---|
| `ARIADNE_XL` | `ariadne-pro/venv/bin/ariadne-xtal` |
| `ARIADNE_XL_PYTHON` | 可导入 `ariadne_xtal` 的 Python，默认采用上述入口同目录的解释器 |
| `ARIADNE_TWINS` | `ariadne-pro-twins-2.3/ariadne-twin` |
| `ARIADNE_PLATON` | 原程序 `platon`，用于显式选择的兼容调用 |
| `ARIADNE_CHROME` | 生成 PDF 所用的 Chrome、Chromium 或 Edge 可执行文件 |
| `ARIADNE_TUI_COLORS` | `256` 或 `truecolor`，缺省按终端选择 |

AriadneXL 接口在独立 Python 进程中采用 `-I -B` 运行。请将 AriadneXL 安装在所选环境中，可编辑安装的 `.pth` 需指向现有的源码目录。精修任务存放在单独的工作目录，复核入口见 [MCP 手册](../agent.md) 和 [功能对照](CAPABILITIES.md)。

## 制作发行包

用 Python 3.11 或更新版运行源码包中的 `packaging/release.py`。二进制输入目录分别为 `binaries/macos-arm64/ariadne-do` 与 `binaries/linux-x86_64-cuda/ariadne-do`。

```sh
python3 packaging/release.py --binaries /path/to/binaries --output dist
```

只制作源码包可使用 `python3 packaging/release.py --only source --output dist`。脚本按明确的文件列表收集内容并保留执行位。包内 `CONTENTS.txt` 记录文件大小、权限和路径。
