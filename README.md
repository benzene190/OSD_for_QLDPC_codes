# BB144 量子纠错实验

[English quick start](README.en.md) · [固定列序复现](replication/README.md) · [BP+OSD 扩展实验](bp_osd/README.md)

这里汇集两组独立实现的 BB144 量子存储实验。模型为 [[144,12,12]]，物理 X 错误独立发生，综合征测量理想。所有数据都由本项目生成。

## 第一次运行

在仓库根目录执行。Python 部分需要 Python 3.9 或以上版本，只用标准库。

    python3 run.py test
    python3 run.py reproduce

第一条检查码结构、样本回放、六个列表、错误统计及 BP 历史结果。第二条重新生成固定列序实验的四份 CSV，逐字段对照参考结果。成功后会打印 Replication passed。Windows 可使用 py -3 替代 python3。

运行 C++ 扩展需支持 __uint128_t 的 GCC 或 Clang、C++17 和 POSIX shell。推荐 Linux、macOS 或 Windows 下的 WSL。默认编译器为 c++，可用环境变量 CXX 指定单个编译器路径。

| 根目录命令 | 用途 |
|---|---|
| python3 run.py test --cpp | 运行 Python 测试，编译 C++，用 5,000 个样本检查 42 组 BP 排序与列表组合 |
| python3 run.py bp | 重跑主要 BP、固定列序、逐例配对与提前停止对照，校验计数 |
| python3 run.py bp --all | 包含上述步骤，另跑全部对照和本地计时 |

各子目录的 results/ 是随仓库保存的参考结果。重跑数据写入同级的 rerun/，再次运行会覆盖这些生成文件。Git 默认忽略 rerun/。完整 BP 实验涉及数百万样本，初次确认环境只需运行快速测试。

## 在 GitHub 手动运行

把解压后 BB144-QEC 文件夹里的内容放到仓库根目录，保留隐藏的 .github 目录。将工作流放入默认分支后，在 Actions 中选择 BB144 experiments，再点 Run workflow。需有工作流运行权限。此工作流只在手动触发时运行。

| task 选项 | 执行内容 |
|---|---|
| smoke | Python 测试和 C++ 快速测试 |
| replication | 快速测试及四份论文复现数据 |
| bp | 快速测试及 BP 主实验 |
| bp-all | 快速测试及 BP 全部对照、计时 |
| all | 快速测试、论文复现、BP 全部实验 |

除 smoke 外，成功的运行会把生成的 CSV、TXT 和 DAT 文件保存到该次运行的 bb144-results 产物中。工作流不向分支写入结果。共享运行器的计时会受机器负载影响。

## 从哪组实验入手

### 1. 固定列序下的逻辑类代表元

[replication/results/main.csv](replication/results/main.csv) 按 10 个随机种子列出 50,000 个配对测试样本的统计结果。只需看最后一行即可检查以下数据。

| 解码器 | 候选数 | 逻辑类数 | 逻辑错误次数 |
|---|---:|---:|---:|
| A | 899 | 241 | 6,541 |
| F | 672 | 635 | 6,302 |
| B | 899 | 635 | 5,663 |
| C | 3,082 | 635 | 1,778 |

B、C 各有 822 个样本缺失真实逻辑类。仅 C 成功 3,921 次，仅 B 成功 36 次。A 和 B 的列表长度相同，组成不同。E、E2 依据论文公开描述近似实现，细节和限制见[实验说明](replication/README.md)。

- [bb144_compare.py](replication/bb144_compare.py) 构造量子码、生成四个列表并统计结果。
- [heuristics.py](replication/heuristics.py) 和 [heuristics.csv](replication/results/heuristics.csv) 对应 E、E2 的近似实现及第一批 5,000 样本的测试。
- [lists.csv](replication/results/lists.csv) 含六个方案的候选顺序与逻辑类标签。
- [data.py](replication/data.py) 生成 [simulated.csv](replication/results/simulated.csv)。其中 2,000 条训练记录与 50,000 条测试记录分开标记。十六进制字段按字符串读取。

### 2. BP 历史排序与 OSD 预算

[bp_osd/bb.cpp](bp_osd/bb.cpp) 是入口，各个 .inc 文件对应不同实验。先看 [basis.csv](bp_osd/results/basis.csv) 和 [数据字典](bp_osd/README.md)。该组实验中 CS41 对应前缀列表 A。比较时务必区分 OSD 回退样本的错误次数与所有样本的逻辑错误率。计时取决于编译器和平台，浮点并列决策可能随环境而变。两组实验使用各自的随机数生成器。

## 研究范围

本仓库是对 [Yun Shang, Logical-Space Theory of Ordered-Statistics Decoding for Quantum LDPC Codes](https://arxiv.org/abs/2610.24503) 的独立复现及后续探索。量子码构造见 [Bravyi 等人的 BB 码论文](https://arxiv.org/abs/2308.07915)。未使用论文作者的私有源码或原始样本。结论限于理想综合征下的 X 错误，未测试电路级噪声或专用硬件。
