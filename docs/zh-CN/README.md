# iCAMP-Cpp：iCAMP 核心算法的 C++ 高性能实现

[![Base Version](https://img.shields.io/badge/Base-iCAMP%201.9.1-blue)](#)
[![Package Version](https://img.shields.io/badge/Version-1.9.1.9002-green)](#)
[![License](https://img.shields.io/badge/License-GPL--2-lightgrey)](../../LICENSE)

[English](../../README.md) | **简体中文**

本分支（`cpp`）是基于群落组装机制分析工具包 **iCAMP**（[Ning et al., 2020, *Nature Communications*](https://doi.org/10.1038/s41467-020-18560-z)）官方 `v1.9.1` 版本的非官方 **C++17（Rcpp + OpenMP）** 高性能重写版本（包版本号 `1.9.1.9002`）。上游原始 R 仓库（[DaliangNing/iCAMP1](https://github.com/DaliangNing/iCAMP1)）完整保留于 `master` 分支。

本实现将系统发育距离计算、谱系分箱、谱系与分类零模型随机化及结果聚合等核心计算模块重写为多线程 C++ 内核，在**完全保持原有 R 函数名、参数签名、返回结构及默认数值行为兼容**的前提下，实现了数十倍至数百倍的计算提速，并大幅降低了大规模数据集的内存占用。

> **声明**：本版本为非官方加速修改版，沿用原包的 **GPL-2** 开源许可证。本项目的 C++ 重构实现、代码审查、自动化等价性验证与文档整理工作均在 AI 编程助手辅助下完成，并已通过与官方 `iCAMP v1.9.1` 的系统数值对拍、统计分布检验及真实数据集基准测试（详见 `docs/` 与 `tests/reports/20261228-035300/`）。使用本加速版过程中如遇任何问题，请在本仓库提交 Issue，**切勿向原作者 Daliang Ning 或官方 iCAMP 仓库反馈**。

---

## 1. 核心特性与 C++ 加速覆盖范围

原版纯 R 实现的耗时主要源于每次随机化循环内强制调用 `gc()`、按 bin 反复启停 PSOCK 多进程集群、对稀疏群落执行稠密运算以及缓存四维随机化数组。本版本通过稀疏向量化运算、流式在线统计、OpenMP 线程级并行与分块聚合，全面覆盖以下核心函数：

| 模块分类 | 已完成 C++ 重写的函数 |
|---|---|
| 谱系树与距离矩阵 | `pdist.big`, `pdist.p`, `tree.path`, `tree.droot`, `maxbigm`, `taxa.binphy.big`, `taxa.binphy.big.cm` |
| 系统发育多样性与零模型 | `bNRIn.p`, `bNTIn.p`, `NRI.p`, `NTI.p`, `bNRI.bin.big`, `bNTI.bin.big`, `bNTI.big`, `bmntd`, `bmntd.big`, `mntdn` |
| 分类学零模型 | `RC.pc`, `RC.bin.bigc`（默认加速 Bray–Curtis；开启 `options(iCAMP.cpp.taxo = TRUE)` 后覆盖全部 22 种 `vegdist` 距离与 14 种 `decostand` / 自定义 `transform.method`） |
| 多元群落（Metacommunity）系列 | `bNRI.cm`, `bNTI.cm`, `bNRI.big.cm`, `bNTI.big.cm`, `bNRI.bin.cm`, `bNTI.bin.cm`, `NRI.cm`, `NTI.cm`, `NRI.cm.big`, `NTI.cm.big`, `RC.cm`, `RC.bin.cm` |
| 端到端分析主流程 | `icamp.big`（全核心环节加速）；`icamp.cm`, `icamp.cm2`, `qpen.cm`（底层零模型与分箱全部加速，外层流程编排保留原版 R 结构） |

---

## 2. 安装与快速开始

完整的依赖清单、Windows 预编译包安装、跨平台源码编译及与原版共存配置，请参阅 **[INSTALL.md](INSTALL.md)**。

### 从 GitHub 源码安装

```r
# 1. 安装运行时与编译期依赖
install.packages(c(
  "remotes", "Rcpp", "BH", "bigmemory", "vegan", "permute",
  "ape", "DirichletReg", "data.table", "Hmisc", "minpack.lm", "nortest"
))

# 2. 从本仓库 cpp 分支安装 iCAMP-Cpp
remotes::install_github("DarkgreenWorld/iCAMP1", ref = "cpp", subdir = "iCAMP")
```

Windows 用户若未安装 Rtools，也可直接下载 `packages/iCAMP_1.9.1.9002.zip` 本地安装（详见 [INSTALL.md](INSTALL.md)）。

### 基本用法

安装完成后，既有分析脚本无需任何改动即可直接获得 C++ 加速：

```r
library(iCAMP)
packageVersion("iCAMP")  # 应输出 '1.9.1.9002'

set.seed(123)
res <- icamp.big(
  comm           = comm,
  tree           = tree,
  pd.wd          = "path/to/pd_dir",
  rand           = 1000,
  nworker        = 8,
  bin.size.limit = 24
)
```

对于未提供 `nworker` 参数的独立函数（`bmntd`、`bmntd.big`、`mntdn`），可通过全局选项指定线程数：

```r
options(iCAMP.threads = 8)
```

---

## 3. 并行机制、随机性与可复现性

### 3.1 多线程并行

- 在 C++ 路径中，`nworker` 表示 **OpenMP 线程数**，不再创建多个独立 R 子进程（PSOCK 集群）。
- 绝大多数函数的输出**完全不依赖线程数**（例如 `nworker = 1` 与 `nworker = 8` 逐位一致）。
- **唯一例外**：为兼容原版 `v1.9.1` 单进程随机流，`NRI.cm`、`NRI.cm.big`、`NTI.cm.big`、`bNRI.big.cm`、`bNTI.big.cm`（及调用它们的 `icamp.cm`、`icamp.cm2`、`qpen.cm`）在 `nworker = 1` 时沿用 R 主随机流，与多线程（`nworker >= 2`）下的具体随机序列不同，但统计分布严格等价；`nworker >= 2` 的不同线程数之间无差异。

### 3.2 随机数流与数值等价性

| 函数类别 | 涉及函数 | 随机数机制 | 与原版 `v1.9.1` 的一致性 |
|---|---|---|---|
| 原版主进程抽样 | `bNRIn.p`, `NRI.p`, `NTI.p`, `bNRI.bin.big`, `bNTI.bin.big`, `bNTI.big`（及 `nworker = 1` 时的部分 `*.cm` 函数） | 沿用 R 主随机流 | 相同 `set.seed()` 下：观测值、RC、Confidence、分箱及特殊值**逐位一致**；SES（βNRI/βNTI）因流式方差累加仅可能存在末位舍入差（实测 `< 1e-14`） |
| 原版多进程抽样 | `RC.pc`, `RC.bin.bigc`, `bNTIn.p` 及多线程 `*.cm` 函数 | C++ 确定性计数器式生成器（`xoshiro256++`） | 原版无法由 `set.seed()` 复现；本版本**支持 `set.seed()` 精确复现且与线程数无关**，与原版在**统计分布上严格等价** |

> **说明**：直接单独调用 `RC.pc`、`RC.bin.bigc`、`bNTIn.p` 或多线程 `*.cm` 函数时，会消耗 R 主随机流 2 个数用于派生 C++ 种子；在 `icamp.big` 内部调用时会自动保存并恢复 R 主随机流状态，避免干扰后续 `bNRI` 随机序列。

---

## 4. 兼容模式与已知缺陷修正开关

在独立审计中确认原版 `v1.9.1` 存在 28 项边界条件缺陷（详见 [audit_report.md](audit_report.md) 第 4 节及 [iCAMP/NEWS.md](../../iCAMP/NEWS.md)）。本版本通过 `options(iCAMP.legacy = ...)` 提供两种模式：

- **默认模式：`options(iCAMP.legacy = TRUE)`**
  - 严格保持与原版 `v1.9.1` 一致的数值、警告与报错行为，确保与历史流水线和已发表结果对齐。
  - **唯一默认例外**：对含环路、断链或非 `cladewise` 边序而会导致原版陷入死循环并持续泄漏内存的异常进化树，默认直接报错终止并提示使用 `ape::reorder.phylo(tree, "cladewise")` 预处理。
- **修正模式：`options(iCAMP.legacy = FALSE)`**
  - 在 C++ 路径下启用对原版已知缺陷的修正，包括单物种样本在 Bray–Curtis 零模型中总个体数多加 1、`RC.bin.bigc` / `RC.bin.cm` 在 `unit.sum = NULL` 时未生效、`sig.index = "bNRI"` / `"bNTI"` 特殊修正错误、多分叉树小 bin 合并路径偏差、无小 bin / 单 bin / `loop + SES` 报错，以及 `bNRI/bNTI.bin.cm` 物种与距离错位等问题。

> 在常规标准数据集（二叉进化树、无单物种样本、默认参数）下，两种模式的计算结果通常逐位一致。

---

## 5. C++ 快速路径、扩展加速开关与自动回退机制

各函数入口会对输入参数与数据规范性进行检查；**常规规整数据全部命中 C++ 快速路径**，罕见或非常规输入默认自动回退至保留的 `v1.9.1` 原版 R 代码（[iCAMP/R/legacy_v191.R](../../iCAMP/R/legacy_v191.R)）执行，以保证结果完全兼容。

### 5.1 可选扩展 C++ 加速开关

提供两个独立的可选开关（默认均为 **`FALSE`**），供需要加速扩展分类学指标或特定边角输入的用户显式启用：

- **`options(iCAMP.cpp.taxo = TRUE)` — 非 Bray 分类学距离与 `transform.method` 加速**
  - 在 `RC.pc`、`RC.bin.bigc`、`RC.cm`、`RC.bin.cm` 及上层流程（`icamp.big`、`icamp.cm`、`icamp.cm2`、`qpen`、`qpen.cm`）中启用 C++17 + OpenMP 加速，覆盖全部 **22 种 `vegan::vegdist()` 距离指标** 与 **14 种保持样本数的 `vegan::decostand()` 变换**（并为自定义 R `transform.method` 函数提供主线程安全批处理 C++ 抽样/算距路径；会删减样本行的 `"alr"` 自动回退至 R）。
  - **自定义 R 函数警告**：当传入**自定义 R 函数**作为 `transform.method` 时，由于 OpenMP C++ 多线程无法安全回调用户自定义 R 函数，运行时会输出警告，并在 C++ 并行批次之间于 R 主线程顺序执行该函数（请确保自定义函数无副作用）。
- **`options(iCAMP.cpp.edge = TRUE)` — 3 类 R 边角输入加速**
  - 在保持与原版 `v1.9.1` 分析结果严格等价的前提下，使以下 3 类边角输入直接命中 C++ 快速路径：
    1. `table()` / `xtabs()` 对象及 `dimnames` 自带维度名属性的矩阵；
    2. 含单物种样本且设置 `exclude.conspecifics = TRUE`（`bmntd`、`bmntd.big`、`bNTIn.p`、`bNTI.bin.big`、`bNTI.big`、`bNTI.cm`、`bNTI.big.cm`、`bNTI.bin.cm`），精确对齐原版 `Inf` / `NaN` / `NA` 分析结果；
    3. `sp.bin` 中同一物种被重复归入多个 bin（或在同 bin 内重复出现）的情形（`RC.bin.bigc` / `RC.bin.cm`）。

### 5.2 自动回退情形

以下情形会自动回退至原版 `v1.9.1` R 代码执行：

- 群落矩阵或距离矩阵含 `NA`/`NaN`/`Inf`、负值，或设置 `na.zero = FALSE`；
- 距离值或相对丰度落在 `(0, 1e-40)` 极小区间，或 `big.matrix` 非双精度/非对称；
- `options(matprod)` 非 `"default"` / `"blas"`；
- 第 5.1 节所述场景在其对应扩展开关为默认的 `FALSE` 时。

---

## 6. 性能基准与内存建议

完整测试方案与原始数据见 **[benchmark.md](benchmark.md)**：

| 规模与数据集 | 函数 | 原版 `v1.9.1` | C++ 重写版 | 加速倍数 |
|---|---|---:|---:|---:|
| 小档模拟（24 样本 × 100 物种，`rand = 1,000`） | `icamp.big` | 2.5 分钟 | **0.69 秒** | **220×** |
| 小档模拟（24 样本 × 100 物种，`rand = 1,000`） | `icamp.cm` | 2.5 分钟 | **0.67 秒** | **227×** |
| 中档模拟（200 样本 × 5,000 物种，`rand = 1,000`） | `icamp.big` | 约 2.1 小时（外推） | **24.48 秒** | **约 304×** |
| 公开地下水数据（91 样本 × 28,644 OTU，262 bins，`rand = 1,000`） | `icamp.big` | 约 4.2 小时（4 进程外推） | **23.7 秒**（8 线程） | **约 317–635×** |
| 大档压测（1,000 样本 × 20,000 物种，201 bins，`rand = 1,000`） | `icamp.big` | 至少 8.0 小时（仅 βNRI 外推） | **21.8 分钟**（6 线程，私有峰值 4.7 GB） | **至少 22×** |

**大样本内存优化建议**：当样本量达数百至上千时，若内存紧张，可设置 `temp.save = FALSE`、`detail.save = FALSE`、`detail.null = FALSE`，并适度增大 `bin.size.limit` 以减少 bin 总数。

---

## 7. 仓库目录结构

| 目录 / 文件 | 说明 |
|---|---|
| `iCAMP/` | R 包完整源码（`src/` 为 C++17 核心，`R/` 为分发层与 `legacy_v191.R`，`NEWS.md` 为变更日志） |
| `packages/` | 预打包发行文件（Windows 二进制包 `iCAMP_1.9.1.9002.zip` 与跨平台源码包 `iCAMP_1.9.1.9002.tar.gz`） |
| `Examples/` | 上游官方教学示例数据与脚本（`SimpleOTU/`、`Debug/`） |
| `docs/` | 技术报告（[audit_report.md](audit_report.md)、[benchmark.md](benchmark.md)、[decisions.md](decisions.md)、[progress.md](progress.md)）与验证日志（`logs/`） |
| `tests/` | 自动化验证脚本、测试基准（`fixtures/`）与验收报告（`reports/20261228-035300/`） |
| `tools/` | 编译、检查与 `legacy_v191.R` 生成辅助脚本 |
| [INSTALL.md](INSTALL.md) | 安装、多版本共存与常见问题排查指南 |
| `LICENSE` | GPL-2 开源许可证 |

> **数据说明**：本仓库 `Examples/` 与 `tests/fixtures/` 中的数据均来自上游官方示例、公开发表数据集及合成测试基准。

---

## 8. 开发说明、参考文献与致谢

### AI 辅助开发声明

本仓库 `cpp` 分支中的 C++17 核心算法重写、多轮静态代码审计、等价性测试套件构建以及技术文档整理，均在人工智能助手（AI Coding Assistants）的辅助下完成，并经过严格的自动化逐位对拍与多规模真实数据集实测校验。对于科研生产用途，仍建议结合 [audit_report.md](audit_report.md) 与 [INSTALL.md](INSTALL.md) 中的冒烟测试进行本地复核。

### 参考文献

若您在科研工作中使用了 iCAMP 方法，请引用原作者的原始论文：

> Ning, D., Yuan, M., Wu, L., Zhang, Y., Guo, X., Zhou, X., Yang, Y., Arkin, A. P., Firestone, M. K., & Zhou, J. (2020). A quantitative framework reveals ecological drivers of grassland microbial community assembly in response to warming. *Nature Communications*, 11, 4717. https://doi.org/10.1038/s41467-020-18560-z

上游官方仓库：https://github.com/DaliangNing/iCAMP1
