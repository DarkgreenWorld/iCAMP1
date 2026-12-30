# iCAMP-Cpp 安装与部署指南

[English](../../INSTALL.md) | **简体中文**

本文档提供 **iCAMP C++ 加速版**（版本号 `1.9.1.9002`，基于官方 `iCAMP v1.9.1`）在 Windows、Linux 与 macOS 下的安装方式、多版本共存方案、安装验证及常见问题排查。

---

## 1. 环境与依赖要求

### 1.1 运行时依赖

- **R 版本**：`R >= 3.5`（推荐 `R >= 4.2`）。
- **必需 R 包**：
  `Rcpp`, `bigmemory`, `vegan`, `permute`, `ape`, `DirichletReg`, `data.table`, `Hmisc`, `minpack.lm`, `nortest`

在 R 中一键安装全部运行时依赖：

```r
install.packages(c(
  "Rcpp", "bigmemory", "vegan", "permute", "ape",
  "DirichletReg", "data.table", "Hmisc", "minpack.lm", "nortest"
))
```

### 1.2 源码编译依赖

- **编译期 R 包**：`BH`（Boost 头文件，`install.packages("BH")`）；如直接从 GitHub 安装，另需 `remotes`。
- **C++17 编译器（支持 OpenMP）**：
  - **Windows**：安装与当前 R 主版本对应的 **Rtools**（如 R 4.3 对应 Rtools43，R 4.4 对应 Rtools44，R 4.5 对应 Rtools45）。
  - **Linux**：安装 `g++`（GCC >= 7，支持 `-std=c++17` 与 `-fopenmp`）及基础构建工具（如 `build-essential`）。
  - **macOS**：安装 Xcode Command Line Tools 及 OpenMP 运行库（如通过 Homebrew 安装 `libomp` 并在 `~/.R/Makevars` 中配置 OpenMP 标志）。

> **平台测试说明**：本发行版已在 **Windows (x64)** 的 **R 4.6.2 + Rtools45**（29 项核心自动化验证）与 **R 4.3.3 UCRT + Rtools43 (GCC 12.3.0)**（Windows 预编译包构建及扩展 C++ 开关验证）环境下通过测试；Linux 与 macOS 平台尚未实机验证，建议从源码编译后执行第 4 节冒烟测试。

---

## 2. 安装方式

> **注意**：直接安装至默认 R 包库会**覆盖**同名的官方原版 `iCAMP`。如需同时保留原版与 C++ 版以便对照复现，请先参阅 [第 3 节：与原版 iCAMP 共存安装](#3-与原版-icamp-共存安装)。

### 方式一：从 GitHub 源码编译安装

```r
install.packages(c("remotes", "BH"))
remotes::install_github("DarkgreenWorld/iCAMP1", ref = "cpp", subdir = "iCAMP")
```

### 方式二：Windows 预编译二进制包安装

无需安装 Rtools，适用于 Windows (x64) UCRT 版本 R（`packages/iCAMP_1.9.1.9002.zip` 构建于 `R 4.3.3 UCRT` + `Rtools43`，同属 UCRT 工具链的 `R 4.4.x` / `4.5.x` / `4.6.x` 通常也可直接加载，仅提示构建版本警告）。下载仓库中的 `packages/iCAMP_1.9.1.9002.zip` 后在 R 中运行：

```r
install.packages(
  "path/to/packages/iCAMP_1.9.1.9002.zip",
  repos = NULL,
  type  = "win.binary"
)
```

> 若跨 R 主版本加载时出现动态库兼容报错，请改用方式一或方式三从源码编译安装。

### 方式三：从本地源码压缩包或克隆目录编译安装

1. 安装编译期依赖 `BH`：

```r
install.packages("BH")
```

2. 从 `packages/iCAMP_1.9.1.9002.tar.gz` 安装：

```r
install.packages(
  "path/to/packages/iCAMP_1.9.1.9002.tar.gz",
  repos = NULL,
  type  = "source"
)
```

或在终端中对克隆的仓库目录执行：

```bash
git clone -b cpp https://github.com/DarkgreenWorld/iCAMP1.git
R CMD INSTALL iCAMP1/iCAMP
```

---

## 3. 与原版 iCAMP 共存安装

建议在科研对比与复现阶段将 C++ 版安装至独立库目录，与默认库中的原版 `iCAMP` 完全隔离：

```r
# 1. 创建独立库目录
cpp_lib <- "path/to/Rlib-iCAMP-cpp"
dir.create(cpp_lib, recursive = TRUE, showWarnings = FALSE)

# 2. 安装至独立目录（源码安装可将 type 改为 "source" 并指向 .tar.gz）
install.packages(
  "path/to/packages/iCAMP_1.9.1.9002.zip",
  lib   = cpp_lib,
  repos = NULL,
  type  = "win.binary"
)
# 或从 GitHub 装至独立目录：
# remotes::install_github("DarkgreenWorld/iCAMP1", ref = "cpp", subdir = "iCAMP", lib = cpp_lib)

# 3. 加载时显式指定 lib.loc
library(iCAMP, lib.loc = cpp_lib)
packageVersion("iCAMP")  # 应输出 '1.9.1.9002'
```

需切换回原版 `iCAMP` 时，重启 R 会话后直接执行 `library(iCAMP)` 即可。

---

## 4. 安装验证

运行以下内置示例冒烟测试，确认 C++ 动态库与多线程流程工作正常：

```r
library(iCAMP)
stopifnot(packageVersion("iCAMP") == "1.9.1.9002")

data(example.data)
tmp_pd <- tempfile("icamp_pd_")
dir.create(tmp_pd)

set.seed(123)
out <- icamp.big(
  comm           = example.data$comm,
  tree           = example.data$tree,
  pd.wd          = tmp_pd,
  rand           = 100,
  bin.size.limit = 5,
  nworker        = 2,
  detail.save    = FALSE,
  qp.save        = FALSE,
  temp.save      = FALSE
)

print(colMeans(out$CbMPDiCBraya[, 3:7]))
unlink(tmp_pd, recursive = TRUE)
```

命令顺利完成并输出 5 类生态过程比例（总和为 1）即表明安装成功。

---

## 5. 运行自动化验证套件

仓库 `tests/` 目录包含完整的等价性与基准验证脚本及基准数据（`tests/fixtures/`，可通过 `checksums.sha256` 校验完整性）。如需在本机重跑验证套件：

1. 将官方原版 `iCAMP 1.9.1` 与新版 `1.9.1.9002` 分别安装至独立库目录；
2. 设置环境变量 `ICAMP_ROOT` 指向本仓库根目录，并按本机路径配置 `tests/run_all_verification.R` 中的原版/新版库路径后执行验证脚本。

如需单独验证扩展开关（`iCAMP.cpp.taxo` 与 `iCAMP.cpp.edge`），可直接运行仓库内置的合成与示例数据验证脚本：

```bash
Rscript tests/test_extended_cpp.R
```

---

## 6. 常见问题排查

1. **加载时提示 `package 'iCAMP' was built under R version 4.3.3`**
   - 此为在 R 4.4/4.5/4.6 下加载 R 4.3.3 UCRT 预编译二进制包时的常规版本提示。若第 4 节冒烟测试通过即可正常使用；如需消除警告或出现兼容异常，请采用源码方式重新编译安装。
2. **源码编译提示缺少 `boost/...` 头文件**
   - 执行 `install.packages("BH")` 后重试源码安装。
3. **Windows 源码安装提示 `Rtools is required to build R packages`**
   - 从 CRAN 安装与当前 R 版本匹配的 Rtools 并重启 R 会话，或改用方式二安装 Windows 预编译包。
4. **如何卸载并恢复 CRAN 原版 `iCAMP`**
   - 运行 `remove.packages("iCAMP")` 后执行 `install.packages("iCAMP")` 即可恢复官方原版。
