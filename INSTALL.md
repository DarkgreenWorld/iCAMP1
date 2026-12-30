# iCAMP-Cpp Installation & Deployment Guide

**English** | [简体中文](docs/zh-CN/INSTALL.md)

This guide covers installation options, side-by-side coexistence with upstream `iCAMP`, verification steps, and troubleshooting for the **iCAMP C++ accelerated release** (package version `1.9.1.9002`, based on official `iCAMP v1.9.1`) on Windows, Linux, and macOS.

---

## 1. Environment & Dependency Requirements

### 1.1 Runtime Dependencies

- **R version**: `R >= 3.5` (`R >= 4.2` recommended).
- **Required R packages**:
  `Rcpp`, `bigmemory`, `vegan`, `permute`, `ape`, `DirichletReg`, `data.table`, `Hmisc`, `minpack.lm`, `nortest`

Install all runtime dependencies in R with a single command:

```r
install.packages(c(
  "Rcpp", "bigmemory", "vegan", "permute", "ape",
  "DirichletReg", "data.table", "Hmisc", "minpack.lm", "nortest"
))
```

### 1.2 Source Compilation Requirements

- **Build-time R packages**: `BH` (Boost headers: `install.packages("BH")`); `remotes` is also required when installing directly from GitHub.
- **C++17 compiler with OpenMP support**:
  - **Windows**: Install **Rtools** matching your major R version (e.g., Rtools43 for R 4.3, Rtools44 for R 4.4, Rtools45 for R 4.5).
  - **Linux**: Install `g++` (GCC >= 7, supporting `-std=c++17` and `-fopenmp`) and standard build utilities (e.g., `build-essential`).
  - **macOS**: Install Xcode Command Line Tools and an OpenMP runtime (e.g., install `libomp` via Homebrew and configure OpenMP flags in `~/.R/Makevars`).

> **Platform Verification Note**: This release has been verified on **Windows (x64)** under **R 4.6.2 + Rtools45** (29 core automated verification suites) and **R 4.3.3 UCRT + Rtools43 (GCC 12.3.0)** (precompiled Windows binary and extended C++ switch verification). Linux and macOS have not yet been tested on live hardware; users on those platforms are advised to install from source and run the smoke test in Section 4.

---

## 2. Installation Methods

> **Note**: Installing into the default R library **overwrites** the official `iCAMP` package of the same name. If you wish to keep both official `iCAMP` and `iCAMP-Cpp` available for benchmarking or reproducibility checks, see [Section 3: Side-by-Side Installation with Official iCAMP](#3-side-by-side-installation-with-official-icamp) first.

### Option 1: Install from GitHub Source

```r
install.packages(c("remotes", "BH"))
remotes::install_github("DarkgreenWorld/iCAMP1", ref = "cpp", subdir = "iCAMP")
```

### Option 2: Windows Precompiled Binary Package

No Rtools required. Intended for Windows (x64) UCRT builds of R (`packages/iCAMP_1.9.1.9002.zip` is compiled on `R 4.3.3 UCRT` + `Rtools43`; other UCRT releases such as `R 4.4.x`, `4.5.x`, and `4.6.x` typically load cleanly with only a build-version notice). Download `packages/iCAMP_1.9.1.9002.zip` from this repository and run in R:

```r
install.packages(
  "path/to/packages/iCAMP_1.9.1.9002.zip",
  repos = NULL,
  type  = "win.binary"
)
```

> If a dynamic-library compatibility error occurs across R major versions, install from source using Option 1 or Option 3 instead.

### Option 3: Build from Local Source Tarball or Cloned Repository

1. Install the build-time dependency `BH`:

```r
install.packages("BH")
```

2. Install from `packages/iCAMP_1.9.1.9002.tar.gz`:

```r
install.packages(
  "path/to/packages/iCAMP_1.9.1.9002.tar.gz",
  repos = NULL,
  type  = "source"
)
```

Or run `R CMD INSTALL` directly on a cloned copy of the repository:

```bash
git clone -b cpp https://github.com/DarkgreenWorld/iCAMP1.git
R CMD INSTALL iCAMP1/iCAMP
```

---

## 3. Side-by-Side Installation with Official iCAMP

For benchmarking or reproducibility studies, install the C++ version into a dedicated library directory so it stays completely isolated from the official `iCAMP` package in your default library:

```r
# 1. Create a dedicated library directory
cpp_lib <- "path/to/Rlib-iCAMP-cpp"
dir.create(cpp_lib, recursive = TRUE, showWarnings = FALSE)

# 2. Install into the dedicated library (for source installs, use type = "source" and .tar.gz)
install.packages(
  "path/to/packages/iCAMP_1.9.1.9002.zip",
  lib   = cpp_lib,
  repos = NULL,
  type  = "win.binary"
)
# Or install directly from GitHub into the dedicated library:
# remotes::install_github("DarkgreenWorld/iCAMP1", ref = "cpp", subdir = "iCAMP", lib = cpp_lib)

# 3. Load explicitly via lib.loc
library(iCAMP, lib.loc = cpp_lib)
packageVersion("iCAMP")  # should return '1.9.1.9002'
```

To switch back to the official `iCAMP` package, restart your R session and run `library(iCAMP)`.

---

## 4. Installation Verification

Run the built-in smoke test below to confirm that the compiled C++ library and multi-threaded pipeline operate properly:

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

Successful execution printing the 5 community assembly process proportions (summing to 1) confirms a working installation.

---

## 5. Running the Automated Verification Suite

The `tests/` directory contains the full equivalence and benchmark verification scripts along with read-only fixtures (`tests/fixtures/`, verifiable via `checksums.sha256`). To re-run the verification suite locally:

1. Install official `iCAMP 1.9.1` and `iCAMP 1.9.1.9002` into separate R library directories;
2. Set the environment variable `ICAMP_ROOT` to the repository root, configure the library paths in `tests/run_all_verification.R`, and execute the verification runner.

To verify the optional extended switches (`iCAMP.cpp.taxo` and `iCAMP.cpp.edge`) standalone on synthetic and built-in `example.data`:

```bash
Rscript tests/test_extended_cpp.R
```

---

## 6. Troubleshooting

1. **Warning on load: `package 'iCAMP' was built under R version 4.3.3`**
   - This is a standard R notice when loading a binary package built under R 4.3.3 UCRT on newer R versions (e.g., R 4.4/4.5/4.6). If the smoke test in Section 4 succeeds, the package is safe to use. To eliminate the warning or resolve any ABI mismatch, reinstall from source.
2. **Source build fails with missing `boost/...` headers**
   - Run `install.packages("BH")` and retry the source installation.
3. **Windows source build reports `Rtools is required to build R packages`**
   - Install the Rtools version matching your R installation from CRAN and restart R, or install the precompiled Windows binary using Option 2.
4. **How to uninstall and restore official CRAN `iCAMP`**
   - Run `remove.packages("iCAMP")` followed by `install.packages("iCAMP")`.
