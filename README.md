# iCAMP-Cpp: High-Performance C++ Rewrite of iCAMP Core Algorithms

[![Base Version](https://img.shields.io/badge/Base-iCAMP%201.9.1-blue)](#)
[![Package Version](https://img.shields.io/badge/Version-1.9.1.9002-green)](#)
[![License](https://img.shields.io/badge/License-GPL--2-lightgrey)](LICENSE)

**English** | [简体中文](docs/zh-CN/README.md)

This branch (`cpp`) provides an unofficial **C++17 (Rcpp + OpenMP)** accelerated implementation (package version `1.9.1.9002`) of the official **iCAMP `v1.9.1`** R package ([Ning et al., 2020, *Nature Communications*](https://doi.org/10.1038/s41467-020-18560-z)) for inferring community assembly mechanisms by phylogenetic bin-based null model analysis. The upstream R repository ([DaliangNing/iCAMP1](https://github.com/DaliangNing/iCAMP1)) is preserved intact on the `master` branch.

Core computational bottlenecks—including phylogenetic distance calculation, phylogenetic binning, phylogenetic/taxonomic null model randomizations, and process aggregation—are rewritten as multi-threaded C++ kernels. The package achieves **tens- to hundreds-fold speedups** and substantially reduces peak memory consumption on large datasets while **preserving full compatibility with the original R function names, argument signatures, output structures, and default numerical behavior**.

> **Notice**: This is an unofficial modified version licensed under **GPL-2**. The C++ refactoring, static code auditing, automated equivalence verification suite, and documentation were completed with the assistance of AI coding assistants and verified systematically against official `iCAMP v1.9.1` via bit-level comparisons, statistical distribution tests, and empirical dataset benchmarks (see `docs/` and `tests/reports/20261228-035300/`). Please report any issues with this accelerated version to this repository rather than the original author or upstream repository.

---

## 1. Key Features & C++ Acceleration Scope

In the original pure-R implementation, runtime is dominated by forced `gc()` calls inside every randomization iteration, repeated PSOCK cluster creation/teardown per bin, dense operations on sparse community matrices, and full 4D randomization arrays held in memory. This rewrite resolves these bottlenecks through sparse vectorized computation, streaming online statistics, OpenMP thread-level parallelism, and chunked aggregation.

| Category | C++-Accelerated Functions |
|---|---|
| Phylogenetic Trees & Distances | `pdist.big`, `pdist.p`, `tree.path`, `tree.droot`, `maxbigm`, `taxa.binphy.big`, `taxa.binphy.big.cm` |
| Phylogenetic Diversity & Null Models | `bNRIn.p`, `bNTIn.p`, `NRI.p`, `NTI.p`, `bNRI.bin.big`, `bNTI.bin.big`, `bNTI.big`, `bmntd`, `bmntd.big`, `mntdn` |
| Taxonomic Null Models | `RC.pc`, `RC.bin.bigc` (Bray–Curtis by default; all 22 `vegdist` metrics + 14 `decostand` / custom `transform.method` via `options(iCAMP.cpp.taxo = TRUE)`) |
| Metacommunity (`*.cm`) Suite | `bNRI.cm`, `bNTI.cm`, `bNRI.big.cm`, `bNTI.big.cm`, `bNRI.bin.cm`, `bNTI.bin.cm`, `NRI.cm`, `NTI.cm`, `NRI.cm.big`, `NTI.cm.big`, `RC.cm`, `RC.bin.cm` |
| End-to-End Pipelines | `icamp.big` (all core steps accelerated); `icamp.cm`, `icamp.cm2`, `qpen.cm` (all underlying null models & binning accelerated; outer orchestration remains in R) |

---

## 2. Installation & Quick Start

For full dependency requirements, Windows precompiled binaries, cross-platform source builds, and side-by-side installation with upstream `iCAMP`, see **[INSTALL.md](INSTALL.md)**.

### Install from GitHub Source

Requires a C++17 compiler with OpenMP support (Rtools on Windows; GCC/Clang on Linux/macOS):

```r
# 1. Install runtime and build dependencies
install.packages(c(
  "remotes", "Rcpp", "BH", "bigmemory", "vegan", "permute",
  "ape", "DirichletReg", "data.table", "Hmisc", "minpack.lm", "nortest"
))

# 2. Install iCAMP-Cpp from the cpp branch
remotes::install_github("DarkgreenWorld/iCAMP1", ref = "cpp", subdir = "iCAMP")
```

Windows users without Rtools can install the precompiled binary package directly from `packages/iCAMP_1.9.1.9002.zip` (built with R 4.3.3 UCRT + Rtools43; see [INSTALL.md](INSTALL.md) for compatibility notes and side-by-side library setup):

```r
install.packages("path/to/packages/iCAMP_1.9.1.9002.zip", repos = NULL, type = "win.binary")
```

### Basic Usage

Existing `iCAMP` scripts run without modification:

```r
library(iCAMP)
packageVersion("iCAMP")  # should return '1.9.1.9002'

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

For standalone functions without an `nworker` argument (`bmntd`, `bmntd.big`, `mntdn`), control thread count via:

```r
options(iCAMP.threads = 8)
```

---

## 3. Parallelism, Randomness & Reproducibility

### 3.1 Multi-Threaded Parallelism

- On the C++ fast path, `nworker` specifies the number of **OpenMP threads** instead of spawning multiple R worker processes (PSOCK cluster).
- Results are **strictly thread-count invariant** for nearly all functions (e.g., `nworker = 1` and `nworker = 8` produce bit-identical results).
- **Single exception (inherited from `v1.9.1`)**: `NRI.cm`, `NRI.cm.big`, `NTI.cm.big`, `bNRI.big.cm`, and `bNTI.big.cm` (and pipelines calling them: `icamp.cm`, `icamp.cm2`, `qpen.cm`) draw from R's main RNG stream when `nworker = 1` to match `v1.9.1` single-process behavior, and use the C++ PRNG when `nworker >= 2`. Outputs are statistically equivalent between `nworker = 1` and `nworker >= 2`, and bit-identical across all thread counts `>= 2`.

### 3.2 RNG Streams & Numerical Equivalence

| Function Group | Functions | RNG Mechanism | Equivalence vs. Official `v1.9.1` |
|---|---|---|---|
| Main-process permutations in `v1.9.1` | `bNRIn.p`, `NRI.p`, `NTI.p`, `bNRI.bin.big`, `bNTI.bin.big`, `bNTI.big` (plus the `nworker = 1` `*.cm` functions above) | Same R main RNG stream | Under the same `set.seed()`: observed values, RC, Confidence, bins, and special-case values are **bit-identical**; SES (βNRI/βNTI) may differ only in the last floating-point digit (`< 1e-14`) due to streaming variance accumulation |
| Worker-process sampling in `v1.9.1` | `RC.pc`, `RC.bin.bigc`, `bNTIn.p`, and multi-threaded `*.cm` functions | Deterministic counter-based C++ PRNG (`xoshiro256++`) | Not reproducible via `set.seed()` in `v1.9.1`; now **fully reproducible via `set.seed()` and thread-invariant**, with **identical statistical distribution** |

> **Note**: Calling `RC.pc`, `RC.bin.bigc`, `bNTIn.p`, or multi-threaded `*.cm` functions directly consumes two random numbers from R's main RNG stream to seed the C++ generator. Inside `icamp.big`, R's `.Random.seed` is automatically saved and restored so subsequent `bNRI` permutations remain unaffected.

---

## 4. Legacy Compatibility Mode & Bug-Fix Switch

Independent code auditing identified 28 edge-case defects in official `iCAMP v1.9.1` (documented in [docs/audit_report.md](docs/audit_report.md) and [iCAMP/NEWS.md](iCAMP/NEWS.md)). Behavior is controlled via `options(iCAMP.legacy = ...)`:

- **Default: `options(iCAMP.legacy = TRUE)`**
  - Faithfully reproduces `v1.9.1` behavior—including known edge-case quirks, warnings, and errors—for strict backward compatibility with published pipelines.
  - **Sole default exception**: On malformed trees containing cycles, disconnected nodes, or non-`cladewise` edge order (which cause `v1.9.1` to loop infinitely and exhaust memory), this version stops with an informative error suggesting `ape::reorder.phylo(tree, "cladewise")`.
- **Corrected Mode: `options(iCAMP.legacy = FALSE)`**
  - Enables fixes on the C++ path for known `v1.9.1` defects, including single-species sample abundance `+1` bias in Bray–Curtis null models, ignored within-bin relative abundance when `unit.sum = NULL` in `RC.bin.bigc` / `RC.bin.cm`, `sig.index = "bNRI"` / `"bNTI"` special-case bugs, polytomy bin-merging distance offset, errors on zero small bins / single bin / `loop + SES`, and species-distance misalignment in `bNRI/bNTI.bin.cm`.

> On standard datasets (binary phylogenetic trees, no single-species samples, default arguments), both modes typically produce bit-identical results.

---

## 5. C++ Fast Path, Opt-In Extended Switches & Automatic Fallback

To guarantee 100% compatibility across arbitrary non-standard inputs, function entry guards route **regular inputs to the C++ fast path** and transparently fall back to the preserved `v1.9.1` R implementation ([iCAMP/R/legacy_v191.R](iCAMP/R/legacy_v191.R))—producing identical outputs at original R speed—for rare or non-standard cases.

### 5.1 Opt-In Extended C++ Switches

Two optional switches (both **`FALSE` by default**) enable C++ acceleration for extended taxonomic metrics and R edge-case inputs:

- **`options(iCAMP.cpp.taxo = TRUE)` — Non-Bray `taxo.metric` & `transform.method`**
  - Accelerates all **22 `vegan::vegdist()` metrics** and **14 sample-preserving `vegan::decostand()` string transforms** (plus a main-thread-safe batched C++ sampling/distance path for custom R `transform.method` functions; row-dropping `"alr"` falls back to R) across `RC.pc`, `RC.bin.bigc`, `RC.cm`, `RC.bin.cm`, and pipelines (`icamp.big`, `icamp.cm`, `icamp.cm2`, `qpen`, `qpen.cm`).
  - **Custom R Function Warning**: Because OpenMP C++ threads cannot safely invoke user-defined R functions directly, passing a custom R function to `transform.method` emits a warning noting that it executes sequentially on the R main thread between C++ OpenMP batches (ensure the custom function is side-effect-free).
- **`options(iCAMP.cpp.edge = TRUE)` — R Edge-Case Inputs**
  - Enables the C++ path for three edge-case inputs while preserving analytical equivalence with `v1.9.1`:
    1. `table()` / `xtabs()` objects and matrices with named `dimnames`;
    2. Single-species samples with `exclude.conspecifics = TRUE` (`bmntd`, `bmntd.big`, `bNTIn.p`, `bNTI.bin.big`, `bNTI.big`, `bNTI.cm`, `bNTI.big.cm`, `bNTI.bin.cm`), matching exact `Inf` / `NaN` / `NA` behavior;
    3. Duplicate species assigned to multiple bins (or repeated within a bin) in `sp.bin` (`RC.bin.bigc` / `RC.bin.cm`).

### 5.2 Automatic Fallback Cases

The following inputs automatically fall back to `v1.9.1` R code:

- Community or distance matrices containing `NA`/`NaN`/`Inf`, negative values, or `na.zero = FALSE`;
- Positive distances or relative abundances in `(0, 1e-40)`, or non-double / asymmetric `big.matrix`;
- `options(matprod)` set to values other than `"default"` or `"blas"`;
- Any of the cases in Section 5.1 when their corresponding opt-in switch is `FALSE` (the default).

---

## 6. Benchmark Summary & Memory Tips

Detailed methodology, memory peaks, and raw measurements are provided in **[docs/benchmark.md](docs/benchmark.md)**:

| Dataset / Scale | Function | Official `v1.9.1` | C++ `v1.9.1.9002` | Speedup |
|---|---|---:|---:|---:|
| Small synthetic (24 samples × 100 taxa, `rand = 1,000`) | `icamp.big` | 2.5 min | **0.69 s** | **220×** |
| Small synthetic (24 samples × 100 taxa, `rand = 1,000`) | `icamp.cm` | 2.5 min | **0.67 s** | **227×** |
| Medium synthetic (200 samples × 5,000 taxa, `rand = 1,000`) | `icamp.big` | ~2.1 h (extrapolated) | **24.48 s** | **~304×** |
| Public groundwater dataset (91 samples × 28,644 OTUs, 262 bins, `rand = 1,000`) | `icamp.big` | ~4.2 h (4 workers, extrapolated) | **23.7 s** (8 threads) | **~317–635×** |
| Large stress test (1,000 samples × 20,000 taxa, 201 bins, `rand = 1,000`) | `icamp.big` | ≥ 8.0 h (βNRI only, extrapolated) | **21.8 min** (6 threads, 4.7 GB private peak) | **≥ 22×** |

**Memory optimization for large sample counts**: With hundreds to thousands of samples, set `temp.save = FALSE`, `detail.save = FALSE`, `detail.null = FALSE`, and consider increasing `bin.size.limit` to reduce the total number of bins.

---

## 7. Repository Structure

| Path | Description |
|---|---|
| `iCAMP/` | Complete R package source (`src/` C++17 kernels, `R/` wrappers & `legacy_v191.R`, `NEWS.md`) |
| `packages/` | Pre-packaged installers (`iCAMP_1.9.1.9002.zip` for Windows and cross-platform `iCAMP_1.9.1.9002.tar.gz`) |
| `Examples/` | Official upstream tutorial example datasets and scripts (`SimpleOTU/`, `Debug/`) |
| `docs/` | Code audit ([audit_report.md](docs/audit_report.md)), benchmark report ([benchmark.md](docs/benchmark.md)), architecture decisions ([decisions.md](docs/decisions.md)), milestones ([progress.md](docs/progress.md)), and verification logs (`logs/`) |
| `tests/` | Automated verification suite, reference fixtures (`fixtures/`), and acceptance report (`reports/20261228-035300/`) |
| `tools/` | Build, check, and `legacy_v191.R` generation helper scripts |
| [INSTALL.md](INSTALL.md) | Installation, coexistence, and troubleshooting guide |
| `LICENSE` | GPL-2 License |

> **Data Provenance**: Datasets under `Examples/` and `tests/fixtures/` consist exclusively of official upstream examples, publicly released benchmark data, and synthetic test fixtures.

---

## 8. Development Note & Citation

### AI-Assisted Refactoring Disclosure

The C++17 core refactoring, multi-round static code audits, automated equivalence testing framework, and documentation on this `cpp` branch were developed with the assistance of AI coding assistants and verified through comprehensive bit-level comparisons and real-dataset benchmarks against official `iCAMP v1.9.1`. For production scientific analyses, users are encouraged to review [docs/audit_report.md](docs/audit_report.md) and run the smoke test in [INSTALL.md](INSTALL.md) locally.

### Citation

If you use iCAMP in your research, please cite the original methodology paper:

> Ning, D., Yuan, M., Wu, L., Zhang, Y., Guo, X., Zhou, X., Yang, Y., Arkin, A. P., Firestone, M. K., & Zhou, J. (2020). A quantitative framework reveals ecological drivers of grassland microbial community assembly in response to warming. *Nature Communications*, 11, 4717. https://doi.org/10.1038/s41467-020-18560-z

Upstream official repository: https://github.com/DaliangNing/iCAMP1
