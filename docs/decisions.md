# Architecture Decisions & Code Review Summary

**English** | [简体中文](zh-CN/decisions.md)

This document records the core architectural decisions, numerical-equivalence policies, parallelism and memory designs, verification criteria, and multi-round independent code review outcomes for the **iCAMP C++ core rewrite** (`iCAMP 1.9.1.9002`, based on official `iCAMP v1.9.1`).

**Core Project Constraints**:
1. Maintain full compatibility with the public R API: function names, argument signatures, and return structures.
2. Under default mode (`options(iCAMP.legacy = TRUE)`), reproduce `v1.9.1` numerical results, warnings, and errors strictly (known defect fixes activate only under `options(iCAMP.legacy = FALSE)`).
3. Never modify read-only verification fixtures or relax acceptance thresholds; verification and benchmark reports are generated programmatically from raw logs and CSV tables.

---

## Part I: Core Architecture Decisions

### ADR-01: Package Naming, Dependencies, and Version Isolation

- **Decision**: Retain the package name `iCAMP` (version `1.9.1.9002`, distinct from CRAN `1.9.1`), built with **C++17 + Rcpp + OpenMP** and `LinkingTo: Rcpp, BH, bigmemory` (`bigmemory` already depends on `Rcpp` and `BH`, adding no heavy external dependencies).
- **Version Isolation**: During development and verification, official `1.9.1` and `1.9.1.9002` are installed into separate R library directories to prevent cross-loading.

### ADR-02: Numerical Equivalence Strategy

To match official `v1.9.1` (Windows reference BLAS) at the floating-point level:

1. **Matrix Multiplication and Distance Accumulation**:
   - Reference BLAS `dgemm`/`dgemv` and `vegan::vegdist` (`manhattan`/`bray`) accumulate in ascending index order without fused multiply-add (FMA).
   - C++ sparse kernels accumulate non-zero entries in the same strict ascending order (skipping zeros preserves exact results when no `NaN`/`Inf` is present) and disable FMA via source-level compiler pragmas in `src/common.h` (verified by disassembly to emit 0 FMA instructions without relying on non-portable `-ffp-contract=off` flags rejected by CRAN checks).
   - `vegan::vegdist` zeroes distances below `1e-15` (ZAP); the C++ kernels replicate this identically so exact `==` tie counts in `RC` and `Confidence` match bit-for-bit.
2. **Extended-Precision Summation and Streaming Variance**:
   - `mean`, `sd`, `rowSums`, `sum`, `cumsum`, and tree path lengths accumulate in 80-bit `long double`.
   - Online statistics use the Youngs–Cramer (1971) recurrence anchored at the first null draw to prevent catastrophic cancellation when the initial draw is an outlier; `sd == 0` corresponds precisely to bit-identical null values or variance underflow to zero.
3. **Automatic Fallback Boundaries & Opt-In Extended Switches**:
   - By default (`iCAMP.cpp.taxo = FALSE`, `iCAMP.cpp.edge = FALSE`), inputs containing `NaN`/`Inf`/negative values, `na.zero = FALSE`, non-`"bray"` dissimilarity metrics, custom `transform.method`, single-species samples with `exclude.conspecifics = TRUE`, positive distances or relative abundances in `(0, 1e-40)` (underflow regime), non-double or asymmetric `big.matrix`, `table()`/`xtabs()` or named-`dimnames` matrices, duplicate species in `sp.bin`, or `options(matprod)` outside `"default"`/`"blas"` automatically fall back to the preserved `v1.9.1` R code.
   - Setting `options(iCAMP.cpp.taxo = TRUE)` activates `src/taxo.cpp` (exact ports of all 22 `vegan 2.6.10` `vegdist()` methods—including a thread-safe `long double` hypergeometric CDF for `"raup"` and a Gram/covariance EISPACK `tred2`+`tql2` eigensolver for `"mahalanobis"`—plus 14 sample-preserving `decostand()` transforms and a main-thread-safe batched C++ driver for custom R transform functions, which emits a warning noting that OpenMP C++ threads cannot safely call back into R and runs the function sequentially on the R main thread between C++ batches).
   - Setting `options(iCAMP.cpp.edge = TRUE)` activates C++ normalization for `table()`/`xtabs()` and named `dimnames`, IEEE-exact single-species `exclude.conspecifics = TRUE` tracking in `pair_dist()` + `Accum` (`NaN`/`±Inf` flags), and CSR multi-bin species mapping in `rc_null_cpp()` / `rc_taxo_null_cpp()` for duplicate species in `sp.bin`.

### ADR-03: RNG Stream and Reproducibility Design

| Function Category | Functions | RNG Design | Reproducibility & Equivalence |
|---|---|---|---|
| Main-process permutations | `bNRIn.p`, `NRI.p`, `NTI.p`, `bNRI.bin.big`, `bNTI.bin.big`, `bNTI.big` (plus `NRI.cm`, `NRI.cm.big`, `NTI.cm.big`, `bNRI.big.cm`, `bNTI.big.cm` when `nworker = 1`) | Calls R's `R_unif_index` directly (small pools enumerated via `permute::shuffleSet`) | Shares the exact R main RNG stream with `v1.9.1`; **bit-identical under the same `set.seed()`** (SES ULP diff `< 1e-14`) |
| Worker-process sampling | `RC.pc`, `RC.bin.bigc`, `bNTIn.p`, and multi-threaded `*.cm` | Counter-based C++ PRNG (`xoshiro256++` + `splitmix64`) deriving independent streams from `(seed, iteration, sample)` | **Reproducible via `set.seed()` and thread-count invariant**, strictly equivalent in statistical distribution |

- **Main RNG Stream Isolation**: When deriving C++ seeds inside `icamp.big` or special-case routines, `.Random.seed` is read and restored afterward, salted with step and bin indices (packed into two 32-bit integers for collision-free bijection), preventing interference with downstream `bNRI` permutations and avoiding duplicate streams across checkpoint resumes. Direct standalone calls to `RC.*` / `bNTIn.p` advance R's main RNG stream by 2 draws so consecutive calls do not repeat identical sequences.
- **Sampling Algorithm Equivalence**:
  - Weighted sampling without replacement (species draws): Uses an Alias Table skipping already-drawn taxa (mathematically identical distribution) and rebuilds the table over remaining taxa once drawn weight exceeds half the current table weight, achieving $O(1)$ amortized cost and high accuracy. Weight sums accumulate in `long double` to prevent overflow; under default mode, if the estimated cumulative-subtraction rounding error of base R `sample()` exceeds `1e-6` (extreme `meta.frequency` ratios), execution falls back to `v1.9.1`.
  - Remaining-individual multinomial allocation: Uses per-individual Alias draws for small totals and `long double` suffix-sum conditional binomial decomposition (`rbinom_core` implementing Hormann BTRS and small-mean inversion) for large totals.
  - Proportional data (Dirichlet): Uses the Ahrens–Dieter (1974) GS algorithm for $\mathrm{Gamma}(\alpha_j, 1)$, matching R's `rgamma()`.

### ADR-04: Parallelism, Tree Algorithms, and Large-Scale Memory Optimization

1. **Thread-Count-Invariant Parallelism**:
   - Null community generation parallelizes across batches and distance kernels parallelize across bins and sample blocks, reducing into shared accumulators in deterministic iteration order. Outputs are strictly independent of `nworker`, without needing per-thread accumulator replicas.
   - OpenMP regions capture C++ exceptions (e.g., `std::bad_alloc`) via `Guard` and rethrow safely into R after exiting the parallel region, preventing crashes across OpenMP boundaries; loops poll `checkUserInterrupt()` periodically.
2. **Core Algorithmic Speedups**:
   - **bMNTD**: For large species pools meeting a cost criterion, precomputes per-species nearest-neighbor sorted tables (`Knn`) queried against presence bitmaps, returning strictly identical minimum distances; small bins use direct vectorized scans.
   - **RC Manhattan Distance**: At medium scale and above, accumulates column-by-column per species to compute one sample against all remaining samples simultaneously while preserving ascending-species summation order (bit-identical), accelerating this stage by ~2.7×.
   - **Phylogenetic Distances (`TipDist`)**: Stores DFS-interval `long double` tip-to-ancestor path sums and writes columns to `big.matrix` in parallel; automatically switches to low-memory LCA traversal when the node table exceeds `2.5e8` entries.
3. **Large-Sample Memory Control (Driven by 1,000 Samples × 20,000 Taxa Stress Testing)**:
   - `qp.bin.js` processes rows in chunks for scalar thresholds; `bin.weight` builds column-by-column; `.bins_3col` frees each bin matrix immediately after transferring it; `RC.bin.bigc` / `RC.bin.cm` batch bins under an ~0.8 GB accumulator budget (replaying identical null communities via the counter-based PRNG).
   - Because ultrametric trees can yield hundreds of millions of tied maximum-distance pairs, internal `maxbigm()` calls from `taxa.binphy.big`, `taxa.binphy.big.cm`, and `midpoint.root.big` request only the needed index count (0 or 1), lowering 20,000-taxa binning peak private memory to ~0.47 GB; direct user calls to `maxbigm()` still return all tied indices using a two-pass count-then-allocate design.
   - Inputs exceeding 65,536 samples (pairwise count exceeding 32-bit integer max `2^31 - 1`) raise an explicit error; individual counts exceeding integer max fall back to `v1.9.1`.

### ADR-05: Fallback Guarding, Worker Pool Lifecycle, and Atomic Checkpointing

1. **Entry Guard Policy (`.gate` + `.std_*`)**:
   - Under default mode (`iCAMP.legacy = TRUE`), only validated standard arguments and data enter C++. If argument evaluation or validation fails (for non-OOM/non-timeout errors), raw unmodified arguments are dispatched directly to `legacy_v191.R`, preserving exact error messages, warning order, and side-effect files.
   - Sole default exception: Malformed trees with cycles, disconnected nodes, or non-`cladewise` edge order (which trap `v1.9.1` in an infinite memory-leaking loop) terminate with an explicit error (and `tools/make_legacy.R` injects step-count bounds into all 4 `while` traversal loops in `legacy_v191.R` as a safety net).
2. **Fallback Cluster Lifecycle**:
   - Unrewritten functions (`dniche`, `big.mantel.correlog`, and fallback calls) share a single worker pool managed by the outermost iCAMP call via `on.exit(..., add = TRUE)`, guaranteeing clean shutdown on return, error, or interrupt and preventing `R CMD check` `connections left open` warnings. Workers load `iCAMP` preferentially from the active session's library path; pools marked busy after an abnormal abort are recreated cleanly.
3. **Atomic Checkpointing and Cleanup**:
   - `TSX` checkpoints in `icamp.big` / `icamp.cm` / `icamp.cm2` are rate-limited (interval ≥ 10 min, stage boundaries, or error exit) and written via `ts*.part` followed by atomic rename from the second write onward, protecting prior checkpoints against mid-write interruption.
   - `pdist.big` writes a `.part` descriptor and renames it only after flushing computation to disk; on interruption, only newly created files are removed.

### ADR-06: Metacommunity Acceleration Strategy

- Covers 13 core functions: `bNRI.cm`, `bNTI.cm`, `bNRI.big.cm`, `bNTI.big.cm`, `bNRI.bin.cm`, `bNTI.bin.cm`, `NRI.cm`, `NTI.cm`, `NRI.cm.big`, `NTI.cm.big`, `RC.cm`, `RC.bin.cm`, and `taxa.binphy.big.cm` (shared dispatch layer in `iCAMP/R/cm.R`; C++ kernels `pool_draw_cpp`, `pool_null_cpp`, `rc_null_cpp`, and `merge_bins_cpp`).
- Where `v1.9.1` called `sample()` per metacommunity and copied dense columns on every randomization, the C++ version draws taxon indices directly into sparse distance kernels, delivering hundredfold speedups while maintaining strict equivalence. Outer orchestration in `icamp.cm`, `icamp.cm2`, and `qpen.cm` stays in R while all compute-intensive stages execute in C++.

---

## Part II: Verification Criteria and Testing Decisions

### 1. Strict Bit-Level Comparison Policy

Implemented in `tests/lib/strict.R`:

- **Bit-Identical Fields**: All observed metrics, raw randomization tables, RC, Confidence, bin IDs, counts, dimnames, object classes, warning messages/counts/order, output file layouts, and special-case assignments (±99, ±1.1) must match bit-for-bit (`NA`/`NaN`/`±Inf` locations and signs identical; `+0` and `-0` treated as equal).
- **SES ULP Tolerance**: Allowed solely on streaming-computed SES fields (matched by exact field path) within `|a - b| <= 1e-14 * max(1, |a|)` (observed maximum relative differences: `3.3e-16` to `7.3e-15`).
- **Error Alignment**: Any test case that errors in official `v1.9.1` under default mode must raise the same error in the rewrite with no whitelist exceptions (aside from infinite-loop malformed trees).
- **Explicitly Documented Warning Exceptions**: Only two internal R runtime notices are excluded from exact count matching—(1) `restarting interrupted promise evaluation` emitted on failed argument evaluation, and (2) `NAs introduced by coercion to integer range` for huge `nworker` values (presence-only check). Repeated empty-sample warnings from `vegdist` in `loop` mode are checked by unique message type.

### 2. Reference Runs and Empirical Acceptance Criteria

- **In-Process Control & Real PSOCK Verification**: Because endpoint security software on the development host introduces a fixed 30-second loopback listener delay, bulk fuzz tests replace `parallel::makeCluster/parLapply` with an in-process shim in the control process (without altering any `iCAMP`, `vegan`, or BLAS code), backed by 17 real PSOCK cluster tests confirming identical outputs; benchmark tables report cluster startup time separately.
- **Empirical Acceptance Criterion**: Because single-seed assembly-process proportions have an inherent Monte Carlo SD of `0.0021` across 40 independent seeds on the 262-bin groundwater dataset, real-data equivalence is verified via `tests/realdata_same_seed.R`: same-seed item-by-item comparison of all 1,072,890 βNRI values across 262 bins against unmodified official `v1.9.1` (requiring error ≤ `1e-14` and 0 threshold disagreements; observed max difference `7.3e-15`, identical homogeneous selection proportion `0.10595`).
- **Benchmark Extrapolation Methodology**: Medium, Large, and real-dataset `v1.9.1` baselines are measured on an idle host and estimated via two-point linear extrapolation (with randomization counts as exact multiples of worker count) to prevent fixed startup and integer-division overhead from inflating extrapolated runtimes; see `docs/benchmark.md` and `docs/audit_report.md`.
- **Memory-Safety and UB Instrumentation**: Because Windows Rtools GCC omits ASan/UBSan runtime libraries, testing used `-fsanitize=undefined -fsanitize-trap` + `-D_GLIBCXX_ASSERTIONS` + custom heap guard sentinels (validated against 4 injected bug classes before running 5,757 cases with 0 triggers; known limitation: cannot detect small read-only out-of-bounds accesses outside `std::vector` checks or thread data races).

---

## Part III: Independent Code Review Summary

Seventeen rounds of independent read-only code review were conducted across the C++ kernels, R dispatch layer, metacommunity extensions, memory optimizations, and test scripts. Every confirmed finding was closed and covered by regression tests (84 core regressions + 82 `.cm` checks):

| Review Phase | Scope | Key Findings and Fixes |
|---|---|---|
| Rounds 1–3 | Initial C++ core and verification suite | Fixed `bNTI.big` post-permutation row-sum order affecting ties, incomplete `NA` scanning on `big.matrix`, Youngs–Cramer streaming variance precision and underflow fallback, cross-bin special-case seed collisions, automatic `data.frame` row names, and fallback worker library path precedence; restricted SES tolerance strictly to SES fields and removed tolerance on ±99 special values. |
| Rounds 4–7 | Default-mode error/warning parity and argument edges | Established `.gate()` allowlist and `.v191()` fallback architecture; resolved error precedence, warning count/order across 10,207 invalid-parameter combinations, atomic temporary file writes, Windows 259-character path limits, case-insensitive overwrite guards, `options(matprod)` interception, and `options(iCAMP.legacy = FALSE)` regressions. |
| Rounds 8–13 | Metacommunity `*.cm` suite (13 functions) and samplers | Fixed single-species good-bin and `unit.sum = 0` error alignment, `bNTI.big.cm` default pool grouping, `bNRI/bNTI.bin.cm` species-distance alignment, `long double` C++ weight summation against underflow, base R `sample()` cumulative-error fallback threshold, and duplicate checkpoint-failure warnings; reverted summation-order experiments from Rounds 11–12 to preserve bit-level parity. |
| Rounds 14–16 | Large-sample chunking and ultrametric `maxbigm` optimization | Fixed vector-threshold chunking loops in `qp.bin.js`, duplicate-species-across-bins fallback, lazy evaluation and attribute order in `detail.null`, and row-count truncation guards in `maxbigm`; fixed hardcoded library paths in test scripts that had skipped `big`/`tree` memory checks and re-ran them to pass. |
| Round 17 | Pool lifecycle, FMA-off pragmas, and benchmark scripts | Fixed `on.exit(..., add = TRUE)` to prevent nested calls from overwriting cluster cleanup hooks, tightened benchmark error detection and worker-count notes, and verified via disassembly that all 4 compilation units contain 0 FMA instructions under both default flags and `-mfma`/`-march=native`. |

---

## Part IV: Known Boundaries and Unchanged Items

1. **Early Entry-Argument Evaluation**: `.gate()` inspects arguments at function entry and may evaluate lazy expressions with side effects or excessive memory demand earlier than `v1.9.1` (documented in `NEWS.md`).
2. **Checkpoint Resume RNG Stream**: Resuming from `temp.saved.file` for steps using R's main RNG stream (e.g., `bMPD` or `correct.special = TRUE`) is statistically valid but not bit-identical to an uninterrupted run because checkpoint files do not store `.Random.seed` (same as `v1.9.1`).
3. **Cross-Platform Verification**: Compiled and verified on Windows (x64) with R 4.3.3 UCRT (GCC 12.3.0) and R 4.6.2 (GCC 14.3.0); Linux and macOS (including the Clang `#pragma STDC FP_CONTRACT OFF` branch) have not yet been tested on live hardware.
4. **Untested Extreme Scenarios**: Genuine physical OOM exhaustion (simulated via `std::bad_alloc` inside OpenMP regions) and mid-kernel interactive keyboard interrupts have not undergone live end-to-end stress testing.
