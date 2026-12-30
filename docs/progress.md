# Implementation Progress & Verification Milestones

**English** | [简体中文](zh-CN/progress.md)

This document summarizes the development milestones, independent code review closure status, and final automated acceptance results for the **iCAMP C++ core rewrite** (`iCAMP 1.9.1.9002`).

---

## 1. Phase Checklist

### Phase 1: Baseline Audit & Core Engine Rewrite
- [x] Completed source baseline audit of official `iCAMP v1.9.1`, bottleneck profiling, and formula cross-check against the methodology paper (see [audit_report.md](audit_report.md)).
- [x] Implemented C++17 + Rcpp + OpenMP core kernels (`common.h`, `null.h`, `kernels.cpp`, `exports.cpp`, `tree.cpp`) and the R dispatch/fallback layer (`core.R`, `legacy_v191.R`).
- [x] Reproduced known defects in official `v1.9.1` and implemented the opt-in `options(iCAMP.legacy = FALSE)` fix toggle (preserving full `v1.9.1` compatibility by default).
- [x] Built read-only test fixtures, official reference outputs, and the automated verification runner (`tests/run_all_verification.R`).

### Phase 2: Tightened Equivalence & First Seven Audit Rounds
- [x] Tightened acceptance criteria to bit-level identity on all non-SES fields (SES ULP tolerance `≤ 1e-14`) and expanded coverage with 1,053 edge-case tests and 10,207 invalid-parameter sweeps (verifying error messages, warning order, and generated files).
- [x] Completed independent read-only code review Rounds 1–7 and closed all findings (see [decisions.md](decisions.md)).
- [x] Completed real-dataset verification on the 28,644-OTU × 91-sample groundwater dataset, including same-seed item-by-item comparison of all 262 bins (1,072,890 βNRI values) against unmodified `v1.9.1` (max difference `7.3e-15`, 0 threshold disagreements).

### Phase 3: Metacommunity Expansion & Large-Scale Memory Optimization
- [x] Rewrote 13 metacommunity core functions (`bNRI*.cm`, `bNTI*.cm`, `NRI*.cm`, `NTI*.cm`, `RC.cm`, `RC.bin.cm`, `taxa.binphy.big.cm`) in C++, accelerated `icamp.cm` / `icamp.cm2` / `qpen.cm`, and added comprehensive fuzz, edge, parameter, and end-to-end differential tests.
- [x] Completed independent read-only code review Rounds 8–16 and closed all findings.
- [x] Refactored `qp.bin.js`, `bin.weight`, `dist.bin.3col`, `RC.bin.*` (chunked/batched aggregation), and `maxbigm` (on-demand index collection for ultrametric trees) for large-scale workloads, passing the **1,000 samples × 20,000 taxa (201 bins, `rand = 1,000`)** stress test in **21.8 min** (6 threads) with **4,719 MB** peak private memory.

### Phase 4: Hardening, CRAN Compliance Check & Final Acceptance
- [x] **Memory-Safety & UB Verification**: Executed 5,757 core and regression cases under `-fsanitize=undefined -fsanitize-trap` + `-D_GLIBCXX_ASSERTIONS` + custom heap guard sentinels (pre-validated with 4 injected bug classes) with 0 triggers (logs in `docs/logs/sanitizer/`).
- [x] **Disassembly Verification**: Migrated FMA suppression from non-portable compiler flags to source-level pragmas in `common.h`; disassembled all 331,873 instruction lines of the installed binary and confirmed **0 FMA instructions**.
- [x] **CRAN Compliance Check**: Refactored fallback worker-pool lifecycle to eliminate open-connection leaks; ran `R CMD check --as-cran --no-manual` (including `--run-donttest` examples) with **0 ERROR, 0 WARNING, 2 NOTE** (multi-segment dev version number; pandoc not installed locally to check README/NEWS); log in `docs/logs/R_CMD_check.log`.
- [x] **Automated Benchmarking**: Integrated Small/Medium/Large benchmarks into the verification suite with automated generation of [benchmark.md](benchmark.md) via `tests/lib/bench_report.R`; measured official `v1.9.1` real-dataset baselines on an idle host using two-point linear extrapolation (`docs/bench_original.csv`).
- [x] Completed Round 17 final review with 0 remaining issues.

### Phase 5: Opt-In Extended Taxonomic & Edge-Case C++ Acceleration
- [x] Implemented `src/taxo.cpp` covering all 22 `vegan 2.6.10` `vegdist()` methods (including thread-safe `long double` hypergeometric CDF for `raup` and EISPACK `tred2`+`tql2` Gram/covariance eigensolver for `mahalanobis`), all 14 sample-preserving `decostand()` transforms, and a main-thread-safe batched C++ sampling/distance driver for custom R `transform.method` functions (warning that OpenMP C++ threads cannot safely call back into R), gated behind `options(iCAMP.cpp.taxo = TRUE)` (default `FALSE`).
- [x] Extended `src/null.h`, `src/kernels.cpp`, `src/exports.cpp`, `R/core.R`, `R/cm.R`, and `bmntd`/`bNTI*`/`RC*` wrappers behind `options(iCAMP.cpp.edge = TRUE)` (default `FALSE`) to accelerate `table()`/`xtabs()` and named-`dimnames` matrices, single-species samples with `exclude.conspecifics = TRUE` (exact IEEE `Inf`/`NaN`/`NA` parity), and duplicate species across bins in `sp.bin` (CSR multi-bin mapping).
- [x] Verified with 0 warnings across `RcppExports.o`/`exports.o`/`kernels.o`/`taxo.o`, 0 FMA instructions via `objdump -d`, 0 regressions across existing core suites (`regress.R` 84/84, `cm_checks.R` 82/82, `threads.R` 19/19, `sampler_dist.R` 73/73), and 569/569 checks passed in `tests/test_extended_cpp.R` plus public groundwater dataset (`100WSc`) verification.

---

## 2. Final Acceptance Summary

- **Final Acceptance Report**: `tests/reports/20261228-035300` (source-tree SHA-256: `332e499d80785063dd178ca4e9a20988522bf3a4d39329bfed4a8e116f82cd2a`)
- **Pass Rate**: **29 / 29 suites passed, 0 skipped** (total runtime 56.2 min, covering full compilation, disassembly check, real-dataset validation, same-seed item-by-item comparison, core and `.cm` fuzz/edge/invalid-parameter differential suites, 84 core regressions, 82 `.cm` checks, 40-replicate statistical distribution tests, 17 real PSOCK cluster verifications, and three-tier performance benchmarks).

---

## 3. Open Items & Platform Limitations

- [ ] **Live Compilation & Verification on Linux / macOS**: Compilation and verification have been performed on Windows (x64) only; live hardware builds on Linux and macOS have not yet been executed. The source follows standard C++17 and cross-platform R package conventions; users on those platforms should build from the `.tar.gz` source package per [INSTALL.md](../INSTALL.md) and run the smoke test.
- **ASan Runtime Limitation**: Windows Rtools GCC does not ship AddressSanitizer runtime libraries; coverage was substituted with UBSan trap mode, libstdc++ bounds assertions, and custom heap guard sentinels (which have narrower detection coverage than full ASan/TSan for small non-`std::vector` read-only overreads and data races).
