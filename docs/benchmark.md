# Runtime and Peak Memory Benchmark Report

**English** | [简体中文](zh-CN/benchmark.md)

This report compares computation time and peak memory usage between official **`iCAMP 1.9.1`** and the C++ rewrite **`iCAMP 1.9.1.9002`** across multiple dataset scales. All benchmark metrics were aggregated automatically by `tests/lib/bench_report.R` from the raw CSV tables under `tests/reports/20261228-035300` (with no manual transcription). Full hardware and software details are recorded in `manifest.json` in the same directory.

---

## 1. End-to-End Runtime on Synthetic Datasets

All synthetic benchmarks below use `rand = 1,000`.

| Scale Tier | Target Function | Official `v1.9.1` | C++ `v1.9.1.9002` | Speedup | Parallelism (Workers / Threads) |
|---|---|---:|---:|---:|---:|
| Small: 24 samples × 100 taxa | `icamp.big` | 2.5 min (150.32 s) | **0.69 s** | **220×** | 4 |
| Small: 24 samples × 100 taxa | `icamp.cm` | 2.5 min (150.65 s) | **0.67 s** | **227×** | 4 |
| Medium: 200 samples × 5,000 taxa | `icamp.big` | ~2.1 h (2-point linear extrapolation) | **24.48 s** | **~304×** | 4 |
| Medium: 200 samples × 5,000 taxa | `icamp.cm` | Not measured | **24.12 s** | — | 4 |
| Large: 1,000 samples × 20,000 taxa | `icamp.big` | ≥ 8.0 h (extrapolated, βNRI stage only) | **21.8 min** | **≥ 22×** | 6 |

---

## 2. Empirical Dataset Benchmark

Benchmark dataset: the authors' publicly released groundwater microbial community dataset (**28,644 OTUs × 91 samples, 262 phylogenetic bins, `rand = 1,000`**).

- **C++ `icamp.big` (8 threads)**: Complete end-to-end measured runtime of **23.7 s**.
- **Official `v1.9.1` (4 workers; see `docs/bench_original.csv`)**: Combined estimate for the two core stages (βNRI + RC) alone is approximately **4.2 hours** (βNRI extrapolated from a full 1,000-run measurement on a single average-size bin multiplied by 262; RC estimated via two-point linear extrapolation from 8 and 40 runs; excluding cluster startup, `pdist.big`, binning, and process aggregation).
- **Overall speedup**: Approximately **635×** under the tested parallel configurations; even under a conservative assumption of ideal linear scaling for `v1.9.1` at 8 workers (halving runtime), the speedup remains **~317×**.

---

## 3. Peak Memory Usage Comparison

Memory totals combine the main R process and all worker processes.

| Scale Tier | Official `v1.9.1` Peak Memory | C++ `v1.9.1.9002` Peak Memory |
|---|---|---|
| Small: 24 samples × 100 taxa | Working Set 1,143 MB (Private 1,287 MB) | Working Set **229 MB** (Private **257 MB**) |
| Medium: 200 samples × 5,000 taxa | Working Set 1,553 MB (Private 1,705 MB, single stage only) | Working Set **758 MB** (Private **608 MB**) |
| Large: 1,000 samples × 20,000 taxa | Working Set 5,266 MB (Private 5,308 MB, βNRI stage only; RC aborted at memory limit) | Working Set **7,391 MB** (Private **4,719 MB**, full end-to-end) |

> **Metric Notes**:
> - **Private Bytes**: Committed memory owned exclusively by the process, representing actual hard memory demand.
> - **Working Set**: Includes OS page-cache mappings of memory-mapped `big.matrix` distance files in addition to private bytes (e.g., the 20,000-taxa distance file occupies 3.2 GB on disk), which the OS can reclaim automatically under memory pressure.
> - Because R performs lazy garbage collection, repeated runs with identical settings can exhibit modest variation in peak memory readings.

---

## 4. Benchmark Design and Measurement Methodology

- **Synthetic Data Generation** (`tests/bench_sizes.R`): Generated under a fixed random seed with a Yule phylogenetic tree and log-normal abundances; community matrix sparsity (fraction of zeroes) is ~92% for the Medium and Large tiers.
- **Binning Threshold (`bin.size.limit`)**: 12 for Small, 24 for Medium, and 48 for Large (`icamp.cm` was not run on the Large tier).
- **Measurement and Extrapolation Strategy**:
  - On the Small tier, both versions ran end-to-end (original compute time includes worker startup).
  - On the Medium and Large tiers, official `v1.9.1` cannot finish end-to-end within a practical window; therefore, individual stages were measured and **two-point linearly extrapolated** to `rand = 1,000` (with randomization counts chosen as exact multiples of worker count to avoid integer-division amplification of fixed overhead). Bin counts match the actual bins produced on the same datasets. Extrapolations exclude cluster startup/teardown, phylogenetic distance calculation, binning, and aggregation, so actual `v1.9.1` runtimes would be higher.
- **Official `v1.9.1` Memory Limit on Large Tier**: Official βNRI allocates a `sample × sample × rand` 3D array per bin (~7.5 GB per copy for 1,000 samples × `rand = 1,000`, with at least two copies resident during combination), exceeding the 15.4 GB RAM of the test host. With R's memory limit capped at 5,000 MB on the Large tier, official RC aborted after 60.83 s with a memory-limit error; consequently, the official Large-tier total reflects the extrapolated βNRI stage alone.

---

## 5. Raw Measurement Details

| Version | Tier | Benchmark Stage | Cluster Startup (s) | Compute Time (s) | Notes | Pre-Run System State (CPU / Free RAM) |
|---|---|---|---:|---:|---|---|
| Official | Small | `pdist.big` | 0.8 | 5.34 | Full run | 1% / 8.3 GB |
| Official | Small | `icamp.big` (`rand = 1000`) | 1.7 | 150.32 | Full run | 1% / 8.3 GB |
| Official | Small | `icamp.cm` (2 metacommunities, `rand = 1000`) | 1.7 | 150.65 | Full run | 1% / 8.3 GB |
| C++ | Small | `pdist.big` | 0 | 0.02 | Full run | 0% / 8.3 GB |
| C++ | Small | `icamp.big` (`rand = 1000`) | 0 | 0.69 | Full run | 0% / 8.3 GB |
| C++ | Small | `icamp.cm` (2 metacommunities, `rand = 1000`) | 0 | 0.67 | Full run | 0% / 8.3 GB |
| Official | Medium | `bNRIn.p` (1 bin, 50 taxa, `rand = 100`) | 0.6 | 11.39 | Single stage | 0% / 8.3 GB |
| Official | Medium | `bNRIn.p` (1 bin, 50 taxa, `rand = 500`) | 0.7 | 34.57 | Single stage | 0% / 8.3 GB |
| Official | Medium | ↳ Extrapolated: 101 bins, `rand = 1000` | 0 | 6,418.04 | 2-point linear extrapolation, not full run | 0% / 8.3 GB |
| Official | Medium | `RC.bin.bigc` (all 101 bins, `rand = 4`) | 0 | 4.57 | Single stage | 0% / 8.3 GB |
| Official | Medium | `RC.bin.bigc` (all 101 bins, `rand = 20`) | 0 | 20.98 | Single stage | 0% / 8.3 GB |
| Official | Medium | ↳ Extrapolated: all 101 bins, `rand = 1000` | 0 | 1,026.09 | 2-point linear extrapolation (single-process `loop` when samples > 150) | 0% / 8.3 GB |
| C++ | Medium | `pdist.big` | 0 | 0.22 | Full run | 0% / 8.2 GB |
| C++ | Medium | `icamp.big` (`rand = 1000`) | 0 | 24.48 | Full run | 0% / 8.2 GB |
| C++ | Medium | `icamp.cm` (2 metacommunities, `rand = 1000`) | 0 | 24.12 | Full run | 0% / 8.2 GB |
| Official | Large | `bNRIn.p` (1 bin, 100 taxa, `rand = 24`) | 0.2 | 29.90 | Single stage | 0% / 8.0 GB |
| Official | Large | `bNRIn.p` (1 bin, 100 taxa, `rand = 144`) | 0.2 | 43.77 | Single stage | 0% / 8.0 GB |
| Official | Large | ↳ Extrapolated: 201 bins, `rand = 1000` | 0 | 28,684.58 | 2-point linear extrapolation, not full run | 0% / 8.0 GB |
| Official | Large | `RC.bin.bigc` (all 201 bins) | 0 | 60.83 | Aborted: `vector memory limit of 4.9 Gb reached` | 0% / 8.0 GB |
| C++ | Large | `pdist.big` | 0 | 2.53 | Full run | 0% / 8.0 GB |
| C++ | Large | `icamp.big` (`rand = 1000`) | 0 | 1,306.58 | Full run | 0% / 8.0 GB |

---

## 6. Opt-In Extended Switches Speedup Benchmarks

Measured with **R 4.3.3 UCRT + Rtools43 (GCC 12.3.0, 4 workers/threads)** comparing official unmodified `iCAMP v1.9.1` against `iCAMP 1.9.1.9002` with `options(iCAMP.cpp.taxo = TRUE)` and `options(iCAMP.cpp.edge = TRUE)` on synthetic workloads (`rand = 200`):

| Workload & Switch | Official `v1.9.1` | Extended C++ `v1.9.1.9002` | Speedup |
|---|---:|---:|---:|
| `RC.pc` (40 × 400, `jaccard`, `iCAMP.cpp.taxo = TRUE`) | 5.26 s | **0.140 s** | **37.6×** |
| `RC.pc` (40 × 400, `hellinger` + `euclidean`, `iCAMP.cpp.taxo = TRUE`) | 5.73 s | **0.170 s** | **33.7×** |
| `RC.pc` (40 × 400, `log` base 2 + `bray`, `iCAMP.cpp.taxo = TRUE`) | 6.42 s | **0.190 s** | **33.8×** |
| `RC.pc` (40 × 400, custom `function(x) log1p(x)` + `bray`, `iCAMP.cpp.taxo = TRUE`) | 6.69 s | **0.270 s** | **24.8×** |
| `RC.bin.bigc` (40 × 400, 16 bins, `jaccard`, `iCAMP.cpp.taxo = TRUE`) | 6.97 s | **0.180 s** | **38.7×** |
| `RC.bin.bigc` (40 × 400, 16 bins, `hellinger` + `euclidean`, `iCAMP.cpp.taxo = TRUE`) | 6.93 s | **0.170 s** | **40.8×** |
| `RC.bin.bigc` (40 × 400, 16 overlapping bins / duplicate `sp.bin`, `iCAMP.cpp.edge = TRUE`) | 6.57 s | **0.140 s** | **46.9×** |
| `RC.bin.bigc` (40 × 400, 16 bins, `table()` input, `iCAMP.cpp.edge = TRUE`) | 8.69 s | **0.190 s** | **45.7×** |
| `bNTIn.p` (40 × 120, single-species samples + `exclude.consp = TRUE`, `iCAMP.cpp.edge = TRUE`) | 19.91 s | **0.030 s** | **663.7×** |

On the public groundwater subset (**91 samples × 500 top OTUs, 20 bins, `rand = 50`, 4 threads**), `RC.bin.bigc` with `iCAMP.cpp.taxo = TRUE` completed in **0.34 s** (`jaccard`, max observed diff `0`) and **0.38 s** (`hellinger` + `euclidean`, max observed diff `1.11e-16`).
