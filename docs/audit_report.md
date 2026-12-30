# Independent Source Code Audit Report for iCAMP v1.9.1

**English** | [简体中文](zh-CN/audit_report.md)

**Audit Basis**: Official CRAN `iCAMP v1.9.1` source (`iCAMP_1.9.1.tar.gz`), the original methodology paper (Ning et al., 2020, *Nature Communications*, 11:4717), and local empirical execution tests. All cited line numbers refer to the `R/` directory of `v1.9.1`.

---

## 1. Performance Bottleneck Analysis

### 1.1 Official Baseline Runtime on Real Empirical Data

The benchmark dataset is the authors' publicly released groundwater microbial community dataset (28,644 OTUs × 91 samples, 262 phylogenetic bins, 1,000 randomizations). The table below summarizes measured and extrapolated runtimes for unmodified official `v1.9.1` on an idle machine (4 parallel worker processes; script `tests/bench_original.R`; raw measurements in `docs/bench_original.csv`; PSOCK cluster startup overhead is tracked separately and excluded from compute time):

| Stage | Measured Time (4 Workers) | Extrapolated Full Runtime (`rand = 1,000`) | Extrapolation Basis |
|---|---|---|---|
| βNRI (`bNRIn.p`) | 46.8 s (single 109-OTU bin, 1,000 runs) | ~3.4 hours | Linear scaling across 262 bins |
| RC (`RC.bin.bigc`) | 27.5 s (8 runs) / 116.1 s (40 runs), all bins | ~0.8 hours | Two-point linear extrapolation from 8 and 40 runs |
| Phylogenetic distance (`pdist.p`) | 1.0 s (400 tips) / 10.7 s (1,600 tips), 1 process | ~0.2–0.3 hours | Rough quadratic scaling in tip count across 4 workers |
| Process aggregation (`qp.bin.js`) | ~37 s (585 sample pairs) | ~4–5 minutes | Scaled to 4,095 pairs (~7×) |

> **Methodology Note**: Extrapolated figures indicate order of magnitude rather than full end-to-end wall times. On 2026-12-28, the first three stages were re-measured on an idle host and RC was updated to two-point linear extrapolation, superseding an earlier ~7.5-hour estimate taken under heavy system load with single-point extrapolation.

### 1.2 Root Causes of Bottlenecks

Runtime in the original implementation is dominated by algorithmic and memory-management choices rather than R interpreter overhead alone:

1. **Forced `gc()` inside every randomization iteration**: Located at `bNRIn.p.r:56`, `bNTIn.p.r:35`, and `bNRI.bin.big.r:59,66`. For matrix multiplications taking only a few milliseconds each, global garbage collection consumes the majority of wall time.
2. **Per-bin PSOCK cluster creation and teardown**: Located at `bNRIn.p.r:69-74`. Processing 262 bins spawns and shuts down 262 separate PSOCK clusters, incurring substantial process-startup and serialization overhead.
3. **Dense operations and repeated slicing on highly sparse matrices**: `bmpd.r:24-26` multiplies across all-zero columns; `RC.bin.bigc.r:48-59` re-slices all 262 bins by taxon names and calls `vegan::vegdist` individually on every randomization.
4. **Full materialization of 4D randomization arrays**: `bNRIn.p.r:73-76` and `RC.bin.bigc.r:218` retain full `sample × sample × bin × rand` arrays in memory prior to summary statistics, causing memory usage to scale linearly with `rand`.
5. **Linear edge-table scans during tip-to-root traversal**: `pdist.big.r:65-73` scans the entire edge matrix at every upward step, resulting in $O(\text{tips} \times \text{depth} \times \text{edges})$ complexity.
6. **Row-by-row data-frame slicing for assembly-process classification**: Starting at `qp.bin.js.r:36`, per-pair data-frame indexing adds heavy R interpreter loop overhead.
7. **Quadratic temporary-file disk writes**: `icamp.big.r:38` rewrites the entire cumulative checkpoint after every bin, causing total disk I/O to grow quadratically with the number of bins.

**Conclusion**: Rewriting core kernels in C++17 with sparse data structures, streaming online statistics, and thread-level parallelism eliminates all seven bottlenecks simultaneously.

---

## 2. Comparison Between Methodology Paper and Official Source Code

Item-by-item cross-check of equations in Ning et al. (2020) against `iCAMP v1.9.1` source code:

| Method Step | Paper Description (Ning et al., 2020) | Official `v1.9.1` Implementation | C++ Rewrite Policy |
|---|---|---|---|
| Phylogenetic binning | Cut tree at a threshold distance from root; merge small bins into nearest bin (Algorithm 3) | `taxa.binphy.big.r`: `d.cut = (max.pd - ds) / 2`; merges bottom-up ordered by decreasing node distance from root | Strictly matches source |
| βMPD (Eq. 9) | Normalized by within-bin abundance sum $\sum_i \sum_j f_{iu} f_{jv}$ | Default `unit.sum = rowSums(comm)`, normalizing by **whole-sample total abundance** (`bmpd.r:20`) | Strictly matches source (constant under within-bin shuffling; does not affect βNRI) |
| Bray–Curtis (Eq. 10) | Denominator is within-bin abundance sum $\sum_i (x_{iu} + x_{iv})$ | Default computes $\frac{1}{2}\sum_i |f_{iu} - f_{iv}|$ using whole-sample relative abundance (`RC.bin.bigc.r:63-65`); only `unit.sum = NULL` intends within-bin calculation (and hits Defect #5) | Strictly matches source; **note that this default behavior differs from Eq. 10 and affects RC values** |
| βNRI (Eq. 6) | Difference between observed and null mean divided by null sample SD | Uses `stats::sd` (denominator $n - 1$, `bNRIn.p.r:85`) | Strictly matches |
| RC (Eqs. 7–8) | Count 1 if null < obs, 0.5 if equal; linearly scaled to $[-1, 1]$ | `(alpha + 0.5 * alpha1) / rand` followed by `(x - 0.5) * 2`, using exact floating-point equality `==` for ties | Strictly matches; C++ preserves exact summation order so bit-level ties match identically |
| Taxonomic null communities | Sample species by occurrence frequency with fixed sample richness | Samples $S_i$ species without replacement weighted by occurrence frequency, then assigns remaining individuals with replacement by mean relative abundance (`RC.pc.r:108-114`) | Strictly matches (note: abundance weights and total-individual constraints are not elaborated in the main paper text) |
| Process thresholds (Eqs. 1–5) | $\pm 1.96$ and $\pm 0.95$; boundary equality assigned to non-significant (drift) | `qp.bin.js.r:27-31` | Strictly matches |
| Community-level aggregation (Eq. 12) | Weighted sum using pairwise mean relative abundance $(f_{uk} + f_{vk}) / 2$ | `icamp.big.r:384-385`, `qp.bin.js.r` | Strictly matches |

> **Verification Note on Public Data from Publication 2**: Empirical checking shows that the published assembly-process proportions in Publication 2 were computed using the threshold `|βNRI| > 2` (rather than `1.96` written in the companion script). Reclassifying the published βNRI and RC matrices with threshold `2` reproduces 100% of all 4,095 sample pairs, whereas threshold `1.96` matches only 32.8%. Ensure thresholds are aligned before comparing against published tables.

---

## 3. Numerical and Statistical Equivalence Design

To preserve strict equivalence with official `v1.9.1`, the C++ kernels adhere to the following arithmetic and RNG constraints:

1. **Floating-Point Summation Order and Precision**:
   - Windows R uses reference BLAS, accumulating matrix products in ascending index order without fused multiply-add (FMA). The C++ sparse kernels accumulate non-zero terms in the same ascending order and disable FMA in source (`src/common.h`).
   - `mean`, `sd`, `rowSums`, and phylogenetic path lengths accumulate in 80-bit `long double`; `vegan::vegdist` zeroes distances below `1e-15` (ZAP), which C++ replicates so exact `==` tie counts match bit-for-bit.
2. **RNG Stream Equivalence Policy**:
   - **Main-process permutation functions** (`bNRIn.p`, `NRI.p`, `NTI.p`, `bNRI.bin.big`, `bNTI.bin.big`, `bNTI.big`): In `v1.9.1`, these call `permute::shuffleSet` / `sample` in the main process under `set.seed()`. The C++ version consumes the exact same R main RNG stream and yields **bit-identical results under the same seed (SES ULP difference `< 1e-14`)**.
   - **Worker-process sampling functions** (`RC.pc`, `RC.bin.bigc("no")`, `bNTIn.p`, and multi-threaded `*.cm`): In `v1.9.1`, these draw inside worker processes and are not reproducible via `set.seed()`. The C++ version uses a deterministic counter-based generator (`xoshiro256++`) that is **reproducible via `set.seed()`, invariant to thread count, and strictly equivalent in statistical distribution**.
   - **`RC.bin.bigc("loop")` / `RC.bin.cm("loop")`**: Reproducible via `set.seed()` in both versions; because the C++ sampler draws from a different PRNG sequence, individual realizations differ under the same seed while maintaining an identical statistical distribution.

---

## 4. Empirically Verified Defect List in Official `iCAMP v1.9.1`

All 28 defects below were reproduced directly on unmodified official `v1.9.1` (verification scripts `tests/defects.R` and `tests/lib/cm_checks.R`). **Under default mode (`options(iCAMP.legacy = TRUE)`), the C++ version faithfully preserves original `v1.9.1` behavior (including errors); setting `options(iCAMP.legacy = FALSE)` activates fixes on the C++ path.**

### 4.1 Core Function Defects

| ID | Source Location | Defect Description | Trigger Condition | `iCAMP.legacy = FALSE` Behavior |
|---:|---|---|---|---|
| 1 | `RC.bin.bigc.r:121`, `RC.pc.r:109` | Single-species samples receive +1 extra individual after randomization (observed BC between identical samples should be 0; original returns 0.067) | Community contains single-species samples | Fixed |
| 2 | `bNRIn.p.r:214,231`, `bNRI.bin.big.r:209,226` | Special-case branch checks `c("SES","bNTI")`, omitting ±99 assignment (returns 0) when `sig.index = "bNRI"` | Direct call with `sig.index = "bNRI"` | Fixed |
| 3 | `bNTIn.p.r:101,135`, `bNTI.bin.big.r:115,194` | `sig.index = "bNTI"` raises `object 'sig.nti' not found` | Direct call with `sig.index = "bNTI"` | Errors in default mode; computes normally when legacy is FALSE |
| 4 | `bNRIn.p.r:166,181`, `bNRI.bin.big.r:161,176`, `bNTI.bin.big.r:171,186` (and `bNTIn.p`) | When `detail.null = TRUE`, RC-significant entries leak into the `special.conf` table | Inspecting `special.conf` inside `detail` | Fixed |
| 5 | `RC.bin.bigc.r:58-60` | When `unit.sum = NULL`, within-bin relative abundance `combinit` is computed but raw `combini` is passed to `vegdist`, diverging from `RC.pc` | `unit.sum = NULL` | Fixed (uses `combinit`) |
| 6 | `bNRI.bin.big.r:41,58`, `bNTI.bin.big.r:42,62` | Matches via `sp.bin == i` instead of the `i`-th level, failing when bin IDs are non-contiguous (not `1..n`) | Direct call with non-contiguous bin IDs | Errors in default mode; computes normally when legacy is FALSE |
| 7 | `taxa.binphy.big.r:99` | Condition `id.tip <= sp.num` is always true, measuring small-bin merge distances from the first tip rather than the bin node, potentially merging into the wrong neighbor | Affects only **polytomous** trees (binary trees unaffected) | Fixed |
| 8 | `NRI.p.r:28-32,82-93` (cf. `NTI.p.r:34`) | Does not update `rand` when total permutations < `rand`, systematically biasing RC toward −1 (e.g., −0.98 vs. −0.667) | Bins with very few taxa | Fixed |
| 9 | `RC.pc.r:78-86` | Passing `meta.ab` with all-zero community columns misaligns abundance weights against filtered species columns | Both conditions met simultaneously | Fixed |
| 10 | `bNTIn.p.r:143` (cf. `bNRIn.p.r:197`) | Missing `| samp.sg.sum > 0` check leaves special-case table incomplete when `detail.null = TRUE` | `detail.null = TRUE` | Fixed |
| 11 | `RC.bin.bigc.r:149,165` | `loop` mode + `"SES"` + `detail.null = FALSE` errors with `object 'BC.rdl' not found` | Samples > 150 with `"SES"` | Errors in default mode; computes normally when legacy is FALSE |
| 12 | `icamp.big.r:138,154` | `omit.option = "omit"` with zero small bins errors with `object 'rm.absum' not found` | Same as left | Errors in default mode; computes normally when legacy is FALSE |
| 13 | `NRI.p.r:92-95` | Returned RC table lacks row names (present in `NTI.p`), breaking name-based matching for special-case samples | Using `RC` with special-case samples | Fixed |
| 14 | `bNRI.bin.big.r:84`, `dist.bin.3col.r:16` | Dimension-drop indexing error when only 1 bin exists | Very small dataset or large `bin.size.limit` | Errors in default mode; computes normally when legacy is FALSE |
| 15 | `bNRIn.p.r` Simple branch | `special.method = "Simple"` + `detail.null = TRUE` errors because `special.ses` is undefined | Same as left | Errors in default mode; computes normally when legacy is FALSE |
| 16 | `icamp.big.r:131`, `taxa.binphy.big.r` | `omit.option = "no"` with zero small bins yields all-`NA` merged bin IDs and aborts | Same as left | Errors in default mode; adopts strict bins when legacy is FALSE |

### 4.2 Metacommunity Function Defects

In addition to Defects #3, #12, #14, and #16 (which also occur in the corresponding `*.cm` functions), 12 further defects were verified in the metacommunity suite:

| ID | Source Location | Defect Description | Trigger Condition | `iCAMP.legacy = FALSE` Behavior |
|---:|---|---|---|---|
| 17 | `bNRI.bin.cm.r:173-175` (and `bNTI.bin.cm`) | Randomized community follows `meta.spall` order while distance matrix follows `pdid.bin` order and overwrites dimnames directly, misaligning taxa and distances | `phylo.rand.scale = "across.all"` and pool order differs from `pdid.bin` | Fixed |
| 18 | Same as above | Errors with `length of 'dimnames' [2] not equal to array extent` when any bin taxon is unsampled in a randomization | Species pool larger than observed community taxa | Errors in default mode; computes normally when legacy is FALSE |
| 19 | `taxa.binphy.big.cm.r:70` | `names(bin.sp.id) = sp.core` assigns the whole table rather than its first column: length error if strict bins < 6, wrong names if ≥ 6 | Small dataset or inspecting `bin.strict.sp` names | Preserved in default mode; fixed when legacy is FALSE |
| 20 | `metaset.R:4` | Passing `meta.com` with `comm = NULL` fails referencing undefined variable `comms` | Same as left | Errors in default mode; computes normally when legacy is FALSE |
| 21 | `RC.cm.r:82-87` | Without `meta.ab`, abundance probabilities follow `comm` order while draw indices follow `meta.frequency` columns, misaligning when column orders differ | `meta.frequency` provided without `meta.ab` and mismatched columns | Unfixed (falls back to original R code) |
| 22 | `qpen.cm.r:152`, `metaset.R:104` | Empty samples in a metacommunity turn an entire default `meta.ab` row into `NaN`, causing `NA in probability vector` | Empty samples without explicit `meta.ab` | Unfixed (logic remains in original R code) |
| 23 | `RC.bin.cm.r:125-128` | Same as #5: `unit.sum = NULL` computes within-bin relative abundance without passing it to `vegdist` | `unit.sum = NULL` | Fixed |
| 24 | `qpen.cm.r:120-127,157-162` (and `metaset.R`) | Anonymous function in `sapply` ends with an assignment expression, returning only the assigned vector rather than the full row and failing when metacommunities differ in richness | Passing `meta.com` | Unfixed (remains in original R code) |
| 25 | `bNTI.big.cm.r:59` | When `meta.spool` is omitted, ignores `meta.group` and merges all samples into one metacommunity (contrary to documentation) | `meta.group` provided without `meta.spool` | Fixed |
| 26 | `icamp.cm.r`, `icamp.cm2.r` | Relabels community in `comm` column order against distance matrix in tree order, corrupting observed distances if a custom distance file uses a different species order | Custom distance file with species order differing from tree | Fixed |
| 27 | `RC.cm.r:50,87`, `RC.bin.cm.r:53,90` | Species occurring exclusively in `unit.sum = 0` samples are dropped, then indexed with stale indices causing errors or abundance misalignment | `unit.sum` contains `0` | Errors in default mode; computes normally when legacy is FALSE |
| 28 | `taxa.binphy.big.cm.r:107-112` | A single-species bin absent from all metacommunity pools evaluates min species count as `Inf`, is misclassified as a good bin, and fails searching for itself in its ancestor path | Tree includes extra-community tips with fine binning | Errors in default mode; computes normally when legacy is FALSE |

### 4.3 Audited Behaviors Preserved Unchanged

The following four behaviors are preserved identically regardless of `iCAMP.legacy`, either because the intended semantics are unspecified or because altering them would shift normal floating-point tie outcomes:

1. `omit.option = "omit"` evaluates omission solely by total bin species count, ignoring `bin.size.limit.eachmeta`.
2. Species in omitted small bins remain in metacommunity species pools and can still be drawn during cross-bin randomizations.
3. When `sp.bin` is a `factor` with custom level ordering, `RC.bin.cm` / `RC.bin.bigc` follow factor level order while `bNRI.bin.cm` / `bNTI.bin.cm` follow numeric ID order (auto-generated pipeline bin IDs are unaffected).
4. Under `RC` or `Confidence` in `bNRIn.p` and related functions, mathematically equal observed and null values (e.g., identical abundances across all taxa) can differ in the final ULP due to summation order (for instance, 9 species with uniform abundance 1 have theoretical RC = 0, while official `v1.9.1` produces 0.65–0.70). Because normalization division itself introduces ULP rounding, summation reordering alone cannot eliminate this without introducing a comparison tolerance. To avoid altering statistical definitions unilaterally, the C++ version matches `v1.9.1` exactly.

> **Impact Assessment for Standard Analyses**: On standard datasets (binary phylogenetic tree, no single-species samples, default parameters), `iCAMP.legacy = TRUE` and `FALSE` yield bit-identical results.
