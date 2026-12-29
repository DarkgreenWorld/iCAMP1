# iCAMP 1.9.1.9001

C++ (Rcpp + OpenMP) rewrite of the core of iCAMP 1.9.1. Function names, arguments and output are unchanged.

## Speed and memory
* `icamp.big`, `bNRIn.p`, `bNTIn.p`, `NRI.p`, `NTI.p`, `bNRI.bin.big`, `bNTI.bin.big`, `bNTI.big`, `RC.pc`, `RC.bin.bigc`,
  `bmntd`, `bmntd.big`, `mntdn`, `pdist.p`, `pdist.big`, `tree.path`, `tree.droot`, `maxbigm`, `taxa.binphy.big` run in C++.
* So do the functions with metacommunities, used by `icamp.cm`, `icamp.cm2` and `qpen.cm`: `bNRI.cm`, `bNTI.cm`, `bNRI.big.cm`,
  `bNTI.big.cm`, `bNRI.bin.cm`, `bNTI.bin.cm`, `NRI.cm`, `NTI.cm`, `NRI.cm.big`, `NTI.cm.big`, `RC.cm`, `RC.bin.cm`, `taxa.binphy.big.cm`.
* Random results are summarized on the fly; they are kept only with `detail.null = TRUE`.
* `icamp.big`, `icamp.cm` and `icamp.cm2` hold three tables of all sample pairs and bins at the end, and no longer several copies of each. Measured for `icamp.big`
  with 1,000 samples, 20,000 species, 201 bins, `temp.save = FALSE` and `detail.save = FALSE`: 5.1 GB at the peak, not counting the distance file (3.2 GB on
  the disk; Windows keeps as much of it in memory as there is room). It grows with the number of bins and with the square of the number of samples.
  `temp.save = TRUE` (the default) keeps the matrices of all bins as well. If memory is short, set both to `FALSE` or take a larger `bin.size.limit` (fewer bins).
* `taxa.binphy.big`, `taxa.binphy.big.cm` and `midpoint.root.big` no longer list all pairs of species at the maximum distance: there are very many if all
  tips are equally far from the root. `maxbigm` itself still gives all of them.
* `nworker` is the number of threads. Results do not depend on it, with one exception kept from 1.9.1: `NRI.cm`, `NRI.cm.big`, `NTI.cm.big`,
  `bNRI.big.cm` and `bNTI.big.cm` draw from another generator if `nworker = 1`, see "Random numbers". So do the functions which use them: those with metacommunities
  and `correct.special = TRUE`, `qpen.cm`, `icamp.cm` and `icamp.cm2`. A vector of host names is taken as that many threads of
  this computer.
* Functions still running in worker processes (`dniche`, ..., and everything listed under "Fallback") use one pool of processes for all steps of a call. It is stopped at the end of the call, also after an error.

## Random numbers
* Functions which drew their permutations in the main process (`bNRIn.p`, `NRI.p`, `NTI.p`, `bNRI.bin.big`, `bNTI.bin.big`,
  `bNTI.big`) use the same stream as 1.9.1: the same `set.seed()` gives the same result as 1.9.1.
* `RC.pc`, `RC.bin.bigc` and `bNTIn.p` use a generator of their own, seeded from the R stream. `set.seed()` now makes them
  reproducible, but the numbers differ from those of 1.9.1 (same distribution). When called directly (or by `qpen`) each call uses up two
  random numbers of the R stream; 1.9.1 uses none, except `RC.bin.bigc` with `big.method = "loop"` (its default), which draws
  everything from it. So set the seed before each function to be compared with 1.9.1. Inside `icamp.big` the R stream is left as it was.
* The mean and standard deviation of standardized effect sizes are accumulated on the fly: `SES`, `bNRI` and `bNTI` can
  differ from 1.9.1 in the last digit (tested to be below 1e-14, relative for values above 1 and absolute for the others). All other results are identical to the last bit (with the BLAS that comes with R for Windows).

* The functions with metacommunities (`*.cm`) draw in the worker processes in 1.9.1, so `set.seed()` has no effect on them. Now they use the
  generator above: `set.seed()` makes them reproducible, the distribution is the same but not the numbers, and a direct call uses up two random
  numbers of the R stream (as many as in 1.9.1 with settings listed under "Fallback"). `NRI.cm`, `NRI.cm.big`, `NTI.cm.big`, `bNRI.big.cm` and `bNTI.big.cm` with `nworker = 1` draw in the main process in
  1.9.1: there the same seed gives the same result as 1.9.1. The correction of special cases (`correct.special`) calls other functions (`NRI.cm`,
  `NTI.cm`, `RC.cm` and their versions), to which the above applies in turn: some of them draw in the worker processes in 1.9.1, and the
  amount of random numbers used up depends on them. `RC.bin.cm` with `big.method = "loop"` differs from 1.9.1 in the same way as `RC.bin.bigc`.
* "The same distribution" means the one `sample()` is meant to have. It subtracts the probabilities of the species taken from 1, so that rounding errors
  add up to about 1e-16 times the number of species: a species of weight 0 can be drawn in 1.9.1 if hardly any other weight is left. By default the code of 1.9.1
  is used if the chance of this is estimated to be above 1e-6 per random community (extremely small values in `meta.frequency`).
* `RC` and `Confidence` count the random values below and above the observed one. Values which are equal in theory can differ in the last digit, depending on the order
  in which 1.9.1 adds them up, and are counted then. This is the same here, also with `options(iCAMP.legacy = FALSE)`.
* C++ draws all randomizations at once. If a call is stopped at a warning given before or between the randomizations (`options(warn = 2)`, a handler), more random numbers
  of the R stream are used up than in 1.9.1.

## Options
* `options(iCAMP.legacy = FALSE)` corrects known defects of 1.9.1, which are kept by default (`TRUE`): abundance of
  single-species samples in the Bray-Curtis null model; `sig.index = "bNRI"` with `correct.special`; samples listed for
  `special.conf`; relative abundance within bins in `RC.bin.bigc` with `unit.sum = NULL`; distance of small bins in trees with
  polytomies; number of permutations and sample names of the RC index in `NRI.p`; `meta.ab` with species absent from `comm`
  in `RC.pc`; `special.crct` of `bNTIn.p`. With metacommunities: distances of the species in `bNRI.bin.cm` and `bNTI.bin.cm`, which belong to
  other species if the pools are in another order than `pdid.bin` (without weights, the distance of two samples which both have no species of a
  bin is then 0, as it is with weights, instead of 0/0); order of the species in `icamp.cm` and `icamp.cm2` if the distance file is not in the
  order of the tree; default `meta.ab` of `RC.cm` and `RC.bin.cm` if `meta.frequency` has other columns than `comm`; default `meta.spool` of
  `bNTI.big.cm`, which ignored `meta.group`; `unit.sum = NULL` in `RC.bin.cm`; names of `bin.strict.sp` in `taxa.binphy.big.cm`. Settings on which 1.9.1 stops
  with an error are computed, see "Errors". The corrections apply to the C++ code, not to the cases listed under "Fallback".
  Not changed: with `omit.option = "omit"` the size of a bin is its total number of species, whatever `bin.size.limit.eachmeta` is, and the omitted
  species stay in the pools of the metacommunities. A sample without any species: `icamp.big` gives `NaN` for its pairs,
  `icamp.cm` and `icamp.cm2` stop. Remove such samples first.
* `options(iCAMP.threads = n)` sets the number of threads of functions without `nworker` (`bmntd`, `bmntd.big`, `mntdn`).

## Errors
* Where 1.9.1 stops with an error, this version stops with the same error by default. With `options(iCAMP.legacy = FALSE)`
  these settings are computed: `sig.index = "bNTI"` with `correct.special`; bin ids other than 1..n in `bNRI.bin.big` /
  `bNTI.bin.big`; `RC.bin.bigc` with `big.method = "loop"` and `"SES"` (also used by `icamp.big` with more than `N.forloop`
  samples and `sig.index = "SES"`), or with bins of one species; `icamp.big` with no bin below `bin.size.limit`, or with a single
  bin; `special.method = "Simple"` with `detail.null = TRUE`; details of some functions with only two samples; two samples with three or
  more bins in `icamp.big`, `icamp.cm` and `icamp.cm2`; host names as `nworker` in the functions which test `nworker == 1`. With
  metacommunities also: pools with species which are not drawn each time (`bNRI.bin.cm`, `bNTI.bin.cm`); fewer than six strict bins
  (`taxa.binphy.big.cm`); species of the tree, or whole bins, which are not in `comm` (`icamp.cm`, `icamp.cm2`); `comm = NULL` (`metaset`);
  a data frame as `meta.ab` with the Dirichlet distribution (`RC.cm`, `RC.bin.cm`).
* The only exception: on some damaged trees (a cycle, a node without a path to the root, edges not in cladewise order in
  `tree.droot` and `taxa.binphy.big`) 1.9.1 never ends, and its memory use grows. This version stops with an error.
* More than 65,536 samples: an error, since the pairs would not fit into an R data frame.

## Warnings
* The same as in 1.9.1, including the one of R >= 4.2 on Windows that `memory.limit()` is no longer supported (not given with
  `options(iCAMP.legacy = FALSE)`). With
  `big.method = "loop"` in `RC.bin.bigc` and `RC.bin.cm`, 1.9.1 repeats the warnings about empty samples for each randomization; here they are given once per bin,
  for the observed samples. For invalid arguments, two notes of R itself may be repeated a different number of times: "restarting
  interrupted promise evaluation" (an argument whose evaluation fails) and "NAs introduced by coercion to integer range" (a huge `nworker`).

* 1.9.1 rewrites its temporary file after each bin. Here it is also written once more when a run stops, which can give a warning of its own if that fails for another
  reason, or tell the name of the file the results are in.

## Fallback
* C++ is used for ordinary input only. By default (`iCAMP.legacy = TRUE`) any argument of an unusual type, length or value is handed over
  unchanged to the R code of 1.9.1, so results, warnings and errors are those of 1.9.1.
* Arguments are evaluated when a function is entered, also those v1.9.1 does not look at with the given settings. This only matters for argument
  expressions with side effects, or which run out of memory or time.
* Missing or negative values, dissimilarities other than Bray-Curtis, `transform.method`, `na.zero = FALSE`, excluding
  conspecifics with single-species samples, distances or relative abundances between 0 and 1e-40, rows and columns of the distance matrix in different order, big matrices which are
  not of type double, or not symmetric, trees with several roots
  or other defects, tables (`table()`, `xtabs()`) and matrices whose `dimnames` have names, `options(matprod)` other than `"default"` and `"blas"`, species listed more than once in `sp.bin`
  (`RC.bin.bigc`, `RC.bin.cm`), and a few other
  rare settings are still computed by the R code of 1.9.1, at its speed. For a table use `as.data.frame.matrix(x)`.

## Other
* `icamp.big`, `icamp.cm` and `icamp.cm2` rewrite their temporary file at most every 10 minutes while looping over bins, at the end of every
  step, and when they stop before that (an error or an interrupt), so that it holds all finished bins, as in 1.9.1. If R itself is killed, or if the
  file can not be written any more (disk full), the bins finished after the last save, at most 10 minutes, are not in it. From the
  second time on, the new file is written under another name (`ts*.part`) first, so that the last complete one is never lost.
* A run continued from `temp.saved.file` gives the same numbers as an uninterrupted one if `phylo.metric = "bMNTD"` and
  `correct.special = FALSE`. Otherwise it also draws from the R stream, whose state is not in the file (as in 1.9.1): the
  result is valid but not identical.
* Worker processes load iCAMP from the library this session has loaded it from.
* An interrupted `pdist.big` removes the files it has made, and only those.
