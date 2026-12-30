# Shared internals of the functions computed by the C++ core.

.icamp <- new.env(parent = emptyenv())

# TRUE (default): reproduce iCAMP v1.9.1 including its known defects.
# options(iCAMP.legacy = FALSE) switches the corrections on, see NEWS.md.
.legacy <- function() !identical(getOption("iCAMP.legacy"), FALSE)

# Opt-in C++ acceleration for non-Bray taxonomic metrics / transform.method (default FALSE).
.cpp_taxo <- function() isTRUE(getOption("iCAMP.cpp.taxo"))

# Opt-in C++ acceleration for R edge-case inputs (table/xtabs/named dimnames, single-species
# exclude.conspecifics, duplicate species across bins; default FALSE).
.cpp_edge <- function() isTRUE(getOption("iCAMP.cpp.edge"))

.taxo_custom_warn <- function() {
  warning(
    "Custom R function transform.method detected under options(iCAMP.cpp.taxo = TRUE): ",
    "OpenMP C++ threads cannot safely invoke user-defined R functions directly. ",
    "transform.method() will run sequentially on the R main thread between C++ OpenMP sampling/distance batches ",
    "(ensure it is side-effect-free; set options(iCAMP.cpp.taxo = FALSE) to use the original R fallback).",
    call. = FALSE
  )
}

.VEGDIST_METHODS <- c(
  "manhattan", "euclidean", "canberra", "bray", "kulczynski",
  "gower", "morisita", "horn", "mountford", "jaccard",
  "raup", "binomial", "chao", "altGower", "cao",
  "mahalanobis", "clark", "chisq", "chord", "hellinger",
  "aitchison", "robust.aitchison"
)
.resolve_vegdist <- function(method) {
  if (!.str1(method)) return(NA_integer_)
  if (identical(method, "euclidian")) method <- "euclidean"
  m <- pmatch(method, .VEGDIST_METHODS)
  if (is.na(m)) NA_integer_ else as.integer(m)
}

.DECOSTAND_METHODS <- c(
  "total", "max", "frequency", "normalize", "range",
  "rank", "rrank", "standardize", "pa", "chi.square",
  "hellinger", "log", "clr", "rclr"
)
.resolve_decostand <- function(method, logbase = 2) {
  if (is.null(method)) return(0L)
  if (is.function(method)) return(-1L)
  if (!.str1(method)) return(NA_integer_)
  # Match against vegan 2.6.10's full list (including row-dropping "alr") so prefixes stay exact
  m <- pmatch(method, c(.DECOSTAND_METHODS, "alr"))
  if (is.na(m) || m > length(.DECOSTAND_METHODS)) return(NA_integer_)
  if (m == 12L && !(.num1(logbase) && is.finite(logbase) && logbase > 0 && logbase != 1)) return(NA_integer_)
  as.integer(m)
}

.onUnload <- function(libpath) {
  .cl_stop()
  library.dynam.unload("iCAMP", libpath)
}

## worker processes for the parts still written in R -------------------------------------------
# One pool serves all steps of a call and is stopped when the function called by the user returns or fails:
# like v1.9.1, nothing is left running.
# The pool is marked as busy between .cl_get() and .cl_release(). If a job was interrupted or failed,
# it still is when the next one starts: its connections may hold old results, so it is replaced.
.cl_get <- function(nworker) {
  .cl_owner(sys.nframe() - 1L)
  if (!is.null(.icamp$cl) && !isTRUE(.icamp$busy) && identical(as.character(nworker), as.character(.icamp$cl.n))) {
    .icamp$busy <- TRUE            # before the first message is sent
    ok <- try(.on_workers(.icamp$cl, function() TRUE), silent = TRUE)
    if (!inherits(ok, "try-error") && all(vapply(ok, isTRUE, TRUE))) return(.icamp$cl)
  }
  .cl_stop()
  cl <- try(parallel::makeCluster(nworker, type = "PSOCK"))
  if (inherits(cl, "try-error")) cl <- parallel::makeCluster(nworker, setup_strategy = "sequential")
  # the workers must find this version of the package first
  .on_workers(cl, function(p) .libPaths(p), unique(c(dirname(getNamespaceInfo("iCAMP", "path")), .libPaths())))
  if (!is.null(.icamp$cl)) .cl_stop()      # made meanwhile: the value of nworker came from a call which needed a pool
  .icamp$cl <- cl; .icamp$cl.n <- nworker; .icamp$busy <- TRUE
  if (is.null(.icamp$final)) { reg.finalizer(.icamp, function(e) .cl_stop(), onexit = TRUE); .icamp$final <- TRUE }
  cl
}
# stop the pool at the exit of the outermost function of this package among the first n frames
# (so on.exit() of the exported functions must have add = TRUE)
.cl_owner <- function(n) {
  ns <- topenv()
  for (i in seq_len(n)) if (identical(topenv(environment(sys.function(i))), ns)) {
    f <- sys.frame(i)
    if (!identical(f, .icamp$owner)) { do.call(base::on.exit, list(quote(.cl_end()), add = TRUE), envir = f); .icamp$owner <- f }
    break
  }
}
.cl_end <- function() { .icamp$owner <- NULL; .cl_stop() }
# a function of this namespace would make the workers load iCAMP, before they know from which library
.on_workers <- function(cl, f, ...) { environment(f) <- globalenv(); parallel::clusterCall(cl, f, ...) }
.cl_release <- function(cl) { .icamp$busy <- FALSE; invisible(NULL) }
.cl_stop <- function() {
  if (!is.null(.icamp$cl)) try(parallel::stopCluster(.icamp$cl), silent = TRUE)
  .icamp$cl <- NULL; .icamp$busy <- FALSE
}
# number of threads; a vector of host names, as accepted by makeCluster(), counts as that many threads
.nthread <- function(nworker) {
  if (is.numeric(nworker) && length(nworker) == 1 && is.finite(nworker)) max(1L, as.integer(nworker)) else max(1L, length(nworker))
}

## arguments of the usual form -----------------------------------------------------------------------
# By default (iCAMP.legacy = TRUE) the C++ core only takes arguments of the usual form: single flags and numbers, plain
# matrices or data frames with unique names, and so on. All others are handed over, unchanged, to the code of v1.9.1,
# which gives its own result or stops with its own error. So a condition here may be too strict, but never too loose.
.plain <- function(x, at = "names") !is.object(x) && all(names(attributes(x)) %in% at)
.num1 <- function(x) is.numeric(x) && length(x) == 1 && .plain(x) && !is.na(x)
.int1 <- function(x) .num1(x) && x >= 1 && x <= .Machine$integer.max && x == trunc(x)
.flag <- function(x) is.logical(x) && length(x) == 1 && .plain(x) && !is.na(x)
.str1 <- function(x) is.character(x) && length(x) == 1 && !is.na(x)
.one_of <- function(x, set) !.legacy() || (is.character(x) && length(x) > 0 && x[1] %in% set)
.std_names <- function(x) is.character(x) && is.null(attributes(x)) && length(x) > 0 && !anyNA(x) && all(nzchar(x)) && !anyDuplicated(x)
.std_names_dup <- function(x) is.character(x) && is.null(attributes(x)) && length(x) > 0 && !anyNA(x) && all(nzchar(x))
# names of the species of a big matrix: numbers if read from a file with ids like 1, 2, 3
.std_ids <- function(x) {
  !.legacy() || .std_names(if (is.null(attributes(x)) && (is.integer(x) || (is.double(x) && all(is.finite(x)) && all(x == trunc(x) & abs(x) < 1e15)))) as.character(x) else x)
}
# names of files to be made: v1.9.1 stops, or overwrites one file with another, if they are the same or not plain
.std_files <- function(x) {
  !.legacy() || (all(vapply(x, .str1, TRUE)) && all(nzchar(unlist(x))) && all(nchar(unlist(x)) <= 200) && !any(grepl("[<>:\"/\\\\|?*[:cntrl:]]|^[ .~]|[ .]$", unlist(x))) && !anyDuplicated(tolower(unlist(x))) &&
                   !any(grepl("^(con|prn|aux|nul|com[0-9]|lpt[0-9])([.]|$)", tolower(unlist(x)))))
}
# errors of the session, not of an argument: no memory left, or a time limit reached (in the language of the session;
# other text may stand before it, as in errors from choosing an S4 method)
.no_resource <- function(e) {
  z <- gettext(c("cannot allocate vector of size %0.1f Gb", "cannot allocate vector of size %0.1f Mb", "cannot allocate vector of size %0.1f Kb", "cannot allocate vector of length %lld",
                 "vector memory exhausted (limit reached?)", "memory exhausted (limit reached?)",
                 "reached elapsed time limit", "reached session elapsed time limit", "reached CPU time limit", "reached session CPU time limit"), domain = "R")
  z <- c("mem.maxVSize()", "cannot allocate", sub("%.*", "", z))
  any(vapply(z[nchar(z) > 3], grepl, TRUE, x = conditionMessage(e), fixed = TRUE))
}
# The conditions at the head of a function. They look at all arguments, also at those v1.9.1 does not need with the
# given settings, or needs later. So an error in one of them means: leave it to v1.9.1, with .v191()
.gate <- function(ok) {
  if (!.legacy()) return(isTRUE(ok))
  .icamp$gate_err <- FALSE
  tryCatch(isTRUE(ok), error = function(e) { if (.no_resource(e)) stop(e); .icamp$gate_err <- TRUE; FALSE })
}
.v191 <- function(expr) {
  # the argument which has failed in .gate() is evaluated once more: drop the one warning of R about this
  extra <- isTRUE(.icamp$gate_err); .icamp$gate_err <- FALSE
  if (!.legacy()) return(.no_memo(expr))
  if (!extra) return(expr)
  withCallingHandlers(expr, warning = function(w) {
    if (extra && identical(conditionMessage(w), gettext("restarting interrupted promise evaluation", domain = "R"))) {
      extra <<- FALSE; invokeRestart("muffleWarning")
    }
  })
}
# ---- warnings of v1.9.1 ----
# memory limit on Windows, with the warning of R >= 4.2 that memory.limit() is no longer supported
.no_memo <- function(expr) {      # iCAMP.legacy = FALSE: without this warning
  withCallingHandlers(expr, warning = function(w) if (grepl("memory.limit()", conditionMessage(w), fixed = TRUE)) invokeRestart("muffleWarning"))
}
.memory_limit <- function(G) {
  .icamp$memo_msg <- NULL
  if (.Platform$OS.type != "windows" || !.legacy()) return(invisible(NULL))
  withCallingHandlers({
    if (utils::memory.limit() < G * 1024) {
      memotry <- try(utils::memory.limit(size = G * 1024), silent = TRUE)
      if (inherits(memotry, "try-error")) warning(memotry[1])
    }
  }, warning = function(w) .icamp$memo_msg <- conditionMessage(w))
  invisible(NULL)
}
# the code of v1.9.1 called after .memory_limit(): it would give the same warning a second time
# given: other warnings the function has given so far
.again <- function(expr, given = NULL) {
  if (!.legacy()) return(.no_memo(expr))
  left <- c(.icamp$memo_msg, given)
  withCallingHandlers(expr, warning = function(w) {
    i <- match(conditionMessage(w), left)
    if (!is.na(i)) { left <<- left[-i]; invokeRestart("muffleWarning") }
  })
}
# "no non-missing arguments to min": in mntdn(), unweighted, for each sample with less than two species
.min_warning <- function(k) if (k > 0 && .legacy()) apply(matrix(0, 0, k), 2, min, na.rm = TRUE)
# vegan::vegdist() on samples without any individual
.empty_warning <- function(comm, unit.sum) {
  k <- sum(rowSums(comm) == 0)
  if (is.null(unit.sum) && k > 0 && .legacy()) vegan::vegdist(matrix(0, k, 1), method = "bray")
}
# hosts: v1.9.1 also runs with a vector of host names, one worker process each
# matprod: with the other choices R adds up the matrix products in another way than the C++ code does
.std_args <- function(flags = list(), nums = list(), rand = 1, nworker = 1, hosts = FALSE) {
  !.legacy() || (isTRUE(getOption("matprod") %in% c("default", "blas")) && all(vapply(flags, .flag, TRUE)) && all(vapply(nums, .num1, TRUE)) && .int1(rand) &&
                   (.int1(nworker) || (hosts && is.character(nworker) && length(nworker) > 0 && all(nworker %in% "localhost"))))
}
# a matrix or data frame of numbers with row and column names
.std_table <- function(x) {
  if (!.legacy()) return(TRUE)
  if (is.data.frame(x)) {
    rn <- attr(x, "row.names")
    return(identical(class(x), "data.frame") && (.std_names(rn) || (is.integer(rn) && !anyNA(rn) && !anyDuplicated(rn))) && all(names(attributes(x)) %in% c("names", "class", "row.names")) && nrow(x) > 0 &&
             .std_names(names(x)) && all(vapply(x, function(v) is.numeric(v) && .plain(v), TRUE)))
  }
  if (.cpp_edge()) {
    is_tab <- inherits(x, "table") && all(class(x) %in% c("xtabs", "table")) && length(dim(x)) == 2L
    is_mat <- is.matrix(x) && !is.object(x)
    return((is_mat || is_tab) && is.numeric(x) && .std_names(rownames(x)) && .std_names(colnames(x)))
  }
  is.matrix(x) && is.numeric(x) && !is.object(x) && is.null(names(dimnames(x))) && .std_names(rownames(x)) && .std_names(colnames(x))
}
.std_unit <- function(u) !.legacy() || is.null(u) || (is.numeric(u) && .plain(u))
# Ids of the bins: v1.9.1 compares an id with all columns of sp.bin, so other columns must not contain any of the ids
.std_bins <- function(sp.bin, allow.dup = FALSE) {
  if (!.legacy()) return(TRUE)
  rn_ok <- if (allow.dup) .std_names_dup(rownames(sp.bin)) else .std_names(rownames(sp.bin))
  if (!(identical(class(sp.bin), "data.frame") || (is.matrix(sp.bin) && !is.object(sp.bin))) || !nrow(sp.bin) || !ncol(sp.bin) || !rn_ok) return(FALSE)
  col <- lapply(seq_len(ncol(sp.bin)), function(k) sp.bin[, k])
  if (!all(vapply(col, function(v) (is.numeric(v) || is.character(v) || identical(class(v), "factor")) && is.null(dim(v)) && !anyNA(v) &&
                    (!is.numeric(v) || (.plain(v) && all(is.finite(v)) && all(v == trunc(v) & abs(v) < 1e15))), TRUE))) return(FALSE)
  !any(unlist(lapply(col[-1], as.character)) %in% as.character(col[[1]]))
}
# the big.matrix of a descriptor file; NULL if v1.9.1 has to look at it
.attach_pd <- function(wd, desc) {
  if (!.legacy()) return(bigmemory::attach.big.matrix(dget(paste0(wd, "/", desc))))
  if (!.str1(wd) || !.str1(desc)) return(NULL)
  warned <- FALSE
  x <- withCallingHandlers(tryCatch(bigmemory::attach.big.matrix(dget(paste0(wd, "/", desc))), error = function(e) if (.no_resource(e)) stop(e)),
                           warning = function(w) { warned <<- TRUE; invokeRestart("muffleWarning") })
  if (!warned) x
}
# A complete tree with one root and nodes numbered as in ape. range: nodes which must have a path to the root
.std_tree <- function(tree, range = NULL) {
  if (!.legacy()) { .need_length(tree); return(TRUE) }          # the C++ code tells what is wrong
  if (!is.list(tree)) return(FALSE)
  e <- tree$edge; l <- tree$edge.length; tip <- tree$tip.label
  is.matrix(e) && is.numeric(e) && !anyNA(e) && .plain(e, "dim") && ncol(e) == 2 && nrow(e) > 1 && is.numeric(l) && .plain(l, NULL) && length(l) == nrow(e) && all(is.finite(l)) &&
    (is.double(l) || sum(abs(as.double(l))) <= .Machine$integer.max) &&          # sums of integers may overflow
    .plain(tip, NULL) && .std_names(tip) && length(tip) > 1 && (sum(startsWith(names(tree), "tip")) == 1 || identical(tree[["tip"]], tip)) && (is.integer(e) || !any(e != trunc(e) | abs(e) > 1e9)) &&
    (is.null(range) || (is.numeric(range) && .plain(range, NULL) && length(range) > 0 && !anyNA(range) && all(range == trunc(range) & range >= 1 & range <= 1e9))) &&
    .tree_ok_cpp(e, l, length(tip), as.integer(if (is.null(range)) 1L else range))
}

## random numbers ------------------------------------------------------------------------------
# Same permutations, from the same random number stream, as permute::shuffleSet(n, nset).
# Small n goes to permute, which enumerates all permutations if there are too few of them.
.shuffle <- function(n, nset) {
  if (n >= 10 && nset <= 1e5) return(.shuffle_set_cpp(n, nset))
  p <- permute::shuffleSet(n, nset)
  matrix(as.integer(p), nrow = nrow(p), ncol = ncol(p))
}
# Seed (two 32-bit numbers) of the C++ generators. Inside icamp.big and the special-case
# corrections the state of the generator of R is restored, so that the permutations drawn
# afterwards are those of v1.9.1 with the same set.seed(). The seeds are kept different by the number of
# draws so far, added to the first number, and by `salt`, added to the second one (both one to one).
.seed_pair <- function() {
  if (is.null(.icamp$salt)) return(floor(stats::runif(2) * 2^32))
  g <- globalenv()
  if (!exists(".Random.seed", envir = g, inherits = FALSE)) stats::runif(1)
  old <- get(".Random.seed", envir = g, inherits = FALSE)
  on.exit(assign(".Random.seed", old, envir = g))
  .icamp$draw <- .icamp$draw + 1
  mul <- function(s) ((s * 40503) %% 65536) * 65536 + s * 31153    # s * 2654435761 modulo 2^32, below 2^53
  (floor(stats::runif(2) * 2^32) + c(mul(.icamp$draw), mul(.icamp$salt))) %% 2^32
}
# in icamp.big the salt depends on the step and the bin only, so that a run resumed from a temporary
# file does not repeat random numbers used before the break; stage: 0..7, i: bin
.set_salt <- function(stage, i = 0) { .icamp$salt <- i * 8 + stage; .icamp$draw <- 0 }
# the call of maxbigm() in expr gives only the first n positions of the maximum: with an ultrametric tree, half of all
# pairs of species or more may have it
.max_pos <- function(n, expr) {
  .icamp$max_pos <- n; on.exit(.icamp$max_pos <- NULL)
  force(expr)
}
.take_pos <- function() { n <- .icamp$max_pos; .icamp$max_pos <- NULL; if (is.null(n)) -1L else n }
.salted <- function(expr) {
  if (is.null(.icamp$salt)) { .set_salt(0); on.exit(.icamp$salt <- NULL) }
  force(expr)
}
.invperm <- function(perm) {
  out <- perm
  for (i in seq_len(nrow(perm))) out[i, perm[i, ]] <- seq_len(ncol(perm))
  out
}

## conditions for the C++ core -------------------------------------------------------------------
.good <- function(x) is.numeric(x) && length(x) > 0 && all(is.finite(x)) && min(x) >= 0
# distances or relative abundances so small that the variance of the null values may be zero as a double are
# left to v1.9.1 (.big_ok_cpp has the same limit)
.good_dis <- function(x) .good(x) && !any(x > 0 & x < 1e-40)
.good_ratio <- function(comm, unit.sum = NULL, lim = 1e40) {
  x <- comm[comm > 0]
  if (!length(x)) return(TRUE)
  if (is.null(unit.sum)) return(min(x) >= max(rowSums(comm)) / lim)
  u <- unit.sum[unit.sum > 0]
  !length(u) || (min(x) >= max(u) / lim && max(x) / lim <= min(u))
}
# number of tips: like this in v1.9.1, which gives a warning with options(warnPartialMatchDollar = TRUE)
.n_tip <- function(tree) if (.legacy()) length(tree$tip) else length(tree$tip.label)
.good_unit <- function(u, n) is.null(u) || (.good(u) && length(u) %in% c(1, n))
# columns of the species of each bin
.bin_cols <- function(sp.bin, bin.lev, sp) lapply(unname(split(rownames(sp.bin), factor(sp.bin[, 1], levels = bin.lev))), match, sp)
# a species is in several bins, or several times in one bin
.in_two_bins <- function(cols) { x <- unlist(cols); anyDuplicated(x[!is.na(x)]) > 0 }
.as_comm <- function(x) {
  if (is.data.frame(x)) return(as.matrix(x, rownames.force = TRUE))
  if (.cpp_edge() && (inherits(x, "table") || !is.null(names(dimnames(x))))) {
    d <- dim(x); dn <- dimnames(x)
    x <- unclass(x)
    attributes(x) <- list(dim = d, dimnames = if (is.null(dn)) NULL else unname(dn))
  }
  x
}
# names of the samples in results made with as.matrix() in v1.9.1, which drops automatic row names
.plain_names <- function(x) rownames(if (is.data.frame(x)) as.matrix(x) else x)

## significance from the counts returned by the C++ core -----------------------------------------
.sig_vec <- function(r, sig, tax = FALSE, nrand = r$nrand) {
  if (sig == "RC") {
    a <- (r$gt + 0.5 * (r$nrand - r$gt - r$lt)) / nrand
    if (tax) (a - 0.5) * 2 else 2 * a - 1
  } else if (sig == "Confidence") {
    a <- r$gt / nrand; b <- r$lt / nrand
    id <- which(b > a); a[id] <- -b[id]
    a
  } else (r$obs - r$mean) / r$sd
}
.is_ses <- function(sig) sig %in% c("SES", "bNRI", "bNTI")

# the null values of all pairs, as returned with detail.null = TRUE
.pair_names <- function(nm) {
  n <- length(nm); if (n < 2) return(data.frame(name1 = character(0), name2 = character(0), stringsAsFactors = FALSE))
  k <- rep(seq_len(n - 1), (n - 1):1)
  i <- unlist(lapply(seq_len(n - 1), function(x) (x + 1):n))
  data.frame(name1 = nm[i], name2 = nm[k], stringsAsFactors = FALSE)
}
.rand_table <- function(nm, m) {
  colnames(m) <- paste0("rand", seq_len(ncol(m)))
  data.frame(.pair_names(nm), m, stringsAsFactors = FALSE)
}

## phylogenetic null models ------------------------------------------------------------------------
.phylo_ok <- function(comm, dis, unit.sum) {
  is.matrix(comm) && is.matrix(dis) && nrow(comm) > 1 && ncol(comm) > 1 && nrow(dis) == ncol(dis) &&
    !is.null(rownames(comm)) && !anyDuplicated(rownames(comm)) && !is.null(colnames(comm)) && !anyDuplicated(colnames(comm)) &&
    identical(colnames(comm), rownames(dis)) && identical(colnames(comm), colnames(dis)) && .good(comm) && .good_dis(dis) && .good_unit(unit.sum, nrow(comm)) &&
    .good_ratio(comm, unit.sum)
}
# weights of the species, as in bmpd() and bmntd(); unit.sum may be NULL
.phylo_weights <- function(comm, metric, weighted, unit.sum) {
  if (metric == "bMPD") {
    if (!weighted) comm[comm > 0] <- 1
    if (is.null(unit.sum)) { unit.sum <- rowSums(comm); unit.sum[unit.sum == 0] <- 1 }
    return(comm / unit.sum)
  }
  if (!weighted) { comm[comm > 0] <- 1; return(comm) }
  p <- comm / (if (is.null(unit.sum)) rowSums(comm) else unit.sum)
  p[rowSums(comm) == 0, ] <- 0
  p
}
# index matrix of one bin from the result of the C++ core
.index_matrix <- function(r, sig, nm, tax = FALSE) .sym_cpp(.sig_vec(r, sig, tax), length(nm), 0, nm)
.na0 <- function(x) { x[is.na(x)] <- 0; x }

# null model within one bin (bNRIn.p, bNTIn.p); NULL if the C++ core does not cover the setting
# ord: position of the species of comm in the distance matrix given by the user, if reordered
.within_bin <- function(metric, comm, dis, nworker, memo, weighted, rand, output.obs, sig.index, unit.sum, correct.special,
                        detail.null, special.method, ses.cut, rc.cut, conf.cut, dirichlet, exclude = FALSE, ord = NULL) {
  comm <- .as_comm(comm); dis <- .as_comm(dis)
  if (!.phylo_ok(comm, dis, unit.sum)) return(NULL)
  mntd <- metric == "bMNTD"
  # v1.9.1 stops in some of these: special.ses or sig.nti not found
  if (!.std_unit(unit.sum) || (.legacy() && correct.special && ((!mntd && detail.null && special.method == "Simple") || (mntd && sig.index == "bNTI")))) return(NULL)
  ns <- rowSums(comm > 0)
  if (mntd && !weighted && sum(ns == 0) > 1) return(NULL)
  if (exclude && any(ns == 1) && !.cpp_edge()) return(NULL)
  w <- .phylo_weights(comm, metric, weighted, unit.sum)
  if (!.good(w)) return(NULL)
  storage.mode(w) <- "double"; storage.mode(dis) <- "double"
  n <- ncol(comm); nm <- rownames(comm)
  if (mntd) {                      # drawn by the worker processes in v1.9.1
    hook <- getOption("iCAMP.debug.perm")
    perm <- if (is.function(hook)) .invperm(hook(n, rand)) else .shuffle_own_cpp(n, rand, .seed_pair())
    if (!is.null(ord)) perm <- matrix(order(ord)[perm[, ord]], nrow(perm))
  } else {
    perm <- .shuffle(n, rand)
    if (n == 2) perm <- matrix(2:1, nrow = 1)
    if (nrow(perm) < rand) { perm <- rbind(perm, seq_len(n)); rand <- nrow(perm) }
  }
  message("Now randomizing ", if (mntd) "betaMNTD" else "betaMPD", ". Begin at ", date(), ".")
  r <- .within_null_cpp(w, dis, perm, mntd, !weighted, exclude, .is_ses(sig.index), detail.null, .nthread(nworker))
  .phylo_out(metric, r, nm, sig.index, output.obs, detail.null, if (correct.special) function(r, result) {
    if (special.method == "Simple" && !mntd) return(list(index = .fix_simple(comm, result, sig.index), special = NULL))
    message("Now fixing special cases. Begin at ", date(), ".")
    .fix_special(metric, comm, dis, r, result, nworker, weighted, rand, sig.index, unit.sum, detail.null,
                 special.method, ses.cut, rc.cut, conf.cut, dirichlet, TRUE, memo)
  })
}
# result of the functions for one bin; fix: correction of the special cases, or NULL
.phylo_out <- function(metric, r, nm, sig.index, output.obs, detail.null, fix) {
  z <- list(index = .index_matrix(r, sig.index, nm))
  if (is.function(fix)) z <- fix(r, z$index)
  out <- list(index = .na0(z$index), sig.index = sig.index)
  if (output.obs) {
    out <- c(out, list(obs = .sym_cpp(r$obs, length(nm), 0, nm)))
    names(out)[3] <- if (metric == "bMNTD") "betaMNTD.obs" else "betaMPD.obs"
  }
  if (detail.null) out <- c(out, list(rand = .rand_table(nm, r$rand), special.crct = z$special))
  out
}
.fix_simple <- function(comm, result, sig.index) {
  v <- if (sig.index %in% c("RC", "Confidence")) 1.1 else 99
  zero <- which(rowSums(comm) == 0); many <- which(rowSums(comm) > 1)
  if (length(zero) > 0) { result[zero, many] <- v; result[many, zero] <- v }
  one <- which(rowSums(comm > 0) == 1)
  if (length(one) > 1) {
    s <- max.col(comm[one, , drop = FALSE] > 0, ties.method = "first")
    same <- outer(s, s, "=="); diag(same) <- FALSE
    x <- result[one, one]; x[same] <- -v; result[one, one] <- x
  }
  result
}

# null model across all bins (bNRI.bin.big, bNTI.bin.big)
.across_bins <- function(metric, comm, pd.desc, pd.wd, pdid.bin, sp.bin, nworker, memo, weighted, rand, output.obs,
                         sig.index, unit.sum, correct.special, detail.null, special.method, ses.cut, rc.cut, conf.cut,
                         dirichlet, exclude = FALSE) {
  comm <- .as_comm(comm); mntd <- metric == "bMNTD"
  if (!(is.matrix(comm) && nrow(comm) > 1 && ncol(comm) > 1 && .good(comm) && .good_unit(unit.sum, nrow(comm)) &&
        .good_ratio(comm, unit.sum))) return(NULL)
  if (is.null(rownames(comm)) || anyDuplicated(rownames(comm)) || anyDuplicated(colnames(comm))) return(NULL)
  if ((exclude && !.cpp_edge()) || (mntd && !weighted) || (!is.null(unit.sum) && any(unit.sum == 0))) return(NULL)
  if (!.std_unit(unit.sum) || !.std_bins(sp.bin)) return(NULL)
  bin.lev <- levels(as.factor(sp.bin[, 1])); nb <- length(bin.lev)
  # Settings with which v1.9.1 stops: bin ids other than 1..n, a single bin (bMPD), sig.index "bNTI", and the details
  # of the correction with only two samples
  if (.legacy() && (nb < 1 || !setequal(bin.lev, seq_len(nb)) || (nb == 1 && !mntd) || (mntd && sig.index == "bNTI") ||
                    (nrow(comm) == 2 && correct.special && detail.null))) return(NULL)
  # pdid.bin is ordered by bin number; levels of character ids are sorted as text ("1", "10", "2")
  if (setequal(bin.lev, seq_len(nb))) bin.lev <- as.character(seq_len(nb))
  cols <- .bin_cols(sp.bin, bin.lev, colnames(comm))
  if (anyNA(unlist(cols)) || any(lengths(cols) < 2) || !identical(lengths(cols), unname(lengths(pdid.bin)))) return(NULL)
  pd <- .attach_pd(pd.wd, pd.desc)
  if (.legacy() && (is.null(pd) || !identical(class(pdid.bin), "list") || nrow(pd) != ncol(pd) ||
                    !all(vapply(pdid.bin, function(i) is.numeric(i) && .plain(i) && !anyNA(i) && all(i >= 1 & i <= nrow(pd) & i == trunc(i)) && !anyDuplicated(i), TRUE)))) return(NULL)
  ds <- lapply(pdid.bin, function(i) { i <- unname(i); d <- pd[i, i]; storage.mode(d) <- "double"; d })
  if (!all(vapply(ds, .good_dis, TRUE))) return(NULL)
  com <- comm
  if (!weighted) com[com > 0] <- 1
  storage.mode(com) <- "double"
  n <- ncol(comm); nm <- rownames(comm); N <- length(nm)
  perm <- .shuffle(n, rand)
  if (n == 2) perm <- matrix(2:1, nrow = 1)
  if (nrow(perm) < rand) { perm <- rbind(perm, seq_len(n)); rand <- nrow(perm) }
  message("Now randomizing ", if (mntd) "betaMNTD" else "betaMPD", " across all bins. Begin at ", date(), ".")
  r <- .across_null_cpp(com, cols, ds, perm, if (is.null(unit.sum)) numeric(0) else rep_len(as.numeric(unit.sum), N),
                        mntd, weighted, exclude, .is_ses(sig.index), detail.null, .nthread(nworker))
  .across_out(metric, r, nm, sig.index, output.obs, detail.null, if (correct.special) function(u, index) {
    cu <- comm[, cols[[u]], drop = FALSE]; d <- ds[[u]]; dimnames(d) <- list(colnames(cu), colnames(cu))
    .fix_special(metric, cu, d, r[[u]], index, nworker, weighted, rand, sig.index, unit.sum, detail.null,
                 special.method, ses.cut, rc.cut, conf.cut, dirichlet, FALSE, memo)
  })
}
# result of the functions for all bins; fix: correction of the special cases of bin u, or NULL
.across_out <- function(metric, r, nm, sig.index, output.obs, detail.null, fix) {
  N <- length(nm); nb <- length(r)
  res <- lapply(r, .index_matrix, sig = sig.index, nm = nm)
  special <- NULL
  if (is.function(fix)) {
    message("Now fixing special cases. Begin at ", date(), ".")
    z <- .salted(lapply(seq_len(nb), function(u) fix(u, res[[u]])))
    res <- lapply(z, function(x) .na0(x$index))
    if (detail.null) {
      tab <- function(k) {
        x <- vapply(z, function(y) y$special[[k]][lower.tri(y$special[[k]])], numeric(N * (N - 1) / 2))
        x <- matrix(x, ncol = nb, dimnames = list(NULL, paste0("bin", seq_len(nb))))
        data.frame(.pair_names(nm), x, stringsAsFactors = FALSE)
      }
      special <- list(special.ses.bin = tab(1), special.rc.bin = tab(2), special.conf.bin = tab(3))
    }
  }
  out <- list(index = res, sig.index = sig.index)
  if (output.obs) {
    out <- c(out, list(obs = lapply(r, function(x) .sym_cpp(x$obs, N, 0, nm))))
    names(out)[3] <- if (metric == "bMNTD") "betaMNTD.obs" else "betaMPD.obs"
  }
  if (detail.null) out <- c(out, list(rand = lapply(r, function(x) .rand_table(nm, x$rand)), special.crct = special))
  out
}

# result of NRI.* and NTI.*. x: one row per sample, first column observed, then the randomizations
.single_out <- function(mntd, x, sampname, sig.index, output, rand) {
  f <- if (mntd) "NTI" else "NRI"; d <- if (mntd) "MNTD" else "MPD"
  nm <- list(sampname, NULL); o <- x[, 1]
  null <- x[, -1, drop = FALSE]; rownames(null) <- sampname
  one <- function(v) matrix(v, ncol = 1, dimnames = nm)
  tab <- function(m, name) { z <- data.frame(x = m, stringsAsFactors = FALSE); names(z) <- name; z }
  out <- list()
  if (sig.index %in% c("SES", f, "all")) out$SES <- tab(one(.na0((apply(null, 1, mean) - o) / apply(null, 1, stats::sd))), f)
  if (sig.index %in% c("Confidence", "all")) {
    a <- rowSums(o > null) / rand; b <- rowSums(o < null) / rand
    id <- which(b > a); a[id] <- -b[id]
    out$Confidence <- tab(one(.na0(a)), paste0("C", d))
  }
  if (sig.index %in% c("RC", "all")) {
    a <- rowSums(o > null) / rand; b <- rowSums(o == null) / rand
    RC <- one(2 * (a + 0.5 * b) - 1)
    if (.legacy() && !mntd) rownames(RC) <- NULL
    out$RC <- tab(RC, paste0("RC", d))
  }
  more <- NULL
  if (output) {
    colnames(null) <- paste0("rand", seq_len(ncol(null)))
    more <- list(tab(one(o), d), null); names(more) <- paste0(d, c(".obs", ".rand"))
  }
  if (sig.index == "all") return(c(out, more))
  if (output) c(list(index = out[[1]]), more) else out[[1]]
}

## tables of all pairs of samples and bins, without copies of the whole table: 1000 samples and 400 bins are 1.6 GB -------------
# matrices of the same size and names; not only one pair of samples
.same_bins <- function(x) {
  if (!identical(class(x), "list") || length(x) < 2) return(FALSE)
  d <- dim(x[[1]]); n <- dimnames(x[[1]])
  all(vapply(x, function(v) is.matrix(v) && is.double(v) && .plain(v, c("dim", "dimnames")) && identical(dim(v), d) && identical(dimnames(v), n), TRUE)) &&
    d[1] > 2 && d[1] == d[2] && .std_names(n[[1]]) && .std_names(n[[2]])
}
# dist.bin.3col() for the list `name` in env, whose matrices are dropped one by one
.bins_3col <- function(env, name, obj.name) {
  if (!.same_bins(env[[name]])) return(iCAMP::dist.bin.3col(env[[name]], obj.name = obj.name))
  nb <- length(env[[name]]); d <- dimnames(env[[name]][[1]]); n <- length(d[[1]])
  low <- which(lower.tri(matrix(0, n, n))); out <- vector("list", nb + 2)
  out[[1]] <- d[[1]][(low - 1) %% n + 1]; out[[2]] <- d[[2]][(low - 1) %/% n + 1]
  for (i in seq_len(nb)) { out[[i + 2]] <- env[[name]][[i]][low]; env[[name]][i] <- list(NULL) }
  names(out) <- c("name1", "name2", paste0(paste(c(obj.name, "bin"), collapse = "."), seq_len(nb)))
  class(out) <- "data.frame"; attr(out, "row.names") <- .set_row_names(length(low))      # attributes in the order of data.frame()
  out
}
# mean relative abundance of each bin in the two samples of each pair (rows of xx)
.bin_weight <- function(xx, bin.abund, total, samp, lev) {
  id <- function(k) match(xx[, k], rownames(bin.abund)); of <- function(k) unname(total[match(xx[, k], samp)])
  a <- id(1); b <- id(2); sa <- of(1); sb <- of(2)
  out <- c(list(xx[, 1], xx[, 2]), lapply(seq_along(lev), function(u) { x <- unname(bin.abund[, u]); (x[a] / sa + x[b] / sb) / 2 }))
  names(out) <- c("samp1", "samp2", paste("bin", lev, sep = ""))
  attr(out, "row.names") <- .set_row_names(nrow(xx)); class(out) <- "data.frame"
  out
}

# both are plain FALSE: only the matrices of the index are needed. detail is evaluated first
.neither <- function(detail, output) .flag(detail) && !detail && .flag(output) && !output

## Taxonomic null model (Bray-Curtis fast path + opt-in general vegan C++ path) ---------------------
# com: samples x species; bins: list of columns of com; samples: rows to be compared; fin: applied to the result of each bin
.rc_core <- function(com, bins, rand, nworker, unit.sum, prob.ab, sig.index, detail.null, dirichlet,
                     single.bin, samples = seq_len(nrow(com)), cm = NULL, fin = identity,
                     taxo.metric = "bray", transform.method = NULL, logbase = 2, na.zero = TRUE) {
  N <- nrow(com); Si <- rowSums(com > 0); Ni <- rowSums(com)
  group <- integer(N)
  if (is.null(cm)) {
    prob.sp <- colSums(com > 0); ab <- matrix(prob.ab[seq_len(ncol(com))])
  } else {      # metacommunities: rows of cm$freq and cm$ab; the random communities have the species of cm$freq
    group <- cm$group; ab <- t(cm$ab)
    prob.sp <- t(cm$freq); prob.ab <- cm$ab0
  }
  size <- dim(ab); prob.sp <- matrix(as.numeric(prob.sp), nrow(ab)); ab <- matrix(as.numeric(ab), nrow(ab)); dim(ab) <- dim(prob.sp) <- size
  us <- if (is.null(unit.sum)) numeric(0) else rep_len(as.numeric(unit.sum), N)
  inj <- NULL
  hook <- getOption("iCAMP.debug.community")          # tests only: random communities from outside
  if (is.function(hook)) {
    i <- order(group)
    inj <- lapply(hook(com, rand, if (is.null(cm)) prob.sp else cm$freq, prob.ab, Si[i], Ni[i], dirichlet), as.matrix)
  }
  storage.mode(com) <- "double"
  if (!length(inj)) inj <- NULL
  # the arguments are evaluated once, in this order: some change the random numbers or give a warning
  force(dirichlet); legacy <- .legacy() && is.null(cm); rand <- as.integer(rand); seed <- if (is.null(inj)) .seed_pair() else numeric(0)
  ses <- .is_ses(sig.index); force(detail.null); nt <- .nthread(nworker)
  # So many bins at once that their counters take up to 0.8 GB. The random communities depend on the seed, the randomization and the
  # sample only: they are the same for the next bins.
  n <- length(samples); bsize <- getOption("iCAMP.debug.block")
  if (is.null(bsize)) bsize <- if (.flag(detail.null) && !detail.null) max(1, floor(8e8 / (n * (n - 1) / 2 * if (ses) 95 else 45))) else length(bins)
  nbins_all <- if (is.null(cm)) bins else cm$bins
  out <- vector("list", length(bins))
  std_bray <- identical(taxo.metric, "bray") && is.null(transform.method)
  if (std_bray) {
    metric <- if (!is.null(unit.sum)) 0L else if (single.bin) 2L else if (.legacy()) 1L else 3L
    for (u in if (length(bins)) split(seq_along(bins), (seq_along(bins) - 1) %/% bsize) else list(integer(0))) {
      r <- .rc_null_cpp(com, bins[u], nbins_all[u], us, metric, prob.sp, ab,
                        group, as.integer(Si), as.numeric(Ni), dirichlet, legacy, rand, seed, ses, detail.null, as.integer(samples), nt, inj)
      out[u] <- lapply(r, fin)
    }
    return(out)
  }
  vm <- .resolve_vegdist(taxo.metric)
  dm <- .resolve_decostand(transform.method, logbase)
  if (dm >= 0L) {
    for (u in if (length(bins)) split(seq_along(bins), (seq_along(bins) - 1) %/% bsize) else list(integer(0))) {
      r <- .rc_taxo_null_cpp(com, bins[u], nbins_all[u], vm, dm, as.numeric(logbase), isTRUE(na.zero),
                             prob.sp, ab, group, as.integer(Si), as.numeric(Ni), dirichlet, legacy,
                             rand, seed, ses, detail.null, nt, inj)
      out[u] <- lapply(r, fin)
    }
    return(out)
  }
  # Custom R function transform.method: OpenMP C++ threads cannot safely call back into R, so draw in C++ OpenMP
  # batches, emit a safety warning, transform on the R main thread, then compute vegdist and Accum in C++ OpenMP.
  .taxo_custom_warn()
  as_num_mat <- function(x) {
    if (is.data.frame(x)) x <- as.matrix(x, rownames.force = TRUE)
    if (!is.matrix(x) || !is.numeric(x)) stop("transform.method must return a numeric matrix or data.frame.")
    storage.mode(x) <- "double"
    x
  }
  remap_bins <- function(b_list, src_cn, dst_cn, dst_nc) {
    if (single.bin) return(list(seq_len(dst_nc)))
    if (identical(dst_cn, src_cn) || (is.null(dst_cn) && dst_nc == length(src_cn))) return(b_list)
    if (is.null(dst_cn)) stop("custom transform.method changed columns without preserving colnames.")
    mp <- match(src_cn, dst_cn)
    res <- lapply(b_list, function(b) mp[b])
    if (anyNA(unlist(res))) stop("custom transform.method dropped species required by sp.bin.")
    res
  }
  obs_t <- as_num_mat(transform.method(com))
  if (nrow(obs_t) != N) stop("custom transform.method changed the number of samples.")
  obins_t <- remap_bins(bins, colnames(com), colnames(obs_t), ncol(obs_t))
  xp <- .rc_taxo_custom_init_cpp(obs_t, obins_t, vm, isTRUE(na.zero), rand, ses, detail.null, nt)
  rn <- rownames(com); cn <- if (is.null(cm)) colnames(com) else colnames(cm$freq)
  P <- nrow(prob.sp)
  it_batch <- max(1L, min(rand, max(8L, 4L * nt), as.integer(floor(1.28e8 / max(1, as.double(N) * P * 8)))))
  b0 <- 0L
  while (b0 < rand) {
    cnt <- min(it_batch, rand - b0)
    raw_mats <- if (!is.null(inj)) inj[(b0 + 1L):(b0 + cnt)] else
      .rc_draw_batch_cpp(N, P, prob.sp, ab, group, as.integer(Si), as.numeric(Ni), dirichlet, legacy, b0, cnt, seed, nt)
    t_mats <- vector("list", cnt)
    for (q in seq_len(cnt)) {
      m <- raw_mats[[q]]
      dimnames(m) <- list(rn, cn)
      tm <- as_num_mat(transform.method(m))
      if (nrow(tm) != N) stop("custom transform.method changed the number of samples.")
      t_mats[[q]] <- tm
    }
    nbins_t <- remap_bins(nbins_all, cn, colnames(t_mats[[1]]), ncol(t_mats[[1]]))
    .rc_taxo_custom_add_cpp(xp, t_mats, nbins_t, vm, isTRUE(na.zero), b0, nt)
    b0 <- b0 + cnt
  }
  lapply(.rc_taxo_custom_pack_cpp(xp), fin)
}
.rc_fast_ok <- function(com, unit.sum, prob.ab, na.zero, taxo.metric, transform.method, dirichlet, logbase = 2) {
  .rc_com_ok(com, unit.sum, na.zero, taxo.metric, transform.method, logbase) && length(prob.ab) >= ncol(com) && .good(prob.ab) &&
    .rc_prob_ok(prob.ab[seq_len(ncol(com))][colSums(com > 0) > 0], dirichlet) && .rc_count_ok(com, dirichlet)
}
.rc_com_ok <- function(com, unit.sum, na.zero, taxo.metric, transform.method, logbase = 2) {
  std_bray <- identical(taxo.metric, "bray") && is.null(transform.method)
  taxo_ok <- std_bray || (.cpp_taxo() && !is.na(.resolve_vegdist(taxo.metric)) && !is.na(.resolve_decostand(transform.method, logbase)))
  taxo_ok && isTRUE(na.zero) && is.matrix(com) && ncol(com) > 1 && nrow(com) > 1 &&
    .good(com) && .good_unit(unit.sum, nrow(com)) && !anyDuplicated(colnames(com)) && .std_unit(unit.sum) &&
    .good_ratio(com, unit.sum, if (.legacy()) 1e40 else 1e300)
}
# the sum of the weights is finite, also if it is taken in double precision
.sum_ok <- function(p) is.finite(sum(p) * (1 + 1e-9))
# p: abundance weights of the species which can be drawn
.rc_prob_ok <- function(p, dirichlet) {
  if (.legacy() && !.sum_ok(p)) return(FALSE)      # v1.9.1 divides all weights by an infinite sum
  some <- any(p <= 0)      # v1.9.1 may stop: too few positive probabilities
  # v1.9.1 stops if a weight divided by the sum of the weights is 0
  if (dirichlet && !some && .legacy()) return(!length(p) || (is.finite(sum(p)) && min(p) / sum(p) > 1e-300))
  !some || !.legacy()
}
.rc_count_ok <- function(com, dirichlet) dirichlet || (all(rowSums(com) - rowSums(com > 0) >= 0) && max(rowSums(com)) < .Machine$integer.max)

# relative abundance of species in the metacommunity, as in v1.9.1
.prob_ab <- function(com, comm, unit.sum, meta.ab) {
  if (is.null(meta.ab)) {
    if (is.null(unit.sum)) { com.ra <- com / rowSums(com); com.ra[which(rowSums(com) == 0), ] <- 0
    } else { com.ra <- com / unit.sum; com.ra[which(unit.sum == 0), ] <- 0 }
    return(colMeans(com.ra))
  }
  if (is.null(names(meta.ab))) {
    if (length(meta.ab) != ncol(comm)) stop("meta.ab setting is wrong.")
    return(meta.ab)
  }
  p <- rep(0, ncol(comm))
  meta.ab <- meta.ab[which(names(meta.ab) %in% colnames(comm))]
  p[match(names(meta.ab), colnames(comm))] <- meta.ab
  p
}

# the same, or NULL if meta.ab has to be handled by v1.9.1
.std_prob <- function(com, comm, unit.sum, meta.ab) {
  if (!.std_unit(unit.sum)) return(NULL)
  if (.legacy() && !is.null(meta.ab) && !(.good(meta.ab) && .plain(meta.ab) && (if (is.null(names(meta.ab))) length(meta.ab) == ncol(comm) else .std_names(names(meta.ab))))) return(NULL)
  .prob_ab(com, comm, unit.sum, meta.ab)
}

## phylogenetic null models: correction of special cases --------------------------------------------
# r: result of the C++ core for one bin; index: matrix of the significance index
# cm: with metacommunities, a list of group, spool, freq, ab (as in the *.cm functions) and big (the big.matrix instead of dis)
# Returns index, and with detail.null the matrices special.ses / special.rc / special.conf.
.fix_special <- function(metric, comm, dis, r, index, nworker, weighted, rand, sig.index, unit.sum, detail.null,
                         special.method, ses.cut, rc.cut, conf.cut, dirichlet, within, memo, cm = NULL) {
  legacy <- .legacy(); N <- nrow(comm); nm <- rownames(comm)
  sp0 <- NULL
  if (detail.null) { z <- index; z[] <- 0; sp0 <- list(special.ses = z, special.rc = z, special.conf = z) }
  done <- function() list(index = index, special = sp0)
  if (!any(r$zero)) return(done())
  sd0 <- .sym_cpp(as.numeric(r$zero), N, 0, NULL) > 0
  rs <- rowSums(comm)
  ck <- which(rowSums(sd0) > 0 & rs != 0)
  sg <- list(ses = character(0), rc = character(0), conf = character(0)); samp.sg <- character(0)
  own <- if (sig.index == "RC") "rc" else if (sig.index == "Confidence") "conf" else "ses"
  if (length(ck) > 0) {
    comm.ck <- comm[ck, , drop = FALSE]
    cut <- list(ses = ses.cut, rc = rc.cut, conf = conf.cut)
    what <- if (detail.null) "all" else c(ses = "SES", rc = "RC", conf = "Confidence")[[own]]
    over <- function(x, k) rownames(x)[which(abs(x[, 1]) > cut[[k]])]
    for (f in c(if (special.method %in% c("MNTD", "NTI", "both")) "NTI", if (special.method %in% c("MPD", "NRI", "both")) "NRI")) {
      z <- if (!is.null(cm)) .cm_special(f, comm.ck, dis, cm, ck, nworker, memo, weighted, rand, what)
           else if (f == "NTI") NTI.p(comm = comm.ck, dis = dis, nworker = nworker, memo.size.GB = memo, weighted = weighted,
                                 rand = rand, output.MNTD = FALSE, sig.index = what)
           else NRI.p(comm = comm.ck, dis = dis, nworker = nworker, memo.size.GB = memo, weighted = weighted,
                      rand = rand, output.MPD = FALSE, sig.index = what)
      if (detail.null) {
        sg$ses <- c(sg$ses, over(z$SES, "ses")); sg$rc <- c(sg$rc, over(z$RC, "rc"))
        sg$conf <- c(if (legacy) sg$rc else sg$conf, over(z$Confidence, "conf"))
      } else sg[[own]] <- c(sg[[own]], over(z, own))
    }
    samp.sg <- sg[[own]]
    if (legacy && detail.null && sig.index == "bNTI") samp.sg <- character(0)
  }
  one <- which(rowSums(comm > 0) == 1)
  any.sg <- detail.null && length(unlist(sg)) > 0
  # bNTIn.p of v1.9.1 does not look at the other two indices here
  if (length(one) == 0 && length(samp.sg) == 0 && !(any.sg && !(legacy && metric == "bMNTD" && within))) return(done())
  # pairs of single-species samples holding the same species
  same <- matrix(FALSE, N, N)
  if (length(one) > 1) {
    s1 <- max.col(comm[one, , drop = FALSE] > 0, ties.method = "first")
    same[one, one] <- outer(s1, s1, "=="); diag(same) <- FALSE
  }
  pick <- function(s) { hit <- nm %in% s; sd0 & (matrix(hit, N, N) | matrix(hit, N, N, byrow = TRUE)) }
  sel <- pick(samp.sg)
  need <- same | sel
  if (detail.null) { ps <- lapply(sg, pick); need <- need | ps$ses | ps$rc | ps$conf }
  # v1.9.1 always runs RC.pc for the whole community here, which stops with an error in some cases
  all <- legacy && .rc_may_stop(comm, unit.sum, weighted, dirichlet, cm)
  if (legacy && !all) {      # the warnings of that RC.pc
    if (max(rs) <= 1 && !dirichlet)
      warning("The values in comm are less than 1, thus considered as proportional data, Dirichlet distribution is used to assign abundance in null model.")
    .memory_limit(memo); .empty_warning(comm, unit.sum)
  }
  if (!any(need) && !all) return(done())
  inv <- if (all) seq_len(N) else which(rowSums(need) > 0)
  neg <- matrix(NA, N, N)
  neg[inv, inv] <- .salted(.rc_sign(comm, rand, nworker, weighted, unit.sum, dirichlet, inv, all, memo, cm))
  sgn <- function(id) 1 - 2 * neg[id]
  if (sig.index %in% c("RC", "Confidence")) { index[same] <- sgn(same) * 1.1; index[sel] <- sgn(sel) * 1.1
  } else if (sig.index %in% c("SES", "bNTI") || !legacy) { index[same] <- sgn(same) * 99; index[sel] <- sgn(sel) * 99 }
  if (detail.null) {
    for (k in 1:3) {
      f <- if (k == 1) 99 else 1.1
      sp0[[k]][same] <- sgn(same) * f
      if (any.sg) sp0[[k]][ps[[k]]] <- sgn(ps[[k]]) * f
    }
  }
  done()
}
# FALSE only if RC.pc of v1.9.1 is known to run with this community
.rc_may_stop <- function(comm, unit.sum, weighted, dirichlet, cm = NULL) {
  if (max(rowSums(comm)) <= 1) dirichlet <- TRUE
  if (!is.null(cm)) return(is.null(.cm_try(.cm_rc(comm, cm$group, cm$freq, cm$ab, unit.sum, weighted, TRUE, "bray", NULL, dirichlet))))
  com <- comm[, colSums(comm) > 0, drop = FALSE]
  if (!weighted) com[com > 0] <- 1
  if (length(unit.sum) == 1) unit.sum <- rep(unit.sum, nrow(comm))      # as RC.pc does
  p <- .prob_ab(com, comm, unit.sum, NULL)
  ncol(com) < 2 || any(is.na(p) | p <= 0) || !.rc_fast_ok(com, unit.sum, p, TRUE, "bray", NULL, dirichlet)
}
# TRUE where the RC index (Bray-Curtis) of RC.pc is <= 0, for the given samples only; full: with RC.pc itself
.rc_sign <- function(comm, rand, nworker, weighted, unit.sum, dirichlet, samples, full = FALSE, memo = 50, cm = NULL) {
  given <- dirichlet      # RC.pc warns when it sets dirichlet itself
  if (max(rowSums(comm)) <= 1 && !dirichlet) dirichlet <- TRUE
  sgn <- function(r) .sym_cpp(as.numeric(.sig_vec(r, "RC", tax = TRUE) <= 0), length(samples), 1, NULL) > 0
  if (!is.null(cm)) {
    m <- if (!full) .cm_try(.cm_rc(comm, cm$group, cm$freq, cm$ab, unit.sum, weighted, TRUE, "bray", NULL, dirichlet))
    if (is.null(m)) return((RC.cm(comm = comm, rand = rand, na.zero = TRUE, nworker = nworker, meta.group = cm$group, meta.frequency = cm$freq, meta.ab = cm$ab,
                                  memory.G = memo, weighted = weighted, unit.sum = unit.sum, sig.index = "RC", silent = TRUE, dirichlet = given)$index <= 0)[samples, samples])
    return(sgn(.rc_core(m$com, list(seq_len(ncol(m$com))), rand, nworker, unit.sum, NULL, "RC", FALSE, dirichlet, TRUE, samples, m)[[1]]))
  }
  com <- comm[, colSums(comm) > 0, drop = FALSE]
  if (!weighted) com[com > 0] <- 1
  p <- .prob_ab(com, comm, unit.sum, NULL)
  if (full || !.rc_fast_ok(com, unit.sum, p, TRUE, "bray", NULL, dirichlet))
    return((RC.pc(comm = comm, rand = rand, na.zero = TRUE, nworker = nworker, memory.G = memo, weighted = weighted, unit.sum = unit.sum,
                  silent = TRUE, dirichlet = given)$index <= 0)[samples, samples])
  sgn(.rc_core(com, list(seq_len(ncol(com))), rand, nworker, unit.sum, p, "RC", FALSE, dirichlet, TRUE, samples)[[1]])
}

## distances in a big.matrix, trees --------------------------------------------------------------------
# id: rows of the species of cm in the big.matrix. FALSE: the C++ core cannot read it, or it has
# missing values, or is not symmetric
.big_ok <- function(pd, cm, id, nthread) {
  length(id) == ncol(cm) && !anyNA(id) && max(id) <= nrow(pd) &&
    .big_ok_cpp(pd@address, id, mean(rowSums(cm > 0)), nthread)
}
# paths to the root; node numbers and lengths keep the types they have in the tree
.need_length <- function(tree) if (is.null(tree$edge.length)) stop("the tree has no branch length (edge.length).", call. = FALSE)
.tree_path <- function(tree, range, cum) {
  .need_length(tree)
  e <- tree$edge; l <- tree$edge.length
  p <- .tree_path_cpp(e, l, as.integer(range), cum)
  if (is.integer(e) && !is.integer(l)) return(p)
  lapply(p, function(x) {
    if (!is.integer(e)) x[[1]] <- as.double(x[[1]])
    if (is.integer(l)) x[-1] <- lapply(x[-1], as.integer)
    x
  })
}
# move a finished file to its final name; copies it if that is impossible. FALSE if both failed
# the text of a warning without the random name of a temporary file
.no_part <- function(x) gsub("ts[0-9a-f]+[.]part", "", x)
.rename <- function(from, to) {
  if (dir.exists(to)) return(FALSE)
  if (suppressWarnings(file.rename(from, to))) return(TRUE)
  if (!suppressWarnings(file.copy(from, to, overwrite = TRUE))) return(FALSE)
  file.remove(from); TRUE
}
# Result of taxa.binphy.big() if no bin is smaller than the limit: v1.9.1 leaves the united bins empty, on
# which icamp.big stops with an error. With iCAMP.legacy = FALSE the strict bins are taken as the final ones.
.no_small_bin <- function(x) {
  if (!all(is.na(x$sp.bin[, 3]))) return(x)
  lev <- x$state.strict[, 1]
  x$sp.bin[, 2] <- x$sp.bin[, 1]; x$sp.bin[, 3] <- as.numeric(match(x$sp.bin[, 1], lev))
  x$bin.united.sp <- unname(x$bin.strict.sp)
  x$state.united <- x$state.strict; x$state.united[, 1] <- as.character(lev)
  names(x$state.united) <- sub("strict[.]taxa", "united.tax", sub("bin.strict.id", "bin.united.id.old", names(x$state.united), fixed = TRUE))
  x
}
