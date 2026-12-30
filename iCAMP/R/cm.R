# Shared internals of the functions with metacommunities (*.cm).
# In v1.9.1 each of them checks and sorts the settings of the metacommunities (meta.group, meta.spool, meta.frequency,
# meta.ab) in the same way. The functions here do the same and return NULL whenever v1.9.1 would stop, give a warning,
# or meet a setting the C++ core does not cover; the caller then runs the code of v1.9.1 on the original arguments.

# value of expr, or NULL if there was an error or a warning; its messages are shown only if it is not NULL
.cm_try <- function(expr, show = FALSE) {
  msg <- list()
  out <- tryCatch(withCallingHandlers(expr, message = function(m) { msg[[length(msg) + 1]] <<- m; invokeRestart("muffleMessage") }),
                  error = function(e) if (.no_resource(e)) stop(e), warning = function(w) NULL)
  if (show && !is.null(out)) for (m in msg) message(m)
  out
}

## the metacommunities ---------------------------------------------------------------------------------
.std_group <- function(g) {
  if (!(identical(class(g), "data.frame") || (is.matrix(g) && !is.object(g))) || !nrow(g) || !ncol(g) || !.std_names(rownames(g))) return(FALSE)
  v <- g[, 1]
  is.null(dim(v)) && !anyNA(v) && ((is.character(v) && .plain(v) && all(nzchar(v))) || ((identical(class(v), "factor") || (!.legacy() && is.factor(v))) && all(nzchar(levels(v)))) ||
                                     (is.numeric(v) && .plain(v) && all(is.finite(v)) && all(v == trunc(v) & abs(v) < 1e15)))
}
# samples: comm (matrix), group (0-based metacommunity of each sample), lev (metacommunities), grp (as given to other
# functions), gcol (species present in each metacommunity: columns of comm)
.cm_split <- function(comm, meta.group) {
  if (is.null(meta.group)) {
    grp <- data.frame(metagrp = rep("Meta", nrow(comm)), stringsAsFactors = FALSE)
    rownames(grp) <- rownames(comm)
  } else {
    if (!.std_group(meta.group)) return(NULL)
    z <- match.name(rn.list = list(comm = comm, meta.group = meta.group))
    comm <- z$comm; grp <- z$meta.group
  }
  names1 <- .plain_names(comm)
  cm <- .as_comm(comm); lev <- unique(grp[, 1])
  if (!is.matrix(cm) || !nrow(cm) || !ncol(cm) || !.good(cm) || !.std_names(rownames(cm)) || !.std_names(colnames(cm)) || !identical(rownames(cm), rownames(grp))) return(NULL)
  group <- match(grp[, 1], lev) - 1L
  list(comm = cm, plain = names1, grp = grp, lev = as.character(lev), group = group, gcol = .cm_present(cm, group, length(lev)))
}
.cm_present <- function(cm, group, G) lapply(seq_len(G), function(g) unname(which(colSums(cm[group == g - 1L, , drop = FALSE]) > 0)))
# species pools given by the user, in the order of m$lev
.cm_spool <- function(m, spool, sp) {
  if (!is.list(spool)) { if (length(m$lev) > 1) return(NULL); spool <- list(Meta = spool) }
  if (!identical(class(spool), "list") || !.plain(spool) || is.null(names(spool)) || anyNA(names(spool)) ||
      !all(vapply(spool, function(x) is.character(x) && .plain(x) && !anyNA(x) && all(nzchar(x)) && !anyDuplicated(x), TRUE))) return(NULL)
  if (!all(unlist(spool) %in% sp) || !all(m$lev %in% names(spool))) return(NULL)
  spool <- spool[match(m$lev, names(spool))]
  if (any(lengths(spool) < lengths(m$gcol))) return(NULL)
  lapply(spool, unname)
}
# table of the metacommunities (rows) and species; default: rows made by fun from the samples of each
.cm_table <- function(m, x, has) {
  if (!.std_table(x)) return(NULL)
  x <- .as_comm(x)
  if (!is.matrix(x) || !is.numeric(x) || !all(has %in% colnames(x)) || !all(m$lev %in% rownames(x))) return(NULL)
  x[match(m$lev, rownames(x)), , drop = FALSE]
}
.cm_default <- function(m, value, cols = m$gcol) {
  x <- matrix(0, length(m$lev), ncol(m$comm), dimnames = list(m$lev, colnames(m$comm)))
  for (g in seq_along(m$lev)) x[g, cols[[g]]] <- value(m$comm[m$group == g - 1L, cols[[g]], drop = FALSE])
  x
}
.cm_freq <- function(m) .cm_default(m, function(x) colSums(x > 0))
# meta.spool, meta.frequency and meta.ab. sp: species of the distance matrix; special: with the tables needed for the
# correction of special cases
.cm_pools <- function(m, meta.spool, meta.frequency, meta.ab, sp, special) {
  if (is.null(m) || (.legacy() && !any(lengths(m$gcol)))) return(NULL)      # v1.9.1 stops if there is no species at all
  spool <- NULL
  if (!is.null(meta.spool)) { spool <- .cm_spool(m, meta.spool, sp); if (is.null(spool)) return(NULL) }
  if (special) {
    freq <- if (is.null(meta.frequency)) .cm_freq(m) else .cm_table(m, meta.frequency, colnames(m$comm))
    if (is.null(freq) || !.good(freq) || !all(colnames(freq) %in% sp)) return(NULL)
    from <- lapply(seq_len(nrow(freq)), function(i) colnames(freq)[which(freq[i, ] > 0)])
    if (is.null(spool)) { spool <- from; names(spool) <- m$lev
    } else if (!all(unlist(Map(`%in%`, from, spool)))) return(NULL)
    if (is.null(meta.ab)) {
      ab <- .cm_default(m, function(x) { rs <- rowSums(x); if (!.legacy()) rs[rs == 0] <- 1; colMeans(x / rs) })
      if (!.legacy()) { ab <- ab[, match(colnames(freq), colnames(ab)), drop = FALSE]; ab[is.na(ab)] <- 0; colnames(ab) <- colnames(freq) }
    } else {
      ab <- .cm_table(m, meta.ab, c(colnames(m$comm), colnames(freq)))
      if (is.null(ab) || !all(colnames(ab) %in% sp)) return(NULL)
      ab <- ab[, match(colnames(freq), colnames(ab)), drop = FALSE]
    }
    m$freq <- freq; m$ab <- ab; m$as <- if (is.data.frame(meta.ab)) as.data.frame else identity
  }
  if (is.null(spool)) { spool <- lapply(m$gcol, function(j) colnames(m$comm)[j]); names(spool) <- m$lev }
  if (any(lengths(spool) < lengths(m$gcol))) return(NULL)
  # a bin without any species in the metacommunities: all its values are 0, whatever the pool is
  if (!.legacy() && !any(lengths(spool))) spool <- lapply(spool, function(s) colnames(m$comm))
  m$spool <- spool; m$spall <- unique(unlist(spool, use.names = FALSE))
  if (length(m$spall)) m
}

## randomization: species drawn from the pool of each metacommunity --------------------------------------
# main: v1.9.1 draws in the main process here (nworker = 1), so the same random number stream is used
.cm_draw <- function(m, rand, main = FALSE) {
  k <- lengths(m$gcol)
  hook <- getOption("iCAMP.debug.pool")                # tests only: species drawn by the worker processes of v1.9.1
  if (is.function(hook) && !main) return(hook(m$spool, k, rand))
  .pool_draw_cpp(lengths(m$spool), k, as.integer(rand), if (main) numeric(0) else .seed_pair())
}
# TRUE for the species of m$spall (rows) which are in the random communities (columns)
.cm_drawn <- function(m, draw, rand) {
  x <- matrix(FALSE, length(m$spall), rand)
  for (g in seq_along(draw)) if (nrow(draw[[g]]) > 0)
    x[cbind(match(m$spool[[g]], m$spall)[draw[[g]]], rep(seq_len(rand), each = nrow(draw[[g]])))] <- TRUE
  x
}
.cm_all_drawn <- function(m) all(lengths(m$spool) == lengths(m$gcol))
.cm_null <- function(m, draw, dist, obin, oid, nbin, nid, unit.sum, mntd, weighted, exclude, single, rand, moments, keep, nworker) {
  cm <- m$comm; storage.mode(cm) <- "double"
  .pool_null_cpp(cm, m$group, m$gcol, lapply(m$spool, match, m$spall), draw, length(m$spall), obin, oid, nbin, nid, dist,
                 if (is.null(unit.sum)) numeric(0) else rep_len(as.numeric(unit.sum), nrow(cm)), mntd, weighted, exclude, single,
                 as.integer(rand), moments, keep, .nthread(nworker))
}
# the distance matrix: names and numbers as the C++ core needs them; NULL if not
.cm_dis <- function(dis) {
  dis <- .as_comm(dis)
  if (!is.matrix(dis) || nrow(dis) != ncol(dis) || !.std_names(rownames(dis)) || !identical(rownames(dis), colnames(dis)) || !.good_dis(dis)) return(NULL)
  storage.mode(dis) <- "double"
  dis
}
# the big.matrix, if the C++ core can read the distances of species sp. big: list of pd.desc, pd.spname, pd.wd
.cm_big <- function(big, m, sp, nworker) {
  pd <- .attach_pd(big$pd.wd, big$pd.desc); id <- match(sp, big$pd.spname)
  if (is.null(pd) || anyNA(id) || max(id) > nrow(pd) || !.big_ok_cpp(pd@address, id, mean(rowSums(m$comm > 0)), .nthread(nworker))) return(NULL)
  pd
}
# comparison of names in bmpd() and mpdn(): a warning if their numbers do not fit
.length_warning <- function(a, b) if (.legacy() && a > 0 && b > 0 && max(a, b) %% min(a, b) != 0) seq_len(a) != seq_len(b)

# unit.sum of samples without any species: 0/x instead of 0/0, which v1.9.1 sets to 0
.unit_empty <- function(unit.sum, comm) {
  if (!.std_unit(unit.sum) || anyNA(unit.sum)) return(unit.sum)
  empty <- rowSums(comm) == 0
  if (length(unit.sum) == 1 && !anyNA(empty) && all(empty)) empty <- TRUE
  if (length(unit.sum) == length(empty)) unit.sum[which(unit.sum == 0 & empty)] <- if (any(unit.sum > 0)) max(unit.sum) else 1
  unit.sum
}

## bNRI.cm, bNTI.cm, bNRI.big.cm ------------------------------------------------------------------------
# dis or big: distances. NULL if the C++ core does not cover the setting
.within_cm <- function(metric, comm, dis, big, meta.group, meta.spool, meta.frequency, meta.ab, nworker, main, memo, weighted, rand, output.obs,
                       sig.index, unit.sum, correct.special, detail.null, special.method, ses.cut, rc.cut, conf.cut, dirichlet, exclude = FALSE) {
  mntd <- metric == "bMNTD"; legacy <- .legacy()
  if (!legacy) unit.sum <- .unit_empty(unit.sum, comm)
  if (is.null(big)) { user.dis <- dis; dis <- .cm_dis(dis); if (is.null(dis)) return(NULL) }
  sp <- if (is.null(big)) rownames(dis) else big$pd.spname
  # v1.9.1 stops here: sig.nti not found
  if (!.std_unit(unit.sum) || (legacy && correct.special && mntd && sig.index == "bNTI")) return(NULL)
  m <- .cm_try({
    if (!mntd && !all(colnames(comm) %in% sp)) comm <- comm[, match(intersect(colnames(comm), sp), colnames(comm))]
    .cm_pools(.cm_split(comm, meta.group), meta.spool, meta.frequency, meta.ab, sp, correct.special)
  }, show = TRUE)
  if (is.null(m)) return(NULL)
  comm <- m$comm; N <- nrow(comm); nm <- rownames(comm)
  if (N < 2 || (ncol(comm) < 2 && (legacy || any(comm > 0))) || !all(colnames(comm) %in% sp) || !.good_unit(unit.sum, N) || !.good_ratio(comm, unit.sum)) return(NULL)
  ns <- rowSums(comm > 0)
  if (mntd && !weighted && sum(ns == 0) > 1 && (legacy || any(ns > 0))) return(NULL)
  if (exclude && any(ns == 1) && !.cpp_edge()) return(NULL)
  if (!.good(.phylo_weights(comm, metric, weighted, unit.sum))) return(NULL)
  if (!is.null(big)) {
    pd <- .cm_big(big, m, union(colnames(comm), m$spall), nworker)
    # bmpd.big() of v1.9.1 takes a big.matrix as large as this in parts, which stops unless all its species are in comm
    if (is.null(pd) || (legacy && nrow(pd) > 45000 && !(ncol(comm) == ncol(pd) && length(m$spall) == ncol(pd) && .cm_all_drawn(m)))) return(NULL)
  }
  .memory_limit(memo)      # here, after all checks, in v1.9.1 (in bNRI.big.cm() before them, too)
  if (!mntd && is.null(big)) .length_warning(ncol(comm), nrow(dis))
  draw <- .cm_draw(m, rand, main)
  message("Now randomizing ", if (mntd) "betaMNTD" else "betaMPD", " under each metacommunity. Begin at ", date(), ".")
  r <- .cm_null(m, draw, if (is.null(big)) list(dis) else pd@address, list(seq_len(ncol(comm))), list(match(colnames(comm), sp)), list(seq_along(m$spall)),
                list(match(m$spall, sp)), unit.sum, mntd, weighted, exclude, FALSE, rand, .is_ses(sig.index), detail.null, nworker)[[1]]
  .phylo_out(metric, r, nm, sig.index, output.obs, detail.null, if (correct.special) function(r, result) {
    message("Now fixing special cases. Begin at ", date(), ".")
    .fix_special(metric, comm, if (is.null(big)) user.dis, r, result, nworker, weighted, rand, sig.index, unit.sum, detail.null, special.method,
                 ses.cut, rc.cut, conf.cut, dirichlet, TRUE, memo, list(group = m$grp, spool = m$spool, freq = m$freq, ab = m$as(m$ab), big = big))
  })
}
# NTI.cm, NRI.cm and their versions for a big.matrix, for samples ck in .fix_special()
.cm_special <- function(f, comm, dis, cm, ck, nworker, memo, weighted, rand, what) {
  g <- cm$group[ck, , drop = FALSE]; s <- cm$spool[match(unique(g[, 1]), names(cm$spool))]; b <- cm$big
  if (is.null(b)) {
    if (f == "NTI") NTI.cm(comm = comm, dis = dis, nworker = nworker, meta.group = g, meta.spool = s, memo.size.GB = memo, weighted = weighted, rand = rand, output.MNTD = FALSE, sig.index = what)
    else NRI.cm(comm = comm, dis = dis, nworker = nworker, meta.group = g, meta.spool = s, memo.size.GB = memo, weighted = weighted, rand = rand, output.MPD = FALSE, sig.index = what)
  } else {
    if (f == "NTI") NTI.cm.big(comm = comm, pd.desc = b$pd.desc, pd.spname = b$pd.spname, pd.wd = b$pd.wd, nworker = nworker, meta.group = g, meta.spool = s, memo.size.GB = memo, weighted = weighted, rand = rand, output.MNTD = FALSE, sig.index = what)
    else NRI.cm.big(comm = comm, pd.desc = b$pd.desc, pd.spname = b$pd.spname, pd.wd = b$pd.wd, nworker = nworker, meta.group = g, meta.spool = s, memo.size.GB = memo, weighted = weighted, rand = rand, output.MPD = FALSE, sig.index = what)
  }
}

## bNRI.bin.cm, bNTI.bin.cm --------------------------------------------------------------------------------
.across_cm <- function(metric, comm, meta.group, meta.spool, meta.frequency, meta.ab, pd.desc, pd.spname, pd.wd, pdid.bin, sp.bin, spname.check,
                       nworker, memo, weighted, rand, output.obs, sig.index, unit.sum, correct.special, detail.null, special.method,
                       ses.cut, rc.cut, conf.cut, dirichlet, exclude = FALSE) {
  mntd <- metric == "bMNTD"; legacy <- .legacy()
  if (!legacy) unit.sum <- .unit_empty(unit.sum, comm)
  # not weighted: v1.9.1 divides 0 by 0 if two samples have no species of a bin; without legacy their distance is 0, as if weighted
  if ((legacy && ((exclude && !.cpp_edge()) || (mntd && !weighted))) || !.std_unit(unit.sum) || (!is.null(unit.sum) && (anyNA(unit.sum) || any(unit.sum == 0))) || !.std_bins(sp.bin)) return(NULL)
  bin.lev <- levels(as.factor(sp.bin[, 1])); nb <- length(bin.lev)
  # Settings with which v1.9.1 stops: bin ids other than 1..n, a single bin (bMPD), sig.index "bNTI". It takes the bins of the
  # observed communities by number, those of the random ones by the sorted ids: different if these are sorted as text (10 bins or more)
  if (nb < 1 || (legacy && (!identical(bin.lev, as.character(seq_len(nb))) || (nb == 1 && !mntd) || (mntd && sig.index == "bNTI")))) return(NULL)
  if (setequal(bin.lev, seq_len(nb))) bin.lev <- as.character(seq_len(nb))
  N0 <- nrow(comm)
  m <- .cm_try({
    if (spname.check) comm <- match.name(name.check = pd.spname, cn.list = list(comm = comm))$comm
    .cm_pools(.cm_split(comm, meta.group), meta.spool, meta.frequency, meta.ab, pd.spname, correct.special)
  }, show = TRUE)
  if (is.null(m)) return(NULL)
  comm <- m$comm; N <- nrow(comm); nm <- rownames(comm)
  if (N < 2 || (ncol(comm) < 2 && (legacy || any(comm > 0))) || !.good_unit(unit.sum, N) || !.good_ratio(comm, unit.sum)) return(NULL)
  # v1.9.1 stops: names of samples taken too early (bMPD), details of the correction with two samples
  if (legacy && ((!mntd && N != N0) || (N == 2 && correct.special && detail.null))) return(NULL)
  sps <- unname(split(rownames(sp.bin), factor(sp.bin[, 1], levels = bin.lev)))
  cols <- lapply(sps, match, colnames(comm))
  nbin <- lapply(sps, function(s) which(m$spall %in% s))
  pd <- .attach_pd(pd.wd, pd.desc)
  if (is.null(pd) || nrow(pd) != ncol(pd)) return(NULL)
  if (legacy) {
    if (anyNA(unlist(cols)) || any(lengths(cols) < 2) || !identical(class(pdid.bin), "list") || !identical(lengths(cols), unname(lengths(pdid.bin))) ||
        !identical(lengths(nbin), lengths(cols)) ||      # v1.9.1 stops if a species of a bin is not in the random communities
        !all(vapply(pdid.bin, function(i) is.numeric(i) && .plain(i) && !anyNA(i) && all(i >= 1 & i <= nrow(pd) & i == trunc(i)) && !anyDuplicated(i), TRUE))) return(NULL)
    ids <- lapply(pdid.bin, unname); oid <- lapply(lengths(cols), seq_len)
    # known defect of v1.9.1: the species of the random communities are in the order of the pools, but their distances
    # are taken in the order of pdid.bin
    nid <- oid
  } else {
    ids <- lapply(sps, match, pd.spname)
    if (anyNA(unlist(ids)) || max(unlist(ids)) > nrow(pd)) return(NULL)
    cols <- lapply(cols, function(j) j[!is.na(j)])
    oid <- lapply(seq_len(nb), function(u) match(colnames(comm)[cols[[u]]], sps[[u]]))
    nid <- lapply(seq_len(nb), function(u) match(m$spall[nbin[[u]]], sps[[u]]))
  }
  ds <- lapply(ids, function(i) { d <- pd[i, i, drop = FALSE]; storage.mode(d) <- "double"; d })
  if (!all(vapply(ds, .good_dis, TRUE))) return(NULL)
  draw <- .cm_draw(m, rand)
  if (legacy && !.cm_all_drawn(m)) .cm_not_drawn(m, draw, rand, nworker, nbin, ds, metric, weighted, unit.sum)
  message("Now randomizing ", if (mntd) "betaMNTD" else "betaMPD", " across all bins under each metacommunity. Begin at ", date(), ".")
  r <- .cm_null(m, draw, ds, cols, oid, nbin, nid, unit.sum, mntd, weighted, exclude, FALSE, rand, .is_ses(sig.index), detail.null, nworker)
  .across_out(metric, r, nm, sig.index, output.obs, detail.null, if (correct.special) function(u, index) {
    d <- ds[[u]]; dimnames(d) <- list(sps[[u]], sps[[u]])
    of <- function(x) x[, which(colnames(x) %in% sps[[u]]), drop = FALSE]
    .fix_special(metric, comm[, cols[[u]], drop = FALSE], d, r[[u]], index, nworker, weighted, rand, sig.index, unit.sum, detail.null, special.method,
                 ses.cut, rc.cut, conf.cut, dirichlet, FALSE, memo,
                 list(group = m$grp, spool = lapply(m$spool, function(s) s[s %in% sps[[u]]]), freq = of(m$freq), ab = m$as(of(m$ab))))
  })
}

# v1.9.1 stops if a species of a bin is missing in one of the random communities: the same error, as the worker processes give it
.cm_not_drawn <- function(m, draw, rand, nworker, nbin, ds, metric, weighted, unit.sum) {
  there <- .cm_drawn(m, draw, rand)
  few <- vapply(nbin, function(j) colSums(there[j, , drop = FALSE]) < length(j), logical(rand)); dim(few) <- c(rand, length(nbin))
  if (!any(few)) return(invisible())
  stops <- function(i, u) {      # what v1.9.1 does with bin u of randomization i
    s <- m$spall[nbin[[u]]][there[nbin[[u]], i]]
    x <- matrix(0, nrow(m$comm), length(s), dimnames = list(rownames(m$comm), if (length(s)) s)); d <- unname(ds[[u]])
    tryCatch({ rownames(d) <- colnames(d) <- colnames(x); as.matrix(if (metric == "bMNTD") bmntd(x, d, weighted, unit.sum = unit.sum) else bmpd(x, d, weighted, unit.sum = unit.sum)); NULL },
             error = conditionMessage)
  }
  bad <- lapply(parallel::splitIndices(rand, .nthread(nworker)), function(i) i[rowSums(few[i, , drop = FALSE]) > 0])
  bad <- vapply(bad[lengths(bad) > 0], `[`, 1L, 1L)
  msg <- stops(bad[1], which(few[bad[1], ])[1])
  if (is.null(msg)) stop("Species of a bin are missing in a random community.")      # not expected
  stop(simpleError(if (length(bad) == 1) paste0("one node produced an error: ", msg) else paste0(length(bad), " nodes produced errors; first error: ", msg), quote(checkForRemoteErrors(val))))
}

## NRI.cm, NTI.cm, NRI.cm.big, NTI.cm.big --------------------------------------------------------------------
.single_cm <- function(mntd, comm, dis, big, meta.group, meta.spool, nworker, main, memo, weighted, check.name, rand, output, sig.index, silent, sp.limit = Inf) {
  legacy <- .legacy()
  if (is.null(big)) { dis <- .cm_dis(dis); if (is.null(dis)) return(NULL) }
  sp <- if (is.null(big)) rownames(dis) else big$pd.spname
  m <- .cm_try({
    if (check.name) comm <- if (is.null(big)) match.name(cn.list = list(comm = comm), both.list = list(dis = dis))$comm
                            else match.name(name.check = sp, cn.list = list(comm = comm))$comm
    .cm_pools(.cm_split(comm, meta.group), meta.spool, NULL, NULL, sp, FALSE)
  }, show = !silent)
  if (is.null(m)) return(NULL)
  comm <- m$comm; ns <- rowSums(comm > 0); P <- ncol(comm)
  if (P < 2 || !all(colnames(comm) %in% sp) || !.good_ratio(comm)) return(NULL)
  parts <- 0
  if (!is.null(big)) {
    pd <- .cm_big(big, m, union(colnames(comm), m$spall), nworker)
    if (is.null(pd)) return(NULL)
    if (legacy && mntd && any(ns < 2)) return(NULL)            # mntd.big() of v1.9.1 stops
    if (legacy && !mntd && nrow(pd) > sp.limit) {              # mpd.big() takes the big.matrix in parts, or stops
      size <- floor(sp.limit * sp.limit / P)
      if (!(P == ncol(pd) && length(m$spall) == P && .cm_all_drawn(m) && size >= 1)) return(NULL)
      parts <- ceiling(P / size)
    }
  }
  if (legacy && is.null(big)) {      # the warnings of v1.9.1, those of the observed values first
    if (mntd) { .memory_limit(50); if (!weighted) .min_warning(sum(ns < 2)) } else .length_warning(P, nrow(dis))
  }
  draw <- .cm_draw(m, rand, main)
  if (legacy) {      # from the randomizations too if they run in the main process
    runs <- if (main) rand + 1 else 1
    if (is.null(big)) {
      if (!mntd) {
        if (main && nrow(dis) > 1) for (k in (if (.cm_all_drawn(m)) rep(length(m$spall), rand) else colSums(.cm_drawn(m, draw, rand)))) .length_warning(k, nrow(dis))
      }
    } else if (mntd) for (i in seq_len(runs)) .memory_limit(memo)
    else for (i in seq_len(2 * parts * runs)) utils::memory.size()
  }
  if (!silent) message("Now randomizing ", if (mntd) "MNTD" else "MPD", " under each metacommunity. Begin at ", date(), ".")
  x <- .cm_null(m, draw, if (is.null(big)) list(dis) else pd@address, list(seq_len(P)), list(match(colnames(comm), sp)), list(seq_along(m$spall)),
                list(match(m$spall, sp)), NULL, mntd, weighted, FALSE, TRUE, rand, FALSE, FALSE, nworker)
  .single_out(mntd, x, if (mntd) rownames(comm) else m$plain, sig.index, output, rand)
}

## RC.cm, RC.bin.cm ----------------------------------------------------------------------------------------------
# com, group, freq and ab (one row per metacommunity, a column for each species of the random communities; ab0: as v1.9.1
# has it) and bins (list(all species)) for .rc_core(); NULL if the C++ core does not cover the setting
# k species drawn by sample() with weights p: can rounding errors matter? They add up to about n * 1.2e-16 of the total weight, against the
# weight of the species which are left (at least that of the rarest ones), at each of the k draws. Limit: 1e-6 for all draws
.sample_rounds <- function(p, k) {
  if (k < 1) return(FALSE)
  w <- p / sum(p); n <- length(w)
  min(w) < 1e-10 || n * 1.2e-16 * sum(1 / cumsum(sort(w))[(n - k + 1):n]) > 1e-6
}
.cm_rc <- function(comm, meta.group, meta.frequency, meta.ab, unit.sum, weighted, na.zero, taxo.metric, transform.method, dirichlet, logbase = 2) {
  if (!.std_unit(unit.sum) || (length(unit.sum) == 1 && isTRUE(as.vector(unit.sum == 0)))) return(NULL)
  if (!weighted) comm[comm > 0] <- 1
  m <- .cm_split(comm, meta.group)
  if (is.null(m) || !.rc_com_ok(m$comm, unit.sum, na.zero, taxo.metric, transform.method, logbase)) return(NULL)
  com <- m$comm; ns <- rowSums(com > 0); legacy <- .legacy()
  freq <- if (is.null(meta.frequency)) .cm_freq(m) else .cm_table(m, meta.frequency, colnames(com))
  if (is.null(freq) || !.good(freq)) return(NULL)
  if (is.null(meta.ab)) {
    if (is.null(unit.sum)) { ra <- com / rowSums(com); ra[which(rowSums(com) == 0), ] <- 0
    } else { ra <- com / unit.sum; ra[which(unit.sum == 0), ] <- 0 }
    r <- m; r$comm <- ra
    # v1.9.1 leaves out species whose relative abundance is 0 (unit.sum of 0): it stops, or puts the others in their place
    if (legacy && !identical(.cm_present(ra, m$group, length(m$lev)), m$gcol)) return(NULL)
    ab0 <- .cm_default(r, colMeans)
    # known defect of v1.9.1: the columns are those of comm, but they are used as if they were those of meta.frequency
    ab <- if (legacy) cbind(ab0, matrix(NA_real_, nrow(ab0), ncol(freq) - ncol(ab0))) else ab0[, match(colnames(freq), colnames(ab0)), drop = FALSE]
    if (!legacy) ab[is.na(ab)] <- 0
  } else {
    ab0 <- .cm_table(m, meta.ab, c(colnames(com), colnames(freq)))
    if (is.null(ab0) || (legacy && dirichlet && is.data.frame(meta.ab))) return(NULL)
    ab0 <- ab <- ab0[, match(colnames(freq), colnames(ab0)), drop = FALSE]
  }
  for (g in seq_along(m$lev)) {
    can <- freq[g, ] > 0; s <- m$group == g - 1L
    if (sum(can) < max(ns[s]) || (any(can) && !.good(ab[g, can])) || !.rc_prob_ok(ab[g, can], dirichlet)) return(NULL)
    # sample() subtracts the weights of the species taken from 1: not the exact distribution if the others are very rare
    if (legacy && any(can) && (!.sum_ok(freq[g, ]) || .sample_rounds(freq[g, can], max(ns[s])))) return(NULL)
  }
  if (!.rc_count_ok(com, dirichlet)) return(NULL)
  ab[freq <= 0] <- 0
  list(com = com, group = m$group, freq = freq, ab = ab, ab0 = ab0, bins = list(seq_len(ncol(freq))))
}
