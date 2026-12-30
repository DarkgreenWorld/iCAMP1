bNTI.big<-function(comm, meta.group=NULL, pd.desc="pd.desc",
                   pd.spname,pd.wd, spname.check=TRUE,
                   nworker=4, memo.size.GB=50, weighted=TRUE,
                   exclude.consp=FALSE,rand=1000,output.dtail=FALSE,
                   RC=FALSE, trace=TRUE)
{
  if (missing(comm) || missing(pd.spname) || missing(pd.wd) || !.gate(.std_args(list(spname.check, weighted, exclude.consp, output.dtail, RC, trace), list(memo.size.GB), rand, nworker) && .std_table(comm) &&
        (!.legacy() || is.null(meta.group) || (identical(class(meta.group), "data.frame") && ncol(meta.group) > 0 && is.null(dim(meta.group[[1]])) && is.atomic(meta.group[[1]]) && (is.factor(meta.group[[1]]) || .plain(meta.group[[1]])))) && (!.legacy() || .std_ids(pd.spname)) && (!.legacy() || (.str1(pd.desc) && .str1(pd.wd)))))
    return(.v191(.v191_bNTI.big(comm = comm, meta.group = meta.group, pd.desc = pd.desc, pd.spname = pd.spname, pd.wd = pd.wd, spname.check = spname.check, nworker = nworker, memo.size.GB = memo.size.GB, weighted = weighted, exclude.consp = exclude.consp, rand = rand, output.dtail = output.dtail, RC = RC, trace = trace)))      # unusual arguments: as in v1.9.1
  .memory_limit(memo.size.GB)
  comm.old <- comm; group.old <- meta.group
  if (spname.check) {
    if (is.null(meta.group)) comm <- match.name(rn.list = list(comm = comm), silent = !trace)$comm else {
      sampc <- match.name(rn.list = list(comm = comm, meta.group = meta.group))
      comm <- sampc$comm; meta.group <- sampc$meta.group
    }
    comm <- match.name(name.check = pd.spname, cn.list = list(comm = comm))$comm
  }
  cm <- .as_comm(comm)
  id <- match(colnames(cm), pd.spname)
  grp <- if (is.null(meta.group)) rep(0L, nrow(cm)) else match(meta.group[match(rownames(cm), rownames(meta.group)), 1], unique(meta.group[, 1])) - 1L
  ok <- is.matrix(cm) && nrow(cm) > 1 && ncol(cm) > 1 && .good(cm) && .good_ratio(cm) && all(rowSums(cm) > 0) && !anyNA(id) && length(id) == ncol(cm) && !anyNA(grp) &&
    !(!is.null(meta.group) && anyNA(meta.group[, 1])) && !is.null(rownames(cm)) &&
    !anyDuplicated(rownames(cm)) && !(exclude.consp && any(rowSums(cm > 0) == 1) && !.cpp_edge()) &&
    !(.legacy() && output.dtail && nrow(cm) == 2)      # v1.9.1 stops on these
  if (ok) {
    pd <- .attach_pd(pd.wd, pd.desc)
    ok <- !is.null(pd) && .big_ok(pd, cm, id, .nthread(nworker))
  }
  if (!ok) {
    comm <- comm.old; meta.group <- group.old
    return(.again(.v191_bNTI.big(comm = comm, meta.group = meta.group, pd.desc = pd.desc, pd.spname = pd.spname, pd.wd = pd.wd, spname.check = spname.check, nworker = nworker, memo.size.GB = memo.size.GB, weighted = weighted, exclude.consp = exclude.consp, rand = rand, output.dtail = output.dtail, RC = RC, trace = trace)))
  }
  perms <- lapply(seq_len(max(grp) + 1), function(g) {
    nnz <- which(colSums(cm[grp == g - 1, , drop = FALSE]) > 0)
    out <- matrix(seq_len(ncol(cm)), rand, ncol(cm), byrow = TRUE)
    out[, nnz] <- nnz[.shuffle_set_cpp(length(nnz), rand)]
    out
  })
  if (trace) message("Now randomizing betaMNTD. Begin at ", date(), ".")
  storage.mode(cm) <- "double"
  r <- .mntd_big_cpp(cm, pd@address, id, perms, as.integer(grp), weighted, exclude.consp, numeric(0), as.integer(rand),
                     !RC || output.dtail, output.dtail, .nthread(nworker))
  nm <- rownames(cm)
  rc.res <- NA
  obs_m <- if (output.dtail || anyNA(r$obs)) .sym_cpp(r$obs, length(nm), 0, nm) else NULL
  if (RC) rc.res <- .index_matrix(r, "RC", nm)
  if (!RC || output.dtail) {
    bNTI <- .na0(.index_matrix(r, "SES", nm))
    if (!is.null(obs_m)) bNTI[is.na(obs_m)] <- NA
  }
  if (!output.dtail) return(if (RC) rc.res else bNTI)
  list(bNTI = bNTI, RC.bMNTD = rc.res, bMNTD = obs_m, bMNTD.rand = .rand_table(nm, r$rand))
}
