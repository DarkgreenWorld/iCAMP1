bNTI.big.cm<-function(comm, meta.group=NULL, meta.spool=NULL, pd.desc="pd.desc",
                      pd.spname,pd.wd, spname.check=TRUE,
                      nworker=4, memo.size.GB=50, weighted=TRUE,
                      exclude.consp=FALSE,rand=1000,output.dtail=FALSE,
                      RC=FALSE, trace=TRUE, unit.sum=NULL)
{
  if (missing(comm) || missing(pd.spname) || missing(pd.wd) || !.gate(.std_args(list(spname.check, weighted, exclude.consp, output.dtail, RC, trace), list(memo.size.GB), rand, nworker) && .std_table(comm) &&
        (!.legacy() || (.std_ids(pd.spname) && .str1(pd.desc) && .str1(pd.wd) && ({ meta.group; meta.spool; unit.sum; TRUE })))))
    return(.v191(.v191_bNTI.big.cm(comm = comm, meta.group = meta.group, meta.spool = meta.spool, pd.desc = pd.desc, pd.spname = pd.spname, pd.wd = pd.wd, spname.check = spname.check, nworker = nworker, memo.size.GB = memo.size.GB, weighted = weighted, exclude.consp = exclude.consp, rand = rand, output.dtail = output.dtail, RC = RC, trace = trace, unit.sum = unit.sum)))      # unusual arguments: as in v1.9.1
  .memory_limit(memo.size.GB)
  m <- .cm_try({
    x <- .cm_split(comm, meta.group)
    if (spname.check && !is.null(x)) {
      x$comm <- match.name(name.check = pd.spname, cn.list = list(comm = x$comm))$comm
      if (ncol(x$comm) > 0) x$gcol <- .cm_present(x$comm, x$group, length(x$lev)) else x <- NULL
    }
    if (.legacy() && !is.null(x) && is.null(meta.spool)) {      # known defect of v1.9.1: all samples together, whatever meta.group is
      x$group <- integer(nrow(x$comm)); x$lev <- "Meta"; x$gcol <- list(seq_len(ncol(x$comm)))
      .cm_pools(x, list(Meta = colnames(x$comm)), NULL, NULL, pd.spname, FALSE)
    } else .cm_pools(x, meta.spool, NULL, NULL, pd.spname, FALSE)
  }, show = trace)
  ok <- !is.null(m)
  if (ok) {
    cm <- m$comm; id <- match(colnames(cm), pd.spname)
    ok <- nrow(cm) > 1 && ncol(cm) > 1 && .std_unit(unit.sum) && .good_unit(unit.sum, nrow(cm)) && !(!is.null(unit.sum) && any(unit.sum == 0)) && .good_ratio(cm, unit.sum) && all(rowSums(cm) > 0) &&
      !anyNA(id) && !(exclude.consp && any(rowSums(cm > 0) == 1) && !.cpp_edge()) && !(.legacy() && output.dtail && nrow(cm) == 2)      # v1.9.1 stops on these
  }
  if (ok) { pd <- .cm_big(list(pd.desc = pd.desc, pd.wd = pd.wd, pd.spname = pd.spname), m, union(colnames(cm), m$spall), nworker); ok <- !is.null(pd) }
  if (!ok && !.legacy() && !is.null(m)) meta.spool <- m$spool
  if (!ok) return(.again(.v191_bNTI.big.cm(comm = comm, meta.group = meta.group, meta.spool = meta.spool, pd.desc = pd.desc, pd.spname = pd.spname, pd.wd = pd.wd, spname.check = spname.check, nworker = nworker, memo.size.GB = memo.size.GB, weighted = weighted, exclude.consp = exclude.consp, rand = rand, output.dtail = output.dtail, RC = RC, trace = trace, unit.sum = unit.sum)))
  draw <- .cm_draw(m, rand, .nthread(nworker) == 1)
  if (trace) message("Now randomizing betaMNTD under each metacommunity. Begin at ", date(), ".")
  r <- .cm_null(m, draw, pd@address, list(seq_len(ncol(cm))), list(id), list(seq_along(m$spall)), list(match(m$spall, pd.spname)), unit.sum, TRUE, weighted, exclude.consp, FALSE,
                rand, !RC || output.dtail, output.dtail, nworker)[[1]]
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
