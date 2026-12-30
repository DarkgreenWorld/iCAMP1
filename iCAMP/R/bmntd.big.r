bmntd.big<-function(comm, pd.desc="pd.desc", pd.spname, pd.wd,
                    spname.check=FALSE, abundance.weighted = TRUE,
                    exclude.conspecifics = FALSE,time.output=FALSE,
                    unit.sum=NULL)
{
  if (missing(comm) || missing(pd.spname) || missing(pd.wd) || !.gate(.std_args(list(spname.check, abundance.weighted, exclude.conspecifics, time.output)) && .std_table(comm) && .std_unit(unit.sum) && (!.legacy() || .std_ids(pd.spname)) && (!.legacy() || (.str1(pd.desc) && .str1(pd.wd)))))
    return(.v191(.v191_bmntd.big(comm = comm, pd.desc = pd.desc, pd.spname = pd.spname, pd.wd = pd.wd, spname.check = spname.check, abundance.weighted = abundance.weighted, exclude.conspecifics = exclude.conspecifics, time.output = time.output, unit.sum = unit.sum)))      # unusual arguments: as in v1.9.1
  comm0 <- comm
  if (spname.check) comm <- match.name(name.check = pd.spname, cn.list = list(comm = comm))$comm
  cm <- .as_comm(comm); id <- match(colnames(cm), pd.spname)
  pd <- NULL
  bad <- time.output || !is.matrix(cm) || nrow(cm) < 2 || ncol(cm) < 2 || !.good(cm) || any(rowSums(cm) == 0) || anyNA(id) || length(id) != ncol(cm) || !.good_ratio(cm, unit.sum) ||
      !.good_unit(unit.sum, nrow(cm)) || (!is.null(unit.sum) && any(unit.sum == 0)) || is.null(rownames(cm)) ||
      (exclude.conspecifics && any(rowSums(cm > 0) == 1) && !.cpp_edge())
  if (!bad) {
    pd <- .attach_pd(pd.wd, pd.desc)
    bad <- is.null(pd) || !.big_ok(pd, cm, id, getOption("iCAMP.threads", 1L))
  }
  if (bad) {
    return(.v191_bmntd.big(comm = comm0, pd.desc = pd.desc, pd.spname = pd.spname, pd.wd = pd.wd, spname.check = spname.check, abundance.weighted = abundance.weighted, exclude.conspecifics = exclude.conspecifics, time.output = time.output, unit.sum = unit.sum))
  }
  storage.mode(cm) <- "double"
  us <- if (is.null(unit.sum)) numeric(0) else rep_len(as.numeric(unit.sum), nrow(cm))
  r <- .mntd_big_cpp(cm, pd@address, id, list(matrix(0L, 0, ncol(cm))), rep(0L, nrow(cm)), abundance.weighted,
                     exclude.conspecifics, us, 0L, FALSE, FALSE, getOption("iCAMP.threads", 1L))
  res <- .sym_cpp(r$obs, nrow(cm), 0, .plain_names(comm))
  stats::as.dist(res)
}
