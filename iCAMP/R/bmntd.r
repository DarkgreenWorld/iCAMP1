bmntd<-function(comm, pd, abundance.weighted = TRUE,
                exclude.conspecifics = FALSE,time.output=FALSE,
                unit.sum=NULL,spname.check=TRUE,silent=TRUE)
{
  if (missing(comm) || missing(pd) || !.gate(.std_args(list(abundance.weighted, exclude.conspecifics, time.output, spname.check, silent)) && .std_table(comm) && .std_table(pd) && .std_unit(unit.sum)))
    return(.v191(.v191_bmntd(comm = comm, pd = pd, abundance.weighted = abundance.weighted, exclude.conspecifics = exclude.conspecifics, time.output = time.output, unit.sum = unit.sum, spname.check = spname.check, silent = silent)))      # unusual arguments: as in v1.9.1
  comm0 <- comm; pd0 <- pd
  if (spname.check) {
    spc <- match.name(cn.list = list(comm = comm), both.list = list(pd = pd), silent = silent)
    comm <- spc$comm; pd <- spc$pd
  }
  cm <- .as_comm(comm); d <- .as_comm(pd)
  n1 <- if (is.matrix(cm) && is.numeric(cm)) rowSums(cm > 0) else NA
  w <- NULL
  if (!time.output && !anyNA(n1) && is.matrix(d) && nrow(cm) > 1 && ncol(cm) > 1 && !is.null(rownames(cm)) &&
      identical(dim(d), c(ncol(cm), ncol(cm))) && .good(cm) && .good(d) && .good_ratio(cm, unit.sum) && .good_unit(unit.sum, nrow(cm)) &&
      !(exclude.conspecifics && any(n1 == 1) && !.cpp_edge()) && (abundance.weighted || sum(n1 == 0) < 2))
    w <- .phylo_weights(cm, "bMNTD", abundance.weighted, unit.sum)
  if (is.null(w) || !.good(w)) {
    return(.v191_bmntd(comm = comm0, pd = pd0, abundance.weighted = abundance.weighted, exclude.conspecifics = exclude.conspecifics, time.output = time.output, unit.sum = unit.sum, spname.check = spname.check, silent = silent))
  }
  storage.mode(w) <- "double"; storage.mode(d) <- "double"
  r <- .within_null_cpp(w, d, matrix(0L, 0, ncol(cm)), TRUE, !abundance.weighted, exclude.conspecifics, FALSE, FALSE,
                        getOption("iCAMP.threads", 1L))
  res <- .sym_cpp(r$obs, nrow(cm), 0, .plain_names(comm))
  stats::as.dist(res)
}
