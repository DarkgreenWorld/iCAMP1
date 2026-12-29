mntdn<-function(comm, pd, abundance.weighted = TRUE,
                check.name=TRUE,memory.G=50,time.count=FALSE)
{
  if (missing(comm) || missing(pd) || !.gate(.std_args(list(abundance.weighted, check.name, time.count), list(memory.G)) && .std_table(comm) && .std_table(pd)))
    return(.v191(.v191_mntdn(comm = comm, pd = pd, abundance.weighted = abundance.weighted, check.name = check.name, memory.G = memory.G, time.count = time.count)))      # unusual arguments: as in v1.9.1
  .memory_limit(memory.G)
  comm0 <- comm; pd0 <- pd
  t1 <- Sys.time()
  if (check.name) {
    spc <- match.name(cn.list = list(comm = comm), both.list = list(pd = pd))
    comm <- spc$comm; pd <- spc$pd
  }
  cm <- .as_comm(comm); d <- .as_comm(pd)
  if (is.matrix(d) && nrow(d) == ncol(d)) diag(d) <- 0
  if (!is.matrix(cm) || !is.matrix(d) || ncol(cm) < 2 || !identical(dim(d), c(ncol(cm), ncol(cm))) || !.good(cm) || !.good(d) || !.good_ratio(cm)) {
    return(.again(.v191_mntdn(comm = comm0, pd = pd0, abundance.weighted = abundance.weighted, check.name = check.name, memory.G = memory.G, time.count = time.count)))
  }
  if (!abundance.weighted) .min_warning(sum(rowSums(cm > 0) < 2))
  rs <- rowSums(cm); w <- cm / rs; w[rs == 0, ] <- 0
  storage.mode(w) <- "double"; storage.mode(d) <- "double"
  res <- .single_null_cpp(w, d, matrix(0L, 0, ncol(cm)), TRUE, abundance.weighted, getOption("iCAMP.threads", 1L))[, 1]
  if (time.count) message("----Phylogenetic distance calculation costed ", format(Sys.time() - t1), " in total----")
  names(res) <- rownames(comm)
  res
}
