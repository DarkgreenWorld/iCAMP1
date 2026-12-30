RC.cm<-function(comm,rand=1000,na.zero=TRUE,nworker=4,
                meta.group=NULL,meta.frequency=NULL,meta.ab=NULL,
                memory.G=50,weighted=TRUE,unit.sum=NULL,
                sig.index=c("RC","Confidence","SES"),
                detail.null=FALSE,output.bray=FALSE,silent=FALSE,
                taxo.metric="bray", transform.method=NULL, logbase=2,
                dirichlet=FALSE)
{
  if (missing(comm) || !.gate(.std_args(list(na.zero, weighted, detail.null, output.bray, silent, dirichlet), list(memory.G), rand, nworker, hosts = TRUE) && .one_of(sig.index, c("RC", "Confidence", "SES")) && .std_table(comm) &&
        (!.legacy() || ({ meta.group; meta.frequency; meta.ab; unit.sum; taxo.metric; transform.method; logbase; TRUE }))))
    return(.v191(.v191_RC.cm(comm = comm, rand = rand, na.zero = na.zero, nworker = nworker, meta.group = meta.group, meta.frequency = meta.frequency, meta.ab = meta.ab, memory.G = memory.G, weighted = weighted, unit.sum = unit.sum, sig.index = sig.index, detail.null = detail.null, output.bray = output.bray, silent = silent, taxo.metric = taxo.metric, transform.method = transform.method, logbase = logbase, dirichlet = dirichlet)))      # unusual arguments: as in v1.9.1
  if (max(rowSums(comm, na.rm = TRUE)) <= 1 & (!dirichlet)) {
    warning("The values in comm are less than 1, thus considered as proportional data, Dirichlet distribution is used to assign abundance in null model.")
    dirichlet <- TRUE
  }
  .memory_limit(memory.G)
  sig.index <- sig.index[1]
  if (!(sig.index %in% c("RC", "Confidence", "SES"))) stop("wrong sig.index for RC.cm.")
  m <- .cm_try(.cm_rc(comm, meta.group, meta.frequency, meta.ab, unit.sum, weighted, na.zero, taxo.metric, transform.method, dirichlet, logbase), show = !silent)
  if (is.null(m)) return(.again(.v191_RC.cm(comm = comm, rand = rand, na.zero = na.zero, nworker = nworker, meta.group = meta.group, meta.frequency = meta.frequency, meta.ab = meta.ab, memory.G = memory.G, weighted = weighted, unit.sum = unit.sum, sig.index = sig.index, detail.null = detail.null, output.bray = output.bray, silent = silent, taxo.metric = taxo.metric, transform.method = transform.method, logbase = logbase, dirichlet = dirichlet)))
  com <- m$com; nm <- rownames(com)
  if (identical(taxo.metric, "bray") && is.null(transform.method)) .empty_warning(com, unit.sum)
  if (!silent) message("Now randomizing ", taxo.metric, " under each metacommunity. Begin at ", date(), ".")
  r <- .rc_core(com, list(seq_len(ncol(com))), rand, nworker, unit.sum, NULL, sig.index, detail.null, dirichlet, TRUE, cm = m,
                taxo.metric = taxo.metric, transform.method = transform.method, logbase = logbase, na.zero = na.zero)[[1]]
  out <- list(index = .index_matrix(r, sig.index, nm, TRUE), sig.index = sig.index)
  if (output.bray) out <- c(out, list(BC.obs = .sym_cpp(r$obs, nrow(com), 0, nm)))
  if (detail.null) out <- c(out, list(rand = .rand_table(nm, r$rand)))
  out
}
