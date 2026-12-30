RC.pc<-function(comm,rand=1000,na.zero=TRUE,nworker=4,
                memory.G=50,weighted=TRUE,unit.sum=NULL,
                meta.ab=NULL,sig.index=c("RC","Confidence","SES"),
                detail.null=FALSE,output.bray=FALSE,silent=FALSE,
                taxo.metric="bray", transform.method=NULL, logbase=2,
                dirichlet=FALSE)
{
  if (missing(comm) || !.gate(.std_args(list(na.zero, weighted, detail.null, output.bray, silent, dirichlet), list(memory.G), rand, nworker, hosts = TRUE) && .one_of(sig.index, c("RC", "Confidence", "SES")) && .std_table(comm) && (!.legacy() || ({ unit.sum; meta.ab; taxo.metric; transform.method; logbase; TRUE }))))
    return(.v191(.v191_RC.pc(comm = comm, rand = rand, na.zero = na.zero, nworker = nworker, memory.G = memory.G, weighted = weighted, unit.sum = unit.sum, meta.ab = meta.ab, sig.index = sig.index, detail.null = detail.null, output.bray = output.bray, silent = silent, taxo.metric = taxo.metric, transform.method = transform.method, logbase = logbase, dirichlet = dirichlet)))      # unusual arguments: as in v1.9.1
  if (max(rowSums(comm, na.rm = TRUE)) <= 1 & (!dirichlet)) {
    warning("The values in comm are less than 1, thus considered as proportional data, Dirichlet distribution is used to assign abundance in null model.")
    dirichlet <- TRUE
  }
  .memory_limit(memory.G)
  sig.index <- sig.index[1]
  if (!(sig.index %in% c("RC", "Confidence", "SES"))) stop("wrong sig.index for RC.pc.")
  cm <- .as_comm(comm)
  com <- cm[, which(colSums(cm) > 0), drop = FALSE]
  if (!weighted) com[com > 0] <- 1
  p <- if (.good(cm) && .good_unit(unit.sum, nrow(com))) .std_prob(com, comm, unit.sum, meta.ab)
  # with meta.ab, v1.9.1 does not drop the species absent from comm
  if (!is.null(meta.ab) && !.legacy() && !is.null(p)) p <- p[which(colSums(cm) > 0)]
  if (is.null(p) || !.rc_fast_ok(com, unit.sum, p, na.zero, taxo.metric, transform.method, dirichlet, logbase))
    return(.again(.v191_RC.pc(comm = comm, rand = rand, na.zero = na.zero, nworker = nworker, memory.G = memory.G, weighted = weighted, unit.sum = unit.sum, meta.ab = meta.ab, sig.index = sig.index, detail.null = detail.null, output.bray = output.bray, silent = silent, taxo.metric = taxo.metric, transform.method = transform.method, logbase = logbase, dirichlet = dirichlet)))
  if (identical(taxo.metric, "bray") && is.null(transform.method)) .empty_warning(com, unit.sum)
  if (!silent) message("Now randomizing ", taxo.metric, ". Begin at ", date(), ".")
  r <- .rc_core(com, list(seq_len(ncol(com))), rand, nworker, unit.sum, p, sig.index, detail.null, dirichlet, TRUE,
                taxo.metric = taxo.metric, transform.method = transform.method, logbase = logbase, na.zero = na.zero)[[1]]
  nm <- rownames(com); if (is.null(nm)) nm <- as.character(seq_len(nrow(com)))
  out <- list(index = .index_matrix(r, sig.index, nm, TRUE), sig.index = sig.index)
  if (output.bray) out <- c(out, list(BC.obs = .sym_cpp(r$obs, nrow(com), 0, nm)))
  if (detail.null) out <- c(out, list(rand = .rand_table(nm, r$rand)))
  out
}
