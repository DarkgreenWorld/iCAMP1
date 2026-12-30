RC.bin.bigc<-function(com,sp.bin,rand=1000,na.zero=TRUE,
                      nworker=4,memory.G=50,big.method=c("loop","no"),
                      weighted=TRUE,unit.sum=NULL,meta.ab=NULL,
                      sig.index=c("RC","Confidence","SES"),
                      detail.null=FALSE,output.bray=FALSE,
                      taxo.metric="bray", transform.method=NULL,
                      logbase=2, dirichlet=FALSE)
{
  if (missing(com) || missing(sp.bin) || !.gate(.std_args(list(na.zero, weighted, detail.null, output.bray, dirichlet), list(memory.G), rand, nworker, hosts = TRUE) && .std_table(com) && .std_bins(sp.bin, allow.dup = .cpp_edge()) &&
        .one_of(big.method, c("loop", "no")) && .one_of(sig.index, c("RC", "Confidence", "SES")) && (!.legacy() || ({ unit.sum; meta.ab; taxo.metric; transform.method; logbase; TRUE }))))
    return(.v191(.v191_RC.bin.bigc(com = com, sp.bin = sp.bin, rand = rand, na.zero = na.zero, nworker = nworker, memory.G = memory.G, big.method = big.method, weighted = weighted, unit.sum = unit.sum, meta.ab = meta.ab, sig.index = sig.index, detail.null = detail.null, output.bray = output.bray, taxo.metric = taxo.metric, transform.method = transform.method, logbase = logbase, dirichlet = dirichlet)))      # unusual arguments: as in v1.9.1
  if (max(rowSums(com, na.rm = TRUE)) <= 1 & (!dirichlet)) {
    warning("The values in com are less than 1, thus considered as proportional data, Dirichlet distribution is used to assign abundance in null model.")
    dirichlet <- TRUE
  }
  .memory_limit(memory.G)
  sig.index <- sig.index[1]
  if (!(sig.index %in% c("RC", "Confidence", "SES"))) stop("wrong sig.index for RC.bin.bigc.")
  bin.lev <- levels(as.factor(sp.bin[, 1]))
  cm <- .as_comm(com)
  if (!weighted) cm[cm > 0] <- 1
  cols <- .bin_cols(sp.bin, bin.lev, colnames(cm))
  p <- if (.good(cm) && .good_unit(unit.sum, nrow(cm))) .std_prob(cm, cm, unit.sum, meta.ab)
  # v1.9.1 stops: bins of one species (or none), "loop" with SES and without details
  stops <- .legacy() && (any(lengths(cols) < 2) || (big.method[1] == "loop" && sig.index == "SES" && !detail.null))
  # a single unit.sum of 0 empties only the first sample in v1.9.1
  if (stops || is.null(p) || (length(unit.sum) == 1 && unit.sum == 0) || anyNA(unlist(cols)) || (!.cpp_edge() && anyDuplicated(unlist(cols))) || is.null(rownames(cm)) ||
      !.rc_fast_ok(cm, unit.sum, p, na.zero, taxo.metric, transform.method, dirichlet, logbase))
    return(.again(.v191_RC.bin.bigc(com = com, sp.bin = sp.bin, rand = rand, na.zero = na.zero, nworker = nworker, memory.G = memory.G, big.method = big.method, weighted = weighted, unit.sum = unit.sum, meta.ab = meta.ab, sig.index = sig.index, detail.null = detail.null, output.bray = output.bray, taxo.metric = taxo.metric, transform.method = transform.method, logbase = logbase, dirichlet = dirichlet)))
  if (identical(taxo.metric, "bray") && is.null(transform.method)) for (i in cols) .empty_warning(cm[, i, drop = FALSE], unit.sum)
  message("Now randomizing ", taxo.metric, " across all bins. Begin at ", date(), ".")
  index <- function(x) .index_matrix(x, sig = sig.index, nm = rownames(cm), tax = TRUE)
  r <- .rc_core(cm, cols, rand, nworker, unit.sum, p, sig.index, detail.null, dirichlet, FALSE,
                fin = if (.neither(detail.null, output.bray)) index else identity,
                taxo.metric = taxo.metric, transform.method = transform.method, logbase = logbase, na.zero = na.zero)
  nm <- rownames(cm)
  out <- list(index = if (.neither(detail.null, output.bray)) r else lapply(r, index), sig.index = sig.index)
  if (output.bray) out <- c(out, list(BC.obs = lapply(r, function(x) .sym_cpp(x$obs, length(nm), 0, nm))))
  if (detail.null) out <- c(out, list(rand = lapply(r, function(x) .rand_table(nm, x$rand))))
  out
}
