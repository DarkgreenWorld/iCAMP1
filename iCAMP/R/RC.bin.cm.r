RC.bin.cm<-function(com,sp.bin,rand=1000,na.zero=TRUE,
                    meta.group=NULL,meta.frequency=NULL,meta.ab=NULL,
                    nworker=4,memory.G=50,big.method=c("loop","no"),
                    weighted=TRUE,unit.sum=NULL,
                    sig.index=c("RC","Confidence","SES"),
                    detail.null=FALSE,output.bray=FALSE,
                    taxo.metric="bray", transform.method=NULL,
                    logbase=2, dirichlet=FALSE)
{
  if (missing(com) || missing(sp.bin) || !.gate(.std_args(list(na.zero, weighted, detail.null, output.bray, dirichlet), list(memory.G), rand, nworker, hosts = TRUE) && .std_table(com) && .std_bins(sp.bin, allow.dup = .cpp_edge()) &&
        .one_of(big.method, c("loop", "no")) && .one_of(sig.index, c("RC", "Confidence", "SES")) && (!.legacy() || ({ meta.group; meta.frequency; meta.ab; unit.sum; taxo.metric; transform.method; logbase; TRUE }))))
    return(.v191(.v191_RC.bin.cm(com = com, sp.bin = sp.bin, rand = rand, na.zero = na.zero, meta.group = meta.group, meta.frequency = meta.frequency, meta.ab = meta.ab, nworker = nworker, memory.G = memory.G, big.method = big.method, weighted = weighted, unit.sum = unit.sum, sig.index = sig.index, detail.null = detail.null, output.bray = output.bray, taxo.metric = taxo.metric, transform.method = transform.method, logbase = logbase, dirichlet = dirichlet)))      # unusual arguments: as in v1.9.1
  if (max(rowSums(com, na.rm = TRUE)) <= 1 & (!dirichlet)) {
    warning("The values in com are less than 1, thus considered as proportional data, Dirichlet distribution is used to assign abundance in null model.")
    dirichlet <- TRUE
  }
  .memory_limit(memory.G)
  sig.index <- sig.index[1]
  if (!(sig.index %in% c("RC", "Confidence", "SES"))) stop("wrong sig.index for RC.bin.cm.")
  bin.lev <- levels(as.factor(sp.bin[, 1]))
  m <- .cm_try(.cm_rc(com, meta.group, meta.frequency, meta.ab, unit.sum, weighted, na.zero, taxo.metric, transform.method, dirichlet, logbase), show = TRUE)
  cols <- NULL
  if (!is.null(m)) { cols <- .bin_cols(sp.bin, bin.lev, colnames(m$com)); m$bins <- .bin_cols(sp.bin, bin.lev, colnames(m$freq)) }
  # v1.9.1 stops: species of the bins which are not in the communities, bins of one species, "loop" with SES and without details
  if (is.null(m) || !length(cols) || (!.cpp_edge() && (.in_two_bins(cols) || .in_two_bins(m$bins))) || (.legacy() && (anyNA(unlist(cols)) || anyNA(unlist(m$bins)) || any(lengths(cols) < 2) || (big.method[1] == "loop" && sig.index == "SES" && !detail.null))))
    return(.again(.v191_RC.bin.cm(com = com, sp.bin = sp.bin, rand = rand, na.zero = na.zero, meta.group = meta.group, meta.frequency = meta.frequency, meta.ab = meta.ab, nworker = nworker, memory.G = memory.G, big.method = big.method, weighted = weighted, unit.sum = unit.sum, sig.index = sig.index, detail.null = detail.null, output.bray = output.bray, taxo.metric = taxo.metric, transform.method = transform.method, logbase = logbase, dirichlet = dirichlet)))
  if (!.legacy()) { cols <- lapply(cols, function(j) j[!is.na(j)]); m$bins <- lapply(m$bins, function(j) j[!is.na(j)]) }
  cm <- m$com; nm <- rownames(cm)
  if (identical(taxo.metric, "bray") && is.null(transform.method)) for (i in cols) .empty_warning(cm[, i, drop = FALSE], unit.sum)
  message("Now randomizing ", taxo.metric, " across all bins under each metacommunity. Begin at ", date(), ".")
  index <- function(x) .index_matrix(x, sig = sig.index, nm = rownames(cm), tax = TRUE)
  r <- .rc_core(cm, cols, rand, nworker, unit.sum, NULL, sig.index, detail.null, dirichlet, FALSE, cm = m,
                fin = if (.neither(detail.null, output.bray)) index else identity,
                taxo.metric = taxo.metric, transform.method = transform.method, logbase = logbase, na.zero = na.zero)
  out <- list(index = if (.neither(detail.null, output.bray)) r else lapply(r, index), sig.index = sig.index)
  if (output.bray) out <- c(out, list(BC.obs = lapply(r, function(x) .sym_cpp(x$obs, length(nm), 0, nm))))
  if (detail.null) out <- c(out, list(rand = lapply(r, function(x) .rand_table(nm, x$rand))))
  out
}
