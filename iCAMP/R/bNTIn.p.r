bNTIn.p<-function(comm, dis, nworker=4, memo.size.GB=50,
                  weighted=c(TRUE,FALSE),exclude.consp=FALSE,rand=1000,
                  output.bMNTD=c(FALSE,TRUE),sig.index=c("SES","Confidence","RC","bNTI"),
                  unit.sum=NULL,correct.special=FALSE,detail.null=FALSE,
                  special.method=c("MNTD", "MPD", "both"),
                  ses.cut=1.96,rc.cut=0.95,conf.cut=0.975,
                  dirichlet = FALSE)
{
  if (missing(comm) || missing(dis) || !.gate(.std_args(list(weighted[1], output.bMNTD[1], exclude.consp, correct.special, detail.null, dirichlet), list(memo.size.GB, ses.cut, rc.cut, conf.cut), rand, nworker, hosts = TRUE) &&
        .one_of(special.method, c("MPD", "NRI", "MNTD", "NTI", "both")) && .one_of(sig.index, c("SES", "Confidence", "RC", "bNTI")) && .std_table(comm) && .std_table(dis) && (!.legacy() || ({ unit.sum; TRUE }))))
    return(.v191(.salted(.v191_bNTIn.p(comm = comm, dis = dis, nworker = nworker, memo.size.GB = memo.size.GB, weighted = weighted, exclude.consp = exclude.consp, rand = rand, output.bMNTD = output.bMNTD, sig.index = sig.index, unit.sum = unit.sum, correct.special = correct.special, detail.null = detail.null, special.method = special.method, ses.cut = ses.cut, rc.cut = rc.cut, conf.cut = conf.cut, dirichlet = dirichlet))))      # unusual arguments: as in v1.9.1
  .memory_limit(memo.size.GB)
  weighted <- weighted[1]; output.bMNTD <- output.bMNTD[1]; sig.index <- sig.index[1]; special.method <- special.method[1]
  if (!(sig.index %in% c("SES", "Confidence", "RC", "bNTI"))) stop("wrong sig.index for bNTIn.p.")
  d <- dis; id <- NULL
  if (!identical(colnames(comm), rownames(d)) && identical(rownames(d), colnames(d)) && !anyDuplicated(rownames(d)) &&
      ncol(comm) == nrow(d) && setequal(colnames(comm), rownames(d))) {
    id <- match(colnames(comm), rownames(d)); d <- d[id, id]
  }
  out <- .within_bin("bMNTD", comm, d, nworker, memo.size.GB, weighted, rand, output.bMNTD, sig.index, unit.sum, correct.special,
                     detail.null, special.method, ses.cut, rc.cut, conf.cut, dirichlet, exclude = exclude.consp, ord = id)
  if (!is.null(out)) return(out)
  .again(.salted(.v191_bNTIn.p(comm = comm, dis = dis, nworker = nworker, memo.size.GB = memo.size.GB, weighted = weighted, exclude.consp = exclude.consp, rand = rand, output.bMNTD = output.bMNTD, sig.index = sig.index, unit.sum = unit.sum, correct.special = correct.special, detail.null = detail.null, special.method = special.method, ses.cut = ses.cut, rc.cut = rc.cut, conf.cut = conf.cut, dirichlet = dirichlet)))
}
