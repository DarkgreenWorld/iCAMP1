bNRIn.p<-function(comm, dis, nworker=4, memo.size.GB=50,
                  weighted=c(TRUE,FALSE),rand=1000,output.bMPD=c(FALSE,TRUE),
                  sig.index=c("SES","Confidence","RC","bNRI"),unit.sum=NULL,
                  correct.special=FALSE,detail.null=FALSE,
                  special.method=c("MPD","MNTD","both","Simple"),
                  ses.cut=1.96,rc.cut=0.95,conf.cut=0.975,
                  dirichlet = FALSE)
{
  if (missing(comm) || missing(dis) || !.gate(.std_args(list(weighted[1], output.bMPD[1], correct.special, detail.null, dirichlet), list(memo.size.GB, ses.cut, rc.cut, conf.cut), rand, nworker, hosts = TRUE) &&
        .one_of(special.method, c("MPD", "NRI", "MNTD", "NTI", "both", "Simple")) && .one_of(sig.index, c("SES", "Confidence", "RC", "bNRI")) && .std_table(comm) && .std_table(dis) && (!.legacy() || ({ unit.sum; TRUE }))))
    return(.v191(.salted(.v191_bNRIn.p(comm = comm, dis = dis, nworker = nworker, memo.size.GB = memo.size.GB, weighted = weighted, rand = rand, output.bMPD = output.bMPD, sig.index = sig.index, unit.sum = unit.sum, correct.special = correct.special, detail.null = detail.null, special.method = special.method, ses.cut = ses.cut, rc.cut = rc.cut, conf.cut = conf.cut, dirichlet = dirichlet))))      # unusual arguments: as in v1.9.1
  .memory_limit(memo.size.GB)
  weighted <- weighted[1]; output.bMPD <- output.bMPD[1]; sig.index <- sig.index[1]; special.method <- special.method[1]
  if (!(sig.index %in% c("SES", "Confidence", "RC", "bNRI"))) stop("wrong sig.index for bNRIn.p.")
  # match species
  comm0 <- comm; dis0 <- dis
  given <- character(0)
  if (withCallingHandlers(sum(colnames(comm) != rownames(dis)), warning = function(w) given <<- conditionMessage(w)) > 0) {
    sp.name <- intersect(colnames(comm), rownames(dis))
    comm <- comm[, match(sp.name, colnames(comm))]
    dis <- dis[match(sp.name, rownames(dis)), match(sp.name, rownames(dis))]
  }
  out <- .within_bin("bMPD", comm, dis, nworker, memo.size.GB, weighted, rand, output.bMPD, sig.index, unit.sum, correct.special,
                     detail.null, special.method, ses.cut, rc.cut, conf.cut, dirichlet)
  if (!is.null(out)) return(out)
  .again(.salted(.v191_bNRIn.p(comm = comm0, dis = dis0, nworker = nworker, memo.size.GB = memo.size.GB, weighted = weighted, rand = rand, output.bMPD = output.bMPD, sig.index = sig.index, unit.sum = unit.sum, correct.special = correct.special, detail.null = detail.null, special.method = special.method, ses.cut = ses.cut, rc.cut = rc.cut, conf.cut = conf.cut, dirichlet = dirichlet)), given)
}
