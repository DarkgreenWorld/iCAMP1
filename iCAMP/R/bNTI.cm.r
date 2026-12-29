bNTI.cm<-function(comm, dis, nworker=4, memo.size.GB=50,
                  meta.group=NULL,meta.spool=NULL,
                  meta.frequency=NULL,meta.ab=NULL,
                  weighted=c(TRUE,FALSE),exclude.consp=FALSE,rand=1000,
                  output.bMNTD=c(FALSE,TRUE),sig.index=c("SES","Confidence","RC","bNTI"),
                  unit.sum=NULL,correct.special=FALSE,detail.null=FALSE,
                  special.method=c("MNTD", "MPD", "both"),
                  ses.cut=1.96,rc.cut=0.95,conf.cut=0.975,
                  dirichlet = FALSE)
{
  if (missing(comm) || missing(dis) || !.gate(.std_args(list(weighted[1], output.bMNTD[1], correct.special, detail.null, dirichlet, exclude.consp), list(memo.size.GB, ses.cut, rc.cut, conf.cut), rand, nworker, hosts = TRUE) &&
        .one_of(special.method, c("MNTD", "NTI", "MPD", "NRI", "both")) && .one_of(sig.index, c("SES", "Confidence", "RC", "bNTI")) && .std_table(comm) && .std_table(dis) && (!.legacy() || ({ meta.group; meta.spool; meta.frequency; meta.ab; unit.sum; TRUE }))))
    return(.v191(.salted(.v191_bNTI.cm(comm = comm, dis = dis, nworker = nworker, memo.size.GB = memo.size.GB, meta.group = meta.group, meta.spool = meta.spool, meta.frequency = meta.frequency, meta.ab = meta.ab, weighted = weighted, exclude.consp = exclude.consp, rand = rand, output.bMNTD = output.bMNTD, sig.index = sig.index, unit.sum = unit.sum, correct.special = correct.special, detail.null = detail.null, special.method = special.method, ses.cut = ses.cut, rc.cut = rc.cut, conf.cut = conf.cut, dirichlet = dirichlet))))      # unusual arguments: as in v1.9.1
  .icamp$memo_msg <- NULL
  weighted <- weighted[1]; output.bMNTD <- output.bMNTD[1]; sig.index <- sig.index[1]; special.method <- special.method[1]
  if (!(sig.index %in% c("SES", "Confidence", "RC", "bNTI"))) stop("wrong sig.index for bNTI.cm.")
  out <- .within_cm("bMNTD", comm, dis, NULL, meta.group, meta.spool, meta.frequency, meta.ab, nworker, FALSE, memo.size.GB, weighted, rand, output.bMNTD,
                    sig.index, unit.sum, correct.special, detail.null, special.method, ses.cut, rc.cut, conf.cut, dirichlet, exclude.consp)
  if (!is.null(out)) return(out)
  .again(.salted(.v191_bNTI.cm(comm = comm, dis = dis, nworker = nworker, memo.size.GB = memo.size.GB, meta.group = meta.group, meta.spool = meta.spool, meta.frequency = meta.frequency, meta.ab = meta.ab, weighted = weighted, exclude.consp = exclude.consp, rand = rand, output.bMNTD = output.bMNTD, sig.index = sig.index, unit.sum = unit.sum, correct.special = correct.special, detail.null = detail.null, special.method = special.method, ses.cut = ses.cut, rc.cut = rc.cut, conf.cut = conf.cut, dirichlet = dirichlet)))
}
