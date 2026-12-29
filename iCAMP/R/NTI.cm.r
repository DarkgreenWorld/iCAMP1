NTI.cm<-function(comm, dis, meta.group=NULL,meta.spool=NULL,
                nworker=4, memo.size.GB=50,
                weighted=c(TRUE,FALSE),rand=1000,
                check.name=TRUE,output.MNTD=c(FALSE,TRUE),
                sig.index=c("SES","NTI","Confidence","RC","all"),silent=FALSE)
{
  if (missing(comm) || missing(dis) || !.gate(.std_args(list(weighted[1], check.name, output.MNTD[1], silent), list(memo.size.GB), rand, nworker, hosts = TRUE) && .one_of(sig.index, c("SES", "NTI", "Confidence", "RC", "all")) &&
        .std_table(comm) && .std_table(dis) && (!.legacy() || ({ meta.group; meta.spool; TRUE }))))
    return(.v191(.v191_NTI.cm(comm = comm, dis = dis, meta.group = meta.group, meta.spool = meta.spool, nworker = nworker, memo.size.GB = memo.size.GB, weighted = weighted, rand = rand, check.name = check.name, output.MNTD = output.MNTD, sig.index = sig.index, silent = silent)))      # unusual arguments: as in v1.9.1
  .memory_limit(memo.size.GB)
  weighted <- weighted[1]; output.MNTD <- output.MNTD[1]; sig.index <- sig.index[1]
  if (!(sig.index %in% c("SES", "NTI", "Confidence", "RC", "all"))) stop("wrong sig.index for NTI.cm.")
  out <- .single_cm(TRUE, comm, dis, NULL, meta.group, meta.spool, nworker, FALSE, memo.size.GB, weighted, check.name, rand, output.MNTD, sig.index, silent)
  if (!is.null(out)) return(out)
  .again(.v191_NTI.cm(comm = comm, dis = dis, meta.group = meta.group, meta.spool = meta.spool, nworker = nworker, memo.size.GB = memo.size.GB, weighted = weighted, rand = rand, check.name = check.name, output.MNTD = output.MNTD, sig.index = sig.index, silent = silent))
}
