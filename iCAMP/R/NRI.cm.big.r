NRI.cm.big<-function(comm, pd.desc,pd.spname,pd.wd,
                     meta.group=NULL, meta.spool=NULL,
                     nworker=4, memo.size.GB=50,
                     weighted=c(TRUE,FALSE), check.name=TRUE,
                     rand=1000,output.MPD=c(FALSE,TRUE),silent=FALSE,
                     sig.index=c("SES","NRI","Confidence","RC","all"),
                     sp.limit = 10000)
{
  if (missing(comm) || missing(pd.desc) || missing(pd.spname) || missing(pd.wd) || !.gate(.std_args(list(weighted[1], check.name, output.MPD[1], silent), list(memo.size.GB, sp.limit), rand, nworker) && .one_of(sig.index, c("SES", "NRI", "Confidence", "RC", "all")) &&
        .std_table(comm) && (!.legacy() || (.std_ids(pd.spname) && .str1(pd.desc) && .str1(pd.wd))) && (!.legacy() || ({ meta.group; meta.spool; TRUE }))))
    return(.v191(.v191_NRI.cm.big(comm = comm, pd.desc = pd.desc, pd.spname = pd.spname, pd.wd = pd.wd, meta.group = meta.group, meta.spool = meta.spool, nworker = nworker, memo.size.GB = memo.size.GB, weighted = weighted, check.name = check.name, rand = rand, output.MPD = output.MPD, silent = silent, sig.index = sig.index, sp.limit = sp.limit)))      # unusual arguments: as in v1.9.1
  .memory_limit(memo.size.GB)
  weighted <- weighted[1]; output.MPD <- output.MPD[1]; sig.index <- sig.index[1]
  if (!(sig.index %in% c("SES", "NRI", "Confidence", "RC", "all"))) stop("wrong sig.index for NRI.cm.big.")
  out <- .single_cm(FALSE, comm, NULL, list(pd.desc = pd.desc, pd.spname = pd.spname, pd.wd = pd.wd), meta.group, meta.spool, nworker, .nthread(nworker) == 1, memo.size.GB, weighted, check.name, rand, output.MPD, sig.index, silent, sp.limit)
  if (!is.null(out)) return(out)
  .again(.v191_NRI.cm.big(comm = comm, pd.desc = pd.desc, pd.spname = pd.spname, pd.wd = pd.wd, meta.group = meta.group, meta.spool = meta.spool, nworker = nworker, memo.size.GB = memo.size.GB, weighted = weighted, check.name = check.name, rand = rand, output.MPD = output.MPD, silent = silent, sig.index = sig.index, sp.limit = sp.limit))
}
