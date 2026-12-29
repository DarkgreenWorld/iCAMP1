bNTI.bin.cm<-function(comm, meta.group=NULL,meta.spool=NULL,
                      meta.frequency=NULL,meta.ab=NULL,
                      pd.desc, pd.spname, pd.wd, pdid.bin, sp.bin,
                      spname.check=FALSE,nworker=4, memo.size.GB=50,
                      weighted=c(TRUE,FALSE),rand=1000,output.bMNTD=c(FALSE,TRUE),
                      sig.index=c("SES","Confidence","RC","bNTI"),unit.sum=NULL,
                      correct.special=FALSE,detail.null=FALSE,
                      special.method=c("MNTD","MPD","both"),
                      ses.cut=1.96, rc.cut=0.95, conf.cut=0.975,
                      exclude.conspecifics = FALSE, dirichlet = FALSE)
{
  if (missing(comm) || missing(pd.desc) || missing(pd.spname) || missing(pd.wd) || missing(pdid.bin) || missing(sp.bin) || !.gate(.std_args(list(spname.check, weighted[1], output.bMNTD[1], correct.special, detail.null, dirichlet, exclude.conspecifics), list(memo.size.GB, ses.cut, rc.cut, conf.cut), rand, nworker, hosts = TRUE) &&
        .one_of(special.method, c("MPD", "NRI", "MNTD", "NTI", "both")) && .one_of(sig.index, c("SES", "Confidence", "RC", "bNTI")) && .std_table(comm) && (!.legacy() || (.std_ids(pd.spname) && ({ meta.group; meta.spool; meta.frequency; meta.ab; unit.sum; pdid.bin; pd.desc; pd.wd; TRUE })))))
    return(.v191(.salted(.v191_bNTI.bin.cm(comm = comm, meta.group = meta.group, meta.spool = meta.spool, meta.frequency = meta.frequency, meta.ab = meta.ab, pd.desc = pd.desc, pd.spname = pd.spname, pd.wd = pd.wd, pdid.bin = pdid.bin, sp.bin = sp.bin, spname.check = spname.check, nworker = nworker, memo.size.GB = memo.size.GB, weighted = weighted, rand = rand, output.bMNTD = output.bMNTD, sig.index = sig.index, unit.sum = unit.sum, correct.special = correct.special, detail.null = detail.null, special.method = special.method, ses.cut = ses.cut, rc.cut = rc.cut, conf.cut = conf.cut, exclude.conspecifics = exclude.conspecifics, dirichlet = dirichlet))))      # unusual arguments: as in v1.9.1
  .memory_limit(memo.size.GB)
  weighted <- weighted[1]; output.bMNTD <- output.bMNTD[1]; sig.index <- sig.index[1]; special.method <- special.method[1]
  if (!(sig.index %in% c("SES", "Confidence", "RC", "bNTI"))) stop("wrong sig.index for bNTI.bin.cm.")
  out <- .across_cm("bMNTD", comm, meta.group, meta.spool, meta.frequency, meta.ab, pd.desc, pd.spname, pd.wd, pdid.bin, sp.bin, spname.check, nworker, memo.size.GB, weighted, rand, output.bMNTD,
                    sig.index, unit.sum, correct.special, detail.null, special.method, ses.cut, rc.cut, conf.cut, dirichlet, exclude.conspecifics)
  if (!is.null(out)) return(out)
  .again(.salted(.v191_bNTI.bin.cm(comm = comm, meta.group = meta.group, meta.spool = meta.spool, meta.frequency = meta.frequency, meta.ab = meta.ab, pd.desc = pd.desc, pd.spname = pd.spname, pd.wd = pd.wd, pdid.bin = pdid.bin, sp.bin = sp.bin, spname.check = spname.check, nworker = nworker, memo.size.GB = memo.size.GB, weighted = weighted, rand = rand, output.bMNTD = output.bMNTD, sig.index = sig.index, unit.sum = unit.sum, correct.special = correct.special, detail.null = detail.null, special.method = special.method, ses.cut = ses.cut, rc.cut = rc.cut, conf.cut = conf.cut, exclude.conspecifics = exclude.conspecifics, dirichlet = dirichlet)))
}
