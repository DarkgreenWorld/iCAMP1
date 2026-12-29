NRI.p<-function(comm, dis, nworker=4, memo.size.GB=50,
                weighted=c(TRUE,FALSE), check.name=TRUE,
                rand=1000,output.MPD=c(FALSE,TRUE),silent=FALSE,
                sig.index=c("SES","NRI","Confidence","RC","all"))
{
  if (missing(comm) || missing(dis) || !.gate(.std_args(list(weighted[1], check.name, output.MPD[1], silent), list(memo.size.GB), rand, nworker) && .one_of(sig.index, c("SES", "NRI", "Confidence", "RC", "all")) && .std_table(comm) && .std_table(dis)))
    return(.v191(.v191_NRI.p(comm = comm, dis = dis, nworker = nworker, memo.size.GB = memo.size.GB, weighted = weighted, check.name = check.name, rand = rand, output.MPD = output.MPD, silent = silent, sig.index = sig.index)))      # unusual arguments: as in v1.9.1
  .memory_limit(memo.size.GB)
  weighted <- weighted[1]; output.MPD <- output.MPD[1]; sig.index <- sig.index[1]
  if (!(sig.index %in% c("SES", "NRI", "Confidence", "RC", "all"))) stop("wrong sig.index for NRI.p.")
  comm0 <- comm; dis0 <- dis
  if (check.name) {
    spc <- match.name(cn.list = list(comm = comm), both.list = list(dis = dis), silent = silent)
    comm <- spc$comm; dis <- spc$dis
  }
  sampname <- .plain_names(comm)
  comm <- .as_comm(comm); dis <- .as_comm(dis)
  if (!(is.matrix(comm) && is.matrix(dis) && ncol(comm) > 1 && !is.null(colnames(comm)) &&
        identical(colnames(comm), rownames(dis)) && identical(colnames(comm), colnames(dis)) &&
        !anyDuplicated(colnames(comm)) && .good(comm) && .good_dis(dis) && .good_ratio(comm))) {
    comm <- comm0; dis <- dis0
    return(.again(.v191_NRI.p(comm = comm, dis = dis, nworker = nworker, memo.size.GB = memo.size.GB, weighted = weighted, check.name = check.name, rand = rand, output.MPD = output.MPD, silent = silent, sig.index = sig.index)))
  }
  n <- ncol(comm)
  perm <- .shuffle(n, rand)
  if (nrow(perm) < rand) {
    perm <- rbind(perm, seq_len(n))
    if (!silent) message("total possible permutation number is ", nrow(perm), ", less than random time setting.")
    if (!.legacy()) rand <- nrow(perm)
  }
  w <- comm
  if (!weighted) w[w > 0] <- 1
  rs <- rowSums(w); empty <- rs == 0
  w <- w / rs; w[empty, ] <- 0
  storage.mode(w) <- "double"; storage.mode(dis) <- "double"
  x <- .single_null_cpp(w, dis, .invperm(perm), FALSE, weighted, .nthread(nworker))
  .single_out(FALSE, x, sampname, sig.index, output.MPD, rand)
}
