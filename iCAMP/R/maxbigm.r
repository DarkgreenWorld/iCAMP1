maxbigm<-function(m.desc,m.wd,nworker=1,rm.na=TRUE,size.limit=10000*10000)
{
  pos <- .take_pos()
  if (!missing(m.desc) && !missing(m.wd) && .gate(.std_args(list(rm.na), list(size.limit), 1, nworker) && (!.legacy() || (.str1(m.desc) && .str1(m.wd) && is.finite(size.limit) && size.limit >= 1)))) {
    mx <- .attach_pd(m.wd, m.desc)
    if (!is.null(mx) && bigmemory::typeof(mx) == "double" && isTRUE(rm.na) && !bigmemory::is.separated(mx) &&
        (!.legacy() || (is.null(rownames(mx)) && is.null(colnames(mx))))) {
      r <- .maxbig_cpp(mx@address, .nthread(nworker), pos)
      if (!.legacy()) {
        if (!is.null(rownames(mx))) rownames(r$row.col) <- rownames(mx)[r$row.col[, 1]]
        return(r[1:2])
      }
      # v1.9.1 reads blocks of columns and warns if there is nothing but NA in one of them
      if (!any(r$nothing) || !any(tapply(r$nothing, (seq_along(r$nothing) - 1) %/% max(floor(size.limit / nrow(mx)), 1), all))) return(r[1:2])
    }
    if (!.legacy()) {      # other types: block by block; v1.9.1 stops if nworker is a vector
      inv <- if (is.finite(size.limit)) max(floor(size.limit / nrow(mx)), 1) else ncol(mx); num <- ceiling(ncol(mx) / inv)
      maxs <- lapply(seq_len(num), function(i) {
        from <- (i - 1) * inv + 1
        mi <- mx[, from:min(i * inv, ncol(mx)), drop = FALSE]
        m <- suppressWarnings(max(mi, na.rm = rm.na))
        id <- which(mi == m, arr.ind = TRUE); id[, 2] <- id[, 2] + from - 1
        list(m, id)
      })
      v <- sapply(maxs, `[[`, 1); m <- max(v)
      return(list(max.value = m, row.col = Reduce(rbind, lapply(which(v == m), function(u) maxs[[u]][[2]]))))
    }
  }
  .v191(.v191_maxbigm(m.desc = m.desc, m.wd = m.wd, nworker = nworker, rm.na = rm.na, size.limit = size.limit))
}
