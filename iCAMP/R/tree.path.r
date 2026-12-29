tree.path<-function(tree,nworker=4,range=NA,cum=c("no","from.root","from.tip","both"))
{
  if (missing(tree) || !.gate(.std_args(nworker = nworker, hosts = TRUE) && .one_of(cum, c("no", "from.root", "from.tip", "both")) &&
      .std_tree(tree, if (!(length(range) > 0 && is.na(range[1]))) range)))
    return(.v191(.v191_tree.path(tree = tree, nworker = nworker, range = range, cum = cum)))
  all.name <- character(max(tree$edge))
  all.name[-tree$edge[1, 1]] <- c(tree$tip.label, paste("I", 1:(tree$Nnode - 1), sep = ""))
  all.name[tree$edge[1, 1]] <- "Root"
  if (is.na(range[1])) range <- seq_len(.n_tip(tree))
  cum <- match(cum[1], c("no", "from.root", "from.tip", "both"), nomatch = 1L) - 1L
  path <- .tree_path(tree, range, cum)
  names(path) <- all.name[range]
  path
}
