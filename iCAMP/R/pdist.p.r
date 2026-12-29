pdist.p<-function(tree,nworker=4,memory.G=50,silent=FALSE,time.count=FALSE)
{
  t1 <- Sys.time()
  if (missing(tree) || !.gate(.std_args(list(silent, time.count), list(memory.G), 1, nworker) && .std_tree(tree)))
    return(.v191(.v191_pdist.p(tree = tree, nworker = nworker, memory.G = memory.G, silent = silent, time.count = time.count)))
  .memory_limit(memory.G)
  n <- .n_tip(tree)
  if (!silent) message("Now computing pdist. begin at ", date(), ". Please wait...")
  pdist <- as.data.frame(.pdist_mat_cpp(tree$edge, tree$edge.length, n, seq_len(n), .nthread(nworker)))
  rownames(pdist) <- tree$tip.label
  colnames(pdist) <- tree$tip.label
  if (time.count) message("----Phylogenetic distance calculation costed ", format(Sys.time() - t1), " in total----")
  pdist
}
