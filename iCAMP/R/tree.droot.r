tree.droot<-function(tree,range=NA,nworker=4,output.path=FALSE)
{
  if(missing(tree) || !.gate(.std_args(list(output.path),nworker=nworker,hosts=TRUE) && .std_tree(tree,if(!(length(range)>0 && is.na(range[1]))){range})))
  {
    return(.v191(.v191_tree.droot(tree=tree,range=range,nworker=nworker,output.path=output.path)))
  }
  if(!is.rooted(tree)){stop("The tree is not rooted, so tree.droot stop. ", date())}
  edge<-tree$edge
  edge.len<-tree$edge.length
  tip.num=.n_tip(tree)
  rootid=edge[1,1]
    
  if(is.na(range[1])){range=(1:max(tree$edge))[-rootid]}
  path=tree.path(tree,nworker,range)
  dr<-vapply(path,function(x){sum(x[[2]])},0,USE.NAMES=FALSE)
  
  res=data.frame(node=range,distRoot=dr)
  res[nrow(res)+1,]=c(rootid,0)
  if(output.path)
  {
    output=list(droot=res,path=path)
  }else(output=res)
  output
}
