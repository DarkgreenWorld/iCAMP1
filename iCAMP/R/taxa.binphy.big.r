taxa.binphy.big<-function(tree,pd.desc, pd.spname, pd.wd, 
                          outgroup.tip=NA,outgroup.rm=TRUE,
                          d.cut=NULL,ds=0.2,bin.size.limit=24,
                          nworker=4,d.cut.method=c("maxpd","maxdroot"))
{
  requireNamespace("ape")
  requireNamespace("bigmemory")
  
  pd=bigmemory::attach.big.matrix(dget(paste0(pd.wd,"/",pd.desc)))
  
  if(!is.na(outgroup.tip))
  {
    tree=ape::root(tree,outgroup = outgroup.tip,r=TRUE)
    if(outgroup.rm){tree=ape::drop.tip(tree,outgroup.tip)}
  }
  # as in v1.9.1, for unusual arguments and for all errors
  old<-function(){.v191(.v191_taxa.binphy.big(tree=tree,pd.desc=pd.desc,pd.spname=pd.spname,pd.wd=pd.wd,d.cut=d.cut,ds=ds,bin.size.limit=bin.size.limit,nworker=nworker,d.cut.method=d.cut.method))}
  one<-function(x){is.null(x) || (.num1(x) && is.finite(x))}
  if(!.gate(.std_args(nworker=nworker,hosts=!is.null(d.cut)) && .std_tree(tree) && (!.legacy() || (.int1(bin.size.limit) && one(d.cut) && one(ds) && (!is.null(d.cut) || !is.null(ds)) &&
      .one_of(d.cut.method,c("maxpd","maxdroot")) && .std_ids(pd.spname) && all(tree$tip.label %in% pd.spname) && nrow(pd)==ncol(pd) && nrow(pd)==length(pd.spname) &&
      !(tree$edge[1,1] %in% tree$edge[,2]) && length(tree$tip.label)>=bin.size.limit)))){return(old())}
  if(!is.rooted(tree)){stop("Failed to root the tree. Stop. ",date())}
  
  path=tree.path(tree,nworker,cum="from.root")
  
  if(is.null(d.cut))
  {
    if(is.null(ds))
    {
      stop("d.cut or ds, at least one should be given.")
    }else if(d.cut.method[1]=="maxpd"){
      pdmax=.max_pos(0L,maxbigm(m.desc = pd.desc, m.wd = pd.wd, nworker = nworker,
                               rm.na = TRUE, size.limit = 10000 * 10000)$max.value)
      d.cut=(pdmax-ds)/2
    }else if(d.cut.method[1]=="maxdroot"){
      maxdroot=max(sapply(1:length(path),function(i){max(path[[i]][[3]])}))
      d.cut=maxdroot-(ds/2)
    }
  }
  
  node=sapply(1:length(path),
              function(i)
              {
                id=which(path[[i]][[3]]>=d.cut)
                if(length(id)<=1){i}else{path[[i]][[1]][max(id)-1]}
              })
  node.table=as.matrix(table(node))
  
  sp.num=length(tree$tip.label)
  sp.name=tree$tip.label
  sp.bin<-data.frame(matrix(NA,nrow=sp.num,ncol = 3))
  colnames(sp.bin)=c("bin.id.strict","bin.id.united","bin.id.new")
  rownames(sp.bin)=sp.name
  bin.sp.id<-newbin.sp.id<-list()
  sp.core<-data.frame(matrix(nrow=nrow(node.table),ncol=5))
  colnames(sp.core)=c("bin.strict.id","bin.strict.taxa.num","bin.pd.max","bin.pd.mean","bin.pd.sd")
  
  sp.bin[,1]=node
  sp.core[,1]=as.integer(rownames(node.table)) #revised 20210626
  sp.core[,2]=node.table[,1] #revised 20210626
  
  bin.sp.id=unname(split(rownames(sp.bin),factor(sp.bin[,1],levels=sp.core[,1])))
  names(bin.sp.id)=sp.core[,1]
  pd.state=sapply(1:nrow(sp.core),
                  function(i)
                  {
                    if(length(bin.sp.id[[i]])==1){out=c(0,0,NA)}else{
                      pdid=match(bin.sp.id[[i]],pd.spname)
                      pd.temp=stats::as.dist(pd[pdid,pdid])
                      out=c(max(pd.temp),mean(pd.temp),stats::sd(pd.temp))
                    }
                    out
                  })
  sp.core[,3:5]=t(matrix(pd.state,nrow = 3,ncol=nrow(sp.core)))
  
  # move very small bins to the nearest good bin.
  bin.good=which(sp.core[,2]>=bin.size.limit)
  bin.small=which(sp.core[,2]<bin.size.limit)

  bin.good.node=sp.core[,1][bin.good]
  bin.small.node=sp.core[,1][bin.small]
  sp.bin.temp=sp.bin[,1]
  
  if(length(bin.small)>0)
  {
    rootid=tree$edge[1,1]
    nodes=((length(tree$tip.label)+1):max(tree$edge));nodes=nodes[which(nodes!=rootid)]
    droot=tree.droot(tree,range = nodes,nworker)
    droot=droot[order(droot[,2],decreasing = TRUE),]
    drank.id=match(c(bin.good.node,bin.small.node),droot[,1])
    if(sum(!is.na(drank.id))==0){drank=as.integer(droot[,1])}else{drank=as.integer(droot[min(drank.id,na.rm = TRUE):nrow(droot),1])} #revised 20210626
    sp.bin.temp=tryCatch(.merge_bins_cpp(tree$edge,tree$edge.length,as.integer(sp.bin.temp),as.integer(bin.good.node),
                                         as.integer(bin.small.node),drank,as.integer(bin.size.limit),.legacy(),matrix(0L,0,0),0),
                         error=function(e){if(.legacy()){NULL}else{stop(e)}})
    if(is.null(sp.bin.temp)){return(old())}
    storage.mode(sp.bin.temp)=typeof(sp.bin[,1])
    sp.bin[,2]=sp.bin.temp
    sp.bin[,3]=as.numeric(factor(sp.bin.temp))
    node.table.new=as.matrix(table(sp.bin.temp))
    sp.core.new=data.frame(bin.united.id.old=rownames(node.table.new),bin.united.tax.num=node.table.new,stringsAsFactors=FALSE)
    rownames(sp.core.new)=1:nrow(sp.core.new)
    newbin.sp.id=unname(split(rownames(sp.bin),factor(sp.bin[,3],levels=1:nrow(sp.core.new))))
    pd.state.new=sapply(1:nrow(sp.core.new),
                        function(i)
                        {
                          newpdid=match(newbin.sp.id[[i]],pd.spname)
                          pd.temp=stats::as.dist(pd[newpdid,newpdid])
                          c(max(pd.temp),mean(pd.temp),stats::sd(pd.temp))
                        })
    sp.core.new=cbind(sp.core.new,t(matrix(pd.state.new,nrow=3,ncol=nrow(sp.core.new))))
    colnames(sp.core.new)[3:5]=c("bin.pd.max","bin.pd.mean","bin.pd.sd")
  }else{
    sp.core.new=NA
    newbin.sp.id=NA
  }
  
  list(sp.bin=sp.bin,bin.united.sp=newbin.sp.id,bin.strict.sp=bin.sp.id,
       state.strict=sp.core,state.united=sp.core.new)
}
