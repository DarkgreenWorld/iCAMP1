taxa.binphy.big.cm<-function(tree,comm=NULL,meta.group=NULL,meta.com=NULL,
                              meta.frequency=NULL,meta.ab=NULL,
                              pd.desc, pd.spname, pd.wd, 
                              outgroup.tip=NA,outgroup.rm=TRUE,
                              d.cut=NULL,ds=0.2,bin.size.limit=24,bin.size.limit.eachmeta=6,
                              nworker=4,d.cut.method=c("maxpd","maxdroot"))
{
  # version 20241222A
  requireNamespace("ape")
  requireNamespace("bigmemory")
  metas=metaset(comm = comm,meta.group = meta.group,meta.com = meta.com,meta.frequency = meta.frequency,meta.ab = meta.ab)
  if(is.null(metas$meta.spool)){meta.spool=list(Meta=tree$tip.label)}else{meta.spool=metas$meta.spool}
  
  pd=bigmemory::attach.big.matrix(dget(paste0(pd.wd,"/",pd.desc)))
  
  if(!is.na(outgroup.tip))
  {
    tree=ape::root(tree,outgroup = outgroup.tip,r=TRUE)
    if(outgroup.rm){tree=ape::drop.tip(tree,outgroup.tip)}
  }
  # as in v1.9.1, for unusual arguments and for all errors. seen: warnings given so far
  seen=character(0)
  old<-function(){.again(.v191(.v191_taxa.binphy.big.cm(tree=tree,comm=metas$comm,meta.group=metas$meta.group,meta.com=if(is.null(metas$comm)){metas$meta.com},meta.frequency=if(is.null(metas$comm) && !is.null(metas$meta.com)){NULL}else{metas$meta.frequency},
                         meta.ab=if(is.null(metas$comm) && !is.null(metas$meta.com)){NULL}else{metas$meta.ab},pd.desc=pd.desc,pd.spname=pd.spname,pd.wd=pd.wd,d.cut=d.cut0,ds=ds,bin.size.limit=bin.size.limit,
                         bin.size.limit.eachmeta=bin.size.limit.eachmeta,nworker=nworker,d.cut.method=d.cut.method)),seen)}
  d.cut0=d.cut;.icamp$memo_msg=NULL
  one<-function(x){is.null(x) || (.num1(x) && is.finite(x))}
  if(!.gate(.std_args(nworker=nworker,hosts=!is.null(d.cut)) && .std_tree(tree) && (!.legacy() || (.int1(bin.size.limit) && .num1(bin.size.limit.eachmeta) && one(d.cut) && one(ds) && (!is.null(d.cut) || !is.null(ds)) &&
      .one_of(d.cut.method,c("maxpd","maxdroot")) && .std_ids(pd.spname) && all(tree$tip.label %in% pd.spname) && nrow(pd)==ncol(pd) && nrow(pd)==length(pd.spname) &&
      !(tree$edge[1,1] %in% tree$edge[,2]) && length(tree$tip.label)>=bin.size.limit)))){return(old())}
  if(!ape::is.rooted(tree))
  {
    tree=midpoint.root.big(tree, pd.desc=pd.desc, pd.spname=pd.spname,pd.wd=pd.wd, nworker=nworker)$tree
  }
  if(!ape::is.rooted(tree)){stop("Failed to root the tree. Stop. ",date())}
  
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
  sp.core<-data.frame(matrix(nrow=nrow(node.table),ncol=6))
  colnames(sp.core)=c("bin.strict.id","bin.strict.taxa.num","bin.pd.max","bin.pd.mean","bin.pd.sd","bin.strict.taxa.num.metamin")
  
  sp.bin[,1]=node
  sp.core[,1]=as.integer(rownames(node.table)) #revised 20210626
  sp.core[,2]=node.table[,1] #revised 20210626
  
  bin.sp.id=unname(split(rownames(sp.bin),factor(sp.bin[,1],levels=sp.core[,1])))
  # known defect of v1.9.1: the whole table as names, so it stops with fewer than 6 strict bins
  if(.legacy()){names(bin.sp.id)=sp.core}else{names(bin.sp.id)=sp.core[,1]}
  # species of the tree (rows) in the pool of each metacommunity (columns)
  member=matrix(vapply(meta.spool,function(x){sp.name %in% x},logical(sp.num)),nrow=sp.num,dimnames=list(sp.name,NULL))
  metamin<-function(taxid)
  {
    meta.size=colSums(member[taxid,,drop=FALSE])
    withCallingHandlers(min(meta.size[meta.size>0]),warning=function(w){if(.legacy()){seen<<-c(seen,conditionMessage(w))}else{invokeRestart("muffleWarning")}})
  }
  pd.state=sapply(1:nrow(sp.core),
                  function(i)
                  {
                    if(length(bin.sp.id[[i]])==1){out=c(0,0,NA)}else{
                      pdid=match(bin.sp.id[[i]],pd.spname)
                      pd.temp=stats::as.dist(pd[pdid,pdid])
                      out=c(max(pd.temp),mean(pd.temp),stats::sd(pd.temp))
                    }
                    c(out,metamin(bin.sp.id[[i]]))
                  })
  sp.core[,3:6]=t(matrix(pd.state,nrow = 4,ncol=nrow(sp.core)))
  
  # move very small bins to the nearest good bin.
  bin.good=which(sp.core[,2]>=bin.size.limit & sp.core[,6]>=bin.size.limit.eachmeta)
  bin.small=which(sp.core[,2]<bin.size.limit | sp.core[,6]<bin.size.limit.eachmeta)
  
  bin.good.node=sp.core[,1][bin.good]
  bin.small.node=sp.core[,1][bin.small]
  sp.bin.temp=sp.bin[,1];names(sp.bin.temp)=rownames(sp.bin)
  
  if(length(bin.small)>0)
  {
    # v1.9.1 looks for the node of each good bin among the ancestors of its first species, and stops if the bin is this tip itself
    if(.legacy() && any(bin.good.node<=length(tree$tip.label))){return(old())}
    rootid=tree$edge[1,1]
    nodes=((length(tree$tip.label)+1):max(tree$edge));nodes=nodes[which(nodes!=rootid)]
    droot=tree.droot(tree,range = nodes,nworker)
    droot=droot[order(droot[,2],decreasing = TRUE),]
    drank.id=match(c(bin.good.node,bin.small.node),droot[,1])
    if(sum(!is.na(drank.id))==0){drank=as.integer(droot[,1])}else{drank=as.integer(droot[min(drank.id,na.rm = TRUE):nrow(droot),1])} #revised 20210626
    merged=tryCatch(.merge_bins_cpp(tree$edge,tree$edge.length,as.integer(sp.bin.temp),as.integer(bin.good.node),
                                    as.integer(bin.small.node),drank,as.integer(bin.size.limit),.legacy(),member+0L,bin.size.limit.eachmeta),
                    error=function(e){if(.legacy()){NULL}else{stop(e)}})
    if(is.null(merged)){return(old())}
    if(.legacy()){for(i in seq_len(attr(merged,"none"))){min(numeric(0))}} # the warning of v1.9.1 for each bin without any species of a pool
    sp.bin.temp[]=as.vector(merged)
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
                          c(max(pd.temp),mean(pd.temp),stats::sd(pd.temp),metamin(newbin.sp.id[[i]]))
                        })
    sp.core.new=cbind(sp.core.new,t(matrix(pd.state.new,nrow=4,ncol=nrow(sp.core.new))))
    colnames(sp.core.new)[3:6]=c("bin.pd.max","bin.pd.mean","bin.pd.sd","bin.united.tax.num.metamin")
  }else{
    sp.core.new=NA
    newbin.sp.id=NA
  }
  
  list(sp.bin=sp.bin,bin.united.sp=newbin.sp.id,bin.strict.sp=bin.sp.id,
       state.strict=sp.core,state.united=sp.core.new,tree=tree)
}