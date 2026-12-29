pdist.big<-function(tree,wd=getwd(),tree.asbig=FALSE,output=FALSE,
                    nworker=4,nworker.pd=nworker,memory.G=50,time.count=FALSE,
                    treepath.file="path.rda", pd.spname.file="pd.taxon.name.csv",
                    pd.backingfile="pd.bin", pd.desc.file="pd.desc",
                    tree.backingfile="treeinfo.bin", tree.desc.file="treeinfo.desc")
{
  t1=Sys.time()
  old=function(){.v191_pdist.big(tree=tree,wd=wd,tree.asbig=tree.asbig,output=output,nworker=nworker,nworker.pd=nworker.pd,memory.G=memory.G,
                           time.count=time.count,treepath.file=treepath.file,pd.spname.file=pd.spname.file,pd.backingfile=pd.backingfile,
                           pd.desc.file=pd.desc.file,tree.backingfile=tree.backingfile,tree.desc.file=tree.desc.file)}
  if(missing(tree) || !.gate(.std_args(list(tree.asbig,output,time.count),list(memory.G),1,nworker) && .std_args(nworker=nworker.pd) && (!.legacy() || .str1(wd)) &&
       (!.legacy() || (.str1(tree.backingfile) && .str1(tree.desc.file))) &&
       .std_files(c(list(treepath.file,pd.spname.file,pd.backingfile,pd.desc.file),if(tree.asbig){list(tree.backingfile,tree.desc.file)})) && .std_tree(tree)))
  {
    return(.v191(old()))
  }
  .memory_limit(memory.G)
  filenames=c(tree.backingfile,tree.desc.file,pd.backingfile,pd.desc.file,pd.spname.file)
  if(file.exists(wd))
  {
    files.wd=list.files(path=wd,full.names = FALSE)
    file.error=filenames[filenames %in% files.wd]
    if(length(file.error)==0){file.error=filenames[file.exists(file.path(wd,filenames)) & !(filenames %in% list.files(wd,all.files = TRUE))];if(.legacy() && length(file.error)>0){return(.again(old()))}} # not the same case
    if(length(file.error)>0) stop("The work directory (wd) you assigned has already had some files: ",paste(file.error,collapse = ", "),". \n Please change a wd. You may need to delete the old files to save space. ",date())
  }else{dir.create(path = wd)}
  wd.len=nchar(normalizePath(wd,mustWork = FALSE))+1
  if(.legacy() && wd.len+max(nchar(c(treepath.file,filenames)))>259){return(.again(old()))} # too long for Windows
  # The descriptor gets its name when the matrix is complete, so that an unfinished matrix is never taken
  # for a finished one. If the run is interrupted, the files it has made (and only these) are removed.
  done=FALSE;pd.big=NULL;tree.info=NULL;made=character(0)
  make=function(f){if(!file.exists(file.path(wd,f))){made<<-c(made,f)};f}
  on.exit(if(!done){pd.big=NULL;tree.info=NULL;gc();f=file.path(wd,made);file.remove(f[file.exists(f)])},add=TRUE)
  pd.part=basename(tempfile("pdist.",tmpdir=wd,fileext=".part"))
  if(wd.len+nchar(pd.part)>259){pd.part=pd.desc.file}
  if(tree.asbig)
  {
    message("Now saving tree informaiton as big matrix file. ",date())
    tree.info=bigmemory::big.matrix(nrow=length(tree$edge.length),ncol=3,type = "double",
                                    backingfile = make(tree.backingfile),backingpath = wd,
                                    descriptorfile = make(tree.desc.file),shared = TRUE)
    tree.info[]=cbind(tree$edge,tree$edge.length)
  }
  tip.num=.n_tip(tree)
  message("Now computing path. begin at ", date(),".")
  if(tree.asbig){storage.mode(tree$edge)="double";storage.mode(tree$edge.length)="double"} # as read from the big matrix
  path=.tree_path(tree,seq_len(tip.num),0L)
  save(path,file = paste0(wd,"/",make(treepath.file)))
  message("Now setting big matrix file on the disk. ",date())
  pd.big=bigmemory::big.matrix(nrow = tip.num,ncol = tip.num, type="double",
                               backingfile = make(pd.backingfile), backingpath = wd,
                               descriptorfile = make(pd.part),shared = TRUE)
  utils::write.csv(data.frame(taxon.name=tree$tip.label),file=paste0(wd,"/",make(pd.spname.file)))
  message("Now computing pdist. begin at ", date(),".")
  .pdist_big_cpp(tree$edge,tree$edge.length,tip.num,pd.big@address,.nthread(nworker.pd))
  bigmemory::flush(pd.big)
  if(pd.part!=pd.desc.file && !.rename(file.path(wd,pd.part),file.path(wd,make(pd.desc.file)))){stop("The file ",pd.desc.file," can not be written in ",wd,". ",date())}
  done=TRUE
  
  if(output)
  {
    pdist<-bigmemory::attach.big.matrix(dget(paste0(wd,"/",pd.desc.file)))
    output=pdist[]
    rownames(output)=tree$tip.label
    colnames(output)=tree$tip.label
  }else{
    output=list(tip.label=tree$tip.label,pd.wd=wd,pd.file=pd.desc.file,pd.name.file=pd.spname.file)
  }
  
  if(time.count){t2=format(Sys.time()-t1);message("----Phylogenetic distance calculation costed ",t2," in total----")}
  output
}
