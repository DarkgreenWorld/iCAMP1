dist.bin.3col<-function(dist.bin,obj.name=NULL)
{
  # the shortcut is for matrices with the same names; v1.9.1 also stops here if there is only one bin
  same<-function(x){is.matrix(x) && is.double(x) && .plain(x,c("dim","dimnames")) && identical(dim(x),dim(dist.bin[[1]])) && identical(dimnames(x),dimnames(dist.bin[[1]]))}
  if(.legacy() && !(!missing(dist.bin) && .gate(identical(class(dist.bin),"list") && length(dist.bin)>1 && all(vapply(dist.bin,same,TRUE)) && nrow(dist.bin[[1]])>1 &&
                    nrow(dist.bin[[1]])==ncol(dist.bin[[1]]) && .std_names(rownames(dist.bin[[1]])) && .std_names(colnames(dist.bin[[1]])))))
  {
    return(.v191(.v191_dist.bin.3col(dist.bin=dist.bin,obj.name=obj.name)))
  }
  dist.3col<-function(dist)
  {
    dist=as.matrix(dist)
    rowname=rownames(dist)
    colname=colnames(dist)
    rown=row(dist)
    coln=col(dist)
    dist.v=as.vector(stats::as.dist(dist))
    rown.v=as.vector(stats::as.dist(rown))
    coln.v=as.vector(stats::as.dist(coln))
    res=data.frame(name1=rowname[rown.v],name2=colname[coln.v],dis=dist.v)
    res
  }
  first=dist.3col(dist.bin[[1]])
  if(.same_bins(dist.bin)){x=environment();return(.bins_3col(x,"dist.bin",obj.name))}
  if(length(dist.bin)>1)
  {
    n=nrow(as.matrix(dist.bin[[1]]))
    low=which(lower.tri(matrix(0,n,n)))
    val<-function(i)
    {
      m=as.matrix(dist.bin[[i]])
      if(nrow(m)==n & ncol(m)==n){as.vector(m[low])}else{as.vector(stats::as.dist(m))}
    }
    others=sapply(2:length(dist.bin),val)
    if(!.legacy()){others=matrix(others,nrow=length(low))} # a vector if there is only one pair of samples: v1.9.1 takes it as a column
    dist.3col=cbind(first,others)
  }else{dist.3col=first}
  colnames(dist.3col)[3:ncol(dist.3col)]<-paste0(paste(c(obj.name,"bin"),collapse = "."),1:length(dist.bin))
  dist.3col
}
