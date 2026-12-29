qp.bin.js<-function(sig.phy.bin=NULL, sig.phy2.bin=NULL, sig.tax.bin=NULL, bin.weight,
                    sig.phy.cut=1.96, sig.phy2.cut=1.96, sig.tax.cut=0.95, check.name=FALSE)
{
  # v20200728 change bNTI.bin=NULL,bNRI.bin=NULL,RC.bin=NULL to sig.phy.bin sig.tax.bin
  if(check.name)
  {
    aslist<-function(a){if(is.null(a)){NULL}else{out=list(a);names(out)=deparse(substitute(a));out}}
    sampc=iCAMP::match.2col(check.list = c(aslist(sig.phy.bin),aslist(sig.phy2.bin),aslist(sig.tax.bin),aslist(bin.weight)))
    if(!is.null(sig.phy.bin)){sig.phy.bin=sampc$sig.phy.bin}
    if(!is.null(sig.phy2.bin)){sig.phy2.bin=sampc$sig.phy2.bin}
    if(!is.null(sig.tax.bin)){sig.tax.bin=sampc$sig.tax.bin}
    bin.weight=sampc$bin.weight
  }
  
  # tables of numbers, all of the same size, no weight is NA; others as in v1.9.1
  std<-function(x){identical(class(x),"data.frame") && identical(dim(x),dim(bin.weight)) && all(vapply(x[-(1:2)],function(v){is.numeric(v) && .plain(v)},TRUE))}
  if(.legacy() && !(!missing(bin.weight) && .gate(is.data.frame(bin.weight) && nrow(bin.weight)>0 && ncol(bin.weight)>2 && std(bin.weight) && !anyNA(bin.weight[-(1:2)]) && !is.null(sig.tax.bin) && std(sig.tax.bin) &&
                    (is.null(sig.phy.bin) || std(sig.phy.bin)) && (is.null(sig.phy2.bin) || std(sig.phy2.bin)) && .num1(sig.phy.cut) && .num1(sig.phy2.cut) && .num1(sig.tax.cut))))
  {
    return(.v191(.v191_qp.bin.js(sig.phy.bin=sig.phy.bin,sig.phy2.bin=sig.phy2.bin,sig.tax.bin=sig.tax.bin,bin.weight=bin.weight,
                           sig.phy.cut=sig.phy.cut,sig.phy2.cut=sig.phy2.cut,sig.tax.cut=sig.tax.cut,check.name=FALSE)))
  }
  
  res=data.frame(matrix(0,nrow = nrow(bin.weight),ncol = 7))
  colnames(res)=c("sample1","sample2","Heterogeneous.Selection","Homogeneous.Selection",
                  "Dispersal.Limitation","Homogenizing.Dispersal","Drift.and.Others")
  res[,1:2]=bin.weight[,1:2]
  # all sample pairs (rows) at once; a sum over the bins of each row runs in the same order as before
  # (in blocks of rows, if all tables have the same size and each threshold is one number: a copy of each table would need much memory;
  #  the arguments are evaluated in the same order as without blocks)
  n=nrow(bin.weight);first<-function(xx){as.matrix({force(xx);0});TRUE}
  same=is.data.frame(bin.weight) && n>0 && ncol(bin.weight)>2 && std(bin.weight) && (is.null(sig.phy.bin) || std(sig.phy.bin)) && (is.null(sig.phy2.bin) || std(sig.phy2.bin)) &&
    first(sig.tax.bin) && std(sig.tax.bin) && .num1(sig.phy.cut) && .num1(sig.phy2.cut) && .num1(sig.tax.cut)
  size=getOption("iCAMP.debug.block");if(is.null(size)){size=max(1,floor(2^21/ncol(bin.weight)))}
  for(rows in if(same){split(seq_len(n),(seq_len(n)-1)%/%size)}else{list(NULL)}){
  mat<-function(xx){if(is.null(rows)){as.matrix(xx[,3:ncol(xx),drop=FALSE])}else{matrix(unlist(lapply(unclass(xx)[3:ncol(xx)],function(v){v[rows]}),use.names=FALSE),nrow=length(rows))}}
  to=if(is.null(rows)){seq_len(n)}else{rows}
  w=mat(bin.weight)
  zero=array(0,dim=dim(w))
  phy=if(is.null(sig.phy.bin)){zero}else{mat(sig.phy.bin)}
  phy2=if(is.null(sig.phy2.bin)){zero}else{mat(sig.phy2.bin)}
  tax=mat(sig.tax.bin)
  total=rowSums(w)
  part<-function(id){x=w;x[which(!id)]=0;x[which(is.na(id))]=NA;unname(rowSums(x)/total)}
  weak=(abs(phy)<=sig.phy.cut)&(abs(phy2)<=sig.phy2.cut)
  res[to,3]=part(phy>sig.phy.cut | phy2>sig.phy2.cut)
  res[to,4]=part(phy<(-sig.phy.cut) | phy2<(-sig.phy2.cut))
  res[to,5]=part(weak&(tax>sig.tax.cut))
  res[to,6]=part(weak&(tax<(-sig.tax.cut)))
  res[to,7]=part(weak&(abs(tax)<=sig.tax.cut))
  }
  res
}
