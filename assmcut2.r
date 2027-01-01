assmcut2<-function(ass.matrix,cutoff=NULL,id.const=NULL)
{
  am=as.matrix(ass.matrix)
  if(!is.null(rownames(ass.matrix)))
  {
    rownames(am)<-colnames(am)<-rownames(ass.matrix)
  }else{
    warning("ass.matrix has no rownames.")
    rownames(am)<-colnames(am)<-paste0("node",1:nrow(am))
  }
  if(!is.null(cutoff))
  {
    if(!is.null(id.const))
    {
      EPS <- sqrt(.Machine$double.eps)
      am.const=am[id.const]
      am.const[which(abs(am.const)<EPS)]=NA
    }
    am[abs(am)<cutoff]=NA
    if(!is.null(id.const)){am[id.const]=am.const}
  }
  old.diag=diag(am)
  diag(am)=NA
  id.rm=as.vector(which(colSums(!is.na(am))==0))
  diag(am)=old.diag
  if(length(id.rm)==nrow(am)) stop("All links are lower than cutoff.")
  if(length(id.rm)>0)
  {
    out=am[-id.rm,-id.rm,drop=FALSE]
  }else{out=am}
  out
}
