test_pca_contrast_math <- function() {
  library(scworkbench)
  f<-getFromNamespace('.repr_pca_delta','scwbRepresentation')
  W<-cbind(Z=c(1/sqrt(2),1/sqrt(2),0),A=c(0,0,1));rownames(W)<-c('g2','g10','g1')
  delta<-rbind(wellZ=c(4,-2,6),wellA=c(-2,8,0));colnames(delta)<-rownames(W)
  z<-f(delta[,c(3,1,2)],W[,c('A','Z')],1L)
  expected<-rbind(c(6,sqrt(2)),c(0,3*sqrt(2)));dimnames(expected)<-list(rownames(delta),c('A','Z'))
  stopifnot(max(abs(z$scores-expected))<1e-14,
    max(abs(z$reconstruction-rbind(c(1,1,6),c(3,3,0))))<1e-14)
  Q<-diag(3);dimnames(Q)<-list(rownames(W),c('PC10','PC2','PC1'))
  full<-f(delta[,c(3,1,2)],Q[,c(3,1,2)],1L)
  stopifnot(identical(full$reconstruction,delta),
    identical(colnames(full$scores),c('PC1','PC10','PC2')))
  e<-tryCatch(f(delta[,1:2],W,1L),error=identity);stopifnot(inherits(e,'error'))
  bad<-delta;bad[1,1]<-Inf
  stopifnot(inherits(tryCatch(f(bad,W,1L),error=identity),'error'))
  cat('PCA_CONTRAST_ORTHONORMAL_FULL_RANK_REORDERED_MATH_PASS\n');TRUE
}
