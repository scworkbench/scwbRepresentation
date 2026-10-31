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

# Public candidate lifecycle reuses the tiny retained fit prepared in the report.
test_pca_contrast_retained <- function(root) {
 library(scworkbench);wb_operation_pack_load('scwbRepresentation')
 b<-wb_open_bundle(file.path(root,'fit_bundle'));on.exit(try(wb_close_bundle(b),silent=TRUE))
 fixture<-readRDS(file.path(root,'fit_inputs.rds'));d<-fixture$contrasts
 # Deliberately reorder table rows/features without changing keyed observations.
 d<-d[c(7,2,9,4,1,10,6,3,8,5),]
 contrasts<-wb_prim_obs_table(d,table_type='feature_contrasts')
 common<-list(contrasts=contrasts,loadings=wb_ref_artifact(fixture$ids$loadings,'loadings'),
   fit_summary=wb_ref_artifact(fixture$ids$summary,'fit_summary'),components=c('PC2','PC1'),chunk_size=1L)
 inventory<-function()list(art=wb_art_list(b)$artifact_id,spaces=wb_spaces(b)$space_id)
 reject<-function(inputs,phrase=NULL,session=wb_session_new()){
  before<-inventory();e<-tryCatch(wb_session_run_op(session,b,'scwbrepresentation::pca_contrast_project',inputs=inputs),error=identity)
  stopifnot(inherits(e,'error'),identical(before,inventory()))
  if(!is.null(phrase))stopifnot(grepl(phrase,conditionMessage(e),fixed=TRUE))
  cat('EXPECTED_REJECTION:',conditionMessage(e),'\n')
 }
 # Strict retained policies reject equal owned substitutions without a proof opt-out.
 bad<-common;bad$loadings<-fixture$fit$outputs$loadings;reject(bad)
 bad<-common;bad$mode<-'absolute';reject(bad)
 bad<-common;bad$components<-c('PC99','PC1');reject(bad,'components are absent')
 bad<-common;bad$contrasts<-wb_prim_obs_table(transform(d,feature=ifelse(feature=='constant','other',feature)))
 reject(bad,'including constant features')
 bad<-common;bad$contrasts<-wb_prim_obs_table(d[-1,]);reject(bad,'unique and complete')
 scaled<-wb_session_run_op(wb_session_new(),b,'scwbrepresentation::pca_fit',inputs=list(
  matrix='expression',feature_ids=rownames(fixture$source),n_components=2L,center=TRUE,scale=TRUE,
  backend='prcomp',seed=1L,space_id_out='scaled_pca',max_dense_gb=1,chunk_size=2L,min_cells=3L))
 bad<-common;bad$loadings<-wb_ref_run(scaled$run$run_id,'loadings');bad$fit_summary<-wb_ref_run(scaled$run$run_id,'fit_summary')
 reject(bad,session=scaled$session) # No strict proof claim for staged PCA refs.
 ps<-wb_session_promote_current(b,scaled$session,outputs=c('loadings','fit_summary','variance'))
 stopifnot(all(ps$promoted$status=='ok'))
 output_ids<-function(run_id){o<-wb_prov_run_details(b,run_id)$outputs;setNames(o$artifact_id,o$output_name)}
 si<-output_ids(scaled$run$run_id)
 bad<-common;bad$fit_summary<-wb_ref_artifact(si[['fit_summary']],'fit_summary');reject(bad,'same verified producer occurrence')
 bad$loadings<-wb_ref_artifact(si[['loadings']],'loadings');reject(bad,'Only centered, unscaled')
 run<-wb_session_run_op(wb_session_new(),b,'scwbrepresentation::pca_contrast_project',inputs=common)
 W<-matrix(fixture$fit$outputs$loadings$table$loading,5,2,dimnames=list(rownames(fixture$source),c('PC1','PC2')))
 stopifnot(all(W['constant',]==0))
 delta<-matrix(fixture$contrasts$value,2,5,dimnames=list(unique(fixture$contrasts$observation),rownames(W)))
 observations<-unique(d$observation);chosen<-W[,c('PC2','PC1'),drop=FALSE]
 expected_scores<-delta[observations,,drop=FALSE]%*%chosen
 expected_reconstruction<-expected_scores%*%t(chosen)
 check<-function(primitive,expected,key){t<-primitive$table
  for(i in seq_len(nrow(t)))stopifnot(abs(t$value[i]-expected[t$observation[i],t[[key]][i]])<1e-12)}
 check(run$run$outputs$scores,expected_scores,'component');check(run$run$outputs$reconstruction,expected_reconstruction,'feature')
 stopifnot(identical(unique(run$run$outputs$scores$table$component),c('PC2','PC1')),
  all(run$run$outputs$reconstruction$table$value[run$run$outputs$reconstruction$table$feature=='constant']==0),
  run$run$outputs$summary$table$fit_run_id==fixture$fit$run_id)
 # Numerical oracle for unchanged actual PCA science (not historical HDF5 byte oracle).
 keep<-apply(t(fixture$source),2,stats::var)>0
 direct<-stats::prcomp(t(fixture$source)[,keep,drop=FALSE],rank.=2,center=TRUE,scale.=FALSE)
 stopifnot(max(abs(W[keep,]-direct$rotation[,1:2]))<1e-12)
 next_inputs<-common;next_inputs$contrasts<-wb_ref_run(run$run$run_id,'reconstruction')
 child<-wb_session_run_op(run$session,b,'scwbrepresentation::pca_contrast_project',inputs=next_inputs)
 check(child$run$outputs$reconstruction,expected_reconstruction,'feature')
 stopifnot(run$run$run_id%in%child$run$inputs$parents)
 p<-wb_session_promote_current(b,run$session,outputs=c('scores','reconstruction','summary'))
 stopifnot(all(p$promoted$status=='ok'))
 cp<-wb_session_promote_current(b,child$session,outputs=c('scores','reconstruction','summary'))
 stopifnot(all(cp$promoted$status%in%c('ok','skipped')))
 ci<-output_ids(child$run$run_id);next_inputs$contrasts<-wb_ref_artifact(ci[['reconstruction']],'reconstruction')
 fresh<-wb_session_run_op(wb_session_new(),b,'scwbrepresentation::pca_contrast_project',inputs=next_inputs)
 check(fresh$run$outputs$reconstruction,expected_reconstruction,'feature')
 fp<-wb_session_promote_current(b,fresh$session,outputs=c('scores','reconstruction','summary'))
 stopifnot(all(fp$promoted$status=='ok'))
 fi<-output_ids(fresh$run$run_id)
 saveRDS(list(source=fixture$source,fit=fixture$fit$run_id,loadings_id=fixture$ids$loadings,
  summary_id=fixture$ids$summary,projection=run$run$run_id,child=child$run$run_id,
  fresh=fresh$run$run_id,fresh_ids=fi,W=W,scores=expected_scores,reconstruction=expected_reconstruction),file.path(root,'expected.rds'))
 for(s in list(scaled$session,run$session,child$session,fresh$session))invisible(wb_session_discard(s))
 stopifnot(isTRUE(wb_finalize_recipient_bundle(b)$ready));wb_close_bundle(b)
 fs::dir_copy(file.path(root,'fit_bundle'),file.path(root,'relocated'))
 cat('RETAINED_STRICT_PCA_STAGED_CHAIN_FRESH_REUSE_PASS\n');TRUE
}
