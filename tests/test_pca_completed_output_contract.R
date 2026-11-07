# Method-level contract; core authority is tested by native completed producers.
test_representation_pca_completed_output_contract <- function() {
  f <- getFromNamespace('.run_pca_contrast_project', 'scwbRepresentation')
  meta <- list(matrix_id='counts',space_id='fit')
  loadings <- scworkbench::wb_prim_feature_table(data.frame(
    feature_id=rep(c('g1','g2'),2L),PC=rep(c('PC1','PC2'),each=2L),
    component=rep(1:2,each=2L),loading=as.double(c(1,0,0,1)),
    matrix_id='counts',space_id='fit'),'pca_loadings',meta=meta)
  summary <- scworkbench::wb_prim_obs_table(data.frame(matrix_id='counts',space_id='fit',
    n_features_input=2L,n_components=2L,center=TRUE,scale=FALSE),'pca_fit_summary','fit',meta=meta)
  reference <- list(status='verified_staged',producer_occurrence=list(
    source_run_id='test_run',source_transition_id='test_transition'),
    source_scope_identity=list(sha256='test_scope'),source_receipt_identity=list(sha256='test_receipt'),
    source_associations=list(list(kind='space',source_id='fit',status='current',
      source_content_identity=list(sha256='test_content'),current_content_identity=list(sha256='test_content'))))
  left <- right <- reference;left$output_role <- 'loadings';right$output_role <- 'fit_summary'
  context <- list(cell_axis_policy='none',inputs=list(loadings=list(reference=left),fit_summary=list(reference=right)))
  contrasts <- scworkbench::wb_prim_obs_table(data.frame(feature=rep(c('g1','g2'),2),
    observation=rep(c('x','y'),each=2),value=as.double(1:4)))
  run <- function(ctx=context,w=loadings,s=summary) {
    outputs <- list()
    f(list(loadings=function()w,fit_summary=function()s,contrasts=function()contrasts),
      list(write_terminal_primitive=function(name,value)outputs[[name]]<<-value),
      list(mode='centered_unscaled_contrast',feature_col='feature',observation_col='observation',
        value_col='value',components=NULL,chunk_size=1L),ctx)
    outputs
  }
  outputs <- run()
  stopifnot(identical(outputs$scores$table$value,c(1,3,2,4)),
    identical(outputs$reconstruction$table$value,c(1,3,2,4)))
  forbidden <- c('fit_run_id','fit_snapshot_id','fit_run_identity','loadings_artifact_id','fit_summary_artifact_id')
  for (output in outputs) stopifnot(!any(forbidden %in% names(output$meta)),
    identical(output$meta$matrix_id,'counts'),identical(output$meta$space_id,'fit'),
    identical(output$meta$components,c('PC1','PC2')),isTRUE(output$meta$center_cancels),
    identical(output$meta$scale_applied,FALSE))
  stopifnot(!any(forbidden %in% names(outputs$summary$table)))
  reject <- function(expr)stopifnot(inherits(tryCatch({force(expr);NULL},error=identity),'error'))
  bad <- context;bad$inputs$fit_summary$reference$producer_occurrence$source_run_id <- 'other'
  reject(run(bad))
  bad <- context;bad$inputs$fit_summary$reference$source_scope_identity <- list(sha256='other')
  reject(run(bad))
  bad <- context;bad$inputs$fit_summary$reference$output_role <- 'loadings';reject(run(bad))
  bad <- context;bad$inputs$loadings$reference$source_associations[[1L]]$current_content_identity <- list(sha256='other')
  reject(run(bad))
  bad <- summary;bad$table$scale <- TRUE;reject(run(s=bad))
  bad <- loadings;bad$table$loading[1L] <- 2;reject(run(w=bad))
  bad <- loadings;bad$table$PC[1L] <- 'foreign';reject(run(w=bad))
  cat('PCA_COMPLETED_OUTPUT_CONTRACT_AND_METHOD_GUARDS_PASS\n');TRUE
}
