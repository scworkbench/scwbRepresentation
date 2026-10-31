# This contract accepts retained PCA sibling artifacts, not anonymous loadings.
.repr_pca_association <- function(loadings, summary, left, right) {
  .repr_assert(identical(left$status,'verified') && identical(right$status,'verified'),
    'PCA contrast projection requires verified retained fit artifacts.')
  .repr_assert(!is.null(left$producer_occurrence) && !is.null(left$source_scope_identity) &&
    identical(left$producer_occurrence,right$producer_occurrence) &&
    identical(left$source_scope_identity,right$source_scope_identity) &&
    identical(left$output_role,'loadings') && identical(right$output_role,'fit_summary'),
    'Loadings and fit_summary must share the same verified producer occurrence and invocation scope.')
  .repr_assert(identical(loadings$kind,'feature_table') &&
    identical(loadings$table_type,'pca_loadings') && identical(summary$kind,'obs_table') &&
    identical(summary$table_type,'pca_fit_summary'), 'Expected PCA loadings and fit summary table contracts.')
  s <- summary$table; w <- loadings$table
  required <- c('matrix_id','space_id','n_features_input','n_components','center','scale')
  .repr_assert(nrow(s)==1L && all(required %in% names(s)), 'PCA fit summary is incomplete.')
  .repr_assert(isTRUE(s$center[[1]]) && identical(s$scale[[1]],FALSE),
    'Only centered, unscaled PCA contrast projection is supported.')
  .repr_assert(all(c('feature_id','PC','component','loading','matrix_id','space_id') %in% names(w)),
    'PCA loading columns are incomplete.')
  .repr_assert(nrow(w)>0L && is.numeric(w$loading) && all(is.finite(w$loading)) &&
    !anyNA(w$feature_id) && !anyNA(w$PC) && all(nzchar(w$feature_id)) && all(nzchar(w$PC)),
    'PCA loadings require finite numeric values and nonempty feature/component identities.')
  .repr_assert(all(w$matrix_id==s$matrix_id[[1]]) && all(w$space_id==s$space_id[[1]]) &&
    identical(loadings$meta$matrix_id,s$matrix_id[[1]]) &&
    identical(loadings$meta$space_id,s$space_id[[1]]) &&
    identical(summary$meta$matrix_id,s$matrix_id[[1]]) &&
    identical(summary$meta$space_id,s$space_id[[1]]), 'PCA matrix/space association differs.')
  .repr_assert(is.numeric(w$component) && all(is.finite(w$component)) &&
    all(w$component==as.integer(w$component)) && all(w$component>=1),
    'PCA component indices must be positive integers.')
  features <- unique(as.character(w$feature_id)); indices <- sort(unique(w$component))
  .repr_assert(length(features)==s$n_features_input[[1]] &&
    identical(as.integer(indices),seq_len(s$n_components[[1]])) &&
    !anyDuplicated(w[c('feature_id','component')]) &&
    nrow(w)==length(features)*length(indices), 'PCA loading feature/component axis is incomplete or duplicated.')
  labels <- vapply(indices,function(i) {
    label <- unique(as.character(w$PC[w$component==i]))
    .repr_assert(length(label)==1L,'PCA component label/index association differs.')
    label
  },character(1))
  .repr_assert(!anyDuplicated(labels),'PCA component labels must be unique.')
  W <- matrix(0,length(features),length(indices),dimnames=list(features,labels))
  W[cbind(match(w$feature_id,features),match(w$component,indices))] <- w$loading
  # Orthonormality checks only the small component-by-component Gram matrix.
  .repr_assert(max(abs(crossprod(W)-diag(ncol(W))))<=1e-7,
    'Retained PCA loading columns must be orthonormal.')
  facts <- function(ref) Filter(function(x) identical(x$kind,'space') &&
    identical(x$source_id,s$space_id[[1]]),ref$source_associations)
  lf <- facts(left); rf <- facts(right)
  .repr_assert(length(lf)==1L && length(rf)==1L &&
    identical(lf[[1]]$status,'current') && identical(rf[[1]]$status,'current') &&
    identical(lf[[1]]$source_content_identity,lf[[1]]$current_content_identity) &&
    identical(rf[[1]]$source_content_identity,rf[[1]]$current_content_identity) &&
    identical(lf[[1]]$source_content_identity,rf[[1]]$source_content_identity),
    'The actual fitted space association must remain current and identical for both artifacts.')
  .repr_assert(!is.null(left$producer_occurrence$source_run_id) &&
    !is.null(left$producer_occurrence$source_snapshot_id),'Verified producer occurrence fields are unavailable.')
  list(W=W,component_index=indices,source_run_id=left$producer_occurrence$source_run_id,
    source_snapshot_id=left$producer_occurrence$source_snapshot_id,
    source_run_identity=left$source_run_identity,
    loadings_artifact_id=left$artifact_id,summary_artifact_id=right$artifact_id,
    matrix_id=s$matrix_id[[1]],space_id=s$space_id[[1]])
}

.repr_pca_delta <- function(delta,W,chunk_size) {
  .repr_assert(is.matrix(delta) && is.numeric(delta) && all(is.finite(delta)) &&
    !is.null(colnames(delta)) && !anyDuplicated(colnames(delta)) &&
    setequal(colnames(delta),rownames(W)), 'Contrast feature axis must exactly match the full fitted loading axis.')
  delta <- delta[,rownames(W),drop=FALSE]
  scores <- matrix(0,nrow(delta),ncol(W),dimnames=list(rownames(delta),colnames(W)))
  reconstruction <- matrix(0,nrow(delta),nrow(W),dimnames=list(rownames(delta),rownames(W)))
  for(part in scworkbench::wb_partition_axis(as.character(seq_len(nrow(delta))),chunk_size)) {
    part <- as.integer(part)
    z <- delta[part,,drop=FALSE] %*% W
    scores[part,] <- z
    reconstruction[part,] <- z %*% t(W)
  }
  .repr_assert(all(is.finite(scores)) && all(is.finite(reconstruction)),
    'PCA contrast multiplication produced nonfinite values.')
  list(scores=scores,reconstruction=reconstruction)
}

.run_pca_contrast_project <- function(readers,writers,params,context) {
  .repr_assert(identical(context$cell_axis_policy,'none') || is.null(context$effective_cells) || length(context$effective_cells)==0L,'PCA contrasts require no effective cell axis.')
  .repr_assert(identical(params$mode,'centered_unscaled_contrast'), 'Unsupported PCA projection mode.')
  loadings <- readers$loadings(); summary <- readers$fit_summary()
  fit <- .repr_pca_association(loadings,summary,context$inputs$loadings$reference,
    context$inputs$fit_summary$reference)
  columns <- unlist(params[c('feature_col','observation_col','value_col')],use.names=FALSE)
  d <- readers$contrasts()$table
  .repr_assert(length(columns)==3L && !anyDuplicated(columns) && all(columns %in% names(d)),
    'Contrast feature/observation/value columns must exist and be distinct.')
  feature <- as.character(d[[columns[1]]]); observation <- as.character(d[[columns[2]]]); value <- d[[columns[3]]]
  .repr_assert(nrow(d)>0L && !anyNA(feature) && !anyNA(observation) &&
    all(nzchar(feature)) && all(nzchar(observation)) && is.numeric(value) && all(is.finite(value)),
    'Contrasts require nonempty identities and finite numeric values.')
  features <- unique(feature); observations <- unique(observation)
  .repr_assert(!anyDuplicated(data.frame(feature,observation)) &&
    nrow(d)==length(features)*length(observations), 'Contrast feature-observation rows must be unique and complete.')
  .repr_assert(setequal(features,rownames(fit$W)),
    'Contrast feature axis must exactly match the full fitted loading axis, including constant features.')
  W <- fit$W; components <- params$components
  if(!is.null(components)) {
    components <- as.character(unlist(components,use.names=FALSE))
    .repr_assert(length(components)>0L && !anyDuplicated(components) && all(components %in% colnames(W)),
      'Requested PCA components are absent or duplicated.')
    W <- W[,components,drop=FALSE]
  }
  delta <- matrix(0,length(observations),length(features),dimnames=list(observations,features))
  delta[cbind(match(observation,observations),match(feature,features))] <- value
  result <- .repr_pca_delta(delta,W,params$chunk_size)
  meta <- list(mode=params$mode,fit_run_id=fit$source_run_id,fit_snapshot_id=fit$source_snapshot_id,
    fit_run_identity=fit$source_run_identity,loadings_artifact_id=fit$loadings_artifact_id,
    fit_summary_artifact_id=fit$summary_artifact_id,matrix_id=fit$matrix_id,space_id=fit$space_id,
    features=rownames(W),components=colnames(W),center_cancels=TRUE,scale_applied=FALSE)
  score_table <- data.frame(component=rep(colnames(W),each=length(observations)),
    component_index=rep(fit$component_index[match(colnames(W),colnames(fit$W))],each=length(observations)),
    observation=rep(observations,times=ncol(W)),value=as.numeric(result$scores),stringsAsFactors=FALSE)
  reconstruction <- data.frame(feature=rep(rownames(W),each=length(observations)),
    observation=rep(observations,times=nrow(W)),value=as.numeric(result$reconstruction),stringsAsFactors=FALSE)
  writers$write_terminal_primitive('scores',scworkbench::wb_prim_obs_table(score_table,
    table_type='pca_contrast_scores',entity_kind='component_observation',meta=meta))
  writers$write_terminal_primitive('reconstruction',scworkbench::wb_prim_obs_table(reconstruction,
    table_type='pca_reconstructed_contrasts',entity_kind='feature_observation',meta=meta))
  info <- data.frame(fit_run_id=fit$source_run_id,fit_snapshot_id=fit$source_snapshot_id,
    loadings_artifact_id=fit$loadings_artifact_id,fit_summary_artifact_id=fit$summary_artifact_id,
    matrix_id=fit$matrix_id,space_id=fit$space_id,n_features=nrow(W),n_components=ncol(W),
    n_observations=length(observations),chunk_size=params$chunk_size,
    max_arithmetic_block_elements=min(params$chunk_size,length(observations))*(2*nrow(W)+ncol(W)),
    mode=params$mode,center_cancels=TRUE,scale_applied=FALSE,stringsAsFactors=FALSE)
  writers$write_terminal_primitive('summary',scworkbench::wb_prim_obs_table(info,
    table_type='pca_contrast_summary',entity_kind='fit',meta=meta))
  invisible(list(status='ok'))
}
