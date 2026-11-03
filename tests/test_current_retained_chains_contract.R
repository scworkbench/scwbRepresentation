test_representation_pca_retained_staged_fresh <- function() {
  f<-representation_matrix_fixture();b<-f$bundle;on.exit(representation_close_fixture(f))
  chosen<-c('g3','constant','g10','g1','g2','g5');cells<-f$cells[c(4,2,7,1,9,3,8,5)]
  selection<-wb_prim_feature_table(data.frame(feature_id=chosen,selected=TRUE),table_type='selected_features',meta=list(matrix_id='RNA'))
  fit<-representation_run(b,'pca_fit',list(matrix='RNA',features=selection,cell_ids=cells,n_components=2L,backend='prcomp',center=TRUE,scale=FALSE,chunk_size=2L,space_id_out='pca'))
  stopifnot(identical(fit$run$params$feature_ids,as.list(chosen)),identical(fit$run$outputs$loadings$table$feature_id,rep(chosen,2)))
  p<-representation_promote(b,fit,'fit_summary')
  artifact<-function(output)p$promoted$artifact_id[p$promoted$run_id==fit$run$run_id&p$promoted$output==output][[1L]]
  load_id<-artifact('loadings');summary_id<-artifact('fit_summary')
  native_space<-representation_space_values(b,'pca');stopifnot(identical(rownames(native_space),cells),identical(colnames(native_space),c('PC1','PC2')))
  W<-matrix(fit$run$outputs$loadings$table$loading,length(chosen),2,dimnames=list(chosen,c('PC1','PC2')))
  stopifnot(all(W['constant',]==0),max(abs(crossprod(W)-diag(2)))<1e-12)
  delta<-rbind(wellZ=c(1,-2,3,4,-1,2),wellA=c(-3,1,0,2,5,-4));colnames(delta)<-chosen
  d<-data.frame(feature=rep(chosen,each=2),observation=rep(rownames(delta),length(chosen)),value=as.numeric(delta),stringsAsFactors=FALSE)
  common<-list(loadings=wb_ref_artifact(load_id,'loadings'),fit_summary=wb_ref_artifact(summary_id,'fit_summary'),components=c('PC2','PC1'),chunk_size=1L)
  r<-representation_run(b,'pca_contrast_project',c(common,list(contrasts=wb_prim_obs_table(d,table_type='feature_contrasts'))))
  scores<-delta%*%W[,c('PC2','PC1')];reconstructed<-scores%*%t(W[,c('PC2','PC1')])
  check<-function(run){z<-run$outputs$scores$table;rec<-run$outputs$reconstruction$table
    stopifnot(identical(unique(z$component),c('PC2','PC1')))
    for(i in seq_len(nrow(rec)))stopifnot(abs(rec$value[i]-reconstructed[rec$observation[i],rec$feature[i]])<1e-12)
    stopifnot(all(rec$value[rec$feature=='constant']==0))
  }
  check(r$run)
  child<-representation_run(b,'pca_contrast_project',c(common,list(contrasts=wb_ref_run(r$run$run_id,'reconstruction'))),session=r$session)
  check(child$run);stopifnot(r$run$run_id%in%child$run$inputs$parents)
  cp<-representation_promote(b,child)
  id<-cp$promoted$artifact_id[cp$promoted$run_id==child$run$run_id&cp$promoted$output=='reconstruction'][[1L]]
  fresh<-representation_run(b,'pca_contrast_project',c(common,list(contrasts=wb_ref_artifact(id,'reconstruction'))))
  check(fresh$run);representation_promote(b,fresh)
  if(f$keep)saveRDS(list(fit_run=fit$run$run_id,parent_run=r$run$run_id,child_run=child$run$run_id,fresh_run=fresh$run$run_id,loadings_id=load_id,summary_id=summary_id,W=W,expected_scores=scores,expected_reconstruction=reconstructed,source=f$values,selected_cells=cells,selected_features=chosen),paste0(f$root,'-expected.rds'))
  for(s in list(fit$session,r$session,child$session,fresh$session))try(wb_session_discard(s),silent=TRUE)
  TRUE
}

test_representation_umap_actual_model_staged_fresh <- function() {
  cells<-paste0('c',sprintf('%02d',c(10,2,1,setdiff(1:30,c(10,2,1)))))
  coords<-outer(seq_along(cells),1:4,function(i,j)sin(i*j/7)+cos(i/(j+1)));dimnames(coords)<-list(cells,c('PC10','PC2','PC1','PC3'))
  f<-representation_test_fixture('umap-chain',cells,coordinates=coords);b<-f$bundle;on.exit(representation_close_fixture(f))
  fit<-representation_run(b,'umap_fit',list(space='latent',dims=c(3L,1L,2L),space_id_out='umap.fit',n_neighbors=5L,nn_method='nndescent',min_dist=.2,seed=17L))
  selected<-cells[c(4,2,7,1,9,3)]
  child<-representation_run(b,'umap_transform',list(model=wb_ref_run(fit$run$run_id,'model'),dims=c(3L,1L,2L),cell_ids=selected,space_id_out='umap.projected',overwrite=FALSE),session=fit$session)
  stopifnot(fit$run$run_id%in%child$run$inputs$parents,identical(child$run$outputs$space_2d$cell_id,selected))
  p<-wb_session_promote_current(b,child$session,outputs=c('model','projection_membership'))
  stopifnot(!any(p$promoted$status=='error'),all(p$promoted$status=='ok'))
  model_id<-p$promoted$artifact_id[p$promoted$run_id==fit$run$run_id&p$promoted$output=='model'][[1L]]
  model<-wb_art_load(b,model_id);state<-uwot::load_uwot(file.path(model$model_path,model$model_primary_path),verbose=FALSE)
  fitted<-representation_space_values(b,'umap.fit');stopifnot(identical(rownames(fitted),cells),max(abs(state$embedding-fitted))<1e-12,identical(model$in_space_id,'latent'),identical(model$model_space_id,'umap.fit'))
  before<-representation_space_values(b,'umap.projected');stopifnot(identical(rownames(before),selected))
  fresh<-representation_run(b,'umap_transform',list(model=wb_ref_artifact(model_id,'model'),dims=c(3L,1L,2L),cell_ids=selected[c(5,1,3)],space_id_out='umap.projected',overwrite=TRUE))
  representation_promote(b,fresh)
  after<-representation_space_values(b,'umap.projected');untouched<-setdiff(selected,selected[c(5,1,3)])
  stopifnot(identical(rownames(after),selected),identical(after[untouched,,drop=FALSE],before[untouched,,drop=FALSE]),all(is.finite(after)))
  if(f$keep)saveRDS(list(model_id=model_id,fit_run=fit$run$run_id,staged_run=child$run$run_id,fresh_run=fresh$run$run_id,fitted=fitted,source=coords,selected_cells=selected,projected=after,actual_model_tree_manifest=model$model_tree_manifest,actual_model_linkage=model$model_linkage),paste0(f$root,'-expected.rds'))
  for(s in list(fit$session,child$session,fresh$session))try(wb_session_discard(s),silent=TRUE)
  TRUE
}
