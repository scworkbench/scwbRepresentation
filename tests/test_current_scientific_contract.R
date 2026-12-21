test_representation_leiden_original_fixture <- function() {
  cells<-paste0('c',1:8)
  coordinates<-cbind(x=c(0,.1,.2,.1,10,10.1,10.2,10.1),y=c(0,.1,0,-.1,10,10.1,10,9.9),z=c(1,1.1,.9,1,3,3.1,2.9,3));rownames(coordinates)<-cells
  f<-representation_test_fixture('leiden',cells,coordinates=coordinates);on.exit(representation_close_fixture(f))
  r<-representation_run(f$bundle,'leiden',list(space='latent',k=5L,resolution=1,n_iterations=2L,seed=7L,weight=TRUE))
  ref<-jsonlite::read_json(file.path(test_dir,'fixtures','leiden_old_core_reference.json'),simplifyVector=TRUE)
  stopifnot(identical(r$run$outputs$clusters$cell_id,as.character(ref$terminal$cell_id)),identical(r$run$outputs$clusters$value,as.character(ref$terminal$value)),identical(r$run$outputs$clusters$meta,ref$terminal$meta))
  representation_promote(f$bundle,r);wb_session_discard(r$session);TRUE
}

test_representation_knn_original_literal_values <- function() {
  cells<-c('q1','q2','c1','c2','c3');features<-c('f1','f2')
  values<-matrix(c(0,0,1,2,10,0,0,10,20,100),2,byrow=TRUE,dimnames=list(features,cells))
  coords<-cbind(x=c(0,10,1,2,9),y=rep(0,5));rownames(coords)<-cells
  f<-representation_test_fixture('knn',cells,values,coords);b<-f$bundle;on.exit(representation_close_fixture(f))
  common<-list(space='latent',query_cells=c('q1','q2'),candidate_cells=c('c1','c2','c3'),k=2L,include_self=FALSE,space_chunk_size=2L)
  r<-representation_run(b,'knn_neighbors',common)
  expected<-data.frame(query_cell_id=rep(c('q1','q2'),each=2L),neighbor_rank=rep(1:2,2),cell_id=c('c1','c2','c3','c2'),distance=c(1,2,1,8),stringsAsFactors=FALSE)
  stopifnot(identical(r$run$outputs$neighbors$table,expected),identical(r$run$outputs$neighbor_distance$key,expected$query_cell_id),identical(r$run$outputs$neighbor_distance$cell_id,expected$cell_id),identical(r$run$outputs$neighbor_distance$value,expected$distance))
  representation_promote(b,r);wb_session_discard(r$session)
  for (selection in list(NULL, features)) for(aggregate in c('sum','mean')){
    r<-representation_run(b,'knn_pseudobulk',c(common,list(matrix='RNA',features=selection,aggregate=aggregate,matrix_chunk_size=1L)))
    d<-r$run$outputs$pseudobulk_table$table;expected_values<-if(aggregate=='sum')c(3,30,12,120) else c(1.5,15,6,60)
    stopifnot(identical(d$feature_id,rep(features,2)),identical(d$query_cell_id,rep(c('q1','q2'),each=2)),identical(d$value,expected_values),identical(d$n_neighbors,rep(2L,4)),identical(r$run$outputs$neighbor_distance$cell_id,expected$cell_id))
    representation_promote(b,r);wb_session_discard(r$session)
  };TRUE
}
