representation_activate_pack <- function() {
  library(scworkbench)
  if (!'scwbrepresentation::leiden' %in% wb_list_ops()) wb_operation_pack_load('scwbRepresentation')
  invisible(TRUE)
}
representation_test_fixture <- function(label, cells, values = NULL, coordinates = NULL) {
  representation_activate_pack()
  base <- getOption('scwbRepresentation.test_root', NULL)
  root <- if (is.null(base)) tempfile(paste0('representation-', label, '-')) else file.path(base,paste0(label,'.bundle'))
  b <- wb_init_bundle(root); wb_define_cells(b,cells)
  if (!is.null(values)) wb_attach_matrix(b,'RNA',values,feature_type='gene')
  if (!is.null(coordinates)) wb_add_space(b,'latent',coordinates)
  list(root=root,bundle=b,cells=cells,values=values,coordinates=coordinates,keep=!is.null(base))
}
representation_close_fixture <- function(f) {
  try(wb_close_bundle(f$bundle),silent=TRUE)
  if (!f$keep) unlink(f$root,recursive=TRUE)
}
representation_umap_fixture <- function() {
  cells<-paste0('c',sprintf('%02d',seq_len(30L)))
  values<-outer(seq_along(cells),1:4,function(i,j)sin(i*j/7)+cos(i/(j+1)))
  dimnames(values)<-list(cells,paste0('PC',1:4))
  f<-representation_test_fixture('umap-stale',cells)
  wb_add_space(f$bundle,'pca',values)
  wb_cell_set_replace(f$bundle,'set:query',cells[1:8],source='current_contract_test')
  f$values<-values;f
}
representation_matrix_fixture <- function() {
  cells<-paste0('c',c(10,2,1,setdiff(1:12,c(10,2,1))))
  features<-c('g10','g2','g1','g5','g3','constant')
  values<-outer(1:6,seq_along(cells),function(i,j)sin(i*j/7)+cos(j/(i+1))+i)
  values[6,]<-17;dimnames(values)<-list(features,cells)
  representation_test_fixture('pca-chain',cells,values=values)
}
representation_space_values <- function(b,id,cells=NULL) {
  plan<-getFromNamespace('.wb_space_payload_native_plan','scworkbench')(b,id)
  cells<-cells %||% plan$meta$cell_ids
  m<-getFromNamespace('.wb_space_payload_read','scworkbench')(b,id,cells=cells)
  attr(m,'scworkbench_payload_read')<-NULL;m
}
`%||%`<-function(x,y)if(is.null(x))y else x
representation_run <- function(b,name,inputs,session=wb_session_new()) {
  wb_session_run_op(session,b,paste0('scwbrepresentation::',name),inputs=c(inputs,list(min_cells=1L)))
}
representation_promote <- function(b,r,outputs=names(r$run$outputs)) {
  p<-wb_session_promote_current(b,r$session,outputs=outputs)
  selected<-p$promoted[p$promoted$run_id==r$run$run_id,,drop=FALSE]
  stopifnot(nrow(selected)>0L,all(selected$status=='ok'),!any(p$promoted$status=='error'));p
}
