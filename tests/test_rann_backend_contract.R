test_representation_rann_exact_oracle <- function() {
  ns<-asNamespace('scwbRepresentation'); brute<-get('.repr_knn_brute_force',ns);rann<-get('.repr_knn_rann_exact',ns)
  candidate<-rbind(z=c(0,0),a=c(0,0),y=c(1,0),b=c(-1,0),x=c(0,1),c=c(0,-1))
  query<-rbind(q2=c(0,0),q1=c(.2,.3))
  for(k in c(1L,2L,3L,6L,10L))for(chunk in c(1L,2L,5L))stopifnot(identical(brute(query,candidate,k),rann(query,candidate,k,chunk)))
  stopifnot(identical(rann(query['q2',,drop=FALSE],candidate,3L,1L)$cell_id,c('z','a','y')))
  set.seed(2718)
  for(i in 1:20){candidate<-matrix(rnorm(21*4),21,dimnames=list(paste0('c',1:21),NULL));query<-matrix(rnorm(5*4),5,dimnames=list(paste0('q',1:5),NULL));k<-as.integer(i%%21+1L);stopifnot(identical(brute(query,candidate,k),rann(query,candidate,k,2L)))}
  TRUE
}

test_representation_rann_public_retained <- function() {
  cells<-c('q2','z','q1','a','y','b','x','c')
  coords<-rbind(q2=c(0,0),z=c(0,0),q1=c(.2,.3),a=c(0,0),y=c(1,0),b=c(-1,0),x=c(0,1),c=c(0,-1))
  f<-representation_test_fixture('rann-public',cells,coordinates=coords);b<-f$bundle
  on.exit(representation_close_fixture(f))
  args<-list(space='latent',query_cells=c('q2','q1'),candidate_cells=c('z','a','y','b','x','c'),k=3L,include_self=FALSE,space_chunk_size=2L)
  for(change in list(list(backend='unknown'),list(query_chunk_size=0L))){before<-wb_operation_pack_sdk_state(b);probe <- wb_session_new()
    bad <- tryCatch(representation_run(b, 'knn_neighbors', modifyList(args,change), session=probe), error=identity)
    wb_session_discard(probe)
    stopifnot(inherits(bad,'error'), !grepl('SESSION_WRITER_RESERVED',conditionMessage(bad)),identical(before,wb_operation_pack_sdk_state(b)))}
  baseline<-representation_run(b,'knn_neighbors',args)
  wb_session_discard(baseline$session)
  explicit<-representation_run(b,'knn_neighbors',c(args,list(backend='brute_force',query_chunk_size=1L)))
  wb_session_discard(explicit$session)
  accelerated<-representation_run(b,'knn_neighbors',c(args,list(backend='rann_exact',query_chunk_size=1L)))
  stopifnot(identical(baseline$run$params$backend,'brute_force'),identical(accelerated$run$params$backend,'rann_exact'))
  for(name in c('neighbors','neighbor_distance'))stopifnot(identical(baseline$run$outputs[[name]],explicit$run$outputs[[name]]),identical(baseline$run$outputs[[name]],accelerated$run$outputs[[name]]))
  table<-accelerated$run$outputs$neighbors$table
  manifest <- jsonlite::read_json(system.file("scworkbench", "operation-pack.json",
    package = "scwbRepresentation", mustWork = TRUE))
  operation <- Filter(function(op) op$name == "knn_neighbors", manifest$operations)[[1L]]
  outputs <- operation$public_interface$outputs
  family <- accelerated$run$outputs$neighbor_distance
  actual <- list(neighbors = table, neighbor_distance = data.frame(
    key = family$key, cell_id = family$cell_id, value = family$value))
  stopifnot(identical(vapply(outputs, `[[`, "", "name"), names(actual)))
  for (output in outputs) {
    columns <- output$columns
    data <- actual[[output$name]]
    stopifnot(identical(vapply(columns, `[[`, "", "name"), names(data)),
      identical(vapply(columns, `[[`, "", "type"), unname(vapply(data, typeof, ""))),
      all(nzchar(vapply(columns, `[[`, "", "description"))))
  }
  stopifnot(identical(table$cell_id[table$query_cell_id=='q2'],c('z','a','y')),identical(table$distance[table$query_cell_id=='q2'],c(0,0,1)),identical(table$query_cell_id,rep(c('q2','q1'),each=3L)))
  p<-representation_promote(b,accelerated);id<-p$promoted$artifact_id[p$promoted$output=='neighbors'];stopifnot(length(id)==1L)
  wb_session_discard(accelerated$session)
  stopifnot(wb_finalize_recipient_bundle(b)$ready);wb_close_bundle(b)
  reopened<-wb_open_bundle(f$root,read_only=TRUE);on.exit(wb_close_bundle(reopened),add=TRUE)
  stopifnot(identical(wb_art_load(reopened,id)$table,table),!is.null(wb_prov_run_details(reopened,accelerated$run$run_id)))
  TRUE
}

test_representation_knn_self_selection <- function() {
  ids <- c("a-1", "a-2", "b", "c", "d")
  z <- cbind(x = c(0, 0, 0, 1, 2), y = 0)
  rownames(z) <- ids
  f <- representation_test_fixture("self", c("outside", ids), coordinates = z)
  on.exit(representation_close_fixture(f))
  search <- function(...) {
    r <- representation_run(f$bundle, "knn_neighbors", list(space = "latent", ...))
    on.exit(wb_session_discard(r$session))
    r$run$outputs$neighbors$table
  }
  for (backend in c("rann_exact", "brute_force")) {
    nn <- search(k = 2L, backend = backend, query_chunk_size = 1L)
    stopifnot(identical(nn$query_cell_id, rep(ids, each = 2L)),
      all(nn$query_cell_id != nn$cell_id),
      identical(nn$cell_id[1:6], c("a-2", "b", "a-1", "b", "a-1", "a-2")),
      identical(nn$neighbor_rank, rep(1:2, 5)))
    mixed <- search(query_cells = c("b", "d"), candidate_cells = c("b", "a-2", "c"),
      k = 2L, backend = backend)
    stopifnot(identical(mixed$cell_id, c("a-2", "c", "c", "b")))
    allowed <- search(k = 5L, include_self = TRUE, backend = backend)
    stopifnot(sum(allowed$cell_id == allowed$query_cell_id) == 5L)
  }
  bad <- tryCatch(search(k = 5L), error = identity)
  stopifnot(inherits(bad, "error"), grepl("Reduce k", conditionMessage(bad)))
  TRUE
}
