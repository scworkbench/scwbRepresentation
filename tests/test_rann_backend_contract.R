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
  stopifnot(identical(baseline$run$params$backend, "rann_exact"),
    identical(explicit$run$params$backend, "brute_force"),
    identical(accelerated$run$params$backend, "rann_exact"),
    identical(names(baseline$run$outputs), "neighbors"),
    identical(baseline$run$outputs, explicit$run$outputs),
    identical(baseline$run$outputs, accelerated$run$outputs))
  table<-accelerated$run$outputs$neighbors$table
  manifest <- jsonlite::read_json(system.file("scworkbench", "operation-pack.json",
    package = "scwbRepresentation", mustWork = TRUE))
  operation <- Filter(function(op) op$name == "knn_neighbors", manifest$operations)[[1L]]
  outputs <- operation$public_interface$outputs
  actual <- list(neighbors = table)
  stopifnot(identical(vapply(outputs, `[[`, "", "name"), names(actual)))
  for (output in outputs) {
    columns <- output$columns
    data <- actual[[output$name]]
    stopifnot(identical(vapply(columns, `[[`, "", "name"), names(data)),
      identical(vapply(columns, `[[`, "", "type"), unname(vapply(data, typeof, ""))),
      all(nzchar(vapply(columns, `[[`, "", "description"))))
  }
  stopifnot(identical(table$cell_id[table$query_cell_id=='q2'],c('z','a','y')),identical(table$distance[table$query_cell_id=='q2'],c(0,0,1)),identical(table$query_cell_id,rep(c('q2','q1'),each=3L)))
  p<-representation_promote(b,accelerated);id<-p$promoted$artifact_id[p$promoted$output=='neighbors'];stopifnot(length(id)==1L, nrow(p$promoted)==1L)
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
    for (key in c("query_cells", "candidate_cells")) {
      stopifnot(identical(unlist(r$run$params[[key]], use.names = FALSE), list(...)[[key]]))
    }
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

test_representation_rann_boundary_and_axes <- function() {
  ns <- asNamespace("scwbRepresentation")
  brute <- get(".repr_knn_brute_force", ns)
  rann <- get(".repr_knn_rann_exact", ns)
  check <- function(query, candidate, ks, chunks = c(1L, 3L, 1024L, 32768L)) {
    for (include in c(FALSE, TRUE)) {
      available <- nrow(candidate) - (!include && any(rownames(query) %in% rownames(candidate)))
      for (k in ks[ks <= available]) {
        expected <- brute(query, candidate, k, include)
        for (chunk in chunks) {
          stopifnot(identical(rann(query, candidate, k, chunk, include), expected))
        }
      }
    }
  }

  # Small squared terms can vanish in ANN's running sums. A candidate
  # outside the shortlist wins after recomputing the full R distances.
  for (d in c(20L, 256L)) {
    x <- matrix(8e-9, 4L, d, dimnames = list(letters[1:4], NULL))
    x[, 1L] <- 1
    x[1L, ] <- c(1 + .Machine$double.eps, rep(0, d - 1L))
    x[2L, 2L] <- 0
    x[3L, 3L] <- 8.8e-9
    check(matrix(0, 1L, d, dimnames = list("q", NULL)), x, 1:4)
  }

  # Self matches depend on ID, including suffix, even at coincident coordinates.
  set.seed(3519)
  for (d in c(1L, 2L, 20L, 64L)) {
    x <- matrix(rnorm(32L * d), 32L, d, dimnames = list(paste0("barcode-", 1:32), NULL))
    x[2:6, ] <- x[rep(1L, 5L), , drop = FALSE]
    query <- x[c(1L, 21L, 6L, 18L, 32L), , drop = FALSE]
    candidate <- x[c(30:7, 3:1, 6:4), , drop = FALSE]
    check(query, candidate, c(1L, 4L, 5L, 20L, 29L, 30L))
    check(query, candidate[1L, , drop = FALSE], 1L)
    check(x, x, c(1L, 20L), chunks = c(7L, 32L))
  }
  TRUE
}
