test_representation_umap_stale_preimage_and_retry_contract <- function() {
  if (!requireNamespace("uwot", quietly = TRUE) ||
      !requireNamespace("rnndescent", quietly = TRUE))
    return(structure(TRUE,
      skip = "uwot and rnndescent are required for the stale-preimage test"))
  fixture <- representation_umap_fixture(); b <- fixture$bundle
  on.exit({ try(wb_close_bundle(b), silent = TRUE)
    if (!fixture$keep) unlink(fixture$root, recursive = TRUE, force = TRUE) }, add = TRUE)
  fit <- wb_session_run_op(wb_session_new(), b, "umap_fit", inputs = list(
    space = "pca", dims = 1:3, space_id_out = "umap.pca",
    n_neighbors = 5L, nn_method = "nndescent", seed = 29L))
  promoted <- wb_session_promote_current(b, fit$session, outputs = "model")
  model_id <- promoted$promoted$artifact_id[
    promoted$promoted$output == "model"][[1L]]
  inputs <- list(model = wb_ref_artifact(model_id, "model"),
    in_space = "pca", dims = 1:3, cell_set = "set:query", min_cells = 2L,
    space_id_out = "umap.pca", overwrite = TRUE)
  first <- wb_session_run_op(wb_session_new(), b, "umap_transform",
    inputs = inputs)
  stale <- wb_session_run_op(wb_session_new(), b, "umap_transform",
    inputs = inputs)
  stopifnot(all(wb_session_promote_current(b, first$session,
    outputs = "projection_membership")$promoted$status == "ok"))
  accepted <- wb_space(b, "umap.pca")
  stale_failure <- try(wb_session_promote_current(b, stale$session,
    outputs = "projection_membership"), silent = TRUE)
  stopifnot(inherits(stale_failure, "try-error"),
    identical(accepted, wb_space(b, "umap.pca")))
  retry <- wb_session_run_op(wb_session_new(), b, "umap_transform",
    inputs = inputs)
  retried <- wb_session_promote_current(b, retry$session,
    outputs = "projection_membership")
  stopifnot(all(retried$promoted$status == "ok"))
  TRUE
}
