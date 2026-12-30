# Advanced direct-core qualification script. For an analyst workflow use
# wb$example("umap_transform") in scwbClient.
# Run with Rscript --vanilla from system.file("examples", "umap_fit_transform.R",
# package = "scwbRepresentation"). All input data are synthetic.
library(scworkbench)

umap_fit_transform <- function(root = tempfile("sdk-umap-")) {
  wb_operation_pack_load("scwbRepresentation")
  f <- wb_operation_pack_sdk_fixture(root)
  b <- f$bundle
  session <- NULL
  on.exit({
    if (!is.null(session)) wb_session_discard(session)
    wb_close_bundle(b)
  })

  # Register a six-cell, three-dimensional input. Fit five cells in two
  # source dimensions chosen in noncanonical order.
  i <- seq_along(f$cells)
  x <- cbind(one = sin(i), two = cos(i), three = i / length(i))
  rownames(x) <- f$cells
  wb_add_space(b, "frame", x)
  dims <- c(3L, 1L)
  fit_inputs <- list(space = "frame", cell_ids = f$selected, min_cells = 1L,
    n_neighbors = 2L, dims = dims)
  query_cells <- f$selected[c(3L, 1L, 2L)]
  fit_op <- "scwbrepresentation::umap_fit"
  transform_op <- "scwbrepresentation::umap_transform"

  # Qualify the default and every public choice with the same tiny source.
  methods <- Filter(function(param) identical(param$name, "nn_method"),
    wb_op_interface(fit_op)$params)[[1L]]
  stopifnot(identical(methods$default, "nndescent"),
    setequal(as.character(methods$choices), c("nndescent", "annoy")))
  for (method in c(NA_character_, as.character(methods$choices))) {
    suffix <- if (is.na(method)) "default" else method
    target <- paste0("fit_", suffix)
    args <- c(fit_inputs, list(space_id_out = target))
    if (!is.na(method)) args$nn_method <- method
    session <- wb_session_new()
    fit <- wb_session_run_op(session, b, fit_op, inputs = args)
    session <- fit$session
    stopifnot(setequal(names(fit$run$outputs), c("model", "space_2d")),
      identical(fit$run$outputs$space_2d$cell_id, f$selected))

    trans <- list(model = wb_ref_run(fit$run$run_id, "model"),
      in_space = "frame", cell_ids = query_cells, min_cells = 1L,
      space_id_out = paste0("staged_", suffix), dims = dims)
    if (is.na(method)) {
      for (wrong in list(NULL, rev(dims))) {
        rejected <- trans
        rejected$dims <- wrong
        failure <- wb_operation_pack_sdk_run(b, transform_op, rejected, session = session)
        wb_operation_pack_sdk_assert(failure, error = "fitted dimensions",
          unchanged = TRUE)
      }
    }
    mapped <- wb_session_run_op(session, b, transform_op, inputs = trans)
    session <- mapped$session
    stopifnot(identical(mapped$run$outputs$space_2d$cell_id, query_cells))

    promoted <- wb_session_promote_current(b, session, outputs = list(
      wb_ref_run(fit$run$run_id, "model"), wb_ref_run(fit$run$run_id, "space_2d")))
    kept <- promoted$promoted
    stopifnot(nrow(kept) == 2L, all(kept$status == "ok"),
      is.na(kept$artifact_id[kept$output == "space_2d"]))
    model_id <- kept$artifact_id[kept$output == "model"][[1L]]
    stopifnot(identical(wb_art_load(b, model_id)$kind, "model_ref"),
      identical(as.integer(jsonlite::fromJSON(wb_space_model(b, target)$dims_json)), dims))
    wb_session_discard(session)
    session <- wb_session_new()

    trans$model <- wb_ref_artifact(model_id, "model")
    trans$space_id_out <- paste0("retained_", suffix)
    fresh <- wb_session_run_op(session, b, transform_op, inputs = trans)
    session <- fresh$session
    stopifnot(identical(fresh$run$outputs$space_2d$cell_id, query_cells))
    wb_session_discard(session)
    session <- NULL
  }
  invisible(TRUE)
}

umap_fit_transform()
cat("SDK_INSTALLED_UMAP_CHOICES_STAGED_AND_RETAINED_OK\n")
