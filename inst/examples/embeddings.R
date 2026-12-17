# A synthetic feature-by-cell count matrix with two groups.
library(scworkbench)
wb_operation_pack_load("scwbRepresentation")
set.seed(42)
b <- wb_init_bundle(tempfile())
cells <- paste0("c", 1:60, "-", rep(1:2, each = 30))
genes <- paste0("g", 1:100)
groups <- rep(c("A", "B"), each = 30)
counts <- matrix(rpois(6000, 3), 100, dimnames = list(genes, cells))
counts[1:10, 1:30] <- counts[1:10, 1:30] + 4
wb_define_cells(b, cells, metadata = data.frame(cell_id = cells, group = groups))
wb_attach_matrix(b, "rna", Matrix::Matrix(counts, sparse = TRUE), feature_type = "gene")
run <- function(name, ..., session = wb_session_new()) {
  z <- wb_session_run_op(session, b, paste0("scwbrepresentation::", name),
                         inputs = list(..., min_cells = 1L))
  stopifnot(length(z$run$outputs) > 0L)
  message("OK ", name)
  z
}
ref <- function(z, key) wb_ref_run(z$run$run_id, key)
delta <- data.frame(feature = genes, observation = "A-B",
                    value = rowMeans(counts[, 1:30]) - rowMeans(counts[, 31:60]))
source <- list(inputs = list(wb_source_input(source_id = "difference",
  role = "contrast", format = "wb_primitive", scope = "in_memory")))
table_ref <- wb_import_table(b, wb_prim_obs_table(delta), "differences", source, "feature")
# Use the same centered, unscaled fit for projection of differences.
pca <- run("pca_fit", matrix = "rna", n_components = 5L, scale = FALSE)
project <- run("pca_contrast_project", contrasts = table_ref, session = pca$session,
               loadings = ref(pca, "loadings"), fit_summary = ref(pca, "fit_summary"))
clusters <- run("leiden", space = ref(pca, "space"), k = 10L, session = project$session)
map <- run("umap_fit", space = ref(pca, "space"), n_neighbors = 10L,
           session = clusters$session, space_id_out = "map")
reproject <- run("umap_transform", model = ref(map, "model"), in_space = ref(pca, "space"),
                 session = map$session, space_id_out = "second")
# Exclude the entire query group from the candidate population.
neighbors <- run("knn_neighbors", space = ref(pca, "space"), query_cells = cells[1:10],
                 candidate_cells = cells[11:60], k = 5L, session = reproject$session)
bulk <- run("knn_pseudobulk", matrix = "rna", space = ref(pca, "space"),
            query_cells = cells[1:10], candidate_cells = cells[11:60],
            k = 5L, session = neighbors$session)
print(head(neighbors$run$outputs$neighbors$table))
invisible(wb_session_discard(bulk$session))
wb_close_bundle(b)
