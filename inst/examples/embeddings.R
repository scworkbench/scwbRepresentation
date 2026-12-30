# A synthetic feature-by-cell count matrix with two groups.
library(scworkbench)
set.seed(42)
path <- tempfile()
b <- wb_init_bundle(path)
cells <- paste0("c", 1:60, "-", rep(1:2, each = 30))
genes <- paste0("g", 1:100)
groups <- rep(c("A", "B"), each = 30)
counts <- matrix(rpois(6000, 3), 100, dimnames = list(genes, cells))
counts[1:10, 1:30] <- counts[1:10, 1:30] + 4
wb_define_cells(b, cells, metadata = data.frame(cell_id = cells, group = groups))
wb_attach_matrix(b, "rna", Matrix::Matrix(counts, sparse = TRUE), feature_type = "gene")
delta <- data.frame(feature = genes, observation = "A-B",
                    value = rowMeans(counts[, 1:30]) - rowMeans(counts[, 31:60]))
source <- list(inputs = list(wb_source_input(source_id = "difference",
  role = "contrast", format = "wb_primitive", scope = "in_memory")))
table_ref <- wb_import_table(b, wb_prim_obs_table(delta), "differences", source, "feature")
wb_close_bundle(b)

wb <- scwbClient::scwb_open(path, packs = "scwbRepresentation")
# Use the same centered, unscaled fit for projection of differences.
pca <- wb$ops$pca_fit(min_cells = 1L, matrix = "rna", n_components = 5L, scale = FALSE)
project <- wb$ops$pca_contrast_project(min_cells = 1L, contrasts = table_ref,
               loadings = pca$loadings, fit_summary = pca$fit_summary)
# Legacy combined method, for comparison with older workflows only.
# For new work use knn_neighbors, graph_from_neighbors and graph_communities.
if (isTRUE(getOption("example_legacy_leiden"))) {
  clusters <- wb$ops$leiden(space = pca$space, k = 10L)
}
map <- wb$ops$umap_fit(min_cells = 1L, space = pca$space, n_neighbors = 10L, space_id_out = "map")
reproject <- wb$ops$umap_transform(min_cells = 1L, model = map$model, in_space = pca$space, space_id_out = "second")
# Exclude the entire query group from the candidate population.
neighbors <- wb$ops$knn_neighbors(min_cells = 1L, space = pca$space, query_cells = cells[1:10],
                 candidate_cells = cells[11:60], k = 5L)
bulk <- wb$ops$knn_pseudobulk(min_cells = 1L, matrix = "rna", space = pca$space,
            query_cells = cells[1:10], candidate_cells = cells[11:60],
            k = 5L)
print(head(neighbors$neighbors$data()))
# Keep the selected result and its dependencies from this comparison.
saved <- wb$keep(map)
wb$close()
