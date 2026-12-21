# Reuse a fitted space across sessions

## Try it across two R sessions

Run this example once in an empty working directory. It uses the small RNA dataset in SeuratObject and the scwbRNA and scwbRepresentation packs. For an existing bundle, start by inspecting saved results with `scwbClient::scwb_help("continue")`.

### First session • counts to PCA

```r
path <- "primitives.bundle"
b <- scworkbench::wb_bundle_from_seurat(
  input = SeuratObject::pbmc_small, bundle_dir = path,
  assays = "RNA", layers = "counts")
ids <- scworkbench::wb_matrices(b)$matrix_id
scworkbench::wb_close_bundle(b)
stopifnot(length(ids) == 1L)

wb <- scwbClient::scwb_open(path, packs = c("scwbRNA", "scwbRepresentation"))
norm <- wb$ops$scwbrna$matrix_log_normalize(
  matrix = ids[[1]], output_matrix_id = "logrna")
fit <- wb$ops$scwbrepresentation$pca_fit(
  matrix = norm, n_components = 5L, seed = 1L)
print(fit)
print(fit$space$methods())
print(fit$space$describe())
print(fit$space$dimensions())
stopifnot(identical(fit$space$cells(), norm$matrix$cells()))
print(fit$space$preview(n = 3L))
plan <- wb$plan_keep(normalized = norm$matrix, pca = fit$space)
print(plan[, c("operation", "output", "kind", "selected")])
saved <- wb$keep(normalized = norm$matrix, pca = fit$space,
                 norm_summary = norm$summary, loadings = fit$loadings,
                 variance = fit$variance, pca_summary = fit$fit_summary)
saveRDS(saved$pca$key, "space-key.rds")
wb$close()
```

The input matrix already had an ID. Normalization produced another `matrix` and PCA consumed it directly. The initial plan selects two results. Once we see what would be omitted, we include the summaries, loadings and variance as well. Choose outputs for your own handoff deliberately. The saved key file points to the PCA space in the bundle.

### Second session • saved PCA to UMAP

Restart R in the same directory. The key identifies the retained space inside this bundle. The old client reference expires when the client closes.

```r
wb <- scwbClient::scwb_open("primitives.bundle", packs = "scwbRepresentation")
space <- wb$get(readRDS("space-key.rds"))
print(space$history())
print(wb$suggest(from = space, limit = 5L))
print(wb$inputs("umap_fit"))
guide <- wb$guide("scwbrepresentation::umap_fit", format = "list")
print(guide$call_text)
map <- wb$ops$scwbrepresentation$umap_fit(
  space = space, dims = 1:5, n_neighbors = 10L, seed = 41L,
  space_id_out = "demo_umap")
xy <- map$space_2d$data()
stopifnot(all(c("cell_id", "x", "y") %in% names(xy)), !anyDuplicated(xy$cell_id))
print(head(xy))
print(wb$plan_keep(map = map$space_2d, model = map$model))
kept <- wb$keep(map = map$space_2d, model = map$model)
print(kept$map$key)
wb$close()
```

Use `wb$suggest(from = space)` to find candidate methods by input kind. Use `wb$guide()` to check what each method expects and returns. In the example, `space` is the input argument and `space_2d` is the output name.
