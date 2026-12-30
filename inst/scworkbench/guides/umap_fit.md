# Reuse a fitted space across sessions

Run this example in an empty directory with SeuratObject, scwbRNA and
scwbRepresentation installed. If you already have retained PCA coordinates,
go straight to the second session with your bundle path and space key.

### First session • import one count matrix

```r
path <- "primitives.bundle"
b <- scworkbench::wb_bundle_from_seurat(
  input = SeuratObject::pbmc_small, bundle_dir = path,
  assays = "RNA", layers = "counts")
counts <- scworkbench::wb_matrices(b)$matrix_id
scworkbench::wb_close_bundle(b)
stopifnot(length(counts) == 1L)
```

### Normalize, fit PCA and save the space key

Pass the normalization result directly to PCA. The client can resolve its
one matching matrix. Keep both output collections together so that the
loadings, variance and summaries remain available alongside the space.

```r
wb <- scwbClient::scwb_open(path, packs = c("scwbRNA", "scwbRepresentation"))
norm <- wb$ops$matrix_log_normalize(matrix = counts, output_matrix_id = "logrna")
fit <- wb$ops$pca_fit(matrix = norm, n_components = 5L, seed = 1L)
saved <- wb$keep(norm, fit)
saveRDS(saved$space$key, "space-key.rds")
wb$close()
```

The key identifies a result in this bundle. The reference itself belongs to
the open client. Restart R in the same directory.

### Second session • saved PCA to UMAP

```r
wb <- scwbClient::scwb_open("primitives.bundle", packs = "scwbRepresentation")
space <- wb$get(readRDS("space-key.rds"))
map <- wb$ops$umap_fit(space = space, dims = 1:5, n_neighbors = 10L,
                       seed = 41L, space_id_out = "demo_umap")
kept <- wb$keep(map)
xy <- kept$space_2d$data()
head(xy)
wb$close()
```

UMAP takes a `space` and returns coordinates called `space_2d` alongside
the fitted model. Before closing the client, try `space$history()` to
inspect the PCA fit or `wb$guide("umap_fit")` to check the output names.
