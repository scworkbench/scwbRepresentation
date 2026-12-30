# From gene counts to a PCA space and a UMAP

For a self-contained example, open the walkthrough for
`scwbrna::matrix_log_normalize`. Here `path` points to an existing bundle
with raw gene counts named `RNA_counts`. This example assumes enough cells
and variable features for 30 components. Choose fresh output IDs when
keeping an alternative analysis.

## Select genes and normalize the counts

Use raw counts for Seurat VST selection. PCA uses the normalized matrix.
Both branches start from the same cells and genes.

```r
wb <- scwbClient::scwb_open(path, packs = c("scwbRNA", "scwbRepresentation"))
hvg <- wb$ops$hvg_select(matrix = "RNA_counts", n_features = 2000L, method = "vst")
norm <- wb$ops$scwbrna$matrix_log_normalize(
  matrix = "RNA_counts", output_matrix_id = "RNA_log_norm")
```

`hvg$selected_features` is a ranked feature table. Pass the reference
directly to PCA. For a retained selection, use `wb$get(selection_key)`
with the full key returned by `wb$results()`. See `wb$guide("hvg_select")`
for other ranking methods.

## Fit PCA and display the result

```r
pca <- wb$ops$pca_fit(matrix = norm$matrix, features = hvg$selected_features,
                       n_components = 30L, space_id_out = "rna.pca",
                       center = TRUE, scale = TRUE, seed = 1L)
map <- wb$ops$umap_fit(space = pca$space, dims = 1:30, space_id_out = "rna.umap",
                        nn_method = "annoy", seed = 1L)
saved <- wb$keep(pca_space = pca$space, display = map$space_2d)
wb$close()
```

Inspect the PCA loadings, variance and fit summary through the corresponding
output references. The UMAP coordinates are in `map$space_2d` before retention.
Use `wb$guide("umap_fit")` for alternative neighbor backends.

## Scale Behavior

`scwbrna::matrix_log_normalize` supports both single-fragment and
multi-fragment BPCells matrices. The pack chooses bounded output fragments;
core validates the exact authenticated axes, source-fragment parentage,
complete ordered manifest, content identities, and add/replace preimage before
atomic promotion with the terminal summary.

`scwbrepresentation::pca_fit` reads only the selected feature block. The
requested component axis is bounded by authenticated matrix rank and closes
the space, loadings, variance, and summary outputs together. The default backend is
`irlba::prcomp_irlba()`, which is the intended path for large sparse/backed
matrices. The selected block size is recorded in `fit_summary` as
`approx_dense_gb`; dense backends are guarded by `max_dense_gb`.

The implementation removes constant features before PCA so scaling does not
fail on zero-variance columns.

## Claim Boundary

Allowed claim:

```text
scworkbench can ingest a multi-library 10x Matrix Market dataset and derive
inspectable RNA PCA/UMAP spaces from the resulting typed bundle.
```

Not claimed:

- cell-type annotation;
- developmental trajectory;
- species-specific biology;
- batch-corrected integration.
