# scwbRepresentation

[Start here with scwbClient](https://github.com/scworkbench/scwbClient/blob/candidate/release-01/START-HERE.md) · Open a synthetic investigation and compare two analyses.


## Start with scwbClient

Open an existing bundle and inspect a method. The example uses its own synthetic data.

```r
wb <- scwbClient::scwb_open(path, packs = "scwbRepresentation")
wb$guide("pca_fit")
wb$example("pca_fit")
wb$close()
```

## Pack reference

An explicitly activated R pack with seven scientific operations on the current
scworkbench contract: PCA fit, retained PCA contrast projection/reconstruction,
UMAP fit/transform, Leiden, kNN neighbors and kNN pseudobulk.

PCA retains its original feature filtering, fitted axes, loading/variance/summary
outputs and all denominator conventions. Contrast projection requires the actual
current retained loading/summary pair from one centered, unscaled fit. It creates
no PCA model_ref. The historical HDF5 byte-oracle failure remains historical;
current scientific and native checks do not claim identical old serialization.

UMAP retains its scoped managed state, actual source dimensions and required
coordinate sibling. `nn_method` defaults to `nndescent`, which uses the required
rnndescent package. `annoy` uses uwot and its Annoy dependency. Both return a
reusable model. For transforms, `dims` must match the exact ordered source
dimensions fitted. Omission means all query-space dimensions in registered order.
Query-space omission resolves from the fitted model. The default transform target
is `projection.<fitted space ID>` with overwrite disabled. Set `space_id_out` for
additional projections, or choose the target and `overwrite = TRUE` to replace
overlapping cells intentionally. Selected
publication uses the existing preimage transaction and preserves stored axes and
unselected coordinates. kNN retains separate ordered query/candidate selectors,
per-query self exclusion by ID, deterministic ties and sparse membership. Pseudobulk
retains its original sum/mean and feature/query ordering.

Activate with `wb$activate("scwbRepresentation")` and use
qualified operation names through public sessions or the SDK. Original scientific
parameter schemas/defaults are complete in the declaration. Callbacks consume
issued readers, logical input/space-read plans and managed tree handles; the core
owns source checks, primitive publication and minimal actual invocation facts.

Run `Rscript tests/run_contract_tests.R` from the source root with private core and
pack libraries available. Tests use public sessions, actual retained/staged/fresh
sources, original numerical controls and real promotion. The old manifest/capture
scripts and executable historical receipt/derived-echo/byte-oracle tests retire;
their exact originals remain in Git. Historical fixture data remain for scientific
reference. No older ABI facade, compatibility adapter or model format is added.
# Completed PCA sibling contract (0.1.1)

Requires scworkbench 0.1.6. PCA contrast projection accepts completed staged or
retained loadings/fit-summary siblings from one authenticated native producer
and invocation scope. Source, fitted-space, full axis, centering/unscaled and
orthonormality checks remain mandatory; no numerical calculation changed.

This deliberately changes the output contract: scores/reconstruction/summary
metadata no longer duplicates fit_run_id, fit_snapshot_id, fit_run_identity,
loadings_artifact_id or fit_summary_artifact_id; the summary table also omits
the four occurrence-id columns. Genuine producer relationships remain in core
invocation/DAG/provenance records. Logical matrix/space linkage, scientific
axes/labels/values and settings remain. Existing exact comparison applies to
new outputs without a new identity scheme or relaxed policy. Historical mixed
outputs/receipts are preserved and are not upgraded by this change.

## Exact nearest neighbors

`knn_neighbors` returns one ranked table, `neighbors`. Each row contains
`query_cell_id`, `neighbor_rank`, `cell_id` and `distance`. Keep the table to
reuse it for graph construction or read the distances directly.

```r
op <- wb$ops
nn <- op$knn_neighbors(space = space, k = 20L)
graph <- op$graph_from_neighbors(neighbors = nn)
```

By default, `backend = "rann_exact"` uses RANN with `eps = 0` and processes
1024 queries per chunk. Distances are recomputed using the same Euclidean
arithmetic as `backend = "brute_force"`. Candidate order resolves ties. If
rounding or ties could affect which candidates make the cutoff, the search
scans all candidates for that query.

For reference mapping, set `query_cells` and `candidate_cells` separately.
The [neighbor guide](inst/scworkbench/guides/knn_neighbors.md) describes the
selection rules. `knn_pseudobulk` continues to use brute force and returns
its own `neighbor_distance` family alongside the aggregation.

The RANN backend originated in Johanna Tingvall-Gustafsson's collaborator
commit `c49da6aea8fcb8ace7a2ee36d51dc754d1fdac78`.

## Executable operation examples

* [embeddings.R](inst/examples/embeddings.R) — Fit PCA, project contrasts, cluster cells, draw a UMAP, project again and aggregate separate query and reference populations.

Each script creates a temporary bundle. The small datasets and computation
budgets demonstrate the interfaces. Choose settings appropriate to the
scientific question before analyzing real data.

After installing the pack and its dependencies, run an example from the
repository root in a fresh process.

```sh
Rscript --vanilla inst/examples/embeddings.R
```

The [operation index](inst/scworkbench/examples.tsv) links every operation
to its installed example. With this pack active, use
`wb$guide("scwbrepresentation::leiden")` in scwbClient to see the call template,
argument guidance and installed script path.

## Migrating embedding-based Leiden

`scwbrepresentation::leiden` remains callable for older analyses and issues a
deprecation warning. For new analyses, use `knn_neighbors` with the desired number of other cells per query.
Pass the result to `graph_from_neighbors` in scwbNetworks to use all those neighbors.
Pass the resulting graph to `graph_communities` with
`weight_attribute = "weight"`, then align its memberships with
`communities_to_cells`. See the scwbNetworks installed example `neighbors.R`.
Keep the graph to compare partitions across resolutions.

The older operation drops the first neighbor by position. The composable
path removes self by ID and resolves distance ties by candidate order.
Use the same ordered dimensions and compare partitions up to label permutation.
Ties, graph order and weight rounding can change partitions.

## Installed walkthroughs

Use the qualified name with `wb$guide(operation, format = "list")$walkthrough` to locate the installed copy.

- [`scwbrepresentation::knn_neighbors`](inst/scworkbench/guides/knn_neighbors.md)
- [`scwbrepresentation::pca_fit`](inst/scworkbench/guides/pca_fit.md)
- [`scwbrepresentation::umap_fit`](inst/scworkbench/guides/umap_fit.md)
