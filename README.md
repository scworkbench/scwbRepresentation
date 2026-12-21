# scwbRepresentation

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
include-query behavior, deterministic ties and sparse membership. Pseudobulk
retains its original sum/mean and feature/query ordering.

Activate with `scworkbench::wb_operation_pack_load("scwbRepresentation")` and use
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

## Explicit exact RANN neighbors (0.1.2)

`knn_neighbors` accepts `backend = "rann_exact"` and a positive
`query_chunk_size` (default 1024). Its default remains `"brute_force"`;
`knn_pseudobulk` is unchanged. RANN searches with `eps = 0`; distances are
recomputed with the existing Euclidean arithmetic and ordered by distance then
supplied candidate order. A tie at the retained boundary triggers a complete
candidate scan for that query to preserve the deterministic ordering.

The Bdev consumer must request the backend explicitly, preserving its frozen
20-dimensional reference coordinates and its configured candidate/query axes:

```r
result <- wb_session_run_op(session, bundle,
  "scwbrepresentation::knn_neighbors", inputs = list(
    space = union_space_id, query_cells = query_cells,
    candidate_cells = reference_cells, k = 30L,
    include_query = FALSE, backend = "rann_exact",
    query_chunk_size = 1024L, space_chunk_size = 1024L,
    min_cells = 1L))
```

`30L` is the frozen consumer's primary k. A later calibrated mapping call may
require a larger maximum k; the controller must pass that calibrated value.
This addition does not refit the frozen reference or change support gates or
UMAP placement. RANN was already in this package's Imports. The current SDK
requires its R package dependency declaration to be unconditional; the optional
backend selection happens in the runner. No conditional legacy ABI field is
retained.

Ported from Johanna Tingvall-Gustafsson's collaborator commit
`c49da6aea8fcb8ace7a2ee36d51dc754d1fdac78`, adapted to current SDK readers and
with the established default retained. Focused tests cover the original literal
neighbor/pseudobulk oracle, tie and chunk-size parity, public dispatch, rejection
without logical residue, promotion and read-only reopen. These are small-fixture
checks, without a Bdev-scale performance claim.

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
deprecation warning. For new analyses, use `knn_neighbors` on the same query
and candidate cell IDs with `include_query = TRUE` and request k + 1 results.
Activate scwbNetworks and pass the neighbors table to `graph_from_neighbors`
with k other cells. Pass the resulting graph to `graph_communities` with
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
