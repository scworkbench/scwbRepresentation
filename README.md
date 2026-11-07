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
coordinate sibling. Query-space omission resolves from the fitted model. Selected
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
