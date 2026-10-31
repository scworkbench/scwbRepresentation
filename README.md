# scwbRepresentation

This candidate uses an ABI6 owning-pack container, retaining its six ABI3
Leiden, PCA, UMAP, sparse kNN-neighbor and pseudobulk methods and adding a
native ABI5 PCA contrast method. It requires scworkbench>=0.1.2.

The standard profile selects this bounded six-operation pack. It is not a claim
to implement every representation method. PCA consumes bounded typed matrix slices, authenticates its requested
component axis against matrix rank, and publishes the space plus loadings,
variance, and fit summary as one promotion closure. Installation remains inert;
explicit activation is required. The kNN operations consume separate
authenticated query and candidate space axes. They publish a deterministic
query/rank edge ledger, and pseudobulk reads only bounded feature/candidate
matrix slices tied to that ledger.

```r
library(scworkbench)
wb_operation_pack_load("scwbRepresentation")
wb_op_interface("scwbrepresentation::pca_fit")
```

The six operations are `leiden`, `pca_fit`, `umap_fit`, `umap_transform`,
`knn_neighbors`, and `knn_pseudobulk`, all under `scwbrepresentation::`.
Inspect the interface for parameters, typed references and terminal closure.
Core supplies slicing and owns publication/provenance; pack code receives no
committed storage authority. Inspection is pack-free; execution/replay requires
the compatible activated pack.

## PCA variance denominators

`variance` and `fit_summary` retain the historical fields unchanged.
`variance_explained` divides squared component standard deviations by the sum
of **all sdevs returned by the fit backend**, identified by
`variance_explained_denominator` and its numeric `_value`. For truncated irlba
that is the retained block; prcomp can return a full spectrum even when scores
are truncated. Do not interpret every historical cumulative value of one as
all input variation captured.

`retained_component_variance_fraction` and its `cumulative_` counterpart divide
by `retained_component_variance_total` (only emitted components). Separately,
`input_total_variance_fraction` and `cumulative_input_total_variance_fraction`
divide by `input_total_variance`: the sum of squared entries of the matrix
actually fitted, after constant-feature removal, optional centering and backend
scaling, divided by `n_cells - 1`. This is total sample variance when centered;
without centering it is a second-moment quantity including the mean. With
scaling it equals the number of fitted nonconstant features for both supported
backends. Existing feature moments supply this total without another input scan.
A nonfinite/nonpositive denominator yields numeric missing input-total fractions
and `input_total_variance_status="nonfinite_or_nonpositive_input_total"`.

For a two-component truncated fit, retained cumulative fraction is one while
input-total cumulative fraction can be much smaller. Inspect the variance
obs-table using the promoted `variance` artifact and `wb_art_load()$table`.
New outputs have new content/pack identities; old artifacts and their identity
schemes are not rewritten. This changed manifest requires its own qualification;
the old standard-profile receipt does not qualify this source tuple.


## PCA contrast projection and reconstruction

`scwbrepresentation::pca_contrast_project` consumes a non-cell `contrasts`
obs_table and actual retained `loadings` feature_table + `fit_summary` obs_table
from the same PCA fit. Both fitted ports require `current_provenance_bound_v1`:
promote the original fit first, explicitly selecting loadings and fit_summary
(and other scientific terminals desired for retention). Their verified producer
occurrence (source snapshot AND run), invocation source scope and output roles
must agree; matching hashes/shapes/labels alone are insufficient. The producer's
real fitted-space association must also remain current, with equal original and
current content identity. An unavailable/replaced association rejects reuse; this
does not promise recovery of a missing or superseded foundation. Owned tables and
still-staged fitted references reject without proof opt-out.

Only `mode="centered_unscaled_contrast"` is admitted. Retained summary must report
center=TRUE, scale=FALSE. Training center cancels for contrasts. Scores are delta W;
reconstructed contrasts are scores W-transpose. No second control subtraction,
signed log transform, fitted scaler inference or absolute-value mode.

Input columns default to feature/observation/value; `feature_col`,
`observation_col`, `value_col` explicitly rename them. Finite numeric values and
unique complete feature-by-observation rows are required. The entire fitted
feature universe must be present, including training-constant features whose
loadings are zero. Features match by exact ID, observations retain first occurrence.
Loading feature/component pairs must be complete and unique with exact label/index
association; component columns must be orthonormal. Optional `components` selects
retained labels in requested order; omission uses original component-index order.
No absent feature padding or component-label guessing.

The method emits scientific `scores` (component, component_index, observation,
value), `reconstruction` (feature, observation, value), and a summary retaining
fit/artifact/axis/mode linkage. Promote every terminal you wish to inspect later.
Contrast inputs can be owned, staged or retained; strict fitted-reference rules
remain active in all cases. This supports staged reconstruction reuse followed by
retained/new-session consumption without claiming verified still-staged fits.

`chunk_size=256` bounds observation multiplication blocks. It does not make total
IO streaming: native tables, F-by-K loadings, dense N-by-F contrast/reordered copies,
N-by-K scores, N-by-F reconstruction, long output tables and K-by-K component Gram
check are materialized. Transposed loadings and BLAS temporaries add workspace.
The summary's block-element field counts input/intermediate/reconstruction blocks
(chunk*(2F+K)); it is not process RSS or a total-memory ceiling. No F-by-F W Wt
projection is formed. Current pca_fit rank bounds remain unchanged; a full-rank
identity example qualifies helper arithmetic, not an expanded public fitting rank.

The ABI6 container changes pack/distribution identity; the six unchanged ABI3
operation objects retain their original definition identities and scientific
sources/defaults. Their existing historical HDF5 byte-oracle failure remains a
failure; decoded numeric equivalence is separate evidence, not a waiver.
