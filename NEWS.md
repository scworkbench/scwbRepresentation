# scwbRepresentation 0.1.4

- `knn_neighbors` defaults to `rann_exact`. It now scans all candidates for
  queries where rounding could alter the neighbors at the cutoff.
- Breaking change. `knn_neighbors` returns only the ranked `neighbors`
  table. Replace reads of `neighbor_distance` fields `key`, `cell_id` and
  `value` with `query_cell_id`, `cell_id` and `distance` from that table.
  The outputs of `knn_pseudobulk` are unchanged.

# scwbRepresentation 0.1.3

- Keep the all-feature selection implicit in `knn_pseudobulk`. The admitted matrix axis supplies the feature order.

# scwbRepresentation development version

- PCA now leaves the dense input size unrestricted unless you set `max_dense_gb`.
  Both `irlba` and `prcomp` check an explicit limit before reading matrix
  chunks. Previously `irlba` ignored the limit. When reusing older parameter
  lists, omit a recorded 8 GiB default unless you intend to enforce it.
  The fit summary records an omitted limit as `NA` and still reports the
  estimated dense input size.

# scwbRepresentation 0.1.2

- Port Johanna Tingvall-Gustafsson's exact RANN neighbor backend from
  c49da6aea8fcb8ace7a2ee36d51dc754d1fdac78 to the current SDK.
- Add explicit backend and query chunk options while retaining brute_force as
  the default and preserving knn_pseudobulk behavior.
- Keep Euclidean distances and candidate-order tie resolution, including a
  complete scan when a tie crosses the retained neighbor boundary.
