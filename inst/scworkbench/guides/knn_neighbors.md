# Choose the neighbor population

## Diagnose an empty neighbor search

With `scwbRepresentation`, inspect `wb$help("knn_neighbors")`.
When `include_query = FALSE`, **all query cells** are excluded from the
candidate pool. If all cells are queries, this can leave no candidates.
Use `include_query = TRUE` for overlapping populations and check for
self matches. For pseudobulk, inspect `wb$guide("knn_pseudobulk")` and verify the aggregation and candidate population separately.

For a graph built from a neighbor table, inspect `wb$guide("graph_from_neighbors")` if a compatible graph pack is installed.
