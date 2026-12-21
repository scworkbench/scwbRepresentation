# Choose the neighbor population

> Tip: For all cells, use include_query = TRUE and request k + 1 neighbours. FALSE excludes every query cell. In graph_from_neighbors, request k to drop self by cell ID.

## Build a graph for all cells

With at least 16 cells, an embedding named `space` and both scwbRepresentation
and scwbNetworks active, this keeps up to 15 other cells per query before
symmetrization.

```r
ids <- space$cells()
nn <- wb$ops$scwbrepresentation$knn_neighbors(
  space = space, query_cells = ids, candidate_cells = ids,
  k = 16L, include_query = TRUE, backend = "rann_exact")
graph <- wb$ops$scwbnetworks$graph_from_neighbors(
  neighbors = nn$neighbors, k = 15L, symmetrize = "union", weighting = "inverse_distance")
```

## Diagnose an empty neighbor search

With `scwbRepresentation`, inspect `wb$help("knn_neighbors")`.
When `include_query = FALSE`, **all query cells** are excluded from the
candidate pool. If all cells are queries, this can leave no candidates.
Use `include_query = TRUE` for overlapping populations and check for
self matches. For pseudobulk, inspect `wb$guide("knn_pseudobulk")` and verify the aggregation and candidate population separately.

For a graph built from a neighbor table, inspect `wb$guide("graph_from_neighbors")` if a compatible graph pack is installed.
