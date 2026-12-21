# Find neighbors in a space

With scwbRepresentation and scwbNetworks active and at least 21 cells in the
space, this finds 20 other cells per query before graph symmetrization.

```r
op <- wb$ops
nn <- op$knn_neighbors(space = space, k = 20L)
graph <- op$graph_from_neighbors(neighbors = nn)
```

Both selectors default to all cells in the input space. Each query excludes
only its own full cell ID. Distinct cells at identical coordinates remain
eligible. Ties follow candidate order. For larger spaces, try
`backend = "rann_exact"`.

Use `query_cells` to restrict the queries and `candidate_cells` to specify a
reference population. For a held-out reference, supply disjoint IDs or cell
sets. Each query needs at least `k` eligible candidates. Set
`include_self = TRUE` to allow a query to match itself. These selection rules
also apply to `knn_pseudobulk`.

## `neighbors` columns

| Column | R type | Meaning |
| --- | --- | --- |
| `query_cell_id` | character | Full ID of the cell whose neighbors were requested. |
| `neighbor_rank` | integer | One-based rank within the query, nearest first. Candidate order breaks ties. |
| `cell_id` | character | Full ID of the selected candidate cell. A self-match requires include_self = TRUE. |
| `distance` | double | Euclidean distance from the query to this candidate in the selected space dimensions. |

## `neighbor_distance` columns

| Column | R type | Meaning |
| --- | --- | --- |
| `key` | character | Full query cell ID, matching query_cell_id in neighbors. |
| `cell_id` | character | Full ID of the selected candidate cell. |
| `value` | double | Euclidean distance for this query and candidate, matching distance in neighbors. |

Both backends return the same columns. The sparse family contains only selected pairs. Use `neighbors` for ranks.
