# treelayout 0.1.2.007

+ drop the unused `.child.tbl_tree`/`.parent.tbl_tree` `getFromNamespace()` bindings; layout code already calls the `child()`/`parent()` generics (2027-01-02)
+ require tidytree >= 0.5.0.001 for the `tidynetwork` objects `network_layout()` accepts (2027-01-02)
+ `get_layout()` is removed; read the layout name with `attr(x, "layout")` instead. The attribute is unchanged, and ggtree's own `get_layout()` (plot render mode) is unaffected (2027-01-02)
+ the daylight fast path keeps the rooted `start` / `end` columns and the exact column order produced by `layoutEqualAngle()`, including trees without branch lengths (2027-01-02)
+ canonicalised node tables are ordered by node id internally and returned in the input node order, so equal-angle coordinates and `yscale` lookups no longer depend on row positions; non-canonical node ids match the equivalent canonical remapping across layouts (2027-01-02)
+ a tree-like input with multiple roots is rejected with a clear error instead of reaching `ape::ladderize()` (2027-01-02)

# treelayout 0.1.2.006

+ the daylight fast path no longer computes the full rooted equal-angle geometry before switching to the root-independent unrooted layout; it prepares the node table and branch lengths once (2027-01-02)
+ equal-angle preparation keeps branch lengths indexed by node id, so node tables whose rows are not ordered by id use the right edge lengths; `tree_layout()` reuses its node table instead of calling `as_tibble()` twice (2027-01-02)
+ removed redundant per-rotation tip-angle updates from both the R and C++ daylight rotation paths (`calculate_angle()` recomputes the final angles), keeping direct `layoutDaylight()` x/y/angle parity while recovering iterative daylight speed (2027-01-02)

# treelayout 0.1.2.005

+ `tree_layout()` canonicalises non-canonical tidy-tree node ids internally and maps the result back, preventing `ape::ladderize()` / `ape::node.depth()` segfaults; single-node trees, non-finite edge lengths, non-finite external layout coordinates and empty `multiPhylo` inputs are handled with clear errors or warnings (2027-01-02)
+ equal-angle layout divides a parent span among descendant tips only (no internal self-count), the unrooted equal-angle fast path is root-independent, `tree_and_leaf` pins a canonical tip and contracts an artificial degree-2 root, and star / all-coincident starts use exact relaxation (2027-01-02)
+ the Barnes-Hut quadtree no longer drops forces from partially filled internal nodes or from large coincident clusters, and the R exact loop matches the C++ loop bit for bit (2027-01-02)
+ `Date2decimal()` / `decimal2Date()` handle leap and century years, `slanted` angles use the geometric `atan2()` direction and work with `mrsd`/`as.Date = TRUE`, and angles are computed after `yscale` (2027-01-02)
+ `hang = 0` / negative `hang` now act on hclust tip edges and `hang` is forwarded for tree lists; `re_assign_ycoord_df()` respects `currentNode`; `clade_geometry()` finds the root by node id; `getYcoord()` validates `tip.order` (2027-01-02)
+ `daylight_round_cpp()` validates node/parent ids and keeps the direct `layoutDaylight()` angle column in sync with the R reference; `layout = "ape"` reports a clear error for trees too deep for recursive `ape::unrooted.xy()` (2027-01-02)
+ split-network layout orientation is independent of split member order; `multiPhylo` records the effective layout name; `calculate_branch_mid()` uses `.layout_names$unrooted`; README, man pages and Makefile targets were updated (2027-01-02)

# treelayout 0.1.2.004

+ `network_layout()` now supports `layout = "slanted"` for explicit networks (same node coordinates as rectangular, drawn with straight connections) (2026-12-19, Sat)
+ `network_layout()` now lays out split `tidytree::tidynetwork` objects with a self-contained equal-angle algorithm using split weights and circular order, and gives tip nodes their neighbour as `parent` for tip-label orientation (2026-12-19, Sat)
+ split network layout requires `edges$split_id` and an acyclic edge orientation; arbitrary node ids and extra columns are preserved (2026-12-19, Sat)
+ `network_layout()` lays out explicit `tidytree::tidynetwork` objects: the `tree`/`hybrid_major` backbone is laid out with `tree_layout()` and the result adds edge geometry for all network edges, including `hybrid_minor` (2026-12-19, Sat)
+ `tree_and_leaf` now starts from the O(n) root-independent equal-angle layout by default (`initial_layout = "equal_angle_unrooted"`) instead of running the iterative daylight passes; `"daylight"`, `"equal_angle"` and `"ape"` remain available (2026-12-17)
+ the `tree_and_leaf` relaxation loop now runs on contiguous C++ arrays, computes the pairwise tip repulsion with a Barnes-Hut quadtree (`theta`, default 0.5; `theta = 0` keeps the exact O(n^2) loop), stops when the displacement is below `tol` times the layout span, and defaults to `max_iter = 50` instead of 200 (2026-12-17)
+ the depth pass in `.treeAndLeafBuildCache()` is one BFS instead of scanning unresolved nodes level by level (2026-12-17)
+ an explicit `MAX_COUNT` passed to `tree_layout(layout = "daylight")` now runs the iterative daylight passes instead of the O(n) approximation, and `treelayout.verbose` reports when the approximation is used (2026-12-17)

# treelayout 0.1.2.001

+ `layoutEqualAngle()` builds the children index once from the edge matrix instead of calling `child()` for every node; 3,000-tip equal-angle layout went from 0.49 s to 0.04 s, 12,000 tips from 6.1 s to 0.15 s (2026-12-17)
+ `layoutDaylight()` runs whole rounds in compiled code (`src/daylight.cpp`) and no longer stores an O(n^2) subtree table, cutting memory to O(n); above `getOption("treelayout.daylight.exact_max", 1000)` tips it uses a new O(n) root-independent weighted equal-angle layout instead of the iterative passes, and `exact_max = Inf` restores the iterative layout at any size (2026-12-17)
+ `getTreeArcAngles()` no longer builds the full subtree cache (uses `daylightBuildCache(subtrees = FALSE)`) (2026-12-17)

# treelayout 0.1.2

+ nodes with a single child no longer get `NaN` y when `edge.length` is NULL; the cladogram x/y helpers now order nodes with `ape::node.depth(method = 2)` and take internal y from `ape::prop.part()`, so the branches above those nodes stay connected (2026-12-11, #2, ggtree#597)

# treelayout 0.1.1

+ `tree_layout()` and the unrooted/equal-angle layouts build the node table from the `phylo` when the tree class has no `tidytree::as_tibble()` method; `phylo4` (and `phylog`, `igraph`) used to fail with "cannot coerce class 'phylo4' to a data.frame", which broke `ggtree()` on a `phylo4` object (2026-11-30)
+ `calculate_angle()` stays within one turn after `scaleClade()` shifts `y`; it used to pass 360 and send tip labels to the wrong side (2026-10-27, ggtree#647)
+ remove quadratic paths that made deep trees slow in `getYcoord()`, `getXcoord_no_length()`, `getXcoord2()`, `re_assign_ycoord_df()`, the `yscale` helpers and `slanted`: one post-order pass instead of one level per iteration, 1600 ladder tips from 17.7 s to 0.035 s (2026-10-27)
+ `layout = "unrooted"` runs the daylight method; it fell through to the rectangular branch and returned its coordinates while reporting `"unrooted"` (2026-10-27, ggtree#568)
+ `daylight` and `tree_and_leaf` have compiled inner loops, same coordinates as the R reference, 5.8x and 2.9x at 1000 tips; the R versions remain under `options(treelayout.daylight_cpp = FALSE)` (2026-10-27)
+ `tree_layout()` sets `tbl_tree` once in the class vector, not twice (2026-10-27)
+ a layout function returning the wrong shape is reported by name instead of failing with `subscript out of bounds` (2026-10-27)
+ the layouts are iterative; a 3000-tip ladder tree is now a test, guarding the C-stack failure of ggtree#400 (2026-10-27)

# treelayout 0.1.0

First CRAN release. `treelayout` is the layout engine extracted from
[ggtree](https://github.com/YuLab-SMU/ggtree), so that tree coordinates can be
computed without a plotting dependency.

## Public API

+ `tree_layout()` turns a tree into a table of node coordinates, one row per
  node. It handles `phylo`, `treedata`, `multiPhylo` and `hclust`-like objects
  (`hclust`, `dendrogram`, `agnes`, `diana`, `twins`, `linkage`).
+ `get_layout()` reads back the layout name recorded on a result.
+ `layout_names()` lists the layouts `tree_layout()` accepts by name.
+ `clade_geometry()` returns the arc angles and radii of a clade, for code that
  annotates clades.
+ `Date2decimal()` / `decimal2Date()` convert between dates and decimal years,
  for time-scaled trees.
+ `getXcoord2()`, `getYcoord()`, `calculate_angle()`,
  `calculate_branch_mid()`, `re_assign_ycoord_df()` are layout primitives for
  code that changes coordinates after the initial layout and has to recompute
  the derived columns.

## Layouts

Fifteen: `rectangular`, `slanted`, `fan`, `circular`, `inward_circular`,
`radial`, `unrooted`, `equal_angle`, `daylight`, `tree_and_leaf`, `dendrogram`,
`ape`, `ellipse`, `roundrect`, `tidy`.

`unrooted` is an alias for `daylight`, the name ggtree users know; `get_layout()`
records the method that actually ran, `"daylight"`.

A function can be passed as `layout` as well. It is called with the tree
converted to an `igraph` object and must return one `x`/`y` row per node, so
any layout from igraph or graphlayouts can be used.

## Compiled hot paths

`daylight` and `tree_and_leaf` are the only layouts that iterate. Their inner
loops are compiled (Rcpp) and give the same coordinates as the R reference.
Measured single-threaded at 1000 tips, each run in a fresh R process:

+ `daylight` 33.0 s -> 5.7 s, about 5.8x
+ `tree_and_leaf` 52.7 s -> 18.4 s, about 2.9x

The R implementations remain under option `treelayout.daylight_cpp = FALSE` and
the tests compare the two on every platform CI covers.

`tree_and_leaf` is a force-directed relaxation: every tip repels every other on
every iteration, so its cost is quadratic in the number of tips by construction.
That is why its speedup is smaller than `daylight`'s -- the compiled loop
removes interpreter overhead, not the pairwise work.

## Quadratic paths removed

Several loops advanced one tree level per iteration, so their cost grew with
tree depth rather than with the number of nodes. On a ladder-like tree, where
depth is about the tip count, that is quadratic. They now walk a single
post-order pass (`order(ape::node.depth(tree))`, which visits every child before
its parent):

+ `getYcoord()` and `getXcoord_no_length()`, reached by every layout that is not
  unrooted, tidy or external: 1600 ladder tips went from 17.7 s to 0.035 s.
+ `getXcoord2()`, used by `slanted`: 2000 ladder tips, 4.74 s -> 0.038 s.
+ `re_assign_ycoord_df()`: 1200 ladder tips, 21.2 s -> 0.010 s.
+ The `yscale` helpers called `child()` / `parent()` once per node, each of which
  scans the whole edge list: 2000 tips, 5.4 s -> 0.067 s.
+ `slanted` built an `n_tip x n_node` indicator matrix and then summarised it.
  The summaries now accumulate in one pass: 2000 ladder tips, 4.8 s -> 0.038 s.

`daylight` also reuses its angle scratch buffer instead of allocating one per
subtree (46 MB per round at 1000 tips), and runs its rotation loop on a plain
data frame rather than a `tbl_df`.

## Notes on the extraction

+ No plotting dependency: the package imports only `ape`, `tidytree`, `tibble`,
  `dplyr`, `rlang`, `stats`, `methods`, `utils` and `Rcpp`. `igraph` is in
  `Suggests` and is only needed when a layout function is passed.
+ Coordinates are identical to ggtree 4.3.1 for all fifteen layouts, verified in
  `ggtree`'s own test suite.
+ `layoutDaylight()` runs up to `MAX_COUNT` rounds and stops when the average
  angle change drops below `MINIMUM_AVERAGE_ANGLE_CHANGE`. An attempt to also
  stop as soon as a round stopped improving was reverted: on trees that keep
  oscillating it moved the geometry by up to the full x range, and those trees
  were not converging anyway.
+ The per-round "Average angle change" message from `layoutDaylight()` is behind
  `getOption("treelayout.verbose")`, so layouts are quiet by default.
+ The internal functions carry roxygen comments but `@noRd`, so they stay
  documented in the source without producing help pages.
