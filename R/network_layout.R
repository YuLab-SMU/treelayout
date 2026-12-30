## Layout for tidynetwork objects.
##
## Explicit networks: the backbone (tree + hybrid_major edges) is turned into a
## phylo with canonical node ids 1..N and laid out with tree_layout(). Minor
## edges are geometry only: they are reported in the edge table but never move
## a node.
##
## Split networks: coordinates are computed with an equal-angle algorithm from
## the split system (weights and circular split order), without a runtime
## dependency on phangorn or ape's network code.

#' Lay out a phylogenetic network
#'
#' Compute coordinates for an explicit or split `tidynetwork`.
#'
#' For an explicit network the spanning backbone consists of all `tree` and
#' `hybrid_major` edges; it is laid out with [tree_layout()]. `hybrid_minor`
#' edges are kept in the returned edge table (with endpoint coordinates) but do
#' not affect node positions.
#'
#' For a split network the coordinates are computed directly from the split
#' system using an equal-angle algorithm: each split has a direction given by
#' the circular mean of its (short-wise) tip positions and a length given by
#' its weight, and node coordinates are propagated along the acyclic edge
#' orientation `from -> to`. No plotting or phangorn dependency is needed.
#'
#' @param model a `tidytree::tidynetwork` object, either explicit or split. For
#'   split networks `splits` must be present and `edges` must contain a
#'   `split_id` column indexing into `splits`.
#' @param layout layout name. `NULL` (the default) resolves to `"rectangular"`
#'   for explicit networks and `"equal_angle"` for split networks. Explicit
#'   networks accept `"rectangular"` or `"slanted"`; split networks accept only
#'   `"equal_angle"`.
#' @param branch.length either `"length"` (use `edges$length`, the default) or
#'   `"none"` (cladogram). For explicit networks missing backbone edge lengths
#'   are handled as in [tree_layout()]: they trigger a warning and the backbone
#'   falls back to the cladogram layout. For split networks `"length"` uses the
#'   split weights (the `weights` attribute of `splits` when present, otherwise
#'   a non-missing edge length per split, falling back to 1); `"none"` uses
#'   unit weights for every split.
#' @param ... further arguments passed to [tree_layout()] for explicit
#'   networks, e.g. `ladderize`, `right`, `root.position` or `yscale`. Ignored
#'   for split networks.
#'
#' @return A list of class `"network_layout"` with two components:
#'   \describe{
#'     \item{nodes}{a tibble with one row per model node and columns `node`,
#'       `parent`, `x`, `y`, `branch`, `angle`, `isTip`, `label`, `is_hybrid`
#'       plus any extra node columns. For explicit networks `parent` is the
#'       backbone (major) incoming parent and the root's parent is itself,
#'       matching [tree_layout()]. For split networks `parent` is the unique
#'       neighbour for tip nodes (so `geom_tiplab()` can derive the outward
#'       label angle) and `NA_integer_` for internal nodes; `branch` is
#'       `NA_real_` and `angle` is `0`.}
#'     \item{edges}{a tibble with one row per model edge and columns `edge_id`,
#'       `from`, `to`, `from_x`, `from_y`, `to_x`, `to_y`, `length`, `gamma`,
#'       `edge_type` plus any extra edge columns (including `split_id` for
#'       split networks). `edge_id` is a sequential identifier following the
#'       order of the model edge table.}
#'   }
#'   The `"layout"` attribute records the layout used. Original node ids are
#'   preserved; intermediate ids are internal and never exposed.
#'
#' @examples
#' \dontrun{
#' net <- tidytree::tidynetwork(nodes, edges)
#' res <- network_layout(net)
#' }
#'
#' @export
network_layout <- function(model, layout = NULL,
                           branch.length = "length", ...) {
    if (!inherits(model, "tidynetwork"))
        stop("`model` must be a tidynetwork object", call. = FALSE)
    if (!is.character(model$type) || length(model$type) != 1L ||
        is.na(model$type) || !model$type %in% c("explicit", "split"))
        stop("`model$type` must be 'explicit' or 'split'", call. = FALSE)
    if (is.null(layout))
        layout <- if (identical(model$type, "split")) "equal_angle"
                  else "rectangular"
    if (!is.character(layout) || length(layout) != 1L || is.na(layout))
        stop("`layout` must be a single layout name", call. = FALSE)
    if (identical(model$type, "explicit")) {
        if (!layout %in% c("rectangular", "slanted"))
            stop("`layout` must be 'rectangular' or 'slanted' for explicit ",
                 "networks", call. = FALSE)
    } else if (!identical(layout, "equal_angle")) {
        stop("`layout` must be 'equal_angle' for split networks", call. = FALSE)
    }
    if (!is.character(branch.length) || length(branch.length) != 1L ||
        is.na(branch.length) || !branch.length %in% c("length", "none"))
        stop("`branch.length` must be 'length' or 'none'", call. = FALSE)

    if (identical(model$type, "split"))
        return(.network_layout_split(model, layout, branch.length))

    has_length_col <- "length" %in% names(model$edges)
    nodes <- tibble::as_tibble(model$nodes)
    edges <- tibble::as_tibble(model$edges)
    if (!"label" %in% names(nodes)) nodes$label <- NA_character_
    if (!"is_hybrid" %in% names(nodes)) nodes$is_hybrid <- FALSE
    if (!"length" %in% names(edges)) edges$length <- NA_real_
    if (!"gamma" %in% names(edges)) edges$gamma <- NA_real_
    if (!"edge_type" %in% names(edges)) edges$edge_type <- "tree"

    ## backbone = spanning tree of the network
    backbone <- edges[edges$edge_type %in% c("tree", "hybrid_major"),
                      , drop = FALSE]
    if (!nrow(backbone))
        stop("the network has no backbone edges", call. = FALSE)

    ids <- nodes$node
    N <- length(ids)
    has_out <- ids %in% backbone$from
    tip_ids <- ids[!has_out]
    int_ids <- ids[has_out]

    ## ape numbers the root Ntip + 1 and requires tips 1..Ntip. Putting the
    ## root first among internal nodes is what makes the intermediate phylo
    ## valid: otherwise ladderize() can segfault.
    root <- ids[!ids %in% backbone$to]
    if (length(root) != 1L)
        stop("the network backbone must have exactly one root", call. = FALSE)
    int_ids <- c(root, int_ids[int_ids != root])

    ## The identity mapping is only safe when the ids are already canonical
    ## AND the root is Ntip + 1; otherwise remap so that it is.
    canonical <- setequal(ids, seq_len(N)) &&
        setequal(tip_ids, seq_len(length(tip_ids))) &&
        identical(as.integer(root), length(tip_ids) + 1L)
    orig <- if (canonical) seq_len(N) else c(tip_ids, int_ids)
    id_map <- seq_along(orig)
    names(id_map) <- as.character(orig)

    ## tip labels in canonical tip order (1..n_tip); synthetic where absent
    tip_order <- tip_ids[order(id_map[as.character(tip_ids)])]
    tip_labels <- nodes$label[match(tip_order, ids)]
    tip_labels[is.na(tip_labels)] <- paste0("tip", which(is.na(tip_labels)))
    if (anyDuplicated(tip_labels))
        tip_labels <- paste0(tip_labels, "_", seq_along(tip_labels))

    phylo <- list(
        edge = cbind(id_map[as.character(backbone$from)],
                     id_map[as.character(backbone$to)]),
        tip.label = tip_labels,
        Nnode = length(int_ids),
        edge.length = if (!has_length_col || identical(branch.length, "none")) NULL else backbone$length
    )
    class(phylo) <- "phylo"

    bl <- if (identical(branch.length, "none")) "none" else "branch.length"
    lay <- tree_layout(phylo, layout = layout, branch.length = bl, ...)

    ## map canonical coordinates back to the original node ids
    coord <- list(
        node = orig[lay$node],
        parent = orig[lay$parent],
        x = lay$x,
        y = lay$y,
        branch = lay$branch,
        angle = lay$angle
    )

    ## keep the original node columns, add the layout columns
    geom_cols <- c("node", "parent", "x", "y", "branch", "angle")
    for (nm in geom_cols) {
        if (nm %in% names(nodes) && nm != "node")
            nodes[[nm]] <- NULL
    }
    idx <- match(nodes$node, coord$node)
    for (nm in setdiff(geom_cols, "node"))
        nodes[[nm]] <- coord[[nm]][idx]
    if (!"isTip" %in% names(nodes)) nodes$isTip <- !nodes$node %in% backbone$from
    node_cols <- c("node", "parent", "x", "y", "branch", "angle",
                   "isTip", "label", "is_hybrid")
    nodes <- nodes[, c(node_cols, setdiff(names(nodes), node_cols)), drop = FALSE]

    ## edge geometry: endpoints read from the laid-out node table
    edges$edge_id <- seq_len(nrow(edges))
    from_idx <- match(edges$from, nodes$node)
    to_idx <- match(edges$to, nodes$node)
    edges$from_x <- nodes$x[from_idx]
    edges$from_y <- nodes$y[from_idx]
    edges$to_x <- nodes$x[to_idx]
    edges$to_y <- nodes$y[to_idx]
    edge_cols <- c("edge_id", "from", "to", "from_x", "from_y",
                   "to_x", "to_y", "length", "gamma", "edge_type")
    edges <- edges[, c(edge_cols, setdiff(names(edges), edge_cols)), drop = FALSE]

    res <- list(nodes = tibble::as_tibble(nodes),
                edges = tibble::as_tibble(edges))
    class(res) <- "network_layout"
    attr(res, "layout") <- layout
    res
}

## Equal-angle layout for split networks.
##
## Tips are canonically numbered 1..n (and internal nodes n+1..N) for the
## computation, then coordinates are mapped back to the original node ids.
## The split graph's stored `from -> to` orientation must be acyclic.
.network_layout_split <- function(model, layout, branch.length) {
    nodes <- tibble::as_tibble(model$nodes)
    edges <- tibble::as_tibble(model$edges)
    splits <- model$splits

    if (!"node" %in% names(nodes) || !"isTip" %in% names(nodes))
        stop("`model$nodes` must contain `node` and `isTip` columns",
             call. = FALSE)
    if (!all(c("from", "to") %in% names(edges)))
        stop("`model$edges` must contain `from` and `to` columns",
             call. = FALSE)
    if (is.null(splits) || !is.list(splits))
        stop("split network layout requires a `splits` list in the ",
             "tidynetwork object", call. = FALSE)
    if (!"split_id" %in% names(edges))
        stop("split network layout requires a `split_id` column in `edges`",
             call. = FALSE)

    sid <- edges$split_id
    if (!is.numeric(sid) || anyNA(sid) || any(sid != as.integer(sid)) ||
        any(sid < 1L | sid > length(splits)))
        stop("`split_id` must index into `splits` (1..", length(splits), ")",
             call. = FALSE)
    sid <- as.integer(sid)

    if (!"label" %in% names(nodes)) nodes$label <- NA_character_
    if (!"is_hybrid" %in% names(nodes)) nodes$is_hybrid <- FALSE
    if (!"length" %in% names(edges)) edges$length <- NA_real_
    if (!"gamma" %in% names(edges)) edges$gamma <- NA_real_
    if (!"edge_type" %in% names(edges)) edges$edge_type <- "split"

    ids <- nodes$node
    if (anyNA(ids) || anyDuplicated(ids))
        stop("`nodes$node` must be unique and non-missing", call. = FALSE)
    if (!all(c(edges$from, edges$to) %in% ids))
        stop("edges refer to unknown node ids", call. = FALSE)

    ## canonical numbering: tips first (1..n), then internal nodes (n+1..N)
    tip_ids <- ids[nodes$isTip]
    n <- length(tip_ids)
    if (n < 1L)
        stop("a split network must have at least one tip", call. = FALSE)
    int_ids <- ids[!nodes$isTip]
    N <- length(ids)
    canonical <- setequal(ids, seq_len(N)) && setequal(tip_ids, seq_len(n))
    orig <- if (canonical) seq_len(N) else c(tip_ids, int_ids)
    id_map <- seq_along(orig)
    names(id_map) <- as.character(orig)

    edge_from <- unname(id_map[as.character(edges$from)])
    edge_to <- unname(id_map[as.character(edges$to)])
    if (anyNA(edge_from) || anyNA(edge_to))
        stop("edges refer to unknown node ids", call. = FALSE)

    ## remap the split members (tip node ids) to canonical tip numbers
    splits_can <- vector("list", length(splits))
    for (p in seq_along(splits)) {
        s <- splits[[p]]
        if ((!is.numeric(s) && !is.integer(s)) || !length(s))
            stop("split ", p, " must be a non-empty integer vector",
                 call. = FALSE)
        s <- unique(as.integer(s))
        if (anyNA(s) || any(!s %in% tip_ids))
            stop("split ", p, " must contain only tip node ids",
                 call. = FALSE)
        splits_can[[p]] <- unname(id_map[as.character(s)])
    }

    cycle <- attr(splits, "cycle")
    if (is.null(cycle)) {
        cycle_can <- seq_len(n)
    } else {
        if (!is.numeric(cycle) && !is.integer(cycle))
            stop("the `cycle` attribute of `splits` must be an integer ",
                 "vector of tip node ids", call. = FALSE)
        cycle <- as.integer(cycle)
        if (anyNA(cycle) || any(!cycle %in% tip_ids))
            stop("the `cycle` attribute of `splits` must contain only tip ",
                 "node ids", call. = FALSE)
        cycle_can <- unname(id_map[as.character(cycle)])
        if (length(cycle_can) != n || !setequal(cycle_can, seq_len(n)))
            stop("the `cycle` attribute of `splits` must be a permutation ",
                 "of all tips", call. = FALSE)
    }

    ## split weights
    if (identical(branch.length, "none")) {
        weights <- rep(1, length(splits))
    } else {
        w <- attr(splits, "weights", exact = TRUE)
        if (is.null(w)) w <- attr(splits, "weight", exact = TRUE)
        if (!is.null(w) && is.numeric(w) && length(w) == length(splits) &&
            all(is.finite(w))) {
            weights <- as.numeric(w)
        } else {
            edges_by_sid <- split(edges$length, sid)
            weights <- rep(1, length(splits))
            for (nm_s in names(edges_by_sid)) {
                len <- edges_by_sid[[nm_s]]
                len <- len[is.finite(len)]
                if (length(len)) weights[as.integer(nm_s)] <- len[1L]
            }
        }
    }

    ## direction of each split: circular mean of its short-wise tip positions
    angle <- numeric(length(splits))
    for (p in seq_along(splits)) {
        s <- splits_can[[p]]
        if (2L * length(s) > n ||
            (2L * length(s) == n && s[1L] != 1L)) {
            s <- setdiff(seq_len(n), s)
        }
        if (!length(s))
            stop("split ", p, " is trivial (it contains all tips)",
                 call. = FALSE)
        pos <- match(s, cycle_can)
        angle[p] <- atan2(mean(sin(2 * pi * (pos - 1) / n)),
                          mean(cos(2 * pi * (pos - 1) / n)))
    }

    ## O(N + E) outgoing edge adjacency + Kahn topological sort
    out_edges <- vector("list", N)
    if (length(edge_from) > 0L) {
        sp_out <- split(seq_along(edge_from), edge_from)
        out_edges[as.integer(names(sp_out))] <- sp_out
    }
    indeg <- tabulate(edge_to, nbins = N)
    queue <- integer(N)
    zero_in <- which(indeg == 0L)
    qt <- length(zero_in)
    if (qt > 0L) queue[seq_len(qt)] <- zero_in
    qh <- 1L
    topo <- integer(N)
    ntopo <- 0L
    while (qh <= qt) {
        v <- queue[qh]
        qh <- qh + 1L
        ntopo <- ntopo + 1L
        topo[ntopo] <- v
        rows <- out_edges[[v]]
        for (i in rows) {
            u <- edge_to[i]
            indeg[u] <- indeg[u] - 1L
            if (indeg[u] == 0L) {
                qt <- qt + 1L
                queue[qt] <- u
            }
        }
    }
    if (ntopo != N)
        stop("the split edge orientation has a directed cycle; `edges$from` -> ",
             "`edges$to` must be acyclic for the equal-angle layout",
             call. = FALSE)

    coord_x <- numeric(N)
    coord_y <- numeric(N)
    dx_s <- weights * cos(angle)
    dy_s <- weights * sin(angle)
    for (k in seq_len(ntopo)) {
        v <- topo[k]
        rows <- out_edges[[v]]
        if (!length(rows)) next
        fx <- coord_x[v]
        fy <- coord_y[v]
        to_v <- edge_to[rows]
        p_v <- sid[rows]
        coord_x[to_v] <- fx + dx_s[p_v]
        coord_y[to_v] <- fy + dy_s[p_v]
    }

    ## map canonical coordinates back to the original node ids
    canon_idx <- unname(id_map[as.character(nodes$node)])
    nodes$x <- coord_x[canon_idx]
    nodes$y <- coord_y[canon_idx]
    ## For split networks there is no rooted parent. Give tips their single
    ## neighbour as `parent` so that tip-label orientation in ggtree can use
    ## the direction from that neighbour to the tip; internal nodes stay NA.
    incident_from <- c(edges$from, edges$to)
    incident_to <- c(edges$to, edges$from)
    incident <- split(incident_to, incident_from)
    nodes$parent <- vapply(seq_len(nrow(nodes)), function(i) {
        if (!isTRUE(nodes$isTip[i]))
            return(NA_integer_)
        nb <- incident[[as.character(nodes$node[i])]]
        if (length(nb) == 1L) as.integer(nb) else NA_integer_
    }, integer(1))
    nodes$branch <- rep(NA_real_, nrow(nodes))
    nodes$angle <- rep(0, nrow(nodes))
    if (!"label" %in% names(nodes)) nodes$label <- NA_character_
    if (!"is_hybrid" %in% names(nodes)) nodes$is_hybrid <- FALSE
    node_cols <- c("node", "parent", "x", "y", "branch", "angle",
                   "isTip", "label", "is_hybrid")
    nodes <- nodes[, c(node_cols, setdiff(names(nodes), node_cols)), drop = FALSE]

    ## edge geometry: endpoints read from the laid-out node table
    edges$edge_id <- seq_len(nrow(edges))
    from_idx <- match(edges$from, nodes$node)
    to_idx <- match(edges$to, nodes$node)
    edges$from_x <- nodes$x[from_idx]
    edges$from_y <- nodes$y[from_idx]
    edges$to_x <- nodes$x[to_idx]
    edges$to_y <- nodes$y[to_idx]
    edge_cols <- c("edge_id", "from", "to", "from_x", "from_y",
                   "to_x", "to_y", "length", "gamma", "edge_type")
    edges <- edges[, c(edge_cols, setdiff(names(edges), edge_cols)), drop = FALSE]

    res <- list(nodes = tibble::as_tibble(nodes),
                edges = tibble::as_tibble(edges))
    class(res) <- "network_layout"
    attr(res, "layout") <- layout
    res
}
