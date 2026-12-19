## Layout for explicit tidynetwork objects.
##
## The backbone (tree + hybrid_major edges) is turned into a phylo with
## canonical node ids 1..N and laid out with tree_layout(). Minor edges are
## geometry only: they are reported in the edge table but never move a node.

#' Lay out an explicit phylogenetic network
#'
#' Compute coordinates for an explicit `tidynetwork`. The spanning backbone
#' consists of all `tree` and `hybrid_major` edges; it is laid out with
#' [tree_layout()] in the requested rectangular layout. `hybrid_minor` edges
#' are kept in the returned edge table (with endpoint coordinates) but do not
#' affect node positions.
#'
#' @param model an explicit `tidynetwork` object. Split networks are rejected.
#' @param layout layout name. Only `"rectangular"` is currently supported.
#' @param branch.length either `"length"` (use `edges$length`, the default) or
#'   `"none"` (cladogram). Missing backbone edge lengths are handled exactly as
#'   in [tree_layout()]: they trigger a warning and the backbone falls back to
#'   the cladogram layout.
#' @param ... further arguments passed to [tree_layout()], e.g. `ladderize`,
#'   `right`, `root.position` or `yscale`.
#'
#' @return A list of class `"network_layout"` with two components:
#'   \describe{
#'     \item{nodes}{a tibble with one row per model node and columns `node`,
#'       `parent`, `x`, `y`, `branch`, `angle`, `isTip`, `label`, `is_hybrid`
#'       plus any extra node columns. `parent` is the backbone (major) incoming
#'       parent; the root's parent is itself, matching [tree_layout()].}
#'     \item{edges}{a tibble with one row per model edge and columns `edge_id`,
#'       `from`, `to`, `from_x`, `from_y`, `to_x`, `to_y`, `length`, `gamma`,
#'       `edge_type` plus any extra edge columns. `edge_id` is a sequential
#'       identifier following the order of the model edge table.}
#'   }
#'   The `"layout"` attribute records the layout used. Original node ids are
#'   preserved; intermediate phylo ids are internal and never exposed.
#'
#' @examples
#' \dontrun{
#' net <- tidytree::tidynetwork(nodes, edges)
#' res <- network_layout(net)
#' }
#'
#' @export
network_layout <- function(model, layout = "rectangular",
                           branch.length = "length", ...) {
    if (!inherits(model, "tidynetwork"))
        stop("`model` must be a tidynetwork object", call. = FALSE)
    if (!identical(model$type, "explicit"))
        stop("`network_layout()` only supports explicit tidynetwork objects; ",
             "split networks are not supported", call. = FALSE)
    if (!is.character(layout) || length(layout) != 1L || is.na(layout) ||
        layout != "rectangular")
        stop("`layout` must be 'rectangular'; other layouts are not supported ",
             "for networks", call. = FALSE)
    if (!is.character(branch.length) || length(branch.length) != 1L ||
        is.na(branch.length) || !branch.length %in% c("length", "none"))
        stop("`branch.length` must be 'length' or 'none'", call. = FALSE)

    nodes <- tibble::as_tibble(model$nodes)
    edges <- tibble::as_tibble(model$edges)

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
        edge.length = backbone$length
    )
    class(phylo) <- "phylo"

    bl <- if (identical(branch.length, "none")) "none" else "branch.length"
    lay <- tree_layout(phylo, layout = "rectangular", branch.length = bl, ...)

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
