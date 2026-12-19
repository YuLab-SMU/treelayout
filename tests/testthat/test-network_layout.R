## network_layout() needs the dev tidytree that provides tidynetwork().
net_skip <- function() {
    if (!exists("tidynetwork", envir = asNamespace("tidytree")))
        skip("tidynetwork requires a newer tidytree")
}

net_from_phylo <- function(tr) {
    x <- tidytree::as_tibble(tr)
    r <- tidytree::rootnode(tr)
    e <- x[x$node != r, ]
    nodes <- data.frame(node = x$node, label = x$label)
    edges <- data.frame(from = e$parent, to = e$node,
                        length = e$branch.length, edge_type = "tree")
    tidytree::tidynetwork(nodes, edges)
}

one_hybrid_net <- function() {
    nodes <- data.frame(node = 1:6,
                        label = c("a", "b", "c", "d", "e", "f"))
    edges <- data.frame(
        from      = c(1L, 1L, 2L, 3L, 3L, 4L),
        to        = c(2L, 3L, 4L, 4L, 5L, 6L),
        length    = c(1, 1, 0.8, 0.5, 1, 0.6),
        gamma     = c(NA, NA, 0.3, 0.7, NA, NA),
        edge_type = c("tree", "tree", "hybrid_minor", "hybrid_major",
                      "tree", "tree"))
    tidytree::tidynetwork(nodes, edges)
}

test_that("one-hybrid network gives a complete, finite layout", {
    net_skip()
    net <- one_hybrid_net()
    res <- network_layout(net)

    expect_s3_class(res, "network_layout")
    expect_setequal(names(res), c("nodes", "edges"))
    expect_identical(attr(res, "layout"), "rectangular")

    n <- res$nodes
    e <- res$edges
    expect_s3_class(n, "tbl_df")
    expect_equal(nrow(n), 6L)
    expect_true(all(c("node", "parent", "x", "y", "branch", "angle",
                      "isTip", "label", "is_hybrid") %in% names(n)))
    expect_equal(n$node, net$nodes$node)
    expect_equal(n$is_hybrid, net$nodes$is_hybrid)
    for (nm in c("x", "y", "branch", "angle"))
        expect_true(all(is.finite(n[[nm]])), info = nm)

    expect_equal(nrow(e), nrow(net$edges))
    expect_true(all(c("edge_id", "from", "to", "from_x", "from_y",
                      "to_x", "to_y", "length", "gamma", "edge_type") %in% names(e)))
    expect_setequal(e$from, net$edges$from)
    expect_setequal(e$to, net$edges$to)
    expect_equal(e$edge_id, seq_len(nrow(e)))

    ## edge endpoints are exactly the laid-out node coordinates
    expect_equal(e$from_x, n$x[match(e$from, n$node)])
    expect_equal(e$from_y, n$y[match(e$from, n$node)])
    expect_equal(e$to_x, n$x[match(e$to, n$node)])
    expect_equal(e$to_y, n$y[match(e$to, n$node)])

    ## hybrid major/minor edges are present, with matching endpoints
    hyb <- e[e$edge_type %in% c("hybrid_major", "hybrid_minor"), ]
    expect_equal(nrow(hyb), 2L)
    expect_equal(hyb$to_x, n$x[match(hyb$to, n$node)])
    expect_equal(hyb$gamma, c(0.3, 0.7))

    ## root parent is itself, as in tree_layout()
    root <- setdiff(net$nodes$node, net$edges$to)
    expect_equal(n$parent[match(root, n$node)], root)
})

test_that("tree-only network matches tree_layout on the equivalent phylo", {
    net_skip()
    set.seed(11)
    tr <- ape::rtree(10, tip.label = paste0("t", 1:10))
    net <- net_from_phylo(tr)
    res <- network_layout(net)
    ref <- tree_layout(tr)

    expect_equal(res$nodes$node, ref$node)
    expect_equal(res$nodes$x, ref$x)
    expect_equal(res$nodes$y, ref$y)
    expect_equal(res$nodes$branch, ref$branch)
    expect_equal(res$nodes$angle, ref$angle)
    expect_equal(res$nodes$parent, ref$parent)
    expect_equal(res$nodes$isTip, ref$isTip)
    expect_equal(nrow(res$edges), nrow(tr$edge))
})

test_that("multiple hybrids with non-canonical node ids work", {
    net_skip()
    nodes <- data.frame(node = c(11L, 22L, 33L, 44L, 55L, 66L, 77L, 88L, 99L),
                        label = letters[1:9])
    edges <- data.frame(
        from      = c(11L, 11L, 22L, 33L, 22L, 44L, 33L, 55L, 66L, 77L),
        to        = c(22L, 33L, 44L, 44L, 55L, 66L, 77L, 77L, 88L, 99L),
        length    = rep(1, 10),
        gamma     = c(NA, NA, 0.6, 0.4, NA, NA, 0.7, 0.3, NA, NA),
        edge_type = c("tree", "tree", "hybrid_major", "hybrid_minor",
                      "tree", "tree", "hybrid_major", "hybrid_minor",
                      "tree", "tree"))
    net <- tidytree::tidynetwork(nodes, edges)
    res <- network_layout(net)

    expect_equal(res$nodes$node, nodes$node)
    expect_equal(sum(res$nodes$is_hybrid), 2L)
    expect_true(all(is.finite(res$nodes$x)))
    expect_true(all(is.finite(res$nodes$y)))
    expect_equal(nrow(res$edges), nrow(edges))
    expect_setequal(res$edges$from, edges$from)
    expect_setequal(res$edges$to, edges$to)
    expect_equal(res$edges$from_x,
                 res$nodes$x[match(res$edges$from, res$nodes$node)])
    expect_equal(res$edges$to_y,
                 res$nodes$y[match(res$edges$to, res$nodes$node)])
})

test_that("branch.length = 'none' gives a cladogram", {
    net_skip()
    set.seed(3)
    tr <- ape::rtree(8, tip.label = paste0("t", 1:8))
    tr$edge.length <- runif(nrow(tr$edge), 0.1, 3)
    net <- net_from_phylo(tr)

    a <- network_layout(net, branch.length = "none")
    b <- network_layout(net, branch.length = "length")
    expect_false(isTRUE(all.equal(a$nodes$x, b$nodes$x)))

    ref <- tree_layout(tr, branch.length = "none")
    expect_equal(a$nodes$x, ref$x)
    expect_equal(a$nodes$y, ref$y)
})

test_that("missing backbone lengths fall back to the cladogram", {
    net_skip()
    net <- one_hybrid_net()
    net$edges$length[c(1, 2)] <- NA_real_
    expect_warning(res <- network_layout(net), "NA")
    expect_true(all(is.finite(res$nodes$x)))
    expect_true(all(is.finite(res$nodes$y)))
})

test_that("invalid inputs are rejected clearly", {
    net_skip()
    nodes <- data.frame(node = 1:5, label = letters[1:5])
    edges <- data.frame(from = rep(5L, 4), to = 1:4, length = 1:4,
                        split_id = c(1L, 1L, 2L, 2L))
    sp <- tidytree::tidynetwork(nodes, edges, type = "split",
                                splits = list(c(1L, 2L), c(3L, 4L)))
    expect_error(network_layout(sp), "split network")
    expect_error(network_layout(ape::rtree(5)), "tidynetwork")
    expect_error(network_layout(one_hybrid_net(), layout = "circular"),
                 "rectangular")
    expect_error(network_layout(one_hybrid_net(), branch.length = "bogus"),
                 "branch.length")
})

## A network whose root is last among internal nodes in the node table used to
## be mapped to an ape id other than Ntip + 1; ladderize() then segfaulted.
root_last_parts <- function() {
    nodes <- tibble::tibble(
        node = c(101L, 102L, 103L, 104L, 201L, 202L, 204L, 205L),
        label = c("a", "b", "c", "d", "n201", "H202", "n204", "root"))
    edges <- tibble::tibble(
        from = c(205L, 205L, 201L, 201L, 204L, 204L, 202L, 201L),
        to   = c(201L, 204L, 101L, 102L, 103L, 202L, 104L, 202L),
        length = c(0.5, 0.6, 0.4, 0.3, 0.8, 0.2, 0.9, 0.1),
        gamma = c(NA, NA, NA, NA, NA, 0.7, NA, 0.3),
        edge_type = c("tree", "tree", "tree", "tree", "tree",
                      "hybrid_major", "tree", "hybrid_minor"))
    list(nodes = nodes, edges = edges)
}

root_last_x <- c("101" = 0.9, "102" = 0.8, "103" = 1.4, "104" = 1.7,
                 "201" = 0.5, "202" = 0.8, "204" = 0.6, "205" = 0)

test_that("a root at the end of the node table is mapped to Ntip+1", {
    net_skip()
    p <- root_last_parts()
    res <- network_layout(tidytree::tidynetwork(p$nodes, p$edges))
    expect_equal(setNames(res$nodes$x, as.character(res$nodes$node)), root_last_x)
    expect_true(all(is.finite(res$nodes$y)))
    root <- 205L
    expect_equal(res$nodes$parent[match(root, res$nodes$node)], root)
})

test_that("shuffling node-table rows keeps a non-canonical network valid", {
    net_skip()
    p <- root_last_parts()
    set.seed(99)
    ord <- sample(seq_len(nrow(p$nodes)))
    res <- network_layout(tidytree::tidynetwork(p$nodes[ord, ], p$edges))
    expect_equal(res$nodes$node, p$nodes$node[ord])
    expect_equal(res$nodes$x, unname(root_last_x[as.character(res$nodes$node)]))
    expect_true(all(is.finite(res$nodes$y)))
    expect_equal(nrow(res$edges), nrow(p$edges))
})

test_that("canonical ids with a root other than Ntip+1 are remapped", {
    net_skip()
    ## ids 1..6 and tips 1..3 are canonical, but the root is 6, not 4
    nodes <- data.frame(node = 1:6, label = letters[1:6])
    edges <- data.frame(from = c(6L, 6L, 4L, 4L, 5L),
                        to   = c(4L, 5L, 1L, 2L, 3L),
                        length = c(0.5, 0.4, 0.2, 0.3, 0.7),
                        edge_type = "tree")
    net <- tidytree::tidynetwork(nodes, edges)
    res <- network_layout(net)

    expect_equal(res$nodes$node, 1:6)
    expect_true(all(is.finite(res$nodes$x)))
    expect_equal(res$nodes$parent[match(6L, res$nodes$node)], 6L)
    expect_equal(res$nodes$x[match(c(4L, 5L, 1L, 2L, 3L), res$nodes$node)],
                 c(0.5, 0.4, 0.7, 0.8, 1.1))
})
