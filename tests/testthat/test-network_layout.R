## network_layout() needs the dev tidytree that provides tidynetwork().
net_skip <- function() {
    if (!exists("tidynetwork", envir = asNamespace("tidytree")))
        skip("tidynetwork requires a newer tidytree")
}

## Build a realistic split fixture from phangorn::neighborNet and convert it
## locally, so treelayout does not need treeio (or phangorn) at runtime.
neighborNet_fixture <- function(seed = 1, n = 8) {
    set.seed(seed)
    m <- matrix(stats::runif(n * n), n, n)
    m <- (m + t(m)) / 2
    diag(m) <- 0
    phangorn::neighborNet(stats::as.dist(m))
}

split_tidynetwork_from_networx <- function(net) {
    ntips <- length(net$tip.label)
    nnode <- net$Nnode
    ids <- seq_len(as.integer(ntips + nnode))
    node_label <- rep(NA_character_, length(ids))
    node_label[seq_len(ntips)] <- as.character(net$tip.label)
    if (!is.null(net$node.label))
        node_label[seq_len(nnode) + ntips] <- as.character(net$node.label)
    nodes <- data.frame(node = ids, label = node_label,
                        isTip = ids <= ntips,
                        is_hybrid = rep(FALSE, length(ids)))
    edge <- net$edge
    edges <- data.frame(
        from = as.integer(edge[, 1L]),
        to = as.integer(edge[, 2L]),
        length = if (is.null(net$edge.length)) rep(NA_real_, nrow(edge))
                 else as.numeric(net$edge.length),
        gamma = rep(NA_real_, nrow(edge)),
        edge_type = rep("split", nrow(edge))
    )
    if (!is.null(net$splitIndex))
        edges$split_id <- as.integer(net$splitIndex)
    tidytree::tidynetwork(nodes, edges, type = "split",
                          rooted = FALSE, directed = FALSE,
                          splits = net$splits)
}

relabel_split_tidynetwork <- function(net, id_fun = function(x) x * 10L + 7L) {
    map <- stats::setNames(id_fun(net$nodes$node),
                           as.character(net$nodes$node))
    nodes <- net$nodes
    nodes$node <- unname(map[as.character(nodes$node)])
    nodes$extra_node <- paste0("old", net$nodes$node)
    edges <- net$edges
    edges$from <- unname(map[as.character(edges$from)])
    edges$to <- unname(map[as.character(edges$to)])
    edges$extra_edge <- seq_len(nrow(edges))

    sp_attr <- attributes(net$splits)
    splits <- lapply(net$splits, function(s) unname(map[as.character(s)]))
    attributes(splits) <- sp_attr
    if (!is.null(sp_attr$cycle))
        attr(splits, "cycle") <- unname(map[as.character(sp_attr$cycle)])

    tidytree::tidynetwork(nodes, edges, type = "split",
                          rooted = FALSE, directed = FALSE,
                          splits = splits)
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

test_that("slanted layout is supported", {
    net_skip()
    set.seed(11)
    tr <- ape::rtree(10, tip.label = paste0("t", 1:10))
    net <- net_from_phylo(tr)

    a <- network_layout(net, layout = "slanted")
    expect_identical(attr(a, "layout"), "slanted")
    ref <- tree_layout(tr, layout = "slanted")
    expect_equal(a$nodes$x, ref$x)
    expect_equal(a$nodes$y, ref$y)
    expect_equal(a$nodes$branch, ref$branch)
    expect_equal(a$nodes$angle, ref$angle)

    net_h <- one_hybrid_net()
    h <- network_layout(net_h, layout = "slanted")
    expect_true(all(is.finite(h$nodes$x)))
    expect_true(all(is.finite(h$nodes$y)))
    expect_equal(nrow(h$edges), nrow(net_h$edges))
    expect_equal(h$edges$to_x,
                 h$nodes$x[match(h$edges$to, h$nodes$node)])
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
    expect_identical(attr(network_layout(sp), "layout"), "equal_angle")
    expect_error(network_layout(sp, layout = "rectangular"), "equal_angle")
    expect_error(network_layout(sp, layout = "slanted"), "equal_angle")

    no_id <- sp
    no_id$edges$split_id <- NULL
    expect_error(network_layout(no_id), "split_id")
    bad_id <- sp
    bad_id$edges$split_id[1] <- 99L
    expect_error(network_layout(bad_id), "split_id")
    no_splits <- sp
    no_splits$splits <- NULL
    expect_error(network_layout(no_splits), "splits")

    expect_error(network_layout(ape::rtree(5)), "tidynetwork")
    expect_error(network_layout(one_hybrid_net(), layout = "circular"),
                 "rectangular")
    expect_error(network_layout(one_hybrid_net(), layout = "equal_angle"),
                 "rectangular")
    expect_error(network_layout(one_hybrid_net(), branch.length = "bogus"),
                 "branch.length")
})

test_that("split network equal-angle layout is complete and finite", {
    net_skip()
    skip_if_not_installed("phangorn")
    netw <- neighborNet_fixture()
    net <- split_tidynetwork_from_networx(netw)
    res <- network_layout(net)

    expect_s3_class(res, "network_layout")
    expect_setequal(names(res), c("nodes", "edges"))
    expect_identical(attr(res, "layout"), "equal_angle")

    n <- res$nodes
    e <- res$edges
    expect_s3_class(n, "tbl_df")
    expect_s3_class(e, "tbl_df")
    expect_equal(nrow(n), nrow(net$nodes))
    expect_equal(nrow(e), nrow(net$edges))
    expect_equal(n$node, net$nodes$node)
    expect_true(all(c("node", "parent", "x", "y", "branch", "angle",
                      "isTip", "label", "is_hybrid") %in% names(n)))
    expect_true(all(is.na(n$parent[!n$isTip])))
    ## every tip's parent is its unique neighbour, for label orientation
    inc <- rbind(data.frame(a = net$edges$from, b = net$edges$to),
                 data.frame(a = net$edges$to, b = net$edges$from))
    for (v in n$node[n$isTip]) {
        nb <- inc$b[inc$a == v]
        expect_equal(n$parent[match(v, n$node)], nb)
    }
    expect_true(all(is.na(n$branch)))
    expect_true(all(n$angle == 0))
    expect_true(all(is.finite(n$x)))
    expect_true(all(is.finite(n$y)))

    expect_true(all(c("edge_id", "from", "to", "from_x", "from_y",
                      "to_x", "to_y", "length", "gamma", "edge_type",
                      "split_id") %in% names(e)))
    expect_equal(e$edge_id, seq_len(nrow(e)))
    expect_equal(e$split_id, net$edges$split_id)
    expect_equal(e$from_x, n$x[match(e$from, n$node)])
    expect_equal(e$from_y, n$y[match(e$from, n$node)])
    expect_equal(e$to_x, n$x[match(e$to, n$node)])
    expect_equal(e$to_y, n$y[match(e$to, n$node)])

    tips <- n[n$isTip, , drop = FALSE]
    expect_equal(nrow(unique(tips[, c("x", "y")])), nrow(tips))
})

test_that("split edges of each split are parallel and equal length", {
    net_skip()
    skip_if_not_installed("phangorn")
    net <- split_tidynetwork_from_networx(neighborNet_fixture())
    e <- network_layout(net)$edges

    for (sid in unique(e$split_id)) {
        d <- e[e$split_id == sid, , drop = FALSE]
        if (nrow(d) < 2L) next
        dx <- d$to_x - d$from_x
        dy <- d$to_y - d$from_y
        len <- sqrt(dx^2 + dy^2)
        expect_true(all(abs(len - len[1L]) < 1e-8),
                    info = paste("split", sid))
        cross <- dx[1L] * dy - dy[1L] * dx
        expect_true(all(abs(cross) < 1e-8),
                    info = paste("split", sid))
    }
})

procrustes_resid <- function(a, b) {
    a <- scale(a, center = TRUE, scale = FALSE)
    b <- scale(b, center = TRUE, scale = FALSE)
    s <- svd(crossprod(a, b))
    u <- s$u
    if (det(u %*% t(s$v)) < 0)
        u[, ncol(u)] <- -u[, ncol(u)]
    r <- u %*% t(s$v)
    sqrt(mean((a %*% r - b)^2))
}

test_that("split layout matches phangorn equal-angle coordinates", {
    net_skip()
    skip_if_not_installed("phangorn")
    netw <- neighborNet_fixture()
    net <- split_tidynetwork_from_networx(netw)
    res <- network_layout(net, layout = "equal_angle")
    expect_identical(attr(res, "layout"), "equal_angle")

    n <- nrow(res$nodes)
    ours <- cbind(res$nodes$x, res$nodes$y)
    ours <- ours[match(seq_len(n), res$nodes$node), , drop = FALSE]
    ref <- phangorn::coords(netw, "equal_angle")
    expect_lt(procrustes_resid(ours, ref), 1e-6)
})

test_that("split layout preserves non-canonical node ids and extra columns", {
    net_skip()
    skip_if_not_installed("phangorn")
    net <- split_tidynetwork_from_networx(neighborNet_fixture())
    relab <- relabel_split_tidynetwork(net)

    a <- network_layout(net)
    b <- network_layout(relab)
    expect_equal(b$nodes$node, relab$nodes$node)
    expect_equal(b$nodes$extra_node, relab$nodes$extra_node)
    expect_equal(b$edges$extra_edge, relab$edges$extra_edge)
    expect_equal(b$edges$split_id, relab$edges$split_id)
    expect_equal(b$nodes$x, a$nodes$x)
    expect_equal(b$nodes$y, a$nodes$y)
    expect_equal(b$edges$from_x,
                 b$nodes$x[match(b$edges$from, b$nodes$node)])
})

test_that("split layout rejects cyclic edge orientation", {
    net_skip()
    nodes <- data.frame(node = 1:6, label = letters[1:6],
                        isTip = c(TRUE, TRUE, TRUE, FALSE, FALSE, FALSE),
                        is_hybrid = rep(FALSE, 6))
    edges <- data.frame(from = c(4L, 5L, 6L, 4L, 5L, 6L),
                        to = c(5L, 6L, 4L, 1L, 2L, 3L),
                        length = rep(1, 6),
                        gamma = rep(NA_real_, 6),
                        edge_type = rep("split", 6),
                        split_id = rep(1L, 6))
    cyc <- tidytree::tidynetwork(nodes, edges, type = "split",
                                 rooted = FALSE, directed = FALSE,
                                 splits = list(c(1L)))
    expect_error(network_layout(cyc), "directed cycle")
})

test_that("split branch.length = 'none' gives unit split weights", {
    net_skip()
    skip_if_not_installed("phangorn")
    net <- split_tidynetwork_from_networx(neighborNet_fixture())
    a <- network_layout(net, branch.length = "length")
    b <- network_layout(net, branch.length = "none")
    expect_true(all(is.finite(b$nodes$x)))
    expect_true(all(is.finite(b$nodes$y)))
    expect_false(isTRUE(all.equal(a$nodes$x, b$nodes$x)))

    e <- b$edges
    for (sid in unique(e$split_id)) {
        d <- e[e$split_id == sid, , drop = FALSE]
        len <- sqrt((d$to_x - d$from_x)^2 + (d$to_y - d$from_y)^2)
        expect_true(all(abs(len - 1) < 1e-8), info = paste("split", sid))
    }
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

test_that("split direction is independent of split member order", {
    net_skip()
    nodes <- data.frame(node = 1:7, label = c("A", "B", "C", "D", "n5", "n6", "root"),
                        isTip = c(TRUE, TRUE, TRUE, TRUE, FALSE, FALSE, FALSE))
    edges <- data.frame(from = c(7L, 7L, 5L, 5L, 6L, 6L), to = c(5L, 6L, 1L, 2L, 3L, 4L),
                        length = rep(1, 6), split_id = c(1L, 1L, 2L, 3L, 4L, 5L))
    sp <- list(c(1L, 2L), c(1L), c(2L), c(3L), c(4L))
    attr(sp, "cycle") <- 1:4
    attr(sp, "weights") <- rep(1, 5)
    net <- tidytree::tidynetwork(nodes, edges, type = "split",
                                 rooted = FALSE, directed = FALSE, splits = sp)
    sp2 <- sp
    sp2[[1]] <- c(2L, 1L)
    attr(sp2, "cycle") <- 1:4
    attr(sp2, "weights") <- rep(1, 5)
    net2 <- net
    net2$splits <- sp2
    a <- network_layout(net)
    b <- network_layout(net2)
    expect_equal(a$nodes$x, b$nodes$x)
    expect_equal(a$nodes$y, b$nodes$y)
})
