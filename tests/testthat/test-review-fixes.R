## Regression tests for the interrogate review findings.

test_that("non-canonical node ids in tbl_tree are canonicalized and mapped back", {
    nodes <- tibble::tibble(
        node = 1:6, label = letters[1:6],
        parent = c(4L, 4L, 5L, 6L, 6L, NA_integer_),
        branch.length = c(0.2, 0.3, 0.7, 0.5, 0.4, NA_real_)
    )
    tt <- structure(nodes, class = c("tbl_tree", "tbl_df", "tbl", "data.frame"))
    res <- suppressMessages(tree_layout(tt))
    expect_equal(res$node, nodes$node)
    expect_equal(nrow(res), 6L)
    expect_true(all(is.finite(res$x)))
    expect_true(all(is.finite(res$y)))

    nodes2 <- nodes
    map <- stats::setNames(nodes2$node * 10L + 1L, nodes2$node)
    nodes2$node <- unname(map[as.character(nodes2$node)])
    nodes2$parent <- unname(map[as.character(nodes2$parent)])
    tt2 <- structure(nodes2, class = c("tbl_tree", "tbl_df", "tbl", "data.frame"))
    res2 <- suppressMessages(tree_layout(tt2))
    expect_setequal(res2$node, nodes2$node)
    expect_true(all(is.finite(res2$x)))
    expect_true(all(is.finite(res2$y)))
})

test_that("daylight_round_cpp rejects invalid node and parent ids", {
    expect_error(
        treelayout:::daylight_round_cpp(
            x_in = rep(0, 4), y_in = 1:4, angle_in = rep(0, 4),
            node = 1:4, parent = c(NA_integer_, 1L, -5L, 1L)
        ),
        "positive id or NA"
    )
    expect_error(
        treelayout:::daylight_round_cpp(
            x_in = 0, y_in = 0, angle_in = 0,
            node = 0L, parent = NA_integer_
        ),
        "positive, non-missing"
    )
})

test_that("equal-angle sectors partition the parent span", {
    for (seed in 1:3) {
        set.seed(seed)
        tr <- ape::rtree(15)
        ea <- treelayout:::layoutEqualAngle(tr)
        expect_lte(max(ea$end), 2 + 1e-12)
        span <- ea$end - ea$start
        parents <- unique(ea$parent)
        for (id in parents) {
            child_rows <- which(ea$parent == id & ea$node != id)
            if (!length(child_rows)) next
            parent_row <- match(id, ea$node)
            expect_equal(sum(span[child_rows]), span[parent_row],
                         tolerance = 1e-12, info = paste("node", id))
        }
    }
})

test_that("unrooted equal-angle, daylight and tree_and_leaf are root-independent", {
    set.seed(1)
    tr <- ape::rtree(4)
    rt <- ape::root(tr, outgroup = "t2", resolve.root = TRUE)

    tip_dist <- function(d) as.vector(dist(d[d$isTip, c("x", "y")]))
    ea1 <- treelayout:::.layout_unrooted_equal_angle(
        treelayout:::layoutEqualAngle(tr, "branch.length"))
    ea2 <- treelayout:::.layout_unrooted_equal_angle(
        treelayout:::layoutEqualAngle(rt, "branch.length"))
    expect_equal(tip_dist(ea1), tip_dist(ea2), tolerance = 1e-10)

    old <- options(treelayout.daylight.exact_max = 1)
    on.exit(options(old), add = TRUE)
    for (ly in c("daylight", "tree_and_leaf")) {
        d1 <- suppressWarnings(tree_layout(tr, layout = ly))
        d2 <- suppressWarnings(tree_layout(rt, layout = ly))
        expect_equal(tip_dist(d1), tip_dist(d2), tolerance = 1e-10, info = ly)
    }
})

test_that("Date2decimal and decimal2Date round-trip through leap and century years", {
    d <- as.Date(c("2014-05-05", "2020-05-05", "2020-12-31",
                   "1900-12-31", "2000-02-29"))
    expect_equal(decimal2Date(Date2decimal(d)), d)
    tr <- ape::read.tree(text = "((a:1,b:1):1,c:1);")
    res <- tree_layout(tr, mrsd = as.Date("2020-05-05"), as.Date = TRUE)
    expect_equal(max(res$x, na.rm = TRUE), as.Date("2020-05-05"))
})

test_that("hang is negative-aware and forwarded for tree lists", {
    set.seed(7)
    hc <- hclust(dist(matrix(rnorm(20), 5)))
    d0 <- tree_layout(hc, hang = 0)
    dm <- tree_layout(hc, hang = -0.1)
    expect_false(isTRUE(all.equal(d0$x, dm$x)))
    expect_equal(max(dm$x), 0, tolerance = 1e-12)
    single <- tree_layout(hc, hang = 0.5)
    listed <- tree_layout(structure(list(hc), class = "treedataList"), hang = 0.5)
    expect_equal(unname(listed$x), unname(single$x))
})

test_that("non-finite edge lengths are dropped with a warning", {
    for (ly in c("rectangular", "equal_angle", "daylight", "ape")) {
        tr <- ape::read.tree(text = "((a,b),(c,d));")
        tr$edge.length <- c(Inf, 1, 1, 1, 1, 1)
        expect_warning(d <- tree_layout(tr, layout = ly), "non-finite")
        expect_true(all(is.finite(d$x)), info = ly)
        expect_true(all(is.finite(d$y)), info = ly)
    }
})

test_that("single-node trees get a clear error", {
    tr1 <- list(edge = matrix(integer(0), ncol = 2), tip.label = "a", Nnode = 0L)
    class(tr1) <- "phylo"
    expect_error(tree_layout(tr1), "single-node tree")
})

test_that("external layout functions must return finite coordinates", {
    skip_if_not_installed("igraph")
    tr <- ape::read.tree(text = "((a,b),(c,d));")
    expect_error(tree_layout(tr, layout = function(g) matrix(NA_real_, 7, 2)),
                 "finite x and y coordinates")
})

test_that("empty multiPhylo and unrooted layout attribute are handled", {
    empty <- tree_layout(ape::rmtree(0, 5))
    expect_equal(nrow(empty), 0L)
    expect_s3_class(empty, "tbl_tree")

    set.seed(11)
    trs <- ape::rmtree(2, 5)
    m <- tree_layout(trs, layout = "unrooted")
    expect_identical(attr(m, "layout"), "daylight")
})

test_that("slanted angles are the geometric node-parent directions", {
    set.seed(7)
    tr <- ape::rtree(6)
    d <- tree_layout(tr, layout = "slanted")
    pidx <- match(d$parent, d$node)
    expected <- atan2(d$y - d$y[pidx], as.numeric(d$x) - as.numeric(d$x[pidx])) * 180 / pi
    expect_equal(d$angle, expected, tolerance = 1e-10)
})

test_that("slanted layout works with mrsd and as.Date = TRUE", {
    tr <- ape::read.tree(text = "((a,b),(c,d));")
    tr$edge.length <- c(0.1, 0.1, 0.2, 0.2, 0.3, 0.3)
    d <- tree_layout(tr, layout = "slanted", mrsd = "2020-05-01", as.Date = TRUE)
    expect_true(all(is.finite(d$x)))
    expect_true(all(is.finite(d$angle)))
})

test_that("calculate_angle uses the final y coordinates after yscale", {
    set.seed(11)
    tr <- ape::rtree(6)
    td <- tidytree::treedata(
        phylo = tr,
        data = tibble::tibble(node = 1:11, val = c(10 * (1:6), rep(30, 5)))
    )
    d <- suppressWarnings(tree_layout(td, layout = "circular", yscale = "val"))
    expect_equal(d$angle, calculate_angle(d)$angle, tolerance = 1e-12)
})

test_that("clade_geometry finds the root node for shuffled and non-canonical tables", {
    set.seed(3)
    tr <- ape::rtree(6)
    d <- suppressWarnings(tree_layout(tr, layout = "circular"))
    d$parent[d$parent == d$node] <- NA_integer_
    d2 <- d[rev(seq_len(nrow(d))), ]
    root <- d2$node[is.na(d2$parent)]
    expected <- max(treelayout:::getNodeEuclDistances(d2, root))
    expect_equal(clade_geometry(d2, root)$root_radius, expected)

    d3 <- d
    d3$node <- d3$node * 10L
    d3$parent <- ifelse(is.na(d3$parent), NA_integer_, d3$parent * 10L)
    root3 <- d3$node[is.na(d3$parent)]
    expected3 <- max(treelayout:::getNodeEuclDistances(d3, root3))
    expect_equal(clade_geometry(d3, root3)$root_radius, expected3)
})

test_that("re_assign_ycoord_df only fills ancestors of currentNode", {
    set.seed(42)
    d <- suppressWarnings(tree_layout(ape::rtree(8)))
    d$y[!d$isTip] <- NA_real_
    empty <- re_assign_ycoord_df(d, integer(0))
    expect_true(all(is.na(empty$y[!empty$isTip])))

    tip <- d$node[d$isTip][1]
    out <- re_assign_ycoord_df(d, tip)
    anc <- integer()
    p <- d$parent[match(tip, d$node)]
    while (!is.na(p) && !p %in% anc && p != tip) {
        anc <- c(anc, p)
        pr <- d$parent[match(p, d$node)]
        if (is.na(pr) || pr == p) break
        p <- pr
    }
    filled <- out$node[!out$isTip & !is.na(out$y)]
    expect_setequal(filled, anc)
})

test_that("getYcoord rejects an incomplete tip.order", {
    tr <- ape::rtree(6)
    expect_error(getYcoord(tr, tip.order = tr$tip.label[-1]), "permutation")
})

test_that("layout ape gives a clear error instead of overflowing a deep tree", {
    tr <- ape::stree(2100, type = "left")
    expect_error(tree_layout(tr, layout = "ape"), "cannot lay out a tree with depth")
})

test_that("tree_and_leaf uses exact relaxation for stars and coincident starts", {
    star <- ape::stree(40, type = "star")
    a <- suppressWarnings(tree_layout(star, layout = "tree_and_leaf", theta = 0.5))
    b <- suppressWarnings(tree_layout(star, layout = "tree_and_leaf", theta = 0))
    expect_equal(a$x, b$x)
    expect_equal(a$y, b$y)

    set.seed(5)
    tr <- ape::rtree(40)
    tr$edge.length[] <- 0
    a <- suppressWarnings(tree_layout(tr, layout = "tree_and_leaf", theta = 0.5))
    b <- suppressWarnings(tree_layout(tr, layout = "tree_and_leaf", theta = 0))
    expect_equal(a$x, b$x)
    expect_equal(a$y, b$y)
})

test_that("direct layoutDaylight matches between R and C++ including angles", {
    set.seed(3)
    tr <- ape::rtree(10)
    old <- getOption("treelayout.daylight_cpp")
    on.exit(options(treelayout.daylight_cpp = old), add = TRUE)
    options(treelayout.daylight_cpp = FALSE)
    r1 <- suppressWarnings(treelayout:::layoutDaylight(tr, "branch.length"))
    options(treelayout.daylight_cpp = TRUE)
    r2 <- suppressWarnings(treelayout:::layoutDaylight(tr, "branch.length"))
    expect_identical(r1$x, r2$x)
    expect_identical(r1$y, r2$y)
    expect_identical(r1$angle, r2$angle)
})

test_that("daylight fast path keeps the rooted sector columns and column order", {
    old <- options(treelayout.daylight.exact_max = 5)
    on.exit(options(old), add = TRUE)
    tr <- ape::stree(8, type = "balanced")
    fast <- suppressWarnings(tree_layout(tr, layout = "daylight"))
    eq <- suppressWarnings(tree_layout(tr, layout = "equal_angle"))
    expect_identical(names(fast), names(eq))
    expect_equal(fast$start, eq$start, tolerance = 1e-12)
    expect_equal(fast$end, eq$end, tolerance = 1e-12)
})

test_that("non-canonical node ids match a canonical remapping across layouts", {
    nodes <- tibble::tibble(
        node = 1:6, label = letters[1:6],
        parent = c(4L, 4L, 5L, 6L, 6L, NA_integer_),
        branch.length = c(0.2, 0.3, 0.7, 0.5, 0.4, NA_real_),
        val = seq_len(6)
    )
    mp <- stats::setNames(nodes$node * 10L + 1L, nodes$node)
    nodes$node <- unname(mp[as.character(nodes$node)])
    nodes$parent <- unname(mp[as.character(nodes$parent)])
    tt <- structure(nodes, class = c("tbl_tree", "tbl_df", "tbl", "data.frame"))

    cc <- treelayout:::.canonicalize_node_table(tidytree::as_tibble(tt))
    mapped <- cc$df
    class(mapped) <- c("tbl_tree", "tbl_df", "tbl", "data.frame")

    for (ly in c("rectangular", "equal_angle", "daylight", "tree_and_leaf")) {
        a <- suppressMessages(suppressWarnings(tree_layout(tt, layout = ly)))
        b <- suppressMessages(suppressWarnings(tree_layout(mapped, layout = ly)))
        b$node <- cc$old_of_new[b$node]
        b$parent <- cc$old_of_new[b$parent]
        ord <- match(a$node, b$node)
        expect_equal(a$x, b$x[ord], tolerance = 1e-12, info = ly)
        expect_equal(a$y, b$y[ord], tolerance = 1e-12, info = ly)
    }
    a <- suppressMessages(suppressWarnings(
        tree_layout(tt, layout = "rectangular", yscale = "val")))
    b <- suppressMessages(suppressWarnings(
        tree_layout(mapped, layout = "rectangular", yscale = "val")))
    b$node <- cc$old_of_new[b$node]
    b$parent <- cc$old_of_new[b$parent]
    ord <- match(a$node, b$node)
    expect_equal(a$y, b$y[ord], tolerance = 1e-12)
})

test_that("a tree with multiple roots is rejected clearly", {
    nodes <- tibble::tibble(
        node = c(101L, 102L, 103L, 104L, 105L, 106L, 107L),
        label = letters[1:7],
        parent = c(106L, 106L, 107L, 107L, 105L, 105L, NA_integer_),
        branch.length = c(0.2, 0.3, 0.7, 0.5, 0.4, 0.2, NA_real_)
    )
    tt <- structure(nodes, class = c("tbl_tree", "tbl_df", "tbl", "data.frame"))
    expect_error(tree_layout(tt), "multiple|exactly one root|found 2 roots")
})
