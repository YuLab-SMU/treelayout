nearest_tip_distance <- function(df) {
    tips <- as.data.frame(df[df$isTip, c('x', 'y')])
    d <- as.matrix(dist(tips))
    diag(d) <- Inf
    median(apply(d, 1, min))
}

test_that('tree_and_leaf layout is deterministic for a fixed tree', {
    set.seed(42)
    tree <- ape::rtree(10)
    a <- suppressWarnings(tree_layout(tree, layout = "tree_and_leaf"))
    b <- suppressWarnings(tree_layout(tree, layout = "tree_and_leaf"))
    expect_identical(a$x, b$x)
    expect_identical(a$y, b$y)
    expect_equal(nrow(a), 2 * ape::Ntip(tree) - 1)
    expect_true(all(is.finite(a$x)))
    expect_true(all(is.finite(a$y)))
})

test_that('tree_and_leaf increases median nearest-tip separation over daylight', {
    set.seed(2)
    tree <- ape::rtree(40)
    daylight <- suppressWarnings(tree_layout(tree, layout = "daylight"))
    tree_and_leaf <- suppressWarnings(tree_layout(tree, layout = "tree_and_leaf"))

    expect_gt(nearest_tip_distance(tree_and_leaf), nearest_tip_distance(daylight))
})

test_that('tree_and_leaf accepts alternate initial layouts', {
    set.seed(3)
    tree <- ape::rtree(15)
    for (init in c("equal_angle_unrooted", "daylight", "equal_angle", "ape")) {
        layout <- suppressWarnings(tree_layout(tree, layout = "tree_and_leaf",
                                               initial_layout = init))
        expect_equal(nrow(layout), 2 * ape::Ntip(tree) - 1, info = init)
        expect_true(all(is.finite(layout$x)), info = init)
        expect_true(all(is.finite(layout$y)), info = init)
    }
})

test_that('tree_and_leaf default initial layout is the O(n) unrooted equal-angle', {
    set.seed(3)
    tree <- ape::rtree(15)
    eq <- suppressWarnings(treelayout:::.layout_unrooted_equal_angle(
        treelayout:::layoutEqualAngle(tree, "branch.length")))
    ## max_iter = 1 still moves the layout, but the root stays at the initial
    ## root position (0, 0 for this initializer) and node/parent order is kept
    layout <- suppressWarnings(tree_layout(tree, layout = "tree_and_leaf", max_iter = 1))
    expect_equal(layout$node, eq$node)
    expect_equal(layout$parent, eq$parent)
    root <- eq$node[eq$node == eq$parent][1]
    expect_equal(layout$x[layout$node == root], 0)
    expect_equal(layout$y[layout$node == root], 0)
})
