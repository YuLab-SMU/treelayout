## The compiled relaxation must agree with the R reference within floating
## point noise.
##
## identical() is the wrong bar here, on purpose: the R loop gathers each
## tip's repulsion through colSums() while C++ accumulates pair by pair, so
## addition happens in a different order and the results differ in the last
## bit (~1e-15). 1e-9 is still six orders of magnitude below anything visible,
## and the relaxation has its own convergence tolerance far above it.

test_that("compiled relaxation matches the R implementation", {
    for (n in c(10, 20, 60, 150)) {
        set.seed(1)
        tr <- ape::rtree(n)
        old <- getOption("treelayout.daylight_cpp")
        on.exit(options(treelayout.daylight_cpp = old), add = TRUE)

        options(treelayout.daylight_cpp = FALSE)
        ref <- suppressWarnings(tree_layout(tr, layout = "tree_and_leaf", theta = 0))
        options(treelayout.daylight_cpp = TRUE)
        got <- suppressWarnings(tree_layout(tr, layout = "tree_and_leaf", theta = 0))

        expect_equal(got$x, ref$x, tolerance = 1e-9, info = paste("n =", n))
        expect_equal(got$y, ref$y, tolerance = 1e-9, info = paste("n =", n))
    }
})

test_that("compiled relaxation agrees on extreme shapes", {
    shapes <- list(
        balanced = ape::stree(32, type = "balanced"),
        left     = ape::stree(32, type = "left"),
        star     = ape::stree(20, type = "star")
    )
    for (nm in names(shapes)) {
        old <- getOption("treelayout.daylight_cpp")
        on.exit(options(treelayout.daylight_cpp = old), add = TRUE)

        options(treelayout.daylight_cpp = FALSE)
        ref <- suppressWarnings(tree_layout(shapes[[nm]], layout = "tree_and_leaf", theta = 0))
        options(treelayout.daylight_cpp = TRUE)
        got <- suppressWarnings(tree_layout(shapes[[nm]], layout = "tree_and_leaf", theta = 0))

        expect_equal(got$x, ref$x, tolerance = 1e-9, info = nm)
        expect_equal(got$y, ref$y, tolerance = 1e-9, info = nm)
    }
})

test_that("compiled relaxation keeps the pinned node fixed", {
    ## tree_and_leaf pins a canonical tip chosen by .treeAndLeafBuildCache()
    ## (not the arbitrary root of the input tree), and writes its initial
    ## coordinate back every iteration. The C++ port must do the same.
    set.seed(3)
    tr <- ape::rtree(40)
    old <- getOption("treelayout.daylight_cpp")
    on.exit(options(treelayout.daylight_cpp = old), add = TRUE)

    seed <- suppressWarnings(treelayout:::.layout_unrooted_equal_angle(
        treelayout:::layoutEqualAngle(tr, "branch.length")))
    cache <- treelayout:::.treeAndLeafBuildCache(seed)
    root_row <- cache$root_row

    options(treelayout.daylight_cpp = TRUE)
    d <- suppressWarnings(tree_layout(tr, layout = "tree_and_leaf"))
    node <- seed$node[root_row]

    expect_equal(d$x[d$node == node], seed$x[root_row], tolerance = 1e-12)
    expect_equal(d$y[d$node == node], seed$y[root_row], tolerance = 1e-12)
})

test_that("compiled relaxation is deterministic", {
    set.seed(4)
    tr <- ape::rtree(50)
    old <- getOption("treelayout.daylight_cpp")
    on.exit(options(treelayout.daylight_cpp = old), add = TRUE)

    options(treelayout.daylight_cpp = TRUE)
    a <- suppressWarnings(tree_layout(tr, layout = "tree_and_leaf"))
    b <- suppressWarnings(tree_layout(tr, layout = "tree_and_leaf"))
    expect_identical(a$x, b$x)
    expect_identical(a$y, b$y)
})

test_that("Barnes-Hut relaxation gives a usable, deterministic layout", {
    set.seed(4)
    tr <- ape::rtree(80)
    a <- suppressWarnings(tree_layout(tr, layout = "tree_and_leaf"))
    b <- suppressWarnings(tree_layout(tr, layout = "tree_and_leaf"))
    expect_identical(a$x, b$x)
    expect_identical(a$y, b$y)
    expect_true(all(is.finite(a$x)))
    expect_true(all(is.finite(a$y)))
    exact <- suppressWarnings(tree_layout(tr, layout = "tree_and_leaf", theta = 0))
    scale <- max(diff(range(exact$x)), diff(range(exact$y)))
    expect_lt(max(abs(a$x - exact$x), abs(a$y - exact$y)), 0.05 * scale)
})

test_that("Barnes-Hut relaxation handles extreme shapes and zero lengths", {
    shapes <- list(
        balanced = ape::stree(32, type = "balanced"),
        left = ape::stree(32, type = "left"),
        star = ape::stree(20, type = "star")
    )
    for (nm in names(shapes)) {
        d <- suppressWarnings(tree_layout(shapes[[nm]], layout = "tree_and_leaf"))
        expect_true(all(is.finite(d$x)), info = nm)
        expect_true(all(is.finite(d$y)), info = nm)
    }
    set.seed(5)
    tr <- ape::rtree(20)
    tr$edge.length[] <- 0
    d <- suppressWarnings(tree_layout(tr, layout = "tree_and_leaf"))
    expect_true(all(is.finite(d$x)))
    expect_true(all(is.finite(d$y)))
})

test_that("Barnes-Hut matches the exact relaxation across shapes", {
    cases <- list(
        balanced = ape::stree(32, type = "balanced"),
        left = ape::stree(32, type = "left"),
        star = ape::stree(20, type = "star")
    )
    set.seed(1)
    cases$rand <- ape::rtree(60)
    set.seed(2)
    cases$rand2 <- ape::rtree(60)
    for (nm in names(cases)) {
        a <- suppressWarnings(tree_layout(cases[[nm]], layout = "tree_and_leaf"))
        b <- suppressWarnings(tree_layout(cases[[nm]], layout = "tree_and_leaf", theta = 0))
        scale <- max(diff(range(b$x)), diff(range(b$y)))
        expect_true(max(abs(a$x - b$x), abs(a$y - b$y)) < 0.05 * scale, info = nm)
    }
})
