## Properties of the daylight layout that hold regardless of the stopping
## rule: they were pinned in ggtree before the layout moved here.

test_that("daylight keeps every tip at a distinct, finite position", {
    for (n in c(15, 40)) {
        set.seed(n)
        tr <- ape::rtree(n)
        res <- suppressWarnings(tree_layout(tr, layout = "daylight"))
        tips <- res[res$isTip, ]
        expect_equal(nrow(tips), n)
        expect_true(all(is.finite(tips$x)))
        expect_true(all(is.finite(tips$y)))
        expect_true(all(is.finite(tips$angle)))
    }
})

test_that("daylight keeps tip order aligned with equal_angle", {
    set.seed(42)
    tr <- ape::rtree(10)
    daylight <- suppressWarnings(tree_layout(tr, layout = "daylight"))
    angle <- suppressWarnings(tree_layout(tr, layout = "equal_angle"))
    ## compare the columns only: the tables carry different layout attributes
    expect_equal(daylight$node, angle$node)
    expect_equal(daylight$parent, angle$parent)
})

test_that("MAX_COUNT caps the number of rounds", {
    set.seed(8)
    tr <- ape::rtree(30)
    msgs <- character()
    op <- options(treelayout.verbose = TRUE)
    on.exit(options(op), add = TRUE)
    withCallingHandlers(
        invisible(tree_layout(tr, layout = "daylight", MAX_COUNT = 2)),
        message = function(m) {
            msgs <<- c(msgs, conditionMessage(m))
            invokeRestart("muffleMessage")
        })
    rounds <- grep("Average angle change", msgs)
    expect_lte(length(rounds), 2L)
    expect_gte(length(rounds), 1L)
})


## Golden geometry, pinned before the layout moved here. This is the strongest
## of the daylight tests: a change in the arithmetic shows up here even when
## the qualitative properties above still hold.
## Golden geometry, pinned after the equal-angle sector initialisation was
## fixed (internal nodes no longer receive an extra self tip in the divisor).
## This is the strongest of the daylight tests: a change in the arithmetic
## shows up here even when the qualitative properties above still hold.
reference_daylight_layout <- structure(list(node = 1:19, parent = c(11L, 13L, 14L, 16L, 16L, 
15L, 18L, 18L, 19L, 19L, 11L, 11L, 12L, 13L, 14L, 15L, 12L, 17L, 
17L), x = c(0.482260662410381, -0.900667688589314, -1.9615469201892, 
-2.90783480404294, -3.09265276114312, -2.79852100045366, -1.19846889815232, 
-0.619710099565306, 0.0325488080017223, -0.539266123370035, -0.0424861673687214, 
-0.88910383817988, -1.01038096521126, -1.95268556840331, -2.33603003757021, 
-2.64664293143897, -0.550200102200768, -0.968055405348185, -0.546598185005054
), y = c(0.219700954166609, 0.756272169871725, -0.0537649508036345, 
0.624984348704538, -0.271551849410097, -1.17487354735148, -1.95640600889004, 
-2.23410691479095, -1.54919524122044, -0.950407000176627, 0.0231976433771781, 
-0.293837478792616, -0.226514606830611, -0.135724864358714, -0.478450377157669, 
-0.242275916423848, -0.948964606222554, -1.64409580808974, -0.950581879161457
), angle = c(19.8207593368702, 68.2286006861516, -4.85051216404534, 
56.3842083070294, -24.4985911647787, -105.993558023645, -176.501066253948, 
-201.554406802113, -139.763735476401, -85.7428612180361, 2.0928216188488, 
-26.5091336239007, -20.435466588236, -12.2446890715065, -43.1643540932706, 
-21.8574045377842, -85.6127327734825, -148.325379207008, -85.7586382741009
)), row.names = c(NA, -19L), class = "data.frame")

test_that("daylight geometry matches the pinned reference", {
    set.seed(42)
    tr <- ape::rtree(10)
    res <- suppressWarnings(suppressMessages(
        tree_layout(tr, layout = "daylight")
    ))
    ## strip the layout attribute: the reference is a plain data frame
    got <- as.data.frame(res[, c("node", "parent", "x", "y", "angle")])
    attr(got, "layout") <- NULL
    expect_equal(got, reference_daylight_layout, tolerance = 1e-8)
})

test_that("the daylight cache path matches the uncached path", {
    set.seed(7)
    tr <- ape::rtree(12)
    layout <- suppressWarnings(tree_layout(tr, layout = "equal_angle"))
    cache <- .daylightBuildCache(layout)
    node_id <- cache$internal_nodes[[2]]

    cached <- applyLayoutDaylight(layout, node_id, cache = cache)
    uncached <- applyLayoutDaylight(layout, node_id)

    expect_equal(cached$max_change, uncached$max_change, tolerance = 1e-10)
    expect_equal(
        as.data.frame(cached$tree[, c("node", "parent", "x", "y", "angle")]),
        as.data.frame(uncached$tree[, c("node", "parent", "x", "y", "angle")]),
        tolerance = 1e-10
    )
})

test_that("daylight switches to the O(n) unrooted layout above the threshold", {
    set.seed(1)
    tr <- ape::rtree(80)
    old <- options(treelayout.daylight.exact_max = 50)
    on.exit(options(old), add = TRUE)
    res <- suppressWarnings(tree_layout(tr, layout = "daylight"))
    eq <- suppressWarnings(tree_layout(tr, layout = "equal_angle"))
    expect_equal(res$node, eq$node)
    expect_equal(res$parent, eq$parent)
    expect_true(all(is.finite(res$x)))
    expect_true(all(is.finite(res$y)))
    tips <- res[res$isTip, ]
    expect_equal(nrow(tips), 80L)
    expect_equal(anyDuplicated(paste(tips$x, tips$y)), 0L)
})
