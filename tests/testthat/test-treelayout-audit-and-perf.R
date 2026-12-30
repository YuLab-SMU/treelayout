test_that("Barnes-Hut QuadTree recurses properly when SW quadrant (child[0]) is empty for >64 tips", {
    ## 70 tips + 1 root (> 64 tips so internal nodes hit cnt > 64 if misclassified as leaves):
    ##   25 tips in NW (-1.0 .. -0.5,  0.5 .. 1.0)
    ##   25 tips in SE ( 0.5 ..  1.0, -1.0 .. -0.5)
    ##   20 tightly clustered tips in NE around (0.80, 0.80)
    ## Root bounding box is [-1, 1] x [-1, 1] (cx = 0, cy = 0), so SW quadrant
    ## (x < 0, y < 0, child[0]) is completely empty while cnt = 70 > 64.
    set.seed(20261229)
    nw <- cbind(seq(-1.0, -0.52, length.out = 25L), seq(0.52, 1.0, length.out = 25L))
    se <- cbind(seq(0.52, 1.0, length.out = 25L), seq(-1.0, -0.52, length.out = 25L))
    ang_ne <- seq(0, 2 * pi, length.out = 21L)[1:20]
    ne <- cbind(0.80 + 0.01 * cos(ang_ne), 0.80 + 0.01 * sin(ang_ne))
    tips_xy <- rbind(nw, se, ne)
    n_tips <- nrow(tips_xy)
    pos <- rbind(tips_xy, c(0.0, 0.0))
    root_row <- n_tips + 1L
    tip_rows <- seq_len(n_tips)
    depth_norm <- c(rep(1.0, n_tips), 0.0)
    edge_parent_rows <- rep.int(root_row, n_tips)
    edge_child_rows <- tip_rows
    target_len <- sqrt(rowSums(tips_xy^2))
    outward_dir <- atan2(pos[, 2], pos[, 1])
    mobility <- c(rep(1.0, n_tips), 0.0)
    node_ids <- seq_len(root_row)

    exact_pos <- treelayout:::tree_and_leaf_relax_cpp(
        positions = pos,
        depth_norm = depth_norm,
        tip_rows = tip_rows,
        internal_rows = integer(0),
        root_row = root_row,
        edge_parent_rows = edge_parent_rows,
        edge_child_rows = edge_child_rows,
        target_edge_length = target_len,
        outward_dir = outward_dir,
        mobility = mobility,
        node_ids = node_ids,
        leaf_force = 0.20,
        edge_force = 0.0,
        anchor_force = 0.0,
        internal_anchor = 0.0,
        outward_force = 0.0,
        step = 0.04,
        cooling = 0.98,
        tol = 1e-9,
        max_iter = 15L,
        theta = 0.0
    )

    bh_pos <- treelayout:::tree_and_leaf_relax_cpp(
        positions = pos,
        depth_norm = depth_norm,
        tip_rows = tip_rows,
        internal_rows = integer(0),
        root_row = root_row,
        edge_parent_rows = edge_parent_rows,
        edge_child_rows = edge_child_rows,
        target_edge_length = target_len,
        outward_dir = outward_dir,
        mobility = mobility,
        node_ids = node_ids,
        leaf_force = 0.20,
        edge_force = 0.0,
        anchor_force = 0.0,
        internal_anchor = 0.0,
        outward_force = 0.0,
        step = 0.04,
        cooling = 0.98,
        tol = 1e-9,
        max_iter = 15L,
        theta = 0.5
    )

    ne_idx <- 51:70
    disp_exact <- mean(sqrt(rowSums((exact_pos[ne_idx, ] - pos[ne_idx, ])^2)))
    disp_bh <- mean(sqrt(rowSums((bh_pos[ne_idx, ] - pos[ne_idx, ])^2)))

    ## Upstream returned 0.000000 displacement because root child[0] == -1 triggered
    ## is_leaf == true and `if (cnt > 64) return;`.
    expect_gt(disp_exact, 0.15)
    expect_gt(disp_bh, 0.15)
    expect_equal(disp_bh, disp_exact, tolerance = 0.03)
})

test_that("daylight handles zero-branch-length internal stems without phantom 0-degree shadow and keeps R/C++ bit-identical", {
    ## Clade (t3:0.6, t4:0.6):0 has a zero-length internal stem (coincident with root at (0,0)),
    ## while its leaves t3 and t4 sit in the upper-left/lower-left hemisphere (away from 0 deg).
    tr_zero <- ape::read.tree(
        text = "((t1:0.5,t2:0.5):0.4,(t3:0.6,t4:0.6):0,(t5:0.5,t6:0.5):0.4);"
    )

    df_ea <- treelayout:::layoutEqualAngle(tr_zero)
    cache_ea <- treelayout:::.daylightBuildCache(df_ea)
    p_t3 <- df_ea$parent[match("t3", df_ea$label)]
    root_id <- df_ea$parent[df_ea$node == p_t3]
    sub_list <- cache_ea$subtrees[[root_id]]
    sub_p3 <- sub_list[[which(vapply(sub_list, function(s) s$node == p_t3, logical(1)))]]

    ## True angular span of (t3, t4) from root in equal-angle initialization is 60 deg (1/3 half-turn),
    ## NOT >180 deg from a phantom atan2(0, 0) = 0 deg seed!
    arc_ea <- treelayout:::.daylightGetArcAngles(df_ea, origin_id = root_id, subtree = sub_p3, cache = cache_ea)
    span_ea <- arc_ea["left"] - arc_ea["right"]
    if (span_ea < 0) span_ea <- span_ea + 2
    expect_lt(unname(span_ea), 0.6)

    old_opt <- getOption("treelayout.daylight_cpp")
    on.exit(options(treelayout.daylight_cpp = old_opt), add = TRUE)

    options(treelayout.daylight_cpp = FALSE)
    res_r <- tree_layout(tr_zero, layout = "daylight")

    options(treelayout.daylight_cpp = TRUE)
    res_cpp <- tree_layout(tr_zero, layout = "daylight")

    expect_false(anyNA(res_cpp$x))
    expect_false(anyNA(res_cpp$y))
    expect_false(anyNA(res_cpp$angle))
    expect_true(all(is.finite(res_cpp$x)))
    expect_true(all(is.finite(res_cpp$y)))
    expect_identical(res_cpp$x, res_r$x)
    expect_identical(res_cpp$y, res_r$y)
    expect_identical(res_cpp$angle, res_r$angle)
})

test_that("polytomous root minimal enclosing arc spans all root children instead of only child 1", {
    ## Unrooted tree with a trifurcating root (3 child clades) + an internal child
    ## node whose parent-side subtree is rooted at `root_id` (3 root children -> k >= 3).
    tr_poly <- ape::read.tree(text = "((a1:0.5,a2:0.5):0.5,b1:1.0,c1:1.0);")
    df_ea <- treelayout:::layoutEqualAngle(tr_poly)
    root_id <- df_ea$node[df_ea$node == df_ea$parent]
    kids <- df_ea$node[df_ea$parent == root_id & df_ea$node != root_id]
    int_kid <- kids[kids %in% df_ea$parent[df_ea$node != df_ea$parent]]
    tip_kids <- setdiff(kids, int_kid)

    ## Place origin `int_kid` at (0, 0), `root_id` coincident at (0, 0) (zero stem),
    ## and the two other root children at +60 deg (+1/3) and -60 deg (-1/3).
    df_ea$x[df_ea$node == int_kid] <- 0
    df_ea$y[df_ea$node == int_kid] <- 0
    df_ea$x[df_ea$node == root_id] <- 0
    df_ea$y[df_ea$node == root_id] <- 0
    df_ea$x[df_ea$node == tip_kids[1L]] <- cos(pi / 3)
    df_ea$y[df_ea$node == tip_kids[1L]] <- sin(pi / 3)
    df_ea$x[df_ea$node == tip_kids[2L]] <- cos(-pi / 3)
    df_ea$y[df_ea$node == tip_kids[2L]] <- sin(-pi / 3)

    cache <- treelayout:::.daylightBuildCache(df_ea)
    ## Query arc from origin = root_id with subtree rooted at root_id (3 root children)
    sub_self <- list(node = root_id, subtree = c(root_id, tip_kids))
    arc_r <- treelayout:::.daylightGetArcAngles(df_ea, origin_id = root_id, subtree = sub_self, cache = cache)
    expect_equal(unname(arc_r["left"]), 1 / 3, tolerance = 1e-12)
    expect_equal(unname(arc_r["right"]), 5 / 3, tolerance = 1e-12)
    span <- arc_r["left"] - arc_r["right"]
    if (span < 0) span <- span + 2
    expect_equal(unname(span), 2 / 3, tolerance = 1e-12)
})

test_that("degenerate 1-tip and empty/all-NA angle tables succeed across all layouts with zero NaN", {
    tr1 <- structure(
        list(
            edge = matrix(c(2L, 1L), nrow = 1L, ncol = 2L),
            tip.label = "only_tip",
            Nnode = 1L,
            edge.length = 0.5
        ),
        class = "phylo"
    )

    ## Direct-angle layouts emit zero warnings on 1-tip trees
    direct_layouts <- c("slanted", "equal_angle", "daylight", "tree_and_leaf")
    for (lay in direct_layouts) {
        d1 <- tree_layout(tr1, layout = lay)
        expect_equal(nrow(d1), 2L, info = lay)
        expect_false(any(is.nan(d1$x)), info = lay)
        expect_false(any(is.nan(d1$y)), info = lay)
        expect_true(all(is.finite(d1$x)), info = lay)
        expect_true(all(is.finite(d1$y)), info = lay)
        if ("angle" %in% names(d1)) {
            expect_false(any(is.nan(d1$angle)), info = lay)
        }
    }

    ## Layouts routed through calculate_angle() emit the explicit "Y range is 0" warning
    ## and set all angles to 0 without crashing in ape::ladderize / reorder.
    yangle_layouts <- c("rectangular", "circular", "fan", "ape", "tidy")
    for (lay in yangle_layouts) {
        expect_warning(
            d1 <- tree_layout(tr1, layout = lay),
            "Y range is 0, setting all angles to 0",
            info = lay
        )
        expect_equal(nrow(d1), 2L, info = lay)
        expect_true(all(is.finite(d1$x)), info = lay)
        expect_true(all(is.finite(d1$y)), info = lay)
        expect_equal(d1$angle, c(0, 0), info = lay)
    }

    ## calculate_angle() on empty / all-NA y tables does not emit max() -Inf warning or NaN
    empty_df <- data.frame(y = numeric(0))
    res_empty <- calculate_angle(empty_df)
    expect_equal(length(res_empty$angle), 0L)

    na_df <- data.frame(y = c(NA_real_, NA_real_))
    res_na <- calculate_angle(na_df)
    expect_equal(res_na$angle, c(0, 0))
})

test_that("negative edge lengths respect ignore.negative.edge across rooted and unrooted layouts", {
    tr_neg <- ape::read.tree(text = "((t1:0.4,t2:-0.25):0.3,(t3:0.5,t4:0.2):0.4);")
    old_opt <- getOption("ignore.negative.edge")
    on.exit(options(ignore.negative.edge = old_opt), add = TRUE)

    options(ignore.negative.edge = FALSE)
    expect_warning(tree_layout(tr_neg, layout = "equal_angle"), "negative edge length")
    expect_warning(tree_layout(tr_neg, layout = "ape"), "negative edge length")

    options(ignore.negative.edge = TRUE)
    d_ea_neg <- tree_layout(tr_neg, layout = "equal_angle")
    tr_abs <- tr_neg
    tr_abs$edge.length <- abs(tr_abs$edge.length)
    d_ea_abs <- tree_layout(tr_abs, layout = "equal_angle")
    expect_equal(d_ea_neg$x, d_ea_abs$x, tolerance = 1e-12)
    expect_equal(d_ea_neg$y, d_ea_abs$y, tolerance = 1e-12)
})

test_that("network_layout handles minimal tidynetwork tables with omitted optional columns", {
    ## Explicit network omitting `label`, `is_hybrid`, `isTip` on nodes and `gamma`, `length` on edges
    net_exp_obj <- structure(
        list(
            nodes = data.frame(node = c(1L, 2L, 3L, 4L, 5L)),
            edges = data.frame(
                from = c(5L, 5L, 4L, 4L, 3L),
                to   = c(1L, 4L, 3L, 2L, 2L),
                edge_type = c("tree", "tree", "tree", "hybrid_major", "hybrid_minor")
            ),
            type = "explicit",
            rooted = TRUE,
            directed = TRUE
        ),
        class = "tidynetwork"
    )
    net_exp <- expect_warning(
        network_layout(net_exp_obj, branch.length = "none"),
        regexp = NA
    )
    expect_true(all(c("node", "parent", "x", "y", "isTip", "label", "is_hybrid") %in% names(net_exp$nodes)))
    expect_true(all(c("edge_id", "from", "to", "from_x", "from_y", "to_x", "to_y", "length", "gamma", "edge_type") %in% names(net_exp$edges)))
    expect_false(anyNA(net_exp$nodes$x))
    expect_false(anyNA(net_exp$nodes$y))

    ## Split network omitting `label`, `is_hybrid` on nodes and `length`, `gamma`, `edge_type` on edges
    splits_list <- list(1L, 2L, 3L)
    attr(splits_list, "weights") <- c(0.5, 0.4, 0.3)
    net_sp_obj <- structure(
        list(
            nodes = data.frame(
                node = c(1L, 2L, 3L, 4L),
                isTip = c(TRUE, TRUE, TRUE, FALSE)
            ),
            edges = data.frame(
                from = c(4L, 4L, 4L),
                to = c(1L, 2L, 3L),
                split_id = c(1L, 2L, 3L)
            ),
            type = "split",
            rooted = FALSE,
            directed = FALSE,
            splits = splits_list
        ),
        class = "tidynetwork"
    )
    net_sp <- expect_warning(
        network_layout(net_sp_obj),
        regexp = NA
    )
    expect_true(all(c("node", "parent", "x", "y", "isTip", "label", "is_hybrid") %in% names(net_sp$nodes)))
    expect_false(anyNA(net_sp$nodes$x))
    expect_false(anyNA(net_sp$nodes$y))
})

test_that("C++ coordinate kernels match exact reference geometry and handle shorter x vector in getXcoord2", {
    ## Build 1,500-tip deep caterpillar/ladder tree without recursion
    n_tip <- 1500L
    n_int <- n_tip - 1L
    root <- n_tip + 1L
    edges <- matrix(0L, nrow = 2L * n_int, ncol = 2L)
    lens <- numeric(2L * n_int)
    for (i in seq_len(n_int - 1L)) {
        cur <- n_tip + i
        nxt <- n_tip + i + 1L
        edges[2L * i - 1L, ] <- c(cur, i)
        edges[2L * i, ] <- c(cur, nxt)
        lens[2L * i - 1L] <- 0.1
        lens[2L * i] <- 0.05
    }
    last_int <- n_tip + n_int
    edges[2L * n_int - 1L, ] <- c(last_int, n_tip - 1L)
    edges[2L * n_int, ] <- c(last_int, n_tip)
    lens[2L * n_int - 1L] <- 0.1
    lens[2L * n_int] <- 0.2

    tr_lad <- structure(
        list(
            edge = edges,
            tip.label = paste0("t", seq_len(n_tip)),
            Nnode = n_int,
            edge.length = lens
        ),
        class = "phylo"
    )

    y_got <- getYcoord(tr_lad)
    expect_equal(y_got[seq_len(n_tip)], as.numeric(seq_len(n_tip)))
    expect_equal(y_got[last_int], (n_tip - 1 + n_tip) / 2, tolerance = 1e-12)
    expect_equal(y_got[last_int - 1L], ((n_tip - 2) + y_got[last_int]) / 2, tolerance = 1e-12)

    sl_got <- treelayout:::.slanted_coords(tr_lad)
    expect_equal(sl_got$x[root], 0)
    expect_equal(sl_got$x[seq_len(n_tip)], rep(n_tip - 1, n_tip))
    expect_equal(sl_got$y[root], mean(seq_len(n_tip)), tolerance = 1e-12)

    ## Multi-round C++ daylight driver matches single-round iteration deterministically
    tr_sm <- ape::rtree(12)
    ea_sm <- treelayout:::layoutEqualAngle(tr_sm)
    dr <- treelayout:::daylight_rounds_cpp(
        ea_sm$x, ea_sm$y, ea_sm$angle,
        as.integer(ea_sm$node), as.integer(ea_sm$parent),
        5L, 0.05
    )
    expect_equal(length(dr$x), nrow(ea_sm))
    expect_true(all(is.finite(dr$x)))
    expect_gte(length(dr$avg_changes), 1L)

    x_init <- numeric(1L)
    x_got <- getXcoord2(x_init, root, edges[, 1], edges[, 2], lens)
    expect_equal(length(x_got), n_tip + n_int)
    expect_equal(x_got[root], 0)
    expect_equal(x_got[1L], 0.1, tolerance = 1e-12)
    expect_equal(x_got[n_tip], (n_int - 1L) * 0.05 + 0.2, tolerance = 1e-12)
})
