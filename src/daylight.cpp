// One full round of the daylight layout: every internal node rotates the
// subtree with the largest gap to even out the daylight angles. This replaces
// the R loop in applyLayoutDaylight() and the O(n^2) subtree cache
// (.daylightBuildCache()) for the layout itself; the R implementation stays as
// the reference under options(treelayout.daylight_cpp = FALSE).
//
// Subtrees are rebuilt for each origin from the parent/children arrays, so
// memory is O(n) instead of storing every node's subtree partition (O(n^2)).
// Members are pushed into per-subtree buckets in data row order, which is the
// order the R reference visits them, and the arithmetic reproduces the R
// reference bit for bit: cospi()/sinpi() come from R and the angle sum is
// accumulated in long double like R's sum().

#include <Rcpp.h>
#include <cmath>
#include <vector>
#include <algorithm>

using namespace Rcpp;

static const double kPi = std::acos(-1.0);

static inline double angle_between(double x0, double y0, double x, double y) {
    return std::atan2(y - y0, x - x0) / kPi;
}

// [[Rcpp::export]]
List daylight_round_cpp(NumericVector x_in, NumericVector y_in,
                        NumericVector angle_in, IntegerVector node,
                        IntegerVector parent) {
    const int n = node.size();
    if (x_in.size() != n || y_in.size() != n || angle_in.size() != n ||
        parent.size() != n) {
        stop("daylight_round_cpp: x, y, angle, node and parent must have the same length");
    }
    NumericVector x = clone(x_in);
    NumericVector y = clone(y_in);
    NumericVector angle = clone(angle_in);
    if (n == 0) {
        return List::create(_["x"] = x, _["y"] = y, _["angle"] = angle,
                            _["total_max"] = 0.0, _["n_internal"] = 0);
    }

    int max_id = 0;
    for (int r = 0; r < n; ++r) {
        const int id = node[r];
        if (id == NA_INTEGER || id <= 0) {
            stop("daylight_round_cpp: `node` must contain positive, non-missing ids");
        }
        if (id > max_id) max_id = id;
        const int p = parent[r];
        if (p != NA_INTEGER) {
            if (p <= 0) {
                stop("daylight_round_cpp: `parent` must be a positive id or NA");
            }
            if (p > max_id) max_id = p;
        }
    }
    std::vector<int> row_of_id(max_id + 1, -1);
    for (int r = 0; r < n; ++r) {
        const int id = node[r];
        if (row_of_id[id] != -1) {
            stop("daylight_round_cpp: `node` ids must be unique");
        }
        row_of_id[id] = r;
    }
    for (int r = 0; r < n; ++r) {
        const int p = parent[r];
        if (p != NA_INTEGER && row_of_id[p] == -1) {
            stop("daylight_round_cpp: `parent` refers to an unknown node id");
        }
    }

    std::vector<std::vector<int> > children(max_id + 1);
    for (int r = 0; r < n; ++r) {
        const int id = node[r];
        const int p = parent[r];
        if (p != NA_INTEGER && p != id) {
            children[p].push_back(id);
        }
    }
    std::vector<char> has_children(max_id + 1, 0);
    for (int r = 0; r < n; ++r) {
        const int id = node[r];
        if (!children[id].empty()) has_children[id] = 1;
    }

    int root_id = NA_INTEGER;
    for (int r = 0; r < n; ++r) {
        if (parent[r] == NA_INTEGER || parent[r] == node[r]) {
            root_id = node[r];
            break;
        }
    }

    std::vector<int> internal;
    if (root_id != NA_INTEGER) {
        std::vector<int> bfs;
        bfs.push_back(root_id);
        for (size_t i = 0; i < bfs.size(); ++i) {
            const std::vector<int>& ch = children[bfs[i]];
            for (size_t j = 0; j < ch.size(); ++j) bfs.push_back(ch[j]);
        }
        for (size_t i = 0; i < bfs.size(); ++i) {
            if (has_children[bfs[i]]) internal.push_back(bfs[i]);
        }
    }
    const int n_internal = static_cast<int>(internal.size());
    if (n_internal == 0) {
        return List::create(_["x"] = x, _["y"] = y, _["angle"] = angle,
                            _["total_max"] = 0.0, _["n_internal"] = 0);
    }

    // DFS preorder: a subtree is a contiguous slice of preorder, so assigning
    // each node to its origin-subtree is an interval write, not a DFS.
    std::vector<int> preorder;
    preorder.reserve(n);
    {
        std::vector<int> st;
        st.push_back(root_id);
        while (!st.empty()) {
            const int id = st.back();
            st.pop_back();
            preorder.push_back(id);
            const std::vector<int>& ch = children[id];
            for (int q = static_cast<int>(ch.size()) - 1; q >= 0; --q)
                st.push_back(ch[q]);
        }
    }
    const int m = static_cast<int>(preorder.size());
    std::vector<int> tin(max_id + 1, -1);
    std::vector<int> sz(max_id + 1, 1);
    for (int i = 0; i < m; ++i) tin[preorder[i]] = i;
    for (int i = m - 1; i > 0; --i) {
        const int id = preorder[i];
        const int pp = parent[row_of_id[id]];
        if (pp != NA_INTEGER && pp != id) sz[pp] += sz[id];
    }

    double total_max = 0.0;
    std::vector<int> owner(max_id + 1, -1);
    std::vector<double> theta(max_id + 1, 0.0);
    std::vector<int> flat(n, 0);
    std::vector<int> counts, offsets, pos;
    std::vector<double> angle_left, angle_beta;
    std::vector<int> order_idx;

    for (int oi = 0; oi < n_internal; ++oi) {
        const int origin = internal[oi];
        const int origin_row = row_of_id[origin];
        const int p = parent[origin_row];
        const bool has_parent_side = (p != NA_INTEGER && p != origin);
        const int k = static_cast<int>(children[origin].size());
        const int n_sub = k + (has_parent_side ? 1 : 0);
        if (n_sub <= 2) continue;

        std::fill(owner.begin(), owner.end(), has_parent_side ? k : -1);
        for (int j = 0; j < k; ++j) {
            const int c = children[origin][j];
            const int start = tin[c];
            const int end = start + sz[c];
            for (int q = start; q < end; ++q) owner[preorder[q]] = j;
        }

        counts.assign(n_sub, 0);
        offsets.assign(n_sub, 0);
        pos.assign(n_sub, 0);
        for (int j = 0; j < k; ++j) counts[j] = sz[children[origin][j]];
        if (has_parent_side) counts[k] = n - sz[origin] + 1;
        for (int j = 1; j < n_sub; ++j) offsets[j] = offsets[j - 1] + counts[j - 1];
        pos = offsets;
        for (int r = 0; r < n; ++r) {
            const int id = node[r];
            const int j = owner[id];
            if (j >= 0) flat[pos[j]++] = id;
        }

        const double xo = x[origin_row];
        const double yo = y[origin_row];
        const int total_members = offsets[n_sub - 1] + counts[n_sub - 1];
        for (int q = 0; q < total_members; ++q) {
            const int id = flat[q];
            const int r = row_of_id[id];
            theta[id] = angle_between(xo, yo, x[r], y[r]);
        }

        angle_left.assign(n_sub, 0.0);
        angle_beta.assign(n_sub, 0.0);
        const std::vector<int>& origin_children = children[origin];

        for (int si = 0; si < n_sub; ++si) {
            const int b_start = offsets[si];
            const int b_end = b_start + counts[si];
            const int sub_root = (si < k) ? origin_children[si] : p;
            double theta_left = NA_REAL;
            double theta_right = NA_REAL;

            if (si < k) {
                theta_left = theta[sub_root];
                theta_right = theta_left;
            } else if (sub_root == origin) {
                const std::vector<int>& oc = origin_children;
                if (oc.empty()) {
                    theta_left = 0.0;
                    theta_right = 0.0;
                } else if (oc.size() == 2) {
                    const double t1 = theta[oc[0]];
                    const double t2 = theta[oc[1]];
                    double delta = t1 - t2;
                    if (delta > 1) delta = delta - 2;
                    else if (delta < -1) delta = delta + 2;
                    if (delta >= 0) { theta_left = t1; theta_right = t2; }
                    else { theta_left = t2; theta_right = t1; }
                } else {
                    theta_left = theta[oc[0]];
                    theta_right = theta_left;
                }
            } else if (root_id != NA_INTEGER) {
                theta_left = theta[root_id];
                theta_right = theta_left;
            } else {
                theta_left = 0.0;
                theta_right = 0.0;
            }

            if (ISNAN(theta_left) || b_start == b_end) {
                angle_left[si] = 0.0;
                angle_beta[si] = 0.0;
                continue;
            }

            double arc_left = theta_left;
            double arc_right = theta_right;

            for (int ii = b_start; ii < b_end; ++ii) {
                const int pid = flat[ii];
                if (pid == origin || !has_children[pid]) continue;
                const double theta_parent = theta[pid];
                const std::vector<int>& ch = children[pid];
                for (size_t jj = 0; jj < ch.size(); ++jj) {
                    const int cid = ch[jj];
                    if (cid == origin) continue;
                    const double theta_child = theta[cid];
                    if ((arc_left < arc_right &&
                         !(theta_child > arc_left && theta_child < arc_right)) ||
                        (arc_left > arc_right &&
                         (theta_child < arc_left && theta_child > arc_right))) {
                        continue;
                    }
                    const double delta = theta_child - theta_parent;
                    double delta_adj = delta;
                    if (delta > 1) delta_adj = delta - 2;
                    else if (delta < -1) delta_adj = delta + 2;

                    double theta_child_adj = theta_child;
                    if (delta_adj > 0) {
                        if (std::fabs(delta) > 1) {
                            if (arc_left > 0 && theta_child < 0) {
                                theta_child_adj = theta_child + 2;
                            } else if (arc_left < 0 && theta_child > 0) {
                                theta_child_adj = theta_child - 2;
                            }
                        }
                        if (arc_left < theta_child_adj) arc_left = theta_child;
                    } else if (delta_adj < 0) {
                        if (std::fabs(delta) > 1) {
                            if (arc_right > 0 && theta_child < 0) {
                                theta_child_adj = theta_child + 2;
                            } else if (arc_right < 0 && theta_child > 0) {
                                theta_child_adj = theta_child - 2;
                            }
                        }
                        if (arc_right > theta_child_adj) arc_right = theta_child;
                    }
                }
            }

            if (arc_left < 0) arc_left += 2;
            if (arc_right < 0) arc_right += 2;
            angle_left[si] = arc_left;
            double beta = arc_left - arc_right;
            if (beta < 0) beta += 2;
            angle_beta[si] = beta;
        }

        order_idx.resize(n_sub);
        for (int i = 0; i < n_sub; ++i) order_idx[i] = i;
        std::stable_sort(order_idx.begin(), order_idx.end(),
                         [&angle_left](int a, int b) {
                             return angle_left[a] < angle_left[b];
                         });

        std::vector<double> sorted_left(n_sub);
        std::vector<double> sorted_beta(n_sub);
        for (int i = 0; i < n_sub; ++i) {
            sorted_left[i] = angle_left[order_idx[i]];
            sorted_beta[i] = angle_beta[order_idx[i]];
        }
        long double sum_beta = 0.0L;
        for (int i = 0; i < n_sub; ++i) sum_beta += (long double)sorted_beta[i];
        const double total_daylight = 2.0 - (double)sum_beta;
        const double d = total_daylight / (double)n_sub;
        double new_left_angle = sorted_left[0];
        double max_change = 0.0;

        for (int i = 1; i < n_sub; ++i) {
            new_left_angle = new_left_angle + d + sorted_beta[i];
            const double adjust_angle = new_left_angle - sorted_left[i];
            const double abs_adj = std::fabs(adjust_angle);
            if (abs_adj > max_change) max_change = abs_adj;

            const int si_rot = order_idx[i];
            const int b_start = offsets[si_rot];
            const int b_end = b_start + counts[si_rot];
            const double cp = cospi(adjust_angle);
            const double sp = sinpi(adjust_angle);
            const double px = x[origin_row];
            const double py = y[origin_row];
            for (int q = b_start; q < b_end; ++q) {
                const int rr = row_of_id[flat[q]];
                const double dx = x[rr] - px;
                const double dy = y[rr] - py;
                x[rr] = cp * dx - sp * dy + px;
                y[rr] = sp * dx + cp * dy + py;
            }
            // Keep the angle column in step with the R reference (see
            // .daylightRotatePoints): after rotating a subtree, recompute each
            // tip angle from its parent in the new coordinates. tree_layout()
            // later recomputes all angles through calculate_angle(), but direct
            // layoutDaylight() calls must match the R path too.
            for (int q = b_start; q < b_end; ++q) {
                const int id = flat[q];
                if (has_children[id]) continue;
                const int rr = row_of_id[id];
                const int pid = parent[rr];
                if (pid == NA_INTEGER || pid == id) continue;
                const int pr = row_of_id[pid];
                const double theta =
                    std::atan2(y[rr] - y[pr], x[rr] - x[pr]) / kPi;
                angle[rr] = 180.0 * (theta < 0.0 ? 2.0 + theta : theta);
            }
        }
        total_max += max_change;
    }

    return List::create(_["x"] = x, _["y"] = y, _["angle"] = angle,
                        _["total_max"] = total_max, _["n_internal"] = n_internal);
}
