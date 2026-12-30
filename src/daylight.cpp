// Multi-round and single-round C++ engine for the unrooted equal-daylight layout.
//
// Builds a flat 0-based row-indexed CSR topology once across all MAX_COUNT
// rounds (daylight_rounds_cpp), avoiding per-round std::vector<std::vector<int>>
// allocations, BFS/DFS rebuilds, and row_of_id indirections in the inner loop.
//
// Coincident nodes (zero-length branches where x == x_origin && y == y_origin)
// receive NA_REAL in theta[] so they do not inject phantom atan2(0, 0) = 0 deg
// rays; on strictly positive branch lengths, every floating-point operation is
// bit-identical to the R reference implementation.

#include <Rcpp.h>
#include <cmath>
#include <vector>
#include <algorithm>

using namespace Rcpp;

static const double kPi = std::acos(-1.0);

static inline double angle_or_na(double x0, double y0, double x, double y) {
    const double dx = x - x0;
    const double dy = y - y0;
    if (dx == 0.0 && dy == 0.0) return NA_REAL;
    return std::atan2(dy, dx) / kPi;
}

static inline double wrap_pm1(double d) {
    while (d > 1.0) d -= 2.0;
    while (d < -1.0) d += 2.0;
    return d;
}

static void minimal_enclosing_arc(const std::vector<double>& angs,
                                  double& theta_left, double& theta_right) {
    if (angs.empty()) {
        theta_left = NA_REAL;
        theta_right = NA_REAL;
        return;
    }
    if (angs.size() == 1) {
        theta_left = angs[0];
        theta_right = angs[0];
        return;
    }
    std::vector<double> s = angs;
    std::sort(s.begin(), s.end());
    const size_t m = s.size();
    double max_gap = -1.0;
    size_t idx_max = 0;
    for (size_t i = 0; i < m; ++i) {
        const double nxt = (i + 1 < m) ? s[i + 1] : (s[0] + 2.0);
        const double gap = nxt - s[i];
        if (gap > max_gap) {
            max_gap = gap;
            idx_max = i;
        }
    }
    theta_left = s[idx_max];
    theta_right = s[(idx_max + 1) % m];
}

struct DaylightRowTopology {
    int n;
    int root_row;
    int n_internal;
    std::vector<int> parent_row;
    std::vector<int> ch_head;
    std::vector<int> ch_count;
    std::vector<int> ch_rows;
    std::vector<int> internal_rows;
    std::vector<int> preorder_rows;
    std::vector<int> tin;
    std::vector<int> sz;

    void build(const IntegerVector& node, const IntegerVector& parent) {
        n = node.size();
        root_row = -1;
        n_internal = 0;
        if (n == 0) return;

        int max_id = 0;
        for (int r = 0; r < n; ++r) {
            if (node[r] != NA_INTEGER && node[r] > max_id) max_id = node[r];
            if (parent[r] != NA_INTEGER && parent[r] > max_id) max_id = parent[r];
        }
        std::vector<int> row_of_id(max_id + 1, -1);
        for (int r = 0; r < n; ++r) {
            if (node[r] >= 0) row_of_id[node[r]] = r;
        }

        parent_row.assign(n, -1);
        ch_count.assign(n, 0);
        for (int r = 0; r < n; ++r) {
            const int id = node[r];
            const int p = parent[r];
            if (p == NA_INTEGER || p == id) {
                if (root_row < 0) root_row = r;
            } else if (p >= 0 && p <= max_id && row_of_id[p] >= 0) {
                const int pr = row_of_id[p];
                parent_row[r] = pr;
                ch_count[pr]++;
            }
        }

        ch_head.assign(n + 1, 0);
        for (int r = 0; r < n; ++r) {
            ch_head[r + 1] = ch_head[r] + ch_count[r];
        }
        ch_rows.resize(ch_head[n]);
        std::vector<int> cur(ch_head.begin(), ch_head.end());
        for (int r = 0; r < n; ++r) {
            const int pr = parent_row[r];
            if (pr >= 0) {
                ch_rows[cur[pr]++] = r;
            }
        }

        if (root_row < 0) return;

        std::vector<int> bfs;
        bfs.reserve(n);
        bfs.push_back(root_row);
        for (size_t i = 0; i < bfs.size(); ++i) {
            const int u = bfs[i];
            const int s = ch_head[u];
            const int cnt = ch_count[u];
            for (int j = 0; j < cnt; ++j) bfs.push_back(ch_rows[s + j]);
        }
        internal_rows.clear();
        internal_rows.reserve(n);
        for (size_t i = 0; i < bfs.size(); ++i) {
            if (ch_count[bfs[i]] > 0) internal_rows.push_back(bfs[i]);
        }
        n_internal = static_cast<int>(internal_rows.size());
        if (n_internal == 0) return;

        preorder_rows.clear();
        preorder_rows.reserve(n);
        {
            std::vector<int> st;
            st.reserve(n);
            st.push_back(root_row);
            while (!st.empty()) {
                const int u = st.back();
                st.pop_back();
                preorder_rows.push_back(u);
                const int s = ch_head[u];
                const int cnt = ch_count[u];
                for (int q = cnt - 1; q >= 0; --q) {
                    st.push_back(ch_rows[s + q]);
                }
            }
        }

        const int m = static_cast<int>(preorder_rows.size());
        tin.assign(n, -1);
        sz.assign(n, 1);
        for (int i = 0; i < m; ++i) tin[preorder_rows[i]] = i;
        for (int i = m - 1; i > 0; --i) {
            const int u = preorder_rows[i];
            const int pr = parent_row[u];
            if (pr >= 0) sz[pr] += sz[u];
        }
    }
};

struct DaylightWorkspace {
    std::vector<int> owner;
    std::vector<double> theta;
    std::vector<int> flat;
    std::vector<int> counts, offsets, pos;
    std::vector<double> angle_left, angle_beta;
    std::vector<double> sorted_left, sorted_beta;
    std::vector<int> order_idx;

    void init(int n) {
        owner.assign(n, -1);
        theta.assign(n, NA_REAL);
        flat.assign(n, 0);
    }
};

static double run_one_daylight_round(const DaylightRowTopology& topo,
                                     DaylightWorkspace& ws,
                                     double* x, double* y) {
    const int n = topo.n;
    double total_max = 0.0;

    for (int oi = 0; oi < topo.n_internal; ++oi) {
        const int origin_row = topo.internal_rows[oi];
        const int pr = topo.parent_row[origin_row];
        const bool has_parent_side = (pr >= 0);
        const int k = topo.ch_count[origin_row];
        const int ch_s = topo.ch_head[origin_row];
        const int n_sub = k + (has_parent_side ? 1 : 0);
        if (n_sub <= 2) continue;

        std::fill(ws.owner.begin(), ws.owner.end(), has_parent_side ? k : -1);
        for (int j = 0; j < k; ++j) {
            const int c_row = topo.ch_rows[ch_s + j];
            const int start = topo.tin[c_row];
            const int end = start + topo.sz[c_row];
            for (int q = start; q < end; ++q) {
                ws.owner[topo.preorder_rows[q]] = j;
            }
        }

        ws.counts.assign(n_sub, 0);
        ws.offsets.assign(n_sub, 0);
        for (int j = 0; j < k; ++j) {
            ws.counts[j] = topo.sz[topo.ch_rows[ch_s + j]];
        }
        if (has_parent_side) {
            ws.counts[k] = n - topo.sz[origin_row] + 1;
        }
        for (int j = 1; j < n_sub; ++j) {
            ws.offsets[j] = ws.offsets[j - 1] + ws.counts[j - 1];
        }
        ws.pos = ws.offsets;
        for (int r = 0; r < n; ++r) {
            const int j = ws.owner[r];
            if (j >= 0) ws.flat[ws.pos[j]++] = r;
        }

        const double xo = x[origin_row];
        const double yo = y[origin_row];
        const int total_members = ws.offsets[n_sub - 1] + ws.counts[n_sub - 1];
        for (int q = 0; q < total_members; ++q) {
            const int r = ws.flat[q];
            ws.theta[r] = angle_or_na(xo, yo, x[r], y[r]);
        }

        ws.angle_left.assign(n_sub, 0.0);
        ws.angle_beta.assign(n_sub, 0.0);

        for (int si = 0; si < n_sub; ++si) {
            const int b_start = ws.offsets[si];
            const int b_end = b_start + ws.counts[si];
            const int sub_root = (si < k) ? topo.ch_rows[ch_s + si] : pr;
            double theta_left = NA_REAL;
            double theta_right = NA_REAL;

            if (si < k) {
                theta_left = ws.theta[sub_root];
                if (ISNAN(theta_left)) {
                    for (int ii = b_start; ii < b_end; ++ii) {
                        const int mr = ws.flat[ii];
                        if (mr != origin_row && !ISNAN(ws.theta[mr])) {
                            theta_left = ws.theta[mr];
                            break;
                        }
                    }
                }
                theta_right = theta_left;
            } else if (sub_root == origin_row) {
                if (k == 0) {
                    theta_left = 0.0;
                    theta_right = 0.0;
                } else if (k == 2 &&
                           !ISNAN(ws.theta[topo.ch_rows[ch_s]]) &&
                           !ISNAN(ws.theta[topo.ch_rows[ch_s + 1]])) {
                    const double t1 = ws.theta[topo.ch_rows[ch_s]];
                    const double t2 = ws.theta[topo.ch_rows[ch_s + 1]];
                    double delta = t1 - t2;
                    if (delta > 1) delta = delta - 2;
                    else if (delta < -1) delta = delta + 2;
                    if (delta >= 0) { theta_left = t1; theta_right = t2; }
                    else { theta_left = t2; theta_right = t1; }
                } else {
                    std::vector<double> seed_angs;
                    seed_angs.reserve(k);
                    for (int j = 0; j < k; ++j) {
                        const int cr = topo.ch_rows[ch_s + j];
                        if (!ISNAN(ws.theta[cr])) {
                            seed_angs.push_back(ws.theta[cr]);
                        }
                    }
                    minimal_enclosing_arc(seed_angs, theta_left, theta_right);
                }
            } else if (topo.root_row >= 0) {
                theta_left = ws.theta[topo.root_row];
                if (ISNAN(theta_left)) {
                    for (int ii = b_start; ii < b_end; ++ii) {
                        const int mr = ws.flat[ii];
                        if (mr != origin_row && !ISNAN(ws.theta[mr])) {
                            theta_left = ws.theta[mr];
                            break;
                        }
                    }
                }
                theta_right = theta_left;
            } else {
                theta_left = 0.0;
                theta_right = 0.0;
            }

            if (ISNAN(theta_left) || b_start == b_end) {
                ws.angle_left[si] = 0.0;
                ws.angle_beta[si] = 0.0;
                continue;
            }

            double arc_left = theta_left;
            double arc_right = theta_right;

            for (int ii = b_start; ii < b_end; ++ii) {
                const int p_row = ws.flat[ii];
                const int p_cnt = topo.ch_count[p_row];
                if (p_row == origin_row || p_cnt == 0) continue;
                const double theta_parent_raw = ws.theta[p_row];
                const int p_s = topo.ch_head[p_row];
                for (int jj = 0; jj < p_cnt; ++jj) {
                    const int c_row = topo.ch_rows[p_s + jj];
                    if (c_row == origin_row) continue;
                    const double theta_child = ws.theta[c_row];
                    if (ISNAN(theta_child)) continue;

                    if ((arc_left < arc_right &&
                         !(theta_child > arc_left && theta_child < arc_right)) ||
                        (arc_left > arc_right &&
                         (theta_child < arc_left && theta_child > arc_right))) {
                        continue;
                    }

                    double theta_parent = theta_parent_raw;
                    if (ISNAN(theta_parent)) {
                        const double dl = std::fabs(wrap_pm1(theta_child - arc_left));
                        const double dr = std::fabs(wrap_pm1(theta_child - arc_right));
                        theta_parent = (dl <= dr) ? arc_left : arc_right;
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
            ws.angle_left[si] = arc_left;
            double beta = arc_left - arc_right;
            if (beta < 0) beta += 2;
            ws.angle_beta[si] = beta;
        }

        ws.order_idx.resize(n_sub);
        for (int i = 0; i < n_sub; ++i) ws.order_idx[i] = i;
        const std::vector<double>& al_ref = ws.angle_left;
        std::stable_sort(ws.order_idx.begin(), ws.order_idx.end(),
                         [&al_ref](int a, int b) {
                             return al_ref[a] < al_ref[b];
                         });

        ws.sorted_left.resize(n_sub);
        ws.sorted_beta.resize(n_sub);
        for (int i = 0; i < n_sub; ++i) {
            ws.sorted_left[i] = ws.angle_left[ws.order_idx[i]];
            ws.sorted_beta[i] = ws.angle_beta[ws.order_idx[i]];
        }
        long double sum_beta = 0.0L;
        for (int i = 0; i < n_sub; ++i) sum_beta += (long double)ws.sorted_beta[i];
        const double total_daylight = 2.0 - (double)sum_beta;
        if (total_daylight <= 0.0) {
            continue;
        }
        const double d = total_daylight / (double)n_sub;
        double new_left_angle = ws.sorted_left[0];
        double max_change = 0.0;

        for (int i = 1; i < n_sub; ++i) {
            new_left_angle = new_left_angle + d + ws.sorted_beta[i];
            const double adjust_angle = new_left_angle - ws.sorted_left[i];
            const double abs_adj = std::fabs(adjust_angle);
            if (abs_adj > max_change) max_change = abs_adj;

            const int si_rot = ws.order_idx[i];
            const int b_start = ws.offsets[si_rot];
            const int b_end = b_start + ws.counts[si_rot];
            const double cp = cospi(adjust_angle);
            const double sp = sinpi(adjust_angle);
            const double px = x[origin_row];
            const double py = y[origin_row];
            for (int q = b_start; q < b_end; ++q) {
                const int rr = ws.flat[q];
                const double dx = x[rr] - px;
                const double dy = y[rr] - py;
                x[rr] = cp * dx - sp * dy + px;
                y[rr] = sp * dx + cp * dy + py;
            }
        }
        total_max += max_change;
    }

    return total_max;
}

// [[Rcpp::export]]
List daylight_round_cpp(NumericVector x_in, NumericVector y_in,
                        NumericVector angle_in, IntegerVector node,
                        IntegerVector parent) {
    NumericVector x = clone(x_in);
    NumericVector y = clone(y_in);
    NumericVector angle = clone(angle_in);
    if (node.size() == 0) {
        return List::create(_["x"] = x, _["y"] = y, _["angle"] = angle,
                            _["total_max"] = 0.0, _["n_internal"] = 0);
    }

    DaylightRowTopology topo;
    topo.build(node, parent);
    if (topo.n_internal == 0) {
        return List::create(_["x"] = x, _["y"] = y, _["angle"] = angle,
                            _["total_max"] = 0.0, _["n_internal"] = 0);
    }

    DaylightWorkspace ws;
    ws.init(topo.n);
    const double total_max = run_one_daylight_round(topo, ws, x.begin(), y.begin());

    return List::create(_["x"] = x, _["y"] = y, _["angle"] = angle,
                        _["total_max"] = total_max,
                        _["n_internal"] = topo.n_internal);
}

// [[Rcpp::export]]
List daylight_rounds_cpp(NumericVector x_in, NumericVector y_in,
                         NumericVector angle_in, IntegerVector node,
                         IntegerVector parent, int max_count,
                         double min_avg_change) {
    NumericVector x = clone(x_in);
    NumericVector y = clone(y_in);
    NumericVector angle = clone(angle_in);
    NumericVector avg_changes;
    if (node.size() == 0 || max_count <= 0) {
        return List::create(_["x"] = x, _["y"] = y, _["angle"] = angle,
                            _["avg_changes"] = avg_changes,
                            _["n_internal"] = 0);
    }

    DaylightRowTopology topo;
    topo.build(node, parent);
    if (topo.n_internal == 0) {
        return List::create(_["x"] = x, _["y"] = y, _["angle"] = angle,
                            _["avg_changes"] = avg_changes,
                            _["n_internal"] = 0);
    }

    DaylightWorkspace ws;
    ws.init(topo.n);
    std::vector<double> changes;
    changes.reserve(max_count);

    for (int round = 0; round < max_count; ++round) {
        const double total_max = run_one_daylight_round(topo, ws, x.begin(), y.begin());
        const double ave_change = total_max / static_cast<double>(topo.n_internal);
        changes.push_back(ave_change);
        if (ave_change <= min_avg_change) break;
    }

    return List::create(_["x"] = x, _["y"] = y, _["angle"] = angle,
                        _["avg_changes"] = NumericVector(changes.begin(), changes.end()),
                        _["n_internal"] = topo.n_internal);
}
