// Linear-time O(N) C++ coordinate kernels for rooted and unrooted tree layouts.
//
// Replaces O(N^2) R bottlenecks on large trees (5,000 - 50,000+ tips):
//   1. ycoord_postorder_cpp: eliminates O(N^2) depth-level scans in getYcoord()
//   2. slanted_coords_cpp: eliminates O(N^2) memory/time ape::prop.part() in .slanted_coords()
//   3. xcoord_bfs_cpp: eliminates R split() + list allocations in getXcoord2()
//   4. equal_angle_cpp: flat CSR equal-angle layout using R::cospi / R::sinpi
//   5. unrooted_equal_angle_cpp: flat CSR O(N) root-independent equal-angle layout

#include <Rcpp.h>
#include <Rmath.h>
#include <cmath>
#include <vector>

using namespace Rcpp;

static const double kTwoPi = 2.0 * std::acos(-1.0);
static const double kPiVal = std::acos(-1.0);

struct FlatCSR {
    int max_id;
    std::vector<int> head;
    std::vector<int> count;
    std::vector<int> children;
    std::vector<int> child_edge;
    std::vector<int> parent_of;
    std::vector<char> in_tree;

    void build(const int* ep, const int* ec, int n_edges, int min_max_id) {
        max_id = min_max_id;
        for (int e = 0; e < n_edges; ++e) {
            if (ep[e] > max_id) max_id = ep[e];
            if (ec[e] > max_id) max_id = ec[e];
        }
        count.assign(max_id + 1, 0);
        parent_of.assign(max_id + 1, 0);
        in_tree.assign(max_id + 1, 0);
        for (int e = 0; e < n_edges; ++e) {
            const int p = ep[e];
            const int c = ec[e];
            if (p != c && p > 0 && c > 0) {
                count[p]++;
                parent_of[c] = p;
                in_tree[p] = 1;
                in_tree[c] = 1;
            }
        }
        head.assign(max_id + 2, 0);
        for (int v = 1; v <= max_id; ++v) {
            head[v + 1] = head[v] + count[v];
        }
        children.resize(head[max_id + 1]);
        child_edge.resize(head[max_id + 1]);
        std::vector<int> cur(head.begin(), head.end());
        for (int e = 0; e < n_edges; ++e) {
            const int p = ep[e];
            const int c = ec[e];
            if (p != c && p > 0 && c > 0) {
                const int pos = cur[p]++;
                children[pos] = c;
                child_edge[pos] = e;
            }
        }
    }
};

// [[Rcpp::export]]
NumericVector ycoord_postorder_cpp(const IntegerMatrix& edge, int n_nodes,
                                   const NumericVector& y_init) {
    const int n_edges = edge.nrow();
    NumericVector y = clone(y_init);
    if (n_edges == 0 || n_nodes <= 0) return y;

    const int* ep = &edge(0, 0);
    const int* ec = ep + n_edges;

    FlatCSR csr;
    csr.build(ep, ec, n_edges, n_nodes);

    // Collect roots (nodes in tree with parent_of[v] == 0)
    std::vector<int> order;
    order.reserve(csr.max_id);
    std::vector<int> stk;
    stk.reserve(csr.max_id);
    for (int v = 1; v <= csr.max_id; ++v) {
        if (csr.in_tree[v] && csr.parent_of[v] == 0) {
            stk.push_back(v);
            while (!stk.empty()) {
                const int u = stk.back();
                stk.pop_back();
                order.push_back(u);
                const int s = csr.head[u];
                const int e = s + csr.count[u];
                for (int k = e - 1; k >= s; --k) {
                    stk.push_back(csr.children[k]);
                }
            }
        }
    }

    // Reverse preorder = strict postorder (all children computed before parent)
    for (int idx = static_cast<int>(order.size()) - 1; idx >= 0; --idx) {
        const int u = order[idx];
        const int cnt = csr.count[u];
        if (cnt <= 0 || u > y.size()) continue;
        const int s = csr.head[u];
        double sum_y = 0.0;
        int n_valid = 0;
        for (int k = 0; k < cnt; ++k) {
            const int c = csr.children[s + k];
            if (c <= y.size()) {
                const double yc = y[c - 1];
                if (!ISNAN(yc)) {
                    sum_y += yc;
                    n_valid++;
                }
            }
        }
        if (n_valid > 0) {
            y[u - 1] = sum_y / static_cast<double>(n_valid);
        }
    }

    return y;
}

// [[Rcpp::export]]
List slanted_coords_cpp(const IntegerMatrix& edge, int n_tip, int n_nodes) {
    const int n_edges = edge.nrow();
    if (n_edges == 0) {
        const int sz = std::max(n_nodes, n_tip);
        return List::create(_["x"] = NumericVector(sz, 0.0),
                            _["y"] = NumericVector(sz, 1.0));
    }

    const int* ep = &edge(0, 0);
    const int* ec = ep + n_edges;

    FlatCSR csr;
    csr.build(ep, ec, n_edges, std::max(n_nodes, n_tip));
    const int N = csr.max_id;

    NumericVector y(N, 0.0);
    std::vector<int> tip_cnt(N + 1, 0);
    std::vector<double> tip_ysum(N + 1, 0.0);

    // Tips are numbered 1..Ntip in the order they appear in edge[, 2], matching
    // `tip.idx <- child[child <= Ntip]; y[tip.idx] <- seq(Ntip)`.
    int rank = 0;
    for (int e = 0; e < n_edges; ++e) {
        const int c = ec[e];
        if (c >= 1 && c <= n_tip) {
            rank++;
            y[c - 1] = static_cast<double>(rank);
            tip_cnt[c] = 1;
            tip_ysum[c] = static_cast<double>(rank);
        }
    }
    for (int t = 1; t <= n_tip && t <= N; ++t) {
        if (tip_cnt[t] == 0) {
            rank++;
            y[t - 1] = static_cast<double>(rank);
            tip_cnt[t] = 1;
            tip_ysum[t] = static_cast<double>(rank);
        }
    }

    std::vector<int> order;
    order.reserve(N);
    std::vector<int> stk;
    stk.reserve(N);
    for (int v = 1; v <= N; ++v) {
        if (csr.in_tree[v] && csr.parent_of[v] == 0) {
            stk.push_back(v);
            while (!stk.empty()) {
                const int u = stk.back();
                stk.pop_back();
                order.push_back(u);
                const int s = csr.head[u];
                const int e = s + csr.count[u];
                for (int k = e - 1; k >= s; --k) {
                    stk.push_back(csr.children[k]);
                }
            }
        }
    }

    int max_nd = 0;
    for (int idx = static_cast<int>(order.size()) - 1; idx >= 0; --idx) {
        const int u = order[idx];
        const int cnt = csr.count[u];
        if (cnt > 0) {
            const int s = csr.head[u];
            int c_sum = 0;
            double y_sum = 0.0;
            for (int k = 0; k < cnt; ++k) {
                const int c = csr.children[s + k];
                c_sum += tip_cnt[c];
                y_sum += tip_ysum[c];
            }
            tip_cnt[u] = c_sum;
            tip_ysum[u] = y_sum;
            if (c_sum > 0) {
                y[u - 1] = y_sum / static_cast<double>(c_sum);
            }
        }
        if (tip_cnt[u] > max_nd) max_nd = tip_cnt[u];
    }

    NumericVector x(N, 0.0);
    for (int v = 1; v <= N; ++v) {
        x[v - 1] = std::fabs(static_cast<double>(tip_cnt[v] - max_nd));
    }

    return List::create(_["x"] = x, _["y"] = y);
}

// [[Rcpp::export]]
NumericVector xcoord_bfs_cpp(int n_len, int root,
                             const IntegerVector& parent,
                             const IntegerVector& child,
                             const NumericVector& step,
                             double start) {
    const int n_edges = parent.size();
    int max_id = std::max(n_len, root);
    for (int e = 0; e < n_edges; ++e) {
        if (parent[e] > max_id) max_id = parent[e];
        if (child[e] > max_id) max_id = child[e];
    }
    const int out_len = max_id;
    NumericVector x(out_len, NA_REAL);
    if (root < 1 || root > max_id) return x;
    x[root - 1] = start;
    if (n_edges == 0) return x;

    FlatCSR csr;
    csr.build(parent.begin(), child.begin(), n_edges, max_id);

    std::vector<double> x_buf(max_id + 1, NA_REAL);
    x_buf[root] = start;

    std::vector<int> q(max_id + 1);
    int qh = 0, qt = 0;
    q[qt++] = root;
    while (qh < qt) {
        const int u = q[qh++];
        const double xu = x_buf[u];
        const int s = csr.head[u];
        const int cnt = csr.count[u];
        for (int k = 0; k < cnt; ++k) {
            const int c = csr.children[s + k];
            const int ei = csr.child_edge[s + k];
            x_buf[c] = xu + step[ei];
            q[qt++] = c;
        }
    }

    for (int i = 1; i <= out_len; ++i) {
        x[i - 1] = x_buf[i];
    }
    return x;
}

// [[Rcpp::export]]
List equal_angle_cpp(const IntegerMatrix& edge, int n_nodes, int root,
                     const NumericVector& brlen_by_id) {
    const int n_edges = edge.nrow();
    NumericVector x(n_nodes, 0.0);
    NumericVector y(n_nodes, 0.0);
    NumericVector start(n_nodes, 0.0);
    NumericVector end(n_nodes, 0.0);
    NumericVector angle(n_nodes, 0.0);
    if (root >= 1 && root <= n_nodes) {
        end[root - 1] = 2.0;
    }
    if (n_edges == 0 || root < 1) {
        return List::create(_["x"] = x, _["y"] = y, _["start"] = start,
                            _["end"] = end, _["angle"] = angle);
    }

    const int* ep = &edge(0, 0);
    const int* ec = ep + n_edges;

    FlatCSR csr;
    csr.build(ep, ec, n_edges, std::max(n_nodes, root));
    const int max_id = csr.max_id;

    // Preorder from root -> postorder tip counts matching .count_tips_postorder()
    // (tips get 1; internal nodes get sum(children_tips) + 1 for self_include = TRUE)
    std::vector<int> order;
    order.reserve(max_id);
    {
        std::vector<int> stk;
        stk.reserve(max_id);
        stk.push_back(root);
        while (!stk.empty()) {
            const int u = stk.back();
            stk.pop_back();
            order.push_back(u);
            const int s = csr.head[u];
            const int e = s + csr.count[u];
            for (int k = e - 1; k >= s; --k) {
                stk.push_back(csr.children[k]);
            }
        }
    }

    std::vector<int> tip_desc(max_id + 1, 0);
    std::vector<int> nb_sp(max_id + 1, 0);
    for (int idx = static_cast<int>(order.size()) - 1; idx >= 0; --idx) {
        const int u = order[idx];
        const int cnt = csr.count[u];
        if (cnt == 0) {
            tip_desc[u] = 1;
            nb_sp[u] = 1;
        } else {
            const int s = csr.head[u];
            int sum_t = 0;
            for (int k = 0; k < cnt; ++k) {
                sum_t += tip_desc[csr.children[s + k]];
            }
            tip_desc[u] = sum_t;
            nb_sp[u] = sum_t + 1;
        }
    }

    // Top-down preorder angular sector subdivision (parents always processed before children)
    for (size_t idx = 0; idx < order.size(); ++idx) {
        const int u = order[idx];
        const int cnt = csr.count[u];
        if (cnt == 0 || u > n_nodes) continue;

        const double cur_ntip = static_cast<double>(nb_sp[u]);
        const double seg_start = start[u - 1];
        const double total_angle = end[u - 1] - seg_start;
        const double cur_x = x[u - 1];
        const double cur_y = y[u - 1];
        const int s = csr.head[u];

        double cum_alpha = 0.0;
        for (int k = 0; k < cnt; ++k) {
            const int c = csr.children[s + k];
            if (c > n_nodes) continue;
            const double alpha = total_angle * static_cast<double>(nb_sp[c]) / cur_ntip;
            const double seg_offset = cum_alpha;
            cum_alpha += alpha;
            const double beta = seg_start + seg_offset + alpha * 0.5;
            const double len_c = (c <= brlen_by_id.size()) ? brlen_by_id[c - 1] : 0.0;

            x[c - 1] = cur_x + ::cospi(beta) * len_c;
            y[c - 1] = cur_y + ::sinpi(beta) * len_c;
            const double sgn = (beta > 1.0) ? 1.0 : ((beta < 1.0) ? -1.0 : 0.0);
            angle[c - 1] = -90.0 - 180.0 * beta * sgn;
            start[c - 1] = seg_start + seg_offset;
            end[c - 1] = seg_start + cum_alpha;
        }
    }

    return List::create(_["x"] = x, _["y"] = y, _["start"] = start,
                        _["end"] = end, _["angle"] = angle);
}

// [[Rcpp::export]]
List unrooted_equal_angle_cpp(const IntegerVector& node,
                              const IntegerVector& parent,
                              const NumericVector& bl) {
    const int n = node.size();
    NumericVector x_out(n, 0.0);
    NumericVector y_out(n, 0.0);
    if (n == 0) {
        return List::create(_["x"] = x_out, _["y"] = y_out);
    }

    int max_id = 0;
    for (int r = 0; r < n; ++r) {
        if (node[r] != NA_INTEGER && node[r] > max_id) max_id = node[r];
        if (parent[r] != NA_INTEGER && parent[r] > max_id) max_id = parent[r];
    }
    if (max_id <= 0) {
        return List::create(_["x"] = x_out, _["y"] = y_out);
    }

    std::vector<int> row_of_id(max_id + 1, -1);
    std::vector<int> count(max_id + 1, 0);
    int root = NA_INTEGER;
    for (int r = 0; r < n; ++r) {
        const int id = node[r];
        const int p = parent[r];
        if (id > 0) row_of_id[id] = r;
        if (p == NA_INTEGER || p == id) {
            if (root == NA_INTEGER) root = id;
        } else if (p > 0 && id > 0) {
            count[p]++;
        }
    }
    if (root == NA_INTEGER || root <= 0) {
        return List::create(_["x"] = x_out, _["y"] = y_out);
    }

    std::vector<int> head(max_id + 2, 0);
    for (int v = 1; v <= max_id; ++v) head[v + 1] = head[v] + count[v];
    std::vector<int> children(head[max_id + 1]);
    std::vector<int> cur(head.begin(), head.end());
    for (int r = 0; r < n; ++r) {
        const int id = node[r];
        const int p = parent[r];
        if (p != NA_INTEGER && p != id && p > 0 && id > 0) {
            children[cur[p]++] = id;
        }
    }

    std::vector<int> ord(n);
    int qh = 0, qt = 0;
    ord[qt++] = root;
    while (qh < qt) {
        const int id = ord[qh++];
        const int s = head[id];
        const int cnt = count[id];
        for (int k = 0; k < cnt; ++k) {
            ord[qt++] = children[s + k];
        }
    }

    std::vector<int> size(max_id + 1, 0);
    for (int i = qt - 1; i >= 0; --i) {
        const int id = ord[i];
        const int cnt = count[id];
        if (cnt == 0) {
            size[id] = 1;
        } else {
            const int s = head[id];
            int sum_s = 0;
            for (int k = 0; k < cnt; ++k) sum_s += size[children[s + k]];
            size[id] = sum_s;
        }
    }
    const double total = static_cast<double>(size[root]);
    if (total <= 0.0) {
        return List::create(_["x"] = x_out, _["y"] = y_out);
    }

    std::vector<double> x(max_id + 1, 0.0);
    std::vector<double> y(max_id + 1, 0.0);
    std::vector<double> dir_to_parent(max_id + 1, NA_REAL);

    for (int i = 0; i < qt; ++i) {
        const int id = ord[i];
        const int cnt = count[id];
        if (cnt == 0) continue;
        double cur_ang = (id == root)
            ? 0.0
            : (dir_to_parent[id] + kPiVal * (total - static_cast<double>(size[id])) / total);
        const int s = head[id];
        for (int k = 0; k < cnt; ++k) {
            const int c = children[s + k];
            const double alpha = kTwoPi * static_cast<double>(size[c]) / total;
            const double d = cur_ang + alpha * 0.5;
            dir_to_parent[c] = d + kPiVal;
            const int r = row_of_id[c];
            const double len_c = (r >= 0) ? bl[r] : 0.0;
            x[c] = x[id] + len_c * std::cos(d);
            y[c] = y[id] + len_c * std::sin(d);
            cur_ang += alpha;
        }
    }

    for (int r = 0; r < n; ++r) {
        const int id = node[r];
        if (id > 0 && id <= max_id) {
            x_out[r] = x[id];
            y_out[r] = y[id];
        }
    }
    return List::create(_["x"] = x_out, _["y"] = y_out);
}
