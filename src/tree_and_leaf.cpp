// Force-directed relaxation for layoutTreeAndLeaf().
//
// The exact tip-tip repulsion is O(n_tips^2) per iteration. That loop is kept
// for theta <= 0 and as the leaf-level kernel; above that a Barnes-Hut
// quadtree (theta controls the opening angle) computes every tip's repulsion
// from nearby tips exactly and from distant clusters through their total
// weight and weighted position sums.
//
// positions are copied into contiguous x/y arrays once, the loop runs on
// those, and the result is written back to the R matrix at the end.
//
// Fallback directions for coincident points reproduce
// .treeAndLeafFallbackDirections(): angle = ((id_a + id_b) * 0.6180339887...)
// mod 1 * 2 * pi, which must match R's fmod semantics for negative sums.

#include <Rcpp.h>
#include <cmath>
#include <vector>
#include <algorithm>

using namespace Rcpp;

static const double kPi = std::acos(-1.0);

struct BHNode {
    double x0, y0, x1, y1;
    double cx, cy;
    double sx, sy;
    double sw, swx, swy;
    int count;
    int start, end;
    int child[4];
};

struct QuadTree {
    const std::vector<double>& tx;
    const std::vector<double>& ty;
    const std::vector<double>& tw;
    const std::vector<int>& tid;
    std::vector<int> ids;
    std::vector<int> tmp;
    std::vector<BHNode> nodes;
    int leaf_cap;

    QuadTree(const std::vector<double>& tx_, const std::vector<double>& ty_,
             const std::vector<double>& tw_, const std::vector<int>& tid_,
             std::vector<int> ids_, int leaf_cap_)
        : tx(tx_), ty(ty_), tw(tw_), tid(tid_), ids(std::move(ids_)),
          leaf_cap(leaf_cap_) {
        tmp.resize(ids.size());
        nodes.reserve(2 * ids.size() + 4);
    }

    int build(int lo, int hi, double x0, double y0, double x1, double y1,
              int depth) {
        const int ni = static_cast<int>(nodes.size());
        nodes.push_back(BHNode());
        double sx = 0.0, sy = 0.0, sw = 0.0, swx = 0.0, swy = 0.0;
        for (int k = lo; k < hi; ++k) {
            const int id = ids[k];
            sx += tx[id];
            sy += ty[id];
            sw += tw[id];
            swx += tw[id] * tx[id];
            swy += tw[id] * ty[id];
        }
        const int count = hi - lo;
        nodes[ni].x0 = x0;
        nodes[ni].y0 = y0;
        nodes[ni].x1 = x1;
        nodes[ni].y1 = y1;
        nodes[ni].sx = sx;
        nodes[ni].sy = sy;
        nodes[ni].sw = sw;
        nodes[ni].swx = swx;
        nodes[ni].swy = swy;
        nodes[ni].cx = sx / count;
        nodes[ni].cy = sy / count;
        nodes[ni].count = count;
        nodes[ni].start = lo;
        nodes[ni].end = hi;
        for (int q = 0; q < 4; ++q) nodes[ni].child[q] = -1;

        const double width = x1 - x0;
        const double height = y1 - y0;
        if (count <= leaf_cap || depth >= 32 ||
            (width <= 1e-12 && height <= 1e-12)) {
            return ni;
        }

        const double mx = (x0 + x1) / 2.0;
        const double my = (y0 + y1) / 2.0;
        int counts[4] = {0, 0, 0, 0};
        for (int k = lo; k < hi; ++k) {
            const int id = ids[k];
            const int q = (tx[id] > mx ? 1 : 0) + (ty[id] > my ? 2 : 0);
            counts[q]++;
        }
        int pos[4];
        pos[0] = lo;
        for (int q = 1; q < 4; ++q) pos[q] = pos[q - 1] + counts[q - 1];
        const int start_pos[4] = {pos[0], pos[1], pos[2], pos[3]};
        int fill[4] = {pos[0], pos[1], pos[2], pos[3]};
        for (int k = lo; k < hi; ++k) {
            const int id = ids[k];
            const int q = (tx[id] > mx ? 1 : 0) + (ty[id] > my ? 2 : 0);
            tmp[fill[q]++] = id;
        }
        for (int k = lo; k < hi; ++k) ids[k] = tmp[k];

        for (int q = 0; q < 4; ++q) {
            if (counts[q] == 0) continue;
            const double qx0 = (q & 1) ? mx : x0;
            const double qx1 = (q & 1) ? x1 : mx;
            const double qy0 = (q & 2) ? my : y0;
            const double qy1 = (q & 2) ? y1 : my;
            const int c = build(start_pos[q], start_pos[q] + counts[q],
                                qx0, qy0, qx1, qy1, depth + 1);
            nodes[ni].child[q] = c;
        }
        return ni;
    }

    inline void exact_pair(int i, int j, double leaf_force,
                           double& ax, double& ay) const {
        double dx = tx[j] - tx[i];
        double dy = ty[j] - ty[i];
        double dist2 = dx * dx + dy * dy;
        if (dist2 < 1e-12) {
            const double angle =
                std::fmod(((double)tid[i] + (double)tid[j]) * 0.618033988749895,
                          1.0) * 2.0 * kPi;
            // In the pairwise exact loop the fallback vector points from the
            // lower tip index to the higher one, so the force is antisymmetric.
            // Here query() is called once per tip with i as the queried tip:
            // flip the vector when i is the higher index to keep Newton's
            // third law (and bit-for-bit agreement with theta <= 0).
            const double sgn = (i < j) ? 1.0 : -1.0;
            dx = sgn * std::cos(angle);
            dy = sgn * std::sin(angle);
            dist2 = dx * dx + dy * dy;
        }
        const double dist = std::sqrt(dist2);
        const double magnitude =
            leaf_force * (tw[i] + tw[j]) / (dist2 + 1e-6);
        ax -= (dx / dist) * magnitude;
        ay -= (dy / dist) * magnitude;
    }

    void query(int i, int ni, double leaf_force, double theta,
               double& ax, double& ay) const {
        const BHNode& nd = nodes[ni];
        // An internal node can have fewer than four children: an empty child
        // slot is also -1, so checking child[0] alone misclassifies e.g. a
        // node with only the SW quadrant empty as a leaf and drops the forces
        // from all of its remaining children.
        const bool leaf = nd.child[0] < 0 && nd.child[1] < 0 &&
                          nd.child[2] < 0 && nd.child[3] < 0;
        if (leaf) {
            // A leaf above leaf_cap is a depth-capped cluster of coincident
            // points. Its pairwise repulsion must not be dropped: with zero
            // length edges every tip starts at the same point, so this is the
            // only force separating them. Keep the exact, deterministic pair
            // sum just like the theta <= 0 path.
            for (int k = nd.start; k < nd.end; ++k) {
                const int j = ids[k];
                if (j != i) exact_pair(i, j, leaf_force, ax, ay);
            }
            return;
        }
        const double px = tx[i];
        const double py = ty[i];
        const double dx = px - nd.cx;
        const double dy = py - nd.cy;
        const double dist2 = dx * dx + dy * dy;
        const bool contains = (px >= nd.x0 && px <= nd.x1 &&
                               py >= nd.y0 && py <= nd.y1);
        if (!contains && dist2 > 0.0) {
            const double dist = std::sqrt(dist2);
            const double size = std::max(nd.x1 - nd.x0, nd.y1 - nd.y0);
            if (size < theta * dist) {
                const double inv = 1.0 / (dist * (dist2 + 1e-6));
                const double wi = tw[i];
                const double coeff = wi * nd.count + nd.sw;
                const double nx = coeff * px - (wi * nd.sx + nd.swx);
                const double ny = coeff * py - (wi * nd.sy + nd.swy);
                ax += leaf_force * nx * inv;
                ay += leaf_force * ny * inv;
                return;
            }
        }
        for (int q = 0; q < 4; ++q) {
            if (nd.child[q] >= 0) query(i, nd.child[q], leaf_force, theta, ax, ay);
        }
    }
};

// [[Rcpp::export]]
NumericMatrix tree_and_leaf_relax_cpp(NumericMatrix positions,
                                      const NumericVector& depth_norm,
                                      const IntegerVector& tip_rows,
                                      const IntegerVector& internal_rows,
                                      int root_row,
                                      const IntegerVector& edge_parent_rows,
                                      const IntegerVector& edge_child_rows,
                                      const NumericVector& target_edge_length,
                                      const NumericVector& outward_dir,
                                      const NumericVector& mobility,
                                      const IntegerVector& node_ids,
                                      double leaf_force,
                                      double edge_force,
                                      double anchor_force,
                                      double internal_anchor,
                                      double outward_force,
                                      double step,
                                      double cooling,
                                      double tol,
                                      int max_iter,
                                      double theta)
{
    const int n_nodes = positions.nrow();
    std::vector<double> px(n_nodes), py(n_nodes), ix(n_nodes), iy(n_nodes);
    for (int r = 0; r < n_nodes; ++r) {
        px[r] = positions(r, 0);
        py[r] = positions(r, 1);
        ix[r] = px[r];
        iy[r] = py[r];
    }

    const int n_tips = static_cast<int>(tip_rows.size());
    std::vector<int> tip_row0(n_tips);
    std::vector<double> tip_w(n_tips);
    std::vector<int> tip_nid(n_tips);
    for (int i = 0; i < n_tips; ++i) {
        const int r = tip_rows[i] - 1;
        tip_row0[i] = r;
        tip_w[i] = 0.5 + depth_norm[r];
        tip_nid[i] = node_ids[r];
    }
    const int n_edges = static_cast<int>(edge_child_rows.size());
    std::vector<int> ep0(n_edges), ec0(n_edges);
    for (int e = 0; e < n_edges; ++e) {
        ep0[e] = edge_parent_rows[e] - 1;
        ec0[e] = edge_child_rows[e] - 1;
    }
    std::vector<double> anchor_w(n_nodes, anchor_force);
    for (R_xlen_t i = 0; i < internal_rows.size(); ++i)
        anchor_w[internal_rows[i] - 1] = internal_anchor;
    anchor_w[root_row - 1] = 0.0;

    std::vector<double> fx(n_nodes), fy(n_nodes);
    double current_step = step;
    const double golden = 0.618033988749895;
    const int root0 = root_row - 1;

    for (int iter = 0; iter < max_iter; ++iter) {
        std::fill(fx.begin(), fx.end(), 0.0);
        std::fill(fy.begin(), fy.end(), 0.0);

        if (n_tips > 1) {
            std::vector<double> tx(n_tips), ty(n_tips);
            for (int i = 0; i < n_tips; ++i) {
                tx[i] = px[tip_row0[i]];
                ty[i] = py[tip_row0[i]];
            }
            if (theta <= 0.0) {
                for (int i = 0; i < n_tips - 1; ++i) {
                    const int ri = tip_row0[i];
                    for (int j = i + 1; j < n_tips; ++j) {
                        double dx = tx[j] - tx[i];
                        double dy = ty[j] - ty[i];
                        double dist2 = dx * dx + dy * dy;
                        if (dist2 < 1e-12) {
                            const double angle =
                                std::fmod(((double)tip_nid[i] + (double)tip_nid[j]) * golden,
                                          1.0) * 2.0 * kPi;
                            dx = std::cos(angle);
                            dy = std::sin(angle);
                            dist2 = dx * dx + dy * dy;
                        }
                        const double dist = std::sqrt(dist2);
                        const double magnitude =
                            leaf_force * (tip_w[i] + tip_w[j]) / (dist2 + 1e-6);
                        const double cx = dx / dist * magnitude;
                        const double cy = dy / dist * magnitude;
                        const int rj = tip_row0[j];
                        fx[ri] -= cx;
                        fy[ri] -= cy;
                        fx[rj] += cx;
                        fy[rj] += cy;
                    }
                }
            } else {
                double xmin = tx[0], xmax = tx[0], ymin = ty[0], ymax = ty[0];
                for (int i = 1; i < n_tips; ++i) {
                    if (tx[i] < xmin) xmin = tx[i];
                    if (tx[i] > xmax) xmax = tx[i];
                    if (ty[i] < ymin) ymin = ty[i];
                    if (ty[i] > ymax) ymax = ty[i];
                }
                const double pad_x = (xmax - xmin > 0) ? (xmax - xmin) * 1e-6 : 0.5;
                const double pad_y = (ymax - ymin > 0) ? (ymax - ymin) * 1e-6 : 0.5;
                std::vector<int> ids(n_tips);
                for (int i = 0; i < n_tips; ++i) ids[i] = i;
                QuadTree qt(tx, ty, tip_w, tip_nid, std::move(ids), 8);
                qt.build(0, n_tips, xmin - pad_x, ymin - pad_y,
                         xmax + pad_x, ymax + pad_y, 0);
                for (int i = 0; i < n_tips; ++i) {
                    double ax = 0.0, ay = 0.0;
                    qt.query(i, 0, leaf_force, theta, ax, ay);
                    const int ri = tip_row0[i];
                    fx[ri] += ax;
                    fy[ri] += ay;
                }
            }
        }

        // edge springs
        for (int e = 0; e < n_edges; ++e) {
            const int pr = ep0[e];
            const int cr = ec0[e];
            double dx = px[cr] - px[pr];
            double dy = py[cr] - py[pr];
            double dist2 = dx * dx + dy * dy;
            if (dist2 < 1e-12) {
                const double angle =
                    std::fmod(((double)node_ids[pr] + (double)node_ids[cr]) * golden,
                              1.0) * 2.0 * kPi;
                dx = std::cos(angle);
                dy = std::sin(angle);
                dist2 = dx * dx + dy * dy;
            }
            const double dist = std::sqrt(dist2);
            const double magnitude = edge_force * (dist - target_edge_length[e]);
            const double cx = dx / dist * magnitude;
            const double cy = dy / dist * magnitude;
            fx[pr] += cx;
            fy[pr] += cy;
            fx[cr] -= cx;
            fy[cr] -= cy;
        }

        // anchors
        for (int r = 0; r < n_nodes; ++r) {
            fx[r] += (ix[r] - px[r]) * anchor_w[r];
            fy[r] += (iy[r] - py[r]) * anchor_w[r];
        }

        // outward force on tips
        if (outward_force != 0.0) {
            for (int i = 0; i < n_tips; ++i) {
                const int r = tip_row0[i];
                const double scale = outward_force * (0.5 + depth_norm[r]);
                fx[r] += outward_dir[r * 2 + 0] * scale;
                fy[r] += outward_dir[r * 2 + 1] * scale;
            }
        }

        // displacement, clamped
        double max_disp = 0.0;
        for (int r = 0; r < n_nodes; ++r) {
            double dx = fx[r] * (current_step * mobility[r]);
            double dy = fy[r] * (current_step * mobility[r]);
            const double norm = std::sqrt(dx * dx + dy * dy);
            if (norm > current_step && norm > 0.0) {
                const double f = current_step / norm;
                dx *= f;
                dy *= f;
            }
            px[r] += dx;
            py[r] += dy;
            if (norm > max_disp) max_disp = norm;
        }
        px[root0] = ix[root0];
        py[root0] = iy[root0];

        if (max_disp < tol) break;
        current_step *= cooling;
    }

    NumericMatrix out(n_nodes, 2);
    for (int r = 0; r < n_nodes; ++r) {
        out(r, 0) = px[r];
        out(r, 1) = py[r];
    }
    return out;
}
