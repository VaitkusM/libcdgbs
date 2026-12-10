// The control-net structure of a template (which vertex is which column and
// row of which side) and the blending functions of its vertices. See
// templateLayers and templateBlendFunctions in libcdgbs/MedialTemplate.hpp.
//
// Bezier type: Vaitkus, Salvi, Varady, "Interior control structure for
// Generalized Bezier patches over curved domains" (2024), Eqs. (2), (3),
// (6) and (7). B-spline type: the same authors, "A general framework for
// adding interior control to ribbon-based multi-sided surfaces" (2025),
// Eqs. (10), (12) to (14) and Appendices C and D.

#include "libcdgbs/MedialTemplate.hpp"
#include "libcdgbs/SurfGBS.hpp" // periodicBSplineBasis

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <optional>
#include <string>
#include <vector>

namespace libcdgbs {

using Geometry::Point2D;

namespace {

const size_t kNone = std::numeric_limits<size_t>::max();

std::vector<char> periodicSides(const TemplateDomain &domain) {
    std::vector<char> periodic(domain.sides(), 0);
    for (const auto &lp : domain.loops)
        if (lp.periodic && lp.first < periodic.size())
            periodic[lp.first] = 1;
    return periodic;
}

double clamp01(double x) { return std::min(1.0, std::max(0.0, x)); }

/// A field of a side at a point of the domain, interpolated in the point's
/// triangle: clamped to [0, 1], or (a periodic s) unwrapped there and
/// returned mod 1.
bool sideValue(const TemplateDomain &domain, const DomainLocator &locator,
               const std::vector<double> &field, bool periodic, const Point2D &p,
               double &value) {
    size_t tri = 0;
    double bary[3];
    if (!locator.locate(p, tri, bary))
        return false;
    const double first = field[domain.tris[tri][0]];
    value = 0;
    for (int k = 0; k < 3; ++k) {
        double x = field[domain.tris[tri][k]];
        if (periodic)
            x = first + (x - first) - std::round(x - first);
        else
            x = clamp01(x);
        value += bary[k] * x;
    }
    if (periodic)
        value -= std::floor(value);
    return true;
}

/// All Bernstein polynomials of degree n at t.
void bernsteinAll(size_t n, double t, std::vector<double> &out) {
    out.assign(n + 1, 0.0);
    out[0] = 1.0;
    for (size_t j = 1; j <= n; ++j) {
        double saved = 0.0;
        for (size_t k = 0; k < j; ++k) {
            const double tmp = out[k];
            out[k] = saved + tmp * (1.0 - t);
            saved = tmp * t;
        }
        out[j] = saved;
    }
}

/// All B-spline basis functions of the given degree on a clamped knot
/// vector over [0, 1] at t (Cox - de Boor on the nonzero ones).
void bsplineAll(const std::vector<double> &knots, size_t degree, double t,
                std::vector<double> &out) {
    const size_t count = knots.size() - degree - 1;
    out.assign(count, 0.0);
    t = clamp01(t);
    // The span [knots[span], knots[span + 1]) containing t (the last one at t = 1).
    size_t span = degree;
    while (span + 1 < count && t >= knots[span + 1])
        ++span;
    while (span > degree && !(knots[span] < knots[span + 1]))
        --span; // t = 1 with a knot of higher multiplicity at the end
    std::vector<double> n(degree + 1, 0.0), left(degree + 1, 0.0), right(degree + 1, 0.0);
    n[0] = 1.0;
    for (size_t j = 1; j <= degree; ++j) {
        left[j] = t - knots[span + 1 - j];
        right[j] = knots[span + j] - t;
        double saved = 0.0;
        for (size_t r = 0; r < j; ++r) {
            const double denom = right[r + 1] + left[j - r];
            const double tmp = denom > 0.0 ? n[r] / denom : 0.0;
            n[r] = saved + right[r + 1] * tmp;
            saved = left[j - r] * tmp;
        }
        n[j] = saved;
    }
    for (size_t j = 0; j <= degree; ++j)
        out[span - degree + j] = n[j];
}

/// The coefficient c1 of the quadratic reparameterization
///     h^ = c1 * 2 h (1 - h) + h^2
/// that takes hv, the h of a vertex of row k, to k / depth (Vaitkus et al.
/// 2025, Appendix D); 1/2 is the identity. Clamped to [0, 1], where h^ is
/// monotone.
double reparameterization(double hv, size_t k, size_t depth) {
    const double denom = 2.0 * hv * (1.0 - hv);
    if (denom <= 1e-10)
        return 0.5;
    return clamp01((double(k) / double(depth) - hv * hv) / denom);
}

} // namespace

std::vector<double> templateSideBasis(const TemplateBlendFunctions &blends, size_t side,
                                      double s) {
    std::vector<double> basis;
    if (side >= blends.exterior.size() || blends.exterior[side].empty())
        return basis;
    const size_t cols = blends.exterior[side][0].size();
    if (side < blends.periodic.size() && blends.periodic[side])
        return SurfGBS::periodicBSplineBasis(3, blends.knots[side], s - blends.knots[side][0]);
    if (blends.type == MedialTemplateOptions::Type::BSpline)
        bsplineAll(blends.knots[side], 3, s, basis);
    else
        bernsteinAll(cols - 1, clamp01(s), basis);
    return basis;
}

std::optional<TemplateLayers> templateLayers(const MedialTemplate &tpl,
                                             const TemplateDomain &domain,
                                             std::string *error) {
    const auto fail = [&](const std::string &why) -> std::optional<TemplateLayers> {
        if (error)
            *error = why;
        return std::nullopt;
    };
    const size_t n = tpl.sides, nv = tpl.vertices.size();
    if (n == 0 || n != domain.sides() || tpl.depth < 2)
        return fail("the template does not belong to the domain");
    const std::vector<char> periodic = periodicSides(domain);
    const DomainLocator locator(domain.points, domain.tris);
    const auto dist = templateSideDistances(tpl);
    const size_t layers = size_t(tpl.depth) / 2 + 1;

    std::vector<std::vector<size_t>> around(nv);
    for (const auto &e : tpl.edges) {
        around[e.a].push_back(e.b);
        around[e.b].push_back(e.a);
    }

    TemplateLayers out;
    out.rows.assign(n, {});
    out.entries.assign(nv, {});
    out.layer.assign(nv, -1);
    for (size_t i = 0; i < n; ++i) {
        const std::string side = "side " + std::to_string(i);
        // Row 0: the path (periodic side: cycle) of the side's boundary edges.
        std::vector<std::vector<size_t>> along(nv);
        size_t any = kNone, edges = 0;
        for (const auto &e : tpl.edges)
            if (e.kind == MedialTemplate::Edge::Kind::Boundary && e.boundary_side == int(i)) {
                along[e.a].push_back(e.b);
                along[e.b].push_back(e.a);
                any = e.a;
                ++edges;
            }
        if (any == kNone)
            return fail(side + " has no boundary edges in the template");
        size_t start = any;
        if (!periodic[i]) {
            start = kNone;
            for (size_t v = 0; v < nv; ++v)
                if (along[v].size() == 1 && start == kNone)
                    start = v;
            if (start == kNone)
                return fail("the boundary edges of " + side + " do not form a path");
        }
        std::vector<size_t> row{start};
        for (size_t prev = kNone, cur = start; row.size() <= edges;) {
            size_t next = kNone;
            for (size_t w : along[cur])
                if (w != prev)
                    next = w;
            if (along[cur].size() > 2 || next == kNone || next == start)
                break;
            row.push_back(next);
            prev = cur;
            cur = next;
        }
        if (row.size() != (periodic[i] ? edges : edges + 1) || row.size() < 3)
            return fail("the boundary edges of " + side + " do not form a path");

        // Columns in the order of increasing s.
        std::vector<double> s(row.size(), 0.0);
        for (size_t j = 0; j < row.size(); ++j)
            if (!sideValue(domain, locator, domain.s[i], periodic[i] != 0,
                           tpl.vertices[row[j]].uv, s[j]))
                return fail("a template vertex lies outside the domain mesh");
        if (!periodic[i]) {
            // s is 0 at the side's first corner and 1 at its last.
            if (s.front() > s.back())
                std::reverse(row.begin(), row.end());
        } else {
            // Around the loop, increasing s (mod 1) falls back once, at the
            // seam; decreasing s falls at every step but one.
            size_t falls = 0;
            for (size_t j = 0; j < row.size(); ++j)
                falls += s[(j + 1) % row.size()] < s[j] ? 1 : 0;
            if (2 * falls > row.size()) {
                std::reverse(row.begin(), row.end());
                std::reverse(s.begin(), s.end());
            }
            const size_t first = size_t(std::min_element(s.begin(), s.end()) - s.begin());
            std::rotate(row.begin(), row.begin() + long(first), row.end());
        }
        for (size_t v : row)
            if (dist[i][v] != 0)
                return fail("a boundary vertex of " + side + " is not at distance 0 from it");
        out.rows[i].push_back(row);

        // Row k: the vertices one edge further from the side, column by column.
        for (size_t k = 1; k < layers; ++k) {
            std::vector<size_t> deeper;
            for (size_t below : out.rows[i][k - 1]) {
                size_t pick = kNone;
                size_t found = 0;
                for (size_t w : around[below])
                    if (dist[i][w] == int(k)) {
                        pick = w;
                        ++found;
                    }
                if (found != 1 ||
                    std::find(deeper.begin(), deeper.end(), pick) != deeper.end())
                    return fail("the template is not a grid of rows and columns along " +
                                side + " (row " + std::to_string(k) + ")");
                deeper.push_back(pick);
            }
            out.rows[i].push_back(std::move(deeper));
        }
        for (size_t k = 0; k < layers; ++k)
            for (size_t j = 0; j < out.rows[i][k].size(); ++j) {
                const size_t v = out.rows[i][k][j];
                out.entries[v].push_back({i, int(k), int(j)});
                if (out.layer[v] < 0 || int(k) < out.layer[v])
                    out.layer[v] = int(k);
            }
    }
    for (size_t v = 0; v < nv; ++v)
        if (out.layer[v] < 0)
            return fail("a template vertex belongs to no side");
    return out;
}

std::optional<TemplateBlendFunctions>
templateBlendFunctions(const MedialTemplate &tpl, const TemplateLayers &layers,
                       const TemplateDomain &domain, const TemplateBlendOptions &options,
                       std::string *error) {
    const auto fail = [&](const std::string &why) -> std::optional<TemplateBlendFunctions> {
        if (error)
            *error = why;
        return std::nullopt;
    };
    const size_t n = tpl.sides, nv = tpl.vertices.size(), np = domain.points.size();
    const size_t depth = size_t(tpl.depth);
    if (n != domain.sides() || layers.rows.size() != n || layers.entries.size() != nv)
        return fail("the layers do not belong to the template");
    // Rows 0 and 1 of every side are exterior; with fewer than three rows
    // there is nothing to distribute the weight deficiency to.
    if (depth < 4)
        return fail("blending functions need a template of depth 4 or more");
    const bool bspline = options.type == MedialTemplateOptions::Type::BSpline;
    const std::vector<char> periodic = periodicSides(domain);
    const DomainLocator locator(domain.points, domain.tris);

    // Neighbours of every side around its loop.
    std::vector<size_t> prev(n), next(n);
    if (domain.loops.empty())
        for (size_t i = 0; i < n; ++i) {
            next[i] = (i + 1) % n;
            prev[i] = (i + n - 1) % n;
        }
    else {
        size_t listed = 0;
        for (const auto &lp : domain.loops) {
            if (lp.first != listed || lp.count == 0 || lp.first + lp.count > n)
                return fail("the loops of the domain do not match its sides");
            for (size_t k = 0; k < lp.count; ++k) {
                next[lp.first + k] = lp.first + (k + 1) % lp.count;
                prev[lp.first + k] = lp.first + (k + lp.count - 1) % lp.count;
            }
            listed += lp.count;
        }
        if (listed != n)
            return fail("the loops of the domain do not match its sides");
    }
    if (layers.layer.size() != nv)
        return fail("the layers do not belong to the template");
    for (size_t i = 0; i < n; ++i)
        if (domain.s[i].size() != np || domain.h[i].size() != np)
            return fail("the domain is missing parameters");
    for (const auto &rows : layers.rows)
        for (const auto &row : rows)
            for (size_t v : row)
                if (v >= nv)
                    return fail("the layers do not belong to the template");

    TemplateBlendFunctions out;
    out.type = options.type;
    out.depth = tpl.depth;
    out.periodic = periodic;
    out.knots.assign(n, {});
    out.exterior.assign(n, {});
    out.interior.assign(nv, {});
    out.exterior_sum.assign(np, 0.0);
    out.interior_sum.assign(np, 0.0);

    // The rule of the weights mu: alpha_share (filled per side below) for
    // the weights refined from the cubic base, empty for the corner rule.
    const bool base_refined =
        options.mu == TemplateBlendOptions::Mu::BaseRefined ||
        (options.mu == TemplateBlendOptions::Mu::Default && bspline);
    out.mu = base_refined ? TemplateBlendOptions::Mu::BaseRefined
                          : TemplateBlendOptions::Mu::Corner;
    out.interior_mu = options.interior_mu;

    // Per side: the basis along s, the split of the corner weights between
    // the columns, and the h of every vertex (for the reparameterization).
    std::vector<std::vector<double>> alpha_share(n);
    std::vector<std::vector<std::vector<double>>> vertex_h(n);
    for (size_t i = 0; i < n; ++i) {
        const auto &rows = layers.rows[i];
        if (rows.size() != depth / 2 + 1)
            return fail("the layers do not belong to the template");
        const size_t cols = rows[0].size();
        for (const auto &row : rows)
            if (row.size() != cols)
                return fail("the rows of side " + std::to_string(i) + " differ in length");
        std::vector<double> s(cols, 0.0);
        for (size_t j = 0; j < cols; ++j)
            if (!sideValue(domain, locator, domain.s[i], periodic[i] != 0,
                           tpl.vertices[rows[0][j]].uv, s[j]))
                return fail("a template vertex lies outside the domain mesh");
        vertex_h[i].assign(rows.size(), std::vector<double>(cols, 0.0));
        for (size_t k = 0; k < rows.size(); ++k)
            for (size_t j = 0; j < cols; ++j)
                if (!sideValue(domain, locator, domain.h[i], false, tpl.vertices[rows[k][j]].uv,
                               vertex_h[i][k][j]))
                    return fail("a template vertex lies outside the domain mesh");

        if (periodic[i]) {
            if (!bspline)
                return fail("a periodic side needs the B-spline template type");
            // One knot per column, at its s; the last knot closes the period.
            for (size_t j = 0; j < cols; ++j) {
                if (j > 0 && s[j] <= s[j - 1])
                    return fail("the columns of periodic side " + std::to_string(i) +
                                " are not at increasing s");
                out.knots[i].push_back(s[j]);
            }
            out.knots[i].push_back(s[0] + 1.0);
        } else if (bspline) {
            // Cubic, clamped; the interior knots are the s of the columns
            // except the first and last two.
            if (cols < 5)
                return fail("side " + std::to_string(i) + " has fewer than five columns");
            out.knots[i].assign(4, 0.0);
            for (size_t j = 2; j + 2 < cols; ++j) {
                // Strictly inside (0, 1): a knot at an end would take the
                // interpolation of the end point away from the end column.
                if (!(s[j] > 0.0 && s[j] < 1.0 && s[j] >= out.knots[i].back()))
                    return fail("the columns of side " + std::to_string(i) +
                                " are not at increasing s inside the side");
                out.knots[i].push_back(s[j]);
            }
            out.knots[i].insert(out.knots[i].end(), 4, 1.0);
            // The share of alpha in the weight of column j: the B-spline
            // coefficients of the cubic B_0 + B_1 = 1 - 3 t^2 + 2 t^3, by its
            // blossom at the three interior knots of the basis function
            // (the control points [1, 1, 0, 0] after knot insertion).
            const auto &u = out.knots[i];
            for (size_t j = 0; base_refined && j < cols; ++j) {
                const double a = u[j + 1], b = u[j + 2], c = u[j + 3];
                alpha_share[i].push_back(1.0 - (a * b + a * c + b * c) + 2.0 * a * b * c);
            }
        }
        if (!periodic[i] && !bspline && base_refined && cols >= 4) {
            // Bezier type: the same cubic, [1, 1, 0, 0], degree-elevated to
            // the degree of the side: sum_i C(3, i) C(d - 3, j - i) c_i
            // / C(d, j).
            const size_t d = cols - 1;
            const auto binomial = [](size_t n, size_t k) {
                double value = 1.0;
                for (size_t q = 0; q < k; ++q)
                    value *= double(n - q) / double(q + 1);
                return value;
            };
            for (size_t j = 0; j < cols; ++j) {
                double share = 0.0;
                for (size_t q = 0; q <= 1 && q <= j; ++q) // c_0 = c_1 = 1
                    if (j - q <= d - 3)
                        share += binomial(3, q) * binomial(d - 3, j - q);
                alpha_share[i].push_back(share / binomial(d, j));
            }
        }
        out.exterior[i].assign(2, std::vector<std::vector<double>>(
                                      cols, std::vector<double>(np, 0.0)));
    }

    // Interior vertices and their share of each per-side function.
    for (size_t v = 0; v < nv; ++v)
        if (layers.layer[v] >= 2)
            out.interior[v].assign(np, 0.0);
    std::vector<size_t> minimal(nv, 0);
    for (size_t v = 0; v < nv; ++v)
        for (const auto &e : layers.entries[v])
            minimal[v] += e.row == layers.layer[v] ? 1 : 0;

    const double eps = 1e-10;
    std::vector<double> basis, across;
    for (size_t p = 0; p < np; ++p) {
        for (size_t i = 0; i < n; ++i) {
            const auto &rows = layers.rows[i];
            const size_t cols = rows[0].size();
            const double h = clamp01(domain.h[i][p]);
            if (periodic[i]) {
                const double s = domain.s[i][p] - out.knots[i][0];
                basis = SurfGBS::periodicBSplineBasis(3, out.knots[i], s);
            } else if (bspline) {
                bsplineAll(out.knots[i], 3, domain.s[i][p], basis);
            } else {
                bernsteinAll(cols - 1, clamp01(domain.s[i][p]), basis);
            }
            // Corner weights (Gregory-type): they remove the side's
            // contribution on the two adjacent sides.
            double alpha = 1.0, beta = 1.0;
            if (!periodic[i]) {
                const double hm = clamp01(domain.h[prev[i]][p]);
                const double hp = clamp01(domain.h[next[i]][p]);
                alpha = (hm < eps && h < eps) ? 0.5 : hm * hm / (hm * hm + h * h);
                beta = (hp < eps && h < eps) ? 0.5 : hp * hp / (hp * hp + h * h);
            }
            for (size_t k = 0; k < rows.size(); ++k) {
                if (!(bspline && options.reparameterize_h && k >= 2))
                    bernsteinAll(depth, h, across);
                for (size_t j = 0; j < cols; ++j) {
                    const size_t v = rows[k][j];
                    const bool exterior = k <= 1;
                    const bool wanted =
                        exterior || (layers.layer[v] == int(k) && !out.interior[v].empty());
                    if (!wanted || basis[j] == 0.0)
                        continue;
                    double mu = 1.0;
                    if (!periodic[i] && (exterior || options.interior_mu)) {
                        if (j < alpha_share[i].size())
                            mu = alpha_share[i][j] * alpha + (1.0 - alpha_share[i][j]) * beta;
                        else if (j < 2)
                            mu = alpha;
                        else if (j + 2 >= cols)
                            mu = beta;
                    }
                    if (bspline && options.reparameterize_h && k >= 2) {
                        // Quadratic reparameterization of h that takes the h
                        // of the vertex to k / depth, where the Bernstein
                        // polynomial of row k has its maximum. Interior rows
                        // only: rows 0 and 1 keep h, so that the boundary
                        // curve and the cross derivative are those of the
                        // control points in the usual way (applied to row 1
                        // it flattens the function at the boundary, which
                        // moves the fitted control points far off).
                        const double c1 = reparameterization(vertex_h[i][k][j], k, depth);
                        bernsteinAll(depth, c1 * 2.0 * h * (1.0 - h) + h * h, across);
                    }
                    const double sigma = mu * basis[j] * across[k];
                    if (exterior) {
                        out.exterior[i][k][j][p] = sigma;
                        out.exterior_sum[p] += sigma;
                    } else {
                        const double share = sigma / double(minimal[v]);
                        out.interior[v][p] += share;
                        out.interior_sum[p] += share;
                    }
                }
            }
        }
    }
    return out;
}

} // namespace libcdgbs
