// The control points of a template patch and its evaluation. See
// fitTemplateExterior, placeTemplateInterior, fitTemplateInteriorToGuide
// and evaluateTemplatePatch in libcdgbs/MedialTemplate.hpp; after Sections
// 6.1 to 6.3 of Vaitkus, Salvi, Varady, "A general framework for adding
// interior control to ribbon-based multi-sided surfaces" (2025).

#include "libcdgbs/MedialTemplate.hpp"

#include <Eigen/Dense>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <map>
#include <string>
#include <vector>

namespace libcdgbs {

using Geometry::Point2D;
using Geometry::Point3D;
using Geometry::PointVector;
using Geometry::Vector3D;

namespace {

bool consistent(const TemplateLayers &layers, const TemplateBlendFunctions &blends) {
    const size_t np = blends.exterior_sum.size(), nv = layers.entries.size();
    if (layers.rows.size() != blends.exterior.size() || nv != blends.interior.size() ||
        layers.layer.size() != nv || blends.periodic.size() != layers.rows.size() ||
        blends.knots.size() != layers.rows.size() || blends.interior_sum.size() != np)
        return false;
    for (size_t i = 0; i < layers.rows.size(); ++i) {
        if (layers.rows[i].size() < 2 || blends.exterior[i].size() != 2)
            return false;
        const size_t cols = layers.rows[i][0].size();
        for (size_t k = 0; k < 2; ++k) {
            if (layers.rows[i][k].size() != cols || blends.exterior[i][k].size() != cols)
                return false;
            for (size_t j = 0; j < cols; ++j)
                if (blends.exterior[i][k][j].size() != np || layers.rows[i][k][j] >= nv)
                    return false;
        }
    }
    for (size_t v = 0; v < nv; ++v) {
        if (!blends.interior[v].empty() && blends.interior[v].size() != np)
            return false;
        for (const auto &e : layers.entries[v])
            if (e.side >= layers.rows.size() || e.row < 0 || e.col < 0 ||
                size_t(e.row) >= layers.rows[e.side].size() ||
                size_t(e.col) >= layers.rows[e.side][size_t(e.row)].size())
                return false;
    }
    return true;
}

bool sized(const TemplateLayers &layers, const TemplateControlPoints &cps) {
    if (cps.exterior.size() != layers.rows.size() || cps.interior.size() != layers.entries.size())
        return false;
    for (size_t i = 0; i < layers.rows.size(); ++i)
        if (cps.exterior[i].size() != 2 || cps.exterior[i][0].size() != layers.rows[i][0].size() ||
            cps.exterior[i][1].size() != layers.rows[i][0].size())
            return false;
    return true;
}

/// Least-squares solution of A X = B (one column of B per coordinate).
bool leastSquares(const Eigen::MatrixXd &a, const Eigen::MatrixXd &b, Eigen::MatrixXd &x) {
    const Eigen::ColPivHouseholderQR<Eigen::MatrixXd> qr(a);
    if (qr.rank() < a.cols())
        return false;
    x = qr.solve(b);
    return x.allFinite();
}

/// Mean value coordinates of a point in a closed polygon; false if the
/// point is on a vertex or the coordinates are not defined.
bool meanValueCoordinates(const Point2D &x, const std::vector<Point2D> &polygon,
                          std::vector<double> &weights) {
    const size_t m = polygon.size();
    std::vector<double> tangent(m, 0.0), radius(m, 0.0);
    for (size_t j = 0; j < m; ++j) {
        const double ux = polygon[j][0] - x[0], uy = polygon[j][1] - x[1];
        const double wx = polygon[(j + 1) % m][0] - x[0], wy = polygon[(j + 1) % m][1] - x[1];
        radius[j] = std::hypot(ux, uy);
        const double next = std::hypot(wx, wy);
        const double denom = radius[j] * next + ux * wx + uy * wy;
        if (radius[j] < 1e-12 || std::abs(denom) < 1e-12)
            return false; // on a vertex, or an angle of half a turn
        tangent[j] = (ux * wy - uy * wx) / denom; // tan of half the angle
    }
    weights.assign(m, 0.0);
    double sum = 0;
    for (size_t j = 0; j < m; ++j) {
        weights[j] = (tangent[(j + m - 1) % m] + tangent[j]) / radius[j];
        sum += weights[j];
    }
    if (std::abs(sum) < 1e-12)
        return false;
    for (double &w : weights)
        w /= sum;
    return true;
}

/// The cycle of vertices around v: those of its faces, in order. Empty if
/// the faces around v do not close up (a boundary vertex).
std::vector<size_t> ring(const MedialTemplate &tpl, const std::vector<size_t> &faces, size_t v) {
    std::map<size_t, std::vector<size_t>> paths; // keyed by their first vertex
    for (size_t f : faces) {
        const auto &loop = tpl.faces[f].verts;
        const size_t m = loop.size();
        size_t at = m;
        for (size_t q = 0; q < m; ++q)
            if (loop[q] == v)
                at = q;
        if (at == m)
            return {};
        std::vector<size_t> path;
        for (size_t q = 1; q < m; ++q)
            path.push_back(loop[(at + q) % m]);
        const size_t first = path.front();
        if (!paths.emplace(first, std::move(path)).second)
            return {};
    }
    if (paths.empty())
        return {};
    std::vector<size_t> cycle;
    const size_t start = paths.begin()->first;
    size_t cur = start;
    for (size_t step = 0; step < faces.size(); ++step) {
        const auto it = paths.find(cur);
        if (it == paths.end())
            return {};
        for (size_t q = 0; q + 1 < it->second.size(); ++q)
            cycle.push_back(it->second[q]);
        cur = it->second.back();
        paths.erase(it);
    }
    if (cur != start || !paths.empty() || cycle.size() < 3)
        return {};
    return cycle;
}

} // namespace

namespace {

/// The exterior control points of every side in the basis described by
/// `blends` (its type, depth, knots and periodic flags, and the number of
/// columns of each side; the sampled functions are not used).
bool fitExterior(const TemplateBlendFunctions &blends, const TemplateBoundary &boundary,
                 std::vector<std::vector<PointVector>> &exterior, TemplateExteriorFit *report,
                 std::string *error) {
    const auto fail = [&](const std::string &why) {
        if (error)
            *error = why;
        return false;
    };
    if (!boundary.point || !boundary.cross)
        return fail("the boundary data is missing");
    const size_t n = blends.exterior.size();
    const double depth = double(blends.depth);
    exterior.assign(n, {});
    if (report) {
        report->position_error.assign(n, 0.0);
        report->cross_error.assign(n, 0.0);
        report->cross_size.assign(n, 0.0);
    }
    for (size_t i = 0; i < n; ++i) {
        const size_t cols = blends.exterior[i][0].size();
        const bool periodic = blends.periodic[i] != 0;
        const size_t samples = std::max<size_t>(8 * cols, 64);
        Eigen::MatrixXd basis = Eigen::MatrixXd::Zero(long(samples), long(cols));
        Eigen::MatrixXd points(long(samples), 3), cross(long(samples), 3);
        for (size_t q = 0; q < samples; ++q) {
            // Closed side: the period without its end; else both ends.
            const double s = periodic ? double(q) / double(samples)
                                      : double(q) / double(samples - 1);
            const std::vector<double> row = templateSideBasis(blends, i, s);
            if (row.size() != cols)
                return fail("the basis of side " + std::to_string(i) + " has the wrong size");
            for (size_t j = 0; j < cols; ++j)
                basis(long(q), long(j)) = row[j];
            const Point3D p = boundary.point(i, s);
            const Vector3D t = boundary.cross(i, s);
            for (int c = 0; c < 3; ++c) {
                points(long(q), c) = p[c];
                cross(long(q), c) = t[c];
            }
        }

        // Row 0: the boundary curve. On a side with corners the end points
        // are taken exactly (the basis interpolates them), so that adjacent
        // sides meet.
        Eigen::MatrixXd row0(long(cols), 3);
        if (periodic) {
            if (!leastSquares(basis, points, row0))
                return fail("the boundary fit of side " + std::to_string(i) + " is singular");
        } else {
            row0.row(0) = points.row(0);
            row0.row(long(cols) - 1) = points.row(long(samples) - 1);
            const long inner = long(cols) - 2;
            const Eigen::MatrixXd rhs = points - basis.col(0) * row0.row(0) -
                                        basis.col(long(cols) - 1) * row0.row(long(cols) - 1);
            Eigen::MatrixXd x;
            if (!leastSquares(basis.middleCols(1, inner), rhs, x))
                return fail("the boundary fit of side " + std::to_string(i) + " is singular");
            row0.middleRows(1, inner) = x;
        }
        // Row 1: the cross derivative of the patch on the side is
        //   depth * sum_j N_j (E_j1 - E_j0),
        // so E_j1 is fitted to E_0(s) + T(s) / depth.
        Eigen::MatrixXd row1;
        if (!leastSquares(basis, basis * row0 + cross / depth, row1))
            return fail("the cross-derivative fit of side " + std::to_string(i) + " is singular");

        exterior[i].assign(2, PointVector(cols, Point3D(0, 0, 0)));
        for (size_t j = 0; j < cols; ++j)
            for (int c = 0; c < 3; ++c) {
                exterior[i][0][j][c] = row0(long(j), c);
                exterior[i][1][j][c] = row1(long(j), c);
            }
        if (report) {
            const Eigen::MatrixXd on_curve = basis * row0 - points;
            const Eigen::MatrixXd across = (basis * row1 - basis * row0) * depth - cross;
            for (long q = 0; q < long(samples); ++q) {
                report->position_error[i] =
                    std::max(report->position_error[i], on_curve.row(q).norm());
                report->cross_error[i] = std::max(report->cross_error[i], across.row(q).norm());
                report->cross_size[i] = std::max(report->cross_size[i], cross.row(q).norm());
            }
        }
    }
    return true;
}

} // namespace

bool fitTemplateExterior(const TemplateLayers &layers, const TemplateBlendFunctions &blends,
                         const TemplateBoundary &boundary, TemplateControlPoints &cps,
                         TemplateExteriorFit *report, std::string *error) {
    if (!consistent(layers, blends)) {
        if (error)
            *error = "the blending functions do not belong to the layers";
        return false;
    }
    cps.interior.assign(layers.entries.size(), Point3D(0, 0, 0));
    return fitExterior(blends, boundary, cps.exterior, report, error);
}

bool placeTemplateInterior(const MedialTemplate &tpl, const TemplateLayers &layers,
                           const TemplateBlendFunctions &blends, const TemplateDomain &domain,
                           const TemplateInteriorOptions &options, TemplateControlPoints &cps,
                           std::string *error) {
    const auto fail = [&](const std::string &why) {
        if (error)
            *error = why;
        return false;
    };
    const size_t nv = tpl.vertices.size();
    if (!consistent(layers, blends) || layers.entries.size() != nv || !sized(layers, cps))
        return fail("the control points do not belong to the template");
    if (options.order < 1 || options.order > 3)
        return fail("the order of the smoothing is 1, 2 or 3");

    // Where the vertices are for the weights: an interior vertex at the
    // maximum of its blending function (the mean of the domain vertices
    // where the function is within 5% of its maximum), the others at their
    // place in the template.
    std::vector<Point2D> at(nv);
    for (size_t v = 0; v < nv; ++v) {
        at[v] = tpl.vertices[v].uv;
        const auto &f = blends.interior[v];
        if (!options.at_maxima || f.empty() || f.size() != domain.points.size())
            continue;
        const double top = *std::max_element(f.begin(), f.end());
        if (!(top > 0.0))
            continue;
        Point2D sum(0, 0);
        double weight = 0;
        for (size_t p = 0; p < f.size(); ++p)
            if (f[p] >= 0.95 * top) {
                sum += domain.points[p] * f[p];
                weight += f[p];
            }
        at[v] = sum / weight;
    }

    // The fixed positions: the mean of a vertex's exterior control points.
    std::vector<char> interior(nv, 0);
    Eigen::MatrixXd position = Eigen::MatrixXd::Zero(long(nv), 3);
    for (size_t v = 0; v < nv; ++v) {
        interior[v] = layers.layer[v] >= 2 ? 1 : 0;
        if (interior[v])
            continue;
        size_t count = 0;
        for (const auto &e : layers.entries[v])
            if (e.row <= 1) {
                const Point3D &p = cps.exterior[e.side][size_t(e.row)][size_t(e.col)];
                for (int c = 0; c < 3; ++c)
                    position(long(v), c) += p[c];
                ++count;
            }
        position.row(long(v)) /= double(std::max<size_t>(count, 1));
    }
    // Given interior control points are fixed data as well.
    std::vector<char> given(nv, 0);
    for (const auto &entry : options.fixed) {
        const size_t v = entry.first;
        if (v >= nv || layers.layer[v] < 2)
            continue;
        interior[v] = 0;
        given[v] = 1;
        for (int c = 0; c < 3; ++c)
            position(long(v), c) = entry.second[c];
    }
    const auto writeGiven = [&]() {
        for (size_t v = 0; v < nv; ++v)
            if (given[v])
                cps.interior[v] = Point3D(position(long(v), 0), position(long(v), 1),
                                          position(long(v), 2));
    };

    // The Laplacian: row v is x_v - sum_u w_u x_u, with the mean value
    // coordinates of the vertex in the polygon of the vertices of its
    // faces. Vertices whose faces do not close up around them (those on the
    // boundary) have no row.
    std::vector<std::vector<size_t>> faces(nv), neighbours(nv);
    for (size_t f = 0; f < tpl.faces.size(); ++f)
        for (size_t v : tpl.faces[f].verts)
            faces[v].push_back(f);
    for (const auto &e : tpl.edges) {
        neighbours[e.a].push_back(e.b);
        neighbours[e.b].push_back(e.a);
    }
    Eigen::MatrixXd laplacian = Eigen::MatrixXd::Zero(long(nv), long(nv));
    for (size_t v = 0; v < nv; ++v) {
        if (layers.layer[v] == 0)
            continue;
        std::vector<size_t> around = ring(tpl, faces[v], v);
        std::vector<double> weights;
        std::vector<Point2D> polygon;
        for (size_t u : around)
            polygon.push_back(at[u]);
        if (around.empty() || !meanValueCoordinates(at[v], polygon, weights)) {
            // No polygon, or the vertex lies on it: the edge neighbours,
            // equally weighted.
            around = neighbours[v];
            if (around.empty())
                return fail("a template vertex has no neighbours");
            weights.assign(around.size(), 1.0 / double(around.size()));
        }
        laplacian(long(v), long(v)) = 1.0;
        for (size_t k = 0; k < around.size(); ++k)
            laplacian(long(v), long(around[k])) -= weights[k];
    }
    Eigen::MatrixXd power = laplacian;
    for (int k = 1; k < options.order; ++k)
        power = power * laplacian;

    // power * x = 0 in the rows of the interior vertices, the others fixed.
    std::vector<long> unknown(nv, -1);
    long count = 0;
    for (size_t v = 0; v < nv; ++v)
        if (interior[v])
            unknown[v] = count++;
    if (count == 0) {
        writeGiven();
        return true;
    }
    Eigen::MatrixXd a = Eigen::MatrixXd::Zero(count, count);
    Eigen::MatrixXd b = Eigen::MatrixXd::Zero(count, 3);
    for (size_t v = 0; v < nv; ++v) {
        if (!interior[v])
            continue;
        for (size_t u = 0; u < nv; ++u) {
            const double w = power(long(v), long(u));
            if (w == 0.0)
                continue;
            if (interior[u])
                a(unknown[v], unknown[u]) = w;
            else
                b.row(unknown[v]) -= w * position.row(long(u));
        }
    }
    const Eigen::FullPivLU<Eigen::MatrixXd> lu(a);
    if (!lu.isInvertible())
        return fail("the smoothing of the interior control points is singular");
    const Eigen::MatrixXd x = lu.solve(b);
    if (!x.allFinite())
        return fail("the smoothing of the interior control points failed");
    for (size_t v = 0; v < nv; ++v)
        if (interior[v])
            cps.interior[v] = Point3D(x(unknown[v], 0), x(unknown[v], 1), x(unknown[v], 2));
    writeGiven();
    return true;
}

TemplateExteriorPart templateExteriorPart(const TemplateLayers &layers,
                                          const TemplateBlendFunctions &blends,
                                          const TemplateControlPoints &cps) {
    TemplateExteriorPart out;
    if (!consistent(layers, blends) || !sized(layers, cps))
        return out;
    const size_t np = blends.exterior_sum.size();
    out.points.assign(np, Point3D(0, 0, 0));
    out.sum = blends.exterior_sum;
    for (size_t i = 0; i < layers.rows.size(); ++i)
        for (size_t k = 0; k < 2; ++k)
            for (size_t j = 0; j < layers.rows[i][k].size(); ++j) {
                const auto &f = blends.exterior[i][k][j];
                const Point3D &c = cps.exterior[i][k][j];
                for (size_t p = 0; p < np; ++p)
                    if (f[p] != 0.0)
                        out.points[p] += c * f[p];
            }
    return out;
}

PointVector evaluateHybridPatch(const TemplateBlendFunctions &blends, const PointVector &interior,
                                const TemplateExteriorPart &exterior) {
    const size_t np = blends.interior_sum.size();
    if (exterior.points.size() != np || exterior.sum.size() != np ||
        interior.size() != blends.interior.size())
        return {};
    PointVector out = exterior.points;
    // The interior functions share out the weight deficiency.
    std::vector<double> share(np, 0.0);
    for (size_t p = 0; p < np; ++p)
        if (blends.interior_sum[p] > 1e-14)
            share[p] = (1.0 - exterior.sum[p]) / blends.interior_sum[p];
    for (size_t v = 0; v < blends.interior.size(); ++v) {
        const auto &f = blends.interior[v];
        if (f.size() != np)
            continue;
        for (size_t p = 0; p < np; ++p)
            if (f[p] != 0.0)
                out[p] += interior[v] * (f[p] * share[p]);
    }
    return out;
}

PointVector evaluateTemplatePatch(const TemplateLayers &layers,
                                  const TemplateBlendFunctions &blends,
                                  const TemplateControlPoints &cps) {
    if (!consistent(layers, blends) || !sized(layers, cps))
        return {};
    return evaluateHybridPatch(blends, cps.interior, templateExteriorPart(layers, blends, cps));
}

bool fitHybridInteriorToGuide(const TemplateBlendFunctions &blends,
                              const TemplateExteriorPart &exterior, const PointVector &guide,
                              double regularization, PointVector &interior_points,
                              std::string *error, const std::vector<char> *fixed) {
    const auto fail = [&](const std::string &why) {
        if (error)
            *error = why;
        return false;
    };
    const size_t np = blends.interior_sum.size();
    if (exterior.points.size() != np || exterior.sum.size() != np ||
        interior_points.size() != blends.interior.size())
        return fail("the control points do not belong to the template");
    if (guide.size() != np)
        return fail("the guide surface needs one point per vertex of the domain mesh");
    if (!(regularization >= 0.0))
        return fail("the regularization weight is negative, or not a number");
    if (fixed && fixed->size() != blends.interior.size())
        return fail("the flags of the fixed control points do not belong to the template");
    std::vector<size_t> interior, kept; // those that move, those that are fixed
    for (size_t v = 0; v < blends.interior.size(); ++v)
        if (blends.interior[v].size() == np)
            (fixed && (*fixed)[v] ? kept : interior).push_back(v);
    if (interior.empty())
        return true;

    // What is left for the interior control points beside the exterior part.
    const long ni = long(interior.size());
    Eigen::MatrixXd a(long(np), ni), b(long(np), 3);
    for (size_t p = 0; p < np; ++p) {
        const double share = blends.interior_sum[p] > 1e-14
                                 ? (1.0 - exterior.sum[p]) / blends.interior_sum[p]
                                 : 0.0;
        for (long l = 0; l < ni; ++l)
            a(long(p), l) = blends.interior[interior[size_t(l)]][p] * share;
        for (int c = 0; c < 3; ++c)
            b(long(p), c) = guide[p][c] - exterior.points[p][c];
        // The fixed interior control points are part of what is given.
        for (size_t v : kept) {
            const double f = blends.interior[v][p] * share;
            for (int c = 0; c < 3; ++c)
                b(long(p), c) -= f * interior_points[v][c];
        }
    }
    // Mean squared deviation from the guide + regularization * mean squared
    // displacement of the control points from where they are.
    Eigen::MatrixXd normal = a.transpose() * a / double(np);
    Eigen::MatrixXd rhs = a.transpose() * b / double(np);
    // (the mean is over all interior control points; the fixed ones do not move)
    const double weight = regularization / double(interior.size() + kept.size());
    for (long l = 0; l < ni; ++l) {
        normal(l, l) += weight;
        for (int c = 0; c < 3; ++c)
            rhs(l, c) += weight * interior_points[interior[size_t(l)]][c];
    }
    Eigen::MatrixXd x;
    if (regularization > 0.0) {
        const Eigen::LDLT<Eigen::MatrixXd> ldlt(normal);
        if (ldlt.info() != Eigen::Success)
            return fail("the fit to the guide surface failed");
        x = ldlt.solve(rhs);
    } else if (!leastSquares(a, b, x)) {
        return fail("the fit to the guide surface is singular (use a regularization)");
    }
    if (!x.allFinite())
        return fail("the fit to the guide surface failed");
    for (long l = 0; l < ni; ++l)
        interior_points[interior[size_t(l)]] = Point3D(x(l, 0), x(l, 1), x(l, 2));
    return true;
}

bool fitTemplateInteriorToGuide(const TemplateLayers &layers,
                                const TemplateBlendFunctions &blends, const PointVector &guide,
                                double regularization, TemplateControlPoints &cps,
                                std::string *error, const std::vector<char> *fixed) {
    if (!consistent(layers, blends) || !sized(layers, cps)) {
        if (error)
            *error = "the control points do not belong to the template";
        return false;
    }
    return fitHybridInteriorToGuide(blends, templateExteriorPart(layers, blends, cps), guide,
                                    regularization, cps.interior, error, fixed);
}

bool elevateTemplateControlPoints(const MedialTemplate &depth2, const MedialTemplate &tpl,
                                  const TemplateLayers &layers, const TemplateDomain &domain,
                                  const TemplateBoundary &boundary, TemplateControlPoints &cps,
                                  std::string *error) {
    const auto fail = [&](const std::string &why) {
        if (error)
            *error = why;
        return false;
    };
    if (depth2.depth != 2)
        return fail("the base template must have depth 2");
    const int target = tpl.depth;
    if (target < 4)
        return fail("a template of depth below 4 has no interior control points");
    for (const auto &lp : domain.loops)
        if (lp.periodic)
            return fail("the depth elevation of control points is for the Bezier type, which "
                        "has no periodic sides");

    // The structure and the control points of one depth: the exterior ones
    // per side, the interior ones per vertex.
    struct Level {
        TemplateLayers layers;
        std::vector<std::vector<PointVector>> exterior;
        PointVector interior;
    };
    // The control point of a vertex: interior, or the mean of its exterior
    // ones of smallest row.
    const auto vertexPoint = [](const Level &level, size_t v) {
        if (level.layers.layer[v] >= 2)
            return level.interior[v];
        Point3D sum(0, 0, 0);
        size_t count = 0;
        for (const auto &e : level.layers.entries[v])
            if (e.row == level.layers.layer[v]) {
                sum += level.exterior[e.side][size_t(e.row)][size_t(e.col)];
                ++count;
            }
        return sum / double(std::max<size_t>(count, 1));
    };
    // Control point (column j, row k) of side i: in rows 0 and 1 the side's
    // own exterior one; deeper, that of the vertex (which is an exterior
    // one of an adjacent side near the ends of the row).
    const auto sidePoint = [&vertexPoint](const Level &level, size_t i, size_t j, size_t k) {
        return k <= 1 ? level.exterior[i][k][j] : vertexPoint(level, level.layers.rows[i][k][j]);
    };

    Level previous, current; // depths D - 1 and D
    for (int depth = 2; depth <= target; ++depth) {
        Level next;
        std::string why;
        const auto refined = refineTemplateLattice(depth2, depth,
                                                   MedialTemplateOptions::Type::Bezier, &why);
        if (!refined)
            return fail(why);
        const auto found = templateLayers(*refined, domain, &why);
        if (!found)
            return fail(why);
        next.layers = *found;
        const size_t n = next.layers.rows.size();

        // The two outer rows: the boundary data in the Bernstein basis of
        // this depth (degree elevation of Bezier data).
        TemplateBlendFunctions basis;
        basis.type = MedialTemplateOptions::Type::Bezier;
        basis.depth = depth;
        basis.periodic.assign(n, 0);
        basis.knots.assign(n, {});
        for (size_t i = 0; i < n; ++i)
            basis.exterior.push_back(
                {std::vector<std::vector<double>>(next.layers.rows[i][0].size()),
                 std::vector<std::vector<double>>(next.layers.rows[i][0].size())});
        if (!fitExterior(basis, boundary, next.exterior, nullptr, &why))
            return fail(why);

        const size_t nv = next.layers.entries.size();
        next.interior.assign(nv, Point3D(0, 0, 0));
        // The deepest row of the depth below (depth - 1 = D).
        const size_t old_rows = current.layers.rows.empty() ? 0 : current.layers.rows[0].size();
        for (size_t v = 0; v < nv && depth >= 4; ++v) {
            const int row = next.layers.layer[v];
            if (row < 2)
                continue;
            const size_t k = size_t(row);
            Point3D sum(0, 0, 0);
            size_t count = 0;
            if (k < old_rows) {
                // Degree elevation in both directions, per side the vertex
                // belongs to with this row; the results are averaged.
                for (const auto &e : next.layers.entries[v]) {
                    if (e.row != row)
                        continue;
                    const size_t i = e.side, j = size_t(e.col);
                    const size_t old_cols = current.layers.rows[i][0].size();
                    if (old_cols + 1 != next.layers.rows[i][0].size())
                        return fail("a side does not gain one column per depth");
                    const double a = double(j) / double(old_cols); // j / (degree + 1)
                    const double b = double(k) / double(depth);
                    Point3D p(0, 0, 0);
                    if (j > 0) {
                        p += sidePoint(current, i, j - 1, k - 1) * (a * b);
                        p += sidePoint(current, i, j - 1, k) * (a * (1.0 - b));
                    }
                    if (j < old_cols) {
                        p += sidePoint(current, i, j, k - 1) * ((1.0 - a) * b);
                        p += sidePoint(current, i, j, k) * ((1.0 - a) * (1.0 - b));
                    }
                    sum += p;
                    ++count;
                }
                next.interior[v] = sum / double(std::max<size_t>(count, 1));
                continue;
            }
            // A vertex of the medial axis at an even depth: it has no row
            // below it at the odd depth before, where a polygon stands in
            // its place. The mean of that polygon's centroid and of the
            // vertex's own control point two depths before.
            if (k != old_rows || previous.layers.rows.empty())
                return fail("the rows of consecutive depths do not fit");
            std::vector<size_t> polygon;
            size_t before = std::numeric_limits<size_t>::max();
            for (const auto &e : next.layers.entries[v]) {
                if (e.row != row)
                    continue;
                const size_t i = e.side, j = size_t(e.col);
                if (j == 0 || j >= current.layers.rows[i][k - 1].size() ||
                    j - 1 >= previous.layers.rows[i][k - 1].size())
                    return fail("the columns of consecutive depths do not fit");
                for (size_t u : {current.layers.rows[i][k - 1][j - 1],
                                 current.layers.rows[i][k - 1][j]})
                    if (std::find(polygon.begin(), polygon.end(), u) == polygon.end())
                        polygon.push_back(u);
                const size_t same = previous.layers.rows[i][k - 1][j - 1];
                if (before != std::numeric_limits<size_t>::max() && before != same)
                    return fail("a medial-axis vertex is not the same for all its sides");
                before = same;
            }
            for (size_t u : polygon)
                sum += vertexPoint(current, u);
            next.interior[v] =
                (sum / double(polygon.size()) + vertexPoint(previous, before)) / 2.0;
        }
        previous = std::move(current);
        current = std::move(next);
    }

    // The result belongs to the lattice refinement; the caller's template
    // must be that one.
    if (current.layers.rows != layers.rows || layers.entries.size() != tpl.vertices.size())
        return fail("the template is not the Bezier lattice refinement of the base template");
    cps.exterior = std::move(current.exterior);
    cps.interior = std::move(current.interior);
    return true;
}

} // namespace libcdgbs
