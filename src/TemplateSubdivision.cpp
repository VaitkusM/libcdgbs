// Catmull-Clark subdivision of a template's control net.
//
// The template is a quad-dominant mesh with one control point per vertex,
// so it can be subdivided like any control polyhedron. Catmull-Clark
// generalizes uniform bicubic B-splines: in the interior the standard
// smooth stencils apply (the n-gons of the template become extraordinary
// points after the first round), and a boundary handled as a crease is the
// uniform cubic B-spline of the boundary polygon.
//
// Boundary. Every round the mesh is extended by a row of reflected phantom
// vertices along each side (g = 2 b - partner, the partner being the mean of
// the interior neighbours of the boundary vertex b), after which the smooth
// stencils are applied to the boundary vertices too; the phantom faces are
// discarded again. The transversal second difference vanishes across the
// boundary, so a side evolves as the uniform cubic B-spline of its row-0
// polygon: on a side between two corners with the corners interpolated and
// natural ends (the polygon extended by its reflected end points, see
// openSideValues); closed on a periodic side. The tangent plane along the side
// comes from row 1 - row 0. (Shen et al. 2014, Section 5.1; multiple knots
// as reflected rows, Sabin, Analysis and Design of Univariate Subdivision
// Schemes, Ch. 32.)
//
// The net (fitSubdivisionNet). The control points of a template PATCH are
// coefficients of Bernstein polynomials or of B-splines with the template's
// knots; for the subdivision surface the two outer rows are fitted anew:
//   row 0: least-squares fit of the side's cubic B-spline, as the
//          subdivision produces it, to the boundary curve, end points at
//          the corners;
//   row 1: from row 0 along the cross derivative of the ribbon, at half the
//          distance between rows 0 and 2 (so the three rows are evenly
//          spaced, which keeps the strip along the boundary fair), in two
//          passes alternating with the smoothing of the interior;
//   rows >= 2: the smoothing of the control net (placeTemplateInterior),
//          with given control points fixed.
// A vertex that is in row 1 of two sides (next to a corner) is the mean of
// what the two sides ask of it: from each side's row-0 neighbour along that
// ribbon's cross direction, by the length of the other side's first step
// (the parallelogram of the corner where the ribbons do not twist).
//
// This is a port of the Catmull-Clark apparatus of the CurveNetwork
// application to the library's template, layers and boundary data.

#include "libcdgbs/MedialTemplate.hpp"

#include <Eigen/Dense>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <map>
#include <set>
#include <string>
#include <utility>
#include <vector>

namespace libcdgbs {

using Geometry::Point2D;
using Geometry::Point3D;
using Geometry::PointVector;
using Geometry::Vector3D;

namespace {

constexpr size_t kNone = std::numeric_limits<size_t>::max();

bool sidePeriodic(const TemplateDomain &domain, size_t side) {
    for (const auto &loop : domain.loops)
        if (loop.periodic && side >= loop.first && side < loop.first + loop.count)
            return true;
    return false;
}

/// The cardinal cubic B-spline, centred at 0 with support (-2, 2).
double cardinalCubic(double x) {
    x = std::abs(x);
    if (x >= 2.0)
        return 0.0;
    if (x >= 1.0)
        return (2.0 - x) * (2.0 - x) * (2.0 - x) / 6.0;
    return 2.0 / 3.0 - x * x + x * x * x / 2.0;
}

/// The functions of the columns of a side with m columns between two
/// corners, at t in [0, 1]: the curve that the subdivision produces there.
/// The phantom rows with interpolated corners make a side the UNIFORM cubic
/// B-spline of its polygon P_0 ... P_(m-1) extended by the reflected points
/// 2 P_0 - P_1 and 2 P_(m-1) - P_(m-2): m - 1 spans, column j at the node
/// j / (m - 1), the end points interpolated with vanishing second
/// derivative (natural ends). The two reflected points are folded into the
/// functions of the two columns at each end.
std::vector<double> openSideValues(size_t m, double t) {
    t = std::min(std::max(t, 0.0), 1.0);
    const double x = t * double(m - 1);
    std::vector<double> out(m, 0.0);
    for (size_t j = 0; j < m; ++j)
        out[j] = cardinalCubic(x - double(j));
    const double before = cardinalCubic(x + 1.0), after = cardinalCubic(x - double(m));
    out[0] += 2.0 * before;
    out[1] -= before;
    out[m - 1] += 2.0 * after;
    out[m - 2] -= after;
    return out;
}

/// The control points in the layout of TemplateControlPoints, every copy of
/// an exterior vertex at the vertex's point.
TemplateControlPoints asControlPoints(const TemplateLayers &layers, const PointVector &net) {
    TemplateControlPoints cps;
    cps.interior = net;
    cps.exterior.resize(layers.rows.size());
    for (size_t i = 0; i < layers.rows.size(); ++i) {
        cps.exterior[i].resize(2);
        for (size_t k = 0; k < 2 && k < layers.rows[i].size(); ++k)
            for (size_t v : layers.rows[i][k])
                cps.exterior[i][k].push_back(net[v]);
    }
    return cps;
}

/// The subdivision mesh between rounds: points, faces, and the boundary
/// chain of every side (closed, without repetition, on a periodic side).
struct SubdivMesh {
    PointVector pts;
    std::vector<std::vector<size_t>> faces;
    std::vector<std::vector<size_t>> chains;
    std::vector<char> closed; ///< per chain
};

/// Adds the row of reflected phantom vertices along every chain, with their
/// faces and the diagonal face at every corner. The first nv_real vertices
/// and nf_real faces are the mesh itself.
bool extendWithGhosts(SubdivMesh &m, size_t &nv_real, size_t &nf_real, std::string *why) {
    const auto fail = [&](const char *msg) {
        if (why)
            *why = msg;
        return false;
    };
    nv_real = m.pts.size();
    nf_real = m.faces.size();
    std::set<std::pair<size_t, size_t>> edges;
    for (const auto &f : m.faces)
        for (size_t k = 0; k < f.size(); ++k)
            edges.insert(std::minmax(f[k], f[(k + 1) % f.size()]));
    std::vector<std::vector<size_t>> nbr(nv_real);
    for (const auto &e : edges) {
        nbr[e.first].push_back(e.second);
        nbr[e.second].push_back(e.first);
    }
    std::vector<char> bnd(nv_real, 0);
    for (const auto &chain : m.chains)
        for (size_t v : chain)
            bnd[v] = 1;

    // The corners: the chain ends, each shared by exactly two chain ends.
    struct End {
        size_t chain = 0;
        bool back = false;
    };
    std::map<size_t, std::vector<End>> corners;
    for (size_t c = 0; c < m.chains.size(); ++c) {
        const auto &chain = m.chains[c];
        if (chain.size() < (m.closed[c] ? 3u : 2u))
            return fail("degenerate boundary chain");
        if (m.closed[c])
            continue;
        corners[chain.front()].push_back({c, false});
        corners[chain.back()].push_back({c, true});
    }
    for (const auto &corner : corners)
        if (corner.second.size() != 2)
            return fail("side chains do not share corners");
    const auto nextTo = [&](const End &end) {
        const auto &chain = m.chains[end.chain];
        return end.back ? chain[chain.size() - 2] : chain[1];
    };

    std::vector<std::vector<size_t>> ghost(m.chains.size());
    for (size_t c = 0; c < m.chains.size(); ++c) {
        const auto &chain = m.chains[c];
        const size_t count = chain.size();
        ghost[c].resize(count);
        for (size_t j = 0; j < count; ++j) {
            Point3D partner(0, 0, 0);
            const bool at_end = !m.closed[c] && (j == 0 || j + 1 == count);
            if (at_end) {
                // At a corner: the neighbour of the corner on the other
                // side (which is this side's row 1 there).
                const auto &ends = corners.at(chain[j]);
                const End &other =
                    ends[0].chain == c && ends[0].back == (j != 0) ? ends[1] : ends[0];
                partner = m.pts[nextTo(other)];
            } else {
                int found = 0;
                for (size_t o : nbr[chain[j]])
                    if (!bnd[o]) {
                        partner += m.pts[o];
                        ++found;
                    }
                if (found == 0)
                    return fail("boundary vertex without interior neighbour");
                partner = partner / double(found);
            }
            ghost[c][j] = m.pts.size();
            m.pts.push_back(m.pts[chain[j]] * 2.0 - partner);
        }
        const size_t steps = m.closed[c] ? count : count - 1;
        for (size_t j = 0; j < steps; ++j) {
            const size_t k = (j + 1) % count;
            m.faces.push_back({chain[j], chain[k], ghost[c][k], ghost[c][j]});
        }
    }
    // The diagonal phantom face that makes a corner a regular vertex: the
    // reflection of the vertex diagonally opposite in the corner's face.
    for (const auto &corner : corners) {
        const size_t vertex = corner.first;
        size_t diagonal = kNone;
        for (size_t f = 0; f < nf_real && diagonal == kNone; ++f) {
            const auto &fv = m.faces[f];
            for (size_t k = 0; k < fv.size(); ++k)
                if (fv[k] == vertex && fv.size() == 4) {
                    diagonal = fv[(k + 2) % 4];
                    break;
                }
        }
        if (diagonal == kNone)
            return fail("corner without a quad face");
        const End &a = corner.second[0], &b = corner.second[1];
        const size_t ga = ghost[a.chain][a.back ? m.chains[a.chain].size() - 1 : 0];
        const size_t gb = ghost[b.chain][b.back ? m.chains[b.chain].size() - 1 : 0];
        const size_t gd = m.pts.size();
        m.pts.push_back(m.pts[vertex] * 2.0 - m.pts[diagonal]);
        m.faces.push_back({ga, gd, gb, vertex});
    }
    return true;
}

/// One Catmull-Clark round on the mesh extended by its phantom faces; the
/// result holds the refinement of the real faces only.
bool subdivideOnce(SubdivMesh &m, size_t nv_real, size_t nf_real, std::string *why) {
    const auto fail = [&](const char *msg) {
        if (why)
            *why = msg;
        return false;
    };
    const size_t nv = m.pts.size(), nf = m.faces.size();
    std::map<std::pair<size_t, size_t>, size_t> edge_id;
    std::vector<std::array<size_t, 2>> edge_verts;
    std::vector<std::array<long, 2>> edge_faces;
    for (size_t f = 0; f < nf; ++f) {
        const auto &fv = m.faces[f];
        for (size_t k = 0; k < fv.size(); ++k) {
            const auto key = std::minmax(fv[k], fv[(k + 1) % fv.size()]);
            auto it = edge_id.find({key.first, key.second});
            if (it == edge_id.end()) {
                it = edge_id.emplace(std::make_pair(key.first, key.second), edge_verts.size())
                         .first;
                edge_verts.push_back({key.first, key.second});
                edge_faces.push_back({-1, -1});
            }
            auto &ef = edge_faces[it->second];
            if (ef[0] < 0)
                ef[0] = long(f);
            else if (ef[1] < 0)
                ef[1] = long(f);
            else
                return fail("an edge of the control net has more than two faces");
        }
    }
    const size_t ne = edge_verts.size();
    std::vector<char> bnd_vert(nv, 0), bnd_edge(ne, 0);
    for (size_t c = 0; c < m.chains.size(); ++c) {
        const auto &chain = m.chains[c];
        const size_t steps = m.closed[c] ? chain.size() : chain.size() - 1;
        for (size_t v : chain)
            bnd_vert[v] = 1;
        for (size_t j = 0; j < steps; ++j) {
            const auto key = std::minmax(chain[j], chain[(j + 1) % chain.size()]);
            const auto it = edge_id.find({key.first, key.second});
            if (it == edge_id.end())
                return fail("a boundary edge is missing from the control net");
            bnd_edge[it->second] = 1;
        }
    }
    // Every edge of the mesh itself with one face lies on a side.
    for (size_t e = 0; e < ne; ++e)
        if (edge_faces[e][1] < 0 && edge_verts[e][0] < nv_real && edge_verts[e][1] < nv_real &&
            !bnd_edge[e])
            return fail("the control net has a boundary edge that is on no side");

    // New vertices: [old vertices | face points | edge points].
    const size_t off_face = nv, off_edge = nv + nf;
    PointVector np(nv + nf + ne, Point3D(0, 0, 0));
    for (size_t f = 0; f < nf; ++f) {
        Point3D c(0, 0, 0);
        for (size_t v : m.faces[f])
            c += m.pts[v];
        np[off_face + f] = c / double(m.faces[f].size());
    }
    for (size_t e = 0; e < ne; ++e)
        np[off_edge + e] =
            edge_faces[e][1] >= 0
                ? (m.pts[edge_verts[e][0]] + m.pts[edge_verts[e][1]] +
                   np[off_face + size_t(edge_faces[e][0])] +
                   np[off_face + size_t(edge_faces[e][1])]) /
                      4.0
                // The outer rim of the phantom row (discarded).
                : (m.pts[edge_verts[e][0]] + m.pts[edge_verts[e][1]]) / 2.0;
    std::vector<std::vector<size_t>> vert_edges(nv), vert_faces(nv);
    for (size_t e = 0; e < ne; ++e)
        for (size_t v : edge_verts[e])
            vert_edges[v].push_back(e);
    for (size_t f = 0; f < nf; ++f)
        for (size_t v : m.faces[f])
            vert_faces[v].push_back(f);
    for (size_t v = 0; v < nv; ++v) {
        if (v >= nv_real || vert_edges[v].empty()) {
            np[v] = m.pts[v]; // phantoms, and slots left by earlier rounds
            continue;
        }
        const size_t valence = vert_edges[v].size();
        if (valence < 3 || vert_faces[v].size() != valence)
            return fail(bnd_vert[v] ? "a boundary vertex is not closed by its phantom faces"
                                    : "a vertex of the control net is not a manifold disk");
        Point3D fbar(0, 0, 0), mbar(0, 0, 0);
        for (size_t f : vert_faces[v])
            fbar += np[off_face + f];
        for (size_t e : vert_edges[v])
            mbar += (m.pts[edge_verts[e][0]] + m.pts[edge_verts[e][1]]) / 2.0;
        np[v] = (fbar / double(valence) + mbar * (2.0 / double(valence)) +
                 m.pts[v] * (double(valence) - 3.0)) /
                double(valence);
    }
    // The corners are interpolated.
    for (size_t c = 0; c < m.chains.size(); ++c)
        if (!m.closed[c]) {
            np[m.chains[c].front()] = m.pts[m.chains[c].front()];
            np[m.chains[c].back()] = m.pts[m.chains[c].back()];
        }

    const auto edgePoint = [&](size_t a, size_t b) {
        const auto key = std::minmax(a, b);
        return off_edge + edge_id.at({key.first, key.second});
    };
    std::vector<std::vector<size_t>> chains;
    for (size_t c = 0; c < m.chains.size(); ++c) {
        const auto &chain = m.chains[c];
        const size_t steps = m.closed[c] ? chain.size() : chain.size() - 1;
        std::vector<size_t> refined;
        for (size_t j = 0; j < chain.size(); ++j) {
            refined.push_back(chain[j]);
            if (j < steps)
                refined.push_back(edgePoint(chain[j], chain[(j + 1) % chain.size()]));
        }
        chains.push_back(std::move(refined));
    }
    // One quad per corner of every real face, in the direction of the face.
    std::vector<std::vector<size_t>> faces;
    for (size_t f = 0; f < nf_real; ++f) {
        const auto &fv = m.faces[f];
        const size_t size = fv.size();
        for (size_t k = 0; k < size; ++k)
            faces.push_back({fv[k], edgePoint(fv[k], fv[(k + 1) % size]), off_face + f,
                             edgePoint(fv[(k + size - 1) % size], fv[k])});
    }
    m.pts = std::move(np);
    m.faces = std::move(faces);
    m.chains = std::move(chains);
    return true;
}

} // namespace

bool fitSubdivisionNet(const MedialTemplate &tpl, const TemplateLayers &layers,
                       const TemplateBlendFunctions &blends, const TemplateDomain &domain,
                       const TemplateBoundary &boundary,
                       const TemplateSubdivisionOptions &options, PointVector &net,
                       std::string *error) {
    const auto fail = [&](const std::string &why) {
        if (error)
            *error = why;
        return false;
    };
    const size_t nv = tpl.vertices.size(), ns = layers.rows.size();
    if (layers.entries.size() != nv || layers.layer.size() != nv || ns == 0)
        return fail("the layers do not belong to the template");
    if (!boundary.point || !boundary.cross)
        return fail("the boundary data are missing");
    if (tpl.depth < 5)
        return fail("the subdivision net needs a template of depth 5 or more");
    for (size_t i = 0; i < ns; ++i)
        if (layers.rows[i].size() < 3 || layers.rows[i][0].size() < 2)
            return fail("the subdivision net needs three rows on every side");
    net.assign(nv, Point3D(0, 0, 0));
    std::vector<char> set(nv, 0);

    // The parameter of every row-0 column, for the cross derivatives.
    std::vector<std::vector<double>> column_s(ns);

    // Row 0: the side's cubic B-spline fitted to the boundary curve.
    for (size_t i = 0; i < ns; ++i) {
        const auto &row = layers.rows[i][0];
        const size_t m = row.size();
        Eigen::MatrixXd points;
        if (sidePeriodic(domain, i)) {
            if (m < 4)
                return fail("a periodic side needs four columns or more");
            // The closed uniform cubic B-spline over the period, column j
            // at the parameter start + j / m, with column 0 where the
            // template has it (the knot of its blending functions). As on
            // the sides with corners, the columns are uniform in s whatever
            // the spacing of the template's vertices.
            const double start =
                i < blends.knots.size() && !blends.knots[i].empty() ? blends.knots[i][0] : 0.0;
            const size_t samples = std::max<size_t>(8 * m, 48);
            Eigen::MatrixXd a = Eigen::MatrixXd::Zero(long(samples), long(m));
            Eigen::MatrixXd b(long(samples), 3);
            for (size_t k = 0; k < samples; ++k) {
                const double offset = double(k) / double(samples);
                const double x = offset * double(m);
                for (size_t j = 0; j < m; ++j) {
                    double d = x - double(j);
                    d -= double(m) * std::round(d / double(m));
                    a(long(k), long(j)) = cardinalCubic(d);
                }
                const Point3D p = boundary.point(i, start + offset);
                for (int c = 0; c < 3; ++c)
                    b(long(k), c) = p[c];
            }
            points = a.colPivHouseholderQr().solve(b);
            column_s[i].resize(m);
            for (size_t j = 0; j < m; ++j)
                column_s[i][j] = start + double(j) / double(m);
        } else {
            const Point3D first = boundary.point(i, 0.0), last = boundary.point(i, 1.0);
            points = Eigen::MatrixXd::Zero(long(m), 3);
            for (int c = 0; c < 3; ++c) {
                points(0, c) = first[c];
                points(long(m) - 1, c) = last[c];
            }
            if (m > 2) {
                const size_t samples = std::max<size_t>(8 * m, 48);
                Eigen::MatrixXd a(long(samples), long(m) - 2);
                Eigen::MatrixXd b(long(samples), 3);
                for (size_t k = 0; k < samples; ++k) {
                    const double t = (double(k) + 0.5) / double(samples);
                    const std::vector<double> values = openSideValues(m, t);
                    const Point3D p = boundary.point(i, t);
                    for (size_t j = 1; j + 1 < m; ++j)
                        a(long(k), long(j) - 1) = values[j];
                    for (int c = 0; c < 3; ++c)
                        b(long(k), c) = p[c] - values[0] * first[c] - values[m - 1] * last[c];
                }
                const Eigen::MatrixXd x = a.colPivHouseholderQr().solve(b);
                points.block(1, 0, long(m) - 2, 3) = x;
            }
            column_s[i].resize(m);
            for (size_t j = 0; j < m; ++j)
                column_s[i][j] = double(j) / double(m - 1);
        }
        if (!points.allFinite())
            return fail("the fit of a boundary row failed");
        for (size_t j = 0; j < m; ++j) {
            if (row[j] >= nv)
                return fail("the layers do not belong to the template");
            net[row[j]] = Point3D(points(long(j), 0), points(long(j), 1), points(long(j), 2));
            set[row[j]] = 1;
        }
    }

    // Row 1. Per vertex: its sides of row 1, and for each the neighbours in
    // rows 0 and 2 of that side (by the template's edges).
    std::vector<std::vector<size_t>> neighbours(nv);
    for (const auto &e : tpl.edges) {
        if (e.a >= nv || e.b >= nv)
            return fail("the template is not valid");
        neighbours[e.a].push_back(e.b);
        neighbours[e.b].push_back(e.a);
    }
    const auto entryOf = [&](size_t v, size_t side, int row) -> const TemplateLayers::Entry * {
        for (const auto &entry : layers.entries[v])
            if (entry.side == side && entry.row == row)
                return &entry;
        return nullptr;
    };
    struct Strip { // a free row-1 vertex with its partners
        size_t vertex = 0, side = 0;
        std::vector<size_t> row0, row2;
        double s = 0.0;
    };
    std::vector<Strip> strips;
    for (size_t v = 0; v < nv; ++v) {
        if (set[v] || layers.layer[v] != 1)
            continue;
        std::vector<size_t> sides;
        for (const auto &entry : layers.entries[v])
            if (entry.row == 1)
                sides.push_back(entry.side);
        if (sides.size() >= 2) {
            // Next to a corner: the parallelogram of the corner (the common
            // row-0 neighbour of its two row-0 neighbours) and those two.
            std::vector<size_t> on_boundary;
            for (size_t u : neighbours[v])
                if (layers.layer[u] == 0)
                    on_boundary.push_back(u);
            size_t corner = kNone;
            if (on_boundary.size() == 2)
                for (size_t w : neighbours[on_boundary[0]])
                    if (tpl.vertices[w].kind == MedialTemplate::Vertex::Kind::Corner &&
                        std::find(neighbours[on_boundary[1]].begin(),
                                  neighbours[on_boundary[1]].end(),
                                  w) != neighbours[on_boundary[1]].end()) {
                        corner = w;
                        break;
                    }
            if (corner == kNone)
                return fail("a row-1 vertex of two sides is not next to a corner");
            // Seen from either side it is a row-1 point: its row-0 neighbour
            // on that side plus the ribbon's cross direction there, as long
            // as the other side's first step from the corner. The two agree
            // to second order on a smooth surface (and are the parallelogram
            // where the ribbons do not twist); their mean is taken.
            Point3D sum(0, 0, 0);
            int count = 0;
            for (size_t k = 0; k < 2; ++k) {
                const size_t own = on_boundary[k], other = on_boundary[1 - k];
                for (size_t side : sides) {
                    const auto *entry = entryOf(own, side, 0);
                    if (!entry)
                        continue;
                    Vector3D direction =
                        boundary.cross(side, column_s[side][size_t(entry->col)]);
                    if (direction.norm() < 1e-12)
                        continue;
                    direction.normalize();
                    sum += net[own] + direction * (net[other] - net[corner]).norm();
                    ++count;
                }
            }
            net[v] = count == 2 ? sum / 2.0
                                : net[on_boundary[0]] + (net[on_boundary[1]] - net[corner]);
            set[v] = 1;
            continue;
        }
        Strip strip;
        strip.vertex = v;
        strip.side = sides.front();
        double s_sum = 0.0;
        for (size_t u : neighbours[v]) {
            if (const auto *entry = entryOf(u, strip.side, 0)) {
                strip.row0.push_back(u);
                s_sum += column_s[strip.side][size_t(entry->col)];
            } else if (entryOf(u, strip.side, 2)) {
                strip.row2.push_back(u);
            }
        }
        if (strip.row0.empty())
            return fail("a row-1 vertex has no neighbour on the boundary");
        strip.s = s_sum / double(strip.row0.size());
        strips.push_back(std::move(strip));
    }
    const auto mean = [&](const std::vector<size_t> &list) {
        Point3D sum(0, 0, 0);
        for (size_t u : list)
            sum += net[u];
        return sum / double(list.size());
    };
    // Start: one row of the template in the Bernstein convention.
    for (const Strip &strip : strips) {
        const Vector3D cross = boundary.cross(strip.side, strip.s);
        net[strip.vertex] = mean(strip.row0) + cross / double(std::max(tpl.depth, 1));
        set[strip.vertex] = 1;
    }
    for (size_t v = 0; v < nv; ++v)
        if (layers.layer[v] <= 1 && !set[v])
            return fail("an exterior vertex of the template has no control point");

    // Rows >= 2 by the smoothing of the net; then row 1 at the even spacing
    // between rows 0 and 2 along the cross derivative, twice.
    TemplateInteriorOptions interior;
    interior.order = options.smoothing_order;
    interior.fixed = options.fixed;
    const auto smooth = [&]() {
        TemplateControlPoints cps = asControlPoints(layers, net);
        if (!placeTemplateInterior(tpl, layers, blends, domain, interior, cps, error))
            return false;
        for (size_t v = 0; v < nv; ++v)
            if (layers.layer[v] >= 2)
                net[v] = cps.interior[v];
        return true;
    };
    if (!smooth())
        return false;
    for (int pass = 0; pass < 2; ++pass) {
        for (const Strip &strip : strips) {
            if (strip.row2.empty())
                continue;
            Vector3D direction = boundary.cross(strip.side, strip.s);
            if (direction.norm() < 1e-12)
                continue;
            direction.normalize();
            const Point3D base = mean(strip.row0);
            net[strip.vertex] = base + direction * ((mean(strip.row2) - base).norm() / 2.0);
        }
        if (!smooth())
            return false;
    }
    for (const Point3D &p : net)
        if (!std::isfinite(p[0]) || !std::isfinite(p[1]) || !std::isfinite(p[2]))
            return fail("the subdivision net is not finite");
    return true;
}

bool subdivideTemplateNet(const MedialTemplate &tpl, const TemplateLayers &layers,
                          const TemplateDomain &domain, const PointVector &net,
                          const TemplateSubdivisionOptions &options,
                          TemplateSubdivision &out, std::string *error) {
    const auto fail = [&](const std::string &why) {
        if (error)
            *error = why;
        return false;
    };
    const size_t nv = tpl.vertices.size();
    if (net.size() != nv || layers.rows.empty())
        return fail("the control net does not belong to the template");
    SubdivMesh mesh;
    mesh.pts = net;
    for (const auto &face : tpl.faces)
        mesh.faces.push_back(face.verts);
    for (size_t i = 0; i < layers.rows.size(); ++i) {
        if (layers.rows[i].empty() || layers.rows[i][0].size() < 2)
            return fail("side " + std::to_string(i) + " has no boundary row");
        mesh.chains.push_back(layers.rows[i][0]);
        mesh.closed.push_back(sidePeriodic(domain, i) ? 1 : 0);
    }
    // The first round turns every n-gon into n quads, every further one
    // quadruples them.
    size_t quads = 0;
    for (const auto &face : mesh.faces)
        quads += face.size();
    int rounds = options.rounds;
    if (rounds <= 0) {
        rounds = 1;
        while (rounds < 6 && quads * 4 <= options.max_quads) {
            quads *= 4;
            ++rounds;
        }
        rounds = std::max(rounds, 2);
    }
    rounds = std::min(rounds, 8);
    std::string why;
    for (int round = 0; round < rounds; ++round) {
        size_t nv_real = 0, nf_real = 0;
        if (!extendWithGhosts(mesh, nv_real, nf_real, &why))
            return fail("subdivision, phantom rows: " + why);
        if (!subdivideOnce(mesh, nv_real, nf_real, &why))
            return fail("subdivision: " + why);
    }
    // Compact: the points that the faces use.
    out = TemplateSubdivision();
    out.rounds = rounds;
    std::vector<size_t> remap(mesh.pts.size(), kNone);
    for (const auto &face : mesh.faces) {
        if (face.size() != 4)
            return fail("subdivision produced a face that is no quad");
        std::array<size_t, 4> quad{};
        for (size_t k = 0; k < 4; ++k) {
            if (remap[face[k]] == kNone) {
                remap[face[k]] = out.points.size();
                out.points.push_back(mesh.pts[face[k]]);
            }
            quad[k] = remap[face[k]];
        }
        out.quads.push_back(quad);
    }
    out.side_points.resize(mesh.chains.size());
    for (size_t c = 0; c < mesh.chains.size(); ++c)
        for (size_t v : mesh.chains[c]) {
            if (remap[v] == kNone)
                return fail("subdivision lost a boundary vertex");
            out.side_points[c].push_back(remap[v]);
        }
    return true;
}

double subdivisionBoundaryError(const TemplateSubdivision &subdivision,
                                const TemplateBoundary &boundary, size_t samples_per_side) {
    double worst = 0.0;
    if (!boundary.point)
        return worst;
    samples_per_side = std::max<size_t>(samples_per_side, 16);
    for (size_t side = 0; side < subdivision.side_points.size(); ++side) {
        PointVector curve;
        for (size_t k = 0; k <= samples_per_side; ++k)
            curve.push_back(boundary.point(side, double(k) / double(samples_per_side)));
        for (size_t v : subdivision.side_points[side]) {
            const Point3D &p = subdivision.points[v];
            // The nearest point of the sampled curve (as a polyline).
            double best = std::numeric_limits<double>::max();
            for (size_t k = 0; k + 1 < curve.size(); ++k) {
                const Vector3D d = curve[k + 1] - curve[k];
                const double length2 = d * d;
                double t = length2 > 0.0 ? ((p - curve[k]) * d) / length2 : 0.0;
                t = std::min(std::max(t, 0.0), 1.0);
                best = std::min(best, (curve[k] + d * t - p).norm());
            }
            worst = std::max(worst, best);
        }
    }
    return worst;
}

} // namespace libcdgbs
