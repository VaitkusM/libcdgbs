#pragma once

/// @file MedialTemplate.hpp
/// Medial-axis based quad templates over curved domains.
///
/// The PARAMETRIC medial axis is the set of domain points where the two (or
/// more) smallest per-side h values are equal; its branch vertices (three or
/// more equidistant sides) induce a natural quad decomposition of the domain
/// — the depth-2 template, analogous to a (bi-)degree-2 Bézier control net:
/// one corner quad per domain corner and two side quads per interior
/// skeleton edge, the quads' transversal edges running along iso-s curves
/// ("feet"). The EUCLIDEAN variant swaps the distance fields for true
/// point-to-side distances and connects feet by closest-point segments.
///
/// Higher depths arise either by subdivision of these quads
/// (refineTemplateLattice) or by a dual (Doo-Sabin-style) refinement — the
/// topological analogue of Bézier degree elevation: one new vertex per face
/// and per boundary edge, corners persist, one new face per old vertex. At
/// odd depths each interior valence-v vertex becomes a v-gon face (the
/// skeleton thickens into a strip of polygons); at even depths the skeleton
/// topology reappears as an edge path.
///
/// DOMAINS WITH HOLES. The sides of all boundary loops are numbered one
/// after the other (TemplateDomain::loops). A hole is either a loop of
/// sides with corners, treated like the perimeter, or ONE closed side
/// without corners whose s is periodic. The medial axis then has one cycle
/// around every hole. Along a periodic side there are no corner quads: its
/// side quads form a closed ring, separated by the feet of the skeleton
/// vertices on the cycle around it (at least three).
/// For domains with holes only the PARAMETRIC template is built; the
/// following are refused with an error:
///  - depths above 2 by the dual refinement, which places vertices at face
///    centroids and joins them by straight edges, which fall into a hole
///    (use MedialTemplateOptions::Refinement::Lattice);
///  - the Euclidean variant;
///  - a hole whose region is enclosed by the region of a single side, or
///    whose cycle passes through a single branch vertex (typically a hole
///    that is small for the mesh): there is no such structure then;
///  - a template with an edge that leaves the domain through a hole.
///
/// Everything here reads a TemplateDomain: a triangulated planar domain
/// with the per-side local parameters at its vertices. It is independent
/// of SurfGBS, which fills one with SurfGBS::template_domain().
///
/// The code was developed in the CurveNetwork application and keeps its
/// formatting (4 spaces).

#include <geometry.hh>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <functional>
#include <limits>
#include <optional>
#include <string>
#include <utility>
#include <vector>

namespace libcdgbs {

/// The input of the medial-template code: a triangulated planar domain
/// with, per boundary side, the local parameters (s along the side, h the
/// distance coordinate) at every vertex.
struct TemplateDomain {
    /// Domain tessellation: vertex positions (uv) and triangles over them.
    std::vector<Geometry::Point2D> points;
    std::vector<std::array<size_t, 3>> tris;
    /// The surface point each domain vertex is lifted to (display and
    /// boundary targets); one per vertex.
    Geometry::PointVector world;
    /// Per side: the boundary polyline in the domain, from the side's
    /// start corner to its end corner (the corner shared with the next
    /// side is the polyline's last point).
    std::vector<std::vector<Geometry::Point2D>> boundary;
    /// Per side, per vertex: s runs 0 -> 1 along the side, h is 0 on the
    /// side and grows into the domain. [side][vertex].
    std::vector<std::vector<double>> s, h;

    /// One boundary loop: `count` consecutive sides starting at `first`.
    /// The sides of a loop follow each other around it, each joined to the
    /// next (and the last to the first) at a corner, in either direction
    /// of travel (which is found from the corners; for a loop of two
    /// sides, from the sides' boundary polylines).
    /// A PERIODIC loop is one closed side without corners (count = 1): its
    /// boundary polyline is closed (last point = first point) and its s is
    /// periodic, given mod 1 in [0, 1) and changing by exactly 1 once
    /// around the loop (in either direction).
    struct Loop {
        size_t first = 0;
        size_t count = 0;
        bool periodic = false;
    };
    /// The loops, perimeter first, then the holes; together they hold
    /// every side exactly once, in order. EMPTY means one loop of all the
    /// sides, with corners (a domain without holes).
    std::vector<Loop> loops;

    size_t sides() const { return s.size(); }
    size_t holes() const { return loops.empty() ? 0 : loops.size() - 1; }
};

/// Bucketed point location on the shared domain triangulation, with
/// barycentric interpolation of per-vertex data (world positions, scalar
/// fields). Falls back to the nearest triangle for queries marginally
/// outside (boundary roundoff). Keeps REFERENCES to the points and
/// triangles it is built from: they must outlive the locator.
class DomainLocator {
public:
    DomainLocator(const std::vector<Geometry::Point2D> &points,
                  const std::vector<std::array<size_t, 3>> &tris)
        : points_(points), tris_(tris) {
        lo_ = hi_ = points.empty() ? Geometry::Point2D(0, 0) : points[0];
        for (const Geometry::Point2D &p : points) {
            lo_[0] = std::min(lo_[0], p[0]);
            lo_[1] = std::min(lo_[1], p[1]);
            hi_[0] = std::max(hi_[0], p[0]);
            hi_[1] = std::max(hi_[1], p[1]);
        }
        res_ = std::max<size_t>(1, static_cast<size_t>(std::sqrt(double(tris.size()))));
        cells_.resize(res_ * res_);
        for (size_t t = 0; t < tris.size(); ++t) {
            size_t cx0, cy0, cx1, cy1;
            triCells(t, cx0, cy0, cx1, cy1);
            for (size_t cy = cy0; cy <= cy1; ++cy)
                for (size_t cx = cx0; cx <= cx1; ++cx)
                    cells_[cy * res_ + cx].push_back(t);
        }
    }

    /// Containing (or nearest) triangle + clamped barycentrics.
    bool locate(const Geometry::Point2D &p, size_t &tri, double bary[3]) const {
        const auto cell = cellOf(p);
        double best = std::numeric_limits<double>::max();
        bool found = false;
        auto tryTri = [&](size_t t) {
            double b[3];
            const double out = barycentric(t, p, b);
            if (out < best) {
                best = out;
                tri = t;
                bary[0] = b[0];
                bary[1] = b[1];
                bary[2] = b[2];
                found = true;
            }
        };
        for (int dy = -1; dy <= 1; ++dy)
            for (int dx = -1; dx <= 1; ++dx) {
                const long cx = long(cell.first) + dx, cy = long(cell.second) + dy;
                if (cx < 0 || cy < 0 || cx >= long(res_) || cy >= long(res_))
                    continue;
                for (size_t t : cells_[size_t(cy) * res_ + size_t(cx)])
                    tryTri(t);
            }
        if (!found || best > 1e-6) {
            // Sparse or outside: brute force (domains are small).
            for (size_t t = 0; t < tris_.size(); ++t)
                tryTri(t);
        }
        if (found)
            for (int k = 0; k < 3; ++k)
                bary[k] = std::max(bary[k], 0.0);
        const double s = found ? bary[0] + bary[1] + bary[2] : 0.0;
        if (found && s > 1e-12)
            for (int k = 0; k < 3; ++k)
                bary[k] /= s;
        return found;
    }

    double interpolate(const std::vector<double> &field, const Geometry::Point2D &p) const {
        size_t t;
        double b[3];
        if (!locate(p, t, b))
            return 0.0;
        return b[0] * field[tris_[t][0]] + b[1] * field[tris_[t][1]] +
               b[2] * field[tris_[t][2]];
    }

    Geometry::Point3D lift(const Geometry::PointVector &world, const Geometry::Point2D &p) const {
        size_t t;
        double b[3];
        if (!locate(p, t, b))
            return Geometry::Point3D(0, 0, 0);
        return world[tris_[t][0]] * b[0] + world[tris_[t][1]] * b[1] +
               world[tris_[t][2]] * b[2];
    }

private:
    std::pair<size_t, size_t> cellOf(const Geometry::Point2D &p) const {
        const double w = std::max(hi_[0] - lo_[0], 1e-12);
        const double h = std::max(hi_[1] - lo_[1], 1e-12);
        const size_t cx = std::min(
            res_ - 1, static_cast<size_t>(std::max(0.0, (p[0] - lo_[0]) / w * res_)));
        const size_t cy = std::min(
            res_ - 1, static_cast<size_t>(std::max(0.0, (p[1] - lo_[1]) / h * res_)));
        return {cx, cy};
    }
    void triCells(size_t t, size_t &cx0, size_t &cy0, size_t &cx1, size_t &cy1) const {
        Geometry::Point2D lo = points_[tris_[t][0]], hi = lo;
        for (int k = 1; k < 3; ++k) {
            const Geometry::Point2D &p = points_[tris_[t][k]];
            lo[0] = std::min(lo[0], p[0]);
            lo[1] = std::min(lo[1], p[1]);
            hi[0] = std::max(hi[0], p[0]);
            hi[1] = std::max(hi[1], p[1]);
        }
        const auto c0 = cellOf(lo), c1 = cellOf(hi);
        cx0 = c0.first;
        cy0 = c0.second;
        cx1 = c1.first;
        cy1 = c1.second;
    }
    /// Signed "outsideness": 0 when inside, else the most negative bary.
    double barycentric(size_t t, const Geometry::Point2D &p, double b[3]) const {
        const Geometry::Point2D &a = points_[tris_[t][0]], &c = points_[tris_[t][1]],
                                &d = points_[tris_[t][2]];
        const double det =
            (c[0] - a[0]) * (d[1] - a[1]) - (d[0] - a[0]) * (c[1] - a[1]);
        if (std::abs(det) < 1e-18) {
            b[0] = b[1] = b[2] = 1.0 / 3.0;
            return std::numeric_limits<double>::max();
        }
        b[1] = ((p[0] - a[0]) * (d[1] - a[1]) - (d[0] - a[0]) * (p[1] - a[1])) / det;
        b[2] = ((c[0] - a[0]) * (p[1] - a[1]) - (p[0] - a[0]) * (c[1] - a[1])) / det;
        b[0] = 1.0 - b[1] - b[2];
        return std::max({0.0, -b[0], -b[1], -b[2]});
    }

    const std::vector<Geometry::Point2D> &points_;
    const std::vector<std::array<size_t, 3>> &tris_;
    Geometry::Point2D lo_, hi_;
    size_t res_ = 1;
    std::vector<std::vector<size_t>> cells_;
};

/// The medial axis of a curved domain as a graph: branch vertices
/// (equidistant from >= 3 sides, or 2 for subdivision-inserted ones),
/// corner leaves, and the traced bisector chains between them (including
/// the corner spurs). A tree for a domain without holes (hence the name);
/// with holes, a connected simple graph with one independent cycle per
/// hole.
struct MedialTree {
    struct Vertex {
        Geometry::Point2D uv;
        std::vector<size_t> sides; ///< equidistant side set, sorted
        bool is_corner = false;    ///< tree leaf at a domain corner
        size_t corner = 0;         ///< corner index (side i to the next of its loop) when leaf
    };
    struct Edge {
        size_t a = 0, b = 0;           ///< vertex indices (spurs: b = corner)
        std::array<size_t, 2> sides{}; ///< the equidistant pair, sorted
        std::vector<Geometry::Point2D> polyline; ///< traced geometry from a to b
        double length = 0;             ///< arc length of the polyline
        double width = 0;              ///< mean clearance (distance value) along it
        bool spur = false;             ///< ends at a domain corner
    };
    std::vector<Vertex> vertices;
    std::vector<Edge> edges;
};

/// Settings for building a template.
struct MedialTemplateOptions {
    /// One manual edit of the skeleton: collapse or subdivide an interior
    /// skeleton edge, addressed by its equidistant side pair plus an
    /// occurrence index in deterministic tree order (the edges of that
    /// pair sorted by polyline midpoint, lexicographically).
    struct Edit {
        enum class Op { Collapse, Subdivide };
        Op op = Op::Collapse;
        std::array<int, 2> sides{0, 0}; ///< sorted equidistant pair
        int index = 0;                  ///< occurrence among that pair's edges
        double t = 0.5;                 ///< subdivide split position (arc fraction)
    };
    int depth = 2;
    bool euclidean = false;
    bool auto_simplify = true;
    double collapse_factor = 0.5;
    double subdivide_factor = 3.0;
    std::vector<Edit> edits;
    /// Receives informational messages (a manual edit that matches no
    /// skeleton edge and is skipped). Empty: silent.
    std::function<void(const std::string &)> log;

    /// How depths above 2 are produced.
    ///  - Dual: repeated dual refinement (elevateTemplate); new vertices at
    ///    face centroids, straight edges. Not available on domains with
    ///    holes.
    ///  - Lattice: subdivision of the depth-2 quads with positions by arc
    ///    length and Coons interpolation (refineTemplateLattice). The same
    ///    structure as Dual for the Bezier type; follows curved boundaries
    ///    and holes.
    ///  - DualOnLattice: the template of Dual — its vertices, edges and
    ///    faces in the same order, with the same kinds and regions — with
    ///    the vertex positions and edge paths of the Bezier-type Lattice
    ///    (adoptTemplateGeometry). For users of Dual who keep references
    ///    to template vertices by index. Where the lattice cannot be used
    ///    (it cannot be built, or one of its edges leaves the domain) the
    ///    positions of Dual stay, which is reported through `log`; on a
    ///    domain with holes that is an error instead.
    enum class Refinement { Dual, Lattice, DualOnLattice };
    Refinement refinement = Refinement::Dual;
    /// The template type (Lattice only; the types differ at odd depths).
    ///  - Bezier: the structure of the dual refinement.
    ///  - BSpline: the foot edges between two side quads ("side-edges")
    ///    remain columns of the template at every depth, so a periodic
    ///    side has the same columns at every depth.
    enum class Type { Bezier, BSpline };
    Type type = Type::Bezier;
};

/// The quad template at some depth. Faces are CCW vertex loops; every
/// depth-2 face is a quad, elevated depths contain one v-gon per interior
/// valence-v vertex of the previous depth.
struct MedialTemplate {
    struct Vertex {
        Geometry::Point2D uv;
        Geometry::Point3D world{0, 0, 0};
        enum class Kind { Corner, Foot, Skeleton, Elevated } kind = Kind::Elevated;
    };
    struct Edge {
        size_t a = 0, b = 0;
        enum class Kind { Boundary, Foot, Skeleton, Elevated } kind = Kind::Elevated;
        std::vector<Geometry::Point2D> polyline;  ///< domain geometry from a to b
        std::vector<Geometry::Point3D> world;     ///< the polyline lifted to the surface
        /// Skeleton edges only: the manual-edit key (equidistant pair +
        /// occurrence index, matching MedialTemplateOptions::Edit addressing).
        std::array<int, 2> skeleton_sides{-1, -1};
        int skeleton_index = -1;
        /// Boundary edges only: the side the edge lies on.
        int boundary_side = -1;
    };
    struct Face {
        std::vector<size_t> verts; ///< CCW loop
        /// Side-region provenance: which sides' territory this face belongs
        /// to (depth 2: corner quads to their two sides, side quads to
        /// their side; elevation: union over the parent vertex's faces).
        /// Drives the discrete side distances.
        std::vector<size_t> region;
    };
    std::vector<Vertex> vertices;
    std::vector<Edge> edges;
    std::vector<Face> faces;
    int depth = 2;
    size_t sides = 0;
    /// Number of holes of the domain: V - E + F = 1 - holes.
    size_t holes = 0;
};

/// Exact dominance cells of per-side affine (P1) fields on ONE triangle:
/// half-plane clipping of the lower envelope. values[i] holds field i's
/// three vertex values; returns (label, world polygon) for every nonempty
/// cell. Exposed for tests — a field can own an interior cell without
/// winning any vertex, which vertex-label marching cannot see.
std::vector<std::pair<size_t, std::vector<Geometry::Point2D>>>
medialCellsOnTriangle(const std::array<Geometry::Point2D, 3> &tri,
                      const std::vector<std::array<double, 3>> &values);

/// Extracts the medial-axis tree from the domain tessellation: on every
/// triangle the P1 fields are affine, so the dominance cells are computed
/// EXACTLY by half-plane clipping; the bisector cell edges, and the mesh
/// edges whose two triangles have different cells along them (a bisector
/// that runs along edges of the mesh), are stitched into chains and
/// assembled into the tree (with holes: the graph).
/// A cycle around a hole that consists of two parallel edges is subdivided,
/// so that the result is a simple graph. Returns nullopt with a reason for
/// unsupported topologies (e.g. a side's region splitting across a narrow
/// neck, a bisector loop without a branch point, or the Euclidean variant
/// on a domain with holes).
std::optional<MedialTree> extractMedialTree(const TemplateDomain &domain, bool euclidean,
                                            std::string *error);

/// Width-relative automatic simplification (collapse interior edges shorter
/// than collapse_factor x width, subdivide ones longer than
/// subdivide_factor x width) followed by the manual edits. Corner spurs are
/// never touched, and neither is an edge whose collapse would turn the
/// cycle around a hole into a double edge. Manual edits that match no edge
/// (or such an edge) are skipped and reported via log. The edges at a
/// collapsed edge become straight segments in a tree; in a structure with
/// cycles they keep their traced shape (a chord could cut through the
/// hole).
void simplifyMedialTree(MedialTree &tree, const MedialTemplateOptions &options);

/// The full pipeline: extract, simplify, build the depth-2 template, then
/// elevate to options.depth. Requires a curved domain with filled per-side
/// (s, h) fields and boundary polylines, and at least 3 sides (over all
/// loops).
std::optional<MedialTemplate> buildMedialTemplate(const TemplateDomain &domain,
                                                  const MedialTemplateOptions &options,
                                                  std::string *error);

/// The template of the given depth over a depth-2 template, by subdivision
/// of its quads: with m = depth / 2 (rounded down), a side has m + 1 rows of
/// vertices, row r at the fraction 2 r / depth of the way from the boundary
/// to the medial axis (along the foot edges, by arc length), and a corner
/// quad carries the (m + 1) x (m + 1) points with these fractions in both
/// directions. Vertices inside a quad are placed by the bilinear Coons
/// patch of its four edge curves, and the template edges run inside the
/// quads, so the result follows curved boundaries and holes.
/// At even depths the foot edges and the medial axis are edge paths of the
/// template and both types coincide. At odd depths there is a polygon
/// around every medial-axis vertex; the Bezier type has the structure of
/// the dual refinement (one column of vertices in the middle of each side
/// quad), in the B-spline type the side-edges remain columns (and a side
/// quad between two side-edges has no middle column).
/// LIMITATION: the Coons patch of a corner quad at a REFLEX corner (interior
/// angle above 180 degrees, e.g. the inner corner of an L or a corner of a
/// hole) folds next to the corner, so the points nearest to the corner can
/// fall outside the domain; in the cases tried this starts at depth 5.
/// buildMedialTemplate refuses a result with an edge outside the domain.
/// Only uv positions and edge polylines are set; `world` is left empty
/// (buildMedialTemplate lifts them). Returns nullopt with a reason if
/// @p depth2 is not a valid depth-2 template.
std::optional<MedialTemplate> refineTemplateLattice(const MedialTemplate &depth2, int depth,
                                                    MedialTemplateOptions::Type type,
                                                    std::string *error);

/// Gives @p tpl the geometry of @p source, a template of the same structure
/// with another numbering: the vertex positions (uv and world) and the edge
/// polylines, reversed where the edge runs the other way. Numbering, kinds
/// and regions of @p tpl stay. Meant for the dual refinement and the
/// Bezier-type lattice of the same depth-2 template.
/// The correspondence is found from a corner vertex, which has the same
/// position in both, and the side of the boundary edge leaving it, by
/// walking from face to face across the shared edges; it does not rely on
/// the orientation of the face loops. Returns false with a reason, and
/// leaves @p tpl as it was, if there is no corner vertex or the structures
/// (faces, edges, the kinds and sides of the edges) do not correspond.
bool adoptTemplateGeometry(MedialTemplate &tpl, const MedialTemplate &source,
                           std::string *error);

/// One dual refinement step (depth + 1). Exposed for tests. Purely
/// combinatorial with straight new edges: on a template of a domain with
/// holes the result is a valid complex whose vertices and edges may lie
/// inside a hole (which is why buildMedialTemplate refuses it there).
MedialTemplate elevateTemplate(const MedialTemplate &tpl);

/// The raw extracted medial axis (pre-simplification, corner spurs
/// included) as display polylines lifted to the surface — the Domain
/// Inspector's "initial medial axis" underlay.
struct MedialAxisDisplay {
    struct Edge {
        std::vector<Geometry::Point2D> polyline;
        std::vector<Geometry::Point3D> world;
        bool spur = false;
    };
    std::vector<Edge> edges;
};
std::optional<MedialAxisDisplay> buildMedialAxisDisplay(const TemplateDomain &domain,
                                                        bool euclidean,
                                                        std::string *error);

/// Discrete "distances" of every template vertex from every side — the
/// multi-sided analogue of a Bézier control point's row index. distance[i][v]
/// counts template edges from side i's boundary, propagated only through
/// side i's face region (up to and including the skeleton); -1 = infinite
/// (the vertex lies beyond the medial skeleton as seen from side i).
std::vector<std::vector<int>> templateSideDistances(const MedialTemplate &tpl);

// --- Control-net structure and blending functions ----------------------------
//
// A template of depth D is a control net: along every side its vertices
// form L = D / 2 + 1 (rounded down) rows, row 0 on the boundary and each
// further row one edge deeper, with the same number of columns in every row
// (on a side with corners the first and last columns lie on the two adjacent
// sides). A vertex generally belongs to the grids of several sides.

/// The rows and columns of a template, per side.
struct TemplateLayers {
    /// rows[side][row][column]: the template vertex. Columns are in the
    /// order of increasing s; on a periodic side column 0 is the one with
    /// the smallest s.
    std::vector<std::vector<std::vector<size_t>>> rows;
    struct Entry {
        size_t side = 0;
        int row = 0, col = 0;
    };
    /// Per vertex: every (side, row, column) it has.
    std::vector<std::vector<Entry>> entries;
    /// Per vertex: its smallest row over all sides. Vertices of layer 0 and
    /// 1 are EXTERIOR (they carry the boundary curves and the cross
    /// derivatives, one control point per side they are exterior for), the
    /// others INTERIOR.
    std::vector<int> layer;
};
/// Finds the rows and columns of a template (of either refinement) from
/// its discrete side distances and its edges. Fails with a reason if the
/// template is not such a grid along some side.
std::optional<TemplateLayers> templateLayers(const MedialTemplate &tpl,
                                             const TemplateDomain &domain,
                                             std::string *error);

struct TemplateBlendOptions {
    /// Bezier: Bernstein polynomials along the sides (degree = columns - 1),
    /// after Vaitkus et al. 2024. BSpline: cubic B-splines along the sides
    /// with knots taken from the template, after Vaitkus et al. 2025; needed
    /// for periodic sides.
    MedialTemplateOptions::Type type = MedialTemplateOptions::Type::Bezier;
    /// B-spline type: reparameterize h per vertex so that the Bernstein
    /// polynomial of its row has its maximum at the vertex (2025, App. D).
    /// Applied to the interior rows (2 and deeper) only: rows 0 and 1 keep
    /// h, so the exterior functions are GBS blends of cross-degree `depth`.
    bool reparameterize_h = true;
    /// The weights mu of the columns of a side with corners (they remove
    /// the side's contribution on its two neighbours):
    ///  - Corner: alpha for the first two columns, beta for the last two,
    ///    1 between;
    ///  - BaseRefined: the weights [alpha, alpha, beta, beta] of the cubic
    ///    Bezier base of the side, refined to its columns — by knot
    ///    insertion (B-spline type) or by degree elevation (Bezier type) —
    ///    so that the columns add up to what the four of the base would,
    ///    whatever their number;
    ///  - Default: Corner for the Bezier type (2024), BaseRefined for the
    ///    B-spline type (2025).
    /// With Corner the columns of a row add up to more than those of the
    /// base inside a side with more than four columns; where the sum of all
    /// exterior functions thereby exceeds 1, the interior functions, which
    /// share out what is missing from 1, are negative. For the template's
    /// own rows 0 and 1 (cross-degree = depth) the excess is small (about
    /// 1% in the tests); it matters for the GBS exterior of a Hybrid patch
    /// over ribbons with many columns.
    enum class Mu { Default, Corner, BaseRefined };
    Mu mu = Mu::Default;
    /// Whether the interior rows (2 and deeper) carry mu as well. They
    /// vanish to first order on the neighbouring sides without it (their
    /// columns start at 2), so the boundary behaviour does not depend on it.
    bool interior_mu = true;
};

/// The blending functions of a template, sampled at the vertices of the
/// domain mesh. The per-side function of column j and row k of side i is
///     sigma_ijk = mu_ij * N_j(s_i) * B^D_k(h_i),
/// with D the depth, B the Bernstein polynomials, N_j the basis along the
/// side (see TemplateBlendOptions) and mu the rational weights that remove
/// the side's contribution on its two neighbours (1 on a periodic side).
/// On a side the patch therefore has the boundary curve sum_j N_j(s) E_j0
/// and the cross derivative D * sum_j N_j(s) (E_j1 - E_j0) with respect
/// to h.
///  - B-spline type, side with corners: cubic and clamped, the interior
///    knots being the s of the columns 2 .. last - 2 of row 0.
///  - B-spline type, periodic side: cubic and periodic, one knot per
///    column at its s (the basis function of column j centred on knot j).
///  - Bezier type: Bernstein polynomials of degree columns - 1.
/// mu is built from alpha = h_prev^2 / (h_prev^2 + h_i^2) and beta, likewise
/// with the next side, by the rule of TemplateBlendOptions::mu.
/// The patch they define, with exterior control points E and interior
/// control points C, is
///     S = sum E_ijk exterior_ijk + (1 - exterior_sum) / interior_sum
///         * sum C_l interior_l,
/// i.e. the interior functions share out the weight deficiency of the
/// exterior ones. Needs depth 4 or more (below that there is no interior
/// vertex).
struct TemplateBlendFunctions {
    /// Per side: the knots along s. B-spline type: the full clamped knot
    /// vector, or for a periodic side one knot per column plus the one
    /// closing the period. Empty for the Bezier type.
    std::vector<std::vector<double>> knots;
    /// exterior[side][row 0 or 1][column][domain vertex] = sigma.
    std::vector<std::vector<std::vector<std::vector<double>>>> exterior;
    /// interior[template vertex][domain vertex]: the mean of sigma over the
    /// vertex's entries of smallest row; empty for exterior vertices.
    std::vector<std::vector<double>> interior;
    /// Their sums per domain vertex.
    std::vector<double> exterior_sum, interior_sum;

    /// What the functions were built with (for templateSideBasis and the
    /// fit of the exterior control points).
    MedialTemplateOptions::Type type = MedialTemplateOptions::Type::Bezier;
    int depth = 0;
    std::vector<char> periodic; ///< per side
    /// The weights as resolved (never Default), and whether the interior
    /// rows carry them.
    TemplateBlendOptions::Mu mu = TemplateBlendOptions::Mu::Corner;
    bool interior_mu = true;
};
/// The basis functions N_j along a side at s (one value per column), as
/// used by the blending functions.
std::vector<double> templateSideBasis(const TemplateBlendFunctions &blends, size_t side,
                                      double s);
std::optional<TemplateBlendFunctions>
templateBlendFunctions(const MedialTemplate &tpl, const TemplateLayers &layers,
                       const TemplateDomain &domain, const TemplateBlendOptions &options,
                       std::string *error);

// --- Control points and the patch ---------------------------------------------

/// The boundary data of the sides, as functions of the side parameter s in
/// [0, 1] (periodic sides: any s, taken mod 1): the boundary curve, and the
/// cross derivative the patch is to have there, i.e. its derivative with
/// respect to the side's h at h = 0. SurfGBS::template_boundary gives those
/// of its ribbons.
struct TemplateBoundary {
    std::function<Geometry::Point3D(size_t side, double s)> point;
    std::function<Geometry::Vector3D(size_t side, double s)> cross;
};

/// The control points of a template patch.
struct TemplateControlPoints {
    /// exterior[side][row 0 or 1][column]. A vertex that is exterior for
    /// two sides (near a corner) has one control point per side.
    std::vector<std::vector<Geometry::PointVector>> exterior;
    /// interior[template vertex]; not used for exterior vertices.
    Geometry::PointVector interior;
};

/// How well the exterior control points reproduce the boundary data, per
/// side: the largest deviation from the curve, the largest deviation of the
/// cross derivative, and the largest cross derivative (for comparison).
struct TemplateExteriorFit {
    std::vector<double> position_error, cross_error, cross_size;
};

/// Sets the exterior control points by least-squares approximation of the
/// boundary curves (row 0) and of the cross derivatives (row 1) in the
/// basis of each side (2025, Section 6.1). The two ends of a side with
/// corners are interpolated. Data that the basis can represent is
/// reproduced: Bezier boundaries of a degree up to columns - 1 by the
/// Bezier type (degree elevation). Sizes @p cps and zeroes its interior.
bool fitTemplateExterior(const TemplateLayers &layers, const TemplateBlendFunctions &blends,
                         const TemplateBoundary &boundary, TemplateControlPoints &cps,
                         TemplateExteriorFit *report, std::string *error);

struct TemplateInteriorOptions {
    /// Power of the Laplacian: 1 harmonic, 2 biharmonic, 3 triharmonic (the
    /// paper's recommendation).
    int order = 3;
    /// Compute the weights with every interior vertex at the maximum of its
    /// blending function; else at its position in the template.
    bool at_maxima = true;
    /// Interior control points that are given (template vertex, position):
    /// they are fixed data of the smoothing, like the exterior ones, and the
    /// other interior control points follow. Entries of vertices that are
    /// not interior (or do not exist) are ignored; of two entries for one
    /// vertex the later counts.
    std::vector<std::pair<size_t, Geometry::Point3D>> fixed;
};
/// Sets the interior control points by smoothing the control net with the
/// exterior ones fixed (2025, Section 6.2): L^order x = 0 in the rows of
/// the interior vertices, where row v of L is x_v - sum_u w_u x_u with the
/// mean value coordinates w of the vertex in the polygon of the vertices
/// of its faces. A vertex that is exterior for two sides is fixed at the
/// mean of its two control points; boundary vertices have no row in L.
/// The weights reproduce linear functions: if the exterior control points
/// are an affine image of the positions the weights are computed at, so are
/// the interior ones (with at_maxima those positions are the maxima for
/// the interior vertices). A vertex whose polygon is degenerate falls back
/// to equal weights of its edge neighbours, which gives that up locally.
bool placeTemplateInterior(const MedialTemplate &tpl, const TemplateLayers &layers,
                           const TemplateBlendFunctions &blends, const TemplateDomain &domain,
                           const TemplateInteriorOptions &options, TemplateControlPoints &cps,
                           std::string *error);

/// Sets all control points of a Bezier-type template by progressive depth
/// elevation (Vaitkus et al. 2024, Section 6.1). At every depth from 3 to
/// that of @p tpl the two outer rows come from the boundary data (as in
/// fitTemplateExterior), and the interior control points of depth D + 1
/// from the control points of depth D by the degree elevation rule of
/// Bezier surfaces, applied per side in the side's columns and rows,
///     C'_jk = a b C_(j-1)(k-1) + (1 - a) b C_j(k-1) + a (1 - b) C_(j-1)k
///             + (1 - a)(1 - b) C_jk,   a = j / (columns - 1), b = k / (D + 1)
/// (columns: those of depth D + 1), averaged over the sides the vertex has
/// its smallest row for. A vertex of the medial axis at an even depth has a
/// polygon in its place at the odd depth before: it gets the mean of that
/// polygon's centroid and of its own control point two depths before.
/// The elevation is exact where the control net is a tensor-product one;
/// it does not preserve the surface in general and tends to flatten the
/// interior with growing depth (as the paper notes).
/// @p tpl and @p layers must be those of
/// refineTemplateLattice(depth2, depth, Bezier); sides must not be periodic.
bool elevateTemplateControlPoints(const MedialTemplate &depth2, const MedialTemplate &tpl,
                                  const TemplateLayers &layers, const TemplateDomain &domain,
                                  const TemplateBoundary &boundary, TemplateControlPoints &cps,
                                  std::string *error);

/// Moves the interior control points so that the patch approximates a guide
/// surface, given by one point per vertex of the domain mesh (2025, Section
/// 6.3): minimizes the mean squared deviation from the guide plus
/// @p regularization times the mean squared displacement of the interior
/// control points from their current positions. The exterior control points
/// stay as they are. Both terms are means, so the weight does not depend on
/// the density of the mesh; the paper's equal weighting of the two SUMS is
/// the value (interior control points) / (mesh vertices), typically 0.01
/// to 0.05, and 1 keeps the control points close to where they are.
/// Without regularization the fit can be singular (more control points
/// than the mesh resolves). @p fixed, if given, has one flag per template
/// vertex: the interior control points flagged in it stay as they are too.
bool fitTemplateInteriorToGuide(const TemplateLayers &layers,
                                const TemplateBlendFunctions &blends,
                                const Geometry::PointVector &guide, double regularization,
                                TemplateControlPoints &cps, std::string *error,
                                const std::vector<char> *fixed = nullptr);

/// The exterior part of a patch at the vertices of the domain mesh: the sum
/// of its exterior control points times their blending functions, and the
/// sum of those functions. What is missing from 1 in `sum` is the weight
/// deficiency that the interior functions share out.
struct TemplateExteriorPart {
    Geometry::PointVector points;
    std::vector<double> sum;
};
/// The exterior part of the template patch itself.
TemplateExteriorPart templateExteriorPart(const TemplateLayers &layers,
                                          const TemplateBlendFunctions &blends,
                                          const TemplateControlPoints &cps);

/// The patch with a given exterior part and the template's interior:
///     S = exterior.points + (1 - exterior.sum) / interior_sum * sum C interior.
/// With the exterior part of a GBS patch of the same domain whose
/// cross-degree is the depth of the template (SurfGBS::gbs_exterior_part)
/// this is the HYBRID GBS patch (Vaitkus et al. 2025, Section 7.1): it
/// interpolates the input ribbons like the GBS patch, and its interior is
/// controlled by the template's interior control points. @p interior has
/// one point per template vertex (those of exterior vertices are not
/// used). Empty if the arguments do not belong together.
Geometry::PointVector evaluateHybridPatch(const TemplateBlendFunctions &blends,
                                          const Geometry::PointVector &interior,
                                          const TemplateExteriorPart &exterior);
/// fitTemplateInteriorToGuide for a patch with a given exterior part.
bool fitHybridInteriorToGuide(const TemplateBlendFunctions &blends,
                              const TemplateExteriorPart &exterior,
                              const Geometry::PointVector &guide, double regularization,
                              Geometry::PointVector &interior, std::string *error,
                              const std::vector<char> *fixed = nullptr);

/// The template patch at the vertices of the domain mesh:
///     S = sum E exterior + (1 - exterior_sum) / interior_sum * sum C interior.
/// Empty if the arguments do not belong together.
Geometry::PointVector evaluateTemplatePatch(const TemplateLayers &layers,
                                            const TemplateBlendFunctions &blends,
                                            const TemplateControlPoints &cps);

// --- Catmull-Clark subdivision of the control net ------------------------------

/// Catmull-Clark subdivision of a template's control net, with one control
/// point per template vertex (src/TemplateSubdivision.cpp). In the interior
/// the standard smooth rules apply; a side evolves as the uniform cubic
/// B-spline of its row-0 polygon — between two corners with the corners
/// interpolated and natural ends (vanishing second derivative), closed on a
/// periodic side — and the tangent plane along it comes from row 1 - row 0.
struct TemplateSubdivisionOptions {
    /// Rounds of subdivision; 0: as many as keep the number of quads within
    /// `max_quads`, at least two and at most six.
    int rounds = 0;
    size_t max_quads = 25000;
    /// The smoothing of rows >= 2 (TemplateInteriorOptions::order), and the
    /// control points of such rows that are given (kept fixed).
    int smoothing_order = 3;
    std::vector<std::pair<size_t, Geometry::Point3D>> fixed;
};
struct TemplateSubdivision {
    Geometry::PointVector points;             ///< the refined mesh
    std::vector<std::array<size_t, 4>> quads; ///< in the direction of the template's faces
    /// Per side: its boundary vertices in `points`, in the order of the
    /// row-0 columns (closed, without repetition, on a periodic side).
    std::vector<std::vector<size_t>> side_points;
    int rounds = 0;
};
/// The control net for the subdivision: row 0 of every side fitted to its
/// boundary curve as the cubic B-spline that the subdivision makes of it
/// (corners exact), row 1 from row 0 along the cross
/// derivative at half the distance between rows 0 and 2, the rows from 2 by
/// placeTemplateInterior. Needs three rows on every side, i.e. a template
/// of depth 5 or more; @p blends are those of the template (their type
/// does not matter to the result beyond the smoothing weights).
bool fitSubdivisionNet(const MedialTemplate &tpl, const TemplateLayers &layers,
                       const TemplateBlendFunctions &blends, const TemplateDomain &domain,
                       const TemplateBoundary &boundary,
                       const TemplateSubdivisionOptions &options, Geometry::PointVector &net,
                       std::string *error);
/// Subdivides the control net @p net (one point per template vertex).
bool subdivideTemplateNet(const MedialTemplate &tpl, const TemplateLayers &layers,
                          const TemplateDomain &domain, const Geometry::PointVector &net,
                          const TemplateSubdivisionOptions &options,
                          TemplateSubdivision &out, std::string *error);
/// The largest distance of a boundary vertex of the refined mesh from the
/// boundary curve of its side (sampled as a polyline).
double subdivisionBoundaryError(const TemplateSubdivision &subdivision,
                                const TemplateBoundary &boundary,
                                size_t samples_per_side = 400);

} // namespace libcdgbs
