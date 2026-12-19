// Regression test: the free-form deformation of the local parameters
// (InputParams::deform_centers, SurfGBS::compute_deformed_parameters).
//
// The test patch is a square [0, 10]^2 of four ribbons with two layers;
// side 0 is a cubic B-spline with two interior knots (so the library
// deforms it by default), the others are cubic Bezier ribbons.
//
// Checked: that the deformed parameters are the closed form of the map;
// that centres equal to the defaults change nothing; that a moved centre
// deforms s and h of its side only, keeps the boundary of the patch, and
// reaches the blends, the template domain and the biharmonic surface; that
// a centre replaces the default of its side; that centres which do not
// match the sides are ignored; and that a side of a periodic loop (the hole
// of an example file) is deformed in h alone, the same for every s.

#include "libcdgbs/MedialTemplate.hpp"
#include "libcdgbs/SurfGBS.hpp"

#include <sstream>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <iostream>
#include <string>
#include <vector>

namespace {

using libcdgbs::Mesh;
using libcdgbs::SurfGBS;
using Centers = std::vector<std::vector<std::array<double, 2>>>;

int failures = 0;

void check(bool ok, const std::string& what) {
    if (!ok) {
        ++failures;
        std::cerr << "FAILED: " << what << std::endl;
    }
}

void checkBelow(double value, double bound, const std::string& what) {
    if (!(value <= bound)) {
        ++failures;
        std::cerr << "FAILED: " << what << ": " << value << " > " << bound << std::endl;
    }
}

SurfGBS::Ribbon straightRibbon(double x0, double y0, double x1, double y1) {
    const double dx = x1 - x0, dy = y1 - y0;
    const double len = std::sqrt(dx * dx + dy * dy);
    const double nx = -dy / len, ny = dx / len;
    const double lift[4] = {0.0, 0.4, -0.2, 0.3};
    Geometry::PointVector cpts;
    for (size_t c = 0; c < 4; ++c) {
        const double u = double(c) / 3.0;
        cpts.push_back({x0 + u * dx, y0 + u * dy, 0.0});
        cpts.push_back({x0 + u * dx + 0.3 * nx, y0 + u * dy + 0.3 * ny, lift[c]});
    }
    return SurfGBS::Ribbon(3, 1, Geometry::DoubleVector{0, 0, 0, 0, 1, 1, 1, 1},
                           Geometry::DoubleVector{0, 0, 1, 1}, cpts);
}

// Side 0: a cubic B-spline with interior knots 0.3 and 0.7 along y = 0.
SurfGBS::Ribbon splineSide() {
    const Geometry::DoubleVector knots{0, 0, 0, 0, 0.3, 0.7, 1, 1, 1, 1};
    const double lift[6] = {0.0, 0.5, -0.4, 0.6, -0.2, 0.1};
    Geometry::PointVector cpts;
    for (size_t c = 0; c < 6; ++c) {
        const double g = (knots[c + 1] + knots[c + 2] + knots[c + 3]) / 3.0;
        cpts.push_back({10.0 * g, 0.0, 0.0});
        cpts.push_back({10.0 * g, 0.3, lift[c]});
    }
    return SurfGBS::Ribbon(3, 1, knots, Geometry::DoubleVector{0, 0, 1, 1}, cpts);
}

struct Built {
    SurfGBS surf;
    Mesh mesh, biharmonic;
    libcdgbs::TemplateDomain domain;
    bool ok = false;
};

void build(Built& b, const Centers& centers, double deform_value = 0.0) {
    SurfGBS::InputParams params;
    params.target_length = 0.5;
    params.deform_value = deform_value;
    // (The check of the blends below uses the corner weights, which are 1
    // on the middle columns.)
    params.base_refined_mu = false;
    params.deform_centers = centers;
    const std::vector<std::vector<SurfGBS::Ribbon>> loops{
        {splineSide(), straightRibbon(10, 0, 10, 10), straightRibbon(10, 10, 0, 10),
         straightRibbon(0, 10, 0, 0)}};
    b.ok = b.surf.load_ribbons(loops, params) && b.surf.compute_domain_boundary() &&
           b.surf.compute_domain_mesh() && b.surf.compute_local_parameters() &&
           b.surf.compute_blend_functions() && b.surf.evaluate_mesh(b.mesh) &&
           b.surf.evaluate_mesh(b.biharmonic, true, SurfGBS::BIHARMONIC) &&
           b.surf.template_domain(b.domain);
}

struct Difference {
    double boundary = 0.0, interior = 0.0;
};
Difference difference(const Built& a, const Mesh& ma, const Mesh& mb) {
    Difference out;
    if (ma.n_vertices() != mb.n_vertices()) {
        out.boundary = out.interior = 1e30;
        return out;
    }
    for (const auto v : ma.vertices()) {
        bool on_boundary = false;
        for (size_t side = 0; side < 4; ++side) {
            on_boundary = on_boundary || a.surf.h_coords[size_t(v.idx())][0][side] < 1e-9;
        }
        const double d = (ma.point(v) - mb.point(mb.vertex_handle(v.idx()))).norm();
        (on_boundary ? out.boundary : out.interior) =
            std::max(on_boundary ? out.boundary : out.interior, d);
    }
    return out;
}

void testDeformation() {
    Built plain;
    build(plain, {});
    check(plain.ok, "default: built");
    if (!plain.ok) {
        return;
    }
    const size_t nv = plain.surf.meshDomain.n_vertices();
    // The default: the multi-span side 0 with the centre (1/2, deform_value
    // = 0), the Bezier sides not deformed.
    check(plain.surf.side_deformed[0][0] && !plain.surf.side_deformed[0][1] &&
              !plain.surf.side_deformed[0][2] && !plain.surf.side_deformed[0][3],
          "default: only the multi-span side is deformed");
    double closed = 0.0, s_moved = 0.0, h_moved = 0.0;
    for (size_t v = 0; v < nv; ++v) {
        const double s = plain.surf.s_coords[v][0][0], h = plain.surf.h_coords[v][0][0];
        const auto d = SurfGBS::deform_parameters({0.5, 0.0}, s, h);
        closed = std::max(closed, std::abs(plain.surf.h_coords_deformed[v][0][0] - d[1]));
        s_moved = std::max(s_moved, std::abs(plain.surf.s_coords_deformed[v][0][0] - s));
        h_moved = std::max(h_moved, std::abs(plain.surf.h_coords_deformed[v][0][0] - h));
    }
    checkBelow(closed, 1e-13, "default: h is the closed form of the map");
    checkBelow(s_moved, 0.0, "default: s is not touched");
    check(h_moved > 0.05, "default: h is deformed");

    // The defaults given as centres change nothing at all.
    {
        Built same;
        build(same, {{{0.5, 0.0}, {0.5, 0.5}, {0.5, 0.5}, {0.5, 0.5}}});
        check(same.ok, "defaults as centres: built");
        if (same.ok) {
            const Difference d = difference(plain, plain.mesh, same.mesh);
            checkBelow(std::max(d.boundary, d.interior), 0.0, "defaults as centres: same surface");
            check(!same.surf.side_deformed[0][1], "defaults as centres: identity not deformed");
        }
    }

    // Moved centres: side 0 in s and h, the single-span side 2 in s only.
    {
        const std::array<double, 2> c0{0.8, 0.3}, c2{0.25, 0.5};
        Built moved;
        build(moved, {{c0, {0.5, 0.5}, c2, {0.5, 0.5}}});
        check(moved.ok, "moved centres: built");
        if (!moved.ok) {
            return;
        }
        check(moved.surf.side_deformed[0][0] && !moved.surf.side_deformed[0][1] &&
                  moved.surf.side_deformed[0][2] && !moved.surf.side_deformed[0][3],
              "moved centres: the sides with a moved centre are deformed");
        double worst = 0.0, raw = 0.0, blend_s = 0.0, shift = 0.0, others = 0.0, domain = 0.0;
        for (size_t v = 0; v < nv; ++v) {
            for (size_t side : {size_t(0), size_t(2)}) {
                const double s = moved.surf.s_coords[v][0][side];
                const double h = moved.surf.h_coords[v][0][side];
                const auto d = SurfGBS::deform_parameters(side == 0 ? c0 : c2, s, h);
                worst = std::max({worst, std::abs(moved.surf.s_coords_deformed[v][0][side] - d[0]),
                                  std::abs(moved.surf.h_coords_deformed[v][0][side] - d[1])});
                blend_s = std::max(blend_s, std::abs(moved.surf.blend_s(v, 0, side) - d[0]));
                shift = std::max(shift, std::abs(d[0] - s));
                domain = std::max({domain, std::abs(moved.domain.s[side][v] - d[0]),
                                   std::abs(moved.domain.h[side][v] - d[1])});
            }
            for (size_t side : {size_t(1), size_t(3)}) {
                others = std::max({others,
                                   std::abs(moved.surf.s_coords_deformed[v][0][side] -
                                            moved.surf.s_coords[v][0][side]),
                                   std::abs(moved.surf.h_coords_deformed[v][0][side] -
                                            moved.surf.h_coords[v][0][side]),
                                   std::abs(moved.surf.blend_s(v, 0, side) -
                                            moved.surf.s_coords[v][0][side])});
            }
            // The solved parameters themselves are those of the default.
            for (size_t side = 0; side < 4; ++side) {
                raw = std::max({raw,
                                std::abs(moved.surf.s_coords[v][0][side] -
                                         plain.surf.s_coords[v][0][side]),
                                std::abs(moved.surf.h_coords[v][0][side] -
                                         plain.surf.h_coords[v][0][side])});
            }
        }
        checkBelow(worst, 1e-13, "moved centres: s and h are the closed form of the map");
        checkBelow(blend_s, 1e-13, "moved centres: the blends' s is the deformed one");
        checkBelow(domain, 1e-13, "moved centres: the template domain has the deformed s and h");
        checkBelow(others, 0.0, "moved centres: the other sides are untouched");
        checkBelow(raw, 0.0, "moved centres: the solved parameters are unchanged");
        check(shift > 0.02, "moved centres: s is shifted");

        // The map keeps the edges of the square: the patch keeps its
        // boundary, and its interior follows.
        const Difference gbs = difference(plain, plain.mesh, moved.mesh);
        checkBelow(gbs.boundary, 1e-12, "moved centres: the boundary of the GBS patch stays");
        check(gbs.interior > 1e-3, "moved centres: the GBS patch follows");
        const Difference bih = difference(plain, plain.biharmonic, moved.biharmonic);
        checkBelow(bih.boundary, 1e-12, "moved centres: the boundary of the biharmonic patch stays");
        check(bih.interior > 1e-4, "moved centres: the biharmonic patch follows");
        // The blend functions are evaluated at the deformed parameters: row
        // sums of side 0 are the Bernstein polynomials of the deformed h.
        double rows = 0.0;
        for (size_t v = 0; v < nv; ++v) {
            const double h =
                std::min(1.0, std::max(0.0, moved.surf.h_coords_deformed[v][0][0]));
            // (Away from the neighbouring sides, where the weights are 1.)
            if (moved.surf.h_coords[v][0][1] < 0.3 || moved.surf.h_coords[v][0][3] < 0.3) {
                continue;
            }
            const auto& bf = moved.surf.blend_functions[v][0][0];
            double row0 = 0.0, middle = 0.0;
            for (size_t col = 2; col + 2 < bf[0].size(); ++col) {
                row0 += bf[0][col];
            }
            const double s = std::min(1.0, std::max(0.0, moved.surf.blend_s(v, 0, 0)));
            const Geometry::BSBasis basis(3, Geometry::DoubleVector{0, 0, 0, 0, 0.3, 0.7, 1, 1, 1, 1});
            const size_t span = basis.findSpan(s);
            Geometry::DoubleVector values;
            basis.basisFunctions(span, s, values);
            for (size_t k = 0; k <= 3; ++k) {
                const size_t col = span - 3 + k;
                if (col >= 2 && col + 2 < 6) {
                    middle += values[k];
                }
            }
            rows = std::max(rows, std::abs(row0 - middle * std::pow(1.0 - h, 3)));
        }
        checkBelow(rows, 1e-12, "moved centres: blends at the deformed s and h");
    }

    // A centre that moves s alone (side 2, single span): the biharmonic
    // surface, whose boundary condition reads the gradient of s, follows.
    {
        Built shifted;
        build(shifted, {{{0.5, 0.0}, {0.5, 0.5}, {0.2, 0.5}, {0.5, 0.5}}});
        check(shifted.ok, "s alone: built");
        if (shifted.ok) {
            const Difference bih = difference(plain, plain.biharmonic, shifted.biharmonic);
            checkBelow(bih.boundary, 1e-12, "s alone: the boundary of the biharmonic patch stays");
            check(bih.interior > 1e-6, "s alone: the biharmonic patch follows");
            const Difference gbs = difference(plain, plain.mesh, shifted.mesh);
            check(gbs.interior > 1e-6, "s alone: the GBS patch follows");
        }
    }

    // A given centre replaces the default of its side.
    {
        Built identity;
        build(identity, {{{0.5, 0.5}, {0.5, 0.5}, {0.5, 0.5}, {0.5, 0.5}}});
        check(identity.ok, "identity centres: built");
        if (identity.ok) {
            double worst = 0.0;
            for (size_t v = 0; v < nv; ++v) {
                worst = std::max(worst, std::abs(identity.surf.h_coords_deformed[v][0][0] -
                                                 identity.surf.h_coords[v][0][0]));
            }
            checkBelow(worst, 1e-14, "identity centres: the default deformation is replaced");
        }
        // The same as deform_value = 1/2 without centres.
        Built half;
        build(half, {}, 0.5);
        if (identity.ok && half.ok) {
            const Difference d = difference(identity, identity.mesh, half.mesh);
            checkBelow(std::max(d.boundary, d.interior), 0.0,
                       "identity centres: as deform_value = 1/2");
        }
    }

    // Centres out of range are clamped; centres that do not match the sides
    // are ignored.
    {
        Built clamped, limit;
        build(clamped, {{{1.7, -0.4}, {0.5, 0.5}, {0.5, 0.5}, {0.5, 0.5}}});
        build(limit, {{{1.0, -0.25}, {0.5, 0.5}, {0.5, 0.5}, {0.5, 0.5}}});
        check(clamped.ok && limit.ok, "clamped centres: built");
        if (clamped.ok && limit.ok) {
            const Difference d = difference(clamped, clamped.mesh, limit.mesh);
            checkBelow(std::max(d.boundary, d.interior), 0.0, "centres are clamped to [0, 1] x [-1/4, 1]");
            // Monotone at the limits: s' does not decrease along s.
            double folds = 0.0;
            for (int i = 0; i < 50; ++i) {
                for (int j = 0; j <= 50; ++j) {
                    const double h = j / 50.0;
                    folds = std::max(folds, SurfGBS::deform_parameters({1.0, 0.0}, i / 50.0, h)[0] -
                                                SurfGBS::deform_parameters({1.0, 0.0}, (i + 1) / 50.0, h)[0]);
                    folds = std::max(folds, SurfGBS::deform_parameters({0.0, 0.0}, h, i / 50.0)[1] -
                                                SurfGBS::deform_parameters({0.0, 0.0}, h, (i + 1) / 50.0)[1]);
                    // The lowest y, with either extreme of x.
                    for (const double x : {0.0, 0.5, 1.0}) {
                        folds = std::max(folds, SurfGBS::deform_parameters({x, -0.25}, h, i / 50.0)[1] -
                                                    SurfGBS::deform_parameters({x, -0.25}, h, (i + 1) / 50.0)[1]);
                        folds = std::max(folds, SurfGBS::deform_parameters({x, -0.25}, i / 50.0, h)[0] -
                                                    SurfGBS::deform_parameters({x, -0.25}, (i + 1) / 50.0, h)[0]);
                    }
                }
            }
            checkBelow(folds, 0.0, "the map is monotone for centres in [0, 1] x [-1/4, 1]");
            // h at y = -1/4: a quarter of the speed in the middle of the side, never below 0.
            const double slow = SurfGBS::deform_parameters({0.5, -0.25}, 0.5, 1e-6)[1];
            check(std::abs(slow / 1e-6 - 0.25) < 1e-5, "y = -1/4: h leaves the middle of the side at a quarter of its speed");
        }
        Built wrong;
        build(wrong, {{{0.9, 0.9}, {0.1, 0.1}}});
        check(wrong.ok, "mismatched centres: built");
        if (wrong.ok) {
            const Difference d = difference(plain, plain.mesh, wrong.mesh);
            checkBelow(std::max(d.boundary, d.interior), 0.0, "mismatched centres are ignored");
        }
    }
}

// A periodic loop: the hole of VShape_hole.mgbs, one closed ribbon.
void testPeriodic() {
    struct Hole {
        SurfGBS surf;
        Mesh mesh, biharmonic;
        bool ok = false;
    };
    const auto build = [](Hole& b, const Centers& centers, double deform_value) {
        SurfGBS::InputParams params;
        params.deform_value = deform_value;
        params.deform_centers = centers;
        b.ok = b.surf.readMGBS("../examples/VShape_hole.mgbs", params) && b.surf.compute_domain_boundary() &&
               b.surf.compute_domain_mesh() && b.surf.compute_local_parameters() &&
               b.surf.compute_blend_functions() && b.surf.evaluate_mesh(b.mesh) &&
               b.surf.evaluate_mesh(b.biharmonic, true, SurfGBS::BIHARMONIC);
    };
    // Nothing deformed: every centre the identity.
    const Centers identity{{{0.5, 0.5}, {0.5, 0.5}, {0.5, 0.5}, {0.5, 0.5}, {0.5, 0.5}, {0.5, 0.5}}, {{0.5, 0.5}}};
    Hole plain;
    build(plain, identity, 0.0);
    check(plain.ok, "periodic: built");
    if (!plain.ok) { return; }
    check(plain.surf.num_loops == 2 && plain.surf.num_sides[1] == 1 && plain.surf.periodic[1] && !plain.surf.periodic[0],
          "periodic: the hole is one closed side");
    {
        double moved = 0.0;
        for (size_t v = 0; v < plain.surf.meshDomain.n_vertices(); ++v) {
            moved = std::max(moved, std::abs(plain.surf.h_coords_deformed[v][1][0] - plain.surf.h_coords[v][1][0]));
        }
        checkBelow(moved, 0.0, "periodic: the identity deforms nothing");
    }
    const size_t nv = plain.surf.meshDomain.n_vertices();

    for (const double y : {-0.25, 0.0, 0.2, 1.0}) {
        const std::string name = "periodic, y = " + std::to_string(y);
        Centers centers = identity;
        centers[1][0] = {0.5, y};
        Hole moved;
        build(moved, centers, 0.0);
        check(moved.ok, name + ": built");
        if (!moved.ok) { continue; }
        check(moved.surf.side_deformed[1][0] && !moved.surf.side_s_deformed[1][0], name + ": the hole is deformed, in h alone");
        double closed = 0.0, s_moved = 0.0, others = 0.0, raw = 0.0, on_hole = 0.0, changed = 0.0, outside = 0.0;
        for (size_t v = 0; v < nv; ++v) {
            const double s = moved.surf.s_coords[v][1][0], h = moved.surf.h_coords[v][1][0];
            const double d = moved.surf.h_coords_deformed[v][1][0];
            closed = std::max(closed, std::abs(d - (h + (y - 0.5) * h * (1 - h))));
            closed = std::max(closed, std::abs(d - SurfGBS::deform_periodic(y, h)));
            s_moved = std::max(s_moved, std::abs(moved.surf.blend_s(v, 1, 0) - s));
            raw = std::max(raw, std::abs(h - plain.surf.h_coords[v][1][0]) + std::abs(s - plain.surf.s_coords[v][1][0]));
            if (h == 0.0) { on_hole = std::max(on_hole, std::abs(d)); }
            changed = std::max(changed, std::abs(d - h));
            outside = std::max(outside, std::max(-d, d - 1.0));
            for (size_t side = 0; side < 6; ++side) {
                others = std::max(others, std::abs(moved.surf.h_coords_deformed[v][0][side] - plain.surf.h_coords_deformed[v][0][side]));
            }
        }
        checkBelow(closed, 1e-15, name + ": h is the closed form, whatever s is");
        checkBelow(s_moved, 0.0, name + ": s is as it was");
        checkBelow(raw, 0.0, name + ": the solved parameters are unchanged");
        checkBelow(others, 0.0, name + ": the sides of the perimeter are untouched");
        checkBelow(on_hole, 0.0, name + ": h stays 0 on the hole");
        // (As far as the solved h is: that is a few rounding errors beyond 1 in places.)
        checkBelow(outside, 1e-12, name + ": h stays in [0, 1]");
        check(changed > 0.05, name + ": h is changed inside");
        // The boundary stays (the hole's and the perimeter's), the interior follows.
        double boundary = 0.0, interior = 0.0, boundary_b = 0.0, interior_b = 0.0;
        for (const auto v : plain.mesh.vertices()) {
            bool on_boundary = plain.surf.h_coords[size_t(v.idx())][1][0] < 1e-9;
            for (size_t side = 0; side < 6; ++side) {
                on_boundary = on_boundary || plain.surf.h_coords[size_t(v.idx())][0][side] < 1e-9;
            }
            const double g = (plain.mesh.point(v) - moved.mesh.point(moved.mesh.vertex_handle(v.idx()))).norm();
            const double bi = (plain.biharmonic.point(v) - moved.biharmonic.point(moved.biharmonic.vertex_handle(v.idx()))).norm();
            (on_boundary ? boundary : interior) = std::max(on_boundary ? boundary : interior, g);
            (on_boundary ? boundary_b : interior_b) = std::max(on_boundary ? boundary_b : interior_b, bi);
        }
        checkBelow(boundary, 1e-10, name + ": the boundary of the GBS patch stays");
        check(interior > 1e-3, name + ": the GBS patch follows");
        checkBelow(boundary_b, 1e-10, name + ": the boundary of the biharmonic patch stays");
        check(interior_b > 1e-5, name + ": the biharmonic patch follows");
    }
    // Monotone over the whole range of y, at a quarter of the speed at y = -1/4.
    double folds = 0.0;
    for (const double y : {-0.25, 0.0, 0.5, 1.0}) {
        for (int i = 0; i < 200; ++i) {
            folds = std::max(folds, SurfGBS::deform_periodic(y, i / 200.0) - SurfGBS::deform_periodic(y, (i + 1) / 200.0));
        }
        check(SurfGBS::deform_periodic(y, 0.0) == 0.0 && SurfGBS::deform_periodic(y, 1.0) == 1.0, "periodic: 0 and 1 stay");
    }
    checkBelow(folds, 0.0, "periodic: the map is monotone for y in [-1/4, 1]");
    check(std::abs(SurfGBS::deform_periodic(-0.25, 1e-6) / 1e-6 - 0.25) < 1e-5, "periodic: y = -1/4 is a quarter of the speed");

    // The x of the centre is not used; y is clamped.
    {
        Centers a = identity, b = identity, c = identity, d = identity;
        a[1][0] = {0.5, 0.2};
        b[1][0] = {0.9, 0.2};
        c[1][0] = {0.5, -3.0};
        d[1][0] = {0.5, -0.25};
        Hole ha, hb, hc, hd;
        build(ha, a, 0.0); build(hb, b, 0.0); build(hc, c, 0.0); build(hd, d, 0.0);
        check(ha.ok && hb.ok && hc.ok && hd.ok, "periodic: x and clamp: built");
        if (ha.ok && hb.ok && hc.ok && hd.ok) {
            double x = 0.0, clamp = 0.0;
            for (const auto v : ha.mesh.vertices()) {
                x = std::max(x, (ha.mesh.point(v) - hb.mesh.point(hb.mesh.vertex_handle(v.idx()))).norm());
                clamp = std::max(clamp, (hc.mesh.point(v) - hd.mesh.point(hd.mesh.vertex_handle(v.idx()))).norm());
            }
            checkBelow(x, 0.0, "periodic: the x of the centre is not used");
            checkBelow(clamp, 0.0, "periodic: y is clamped to [-1/4, 1]");
            check(!hb.surf.side_s_deformed[1][0], "periodic: s is never deformed");
        }
    }
    // The default: the closed ribbon has more columns than its degree plus
    // one, so it is deformed with deform_value like any such side.
    {
        Hole byDefault, byCentre, none;
        build(byDefault, {}, 0.2);
        Centers centers = identity;
        // (Every ribbon of this patch has more columns than its degree plus one.)
        for (auto& loop : centers) { for (auto& centre : loop) { centre = {0.5, 0.2}; } }
        build(byCentre, centers, 0.0);
        build(none, {}, 0.5);
        check(byDefault.ok && byCentre.ok && none.ok, "periodic default: built");
        if (byDefault.ok && byCentre.ok && none.ok) {
            check(byDefault.surf.side_deformed[1][0], "periodic default: the hole is deformed with deform_value");
            double same = 0.0, off = 0.0;
            for (const auto v : byDefault.mesh.vertices()) {
                same = std::max(same, (byDefault.mesh.point(v) - byCentre.mesh.point(byCentre.mesh.vertex_handle(v.idx()))).norm());
                off = std::max(off, (none.mesh.point(v) - plain.mesh.point(plain.mesh.vertex_handle(v.idx()))).norm());
            }
            checkBelow(same, 0.0, "periodic default: as the centres (1/2, deform_value) on the multi-span sides");
            checkBelow(off, 0.0, "periodic default: deform_value = 1/2 changes nothing");
        }
    }
}

} // namespace

// The biharmonic surface reports a linear system that it cannot solve
// instead of returning a mesh without a surface as a success.
void testBiharmonicFailure() {
    const Centers identity{{{0.5, 0.5}, {0.5, 0.5}, {0.5, 0.5}, {0.5, 0.5}}};
    Built b;
    build(b, identity);
    check(b.ok, "biharmonic failure: built");
    if (!b.ok) { return; }
    const auto evaluate = [&](Mesh& mesh, std::string& messages) {
        std::ostringstream collected; // the library reports on std::cerr
        std::streambuf* const previous = std::cerr.rdbuf(collected.rdbuf());
        const bool ok = b.surf.evaluate_mesh(mesh, true, SurfGBS::BIHARMONIC);
        std::cerr.rdbuf(previous);
        messages = collected.str();
        return ok;
    };
    const auto distance = [](const Mesh& x, const Mesh& y) {
        double result = 0.0;
        for (const auto& v : x.vertices()) { result = std::max(result, double((x.point(v) - y.point(v)).norm())); }
        return result;
    };
    std::string messages;
    Mesh mesh;

    // A domain mesh collapsed to a point: no matrix that can be factorized.
    const Mesh domain = b.surf.meshDomain;
    for (const auto& v : b.surf.meshDomain.vertices()) { b.surf.meshDomain.point(v) = Mesh::Point(0.0, 0.0, 0.0); }
    check(!evaluate(mesh, messages), "biharmonic failure: a collapsed domain is reported");
    check(messages.find("Error: biharmonic surface") != std::string::npos, "biharmonic failure: collapsed, a message");
    b.surf.meshDomain = domain;

    // A boundary point that is not a number: a solution that is none.
    const auto point = b.surf.boundary_points[0][1][2];
    b.surf.boundary_points[0][1][2][0] = std::nan("");
    check(!evaluate(mesh, messages), "biharmonic failure: a boundary that is not a number is reported");
    check(messages.find("Error: biharmonic surface") != std::string::npos, "biharmonic failure: boundary, a message");
    b.surf.boundary_points[0][1][2] = point;

    // With the input restored the surface is the one computed first.
    check(evaluate(mesh, messages) && messages.empty(), "biharmonic failure: evaluated again");
    check(mesh.n_vertices() == b.biharmonic.n_vertices() && distance(mesh, b.biharmonic) == 0.0,
          "biharmonic failure: the same surface as before");
}

int main() {
    testDeformation();
    testPeriodic();
    testBiharmonicFailure();
    if (failures == 0) {
        std::cout << "deformation_test: all checks passed" << std::endl;
        return 0;
    }
    std::cout << "deformation_test: " << failures << " check(s) failed" << std::endl;
    return 1;
}
