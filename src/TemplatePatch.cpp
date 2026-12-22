// The template patch and the Hybrid GBS patch of a SurfGBS in one call.
// See libcdgbs/TemplatePatch.hpp.

#include <algorithm>
#include "libcdgbs/TemplatePatch.hpp"

#include <cstddef>
#include <fstream>
#include <iomanip>
#include <string>
#include <vector>

namespace libcdgbs {

MedialTemplateOptions::Type templateTypeFor(const SurfGBS &surf) {
    if (surf.num_loops != 1)
        return MedialTemplateOptions::Type::BSpline;
    for (size_t loop = 0; loop < surf.ribbons.size(); ++loop)
        for (size_t side = 0; side < surf.ribbons[loop].size(); ++side) {
            // The ribbon as loaded: a constrained side may have refined knots.
            const auto &ribbon = surf.direction_ribbon(loop, side);
            const bool merged = loop < surf.num_segments.size() &&
                                side < surf.num_segments[loop].size() &&
                                surf.num_segments[loop][side] > 1;
            if (merged || ribbon.numControlPoints()[0] != ribbon.basisU().degree() + 1)
                return MedialTemplateOptions::Type::BSpline;
        }
    return MedialTemplateOptions::Type::Bezier;
}

bool evaluateTemplatePatchMesh(SurfGBS &surf, const TemplatePatchOptions &options, Mesh &mesh,
                               TemplatePatch *patch, std::string *error) {
    const auto fail = [&](const std::string &why) {
        if (error)
            *error = why;
        return false;
    };
    TemplatePatch out;
    if (!surf.template_domain(out.domain))
        return fail("the domain and the local parameters of the surface are not computed");
    const size_t np = out.domain.points.size();
    const bool hybrid = options.kind == TemplatePatchOptions::Kind::Hybrid;
    out.type = options.type == TemplatePatchOptions::Type::Auto
                   ? templateTypeFor(surf)
                   : options.type == TemplatePatchOptions::Type::Bezier
                         ? MedialTemplateOptions::Type::Bezier
                         : MedialTemplateOptions::Type::BSpline;
    if (options.depth < 4)
        return fail("a template patch needs a depth of 4 or more");
    const bool subdivide = options.kind == TemplatePatchOptions::Kind::Subdivision;
    if (subdivide && options.depth < 5)
        return fail("the subdivision of the control net needs a depth of 5 or more");
    // (The subdivision sets its interior by smoothing, whatever `interior`.)
    if (options.kind != TemplatePatchOptions::Kind::Subdivision &&
        options.interior == TemplatePatchOptions::Interior::Elevation &&
        out.type != MedialTemplateOptions::Type::Bezier)
        return fail("the depth elevation of control points is for the Bezier type");

    // The Hybrid kind and the GBS guide use the blend functions of the
    // surface; the Hybrid exterior needs them at the depth as cross-degree.
    const bool needs_blends =
        hybrid || (options.kind != TemplatePatchOptions::Kind::Subdivision &&
                   options.interior == TemplatePatchOptions::Interior::GuideGBS);
    if (needs_blends && surf.blend_functions.size() != np)
        return fail("the blend functions of the surface are not computed");
    if (hybrid)
        for (const auto &loop : surf.deg_h)
            for (size_t degree : loop)
                if (degree != size_t(std::clamp(options.depth, 4, 10)))
                    return fail("the Hybrid GBS patch needs the ribbons loaded with a "
                                "cross-degree equal to the depth of the template (" +
                                std::to_string(std::clamp(options.depth, 4, 10)) + ")");

    // Template, layers, blending functions.
    MedialTemplateOptions medial = options.medial;
    medial.euclidean = false;
    medial.depth = options.depth;
    medial.refinement = MedialTemplateOptions::Refinement::Lattice;
    medial.type = out.type;
    std::string why;
    auto tpl = buildMedialTemplate(out.domain, medial, &why);
    if (!tpl)
        return fail("template: " + why);
    out.tpl = std::move(*tpl);
    auto layers = templateLayers(out.tpl, out.domain, &why);
    if (!layers)
        return fail("template layers: " + why);
    out.layers = std::move(*layers);
    TemplateBlendOptions blend_options;
    blend_options.type = out.type;
    blend_options.mu = options.mu;
    blend_options.interior_mu = options.interior_mu;
    auto blends = templateBlendFunctions(out.tpl, out.layers, out.domain, blend_options, &why);
    if (!blends)
        return fail("blending functions: " + why);
    out.blends = std::move(*blends);

    // Control points.
    const TemplateBoundary boundary = surf.template_boundary();
    if (subdivide) {
        // One control point per vertex, fitted for the subdivision surface.
        TemplateSubdivisionOptions sub;
        sub.smoothing_order = options.smoothing_order;
        sub.fixed = options.fixed_interior;
        if (!fitSubdivisionNet(out.tpl, out.layers, out.blends, out.domain, boundary, sub,
                               out.net, &why))
            return fail("subdivision net: " + why);
        if (!subdivideTemplateNet(out.tpl, out.layers, out.domain, out.net, sub,
                                  out.subdivision, &why))
            return fail(why);
        out.subdivision_boundary_error = subdivisionBoundaryError(out.subdivision, boundary);
        // The same net as a template patch: the lift of the domain.
        out.cps.interior = out.net;
        out.cps.exterior.resize(out.layers.rows.size());
        for (size_t i = 0; i < out.layers.rows.size(); ++i) {
            out.cps.exterior[i].resize(2);
            for (size_t k = 0; k < 2; ++k)
                for (size_t v : out.layers.rows[i][k])
                    out.cps.exterior[i][k].push_back(out.net[v]);
        }
        out.exterior = templateExteriorPart(out.layers, out.blends, out.cps);
        out.points = evaluateHybridPatch(out.blends, out.cps.interior, out.exterior);
        if (out.points.size() != np)
            return fail("the lift of the domain could not be evaluated");
        out.domain.world = out.points;
        const DomainLocator sub_locator(out.domain.points, out.domain.tris);
        for (auto &vertex : out.tpl.vertices)
            vertex.world = sub_locator.lift(out.domain.world, vertex.uv);
        for (auto &edge : out.tpl.edges) {
            edge.world.clear();
            for (const auto &p : edge.polyline)
                edge.world.push_back(sub_locator.lift(out.domain.world, p));
        }
        // The refined net as a triangle mesh, the quads cut along their
        // shorter diagonals.
        Mesh refined;
        std::vector<Mesh::VertexHandle> handles;
        for (const auto &p : out.subdivision.points)
            handles.push_back(refined.add_vertex(Mesh::Point(p[0], p[1], p[2])));
        for (const auto &q : out.subdivision.quads) {
            const auto &pts = out.subdivision.points;
            if ((pts[q[0]] - pts[q[2]]).norm() <= (pts[q[1]] - pts[q[3]]).norm()) {
                refined.add_face(handles[q[0]], handles[q[1]], handles[q[2]]);
                refined.add_face(handles[q[0]], handles[q[2]], handles[q[3]]);
            } else {
                refined.add_face(handles[q[0]], handles[q[1]], handles[q[3]]);
                refined.add_face(handles[q[1]], handles[q[2]], handles[q[3]]);
            }
        }
        refined.request_face_normals();
        refined.update_face_normals();
        refined.request_vertex_normals();
        refined.update_vertex_normals();
        mesh = std::move(refined);
        if (patch)
            *patch = std::move(out);
        return true;
    }
    if (!fitTemplateExterior(out.layers, out.blends, boundary, out.cps, &out.exterior_fit, &why))
        return fail("exterior control points: " + why);
    if (options.interior == TemplatePatchOptions::Interior::Elevation) {
        MedialTemplateOptions base_options = medial;
        base_options.depth = 2;
        const auto base = buildMedialTemplate(out.domain, base_options, &why);
        if (!base || !elevateTemplateControlPoints(*base, out.tpl, out.layers, out.domain, boundary,
                                                   out.cps, &why))
            return fail("depth elevation: " + why);
    } else {
        TemplateInteriorOptions interior;
        interior.order = options.smoothing_order;
        interior.fixed = options.fixed_interior;
        if (!placeTemplateInterior(out.tpl, out.layers, out.blends, out.domain, interior, out.cps,
                                   &why))
            return fail("interior control points: " + why);
    }

    // The given interior control points (already in place after a smoothing).
    std::vector<char> fixed(out.tpl.vertices.size(), 0);
    for (const auto &entry : options.fixed_interior) {
        const size_t v = entry.first;
        if (v >= fixed.size() || out.layers.layer[v] < 2)
            continue;
        fixed[v] = 1;
        out.cps.interior[v] = entry.second;
    }

    // The exterior part, then the guide fit and the evaluation.
    if (hybrid) {
        if (!surf.gbs_exterior_part(out.exterior))
            return fail("the blend functions of the surface are not computed");
    } else {
        out.exterior = templateExteriorPart(out.layers, out.blends, out.cps);
    }
    if (options.interior == TemplatePatchOptions::Interior::GuideGBS ||
        options.interior == TemplatePatchOptions::Interior::GuideBiharmonic) {
        Mesh guide_mesh;
        const bool biharmonic = options.interior == TemplatePatchOptions::Interior::GuideBiharmonic;
        if (!surf.evaluate_mesh(guide_mesh, true, biharmonic ? SurfGBS::BIHARMONIC : SurfGBS::GBS) ||
            guide_mesh.n_vertices() != np)
            return fail("the guide surface could not be evaluated");
        Geometry::PointVector guide;
        guide.reserve(np);
        for (size_t p = 0; p < np; ++p) {
            const auto &q = guide_mesh.point(guide_mesh.vertex_handle(static_cast<unsigned int>(p)));
            guide.push_back(Geometry::Point3D(q[0], q[1], q[2]));
        }
        if (!fitHybridInteriorToGuide(out.blends, out.exterior, guide, options.guide_regularization,
                                      out.cps.interior, &why, &fixed))
            return fail("guide fit: " + why);
    }
    out.points = evaluateHybridPatch(out.blends, out.cps.interior, out.exterior);
    if (out.points.size() != np)
        return fail("the patch could not be evaluated");

    // The template on the evaluated patch.
    out.domain.world = out.points;
    const DomainLocator locator(out.domain.points, out.domain.tris);
    for (auto &vertex : out.tpl.vertices)
        vertex.world = locator.lift(out.domain.world, vertex.uv);
    for (auto &edge : out.tpl.edges) {
        edge.world.clear();
        for (const auto &p : edge.polyline)
            edge.world.push_back(locator.lift(out.domain.world, p));
    }

    mesh = Mesh(surf.meshDomain);
    for (size_t p = 0; p < np; ++p)
        mesh.point(mesh.vertex_handle(static_cast<unsigned int>(p))) =
            Mesh::Point(out.points[p][0], out.points[p][1], out.points[p][2]);
    mesh.request_face_normals();
    mesh.update_face_normals();
    mesh.request_vertex_normals();
    mesh.update_vertex_normals();
    if (patch)
        *patch = std::move(out);
    return true;
}

bool writeTemplateOBJ(const TemplatePatch &patch, const std::string &filename, bool control_net) {
    std::ofstream file(filename);
    if (!file)
        return false;
    file << std::setprecision(12);
    size_t count = 0; // OBJ vertices written
    if (!control_net) {
        for (const auto &edge : patch.tpl.edges) {
            if (edge.world.size() < 2)
                continue;
            for (const auto &p : edge.world)
                file << "v " << p[0] << " " << p[1] << " " << p[2] << "\n";
            file << "l";
            for (size_t k = 0; k < edge.world.size(); ++k)
                file << " " << count + k + 1;
            file << "\n";
            count += edge.world.size();
        }
        return bool(file);
    }
    // The control point of every vertex: interior, or the mean of its
    // exterior ones of smallest row.
    const size_t nv = patch.tpl.vertices.size();
    if (patch.layers.entries.size() != nv || patch.cps.interior.size() != nv)
        return false;
    for (size_t v = 0; v < nv; ++v) {
        Geometry::Point3D point = patch.cps.interior[v];
        if (patch.layers.layer[v] < 2) {
            point = Geometry::Point3D(0.0, 0.0, 0.0);
            size_t copies = 0;
            for (const auto &e : patch.layers.entries[v])
                if (e.row == patch.layers.layer[v]) {
                    point += patch.cps.exterior[e.side][size_t(e.row)][size_t(e.col)];
                    ++copies;
                }
            point = point / double(copies > 0 ? copies : 1);
        }
        file << "v " << point[0] << " " << point[1] << " " << point[2] << "\n";
    }
    for (const auto &edge : patch.tpl.edges)
        file << "l " << edge.a + 1 << " " << edge.b + 1 << "\n";
    return bool(file);
}

} // namespace libcdgbs
