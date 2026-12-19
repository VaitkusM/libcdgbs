#pragma once

/// @file TemplatePatch.hpp
/// The template patch and the Hybrid GBS patch of a SurfGBS in one call:
/// medial-axis template, blending functions, control points, evaluation.
/// The steps are those of MedialTemplate.hpp, which can also be called one
/// by one (e.g. to move control points and evaluate again).

#include "MedialTemplate.hpp"
#include "SurfGBS.hpp"

#include <string>

namespace libcdgbs {

struct TemplatePatchOptions {
    /// Depth of the template; 4 is the lowest that has interior control
    /// points.
    int depth = 4;
    /// Bezier or B-spline template. Auto: Bezier if the domain has no holes
    /// and every ribbon is a single Bezier span (no merged sides either),
    /// B-spline otherwise.
    enum class Type { Auto, Bezier, BSpline };
    Type type = Type::Auto;
    /// Template: the approximating patch, with its own exterior control
    /// points fitted to the ribbons. Hybrid: the Hybrid GBS patch, which
    /// keeps the ribbons and their GBS blends as the exterior and so
    /// interpolates them; the ribbons must have been loaded with
    /// InputParams::cross_degree equal to `depth` (and should have been
    /// with base_refined_mu or displacement, see doc/templates.md).
    /// Subdivision: the Catmull-Clark subdivision of the template's control
    /// net (fitSubdivisionNet, subdivideTemplateNet), which approximates the
    /// ribbons with cubic B-spline boundaries. Needs a depth of 5 or more;
    /// the interior control points are set by smoothing (the `interior`
    /// option is not used). The mesh written is the refined control net,
    /// not the domain mesh.
    enum class Kind { Template, Hybrid, Subdivision };
    Kind kind = Kind::Template;
    /// How the interior control points are set:
    ///  - Smoothing: placeTemplateInterior (order `smoothing_order`);
    ///  - Elevation: elevateTemplateControlPoints (Bezier type only);
    ///  - GuideGBS / GuideBiharmonic: smoothing, then a fit to the GBS or
    ///    the biharmonic surface of the same ribbons with the weight
    ///    `guide_regularization`.
    enum class Interior { Smoothing, Elevation, GuideGBS, GuideBiharmonic };
    Interior interior = Interior::Smoothing;
    int smoothing_order = 3;
    double guide_regularization = 0.02;
    /// The weights mu of the template's own blending functions and whether
    /// its interior rows carry them (TemplateBlendOptions). The exterior of
    /// the Hybrid kind is the GBS blend, whose weights are those the ribbons
    /// were loaded with (InputParams::base_refined_mu).
    TemplateBlendOptions::Mu mu = TemplateBlendOptions::Mu::Default;
    bool interior_mu = true;
    /// Interior control points that are given (template vertex, position),
    /// e.g. moved by a user: the smoothing and the guide fit keep them
    /// where they are and let the others follow; after a depth elevation
    /// they replace the elevated ones. Entries of vertices that are not
    /// interior (or do not exist) are ignored.
    std::vector<std::pair<size_t, Geometry::Point3D>> fixed_interior;
    /// Simplification of the medial axis and manual edits; `depth`, `type`
    /// and `refinement` in here are overridden (the lattice refinement is
    /// always used), and the Euclidean variant is not available.
    MedialTemplateOptions medial;
};

/// Everything the pipeline computed.
struct TemplatePatch {
    TemplateDomain domain; ///< `world` holds the evaluated patch
    MedialTemplate tpl;    ///< lifted onto the evaluated patch
    TemplateLayers layers;
    TemplateBlendFunctions blends;
    TemplateControlPoints cps;
    TemplateExteriorFit exterior_fit; ///< of the template's own exterior
    /// The exterior part that was used: the template's own, or (Hybrid)
    /// that of the GBS patch.
    TemplateExteriorPart exterior;
    MedialTemplateOptions::Type type = MedialTemplateOptions::Type::Bezier; ///< as resolved
    /// The patch at the domain mesh vertices. (Subdivision: the template
    /// patch of the same control net, an approximate lift of the domain
    /// onto the subdivision surface, for drawing the template on it.)
    Geometry::PointVector points;
    /// Subdivision kind: the control point of every template vertex, the
    /// refined mesh, and the largest distance of its boundary from the
    /// boundary curves.
    Geometry::PointVector net;
    TemplateSubdivision subdivision;
    double subdivision_boundary_error = 0.0;
};

/// Runs the pipeline on a SurfGBS whose domain and local parameters are
/// computed (and, for the Hybrid kind and the GBS guide, its blend
/// functions), and writes the patch into @p mesh (the domain mesh with the
/// evaluated points, as evaluate_mesh does). @p patch, if given, receives
/// the intermediate results. Returns false with a reason in @p error;
/// @p mesh is then left as it was.
bool evaluateTemplatePatchMesh(SurfGBS &surf, const TemplatePatchOptions &options, Mesh &mesh,
                               TemplatePatch *patch, std::string *error);

/// The Bezier or B-spline type that TemplatePatchOptions::Type::Auto stands
/// for with these ribbons.
MedialTemplateOptions::Type templateTypeFor(const SurfGBS &surf);

/// Writes a template as a Wavefront OBJ file of polylines (the template
/// edges, lifted) for inspection; `control_net`: instead the control net,
/// i.e. the template's edges between the control points of its vertices (an
/// exterior vertex at the mean of its control points).
bool writeTemplateOBJ(const TemplatePatch &patch, const std::string &filename, bool control_net);

} // namespace libcdgbs
