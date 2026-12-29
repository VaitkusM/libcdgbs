#include "libcdgbs/Example.hpp"

#include <cerrno>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <string>
#include <vector>

namespace {

void printUsage(const char* prog) {
    std::cout
        << "Usage: " << prog << " [example] [options]\n"
        << "\n"
        << "  example                 input file (default: Concave). The extension\n"
        << "                          selects the format: .mgbs, .gbs, .cgb, .ngbs,\n"
        << "                          .gbp or .mlp; without one, these are tried\n"
        << "                          in that order\n"
        << "\n"
        << "Options, in any order (defaults in brackets):\n"
        << "  --target-length <x>     target edge length of the domain mesh [3]\n"
        << "  --deform <x>            deformation value [0]\n"
        << "  --inner-scale <x>       the holes in the domain: as they project onto\n"
        << "                          the patch of the perimeter (1), shrunk about\n"
        << "                          their centroids (below 1), or placed by a fit\n"
        << "                          to the distances between the loops (0) [1]\n"
        << "  --fit-iterations <n>    that fit: most steps [100]\n"
        << "  --fit-damping <x>       ... the damping it starts with [0.001]\n"
        << "  --fit-step-tolerance <x>, --fit-cost-tolerance <x>\n"
        << "                          ... done when a step is shorter, or lowers\n"
        << "                          the cost by a smaller fraction [1e-9, 1e-13]\n"
        << "  --fit-relative | --fit-absolute\n"
        << "                          ... residuals relative to the distances, or\n"
        << "                          absolute [fit-relative]\n"
        << "  --fit-rotate | --fit-no-rotate\n"
        << "                          ... the holes may turn as well [fit-no-rotate]\n"
        << "  --fit-diameter-stride <n>\n"
        << "                          ... the size of a hole is held by distances\n"
        << "                          across it from every n-th sample (0: none) [5]\n"
        << "  --mesh-angle <deg>      smallest angle of the triangles of the domain\n"
        << "                          mesh (0: no bound; at most 33) [25]\n"
        << "  --mesh-area <x>         largest area of its triangles, as a multiple of\n"
        << "                          the equilateral triangle of the target length [1]\n"
        << "  --min-bulge <x>         simplified domain: how far a side must curve\n"
        << "                          into the domain, as a fraction of its chord,\n"
        << "                          to become a parabola [0.1]\n"
        << "  --min-reverse-bulge <x> ... and how far out of the domain, to become a\n"
        << "                          reversed parabola [0.01]\n"
        << "  --cross-degree <n>      Bezier degree of the blend functions in the\n"
        << "                          cross (h) direction; 0 uses the cross-degree\n"
        << "                          of the input [0]\n"
        << "  --drawback <x>          h value in (0, 1] at which the blend functions\n"
        << "                          reach zero; 0 means no drawback [0]\n"
        << "  --drawback <list>       the same per side: one value per side,\n"
        << "                          separated by commas, the loops by '/' or\n"
        << "                          ';', e.g. 0.5,0,0.3,0/0.2,0.2. The sides are\n"
        << "                          those after merging (see --merge)\n"
        << "  --merge | --nomerge     merge ribbons at smooth corners [merge]\n"
        << "  --merge-angle <deg>     ... those where the boundary turns by less\n"
        << "                          than this angle [5]\n"
        << "  --restrict | --norestrict\n"
        << "                          the h-widths from the knots: h of a side rises\n"
        << "                          along a neighbour within its knot span at the\n"
        << "                          shared corner, replacing the automatic\n"
        << "                          h-widths (or none) [norestrict]\n"
        << "  --c0merge | --c1merge | --c2merge\n"
        << "                          merged ribbons joined C0, C1 or C2 (C2: by one\n"
        << "                          more knot removal at every joint; C1 for\n"
        << "                          ribbons of degree 2) [c1merge]\n"
        << "  --usehwidths | --nohwidths\n"
        << "                          use h-widths [usehwidths]\n"
        << "  --arclength | --noarclength\n"
        << "                          arc-length boundary sampling [arclength]\n"
        << "  --uniform-holes | --no-uniform-holes\n"
        << "                          the holes sampled at uniform parameters, with\n"
        << "                          equal numbers of samples on their sides; with\n"
        << "                          --implicit the s of a hole is then the angle\n"
        << "                          around it [no-uniform-holes]\n"
        << "  --compatible-derivatives | --no-compatible-derivatives\n"
        << "                          the ribbons that meet at a corner changed so\n"
        << "                          that the end of the second row of each is on\n"
        << "                          the control point next to the corner of the\n"
        << "                          other's curve [no-compatible-derivatives]\n"
        << "  --compatible-twists | --no-compatible-twists\n"
        << "                          ... and so that their twist points are one\n"
        << "                          point (each gives way by half)\n"
        << "                          [no-compatible-twists]\n"
        << "  --domain-type <t>       curved, polygonal (straight sides with the lengths\n"
        << "                          and corner angles of the boundary) or regular (a\n"
        << "                          regular polygon); a polygon needs a perimeter of\n"
        << "                          three sides or more and no holes [curved]\n"
        << "  --simple-domain | --no-simple-domain\n"
        << "                          simplified domain: straight lines and parabolas\n"
        << "                          on the perimeter, circles or ellipses for the\n"
        << "                          holes [no-simple-domain]\n"
        << "  --min-ellipse <x>       a hole becomes an ellipse if the major axis of\n"
        << "                          its best ellipse differs from the diameter of\n"
        << "                          its circle by more than this fraction [0.05]\n"
        << "  --implicit <d>          implicit (side-based) local parameters on the\n"
        << "                          simplified domain instead of the harmonic\n"
        << "                          ones, with the distance from a parabola\n"
        << "                          measured as euc, alg or rad\n"
        << "  --line-distance smooth | segment\n"
        << "                          with --implicit: the distance from a straight\n"
        << "                          side: from its line, blended into the distance\n"
        << "                          from its end beyond the end (twice continuously\n"
        << "                          differentiable), or the Euclidean distance from\n"
        << "                          the segment [smooth]\n"
        << "  --reversed-distance capped | straightened\n"
        << "                          with --implicit alg or rad: the distance from a\n"
        << "                          parabola that bulges out of the domain: its\n"
        << "                          implicit equation with caps beyond its ends, or\n"
        << "                          the distance from a straight side in a picture\n"
        << "                          in which the arc is straight [capped]\n"
        << "  --reversed-reach <x>    straightened: how far from the arc it matters,\n"
        << "                          as a fraction of the length of its control\n"
        << "                          polygon, 0.05 ... 10; beyond it the distance is\n"
        << "                          that of the chord [0.75]\n"
        << "  --reversed-continuation tangent | faded\n"
        << "                          straightened: how the arc goes on beyond its\n"
        << "                          ends: into its tangent there, or with its\n"
        << "                          curvature faded out [tangent]\n"
        << "  --reversed-cap blend | sinus\n"
        << "                          capped: the distance from such a\n"
        << "                          parabola, beyond\n"
        << "                          its ends: blended into the distance from the\n"
        << "                          end, as for the other sides, or the caps of the\n"
        << "                          note on such parabolas [blend]\n"
        << "  --reversed-overlap normals | quarters\n"
        << "                          ... where the caps of its two ends overlap: one\n"
        << "                          blend by the two normals, or the rule of the\n"
        << "                          note, by quarters, with which a parabola that\n"
        << "                          has a zone node in the domain is pulled towards\n"
        << "                          its chord [normals]\n"
        << "  --reversed-seam band | power\n"
        << "                          ... and how its distance is made of q, its\n"
        << "                          implicit equation over the gradient, and delta,\n"
        << "                          how far the point is beyond the strip of the\n"
        << "                          arc: sqrt(q^2 + delta^2), blended into q in a\n"
        << "                          band next to the strip, or (q^p + delta^p)^(1/p)\n"
        << "                          [band]\n"
        << "  --seam-band <degrees>   the angle of that band, 1 ... 90 [6]\n"
        << "  --delta-power <p>       that p: 2 (the note's distance), 4, 6 or 8 [4]\n"
        << "  --pullback <x>          with --implicit and h-widths: bring the far\n"
        << "                          sides nearer with the distance from a side\n"
        << "                          (not the drawback of the blends) [2]\n"
        << "  --far-sides pullback | m8\n"
        << "                          ... which sides are far: all but the two\n"
        << "                          neighbours of the side, or all but the two\n"
        << "                          sides on either side of it [pullback]\n"
        << "  --hole-distance euc | alg | grad | rad\n"
        << "                          with --implicit: the distance from a hole: to\n"
        << "                          its nearest point, its implicit equation\n"
        << "                          scaled, that over its gradient, or the simple\n"
        << "                          radial distance [rad]\n"
        << "  --hole-weight partner | square\n"
        << "                          with --implicit: what a hole counts for in h:\n"
        << "                          1 / (d (d + r)), or 1 / d^2 with the root of\n"
        << "                          h of the hole [partner]\n"
        << "  --hole-partner <x>      that r as a multiple of the radius of the\n"
        << "                          hole [1]\n"
        << "  --cut-fade <x>          with --implicit: the h-widths taken up gradually\n"
        << "                          between 1 and 1 - x, so that h does not jump\n"
        << "                          when a width drops below 1 (0: off) [0]\n"
        << "  --line-order <k> | --parabola-order <k> | --cut-fade-order <k>\n"
        << "                          with --implicit: the smoothness order, 1 ... 6,\n"
        << "                          of the blend at the end of a straight side\n"
        << "                          (--line-distance smooth), at the end of a\n"
        << "                          parabola (alg, rad) and of --cut-fade: the\n"
        << "                          blend is k times continuously differentiable\n"
        << "                          where it starts and ends [2, 2, 1]\n"
        << "  --foot-s | --blended-s  with --implicit: s of a side mixed with the\n"
        << "                          parameter of the side's point nearest to\n"
        << "                          the point, or the blended s alone [blended-s]\n"
        << "  --confocal-s            ... or with the parameter of the point where the\n"
        << "                          side is met by the confocal parabola through\n"
        << "                          the point (no root to choose)\n"
        << "  --confocal-bezier-s     ... or the blended s with the confocal parameter\n"
        << "                          mixed in by the weight 2 s (1 - s), on the sides\n"
        << "                          where the blended s runs badly\n"
        << "  --confocal-shepard-s    ... or 0, the confocal parameter (as it is) and 1 on\n"
        << "                          the three sides, interpolated by the distances to\n"
        << "                          the power -p; --arc-s applies\n"
        << "  --shepard-power <p>     with --confocal-shepard-s: that power [2]\n"
        << "  --calibrated-s          ... or the blended s with one distance scaled by a\n"
        << "                          factor along the side (a function of the confocal\n"
        << "                          parameter) that makes it the side's parameter on\n"
        << "                          the side: on the parabolas that bulge into the domain\n"
        << "  --calibration spline | direct\n"
        << "                          with --calibrated-s: the factor from a spline through\n"
        << "                          its samples, or from the formula at every point [spline]\n"
        << "  --calibration-ends clamped | linear | quadratic\n"
        << "                          with --calibration direct: beyond the ends of a side\n"
        << "                          the factor stays, or goes on by its slope, or by its\n"
        << "                          slope and curvature [quadratic]\n"
        << "  --reparameterize parabola|arc|ribbon\n"
        << "                          implicit s: of every side through a spline of one\n"
        << "                          variable, so that on the side it is the parameter\n"
        << "                          of the side's curve, its arc length, or the\n"
        << "                          parameter of the boundary curve [none]\n"
        << "  --deviation-threshold <x>  with --confocal-bezier-s or -shepard-s: the sides whose\n"
        << "                          blended s is farther than this from the side's\n"
        << "                          own parameter, on the side, take that form [0.2]\n"
        << "  --arc-s | --no-arc-s    with --foot-s, --confocal-s or --confocal-shepard-s: that parameter\n"
        << "                          by arc length along the side [no-arc-s]\n"
        << "  --blend-power <k>       ... the exponent of its weight against the\n"
        << "                          blended s [1]\n"
        << "  --angle-corners | --no-angle-corners\n"
        << "                          implicit h: the corners of the perimeter counted\n"
        << "                          by the angle under which the point sees their\n"
        << "                          two sides [no-angle-corners]\n"
        << "  --fit-by-distance | --fit-by-parameter\n"
        << "                          simplified domain: the parabolas fitted to the\n"
        << "                          shape of the sides, or to their samples at\n"
        << "                          given parameters [fit-by-parameter]\n"
        << "  --arc-samples | --no-arc-samples\n"
        << "                          ... the samples of a parabolic side at equal\n"
        << "                          arc lengths, or at uniform parameters\n"
        << "                          [no-arc-samples]\n"
        << "  --foot-softness <x>     with --foot-s or --confocal-s: how softly that parameter is\n"
        << "                          kept within the side [0.5]\n"
        << "  --mergeinnerc1 | --nomergeinnerc1\n"
        << "                          C1 merge of the inner loops [nomergeinnerc1]\n"
        << "  --legacycut | --nolegacycut\n"
        << "                          former traced-cut periodic s of the C1 inner\n"
        << "                          loops, for comparison only [nolegacycut]\n"
        << "  --basemu | --cornermu   weights of the control columns refined from\n"
        << "                          the base patch, or the corner weights on\n"
        << "                          the ribbon's own columns [basemu]\n"
        << "  --lsqbase | --jetbase   base of a side by least squares, or by its\n"
        << "                          end derivatives [jetbase]\n"
        << "  --displacement | --nodisplacement\n"
        << "                          Displacement GBS: the base patch refined in\n"
        << "                          blended form plus the displacements of the\n"
        << "                          ribbons [nodisplacement]\n"
        << "  --template <depth>      also build the template patch of this depth\n"
        << "                          (4 to 10) and write <name>_template.obj,\n"
        << "                          _template_net.obj and _template_surf.obj\n"
        << "  --hybrid | --nohybrid   the Hybrid GBS patch (the ribbons interpolated)\n"
        << "                          instead of the template patch; sets the\n"
        << "                          cross-degree to the depth, and --basemu\n"
        << "                          unless --cornermu is given\n"
        << "                          [nohybrid]\n"
        << "  --interior-mu | --no-interior-mu\n"
        << "                          whether the interior rows of the template's\n"
        << "                          blending functions carry the weights mu\n"
        << "                          [interior-mu]\n"
        << "  --subdivision           the Catmull-Clark subdivision of the template's\n"
        << "                          control net instead (depth 5 or more)\n"
        << "  --template-type <t>     auto, bezier or bspline [auto]\n"
        << "  --template-interior <m> interior control points: smooth, elevate\n"
        << "                          (Bezier type), gbs or biharmonic (fit to that\n"
        << "                          surface) [smooth]\n"
        << "  --init-placement | --no-init-placement\n"
        << "                          constrained ribbons: take the input ribbons\n"
        << "                          as direction blends and set their scaling\n"
        << "                          and shearing from the h = 1 / cross-degree\n"
        << "                          isolines of the domain [no-init-placement]\n"
        << "  --placement <m>         what the initial placement sets: alphabeta\n"
        << "                          or alpha (the scaling only) [alphabeta]\n"
        << "  --g1 | --ng1            constrained ribbons as the exact product\n"
        << "                          (degree raised, G1) or approximated with\n"
        << "                          the degree of the input (numerical G1) [g1]\n"
        << "  --ng1-tolerance <deg>   largest deviation of the tangent plane of an\n"
        << "                          approximate ribbon, in degrees [0.1]\n"
        << "  --ng1-refinements <n>   how often its knots may be refined to meet\n"
        << "                          the tolerance; 0 keeps the knots [0]\n"
        << "  --placement-pins <n>    coefficients of alpha/beta the placement keeps at\n"
        << "                          each end of a side: 1 the corner cross\n"
        << "                          derivatives, 2 the corner twists as well [0]\n"
        << "  --alpha <x>, --beta <x> constant scaling / shearing of the cross\n"
        << "                          derivative on every side [1, 0]\n"
        << "  --cv <l>,<s>,<u>,<a>,<b>\n"
        << "                          control vector on side <s> of loop <l> at\n"
        << "                          parameter <u>: make alpha = <a>, beta = <b>\n"
        << "                          there. With six numbers, <l>,<s>,<u>,<x>,\n"
        << "                          <y>,<z>: the cross derivative wanted there\n"
        << "                          (its part in the tangent plane is used).\n"
        << "                          May be repeated\n"
        << "  -h, --help              print this message\n"
        << "\n"
        << "For compatibility, up to three bare numbers are also accepted and\n"
        << "mean, in order: target length, deformation value, inner-loop scale.\n";
}

// Parses a complete non-negative integer; false on anything else.
bool parseCount(const std::string& s, size_t& value) {
    if (s.empty() || s.find_first_not_of("0123456789") != std::string::npos) {
        return false;
    }
    errno = 0;
    char* end = nullptr;
    const unsigned long long parsed = std::strtoull(s.c_str(), &end, 10);
    if (errno != 0 || end != s.c_str() + s.size() || parsed > 1000) { return false; }
    value = size_t(parsed);
    return true;
}

// Parses a complete floating-point number; false on anything else.
bool parseNumber(const std::string& s, double& value) {
    if (s.empty()) { return false; }
    char* end = nullptr;
    value = std::strtod(s.c_str(), &end);
    return end == s.c_str() + s.size();
}

// Parses drawbacks: values in [0, 1], separated by ',' within a loop and
// by '/' or ';' between loops. A single value is the drawback of every
// side (`uniform`, with `list` left empty). False on anything else.
bool parseDrawbacks(const std::string& s, double& uniform,
                    std::vector<std::vector<double>>& list) {
    std::vector<std::vector<double>> parsed(1);
    std::string token;
    const auto finishValue = [&]() {
        double value = 0.0;
        // The range test is false for NaN.
        if (!parseNumber(token, value) || !(value >= 0.0 && value <= 1.0)) { return false; }
        parsed.back().push_back(value);
        token.clear();
        return true;
    };
    for (const char c : s) {
        if (c == ',' || c == '/' || c == ';') {
            if (!finishValue()) { return false; }
            if (c != ',') { parsed.emplace_back(); }
        }
        else {
            token += c;
        }
    }
    if (!finishValue()) { return false; }
    uniform = 0.0;
    list.clear();
    if (parsed.size() == 1 && parsed[0].size() == 1) {
        uniform = parsed[0][0];
    }
    else {
        list = parsed;
    }
    return true;
}

} // namespace

int main(int argc, char* argv[]) {
    std::string filename = "Concave";
    libcdgbs::SurfGBS::InputParams params;
    double uniform_drawback = 0.0; // used if params.drawback is empty
    libcdgbs::TemplatePatchOptions template_options; // used with --template
    bool use_template = false;
    bool mu_given = false; // --basemu or --cornermu on the command line
    libcdgbs::ExampleConstraints constraints; // --alpha, --beta, --cv
    bool use_constraints = false;
    bool approximate = false; // --ng1

    struct Flag {
        const char* on;
        const char* off;
        bool* target;
    };
    const Flag flags[] = {
        {"--merge", "--nomerge", &params.merge_smooth_corners},
        {"--restrict", "--norestrict", &params.restrict_params},
        {"--usehwidths", "--nohwidths", &params.use_h_widths},
        {"--arclength", "--noarclength", &params.arclength_sampling},
        {"--uniform-holes", "--no-uniform-holes", &params.uniform_hole_sampling},
        {"--compatible-twists", "--no-compatible-twists", &params.compatible_corner_twists},
        {"--compatible-derivatives", "--no-compatible-derivatives", &params.compatible_corner_derivatives},
        {"--simple-domain", "--no-simple-domain", &params.simple_domain},
        {"--mergeinnerc1", "--nomergeinnerc1", &params.merge_inner_c1},
        {"--legacycut", "--nolegacycut", &params.legacy_periodic_cut},
        {"--basemu", "--cornermu", &params.base_refined_mu},
        {"--lsqbase", "--jetbase", &params.base_least_squares},
        {"--displacement", "--nodisplacement", &params.displacement},
        {"--init-placement", "--no-init-placement", &params.ribbon_init_placement},
        {"--fit-relative", "--fit-absolute", &params.hole_fit.relative},
        {"--fit-rotate", "--fit-no-rotate", &params.hole_fit.rotate},
        {"--arc-s", "--no-arc-s", &params.implicit_arc_length},
        {"--angle-corners", "--no-angle-corners", &params.implicit_angle_weighted_corners},
        {"--arc-samples", "--no-arc-samples", &params.simple_domain_arc_samples},
        {"--ng1", "--g1", &approximate},
    };
    struct Value {
        const char* name;
        double* target;
    };
    // (Whole numbers, read as the other values and converted below.)
    double fit_iterations = double(params.hole_fit.max_iterations);
    double line_order = double(params.implicit_line_blend_order), parabola_order = double(params.implicit_parabola_blend_order),
           cut_fade_order = double(params.implicit_cut_fade_order), delta_power = double(params.implicit_reversed_delta_power);
    double fit_diameter_stride = double(params.hole_fit.diameter_stride);
    const Value values[] = {
        {"--target-length", &params.target_length},
        {"--deform", &params.deform_value},
        {"--inner-scale", &params.global_inner_loop_scale},
    };
    // As `values`, but not settable by bare numbers.
    const Value named_values[] = {
        {"--ng1-tolerance", &params.ng1_tolerance},
        {"--pullback", &params.implicit_pullback},
        {"--hole-partner", &params.implicit_hole_partner},
        {"--min-ellipse", &params.simple_domain_min_ellipse},
        {"--foot-softness", &params.implicit_foot_softness},
        {"--blend-power", &params.implicit_blend_power},
        {"--shepard-power", &params.implicit_shepard_power},
        {"--deviation-threshold", &params.implicit_deviation_threshold},
        {"--cut-fade", &params.implicit_cut_fade},
        {"--line-order", &line_order},
        {"--parabola-order", &parabola_order},
        {"--cut-fade-order", &cut_fade_order},
        {"--delta-power", &delta_power},
        {"--seam-band", &params.implicit_reversed_band},
        {"--reversed-reach", &params.implicit_reversed_reach},
        {"--merge-angle", &params.merge_angle_tolerance},
        {"--min-bulge", &params.simple_domain_min_bulge},
        {"--min-reverse-bulge", &params.simple_domain_min_reverse_bulge},
        {"--mesh-angle", &params.mesh_min_angle},
        {"--mesh-area", &params.mesh_area_factor},
        {"--fit-damping", &params.hole_fit.damping},
        {"--fit-step-tolerance", &params.hole_fit.step_tolerance},
        {"--fit-cost-tolerance", &params.hole_fit.cost_tolerance},
        {"--fit-iterations", &fit_iterations},
        {"--fit-diameter-stride", &fit_diameter_stride},
        {"--alpha", &constraints.alpha},
        {"--beta", &constraints.beta},
    };
    const size_t num_values = sizeof(values) / sizeof(values[0]);

    bool have_filename = false;
    size_t bare_numbers = 0;
    for (int i = 1; i < argc; ++i) {
        const std::string arg = argv[i];
        if (arg == "-h" || arg == "--help") {
            printUsage(argv[0]);
            return 0;
        }
        bool matched = false;
        if (arg == "--c0merge" || arg == "--c1merge" || arg == "--c2merge") {
            params.merge_continuity = arg[3] - '0';
            continue;
        }
        for (const Flag& f : flags) {
            if (arg == f.on || arg == f.off) {
                *f.target = (arg == f.on);
                if (f.target == &params.base_refined_mu) {
                    mu_given = true;
                }
                matched = true;
            }
        }
        for (const Value& v : values) {
            if (arg == v.name) {
                if (i + 1 >= argc || !parseNumber(argv[i + 1], *v.target)) {
                    std::cerr << "Error: " << arg << " needs a number" << std::endl;
                    return 1;
                }
                ++i;
                matched = true;
            }
        }
        for (const Value& v : named_values) {
            if (arg == v.name) {
                if (i + 1 >= argc || !parseNumber(argv[i + 1], *v.target)) {
                    std::cerr << "Error: " << arg << " needs a number" << std::endl;
                    return 1;
                }
                if (v.target == &constraints.alpha && !(constraints.alpha > 0.0)) {
                    std::cerr << "Error: --alpha must be positive (the ribbon would turn over)" << std::endl;
                    return 1;
                }
                if (v.target == &constraints.alpha || v.target == &constraints.beta) {
                    constraints.constant = true;
                    use_constraints = true;
                }
                ++i;
                matched = true;
            }
        }
        if (arg == "--ng1-refinements") {
            if (i + 1 >= argc || !parseCount(argv[i + 1], params.ng1_max_refinements)) {
                std::cerr << "Error: " << arg << " needs a non-negative integer" << std::endl;
                return 1;
            }
            ++i;
            continue;
        }
        if (arg == "--placement") {
            const std::string value = i + 1 < argc ? argv[i + 1] : "";
            if (value != "alphabeta" && value != "alpha") {
                std::cerr << "Error: " << arg << " needs alphabeta or alpha" << std::endl;
                return 1;
            }
            params.init_placement_alpha_only = value == "alpha";
            ++i;
            continue;
        }
        if (arg == "--placement-pins") {
            if (i + 1 >= argc || !parseCount(argv[i + 1], params.init_placement_pinned_ends) ||
                params.init_placement_pinned_ends > 2) {
                std::cerr << "Error: " << arg << " needs a count (0, 1 or 2)" << std::endl;
                return 1;
            }
            ++i;
            continue;
        }
        if (arg == "--cv") {
            // loop,side,s,alpha,beta or loop,side,s,x,y,z
            std::vector<double> numbers;
            std::string token;
            bool valid = i + 1 < argc;
            const std::string list = valid ? std::string(argv[i + 1]) + "," : "";
            for (const char c : list) {
                if (c == ',') {
                    double number = 0.0;
                    valid = valid && parseNumber(token, number);
                    numbers.push_back(number);
                    token.clear();
                }
                else {
                    token += c;
                }
            }
            valid = valid && (numbers.size() == 5 || numbers.size() == 6) && numbers[0] >= 0.0 &&
                    numbers[1] >= 0.0 && numbers[0] == std::floor(numbers[0]) && numbers[1] == std::floor(numbers[1]);
            if (!valid) {
                std::cerr << "Error: " << arg << " needs loop,side,s,alpha,beta or loop,side,s,x,y,z" << std::endl;
                return 1;
            }
            libcdgbs::ExampleConstraints::Edit edit;
            edit.loop = size_t(numbers[0]);
            edit.side = size_t(numbers[1]);
            edit.s = numbers[2];
            edit.as_vector = numbers.size() == 6;
            if (edit.as_vector) {
                edit.vector = Geometry::Vector3D(numbers[3], numbers[4], numbers[5]);
            }
            else {
                edit.alpha = numbers[3];
                edit.beta = numbers[4];
            }
            constraints.edits.push_back(edit);
            use_constraints = true;
            ++i;
            continue;
        }
        // Not part of `values`: these are not settable by bare numbers.
        if (arg == "--cross-degree") {
            if (i + 1 >= argc || !parseCount(argv[i + 1], params.cross_degree)) {
                std::cerr << "Error: " << arg << " needs a non-negative integer" << std::endl;
                return 1;
            }
            ++i;
            continue;
        }
        if (arg == "--template") {
            size_t depth = 0;
            if (i + 1 >= argc || !parseCount(argv[i + 1], depth) || depth < 4 || depth > 10) {
                std::cerr << "Error: " << arg << " needs a depth from 4 to 10" << std::endl;
                return 1;
            }
            template_options.depth = int(depth);
            use_template = true;
            ++i;
            continue;
        }
        if (arg == "--interior-mu" || arg == "--no-interior-mu") {
            template_options.interior_mu = arg == "--interior-mu";
            continue;
        }
        if (arg == "--subdivision") {
            template_options.kind = libcdgbs::TemplatePatchOptions::Kind::Subdivision;
            continue;
        }
        if (arg == "--hybrid" || arg == "--nohybrid") {
            template_options.kind = arg == "--hybrid" ? libcdgbs::TemplatePatchOptions::Kind::Hybrid
                                                      : libcdgbs::TemplatePatchOptions::Kind::Template;
            continue;
        }
        if (arg == "--foot-s" || arg == "--blended-s" || arg == "--confocal-s" || arg == "--confocal-bezier-s" ||
            arg == "--confocal-shepard-s" || arg == "--calibrated-s") {
            params.implicit_side_parameter = arg == "--foot-s" ? libcdgbs::SimpleDomain::SideParameter::Foot
                                             : arg == "--confocal-s" ? libcdgbs::SimpleDomain::SideParameter::Confocal
                                             : arg == "--confocal-bezier-s" ? libcdgbs::SimpleDomain::SideParameter::ConfocalBezier
                                             : arg == "--confocal-shepard-s" ? libcdgbs::SimpleDomain::SideParameter::ConfocalShepard
                                             : arg == "--calibrated-s" ? libcdgbs::SimpleDomain::SideParameter::Calibrated
                                                               : libcdgbs::SimpleDomain::SideParameter::Blended;
            continue;
        }
        if (arg == "--reparameterize") {
            const std::string kind = i + 1 < argc ? argv[++i] : "";
            if (kind != "parabola" && kind != "arc" && kind != "ribbon" && kind != "none") {
                std::cerr << "Error: " << arg << " needs parabola, arc, ribbon or none" << std::endl;
                return 1;
            }
            params.implicit_reparameterization = kind == "parabola" ? libcdgbs::SimpleDomain::Reparameterization::Parabola
                                                 : kind == "arc" ? libcdgbs::SimpleDomain::Reparameterization::ArcLength
                                                 : kind == "ribbon" ? libcdgbs::SimpleDomain::Reparameterization::Ribbon
                                                                    : libcdgbs::SimpleDomain::Reparameterization::None;
            continue;
        }
        if (arg == "--domain-type") {
            const std::string kind = i + 1 < argc ? argv[++i] : "";
            if (kind != "curved" && kind != "polygonal" && kind != "regular") {
                std::cerr << "Error: " << arg << " needs curved, polygonal or regular" << std::endl;
                return 1;
            }
            params.domain_type = kind == "polygonal" ? libcdgbs::SurfGBS::POLYGONAL : kind == "regular" ? libcdgbs::SurfGBS::REGULAR : libcdgbs::SurfGBS::CURVED;
            continue;
        }
        if (arg == "--fit-by-distance" || arg == "--fit-by-parameter") {
            params.simple_domain_fit = arg == "--fit-by-distance" ? libcdgbs::SimpleDomain::Options::Fit::Distance
                                                                  : libcdgbs::SimpleDomain::Options::Fit::Parameter;
            continue;
        }
        if (arg == "--calibration") {
            const std::string kind = i + 1 < argc ? argv[++i] : "";
            if (kind != "spline" && kind != "direct") {
                std::cerr << "Error: --calibration needs spline or direct" << std::endl;
                return 1;
            }
            params.implicit_calibration = kind == "direct" ? libcdgbs::SimpleDomain::Calibration::Direct : libcdgbs::SimpleDomain::Calibration::Spline;
            continue;
        }
        if (arg == "--calibration-ends") {
            const std::string kind = i + 1 < argc ? argv[++i] : "";
            if (kind != "clamped" && kind != "linear" && kind != "quadratic") {
                std::cerr << "Error: --calibration-ends needs clamped, linear or quadratic" << std::endl;
                return 1;
            }
            params.implicit_calibration_ends = kind == "clamped" ? libcdgbs::SimpleDomain::CalibrationEnds::Clamped
                                               : kind == "linear" ? libcdgbs::SimpleDomain::CalibrationEnds::Linear
                                                                  : libcdgbs::SimpleDomain::CalibrationEnds::Quadratic;
            continue;
        }
        if (arg == "--far-sides") {
            const std::string value = i + 1 < argc ? argv[i + 1] : "";
            using FarSides = libcdgbs::SimpleDomain::FarSides;
            if (value == "m8") { params.implicit_far_sides = FarSides::M8; }
            else if (value == "pullback") { params.implicit_far_sides = FarSides::Pullback; }
            else {
                std::cerr << "Error: --far-sides needs pullback or m8" << std::endl;
                return 1;
            }
            ++i;
            continue;
        }
        if (arg == "--hole-distance") {
            const std::string value = i + 1 < argc ? argv[i + 1] : "";
            using HoleDistance = libcdgbs::SimpleDomain::HoleDistance;
            if (value == "euc") { params.implicit_hole_distance = HoleDistance::Euclidean; }
            else if (value == "alg") { params.implicit_hole_distance = HoleDistance::Algebraic; }
            else if (value == "grad") { params.implicit_hole_distance = HoleDistance::AlgebraicGradient; }
            else if (value == "rad") { params.implicit_hole_distance = HoleDistance::Radial; }
            else {
                std::cerr << "Error: --hole-distance needs euc, alg, grad or rad" << std::endl;
                return 1;
            }
            ++i;
            continue;
        }
        if (arg == "--hole-weight") {
            const std::string value = i + 1 < argc ? argv[i + 1] : "";
            using HoleWeight = libcdgbs::SimpleDomain::HoleWeight;
            if (value == "partner") { params.implicit_hole_weight = HoleWeight::Partner; }
            else if (value == "square") { params.implicit_hole_weight = HoleWeight::Square; }
            else {
                std::cerr << "Error: --hole-weight needs partner or square" << std::endl;
                return 1;
            }
            ++i;
            continue;
        }
        if (arg == "--line-distance") {
            const std::string value = i + 1 < argc ? argv[i + 1] : "";
            using LineDistance = libcdgbs::SimpleDomain::LineDistance;
            if (value == "smooth") { params.implicit_line_distance = LineDistance::Smooth; }
            else if (value == "segment") { params.implicit_line_distance = LineDistance::Segment; }
            else {
                std::cerr << "Error: --line-distance needs smooth or segment" << std::endl;
                return 1;
            }
            ++i;
            continue;
        }
        if (arg == "--reversed-overlap") {
            const std::string value = i + 1 < argc ? argv[i + 1] : "";
            using ReversedOverlap = libcdgbs::SimpleDomain::ReversedOverlap;
            if (value == "normals") { params.implicit_reversed_overlap = ReversedOverlap::Normals; }
            else if (value == "quarters") { params.implicit_reversed_overlap = ReversedOverlap::Quarters; }
            else {
                std::cerr << "Error: --reversed-overlap needs normals or quarters" << std::endl;
                return 1;
            }
            ++i;
            continue;
        }
        if (arg == "--reversed-distance") {
            const std::string value = i + 1 < argc ? argv[i + 1] : "";
            using ReversedDistance = libcdgbs::SimpleDomain::ReversedDistance;
            if (value == "capped") { params.implicit_reversed_distance = ReversedDistance::Capped; }
            else if (value == "straightened") { params.implicit_reversed_distance = ReversedDistance::Straightened; }
            else {
                std::cerr << "Error: --reversed-distance needs capped or straightened" << std::endl;
                return 1;
            }
            ++i;
            continue;
        }
        if (arg == "--reversed-continuation") {
            const std::string value = i + 1 < argc ? argv[i + 1] : "";
            using ReversedContinuation = libcdgbs::SimpleDomain::ReversedContinuation;
            if (value == "tangent") { params.implicit_reversed_continuation = ReversedContinuation::Tangent; }
            else if (value == "faded") { params.implicit_reversed_continuation = ReversedContinuation::Faded; }
            else {
                std::cerr << "Error: --reversed-continuation needs tangent or faded" << std::endl;
                return 1;
            }
            ++i;
            continue;
        }
        if (arg == "--reversed-seam") {
            const std::string value = i + 1 < argc ? argv[i + 1] : "";
            using ReversedSeam = libcdgbs::SimpleDomain::ReversedSeam;
            if (value == "band") { params.implicit_reversed_seam = ReversedSeam::Band; }
            else if (value == "power") { params.implicit_reversed_seam = ReversedSeam::Power; }
            else {
                std::cerr << "Error: --reversed-seam needs band or power" << std::endl;
                return 1;
            }
            ++i;
            continue;
        }
        if (arg == "--reversed-cap") {
            const std::string value = i + 1 < argc ? argv[i + 1] : "";
            using ReversedCap = libcdgbs::SimpleDomain::ReversedCap;
            if (value == "blend") { params.implicit_reversed_cap = ReversedCap::Blend; }
            else if (value == "sinus") { params.implicit_reversed_cap = ReversedCap::Sinus; }
            else {
                std::cerr << "Error: --reversed-cap needs blend or sinus" << std::endl;
                return 1;
            }
            ++i;
            continue;
        }
        if (arg == "--implicit") {
            const std::string value = i + 1 < argc ? argv[i + 1] : "";
            using Distance = libcdgbs::SimpleDomain::Distance;
            if (value == "euc") { params.implicit_distance = Distance::Euclidean; }
            else if (value == "alg") { params.implicit_distance = Distance::Algebraic; }
            else if (value == "rad") { params.implicit_distance = Distance::Radial; }
            else {
                std::cerr << "Error: --implicit needs euc, alg or rad" << std::endl;
                return 1;
            }
            params.implicit_parameters = true;
            ++i;
            continue;
        }
        if (arg == "--template-type" || arg == "--template-interior") {
            const std::string value = i + 1 < argc ? argv[i + 1] : "";
            using Options = libcdgbs::TemplatePatchOptions;
            bool known = true;
            if (arg == "--template-type") {
                if (value == "auto") { template_options.type = Options::Type::Auto; }
                else if (value == "bezier") { template_options.type = Options::Type::Bezier; }
                else if (value == "bspline") { template_options.type = Options::Type::BSpline; }
                else { known = false; }
            }
            else {
                if (value == "smooth") { template_options.interior = Options::Interior::Smoothing; }
                else if (value == "elevate") { template_options.interior = Options::Interior::Elevation; }
                else if (value == "gbs") { template_options.interior = Options::Interior::GuideGBS; }
                else if (value == "biharmonic") { template_options.interior = Options::Interior::GuideBiharmonic; }
                else { known = false; }
            }
            if (!known) {
                std::cerr << "Error: " << arg << " needs "
                          << (arg == "--template-type" ? "auto, bezier or bspline"
                                                       : "smooth, elevate, gbs or biharmonic")
                          << std::endl;
                return 1;
            }
            ++i;
            continue;
        }
        if (arg == "--drawback") {
            if (i + 1 >= argc || !parseDrawbacks(argv[i + 1], uniform_drawback, params.drawback)) {
                std::cerr << "Error: " << arg << " needs a number in [0, 1], or a list of them"
                          << " (',' between sides, '/' or ';' between loops)" << std::endl;
                return 1;
            }
            ++i;
            continue;
        }
        if (matched) { continue; }
        double number = 0.0;
        if (parseNumber(arg, number)) {
            // Negative numbers also start with '-', so numbers are tried
            // before the unknown-option check.
            if (bare_numbers >= num_values) {
                std::cerr << "Error: unexpected number '" << arg << "'" << std::endl;
                return 1;
            }
            *values[bare_numbers++].target = number;
        }
        else if (arg[0] == '-') {
            std::cerr << "Error: unknown option '" << arg << "' (see --help)" << std::endl;
            return 1;
        }
        else if (!have_filename) {
            filename = arg;
            have_filename = true;
        }
        else {
            std::cerr << "Error: unexpected argument '" << arg << "' (see --help)" << std::endl;
            return 1;
        }
    }

    if (!(fit_iterations >= 0.0 && fit_iterations <= 1e6 && fit_iterations == std::floor(fit_iterations)) ||
        !(fit_diameter_stride >= 0.0 && fit_diameter_stride <= 1e6 && fit_diameter_stride == std::floor(fit_diameter_stride))) {
        std::cerr << "Error: --fit-iterations and --fit-diameter-stride need whole numbers, 0 or more" << std::endl;
        return 1;
    }
    params.hole_fit.max_iterations = int(fit_iterations);
    for (const double order : {line_order, parabola_order, cut_fade_order}) {
        if (!(order >= 1.0 && order <= 6.0 && order == std::floor(order))) {
            std::cerr << "Error: --line-order, --parabola-order and --cut-fade-order need a whole number from 1 to 6" << std::endl;
            return 1;
        }
    }
    params.implicit_line_blend_order = int(line_order);
    params.implicit_parabola_blend_order = int(parabola_order);
    params.implicit_cut_fade_order = int(cut_fade_order);
    params.implicit_reversed_delta_power = int(delta_power);
    params.hole_fit.diameter_stride = size_t(fit_diameter_stride);

    std::cout << "Example: " << filename << "\n"
              << "  target length  " << params.target_length << "\n"
              << "  deform value   " << params.deform_value << "\n"
              << "  inner scale    " << params.global_inner_loop_scale << "\n"
              << "  cross degree   " << params.cross_degree << (params.cross_degree == 0 ? " (as in the input)" : "") << "\n"
              << "  drawback       ";
    if (params.drawback.empty()) {
        std::cout << uniform_drawback << (uniform_drawback == 0.0 ? " (none)" : " (every side)");
    }
    else {
        for (size_t loop = 0; loop < params.drawback.size(); ++loop) {
            std::cout << (loop ? "/" : "");
            for (size_t side = 0; side < params.drawback[loop].size(); ++side) {
                std::cout << (side ? "," : "") << params.drawback[loop][side];
            }
        }
        std::cout << " (per side)";
    }
    std::cout << "\n"
              << std::boolalpha
              << "  merge          " << params.merge_smooth_corners << "\n"
              << "  merge angle    " << params.merge_angle_tolerance << "\n"
              << "  mesh           angle " << params.mesh_min_angle << ", area " << params.mesh_area_factor << "\n"
              << "  hole fit       " << params.hole_fit.max_iterations << " steps, damping " << params.hole_fit.damping
              << ", tolerances " << params.hole_fit.step_tolerance << " / " << params.hole_fit.cost_tolerance
              << ", relative " << params.hole_fit.relative << ", rotate " << params.hole_fit.rotate
              << ", diameter stride " << params.hole_fit.diameter_stride << "\n"
              << "  domain         " << (params.domain_type == libcdgbs::SurfGBS::POLYGONAL ? "polygonal" : params.domain_type == libcdgbs::SurfGBS::REGULAR ? "regular" : "curved") << "\n"
              << "  min bulge      " << params.simple_domain_min_bulge << " (out of the domain: " << params.simple_domain_min_reverse_bulge << ")\n"
              << "  parabola fit   " << (params.simple_domain_fit == libcdgbs::SimpleDomain::Options::Fit::Distance ? "by distance" : "by parameter")
              << ", samples " << (params.simple_domain_arc_samples ? "by arc length" : "at uniform parameters") << "\n"
              << "  side parameter " << (params.implicit_side_parameter == libcdgbs::SimpleDomain::SideParameter::Foot ? "foot"
                                         : params.implicit_side_parameter == libcdgbs::SimpleDomain::SideParameter::Confocal ? "confocal"
                                         : params.implicit_side_parameter == libcdgbs::SimpleDomain::SideParameter::ConfocalBezier ? "confocal Bezier"
                                         : params.implicit_side_parameter == libcdgbs::SimpleDomain::SideParameter::ConfocalShepard ? "confocal Shepard"
                                         : params.implicit_side_parameter == libcdgbs::SimpleDomain::SideParameter::Calibrated ? "calibrated" : "blended")
              << (params.implicit_arc_length ? ", by arc length" : "") << ", blend power " << params.implicit_blend_power
              << ", Shepard power " << params.implicit_shepard_power << "\n"
              << "  cut fade       " << params.implicit_cut_fade << "\n"
              << "  far sides      "
              << (params.implicit_far_sides == libcdgbs::SimpleDomain::FarSides::M8 ? "beyond two sides (M8)" : "beyond the neighbours") << ", pullback "
              << params.implicit_pullback << "\n"
              << "  holes          min ellipse " << params.simple_domain_min_ellipse << ", distance "
              << (params.implicit_hole_distance == libcdgbs::SimpleDomain::HoleDistance::Euclidean ? "Euclidean"
                  : params.implicit_hole_distance == libcdgbs::SimpleDomain::HoleDistance::Algebraic ? "algebraic"
                  : params.implicit_hole_distance == libcdgbs::SimpleDomain::HoleDistance::AlgebraicGradient ? "algebraic over gradient" : "radial")
              << ", weight "
              << (params.implicit_hole_weight == libcdgbs::SimpleDomain::HoleWeight::Partner ? "partner, r " : "square (partner not used: ")
              << params.implicit_hole_partner
              << (params.implicit_hole_weight == libcdgbs::SimpleDomain::HoleWeight::Partner ? "" : ")") << "\n"
              << "  corners        " << (params.implicit_angle_weighted_corners ? "by angle" : "plain") << "\n"
              << "  blend orders   line " << params.implicit_line_blend_order << ", parabola "
              << params.implicit_parabola_blend_order << ", cut fade " << params.implicit_cut_fade_order << "\n"
              << "  restrict       " << params.restrict_params << "\n"
              << "  merge joints   C" << params.merge_continuity << "\n"
              << "  use h-widths   " << params.use_h_widths << "\n"
              << "  arclength      " << params.arclength_sampling << "\n"
              << "  uniform holes  " << params.uniform_hole_sampling << "\n"
              << "  merge inner c1 " << params.merge_inner_c1 << "\n"
              << "  legacy cut     " << params.legacy_periodic_cut << "\n"
              << "  base mu        " << params.base_refined_mu << "\n"
              << "  lsq base       " << params.base_least_squares << "\n"
              << "  displacement   " << params.displacement << "\n"
              << "  init placement " << params.ribbon_init_placement
              << (params.ribbon_init_placement ? (params.init_placement_alpha_only ? " (alpha)" : " (alpha, beta)") : "")
              << "\n"
              << "  ribbon form    "
              << (approximate ? "approximate (NG1)" : "exact (G1)") << std::endl;
    params.constraint_form = approximate ? libcdgbs::ConstrainedRibbonOptions::Form::ApproxNG1
                                         : libcdgbs::ConstrainedRibbonOptions::Form::ExactG1;

    if (use_template && template_options.kind == libcdgbs::TemplatePatchOptions::Kind::Hybrid) {
        // The Hybrid GBS patch keeps the GBS exterior at the depth as
        // cross-degree, with weights that add up like the template's.
        params.cross_degree = size_t(template_options.depth);
        if (!params.displacement && !mu_given) {
            params.base_refined_mu = true;
        }
    }
    if (use_template && mu_given) {
        // The template's own blending functions follow the weights asked for.
        template_options.mu = params.base_refined_mu
                                  ? libcdgbs::TemplateBlendOptions::Mu::BaseRefined
                                  : libcdgbs::TemplateBlendOptions::Mu::Corner;
    }
    if (use_template) {
        std::cout << "  template       depth " << template_options.depth
                  << (template_options.kind == libcdgbs::TemplatePatchOptions::Kind::Hybrid
                          ? ", Hybrid GBS"
                          : template_options.kind ==
                                    libcdgbs::TemplatePatchOptions::Kind::Subdivision
                                ? ", Catmull-Clark subdivision"
                                : ", template patch")
                  << std::endl;
    }

    libcdgbs::Example example;
    return example.say_hello(filename, params, uniform_drawback,
                             use_template ? &template_options : nullptr,
                             use_constraints ? &constraints : nullptr) ? 0 : 1;
}
