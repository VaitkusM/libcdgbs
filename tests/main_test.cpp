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
        << "  --inner-scale <x>       global scale of the inner loops [1]\n"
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
        << "  --restrict | --norestrict\n"
        << "                          restrict parameters to the adjacent segment\n"
        << "                          of a merged side [restrict]\n"
        << "  --c1merge | --c0merge   C1 or C0 merge of ribbons [c0merge]\n"
        << "  --usehwidths | --nohwidths\n"
        << "                          use h-widths [usehwidths]\n"
        << "  --arclength | --noarclength\n"
        << "                          arc-length boundary sampling [arclength]\n"
        << "  --mergeinnerc1 | --nomergeinnerc1\n"
        << "                          C1 merge of the inner loops [nomergeinnerc1]\n"
        << "  --legacycut | --nolegacycut\n"
        << "                          former traced-cut periodic s of the C1 inner\n"
        << "                          loops, for comparison only [nolegacycut]\n"
        << "  --basemu | --cornermu   weights of the control columns refined from\n"
        << "                          the base patch, or the corner weights on\n"
        << "                          the ribbon's own columns [cornermu]\n"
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

    struct Flag {
        const char* on;
        const char* off;
        bool* target;
    };
    const Flag flags[] = {
        {"--merge", "--nomerge", &params.merge_smooth_corners},
        {"--restrict", "--norestrict", &params.restrict_params},
        {"--c1merge", "--c0merge", &params.c1_merge},
        {"--usehwidths", "--nohwidths", &params.use_h_widths},
        {"--arclength", "--noarclength", &params.arclength_sampling},
        {"--mergeinnerc1", "--nomergeinnerc1", &params.merge_inner_c1},
        {"--legacycut", "--nolegacycut", &params.legacy_periodic_cut},
        {"--basemu", "--cornermu", &params.base_refined_mu},
        {"--lsqbase", "--jetbase", &params.base_least_squares},
        {"--displacement", "--nodisplacement", &params.displacement},
    };
    struct Value {
        const char* name;
        double* target;
    };
    const Value values[] = {
        {"--target-length", &params.target_length},
        {"--deform", &params.deform_value},
        {"--inner-scale", &params.global_inner_loop_scale},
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
              << "  restrict       " << params.restrict_params << "\n"
              << "  c1 merge       " << params.c1_merge << "\n"
              << "  use h-widths   " << params.use_h_widths << "\n"
              << "  arclength      " << params.arclength_sampling << "\n"
              << "  merge inner c1 " << params.merge_inner_c1 << "\n"
              << "  legacy cut     " << params.legacy_periodic_cut << "\n"
              << "  base mu        " << params.base_refined_mu << "\n"
              << "  lsq base       " << params.base_least_squares << "\n"
              << "  displacement   " << params.displacement << std::endl;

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
                             use_template ? &template_options : nullptr) ? 0 : 1;
}
