#include "libcdgbs/Example.hpp"
#include <algorithm>
#include <cctype>
#include <fstream>
#include <iostream>

namespace libcdgbs {
  namespace {
    typedef bool (SurfGBS::*Reader)(const std::string&, const SurfGBS::InputParams&);
    struct Format {
      const char* extension;
      Reader reader;
    };
    // Supported input formats; the order is the probing order for names
    // given without an extension.
    const Format formats[] = {
      {".mgbs", &SurfGBS::readMGBS},
      {".gbs", &SurfGBS::readGBS},
      {".cgb", &SurfGBS::readCGB},
      {".ngbs", &SurfGBS::readNGBS},
      {".gbp", &SurfGBS::readGBP},
      {".mlp", &SurfGBS::readMLP},
    };

    // The format whose extension the name ends with (case-insensitive),
    // or nullptr.
    const Format* formatOf(const std::string& filename) {
      const size_t dot = filename.find_last_of('.');
      if (dot == std::string::npos) { return nullptr; }
      std::string ext = filename.substr(dot);
      std::transform(ext.begin(), ext.end(), ext.begin(),
                     [](unsigned char c) { return char(std::tolower(c)); });
      for (const Format& f : formats) {
        if (ext == f.extension) { return &f; }
      }
      return nullptr;
    }
  }

  double bounding_box_diagonal(const Mesh& mesh) {
    double min_x = std::numeric_limits<double>::max();
    double max_x = std::numeric_limits<double>::lowest();
    double min_y = std::numeric_limits<double>::max();
    double max_y = std::numeric_limits<double>::lowest();
    double min_z = std::numeric_limits<double>::max();
    double max_z = std::numeric_limits<double>::lowest();

    for (const auto& v : mesh.vertices()) {
      const auto& pt = mesh.point(v);
      min_x = std::min(min_x, static_cast<double>(pt[0]));
      max_x = std::max(max_x, static_cast<double>(pt[0]));
      min_y = std::min(min_y, static_cast<double>(pt[1]));
      max_y = std::max(max_y, static_cast<double>(pt[1]));
      min_z = std::min(min_z, static_cast<double>(pt[2]));
      max_z = std::max(max_z, static_cast<double>(pt[2]));
    }

    return sqrt(pow(max_x - min_x, 2) + pow(max_y - min_y, 2) + pow(max_z - min_z, 2));
  }


  bool Example::say_hello(const std::string& input, const SurfGBS::InputParams& input_params, double uniform_drawback,
                          const TemplatePatchOptions* template_options, const ExampleConstraints* constraints) {
    // The drawbacks are applied after reading, when the sides are known,
    // so that a list that does not fit them is an error here rather than
    // a warning of the library.
    SurfGBS::InputParams params = input_params;
    params.drawback.clear();
    gbs = SurfGBS();
    gbs.debug_outputs = true;
    // The reader follows the extension. A name without a supported
    // extension is tried with each of them in turn (.mgbs first, the
    // former fixed choice). Output files are named after the input
    // without its extension.
    std::string filename = input; // without the extension
    std::string path = input;     // the file to read
    const Format* format = formatOf(input);
    if (format) {
      filename = input.substr(0, input.find_last_of('.'));
    }
    else {
      for (const Format& f : formats) {
        if (std::ifstream(input + f.extension).good()) {
          format = &f;
          path = input + f.extension;
          break;
        }
      }
      if (!format) {
        std::cerr << "Error: no input file found for '" << input << "' (tried";
        for (const Format& f : formats) { std::cerr << " " << f.extension; }
        std::cerr << ")" << std::endl;
        return false;
      }
    }
    std::cout << "Reading " << path << std::endl;
    if (!(gbs.*(format->reader))(path, params)) {
      std::cerr << "Error: could not read " << path << std::endl;
      return false;
    }
    if (constraints && constraints->constant) {
      // Constant scalars on every side, before the domain is built.
      for (size_t loop = 0; loop < gbs.num_loops; ++loop) {
        for (size_t side = 0; side < gbs.num_sides[loop]; ++side) {
          std::string problem;
          const RibbonScalars scalars = RibbonScalars::constant(
            gbs.direction_ribbon(loop, side), constraints->alpha, constraints->beta, 3, gbs.closed_side(loop));
          if (!gbs.set_constraint(loop, side, scalars, &problem)) {
            std::cerr << "Warning: " << problem << std::endl;
          }
        }
      }
      std::string problem;
      if (!gbs.apply_constraints(&problem)) {
        std::cerr << "Warning: constrained ribbons: " << problem << std::endl;
      }
    }
    if (!input_params.drawback.empty()) {
      if (!gbs.set_drawback(input_params.drawback)) {
        std::cerr << "Error: invalid per-side drawbacks for " << path << std::endl;
        return false;
      }
    }
    else if (!gbs.set_uniform_drawback(uniform_drawback)) {
      std::cerr << "Error: invalid drawback for " << path << std::endl;
      return false;
    }
    std::cout << "Drawbacks:";
    for (size_t loop = 0; loop < gbs.num_loops; ++loop) {
      std::cout << (loop ? " /" : "");
      for (size_t side = 0; side < gbs.num_sides[loop]; ++side) {
        std::cout << " " << gbs.side_drawback(loop, side);
      }
    }
    std::cout << std::endl;
    gbs.compute_domain_boundary();
    for (const SimpleDomain::Repair& repair : gbs.simple_domain_shape.repairs) {
        std::cout << "Note: side " << repair.side << " of the simplified domain, a parabola that bulges out of the domain, was ";
        if (repair.lambda > 0) {
            std::cout << "pulled towards its chord (lambda = " << repair.lambda << ")";
        } else {
            std::cout << "made its chord";
        }
        std::cout << (repair.behind_normal ? ": it passed behind the normal at one of its ends" : ": a zone node of its distance was in the domain")
                  << std::endl;
    }
    gbs.compute_domain_mesh();
    gbs.writeOBJ(gbs.meshDomain, filename + ".obj");
    if (gbs.simple_domain_applied) {
        // The curves of the simplified domain (after writeDomain of P. Salvi).
        std::ofstream dom(filename + ".dom");
        if (!writeDomain(gbs.simple_domain_shape, dom)) {
            std::cout << "Warning: " << filename << ".dom could not be written" << std::endl;
        }
    }
    gbs.compute_local_parameters();

    double diag = bounding_box_diagonal(gbs.meshDomain);
    for (size_t loop = 0; loop < gbs.num_loops; ++loop) {
      for (size_t side = 0; side < gbs.num_sides[loop]; ++side) {
        for (auto v : gbs.meshDomain.vertices()) {
          auto h = gbs.h_coords[v.idx()][loop][side];
          gbs.meshDomain.point(v)[2] = h*diag;
        }
        gbs.writeOBJ(gbs.meshDomain, std::string("h") + std::to_string(loop) + std::to_string(side) + std::string(".obj"));
        for (auto v : gbs.meshDomain.vertices()) {
          auto s = gbs.s_coords[v.idx()][loop][side];
          gbs.meshDomain.point(v)[2] = s*diag;
        }
        gbs.writeOBJ(gbs.meshDomain, std::string("s") + std::to_string(loop) + std::to_string(side) + std::string(".obj"));
      }
    }
    for (auto v : gbs.meshDomain.vertices()) {
      gbs.meshDomain.point(v)[2] = 0.0;
    }

    // Control-vector edits, after the initial placement (which
    // compute_local_parameters ran if it was asked for).
    if (constraints && !constraints->edits.empty()) {
      for (const auto& edit : constraints->edits) {
        std::string problem;
        bool ok = false;
        if (edit.as_vector) {
          ok = gbs.set_control_vector(edit.loop, edit.side, edit.s, edit.vector, true, &problem);
        }
        else if (edit.loop < gbs.num_loops && edit.side < gbs.num_sides[edit.loop]) {
          RibbonScalars scalars = gbs.side_scalars(edit.loop, edit.side);
          ScalarValue value;
          value.s = edit.s;
          value.alpha = edit.alpha;
          value.beta = edit.beta;
          ok = setScalarValues(scalars, value, true, &problem) &&
               gbs.set_constraint(edit.loop, edit.side, scalars, &problem);
        }
        else {
          problem = "no such side";
        }
        if (!ok) {
          std::cerr << "Error: control vector on loop " << edit.loop << " side " << edit.side << ": "
                    << problem << std::endl;
          return false;
        }
      }
      std::string problem;
      if (!gbs.apply_constraints(&problem)) {
        std::cerr << "Warning: constrained ribbons: " << problem << std::endl;
      }
    }
    if (!gbs.direction_ribbons.empty()) {
      // What the sides are blended with.
      std::cout << "Constrained ribbons ("
                << (gbs.constraint_form == ConstrainedRibbonOptions::Form::ExactG1 ? "exact, G1" : "approximate, NG1")
                << "):" << std::endl;
      for (size_t loop = 0; loop < gbs.num_loops; ++loop) {
        for (size_t side = 0; side < gbs.num_sides[loop]; ++side) {
          const RibbonScalars scalars = gbs.side_scalars(loop, side);
          double a_min = 1e300, a_max = -1e300, b_min = 1e300, b_max = -1e300;
          for (size_t i = 0; i <= 64; ++i) {
            const double t = double(i) / 64.0;
            a_min = std::min(a_min, scalars.alphaAt(t));
            a_max = std::max(a_max, scalars.alphaAt(t));
            b_min = std::min(b_min, scalars.betaAt(t));
            b_max = std::max(b_max, scalars.betaAt(t));
          }
          const auto& rib = gbs.ribbons[loop][side];
          std::cout << "  loop " << loop << " side " << side << ": alpha in [" << a_min << ", " << a_max
                    << "], beta in [" << b_min << ", " << b_max << "]; ribbon of degree "
                    << rib.basisU().degree() << " with " << rib.numControlPoints()[0] << " columns";
          if (loop < gbs.constraint_reports.size() && side < gbs.constraint_reports[loop].size() &&
              !gbs.constraint_reports[loop][side].built) {
            std::cout << " -- NOT BUILT, the input ribbon is used";
          }
          else if (loop < gbs.constraint_reports.size() && side < gbs.constraint_reports[loop].size() &&
              !gbs.constraint_reports[loop][side].exact) {
            const auto& report = gbs.constraint_reports[loop][side];
            std::cout << ", tangent plane off by at most " << report.max_angle << " degrees (mean "
                      << report.mean_angle << ", " << report.refinements << " refinement(s)"
                      << (report.within_tolerance ? "" : ", TOLERANCE NOT MET") << ")";
          }
          std::cout << std::endl;
        }
      }
    }

    gbs.compute_blend_functions();
    const bool evaluated = gbs.evaluate_mesh(gbs.meshSurface, true, SurfGBS::GBS);
    // Written even if the evaluation failed, to show where.
    gbs.writeOBJ(gbs.meshSurface, filename + "_surf.obj");
    gbs.writeMGBS(filename + "_out.mgbs");
    if (!evaluated) {
      std::cerr << "Error: the surface could not be evaluated everywhere" << std::endl;
    }

    if (template_options) {
      Mesh template_mesh;
      TemplatePatch patch;
      std::string error;
      if (!evaluateTemplatePatchMesh(gbs, *template_options, template_mesh, &patch, &error)) {
        std::cerr << "Error: template patch: " << error << std::endl;
        return false;
      }
      size_t interior = 0;
      for (int layer : patch.layers.layer) { interior += layer >= 2 ? 1 : 0; }
      std::cout << "Template: depth " << patch.tpl.depth << ", "
                << (patch.type == MedialTemplateOptions::Type::Bezier ? "Bezier" : "B-spline")
                << " type, " << patch.tpl.vertices.size() << " vertices (" << interior
                << " interior), " << patch.tpl.faces.size() << " faces" << std::endl;
      double fit = 0.0;
      for (double e : patch.exterior_fit.position_error) { fit = std::max(fit, e); }
      if (template_options->kind == TemplatePatchOptions::Kind::Subdivision) {
        std::cout << "Subdivision: " << patch.subdivision.rounds << " rounds, "
                  << patch.subdivision.quads.size() << " quads, largest distance of the boundary from the curves "
                  << patch.subdivision_boundary_error << std::endl;
      }
      else {
        std::cout << "Template exterior: largest deviation from the boundary curves " << fit << std::endl;
      }
      gbs.writeOBJ(template_mesh, filename + "_template_surf.obj");
      writeTemplateOBJ(patch, filename + "_template.obj", false);
      writeTemplateOBJ(patch, filename + "_template_net.obj", true);
    }

    // std::cout << "Hello from libcdgbs!" << std::endl;
    return evaluated;
  }
}
