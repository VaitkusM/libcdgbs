#pragma once
#include "SurfGBS.hpp"
#include "TemplatePatch.hpp"

namespace libcdgbs {

    /// Constrained ribbons in the test driver (ConstrainedRibbon.hpp).
    struct ExampleConstraints {
        /// Constant scalars for every side, set right after reading (so
        /// that the domain is built from the ribbons they give).
        bool constant = false;
        double alpha = 1.0, beta = 0.0;
        /// Control-vector edits, applied in order once the local
        /// parameters exist (after the initial placement, if that is on).
        struct Edit {
            size_t loop = 0, side = 0;
            double s = 0.5;
            bool as_vector = false;       ///< else: the values of alpha and beta
            double alpha = 1.0, beta = 0.0;
            Geometry::Vector3D vector;    ///< the cross derivative wanted at s
        };
        std::vector<Edit> edits;
    };

    class Example {
    public:
        SurfGBS gbs;
        /// Reads the input, builds the surface and writes the result files.
        /// @p filename may carry a supported extension (.mgbs, .gbs, .cgb,
        /// .ngbs, .gbp, .mlp), which selects the reader; without one, the
        /// extensions are tried in that order. Returns false if no input
        /// could be read. @p uniform_drawback (if not 0) is the drawback of
        /// every side, for when the number of sides is not known in
        /// advance; it is used only if params.drawback is empty. Per-side
        /// drawbacks that do not match the sides (after merging) or are
        /// outside [0, 1] are an error.
        /// If the domain is the simplified one, its curves are written as
        /// <name>.dom (writeDomain, SimpleDomain.hpp).
        /// @p template_options, if given, also builds the template patch (or
        /// the Hybrid GBS patch) and writes <name>_template.obj (the
        /// template on the patch), <name>_template_net.obj (its control
        /// net) and <name>_template_surf.obj (the patch).
        /// @p constraints, if given, sets scalar functions and control
        /// vectors (see ExampleConstraints). The scalars in effect and what
        /// the constrained ribbons became are printed whenever a side is
        /// constrained, also by the initial placement
        /// (InputParams::ribbon_init_placement) or by an .ngbs file.
        bool say_hello(const std::string& filename = "", const SurfGBS::InputParams& params = SurfGBS::InputParams(), double uniform_drawback = 0.0,
                       const TemplatePatchOptions* template_options = nullptr,
                       const ExampleConstraints* constraints = nullptr);
    };
}
