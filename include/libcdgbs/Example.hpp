#pragma once
#include "SurfGBS.hpp"
#include "TemplatePatch.hpp"

namespace libcdgbs {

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
        /// @p template_options, if given, also builds the template patch (or
        /// the Hybrid GBS patch) and writes <name>_template.obj (the
        /// template on the patch), <name>_template_net.obj (its control
        /// net) and <name>_template_surf.obj (the patch).
        bool say_hello(const std::string& filename = "", const SurfGBS::InputParams& params = SurfGBS::InputParams(), double uniform_drawback = 0.0,
                       const TemplatePatchOptions* template_options = nullptr);
    };
}
