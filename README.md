# libcdgbs

libcdgbs is a C++17 library for multi-sided surface patches over curved,
multiply connected domains: the
[Curved Domain Generalized B-Spline (CD-GBS) patch](https://doi.org/10.1016/j.cagd.2021.102019)
and the constructions built on it.

A patch is defined by *ribbons*: B-spline surfaces that give the boundary
curve of a side and the cross-derivatives along it. The library builds a
planar domain from the boundary loops, computes local parameters for every
side on a triangle mesh of that domain, and evaluates the patch on the mesh.

## Contents

- [Features](#features)
- [Requirements](#requirements)
- [Building](#building)
- [Quick start](#quick-start)
- [Concepts](#concepts)
- [The pipeline](#the-pipeline)
- [Parameters](#parameters)
- [File formats](#file-formats)
- [The test driver](#the-test-driver)
- [Tests](#tests)
- [Project structure](#project-structure)
- [Known limitations](#known-limitations)
- [Changes in default behaviour](#changes-in-default-behaviour)
- [Roadmap](#roadmap)
- [License](#license)
- [References](#references)

Detailed documentation is in `doc/`:

| Page | Subject |
|---|---|
| [doc/loops-and-merging.md](doc/loops-and-merging.md) | Sides, merging of smooth corners, compatible corners, hole loops, closed ribbons |
| [doc/domain.md](doc/domain.md) | Domain generation, hole placement, meshing, the simplified domain |
| [doc/local-parameters.md](doc/local-parameters.md) | Harmonic and implicit local parameters, h-widths, deformation |
| [doc/blending.md](doc/blending.md) | Cross-degree, drawback, weights, Displacement GBS, biharmonic surface |
| [doc/constrained-ribbons.md](doc/constrained-ribbons.md) | Direction blends, control vectors, initial placement |
| [doc/templates.md](doc/templates.md) | Medial-axis templates, template patch, Hybrid GBS, subdivision |
| [doc/file-formats.md](doc/file-formats.md) | Input and output formats |

## Features

- GBS patches over curved domains with any number of sides and holes.
- Ribbons as clamped B-spline surfaces or, for a hole without corners, as
  one closed (periodic) B-spline ribbon.
- Local parameters either harmonic (solved on the domain mesh) or implicit
  (closed form, on a domain simplified to lines, parabolas, circles and
  ellipses).
- Displacement GBS patches and a biharmonic surface on the same input.
- Constrained ribbons: scaling and shearing of the cross-derivatives that
  keep the tangent planes, with control vectors and an initial placement.
- Interior control: medial-axis templates, template patches and Hybrid GBS
  patches.
- Input from six file formats or through the API (ribbons as
  [libgeom](https://github.com/salvipeter/libgeom) B-spline surfaces);
  output as [OpenMesh](https://www.graphics.rwth-aachen.de:9000/OpenMesh/OpenMesh)
  meshes, OBJ files and `.mgbs` files.

## Requirements

- A C++17 compiler (GCC, Clang or MSVC)
- CMake 3.25 or newer (the version the libgeom submodule requires)
- Git, to fetch the submodules

The dependencies are git submodules under `external/` and are built with the
library:

- [Eigen](https://gitlab.com/libeigen/eigen.git) (linear algebra)
- [Triangle](https://github.com/libigl/triangle) (domain triangulation)
- [OpenMesh](https://www.graphics.rwth-aachen.de:9000/OpenMesh/OpenMesh) (meshes)
- [libgeom](https://github.com/salvipeter/libgeom) (B-spline curves and surfaces)

## Building

```bash
git clone --recurse-submodules https://github.com/VaitkusM/libcdgbs.git
cd libcdgbs
mkdir build
cd build
cmake ..
cmake --build .
```

In a clone made without `--recurse-submodules`, run
`git submodule update --init --recursive` first. With MinGW on Windows,
configure with `cmake .. -G "MinGW Makefiles"`.

The build produces the static library (CMake target `libcdgbs`), the test driver
`libcdgbs_test` and the regression tests (see [Tests](#tests)). The public
headers are in `include/libcdgbs/`.

## Quick start

### From the command line

```bash
cd build
./libcdgbs_test ../examples/Pocket.cgb
./libcdgbs_test ../examples/VShape_hole.mgbs --target-length 2
```

The driver reads the file, evaluates the patch and writes, next to the
input, `<name>.obj` (the domain mesh), `<name>_surf.obj` (the patch) and
`<name>_out.mgbs` (the ribbons in use); with a simplified domain also
`<name>.dom` (its curves). See
[The test driver](#the-test-driver).

### From C++

```cpp
#include <libcdgbs/SurfGBS.hpp>

libcdgbs::SurfGBS surf;
libcdgbs::SurfGBS::InputParams params;
params.target_length = 2.0;               // edge length of the domain mesh

if (!surf.readMGBS("VShape_hole.mgbs", params)) { /* could not be read */ }
// or: surf.load_ribbons(ribbons, params);   // ribbons[loop][side]

surf.compute_domain_boundary();           // boundary loops developed into the plane
surf.compute_domain_mesh();               // triangulation of the domain
surf.compute_local_parameters();          // s and h of every side at every vertex
surf.compute_blend_functions();

libcdgbs::Mesh mesh;
surf.evaluate_mesh(mesh);                 // the patch: one point per domain vertex
surf.writeOBJ(mesh, "patch.obj");
```

## Concepts

- **Loops and sides.** The boundary of a patch consists of loops. Loop 0 is
  the outer one, the *perimeter*; every further loop bounds a *hole*. A loop
  consists of *sides*, each given by one ribbon. Data is indexed as
  `[loop][side]`.
- **Ribbon.** A B-spline surface `R(u, v)` (`Geometry::BSSurface` of
  libgeom, `SurfGBS::Ribbon`). Its control points form *columns* along the
  side (the `u` direction) and *layers* (also called rows) across it. Layer
  0 is the boundary curve; with layer 1 it fixes the first cross-derivative,
  and so on.
- **Local parameters.** For every side, two functions on the domain: the
  side parameter `s`, which runs along the side, and the distance parameter
  `h`, which is 0 on the side and grows into the domain.
- **Cross-degree.** The Bézier degree `d` of the blend functions in `h`. A
  ribbon with two layers defines the cross-derivative `d (P1 - P0)`.
- **The patch.** A point of the patch is the mean of the ribbons' control
  points, weighted by blend functions of `(s, h)` and normalized by the sum
  of the weights.
- **Smooth corners.** Consecutive Bézier ribbons (one span, same degree and
  number of layers) that join without a corner are merged into one side by
  default; a hole whose ribbons are all merged and close smoothly becomes
  one closed side
  ([doc/loops-and-merging.md](doc/loops-and-merging.md)).

## The pipeline

All steps are methods of `libcdgbs::SurfGBS` (`libcdgbs/SurfGBS.hpp`), called
in this order. Each uses the results of those before it.

| Step | Method | Result |
|---|---|---|
| Input | `readMGBS`, `readGBS`, `readNGBS`, `readCGB`, `readGBP`, `readMLP`, or `load_ribbons` | `ribbons`, `num_loops`, `num_sides`; smooth corners merged |
| Domain boundary | `compute_domain_boundary` | `boundary_points` (samples in 3D), `domain_boundary_curves` (in the plane), `h_widths` |
| Domain mesh | `compute_domain_mesh` | `meshDomain`, `domain_boundary_vertices` |
| Local parameters | `compute_local_parameters` | `s_coords`, `h_coords` and their deformed versions, per vertex as `[vertex][loop][side]` |
| Blend functions | `compute_blend_functions` | `blend_functions` |
| Evaluation | `evaluate_mesh(mesh, reset, type)` | the patch as a mesh with the connectivity of `meshDomain`; `type` is `SurfGBS::GBS` (default) or `SurfGBS::BIHARMONIC` |
| Output | `writeOBJ`, `writeMGBS` | files |

`load_ribbons_and_evaluate(ribbons, mesh, params, type)` runs the steps
from `load_ribbons` to `evaluate_mesh` in one call. It takes no per-side
cross-degrees or closed ribbons and returns nothing, so it does not report
a failure.

The readers and `load_ribbons` take a `SurfGBS::InputParams`, which holds
every parameter listed below. The reading functions return `false`, with a
message on `std::cerr` that names the file and the line, if the file cannot
be opened, is truncated, has something else where a number is expected, or
gives counts, degrees or knots that cannot be
([doc/file-formats.md](doc/file-formats.md#validation)); the object is then
left as it was. Of the computing steps,
`compute_local_parameters` and `evaluate_mesh` return `false` on failure
(a linear system that cannot be solved; with GBS, a vertex where every
blend is zero); the others always return `true`, and a triangulation that
fails throws `std::runtime_error`.

## Parameters

Fields of `SurfGBS::InputParams`, with the option of the test driver that
sets each and its default. Options written as `--a | --b` are switches; the
default is marked.

### Sides and merging — [doc/loops-and-merging.md](doc/loops-and-merging.md)

| Field | Driver option | Default | Meaning |
|---|---|---|---|
| `merge_smooth_corners` | `--merge` \| `--nomerge` | on | Merge consecutive ribbons that join smoothly into one side |
| `merge_angle_tolerance` | `--merge-angle <deg>` | 5 | Two ribbons join smoothly if the boundary turns by less than this angle |
| `merge_continuity` | `--c0merge` \| `--c1merge` \| `--c2merge` | 1 | Join merged ribbons C0 (every column kept), C1 (the control column at the joint dropped) or C2 (the joint knot removed once more) |
| `merge_inner_c1` | `--mergeinnerc1` \| `--nomergeinnerc1` | off | Treat the cubic Bézier ribbons of a hole as one C1 loop (earlier form of a hole without corners) |
| `legacy_periodic_cut` | `--legacycut` \| `--nolegacycut` | off | Former solve for the side parameter of such loops; for comparison only |

### Domain — [doc/domain.md](doc/domain.md)

| Field | Driver option | Default | Meaning |
|---|---|---|---|
| `target_length` | `--target-length <x>` | 3 | Edge length of the boundary samples and the domain mesh, in model units |
| `arclength_sampling` | `--arclength` \| `--noarclength` | on | Sample a side evenly by arc length, or by its curve parameter |
| `uniform_hole_sampling` | `--uniform-holes` \| `--no-uniform-holes` | off | Sample the holes at uniform parameters, with equal numbers of samples on their sides |
| `compatible_corner_derivatives` | `--compatible-derivatives` \| `--no-compatible-derivatives` | off | Change the ribbons that meet at a corner so that they have the control points of one net there: the end of the second row of each on the control point next to the corner of the other's curve (for equal degrees; over the end knot span of a side of several) |
| `compatible_corner_twists` | `--compatible-twists` \| `--no-compatible-twists` | off | ... and so that their twist points are one point (each gives way by half) |
| `global_inner_loop_scale` | `--inner-scale <x>` | 1 | Holes as projected (1 or above), shrunk about their centroids (between 0 and 1), or placed by a fit (0 or below) |
| `hole_fit.max_iterations` | `--fit-iterations <n>` | 100 | Fitted placement: most steps |
| `hole_fit.damping` | `--fit-damping <x>` | 0.001 | Fitted placement: initial damping |
| `hole_fit.step_tolerance` | `--fit-step-tolerance <x>` | 1e-9 | Fitted placement: stop when a step is shorter |
| `hole_fit.cost_tolerance` | `--fit-cost-tolerance <x>` | 1e-13 | Fitted placement: stop when a step lowers the cost by less than this times max(1, cost) |
| `hole_fit.relative` | `--fit-relative` \| `--fit-absolute` | relative | Fitted placement: residuals relative to the target distances, or absolute |
| `hole_fit.rotate` | `--fit-rotate` \| `--fit-no-rotate` | off | Fitted placement: let the holes turn as well as shift and shrink |
| `hole_fit.diameter_stride` | `--fit-diameter-stride <n>` | 5 | Fitted placement: distances across a hole from every n-th sample (0: none) |
| `mesh_min_angle` | `--mesh-angle <deg>` | 25 | Smallest angle of the mesh triangles (0: no bound; at most 33) |
| `mesh_area_factor` | `--mesh-area <x>` | 1 | Largest triangle area, as a multiple of the equilateral triangle of edge `target_length` |
| `domain_type` | `--domain-type <curved\|polygonal\|regular>` | curved | The shape of the domain: the developed boundary, a polygon with the side lengths and corner angles of the boundary, or a regular polygon (see [doc/domain.md](doc/domain.md#polygonal-domains)) |
| `simple_domain` | `--simple-domain` \| `--no-simple-domain` | off | Replace the domain by straight lines, parabolas and circles or ellipses (always done with `implicit_parameters`) |
| `simple_domain_min_ellipse` | `--min-ellipse <x>` | 0.05 | Simplified domain: a hole becomes an ellipse instead of a circle if the major axis of its best ellipse differs from the diameter of its circle by more than this fraction (see [doc/domain.md](doc/domain.md#elliptic-holes)) |
| `simple_domain_min_bulge` | `--min-bulge <x>` | 0.1 | Simplified domain: how far the middle control point of the fitted parabola must lie from the chord, towards the domain, as a fraction of the chord length, for the side to become a parabola |
| `simple_domain_min_reverse_bulge` | `--min-reverse-bulge <x>` | 0.01 | Simplified domain: the same for a side that curves out of the domain, which becomes a reversed parabola (see [doc/domain.md](doc/domain.md#reversed-parabolas)) |
| `simple_domain_fit` | `--fit-by-distance` \| `--fit-by-parameter` | by parameter | Simplified domain: fit the parabolas to the shape of the sides, or to samples at given parameters |
| `simple_domain_fit_iterations` | – | 200 | Simplified domain: most rounds of the fit by distance |
| `simple_domain_arc_samples` | `--arc-samples` \| `--no-arc-samples` | off | Simplified domain: place the samples of a parabolic side at equal arc lengths |

### Local parameters — [doc/local-parameters.md](doc/local-parameters.md)

| Field | Driver option | Default | Meaning |
|---|---|---|---|
| `use_h_widths` | `--usehwidths` \| `--nohwidths` | on | Limit how far the `h` of a side reaches along its neighbours (automatic h-widths) |
| `restrict_params` | `--restrict` \| `--norestrict` | off | Take the h-widths from the knots of the neighbours instead |
| `deform_value` | `--deform <x>` | 0 | Deformation of `h` on sides with more control columns than degree + 1 (0.5: none) |
| `deform_centers` | – | empty | Deformation centre per side, replacing the rule of `deform_value` |
| `implicit_parameters` | `--implicit <d>` | off | Implicit parameters on the simplified domain instead of the harmonic ones |
| `implicit_distance` | `--implicit euc` \| `alg` \| `rad` | radial | Implicit: how the distance from a parabolic side is measured |
| `implicit_line_distance` | `--line-distance smooth` \| `segment` | smooth | Implicit: how the distance from a straight side is measured: twice continuously differentiable, or the Euclidean distance from the segment |
| `implicit_reversed_distance` | `--reversed-distance capped` \| `straightened` | capped | Implicit: the distance from a parabola that bulges out of the domain: its implicit equation with caps beyond its ends (the three options below), or the distance from a straight side in a picture in which the arc is straight, which has no ridge in the hollow of the arc (see [doc/local-parameters.md](doc/local-parameters.md#the-straightened-distance)) |
| `implicit_reversed_reach` | `--reversed-reach <x>` | 0.75 | Implicit, straightened: how far from the arc it still matters, as a fraction of the length of its control polygon (0.05 to 10); beyond it the distance is that of the chord |
| `implicit_reversed_continuation` | `--reversed-continuation tangent` \| `faded` | tangent | Implicit, straightened: how the arc goes on beyond its ends in the picture: into its tangent there (it bends the other way on the way, and the iso-lines beside it ripple), or with its curvature faded out, straight a few degrees off the tangent |
| `implicit_reversed_cap` | `--reversed-cap blend` \| `sinus` | blend | Implicit, capped: the distance from a parabola that bulges out of the domain, beyond its ends: blended into the distance from the end, as for the other sides, or the caps of the note on such parabolas (see [doc/local-parameters.md](doc/local-parameters.md#reversed-parabolas)) |
| `implicit_reversed_overlap` | `--reversed-overlap normals` \| `quarters` | normals | Implicit: that distance where the caps of the two ends of such a parabola overlap: one blend by the two normals, or the rule of the note, with which a parabola that has a zone node in the domain is pulled towards its chord |
| `implicit_reversed_seam` | `--reversed-seam band` \| `power` | band | Implicit: how that distance is made of `q`, the implicit equation over its gradient, and `delta`, how far the point is beyond the strip of the arc: the note's `sqrt(q^2 + delta^2)` blended into `q` in a band next to the strip, or `(q^p + delta^p)^(1/p)` |
| `implicit_reversed_band` | `--seam-band <degrees>` | 6 | Implicit: the angle of that band, 1 to 90 |
| `implicit_reversed_delta_power` | `--delta-power <p>` | 4 | Implicit: that `p`: 2 (the note's distance), 4, 6 or 8 |
| `implicit_pullback` | `--pullback <x>` | 2 | Implicit: strength of the pullback on sides with an h-width below 1 (0: off) |
| `implicit_far_sides` | `--far-sides pullback` \| `m8` | pullback | Implicit: which sides the pullback takes as far: all but the two neighbours of the side, or all but the two sides on either side of it, as in "M8" (see [doc/local-parameters.md](doc/local-parameters.md#far-sides)) |
| `implicit_hole_distance` | `--hole-distance euc` \| `alg` \| `grad` \| `rad` | rad | Implicit: the distance from a hole: Euclidean, algebraic, algebraic over its gradient, or simple radial (see [doc/local-parameters.md](doc/local-parameters.md#holes)) |
| `implicit_hole_weight` | `--hole-weight partner` \| `square` | partner | Implicit: what a hole counts for in `h`: `1 / (d (d + r))`, or `1 / d^2` with the root in `h` of the hole |
| `implicit_hole_partner` | `--hole-partner <x>` | 1 | Implicit, weight with a partner: `r` as a multiple of the radius of the hole |
| `implicit_cut_fade` | `--cut-fade <x>` | 0 | Implicit: take the h-widths up gradually between 1 and 1 − x (0: off) |
| `implicit_angle_weighted_corners` | `--angle-corners` \| `--no-angle-corners` | off | Implicit: in `h`, count a corner of the perimeter by the angle under which the point sees its two sides |
| `implicit_line_blend_order` | `--line-order <k>` | 2 | Implicit: smoothness order (1 to 6) of the blend at the end of a straight side (smooth line distance) |
| `implicit_parabola_blend_order` | `--parabola-order <k>` | 2 | Implicit: smoothness order of the blend at the end of a parabola (algebraic and radial distances) |
| `implicit_cut_fade_order` | `--cut-fade-order <k>` | 1 | Implicit: smoothness order of the gradual take-up of the h-widths |
| `implicit_side_parameter` | `--blended-s` \| `--foot-s` \| `--confocal-s` \| `--confocal-bezier-s` \| `--confocal-shepard-s` \| `--calibrated-s` | blended | Implicit: what `s` of a side of the perimeter is |
| `implicit_calibration_order` | `--calibration-order <k>` | 2 | Implicit, with `--calibrated-s`: how many times continuously differentiable the factor is (2 to 6): the degree of its spline (3, 5, 7) and the order of the levelling beyond the ends of a side |
| `implicit_shepard_power` | `--shepard-power <p>` | 2 | Implicit, confocal Shepard `s`: the exponent of the distances in its weights |
| `implicit_reparameterization` | `--reparameterize parabola` \| `arc` \| `ribbon` | none | Implicit: `s` of every side through a spline of one variable fitted so that on the side it is the parameter of the side's curve, its arc length, or the parameter of the boundary curve |
| `implicit_deviation_threshold` | `--deviation-threshold <x>` | 0.2 | Implicit, confocal Bezier or Shepard `s`: the sides whose blended `s` deviates more than this from the side's own parameter take the confocal form |
| `implicit_foot_softness` | `--foot-softness <x>` | 0.5 | Implicit, foot or confocal `s`: softness of the clamp at the ends of the side |
| `implicit_arc_length` | `--arc-s` \| `--no-arc-s` | off | Implicit, foot, confocal or confocal Shepard `s`: parameter along a parabolic side by arc length |
| `implicit_blend_power` | `--blend-power <k>` | 1 | Implicit, foot or confocal `s`: exponent of its weight against the blended `s` |

### Blending and evaluation — [doc/blending.md](doc/blending.md)

| Field | Driver option | Default | Meaning |
|---|---|---|---|
| `cross_degree` | `--cross-degree <n>` | 0 | Bézier degree of the blends in `h`; 0 uses the cross-degree of the input |
| `drawback` | `--drawback <x>` or `<list>` | none | `h` value at which the blends of a side reach zero, per side. The driver applies a single `<x>` to every side. Through the API, a list that does not match the sides after merging is ignored with a warning |
| `base_refined_mu` | `--basemu` \| `--cornermu` | base-refined | Weights of the control columns refined from the base patch, or corner weights on the ribbon's own columns |
| `base_least_squares` | `--lsqbase` \| `--jetbase` | off | Base of a side by least squares, or by its end derivatives |
| `displacement` | `--displacement` \| `--nodisplacement` | off | Evaluate the Displacement GBS patch |

### Constrained ribbons — [doc/constrained-ribbons.md](doc/constrained-ribbons.md)

| Field | Driver option | Default | Meaning |
|---|---|---|---|
| `constraint_form` | `--g1` \| `--ng1` | exact (G1) | Constrained ribbon as the exact, degree-raised product, or approximated at the degree of the input |
| `ng1_tolerance` | `--ng1-tolerance <deg>` | 0.1 | Approximate form: largest accepted deviation of the tangent plane |
| `ng1_max_refinements` | `--ng1-refinements <n>` | 0 | Approximate form: how often the knots may be refined to meet the tolerance |
| `ng1_keep_end_derivatives` | – | off | Approximate form: keep the end derivatives of the second row as well |
| `ribbon_init_placement` | `--init-placement` \| `--no-init-placement` | off | Set scaling and shearing of every side from the domain (initial placement) |
| `init_placement_alpha_only` | `--placement alpha` \| `alphabeta` | both | Initial placement: set only the scaling |
| `init_placement_pinned_ends` | `--placement-pins <n>` | 0 | Initial placement: coefficients kept at each end of a side |

The template patches have their own options
(`TemplatePatchOptions`, [doc/templates.md](doc/templates.md)).

## File formats

| Extension | Content | Reader |
|---|---|---|
| `.mgbs` | Multi-loop GBS: B-spline ribbons with knots, cross-degree and layers; closed ribbons | `readMGBS` |
| `.gbs` | Single-loop GBS: B-spline ribbons with knots and cross-degree | `readGBS` |
| `.ngbs` | Multi-loop GBS with scalar functions for constrained ribbons | `readNGBS` |
| `.cgb` | Single-loop Bézier ribbons with a degree and a number of layers each | `readCGB` |
| `.gbp` | Generalized Bézier patch: one degree and a control net | `readGBP` |
| `.mlp` | Multi-loop Bézier ribbons with two layers | `readMLP` |

`writeMGBS` writes the ribbons in use, with their cross-degrees, as `.mgbs`;
`writeOBJ` writes a mesh; `writeDomain` writes the curves of a simplified
domain as `.dom`. Details and the format specifications:
[doc/file-formats.md](doc/file-formats.md).

## The test driver

```
./libcdgbs_test <example> [options]
```

- The format follows the extension of the input file. A name without one of
  the six extensions is tried with each of them, `.mgbs` first.
- Options can be given in any order. `./libcdgbs_test --help` lists all of
  them with their defaults; the parameter tables above name the option of
  every field that has one.
- For compatibility, up to three bare numbers are accepted and mean, in
  order, the target length, the deformation value and the inner-loop scale.
- Most parameters are printed at startup, as given on the command line
  (the cross-degree that `--hybrid` sets is not shown there).
- Existing output files are overwritten.

Output files are named after the input, without its extension:

| File | Content |
|---|---|
| `<name>.obj` | The domain mesh |
| `<name>.dom` | With a simplified domain (`--simple-domain`, `--implicit`): its lines, parabolas, circles and ellipses ([dom_format.txt](doc/format_specs/dom_format.txt)) |
| `<name>_surf.obj` | The patch |
| `<name>_out.mgbs` | The ribbons in use (after merging and rescaling), with the cross-degree in use |
| `<name>_template.obj`, `<name>_template_net.obj`, `<name>_template_surf.obj` | With `--template`: the template drawn on the patch, its control net, and the template patch (the Hybrid GBS patch with `--hybrid`, the subdivided control net with `--subdivision`) |

The driver also writes files of intermediate results into the current
directory: `h<loop><side>.obj` and `s<loop><side>.obj`, the domain mesh with
the `h` or `s` of that side as height (scaled by the diagonal of the
domain). It switches on the library's diagnostic output
(`SurfGBS::debug_outputs`) as well, which adds console messages and
`boundary_*.obj` (the boundary loops at the stages of the domain
generation), for a patch with holes `perimeter.obj` and
`boundary_proj_<loop>.obj`, and with `--legacycut` `cut_curve_<loop>.obj`.

Further options of the driver that are not fields of `InputParams`:

| Option | Meaning |
|---|---|
| `--alpha <x>`, `--beta <x>` | Constant scaling and shearing of the cross-derivative on every side |
| `--cv <loop>,<side>,<s>,<alpha>,<beta>` | Edit a control vector: set `alpha` and `beta` at parameter `s`. With six numbers, `<loop>,<side>,<s>,<x>,<y>,<z>`, the cross-derivative wanted there. May be repeated |
| `--template <depth>` | Also build the template patch of this depth (4 to 10) |
| `--hybrid` \| `--nohybrid` | The Hybrid GBS patch instead of the template patch. It sets the cross-degree of the whole run to the depth (the weights stay base-refined unless `--cornermu` is given), so `<name>_surf.obj` and `<name>_out.mgbs` change as well |
| `--subdivision` | The Catmull-Clark subdivision of the template's control net instead (depth 5 or more) |
| `--template-type auto` \| `bezier` \| `bspline` | Type of the template |
| `--template-interior smooth` \| `elevate` \| `gbs` \| `biharmonic` | How the interior control points of the template are set (`elevate`: Bézier type only; not used with `--subdivision`) |
| `--interior-mu` \| `--no-interior-mu` | Whether the interior rows of the template's blending functions carry the weights |

The template options have no effect without `--template`. Of `--hybrid`,
`--nohybrid` and `--subdivision` the last one given counts.

Examples:

```bash
./libcdgbs_test ../examples/Pocket.cgb --target-length 4 --c0merge
./libcdgbs_test ../examples/DoubleVB.gbs --implicit rad --fit-by-distance --confocal-s --arc-s
./libcdgbs_test ../examples/VShape_hole.mgbs --init-placement
./libcdgbs_test ../examples/VShape_hole.mgbs --template 5 --hybrid
```

## Tests

`ctest`, run in the build directory, runs the regression tests:

| Test | Source | Subject |
|---|---|---|
| `h_widths` | `tests/h_widths_test.cpp` | Automatic h-widths and h-widths from the knots |
| `blend_params` | `tests/blend_params_test.cpp` | Cross-degree, drawback, rescaling of ribbons |
| `periodic` | `tests/periodic_test.cpp` | Closed ribbons, merging on holes, parameters of the domain |
| `medial_template` | `tests/medial_template_test.cpp` | Medial-axis templates, template and Hybrid GBS patches |
| `base_refinement` | `tests/base_refinement_test.cpp` | Base-refined weights, Displacement GBS |
| `deformation` | `tests/deformation_test.cpp` | Deformation of the local parameters |
| `constrained_ribbon` | `tests/constrained_ribbon_test.cpp` | Constrained ribbons, control vectors, initial placement |
| `simple_domain` | `tests/simple_domain_test.cpp` | Simplified domain, implicit local parameters |
| `polygonal_domain` | `tests/polygonal_domain_test.cpp` | Polygonal and regular domains (`domain_type`) |
| `hole` | `tests/hole_test.cpp` | Elliptic holes of the simplified domain, the distances from a hole, the weight of a hole and the far sides in the implicit `h` |
| `hole_sampling` | `tests/hole_sampling_test.cpp` | `uniform_hole_sampling`: the samples of the holes, and the `s` of a hole as the angle around it |
| `corner_compatibility` | `tests/corner_compatibility_test.cpp` | Corners: the ribbons made to share their control points (derivatives and twists), also for sides of several spans |
| `c2_merge` | `tests/c2_merge_test.cpp` | `merge_continuity` = 2: merged sides and closed holes joined C2 |
| `readers` | `tests/reader_test.cpp` | The readers on truncated and damaged files |

The `readers` test gives the readers damaged files, so it limits itself: its
allocation functions refuse to go beyond 256 MB in use, and its running
time is limited (an alarm of four minutes in the test on POSIX systems, and
a time limit of five minutes in `ctest`).

One check of `medial_template` depends on rounding in the domain mesh and
can fail (see [Known limitations](#known-limitations)); all twelve pass at
present.

## Project structure

```
libcdgbs/
├── include/libcdgbs/   public headers
├── src/                sources
├── tests/              test driver (main_test.cpp) and regression tests
├── examples/           example input files
├── doc/                documentation; doc/format_specs: the file formats
├── external/           submodules: Eigen, Triangle, OpenMesh, libgeom
├── CMakeLists.txt
├── LICENSE
└── README.md
```

The main headers:

| Header | Content |
|---|---|
| `SurfGBS.hpp` | The patch: input, pipeline, parameters |
| `SimpleDomain.hpp` | The simplified domain and the implicit local parameters |
| `PolygonalDomain.hpp` | The polygons of the polygonal and regular domains |
| `ConstrainedRibbon.hpp` | Scalar functions and constrained ribbons |
| `MedialTemplate.hpp`, `TemplatePatch.hpp` | Medial-axis templates and the patches built on them |
| `LoopFlattener.hpp` | Development of boundary loops, placement of holes |
| `TriangleWrapper.hpp` | Triangulation of a domain |
| `Mesh.hpp` | The mesh type (OpenMesh) |
| `Example.hpp` | The pipeline of the test driver |
| `GeomUtil.hpp`, `MatrixUtil.hpp`, `Ribbon.hpp` | Helpers: point sets and loops, matrices, a B-spline ribbon wrapper |

## Known limitations

- One check of the `medial_template` test currently fails: "square hole:
  same structure for both orders". A hole with corners gives templates of
  different structure when its sides are given clockwise and when they are
  given counter-clockwise.
- With the `Lattice` refinement of the templates, the Coons patch of the
  quad at a reflex corner of the domain (the inner corner of an L, a corner
  of a hole) folds. From about depth 5 its innermost points can leave the
  domain, and a template with an edge outside the domain is refused. The
  tests cover such domains up to depth 4.
- The implicit local parameters need a perimeter of at least three sides and
  holes without corners, and the simplified domain (see the last item);
  where they cannot be computed, the harmonic ones are used, with a warning.
- With the Euclidean distance of the implicit parameters, the distance from
  a parabolic side that turns far can be measured to a point of the arc that
  is not the nearest one (the wrong root of a cubic is selected).
- Polygonal domains (`domain_type`) need a perimeter of at least three
  sides and a patch without holes; otherwise, and where the polygon of
  `POLYGONAL` would intersect itself, the curved domain is used, with a
  warning.
- A simplified domain that is not valid (loops that intersect each other or
  themselves, a hole outside the perimeter or inside another hole) is
  refused with a warning, and the curved domain is used instead.

## Changes in default behaviour

For users of earlier versions:

- A hole of the simplified domain becomes an ellipse instead of a circle if
  it is clearly longer than wide (`simple_domain_min_ellipse`, see
  [doc/domain.md](doc/domain.md#elliptic-holes)); this changes the domain,
  and with it the patch, whichever local parameters are used.
  `--min-ellipse inf` gives the earlier result.
- With the implicit parameters, a hole counts in `h` with the weight
  `1 / (d (d + r))` (`implicit_hole_weight`, see
  [doc/local-parameters.md](doc/local-parameters.md#holes)), and its own
  `h` has no square root; this changes the implicit parameters of every
  patch with holes. `--hole-weight square` gives the earlier result.

- With the implicit parameters, the distance from a straight side is a
  twice continuously differentiable one (`implicit_line_distance`, see
  [doc/local-parameters.md](doc/local-parameters.md#distances)), which
  removes the jumps of curvature that the patch had along the
  perpendiculars through the ends of straight sides. It changes the
  implicit parameters of every patch that has a straight side;
  `--line-distance segment` gives the earlier result.
- `c1_merge` (true or false) is now `merge_continuity` (0, 1 or 2), with
  the C2 form new; the default is the same, C1.
- Merged ribbons are joined C1 by default (`merge_continuity`); `--c0merge` gives
  the earlier result.
- Smooth corners are merged on holes as well, and a hole without a corner
  left becomes one closed ribbon.
- Two ribbons join smoothly if the boundary turns by less than 5 degrees
  (`merge_angle_tolerance`); the earlier threshold was 0.001 degrees.
- `restrict_params` now takes the h-widths from the knots and is off by
  default. Earlier it capped the window on a merged neighbour at its
  adjacent ribbon and was on by default. With Bézier ribbons, merged or
  not, and `use_h_widths` off, a single-loop patch has the same result as
  with the earlier option.
- The boundary sample at the edge of an h-width window belongs to the
  window, on the previous side as on the next. Earlier the edge sample of
  the window on the previous side was left out, so that a width of 1 was
  not the whole neighbour; results with h-widths in effect differ slightly
  (of the order of 1e-4 of the size of the patch), and the holes of a
  multi-loop patch can move by a similar amount.
- The helper patch that carries the holes into the domain has the
  automatic h-widths whatever the settings of the patch; earlier it capped
  its windows on merged perimeter sides.
- A constrained ribbon with a constant `alpha` and `beta = 0` keeps the
  degree and the knots of its ribbon: only the second control row is
  scaled. Earlier the exact form raised the degree and the knot
  multiplicities for such scalars as for any others: the same ribbon
  surface with more control columns, on which the blend functions of a
  patch depend. (The approximate form gave the same result as now, up to
  rounding.)
- The base-refined weights are the default (`base_refined_mu`). Patches of
  ribbons with more control columns than twice their layers differ from
  earlier results unless `--cornermu` is given.
- A closed ribbon with more control columns than its degree plus one is
  deformed by `deform_value`, as other sides are.

## Roadmap

- [ ] Patch types
  - [x] Generalized Bézier (GB) input, evaluated as a GBS patch of Bézier
        ribbons (without the central control point)
  - [x] Generalized B-spline (GBS)
  - [x] Displacement GBS
  - [x] Hybrid GBS
  - [x] Template patch, and its subdivision form
  - [x] Biharmonic surface on the same boundary data
  - [ ] Corner GBS
- [x] Multi-loop
  - [x] Bézier
  - [x] Clamped B-spline
  - [x] Periodic B-spline (one closed ribbon for a hole without corners)
- [x] Merging of sides across smooth corners (C0, C1 or C2 joints)
- [x] Hole placement: projected, scaled, fitted
- [x] Supported file types: MGBS, NGBS, CGB, GBS, MLP, GBP
- [ ] Local parameters
  - [x] Harmonic, with h-widths and deformation
  - [x] Implicit, on the simplified domain
  - [ ] Implicit for holes with corners and for perimeters of fewer than three sides
- [ ] Interior control point (the central control point of a file is stored
      and not used)
- [ ] Ribbon control points
- [x] MAT-based interior control
- [x] Control vectors (constrained ribbons, G1 and NG1, initial placement)
- [ ] Domain types
  - [x] Curved
  - [ ] Polygonal
  - [ ] Regular
- [ ] Weight (mu) types
  - [x] Corner
  - [x] Base-refined (degree elevation and knot insertion)
  - [ ] Middle-1

## License

libcdgbs is released under the MIT License, see [LICENSE](LICENSE).

The dependencies in `external/` carry their own licences: Eigen (MPL 2.0),
OpenMesh (3-clause BSD), libgeom (MIT) and Triangle. Triangle
is free for private, research and institutional use; its use in a commercial
product requires an arrangement with its author (see `external/Triangle/README`).

## References

```bibtex
@article{vaitkus2021multisided,
  author = {M{\'a}rton Vaitkus and Tam{\'a}s V{\'a}rady and P{\'e}ter Salvi and {\'A}goston Sipos},
  title = {Multi-sided B-spline surfaces over curved, multi-connected domains},
  journal = {Computer Aided Geometric Design},
  volume = {89},
  pages = {102019},
  year = {2021},
  publisher = {Elsevier},
  doi = {10.1016/j.cagd.2021.102019},
  url = {https://doi.org/10.1016/j.cagd.2021.102019}
}

@article{salvi2023constrained,
  author = {P{\'e}ter Salvi and M{\'a}rton Vaitkus and Tam{\'a}s V{\'a}rady},
  title = {Constrained modeling of multi-sided patches},
  journal = {Computers \& Graphics},
  volume = {114},
  pages = {86--95},
  year = {2023},
  doi = {10.1016/j.cag.2023.05.020},
  url = {https://doi.org/10.1016/j.cag.2023.05.020}
}

@article{vaitkus2024interior,
  author = {M{\'a}rton Vaitkus and P{\'e}ter Salvi and Tam{\'a}s V{\'a}rady},
  title = {Interior control structure for Generalized B{\'e}zier patches over curved domains},
  journal = {Computers \& Graphics},
  year = {2024}
}

@article{vaitkus2025general,
  author = {M{\'a}rton Vaitkus and P{\'e}ter Salvi and Tam{\'a}s V{\'a}rady},
  title = {A general framework for adding interior control to ribbon-based multi-sided surfaces},
  journal = {Computers \& Graphics},
  volume = {131},
  pages = {104322},
  year = {2025},
  doi = {10.1016/j.cag.2025.104322},
  url = {https://doi.org/10.1016/j.cag.2025.104322}
}

@misc{libcdgbs,
  title = {libcdgbs: Cross-platform C++ library for Curved Domain Generalized B-Spline (CD-GBS) patches},
  howpublished = {\url{https://github.com/VaitkusM/libcdgbs}},
  author = {M{\'a}rton Vaitkus},
  year = {2025}
}
```

The simplified domain and the implicit local parameters follow P. Salvi's
implementation (the `side-params` branch of
[his fork](https://github.com/salvipeter/libcdgbs)).
