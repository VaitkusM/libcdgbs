# libcdgbs

**libcdgbs** is a cross-platform C++ library implementing [Curved Domain Generalized B-Spline (CD-GBS) patches](https://doi.org/10.1016/j.cagd.2021.102019). It is built using CMake and supports external libraries including:

- [Eigen](https://gitlab.com/libeigen/eigen.git)
- [Triangle](https://github.com/libigl/triangle)
- [OpenMesh](https://www.graphics.rwth-aachen.de:9000/OpenMesh/OpenMesh)
- [libgeom](https://github.com/salvipeter/libgeom)

## ✨ Features

- Usable via libgeom-based API & file import.
- Export into OpenMesh format.

## 🧰 Requirements

- C++17 or newer
- CMake 3.15+
- GCC / Clang / MSVC
- Git (for cloning submodules)

## 🧱 Build Instructions

### 1. Clone the repository with submodules

```bash
git clone --recurse-submodules https://github.com/YOUR_USERNAME/libcdgbs.git
cd libcdgbs
```

If you forgot `--recurse-submodules`, run:

```bash
git submodule update --init --recursive
```

### 2. Build with CMake

#### On Linux/macOS:

```bash
mkdir build
cd build
cmake ..
cmake --build .
```

#### On Windows (MinGW):

```bash
mkdir build
cd build
cmake .. -G "MinGW Makefiles"
cmake --build .
```

### 3. Run the test

```bash
./libcdgbs_test [example] [options]
```

The input format follows the file extension (`.mgbs`, `.gbs`, `.cgb`,
`.ngbs`, `.gbp`, `.mlp`); a name without one is tried with each of these in
turn. Options may be given in any order; `./libcdgbs_test --help` lists
them. The effective parameters are printed at startup. For example:

```bash
./libcdgbs_test Pocket.cgb --target-length 4 --norestrict --usehwidths
```

`--cross-degree <n>` sets the Bézier degree of the blend functions in the
cross (h) direction. The default 0 uses the cross-degree of the input: the
h-degree stored in the file (`.mgbs`, `.gbs`, `.ngbs`), the ribbon degree
for `.cgb` and `.gbp`, and otherwise (`.mlp`, ribbons passed to the API
without degrees) `2 * layers - 1`. A side with `l` layers needs a
cross-degree of at least `l + 1` to keep tangent-plane continuity on the
other sides; lower values are used as given, with a warning.

If the cross-degree differs from that of the input, the ribbons are
rescaled so that the cross derivatives they define on the boundary stay
the same: with two layers the inner row moves to
`P0 + (d_input / d) * (P1 - P0)`, and deeper layers follow the same rule
for the higher derivatives (Bézier degree elevation or its inverse,
restricted to the given rows). The same is done, also without
`--cross-degree`, for a ribbon merged into a side of another cross-degree
(the side takes that of its first ribbon). The written `.mgbs` holds the
rescaled ribbons together with the cross-degree in use.

`--drawback <x>` limits the extent of the blend functions in the cross
direction: they are evaluated at `h / x`, so they reach zero at `h = x`
(`0 < x <= 1`; the default 0 means no drawback). The drawback is a
per-side parameter: a single value applies to every side, and a list
gives one value per side, with commas between the sides and `/` or `;`
between the loops (quote the latter in a shell), e.g.
`--drawback 0.5,0,0.3,0/0.2,0.2`. The sides are those after the merging of
smooth corners, in order; a list that does not match them is an error. A
side with 0 keeps its full extent. The surface is always the
blend-normalized sum, so the blends must still cover the domain: at least
one side should be without drawback (or the drawbacks large enough).
Where every blend is zero the surface is undefined; the evaluation reports
this as an error and leaves those vertices unevaluated.

Both are also fields of `SurfGBS::InputParams`: `cross_degree`, and
`drawback` as a `[loop][side]` list over the sides after merging (empty:
none; the library ignores a list of the wrong shape with a warning).
`SurfGBS::set_drawback` and `SurfGBS::set_uniform_drawback` set the
drawbacks after `load_ribbons`, when the sides are known. The biharmonic
evaluation follows both parameters in its boundary cross-derivatives.

The automatic h-widths are fractions of the neighbouring side's curve
parameter and are also computed for merged (multi-segment) neighbours;
`--restrict` caps the window on a merged neighbour at its adjacent
segment. The regression tests for this and for the cross-degree and
drawback parameters run with `ctest` in the build directory.

### Corner weights, base patch and Displacement GBS

The blend of a control column is weighted so that a ribbon does not
contribute on its two neighbouring sides. The *corner weights*
(`--cornermu`, `InputParams::base_refined_mu = false`) go to the ribbon's
own columns: the first ones (as many as the previous side has layers) get
α, the last ones β, the rest 1. On a side with several spans the middle
columns then carry the full weight and the blend sum of the patch rises
well above 1.

By default (`--basemu`, `InputParams::base_refined_mu`) the weights are
taken from the **base patch** instead. The base of a side with L layers has 2L control
columns: one Bézier span of degree 2L−1 (cubic for two layers) with the
ribbon's end points and end derivatives (`--lsqbase`: by least squares), or,
for a ribbon of lower degree, the ribbon with knots removed until 2L
columns are left. The corner weights are given to the columns of the base
and refined to the ribbon's columns by the matrix of degree elevation and
knot insertion. Every layer of a side then adds what its base would, so the
blend sum no longer depends on the knots of the ribbons. A ribbon with
fewer than 2L columns keeps the corner weights.

`--displacement` (`InputParams::displacement`) evaluates the
**Displacement GBS** patch: the base patch, whose weighted control points
are refined (which leaves it unchanged), plus the displacements of the
ribbons' control points from their refined bases, with the refined weights.
It interpolates the ribbons like the GBS patch and has the weights of the
base-refined option. Ribbons with fewer than 2L columns are degree-elevated
first. Details: `src/BaseRefinement.cpp`; `ctest` runs
`tests/base_refinement_test.cpp`.

Neither option changes a patch of Bézier ribbons of degree 2L−1. The
base-refined weights are the default (they were opt-in at first; results
for ribbons with more columns than 2L differ from earlier versions unless
`--cornermu` is given); the Displacement GBS patch is off by default.

### Deformation of the local parameters

After the parameters (s, h) of a side are solved, they can be deformed by a
bi-quadratic map of the unit square whose control points are those of the
identity except the centre (x, y):

    s -> s + 4 (x - 1/2) s (1 - s) h (1 - h)
    h -> h + 4 (y - 1/2) s (1 - s) h (1 - h)

The map keeps the four edges of the square, so the patch keeps its boundary
curves and the tangent planes along them; y changes how fast h leaves the
boundary, x slides the parameter lines along the side (the cross-derivative
of the ribbon then gains a component along the boundary). The blends, the
biharmonic surface and the template all use the deformed parameters.

By default a side with more control columns than its degree plus one has
the centre (1/2, `deform_value`) (`--deform`, default 0) and the other
sides are not deformed. `InputParams::deform_centers` gives a centre per
side instead ([loop][side], values in [0, 1]); (1/2, 1/2) is the identity.
Periodic sides are never deformed. `ctest` runs `tests/deformation_test.cpp`.

### Hole loops

An inner loop can be given in three ways:

- **With corners** (default): its sides are ordinary ribbons.
- **As a C1 loop of cubic Bézier ribbons** (`--mergeinnerc1`): the sides
  share one distance parameter and one periodic side parameter.
- **As one closed ribbon**, periodic in its side parameter: a general
  (non-uniform) periodic B-spline. In `.mgbs` files such a side is
  recognized by its unclamped knot line (`doc/format_specs/mgbs_format.txt`);
  in code, build it with `SurfGBS::makePeriodicRibbon` and mark its loop in
  the `periodic_loops` argument of `load_ribbons`.

The periodic side parameter of the last two is harmonic, equals the ribbon
parameter on its loop, and increases by exactly 1 around its own hole and
by 0 around any other hole; it is meaningful mod 1 only. It is computed
without a cut through the domain (`SurfGBS::solve_periodic_s`), so it does
not depend on where the loop's parameter starts. `ctest` runs the
regression test (`tests/periodic_test.cpp`).

The former solve, which traced a cut along the gradient of the distance
parameter, is still available for the C1 Bézier loops as `--legacycut`
(`InputParams::legacy_periodic_cut`), for comparison with earlier results
only: its jump across the cut has a fixed sign, so it is wrong for one of
the two directions of a loop (including `examples/threeloops.mlp`).

### Medial-axis templates

`libcdgbs/MedialTemplate.hpp` builds the quad template of a domain from
its medial axis, the first step towards an interior control structure. It
is work in progress: the template, the blending functions, the control
points, the (approximating) template patch and the interpolating Hybrid
GBS patch are there as library functions.

The parametric medial axis is the set of domain points where the two
smallest distance parameters `h` of the sides are equal. It is extracted
exactly from the domain mesh (on each triangle the parameters are affine,
so the cells are found by clipping) and gives the depth-2 template: one
quad per domain corner and two quads per interior edge of the axis, with
transversal edges along curves of constant side parameter `s`.
`MedialTemplateOptions::euclidean` uses the distances to the sides in the
domain instead. For a four-sided domain depth `d` has the topology of a
Bézier control net of degree `d`. Higher depths are produced in one of two
ways (`MedialTemplateOptions::refinement`):

- `Dual` (default): repeated dual refinement, the topological counterpart
  of degree elevation, with new vertices at face centroids.
- `Lattice`: subdivision of the depth-2 quads as in Section 4.2 of the 2025
  paper (Vaitkus et al., see the references): the edges are divided by arc
  length and the interior
  vertices come from the Coons patch of each curved quad, so the template
  follows curved boundaries and holes. `MedialTemplateOptions::type` selects
  the structure at odd depths: `Bezier` (that of the dual refinement) or
  `BSpline`, in which the foot edges between two side quads remain columns
  of the template, so that a periodic hole has the same columns at every
  depth. Known limitation: at a reflex corner the Coons patch folds, and
  from about depth 5 the result is refused there.
- `DualOnLattice`: the template of `Dual`, with its vertices, edges and
  faces in the same order, at the vertex positions and edge paths of the
  Bezier-type `Lattice` (`adoptTemplateGeometry`). For code that refers to
  template vertices by their index in the dual refinement. Where the
  lattice cannot be used, the positions of `Dual` stay and the reason goes
  to `options.log` (on a domain with holes this is an error instead).

```cpp
libcdgbs::TemplateDomain domain;
surf.template_domain(domain, &mesh);        // after compute_local_parameters
libcdgbs::MedialTemplateOptions options;
options.depth = 4;
options.refinement = libcdgbs::MedialTemplateOptions::Refinement::Lattice;
std::string error;
auto tpl = libcdgbs::buildMedialTemplate(domain, options, &error);
```

Domains with holes are supported for the parametric template: the medial
axis then has one cycle around every hole. A hole with corners is treated
like the perimeter. A periodic hole (one closed ribbon, or a C1 loop of
Bézier ribbons) is one side without corners: its side quads form a closed
ring, separated by the feet of the skeleton vertices around it. Depths
above 2 need the `Lattice` refinement there (the dual refinement is not
aware of the holes and is refused), the Euclidean variant is refused, and
so is a hole that is too small for the domain mesh to resolve its
surroundings.

`templateLayers` finds the control-net structure of a template: along
every side the vertices form `depth / 2 + 1` rows with the same columns in
each row. Rows 0 and 1 of a side are its exterior vertices (boundary curve
and cross-derivative), the vertices beyond them are interior.
`templateBlendFunctions` gives the blending functions at the vertices of
the domain mesh, for templates of depth 4 or more: the exterior functions
per side, row and column, and one interior function per interior vertex,
which share out the weight deficiency of the exterior ones (Eq. 6 of the
2024 paper, Eq. 10 of the 2025 paper). The `Bezier` type uses Bernstein
polynomials along the sides; the `BSpline` type cubic B-splines whose
knots are the side parameters of the template's columns, periodic on a
periodic side, with the paper's reparameterization of the distance
parameter (on the interior rows).

The control points and the patch follow Section 6 of the 2025 paper, for
both types:

- `fitTemplateExterior` sets the exterior control points by least-squares
  approximation of the boundary curves and cross derivatives, given as a
  `TemplateBoundary` (`SurfGBS::template_boundary` gives those of the
  ribbons). Bézier boundaries are reproduced by the Bézier type.
- `placeTemplateInterior` sets the interior control points by smoothing the
  control net (a power of a Laplacian with mean-value weights, the exterior
  fixed).
- `fitTemplateInteriorToGuide` moves them so that the patch approximates a
  guide surface given at the vertices of the domain mesh.
- `elevateTemplateControlPoints` sets all control points of a Bézier-type
  template by the progressive depth elevation of the 2024 paper (Section
  6.1): the degree elevation rule of Bézier surfaces applied per side from
  depth to depth, starting from the ribbons.
- `evaluateTemplatePatch` evaluates the patch at those vertices.

```cpp
auto layers = libcdgbs::templateLayers(*tpl, domain, &error);
libcdgbs::TemplateBlendOptions blend_options;       // Bezier or BSpline
auto blends = libcdgbs::templateBlendFunctions(*tpl, *layers, domain, blend_options, &error);
libcdgbs::TemplateControlPoints cps;
libcdgbs::fitTemplateExterior(*layers, *blends, surf.template_boundary(), cps, nullptr, &error);
libcdgbs::placeTemplateInterior(*tpl, *layers, *blends, domain, {}, cps, &error);
Geometry::PointVector points = libcdgbs::evaluateTemplatePatch(*layers, *blends, cps);
```

The template patch only approximates the ribbons. The **Hybrid GBS** patch
(Section 7.1 of the 2025 paper) interpolates them: it keeps the exterior of
the GBS patch (the input ribbons with their blends, at a cross-degree equal
to the depth of the template) and uses the template's interior functions
and control points in place of the normalization:

```cpp
params.cross_degree = depth;                 // before load_ribbons / read*
// ... domain, parameters, compute_blend_functions(), template, blends, cps ...
libcdgbs::TemplateExteriorPart exterior;
surf.gbs_exterior_part(exterior);
Geometry::PointVector points = libcdgbs::evaluateHybridPatch(*blends, cps.interior, exterior);
```

`fitHybridInteriorToGuide` is the guide-surface fit for it. Load the
ribbons with `base_refined_mu` (or `displacement`) for it: the blend sum of
the exterior is then that of the template's exterior functions, as the
paper assumes. With the default corner weights it exceeds 1 on sides with
several spans, where the interior control points would enter with a
negative weight.

All of this in one call, on a `SurfGBS` whose domain, parameters and blend
functions are computed (`libcdgbs/TemplatePatch.hpp`):

```cpp
libcdgbs::TemplatePatchOptions options;      // depth, type, kind, interior placement
options.depth = 4;
options.kind = libcdgbs::TemplatePatchOptions::Kind::Hybrid;
libcdgbs::Mesh mesh;
libcdgbs::TemplatePatch patch;               // template, blends, control points
std::string error;
libcdgbs::evaluateTemplatePatchMesh(surf, options, mesh, &patch, &error);
```

The type is chosen automatically unless set: Bézier if the domain has no
holes and every ribbon is a single Bézier span, B-spline otherwise.

The test driver does the same with `--template <depth>` (4 to 10), and
writes `<name>_template.obj` (the template drawn on the patch),
`<name>_template_net.obj` (its control net) and `<name>_template_surf.obj`
(the patch):

```sh
./libcdgbs_test VShape_hole.mgbs --template 4                       # template patch
./libcdgbs_test VShape_hole.mgbs --template 5 --hybrid              # Hybrid GBS
./libcdgbs_test Palack_V3.mgbs --template 4 --hybrid --template-interior gbs
```

`--subdivision` writes the Catmull-Clark subdivision of the template's
control net instead (depth 5 or more):

```sh
./libcdgbs_test VShape_hole.mgbs --template 6 --subdivision
```

The control net then has one point per template vertex. In the interior
the standard Catmull-Clark rules apply; every side is the uniform cubic
B-spline of its boundary row (between corners with the corners
interpolated and natural ends, closed around a periodic hole), fitted to
the boundary curve, and the second row is placed
along the cross derivative of the ribbon, so the surface approximates the
ribbons in position and tangent plane. `fitSubdivisionNet` and
`subdivideTemplateNet` (`src/TemplateSubdivision.cpp`) are the two steps.

The weights µ of the template's own blending functions follow
`TemplateBlendOptions::mu`: `Corner` (α on the first two columns of a side,
β on the last two, 1 between), `BaseRefined` (the weights [α, α, β, β] of
the side's cubic Bézier base refined to its columns, by knot insertion for
the B-spline type and by degree elevation for the Bézier type), or
`Default`, the rule of the papers (corner for the Bézier type,
base-refined for the B-spline type). `interior_mu` (default on) says
whether the interior rows carry µ as well. In the driver `--cornermu` and
`--basemu` select the rule for the template too, and `--no-interior-mu`
turns the interior weights off.

`--hybrid` sets the cross-degree to the depth and turns `--basemu` on
(unless `--cornermu` is given);
`--template-type auto|bezier|bspline` and
`--template-interior smooth|elevate|gbs|biharmonic` select the type and how
the interior control points are set.

The code reads only a `TemplateDomain` (points, triangles, boundary
polylines, the per-side `s` and `h` at the vertices, and the table of
loops), so it can be used without `SurfGBS`. `ctest` runs the regression
test (`tests/medial_template_test.cpp`).

---

## 🧩 Project Structure

```
libcdgbs/
├── include/           # Public headers
├── src/               # Source files
├── tests/             # Test executables
├── external/          # Submodules: Triangle, Eigen, OpenMesh, libgeom
├── examples/          # Test example files
├── docs/              # Documentation
├── CMakeLists.txt     # Main build config
└── README.md
```

---

## 📝 To-Do

- [ ] Patch types:
  - [x] Generalized Bézier (GB)
  - [x] Generalized B-spline (GBS)
  - [x] Displacement GBS
  - [ ] Corner GBS
  - [x] Hybrid GBS
- [ ] Multi-loop
  - [x] Bézier
  - [x] Clamped B-spline
  - [ ] Periodic B-spline
- [x] Support filetypes:
  - [x] MGBS
  - [x] NGBS
  - [x] CGB
  - [x] GBS
  - [x] MLP
  - [x] GBP
- [ ] Interior control point
- [ ] Ribbon control points
- [x] MAT-based interior control
- [ ] Control vectors
- [ ] Domain types:
  - [x] Curved
  - [ ] Polygonal
  - [ ] Regular
- [ ] mu types
  - [x] Corner
  - [x] Base-refined (degree elevation and knot insertion)
  - [ ] Middle-1

---

## 📜 License

MIT License. See [LICENSE](LICENSE) for full details.

## 📚 References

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
  howpublished = {\\url{https://github.com/VaitkusM/libcdgbs}},
  author={M{\'a}rton Vaitkus},
  year = {2025}
}
```
