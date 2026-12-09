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
is work in progress: the template is topological (vertices, edges and
faces over the domain, lifted to the surface), without blending functions
or control points yet.

The parametric medial axis is the set of domain points where the two
smallest distance parameters `h` of the sides are equal. It is extracted
exactly from the domain mesh (on each triangle the parameters are affine,
so the cells are found by clipping) and gives the depth-2 template: one
quad per domain corner and two quads per interior edge of the axis, with
transversal edges along curves of constant side parameter `s`.
`MedialTemplateOptions::euclidean` uses the distances to the sides in the
domain instead. Higher depths follow by a dual refinement, the topological
counterpart of degree elevation: for a four-sided domain depth `d` has the
topology of a Bézier control net of degree `d`.

```cpp
libcdgbs::TemplateDomain domain;
surf.template_domain(domain, &mesh);        // after compute_local_parameters
libcdgbs::MedialTemplateOptions options;
options.depth = 3;
std::string error;
auto tpl = libcdgbs::buildMedialTemplate(domain, options, &error);
```

Domains with holes are supported for the parametric template of depth 2:
the medial axis then has one cycle around every hole. A hole with corners
is treated like the perimeter. A periodic hole (one closed ribbon, or a C1
loop of Bézier ribbons) is one side without corners: its side quads form a
closed ring, separated by the feet of the skeleton vertices around it.
Higher depths and the Euclidean variant are refused on domains with holes
(the dual refinement is not aware of the holes), and so is a hole that is
too small for the domain mesh to resolve its surroundings.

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
  - [ ] Displacement GBS
  - [ ] Corner GBS
  - [ ] Hybrid GBS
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
- [ ] MAT-based interior control
- [ ] Control vectors
- [ ] Domain types:
  - [x] Curved
  - [ ] Polygonal
  - [ ] Regular
- [ ] mu types
  - [x] Corner
  - [ ] Degree elevated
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

@misc{libcdgbs,
  title = {libcdgbs: Cross-platform C++ library for Curved Domain Generalized B-Spline (CD-GBS) patches},
  howpublished = {\\url{https://github.com/VaitkusM/libcdgbs}},
  author={M{\'a}rton Vaitkus},
  year = {2025}
}
```
