# File formats

All formats are plain text: numbers separated by white space. Line breaks
matter in one place: in `.mgbs`, `.gbs` and `.ngbs` files every knot vector
stands on one line of its own, directly after the header line of its side
(the number of control columns is taken from that line: number of knots −
s-degree − 1). An `.ngbs` file starts with a `#` comment line. The exact
layouts are in [format_specs/](format_specs/).

## Input

| Extension | Reader | Loops | Ribbons | Cross-degree | Specification |
|---|---|---|---|---|---|
| `.mgbs` | `readMGBS` | several | B-spline with knots and any number of layers; closed ribbons | stored per side | [mgbs_format.txt](format_specs/mgbs_format.txt) |
| `.gbs` | `readGBS` | one | B-spline with knots and any number of layers | stored per side | [gbs_format.txt](format_specs/gbs_format.txt) |
| `.ngbs` | `readNGBS` | several | B-spline with knots, with scalar functions for constrained ribbons | stored per side | [ngbs_format.txt](format_specs/ngbs_format.txt) |
| `.cgb` | `readCGB` | one | Bézier, each with its degree and number of layers | the degree of the ribbon | [cgb_format.txt](format_specs/cgb_format.txt) |
| `.gbp` | `readGBP` | one | Bézier, from the control net of a Generalized Bézier patch of one degree | the degree of the patch | [gbp_format.txt](format_specs/gbp_format.txt) |
| `.mlp` | `readMLP` | several | Bézier with two layers | `2 * layers - 1` = 3 | [mlp_format.txt](format_specs/mlp_format.txt) |

Every reader takes the file name and a `SurfGBS::InputParams`, loads the
ribbons (merging smooth corners unless that is switched off) and returns
`true` — or `false`, with a message, if the file cannot be read or
`SurfGBS::load_ribbons` refuses its ribbons. The cross-degree of the input is used
unless `InputParams::cross_degree` sets another
([blending.md](blending.md#cross-degree)).

### Validation

A reader parses the whole file before it changes anything. It returns
`false`, with a message on `std::cerr` that names the file, the format and
the line, and leaves the `SurfGBS` object as it was, if

- the file cannot be opened, or ends before everything the format requires
  has been read;
- something that is not a finite number stands where a number is expected
  (also on a knot line, which may hold nothing but its knots);
- a number of loops, sides or layers is less than 1, the degree of a side
  along the boundary is less than 1 (in `.mlp`: a side has fewer than two
  control points), or a count is larger than the file could hold;
- an h-degree in the header of a side is outside -100 ... 100 (the limit is
  `read_util::max_cross_degree` in `src/ReadUtil.hpp`);
- the knots of a side are fewer than `2 * (s-degree + 1)`, decrease, or
  span no parameter interval;
- the `alpha` and `beta` functions of a side of an `.ngbs` file have a
  negative degree or fewer knots than their degree + 2;
- a closed ribbon of an `.mgbs` file does not meet its conditions (see the
  note below and the format specification), or the two resolutions at the
  end of an `.mgbs` file are missing.

The check is one of form. A file that passes can still describe ribbons
that do not make a patch (sides that do not meet, a loop of one side); such
input is not detected by the readers. Parts of a file that are not used are
checked only as far as they have to be read to reach what follows them.

Notes on what is read:

- **`.mgbs`.** A side whose knot line is not clamped is a closed (periodic)
  ribbon; it must be the only side of its loop, and the loop must not be
  the perimeter. The two resolutions at the end of the file must be present
  and are not used. An h-degree of 0, or a negative one, in the header of
  a side (also in `.gbs` and `.ngbs`) means "not given": `2 * layers - 1`
  is used.
- **`.gbs`.** The optional trailer after the `#` line can flag the last
  layer of a side as a row of "ribbon control points", which is not part of
  the blend surface; such layers are dropped (in `DoubleVB.gbs`, on four sides). The other
  values of the trailer and the four values at the start of the file are
  not used. A trailer that is not complete is ignored as a whole.
- **`.ngbs`.** The ribbons are direction blends, and the `alpha` and `beta`
  functions stored with them are applied as constraints
  ([constrained-ribbons.md](constrained-ribbons.md)): for a side whose
  functions differ from `alpha = 1`, `beta = 0`, and which has exactly two
  layers. A side that cannot be constrained keeps its stored ribbon, with a
  warning. In `VShape.ngbs` all functions are the identity. The control vector
  mode and the control vectors are kept
  (`SurfGBS::input_control_vector_mode`, `input_control_vectors`) but not
  interpreted. The other values of the header, the h-splits and the ribbon
  control points are read and not used; the interior control points at the
  end of the file are not read.
- **`.cgb`.** The four values at the start of the file are not used; the
  multipliers at its end are not read.
- **`.gbp`.** A patch of degree `d` gives every side a Bézier ribbon of
  degree `d` with `(d + 1) / 2` layers (rounded down).
- **`.mlp`.** The two numbers at the start of every control point line are
  not used.
- **Central control point.** `.gbs`, `.cgb` and `.gbp` files carry one. It
  is stored in `SurfGBS::central_control_point`; for the other formats that
  field is set to the mean of the innermost layer of the ribbons as given.
  The GBS evaluation does not use it.

## Output

| Function | Content |
|---|---|
| `SurfGBS::writeMGBS(filename)` | The ribbons in use, as an `.mgbs` file: after merging and rescaling, with the cross-degree in use. A closed ribbon is written in its periodic form. The file ends with the fixed resolutions `400 200`. A central control point, and the scalar functions and control vectors of an `.ngbs` file, are not written |
| `SurfGBS::writeOBJ(mesh, filename)` | A mesh as a Wavefront OBJ file |
| `writeDomain(shape, stream)` (`SimpleDomain.hpp`) | The curves of a simplified domain, as a `.dom` file ([dom_format.txt](format_specs/dom_format.txt)): per side of the perimeter its degree and control points, per hole its focus or foci and the sum of the distances from them (the radius of a circle, twice the major semi-axis of an ellipse). After `writeDomain` of P. Salvi's libcdgbs (branch `side-params`), with 17 significant digits. The way the loops run and where the samples of a hole start are not written |
| `SurfGBS::writeLoops(loops, filename)` | Boundary loops (polylines per side) as an OBJ file |

## Examples

`examples/` holds one or more files of each input format:
`DoubleVB.gbs`, `H1_CBP_MLP71.mgbs`, `Palack_V3.mgbs`, `Pocket.cgb`,
`Pocket6.gbp`, `VShape.ngbs`, `VShape_hole.mgbs`, `patch-1.mgbs`,
`pd-pocket.mgbs` and `threeloops.mlp`. `Palack_V3.mgbs`,
`VShape_hole.mgbs` and `H1_CBP_MLP71.mgbs` contain closed ribbons.
