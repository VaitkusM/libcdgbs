# File formats

All formats are plain text: numbers separated by white space. The exact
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
`false` if the file cannot be read. The cross-degree of the input is used
unless `InputParams::cross_degree` sets another
([blending.md](blending.md#cross-degree)).

Notes on what is read:

- **`.mgbs`.** A side whose knot line is not clamped is a closed (periodic)
  ribbon; it must be the only side of its loop, and the loop must not be
  the perimeter. The two resolutions at the end of the file must be present
  and are not used.
- **`.gbs`.** The optional trailer after the `#` line can flag the last
  layer of a side as a row of "ribbon control points", which is not part of
  the blend surface; such layers are dropped. The other values of the
  trailer are not used.
- **`.ngbs`.** The ribbons are direction blends, and the `alpha` and `beta`
  functions stored with them are applied as constraints
  ([constrained-ribbons.md](constrained-ribbons.md)). The control vector
  mode and the control vectors are kept
  (`SurfGBS::input_control_vector_mode`, `input_control_vectors`) but not
  interpreted. The other values of the header, the h-splits and the ribbon
  control points are read and not used; the interior control points at the
  end of the file are not read.
- **`.cgb`.** The four values at the start of the file and the multipliers
  at its end are not used.
- **`.gbp`.** A patch of degree `d` gives every side a Bézier ribbon of
  degree `d` with `(d + 1) / 2` layers.
- **`.mlp`.** The two numbers at the start of every control point line are
  not used.
- **Central control point.** `.gbs`, `.cgb` and `.gbp` files carry one. It
  is stored in `SurfGBS::central_control_point`; the GBS evaluation does
  not use it.

## Output

| Function | Content |
|---|---|
| `SurfGBS::writeMGBS(filename)` | The ribbons in use, as an `.mgbs` file: after merging and rescaling, with the cross-degree in use. A closed ribbon is written in its periodic form |
| `SurfGBS::writeOBJ(mesh, filename)` | A mesh as a Wavefront OBJ file |
| `SurfGBS::writeLoops(loops, filename)` | Boundary loops (polylines per side) as an OBJ file |

## Examples

`examples/` holds one or more files of each input format:
`DoubleVB.gbs`, `H1_CBP_MLP71.mgbs`, `Palack_V3.mgbs`, `Pocket.cgb`,
`Pocket6.gbp`, `VShape.ngbs`, `VShape_hole.mgbs`, `patch-1.mgbs`,
`pd-pocket.mgbs` and `threeloops.mlp`. `Palack_V3.mgbs`,
`VShape_hole.mgbs` and `H1_CBP_MLP71.mgbs` contain closed ribbons.
