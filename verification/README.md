# Verification supplement

Run `python3 -B verify_all.py` with Python 3.10 or newer. The runner uses only the standard library, starts each group with assertions enabled, and exits on the first failure. The directory can be copied to an unrelated location. No network, installed numerical software, data downloads or random searches are needed.

- `contact_types.py` and `contact_certificate.json` check the six-pair cover at all labelled coordinate contacts, including singular frames. `half_cube.py` verifies the two-level cover for relative interior contacts.
- `tuned.py` replays the uniform endpoint subdivision in `tuned_certificate.json`. `fixed_deletion.py` independently subdivides the simplex with the deleted edge fixed on the smallest axis. `edge_mergers.py` checks the balanced mergers, the scalar bounds and the exclusive-point constructions. `family.py` implements exact univariate Bernstein positivity.
- `sign_family.py`, `reflected.py` and `adversarial.py` check the diagonal obstruction, the incompatible prescribed edge pairs, and every exterior-pair choice on the thirty stated bodies.
- `single_edge.py` checks the scalar inequalities for a single exterior edge, the five-coordinate section, and individual polytope witnesses.
- `diagonal_examples.py` and `direction_examples.py` check the saturated edge counts, illumination intervals, rotations and aligned polytope operations. Their helper modules implement rational determinants, cube clipping, face incidence and finite covers.

- `band_bounds.py` reconstructs the successive uniform bands and tests the stated four-edge example. `merger_band.py` generates polytope sections with integer homogeneous coordinates. `paired_sections.py` checks simultaneous blockers in spatial subdivisions, including equality on open-face boundaries. `box_bounds.py` tests all five boxes of normal coordinates.

All geometric comparisons use integers or rational numbers. The final memory figure is the largest child process's peak resident set size. The selection of contact scales, the reduction to cube faces, and the perturbation arguments are mathematical steps in the manuscript.


The signed tube calculation in `sliding.py` verifies both `sliding_lines.json` and `diffuse_lines.json` on all contact orbits. It checks the rank intervals, transverse sections and numerical constants. The graphic covers in `graphic_covers.json` are verified by `graphic.py` on all cube ray facets. The four supplementary directions and two incidence margins for the square-centre criterion are checked in `square_caps.py`. The symmetric polar-chamber and triangle tests are in `balanced_face.py` and `balanced_ridges.py`. The upper parameter trees use the projections and common blocker tests proved in the manuscript.

The final band is verified by `mixed_band.py`, which rebuilds the parameter tetrahedra and checks each selected row norm against its true interval. The simultaneous-blocker tests keep common barycentric weights across the signed minors. `incidence_margins.py` checks the numerical bounds for the two final lower-end increments. `pair_widths.py` checks the three signed width patterns and the determinant example.

The seven boxes of rescaled maximizing normals are checked separately by `regional_normals.py`.

The partial parameter slice at norm 27/10 is reconstructed by `slice_bounds.py`. It clips each tetrahedron to nonnegative ordered coordinates and computes the covered volume by rational edge divisions. Omitted leaves have no asserted cover.

The separate thirteen-line bands are checked by `thirteen_bounds.py`, which enforces the stronger count at every leaf.

The fourteen-line checker, `fourteen_bounds.py`, verifies the complete upper estimate and the stated volumes of regional parameter sets.
