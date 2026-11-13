# A metasurface surface in Optiland

A metasurface of meta-atoms on a plane, for [Optiland](https://github.com/HarrisonKramer/optiland): a
target phase, realized by posts, fins or other atoms from an RCWA library, with the design
order's efficiency and Jones matrix at each ray's wavelength and angle of incidence. [docs/METASURFACE.md](../../docs/METASURFACE.md)
gives the model.

| File | What |
|---|---|
| `ms_library.py` | The libraries and the lookup: a NumPy port of `engine/include/metasurface/metasurface.hpp`, vectorized over rays. |
| `ms_optiland.py` | `MetasurfaceInteractionModel`, the surface, and `add_metasurface`, which puts one in a lens. |
| `metalens.py` | An example lens, with what the metasurface does to it. |
| `fin_metalens.py` | The same lens with turned fins: a geometric phase. |
| `three_color_metalens.py` | A lens of stacked a-Si posts corrected at 750, 850 and 960 nm together. |
| `feature_limit.py` | What a limit on the smallest feature costs the example posts and the stacked a-Si posts. |
| `lens_plots.py` | Optiland's 2D layout, spot diagrams and FFT MTF of the example lenses, as PNG files. |
| `wave_focus.py` | The actual focus on axis by wave optics, from the chosen atoms' fields: PSF, MTF, Strehl, focusing efficiency. |
| `wave_offaxis.py` | The same off axis (0, 3, 6 degrees), site by site on the lattice in 2D, for the posts, the fins and the stacked a-Si posts. |
| `check_port.py` | The port against `metasurface.hpp`, value by value, through `engine/tools/msquery`. |
| `check_optiland.py` | The surface against Optiland's own phase surface and against the RCWA engine solved at each ray's angles. |

Needs Python 3.10 or later, NumPy and Optiland 0.6.2 or later (`pip install optiland`). The checks
also need the engine built (see the repository's README): `msquery`, `library` and `supercell`.

```
python metalens.py
python fin_metalens.py
python three_color_metalens.py
python feature_limit.py
python lens_plots.py [output folder]
python wave_focus.py [output folder]
python wave_offaxis.py [output folder] [lens ...]
python check_port.py [msquery] [more libraries .csv ...]
python check_optiland.py
```

## Using it

```python
from optiland import optic
from ms_optiland import add_metasurface

lens = optic.Optic()
lens.surfaces.add(index=0, thickness=float("inf"))
lens.surfaces.add(index=1, thickness=0.5, material=..., is_stop=True)   # the substrate
add_metasurface(lens, "tio2_300.csv", design_um=0.633, coefficients=[-620.4, 9.69, ...],
                norm_radius=0.5, mode="supercell", index=2, thickness=2.0)
lens.surfaces.add(index=3)
```

The design phase is φ = Σ Aᵢ ρ²ⁱ radians, ρ = r / `norm_radius`: a diffractive surface's usual
form, diffraction order 1; a negative A₁ focuses. The rest of the keywords go to
`lens.surfaces.add`. `mode` chooses how the design order's Jones matrix is found:

| Mode | The design order |
|---|---|
| `"supercell"` | The zone solved whole, from the supercell library beside the post library (`tio2_300_supercells.csv`); beyond its widest zone, blended into the zone average. The most complete. |
| `"sampled"` | The zone average of the posts, times sinc(π/N) for the N posts a zone holds where the ray lands. |
| `"continuous"` | The zone average alone, as if the posts were continuous. |
| `"local"` | The one atom at the intercept, less the design phase: only for a phase that never wraps (a weak corrector, a uniform waveplate). |

**Other meta-atoms.** Any library from `engine/tools/library` works: posts, holes, rings, squares,
crosses, fins, ellipses. `"supercell"` needs round posts; the other modes take any atom. `channel`
says which polarization the phase is meant for, in and out: `"y>y"` (the default) for atoms that
keep a linear polarization, and `"x+iy>x-iy"` or `"x-iy>x+iy"` for fins giving a geometric phase.
For those, the design order carries only the converted light, so in an unpolarized trace a little
under half the power, and in a polarized trace the field of the right circular polarization.
See [Choosing meta-atoms](../../docs/METASURFACE.md#choosing-meta-atoms).

**Several wavelengths at once.** With `targets=[0.75, 0.85, 0.96]` (micrometers, or
`(wavelength, channel)` pairs), the atoms at each site are chosen for all the targets together
(`ms_library.choose_targets`, `bins` steps of each target phase). The phase is then each target's
own: `add_metasurface` takes the coefficients as the phase at `design_um` and scales it as
1 / wavelength, the phase of one fixed optical path, so every target focuses where the design
wavelength does. A ray at a target wavelength gets that target's zone average, the design order
averaged over every combination of target phases; a ray at any other wavelength is vignetted.
`mode` is then `"sampled"` or `"continuous"`. See
[Stacked layers for three wavelengths](../../docs/METASURFACE.md#stacked-layers-for-three-wavelengths).

**Fabrication limits.** `min_feature=` (nm) makes the choice use only atoms whose narrowest post,
wall, hole or gap to a neighbor is at least that, for one target or several; every mode but
`"supercell"` takes it. `feature_limit.py` prints what a limit costs the example posts and the
stacked a-Si posts. See [The smallest feature](../../docs/METASURFACE.md#the-smallest-feature).

**How it fits into Optiland.** Optiland's phase surface already deflects each ray by the phase
gradient and adds the phase to its path. `MetasurfaceInteractionModel` keeps that and replaces the
coating that would follow it with the metasurface's Jones matrix. Optiland's `surfaces.add` passes
an interaction model only a phase profile, so `add_metasurface` adds a phase surface and then swaps
in the metasurface.

**Polarized and unpolarized traces.** In a polarized trace, the ray's field is multiplied by the
Jones matrix: the field ratio, as Optiland's Fresnel coating applies t_s and t_p. Optiland then
reports |E|² without the n cos θ factor that turns |t|² into transmitted power, as it does for
its own surfaces, so the intensity at the focus differs from the power by that factor, which
cancels for a ray that leaves in the medium it started in. In an unpolarized trace, the ray's
intensity is multiplied by the power the design order transmits, averaged over the two
polarizations. Optiland applies no Fresnel loss to unpolarized rays at uncoated surfaces, so there
the metasurface's is the only loss.

**The lattice.** Its x axis is the surface's local x. The posts stand on the medium before the
surface, as the library has them (its "incident" medium). Rays must cross towards +z, no steeper
than the library's largest θ and within its wavelengths; any other ray is vignetted. NumPy
backend only.

## The example

A metalens on the back of a 0.5 mm fused silica plate, with TiO₂ posts 700 nm tall in a 300 nm
square lattice, designed at 633 nm. Its focal length is 2 mm and its aperture 1 mm, so NA 0.24.
`metalens.py` prints:

```
Design-order efficiency, unpolarized, averaged over the pupil
                  0 deg      3 deg      6 deg
sampled   532      0.196      0.201      0.206
sampled   633      0.943      0.934      0.923
sampled   700      0.802      0.805      0.806
supercell 532      0.193      0.203      0.212
supercell 633      0.897      0.901      0.903
supercell 700      0.796      0.800      0.802

RMS spot radius at 633 nm (um), supercells
    0 deg    0.00
    3 deg    2.80
    6 deg    6.28

Polarized, x in, 633 nm: the share of |E|^2 at the focus along y
    0 deg  8.56e-05
    3 deg  4.43e-05
    6 deg  2.75e-05
```

**Efficiency.** The first table is the share of the light that reaches the focus, by field angle
in air. The rest is reflected or goes into other diffraction orders, which spread over the image
as a haze. At the design wavelength, 0.90 reaches the focus. Away from it the posts no longer give
the phase they were chosen for, so at 700 nm 0.80 does and at 532 nm only 0.2. The field angle
hardly matters up to 6°.

**Sampled against supercell.** At NA 0.24, every zone is at least 8.8 posts wide. Solved whole
(supercell), the zones send about 0.05 less into the focus than the sampled zone average predicts.
That is what the posts do to their neighbors within a zone, which the zone average cannot see.

**Spot size.** On axis, the phase gives a perfect focus. Off axis, the spot grows as a single
metalens's coma does, to 6.3 µm at 6°.

**Polarization.** The last table is the share of the field at the focus that the lens has turned
from x to y. It is under 10⁻⁴: these round posts hardly mix polarizations.

## The geometric-phase example

`fin_metalens.py` is the same lens made of turned TiO₂ fins, 230 × 100 nm and 700 nm tall, in the
same 300 nm lattice (`examples/libraries/tio2_300_fins.csv`, angles every 7.5°). The fins are
chosen at 633 nm for `channel="x+iy>x-iy"`. A fin turned by α gives circularly polarized light of
the opposite hand a phase of 2α, at every wavelength. It prints:

```
Design-order efficiency, averaged over the pupil
                      0 deg      3 deg      6 deg
x+iy        532      0.880      0.786      0.687
x+iy        633      0.875      0.879      0.884
x+iy        700      0.578      0.581      0.583
x-iy        532      0.010      0.012      0.027
x-iy        633      0.001      0.001      0.001
x-iy        700      0.002      0.002      0.002
unpolarized 532      0.445      0.399      0.357
unpolarized 633      0.438      0.440      0.443
unpolarized 700      0.290      0.291      0.293

Polarized, x+iy in, 633 nm: the share of |E|^2 at the focus in x-iy
    0 deg  0.9851
    3 deg  0.9842
    6 deg  0.9812

RMS spot radius at 633 nm (um)
    0 deg    0.00
    3 deg    2.81
    6 deg    6.30

On axis: best focus from the metasurface (mm), and its RMS spot radius there (um)
  532 nm   2.394    0.75
  633 nm   2.000    0.00
  700 nm   1.800    0.58
```

**Only one hand focuses.** Light of the design's hand, x+iy, reaches the focus at 0.88 at 633 nm,
and arrives there as x−iy. The other hand gets the opposite phase, so the lens spreads it instead
of focusing it, and almost none of it reaches the focus. Unpolarized light is half of each, so
under half of it focuses: 0.44 at 633 nm.

**Efficiency against wavelength.** The phase comes from the fins' angles alone, so it is right at
every wavelength. Only how much light the fins convert changes: 0.88 at 532 nm on axis, against
0.2 for the posts, and 0.58 at 700 nm. At 532 nm the fins also lose efficiency with the angle of
incidence, to 0.69 at 6°.

**Focus against wavelength.** A fixed phase bends longer wavelengths more, so the focal length
goes as 1/λ: 2.39 mm at 532 nm and 1.80 mm at 700 nm. The posts' lens has the same shift.

## The three-wavelength example

`three_color_metalens.py` is a lens corrected at 750, 850 and 960 nm together, from the stacked
a-Si library (`examples/libraries/asi_stack_nir.csv`). Each site has two posts, one above the other,
500 and 1100 nm tall with a 720 nm spacer, in oxide, in a 400 nm square lattice. The two radii are
chosen together for all three wavelengths. The lens is on the back of a 0.5 mm fused silica plate
under a 5 µm oxide cladding; its focal length is 2 mm in air and its aperture 1 mm, so NA 0.24. For
comparison it also traces the same posts chosen at 850 nm alone. The library is at normal
incidence only, so only the axis is traced (`wave_offaxis.py` takes the lens off axis, from the
same posts at 0 to 6 degrees, below). The choice for three targets takes about two minutes.
It prints:

```
chosen for   nm  efficiency   focus   spot  at 2 mm
three       750       0.536   2.000   0.00     0.00
three       850       0.668   2.000   0.00     0.00
three       960       0.776   2.000   0.00     0.00
850 only    750       0.075   2.277   0.56    42.71
850 only    850       0.955   2.000   0.00     0.00
850 only    960       0.687   1.760   0.71    47.71
```

The efficiency is the share of the light that reaches the focus, averaged over the pupil. The focus
is measured from the top of the cladding, in mm, and the spot is the RMS radius in µm at that focus
and at 2 mm.

**One focus for three wavelengths.** Chosen for all three, the posts give each wavelength its own
phase, so all three focus at 2.000 mm. Chosen at 850 nm alone, the phase is the same at every
wavelength and the focus moves as 1 / λ, to 2.28 mm at 750 nm and 1.76 mm at 960 nm. In the
2 mm plane those two are blurred to 43 and 48 µm RMS.

**What the correction costs.** At 850 nm, posts chosen for that wavelength alone send 0.955 of the
light to the focus, against 0.668 when they must serve all three. The rest goes into other orders
and spreads over the image as haze. The corrected lens sends 0.54 to 0.78 to the focus. That is the
design order averaged over every combination of the three target phases (0.551 / 0.683 / 0.790),
less 0.015 for the sampling loss of the narrow zones at the edge (3.1 µm, 7.8 posts, at 750 nm).
The lens's own combinations of phases, sampled along a radius, give 0.57 / 0.69 / 0.79 before
that loss, within 0.02 of the average. Away from its own wavelength, the lens chosen at 850 nm
does poorly at 750 nm (0.075), where its posts are near resonances.

**Off axis, by wave optics.** `wave_offaxis.py` propagates the field the posts leave, site by site,
from `examples/libraries/asi_stack_nir_angles.csv`: the same atoms solved at 0 to 6 degrees of
incidence in the glass, every 1 degree, in the x-z plane (by the posts' symmetry also y-z; a field
in another direction would need other azimuths). The 3 and 6 degree fields reach the posts at 2.07
and 4.13 degrees. Focusing efficiency (the power in 3 FWHM over the power reaching the
metasurface), unpolarized, against the design phase itself, lossless ("ideal"):

| | 750 nm | 850 nm | 960 nm |
|---|---|---|---|
| ideal, 0 / 3 / 6 deg | 0.80 / 0.55 / 0.30 | 0.80 / 0.60 / 0.35 | 0.81 / 0.64 / 0.39 |
| three-color | 0.43 / 0.29 / 0.14 | 0.54 / 0.35 / 0.18 | 0.64 / 0.50 / 0.29 |
| share of ideal | 0.54 / 0.53 / 0.45 | 0.67 / 0.59 / 0.52 | 0.79 / 0.78 / 0.74 |
| 850-only, at 850 nm | | 0.78 / 0.59 / 0.33 (0.98 / 0.98 / 0.96 of ideal) | |

The fall from 0 to 6 degrees in the ideal row is the design phase's coma, which the ray trace
shows too. The posts chosen for three wavelengths lose more besides: at 6 degrees they keep 0.45 to
0.74 of the ideal lens's focused power against 0.54 to 0.79 on axis, since many of the pairs they
use sit near resonances that move with the angle. The posts chosen at 850 nm alone hardly change.
Interpolating between the 1 degree steps differs from direct solves at 2.07 and 4.13 degrees by
0.011 and 0.029 rms in t (up to 0.24 for a few pairs near resonances); with the library solved at
those angles instead, every number above is the same to 0.003.
