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
| `high_na_metalens.py` | The same posts in a fast lens, NA 0.64, traced phase only, by the sampled zone average and by supercells: what each sees across the pupil, on axis and off. |
| `metalens_doublet.py` | A doublet corrected over ±20°: a corrector at the stop and a focusing metasurface, against a single metalens; spots and what the posts pass across the pupil. |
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
python high_na_metalens.py [output folder]
python metalens_doublet.py [output folder] [--design]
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

## The high-NA example

`high_na_metalens.py` uses the same TiO₂ posts in a fast lens: 1 mm across, focused at 0.6 mm in
air, NA 0.64, on the back of the same 0.5 mm plate. At the edge of the pupil a zone is 3.3 posts
wide, near the 3 of the narrowest supercell, so the effects the slow lens hides show here. The stop
is the metasurface and rays are aimed iteratively, so the pupil is the lens at every field. Each ray
is traced three ways: by Optiland's own phase surface, which bends it but passes all its power
("phase only"); by the zone average of the posts with the sampling factor ("sampled", the usual
shortcut); and by the zone solved whole ("supercell"). It prints, at 633 nm, unpolarized:

```
On axis: the share reaching the focus by pupil radius
  rho  posts/zone  local NA  phase only     sampled   supercell
  0.2        12.8      0.16       1.000       0.945       0.898
  0.4         6.7      0.32       1.000       0.895       0.850
  0.6         4.7      0.45       1.000       0.830       0.829
  0.8         3.8      0.55       1.000       0.764       0.814
  0.9         3.5      0.60       1.000       0.733       0.809
  1.0         3.3      0.64       1.000       0.705       0.799

By field (in air): the share reaching the focus over the pupil, from its -y and +y
halves, at the ends of its y diameter, and the share of the pupil that sends none
field       model   pupil  -y half  +y half  -y edge  +y edge   dark
    0  phase only   1.000    1.000    1.000    1.000    1.000  0.000
    0     sampled   0.807    0.806    0.807    0.713    0.713  0.000
    0   supercell   0.829    0.828    0.828    0.803    0.803  0.000
   10  phase only   1.000    1.000    1.000    1.000    1.000  0.000
   10     sampled   0.780    0.779    0.780    0.689    0.689  0.000
   10   supercell   0.811    0.772    0.848    0.688    0.834  0.000
   20  phase only   1.000    1.000    1.000    1.000    1.000  0.000
   20     sampled   0.773    0.772    0.773    0.683    0.683  0.000
   20   supercell   0.740    0.633    0.846    0.239    0.839  0.000
   30  phase only   0.879    0.756    1.000    0.000    1.000  0.121
   30     sampled   0.696    0.607    0.782    0.000    0.692  0.121
   30   supercell   0.629    0.411    0.844    0.000    0.833  0.121
```

![The share reaching the focus along the pupil's y diameter](../../docs/images/high_na_pupil.png)

**On axis, the shortcut errs both ways.** Where the zones are wide, near the center, the sampled
zone average promises more than the zones solved whole deliver (0.945 against 0.898); toward the
edge, where they are 3–4 posts wide, it promises less (0.705 against 0.799). Over the pupil the two
nearly cancel, 0.807 against 0.829, but they weight the pupil differently: the shortcut darkens the
edge of the pupil, the supercells hardly do, and the edge is what sets the resolution of a fast lens.

**Off axis, only the supercells see the lopsided pupil.** A single post answers the same whether
light comes from one side or the other, so the sampled trace stays symmetric across the pupil at
every field. A zone does not: it bends light one way, and light already leaning that way, here on
the −y side, couples worse. At 20° the −y edge passes 0.24 and the +y edge 0.84; the −y half of
the pupil sends 0.63, the +y half 0.85. At 30° the −y edge goes dark in every model, as the design
order would leave beyond grazing (Optiland's phase surface drops those rays too, 12% of the
pupil); the supercells add a further loss next to it, so that the −y half sends 0.41 against the
sampled trace's 0.61. A phase-only trace shows none of this: it passes every ray that can exist.

**Read with care.** The supercell library holds zones of 3, 4, 5, 6 and 8 posts and angles every 5°
in the glass, with azimuths 0°, 90° and 180°; between them the trace interpolates, which makes the
small kinks in the curves. A single metalens this fast has coma of hundreds of micrometers at these
fields, so the example prints no spots; what it shows is how much of the pupil sends light to the
image, and from which side. The light the zones do not send to the focus is lost from the trace, as
everywhere here.

## The doublet

`metalens_doublet.py` corrects the coma of a single metalens with a second metasurface, after
Arbabi et al. (Nat. Commun. 7, 13682, 2016): a corrector at the aperture stop and a focusing
metasurface behind it. Both are the TiO₂ posts at 633 nm, each on the back of its own 0.5 mm fused
silica plate, as the library has them (light from the glass into air; Arbabi's are on the two faces
of one substrate). Focal length 1 mm, aperture 0.6 mm (f/1.7, NA 0.29), fields to 20°. The two
phases and the two spacings were fitted phase only, to the smallest spots at five fields with the
focal length held; `--design` fits them again (about two minutes; to 0.01 µm and 0.003 of the
numbers below). It prints, at 633 nm, unpolarized:

```
f 1.0 mm, aperture 0.6 mm (NA 0.29), plates 0.5 mm, gap 0.634 mm, back focus 1.084 mm; 633 nm, unpolarized

RMS spot radius (um); the Airy radius is 1.34 um
field   singlet   doublet   sampled  supercell
    0      0.00      0.07      0.07      0.07
    5      3.89      0.07      0.07      0.07
   10     10.85      0.11      0.11      0.11
   15     22.62      0.12      0.12      0.12
   20     40.87      0.14      0.14      0.14

The share reaching the image through both metasurfaces: over the pupil, from its -y and +y
halves, at the ends of its y diameter, and the share of the pupil that sends none
field      model   pupil  -y half  +y half  -y edge  +y edge   dark
    0    sampled   0.890    0.890    0.890    0.849    0.849  0.000
    0  supercell   0.840    0.840    0.840    0.814    0.814  0.000
    5    sampled   0.860    0.879    0.841    0.865    0.780  0.000
    5  supercell   0.836    0.843    0.828    0.808    0.813  0.000
   10    sampled   0.818    0.851    0.785    0.856    0.711  0.000
   10  supercell   0.817    0.832    0.801    0.831    0.783  0.000
   15    sampled   0.772    0.816    0.728    0.843    0.646  0.000
   15  supercell   0.789    0.799    0.780    0.825    0.769  0.000
   20    sampled   0.747    0.805    0.689    0.849    0.594  0.000
   20  supercell   0.794    0.802    0.785    0.830    0.764  0.000

The narrowest zone where the beam lands (posts; the supercells go down to 3)
field  corrector  focuser
    0       50.7      6.2
    5       50.7      4.9
   10       50.7      4.1
   15       50.7      3.5
   20       50.7      3.0
```

![The share reaching the image along the pupil's y diameter](../../docs/images/doublet_pupil.png)

**The correction.** A single metalens of the same focal length and aperture, a perfect focus on
axis, has an RMS spot of 3.9 µm at 5° and 41 µm at 20°, its coma. The doublet holds the spot under
0.15 µm to 20°, a tenth of the Airy radius: diffraction-limited over the field. The stop sits on
the corrector, so each field's beam lands on a different part of the focuser, which corrects it
there. The spots weighted by the power the posts pass are the same: the posts change how bright
the image is, not where its light lands.

**What the posts pass.** The doublet's narrow zones are on the focuser, where the off-axis beams
land far from the axis and are bent back toward the image: 3.0 posts wide at 20°. The sampled
shortcut, with its sinc² loss for so few posts, predicts that this side of the pupil dims, to 0.59
at the +y edge at 20°, and that the image dims with field, from 0.89 to 0.75. Solved whole, the
zones pass 0.76 there, and the image holds from 0.84 to 0.79: nearly flat across the pupil and the
field. Light reaches those narrow zones travelling away from the axis, against the way they bend
it, the side on which a zone couples best (azimuth 180° in the
[supercell tables](../../docs/METASURFACE.md#what-the-example-supercells-show)); the fast single
lens of `high_na_metalens.py` feeds half of its pupil from the other side. So the shortcut
misjudges the doublet's relative illumination by about 10% at the edge of the field, in the
pessimistic direction.

**Read with care.** At 20° the narrowest zone is at the supercells' narrowest, 3 posts, and the
fit was made phase only: a fit with the posts' efficiency in the merit function, or a wider field,
would need narrower zones than the library holds, a finer lattice or another library. The light
the zones do not send to the image is lost from the trace, as everywhere here.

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
