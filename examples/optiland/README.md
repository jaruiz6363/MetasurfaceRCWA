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
| `check_port.py` | The port against `metasurface.hpp`, value by value, through `engine/tools/msquery`. |
| `check_optiland.py` | The surface against Optiland's own phase surface and against the RCWA engine solved at each ray's angles. |

Needs Python 3.10 or later, NumPy and Optiland 0.6.2 or later (`pip install optiland`). The checks
also need the engine built (see the repository's README): `msquery`, `library` and `supercell`.

```
python metalens.py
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
