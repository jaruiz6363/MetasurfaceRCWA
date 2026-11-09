# A metasurface surface for ray tracing: the model

A metasurface on a lens surface, for a sequential ray tracer: a **target phase** realized by posts
from an **RCWA library**, the library covering **the angle of incidence**, not only normal
incidence. The model and its data live here, independent of any ray tracer: the post and supercell
libraries (`engine/tools/library`, `engine/tools/supercell`) and the lookup a surface needs
(`engine/include/metasurface/metasurface.hpp`). The example host is Optiland (`examples/optiland`).

## Per ray

1. Find the intercept on the substrate and the normal.
2. Evaluate the design phase φ(x, y) at the intercept: in radians, a polynomial in the normalized
   radius ρ = r / R, φ = Σ Aᵢ ρ²ⁱ, a diffractive surface's usual form, diffraction order 1.
3. Choose the post that realizes φ at the design wavelength λ₀: the radius whose normal-incidence
   transmission t(r, λ₀) is nearest e^{i(φ + offset)} (nearest in the complex plane, so radii of
   low transmission are avoided by themselves). This is the layout: the radius at every point.
4. Deflect the ray by the grating equation with ∇φ, and add φ λ / 2π to its path, as a diffractive
   surface does. The zones are fixed in the glass, so the deflection scales with the traced
   wavelength.
5. Apply to the field the 2 × 2 Jones matrix of the design order at the traced wavelength and the
   ray's angle of incidence (θ in the incident medium, and the azimuth of the plane of incidence):
   the zone average or the supercells below.

## Zones

Where the phase wraps, every 2π zone holds the same run of posts, so the field after them,
J(post(ψ)) as a function of the target phase ψ, repeats with ψ: it is a sum of orders c_m e^{imψ},
each focusing as a diffractive surface's order m does. The zones fix the orders' directions, as a
grating's period does; the posts' own dispersion cannot move them. It decides how much goes where.
The design order's Jones matrix is the average over a zone,

  c₁ = (1/2π) ∫ J(post(ψ)) e^{−iψ} dψ,

computed once per library on its wavelengths, θs and azimuths. |c₁|² is the order's efficiency,
s–p coupling included, and its phase is what the posts add beyond a diffractive surface. It does not
depend on the offset, which only moves the posts within the zone. A zone N posts wide samples the
phase in N steps, each post's field constant over its cell: that keeps sinc(π/N) of the amplitude
(averaged over where the posts fall; for ideal posts, the N-level grating's sinc² efficiency), and
N = 2π / |∇φ| over the period falls towards a fast lens's edge.

Taking the single post at each intercept where the phase does wrap would put a ripple that repeats
every zone into the wavefront, and the post's T in place of the order's efficiency. The single post
is right only for a phase that never wraps (a weak corrector, a uniform waveplate).

For the example library (`examples/libraries/tio2_300.csv`, TiO₂ posts 700 nm tall in a 300 nm
square lattice on fused silica, designed at 633 nm), the zone average puts this share of the
unpolarized power into the design order, continuous posts, azimuth 0:

| θ in the glass | 532 nm | 633 nm | 700 nm |
|---:|---:|---:|---:|
| 0° | 0.20 | 0.96 | 0.82 |
| 10° | 0.23 | 0.92 | 0.84 |
| 20° | 0.15 | 0.94 | 0.86 |
| 25° | 0.08 | 0.82 | 0.92 |

## Supercells

The zone average still takes each post as if it stood among copies of itself. Arbabi et al.
("Increasing efficiency of high numerical aperture metasurfaces using the grating averaging
technique", Sci. Rep. 2020) solve the zone whole instead: a grating one zone wide, N posts of the
lattice chosen as the surface chooses them, its design order averaged over where the posts fall
(their Eq. 1; the continuous zone average is their low-NA Eq. 2). `engine/tools/supercell` builds
that library from the post library: per N, wavelength, θ and the azimuth of the plane of incidence
from the grating vector (0–180°, by the zone's one mirror), the order (1, 0) averaged over the
grating's phase, as a Jones matrix in that order's own s and p. It lies beside the post library,
with `_supercells` added to the name. Per ray the surface takes the zone's width N:

- between the library's widths, linear in 1/N;
- narrower than its narrowest, that zone times sinc(π/N) / sinc(π/N_min);
- wider than its widest, a blend in 1/N into the continuous zone average, exact as N grows.

The file holds each Jones matrix in the engine's s and p, which turn with the azimuth (s at 180° is
minus s at 0°, and at 90° it lies along the grating vector). `load()` converts them to a basis
fixed to the grating (in, the grating's y made normal to the ray and k × that; out, the same for
the order), where they can be interpolated in azimuth; blending the engine's s and p directly would
put errors of 60–150% into the field at 90°.

Solve time rises about as N^3.7 at ±5 orders per post (±7 changes the efficiency by under 0.002),
and an azimuth off the mirror (0° or 180°) costs about six times more. Between 0° and 180° alone,
interpolation in the fixed basis misses the 90° field by 4–22% at 633 and 700 nm up to θ = 20°,
more at 532 nm, where the order is weak, and wherever the order is evanescent at 0° but not at 90°
(N = 4, θ = 20°: 0 at 0°, 0.75 at 90°). So the example library
(`examples/libraries/tio2_300_supercells.csv`) holds azimuth 90° for N = 3 to 6; a width given
only 0° and 180° (N = 8 there) has its 90° filled from them on loading.

For the example library at 633 nm and normal incidence, three posts to a zone (a local NA of 0.70)
send 0.77 of the unpolarized power into the design order, where the zone average with sinc(π/3)
gives 0.66: the posts' coupling within a zone, which only the whole zone shows. Of the rest, 0.14
is reflected and 0.08 goes into other orders; nothing is absorbed.

## The library

Written by `engine/tools/library` in its angle mode. A header of `# key=value` lines records the
lattice, the period, the height, the media and the rule; then one row per wavelength, radius,
θ and azimuth, with the zero-order Jones matrix t_ss, t_sp, t_ps, t_pp (first index out, second
in) in the engine's s and p (s = z × k, p = k × s). The lattice's symmetry reduces the azimuth
to 0–45° (square) or 0–30° (hexagonal); a mirror changes the sign of t_sp and t_ps.

The lookup interpolates linearly in radius, θ and azimuth and between the library's wavelengths.
It needs the design wavelength in the library, with θ = 0. A ray steeper than the library's largest
θ gets no value: a surface should vignette it rather than invent one.
