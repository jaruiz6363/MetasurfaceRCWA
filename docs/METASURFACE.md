# A metasurface surface for ray tracing: the model

A metasurface on a lens surface, for a sequential ray tracer: a **target phase** realized by posts
from an **RCWA library**, the library covering **the angle of incidence**, not only normal
incidence. The model and its data live here, independent of any ray tracer: the post and supercell
libraries (`engine/tools/library`, `engine/tools/supercell`) and the lookup a surface needs
(`engine/include/metasurface/metasurface.hpp`). The example host is Optiland (`examples/optiland`).

The libraries come from the RCWA solver ([RCWA.md](RCWA.md)), which takes any stack of patterned
layers. A library can be made of any of seven meta-atoms (posts, holes, rings, squares, crosses,
fins, ellipses; [The library](#the-library)). The lookup, the choice of atoms for a phase and the
zone average take any of them, in C++ and in the Python port, and fins can give a geometric
phase ([Choosing meta-atoms](#choosing-meta-atoms)). The supercells still take round posts.
[PRIOR_ART.md](PRIOR_ART.md) compares the model with published work. [TUTORIAL.md](TUTORIAL.md)
introduces the ideas, among them the locally periodic approximation everything here rests on.

Why it matters: a phase-only ray trace (a diffractive surface) assumes that all the light goes
where the phase sends it. A metasurface sends only part of it there, and that part depends on the
wavelength, the angle of incidence, the polarization and how wide the zones are. This model puts
that part into each ray.

## Per ray

1. Find the intercept on the substrate and the normal.
2. Evaluate the design phase φ(x, y) at the intercept: in radians, a polynomial in the normalized
   radius ρ = r / R, φ = Σ Aᵢ ρ²ⁱ, a diffractive surface's usual form, diffraction order 1.
3. Choose the meta-atom that realizes φ at the design wavelength λ₀: the one whose amplitude in
   the design channel at normal incidence, a(q, λ₀), is nearest e^{i(φ + offset)} (nearest in the
   complex plane, so atoms of low transmission are avoided by themselves). For round posts q is
   the radius and the channel is y in, y out. This is the layout: the atom at every point
   ([Choosing meta-atoms](#choosing-meta-atoms)).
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

## What the example supercells show

The example library: TiO₂ posts 700 nm tall in a 300 nm square lattice, light arriving from a
fused-silica substrate, designed for 633 nm. Each entry is one zone solved whole: 840 solves.

**How to read the numbers.** Efficiency is the share of the incident light that goes into the
design order, the light that forms the image. All are for unpolarized light. N is how many posts
fit into one 2π zone. Zones narrow where the lens bends light hardest, toward the edge of a fast
lens: in this lattice at 633 nm a zone of N posts bends light by sin θ = λ / (N × 300 nm), so
N = 8, 6, 4 and 3 are local NAs of 0.26, 0.35, 0.53 and 0.70. θ is the angle of incidence inside
the substrate; θ = 10°, 20° and 25° in the glass are 15°, 30° and 38° in air. The azimuth says
which way the light leans relative to the zones: at 0° it already travels the way the zones bend
it, toward the lens axis, and at 180° it travels away from it.

**Narrow zones: the usual shortcut is too pessimistic.** Efficiency at normal incidence. The
shortcut is the single-post zone average times sinc²(π/N), the usual correction for a phase
sampled in N steps.

| λ (nm) | N = 3 (NA 0.70) | 4 (0.53) | 5 (0.42) | 6 (0.35) | 8 (0.26) | shortcut, N = 3 | shortcut, N = 8 |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 532 | 0.16 | 0.20 | 0.24 | 0.21 | 0.19 | 0.14 | 0.19 |
| 633 | 0.77 | 0.81 | 0.83 | 0.85 | 0.84 | 0.66 | 0.91 |
| 700 | 0.66 | 0.73 | 0.76 | 0.76 | 0.77 | 0.56 | 0.78 |

At local NA 0.7 the zone sends 0.77 of the light to the focus, not the 0.66 the shortcut predicts,
because neighboring posts in a narrow zone couple and only a whole-zone solve sees that. Where
zones are wide, which is most of the area of a slow lens, the shortcut is optimistic instead (0.91
against 0.84 at 633 nm). Both change how bright the image is and how the pupil is weighted from
center to edge, which shapes the point spread function. At 532 nm only about a fifth of the light
reaches the focus whatever the zone width: these posts make a single-wavelength lens.

**Where the rest goes**, at 633 nm and normal incidence, every order of the zone:

| Zone width | design order | reflected | other orders | design order, share of transmitted |
|---|---:|---:|---:|---:|
| N = 3 (NA 0.70) | 0.78 | 0.14 | 0.08 | 0.90 |
| N = 4 (NA 0.53) | 0.82 | 0.11 | 0.07 | 0.92 |
| N = 6 (NA 0.35) | 0.85 | 0.11 | 0.04 | 0.95 |
| N = 8 (NA 0.26) | 0.85 | 0.11 | 0.05 | 0.95 |

Most of the loss is reflection: about 11% even for wide zones, three times the 3.5% of bare
glass, since the posts form a high-index layer with no antireflection design. Only 4–8% goes into
other transmitted orders, which reach the image out of focus as haze. 0.77 at NA 0.7 is a good
figure for a metalens (Arbabi et al. measured 77% at NA 0.78), and the largest single gain would
come from cutting the reflection.

**Off-axis light: the two edges of the lens differ.** Efficiency at 633 nm by angle of incidence
and azimuth, for zones at local NA 0.53 (N = 4) and 0.35 (N = 6):

| θ in glass (in air) | N = 4, 0° | N = 4, 90° | N = 4, 180° | N = 6, 0° | N = 6, 90° | N = 6, 180° |
|---|---:|---:|---:|---:|---:|---:|
| 0° (0°) | 0.81 | 0.81 | 0.81 | 0.85 | 0.85 | 0.85 |
| 10° (15°) | 0.63 | 0.79 | 0.84 | 0.78 | 0.81 | 0.82 |
| 15° (22°) | 0.44 | 0.72 | 0.84 | 0.66 | 0.79 | 0.87 |
| 20° (30°) | 0.00 | 0.75 | 0.84 | 0.52 | 0.80 | 0.83 |
| 25° (38°) | 0.00 | 0.63 | 0.79 | 0.23 | 0.69 | 0.80 |

For an off-axis field point the lens is lopsided. At a 30° field, where the zones are at local NA
0.35, the edge where light leans toward the axis passes 0.52 and the opposite edge 0.83. Where
they are at NA 0.53, the first edge passes nothing: the design order would have to leave beyond
grazing, so it does not exist, and that part of the pupil goes dark. The image of an off-axis
point is dimmer than geometry predicts and its point spread function is asymmetric; a phase-only
trace shows neither. The example lens in Optiland ([examples/optiland](../examples/optiland/README.md))
is slow, NA 0.24, so its zones are never narrower than 8.8 posts and these effects stay small
there. The fast lens of `high_na_metalens.py`, NA 0.64, shows them: on axis the sampled shortcut
darkens the edge of the pupil (0.71 against the supercells' 0.80), and at a 20° field the edge
where light leans toward the axis passes 0.24 against 0.84 at the other, an asymmetry the sampled
trace, built from single posts, cannot show. A doublet corrected over ±20° (`metalens_doublet.py`) feeds its
narrowest zones from the favorable side instead: there the shortcut predicts an image that dims
from 0.89 to 0.75 over the field, where the zones solved whole hold it from 0.84 to 0.79.

## The library

A library holds one meta-atom per cell of a square or hexagonal lattice, standing on the substrate
in a layer of the given height, surrounded by the top medium. Each meta-atom is set by named
parameters (lengths in nm, angles in degrees):

| Atom | Parameters | What |
|---|---|---|
| `post` | radius | A round post. |
| `hole` | radius | A round hole in a film of the atom's material. |
| `ring` | radius, ratio | A round post with a round hole in its center; ratio is the hole's radius over the post's, from 0 to below 1. |
| `square` | width | A square post, its sides along the lattice. |
| `cross` | length, width | Two arms along the lattice, length tip to tip, width across. |
| `fin` | length, width, angle | A rectangular post; its length lies along an axis turned by angle from x, counterclockwise. |
| `ellipse` | rx, ry, angle | An elliptical post; semi-axis rx along its axis, turned by angle, and ry across. |
| `stack` | radius1, radius2 | Two layers of round posts, one above the other on the same sites, in a cladding (the top medium): posts of radius1 and height `height=` on the substrate, a spacer `spacer=` thick, then posts of radius2 and height `height2=`. Solved whole, so the light bouncing between the layers is included. |

A size of 0 is no atom (for a hole, an unbroken film). An atom must not reach its neighbors: in a
square lattice its extent along x and y stays under the period; in a hexagonal one its
circumscribed circle stays under half the period. A cross wider than it is long, and a ring whose
hole is as large as the ring, are refused. `engine/include/metasurface/atoms.hpp` holds the
catalog; a new kind of atom is a few lines there.

`engine/tools/library` writes the library. Each parameter takes a list or a range, so a library
can span several at once:

```
library atom=post radius=0:140:5 period=300 height=700 post=2.4 substrate=1.457 \
        wavelengths=633 thetas=0:25:5 phis=0,15,30,45 out=posts.csv
library atom=fin length=240 width=60:120:20 angle=0:180:15 period=400 height=600 post=2.4 \
        thetas=0:20:10 phis=0:180:30 out=fins.csv
```

A header of `# key=value` lines records the atom, the symmetry, the lattice, the period, the
height, the media and the rule. Then come the column names: wavelength, the atom's parameters by
name, θ, the azimuth φ, the power transmitted for s and p in, and the zero-order Jones matrix
t_ss, t_sp, t_ps, t_pp (first index out, second in) in the engine's s and p (s = z × k,
p = k × s). There is one row per point of the full grid. The Jones matrix is complete, so an atom
that mixes polarizations, such as a turned fin, is described as fully as a round post.

At θ = 0, z × k is zero. There the rows take the limit along their own azimuth,
s = (−sin φ, cos φ, 0), which is y at φ = 0. The frame of s and p then turns with φ at every θ,
including 0, so that the lookup can interpolate between θ = 0 and the next θ. The engine itself
takes s = y at normal incidence whatever φ is. For a round post this makes no difference, since
its matrix is the same in any frame there. For a turned fin it does: libraries written before
this rule blend two different frames below the first oblique θ.

**Symmetry.** The header states the symmetry every cell of the library shares, lattice and atom
together, as Cn or Cnv. Cn means unchanged by turns of 360/n degrees about the normal. Cnv adds the
mirror y → −y, and with it mirrors every 180/n degrees. A turn leaves the Jones matrix in s and p
as it is, and a mirror changes the sign of t_sp and t_ps. So the azimuths need only run from 0 to
180/n degrees (Cnv) or 360/n (Cn), and the lookup folds any azimuth into that range. The tool
works out the symmetry from the atom and its parameter grid:

| Atom | Square lattice | Hexagonal lattice | Azimuths to cover |
|---|---|---|---|
| post, hole, ring, stack | C4v | C6v | 0–45°, 0–30° |
| square, cross | C4v | C2v | 0–45°, 0–90° |
| fin, ellipse, every angle a multiple of 90° | C2v | C2v | 0–90° |
| fin, ellipse, any other angle | C2 | C2 | 0–180° |

A file without a symmetry line, from before meta-atoms, is read as round posts, C4v or C6v. A
hexagonal lattice is solved as its rectangular cell with an atom at the center and one at each
corner. Its orders are the points of the hexagonal reciprocal lattice within a circle, which keeps
the lattice's 60° turns and its mirrors, so that folding by C6v is exact. A rectangular block of
orders would not keep them, and the fold would then be off by the truncation error (10⁻² at
−4..4). It also leaves out the cell's orders with m + n odd, which carry nothing, so the solve is
smaller.

The lookup interpolates linearly in each parameter, θ and azimuth and between the library's
wavelengths, in the magnitude and phase of each entry. Where two neighboring entries are exact
opposites (b = −a), it interpolates straight through zero instead. A symmetry sets that sign: in a
fin library, t_sp at azimuths mirrored about the fin's axis, which is zero halfway between. There
the phase has no shorter way round, and the entry really does pass through zero. The lookup needs
the design wavelength in the library, with θ = 0. A ray steeper than the library's largest θ, or a
parameter outside its grid, gets no value: a surface should vignette that ray rather than invent
one.

## Choosing meta-atoms

**The design channel.** A post's phase is plain: light polarized along y comes out along y,
delayed. An atom that changes polarization has a phase only for a stated polarization in and out,
so the choice takes a channel, `in>out`. Each polarization is `x`, `y`, `x+iy` or `x-iy`, the
field along the lattice's x and y in exp(−iωt), normalized; `x+iy` turns from x towards y in time.
The channel's amplitude is out^H J in, with J the Jones matrix at normal incidence in x and y.

| Channel | For |
|---|---|
| `y>y` (the default), `x>x` | Atoms that keep a linear polarization: posts, holes, rings, squares |
| `x+iy>x-iy`, `x-iy>x+iy` | The geometric (Pancharatnam–Berry) phase of turned fins or ellipses: circular in, the opposite circular out |

**The choice.** For each of 3,600 target phases ψ, the choice takes the atom whose channel
amplitude at the design wavelength, scaled so that its square is the power transmitted, is nearest
e^{iψ} in the complex plane. That means nearest in phase and transmission together. It searches
every combination of the parameters on a grid finer than the library's: 20 steps to each interval
for one parameter, 8 for more. For a fin library in a circular channel, the search finds the fin
angle that gives the phase, and among several widths the one that converts best.

**The geometric phase.** A fin turned by α gives circularly polarized light of the opposite hand a
phase of 2α. In a fin library the choice finds this by itself: the chosen fin turns by exactly
±180° over a 2π zone, the sign set by the hand. The zone average then needs nothing special. It is
the whole Jones matrix of the order, and for fins it keeps only the converted light. The light of
the other hand goes to order −1 and the unconverted light to order 0. So for unpolarized light the
design order carries a little under half the power, as it physically does.

The lattice matters even here: in a square lattice, a turned fin is not exactly the same fin
turned. For TiO₂ fins 230 × 100 nm and 700 nm tall in a 300 nm lattice at 633 nm, the conversion
varies by 8% with the angle, and the phase departs from 2α by up to 3.5°. The library holds this,
so the choice accounts for it. It also leaves 0.024 of amplitude in the other conversion in the
zone average, where an ideal fin would leave none.

**How fine the angles must be.** The lookup interpolates between stored angles, so a chosen fin
misses its target phase by up to 5° with angles every 15°, 2.6° every 7.5° and 1.4° every 5°
(check 12). A fin's entries change with twice its angle, which magnitude-and-phase interpolation
follows only roughly. Interpolating in a frame turning with the fin would allow coarser steps; that
is a next step.

**Two other cautions:**
- **Coarse parameter grids.** The choice interpolates between atoms too. Two widths 20 nm apart
  whose phases differ by 35° give poor atoms in between.
- **Resonances.** Near a lattice resonance an atom's response changes fast with any parameter. One
  example is a period just under λ / n of the substrate: a 400 nm period on glass at 633 nm, where
  λ/(nΛ) = 1.08. There no practical grid is fine enough, and the orders converge slowly. Keep the
  period well under λ / n, as the 300 nm examples do (λ/(nΛ) = 1.45).

In Optiland the surface takes the channel as `channel=` (`examples/optiland`); `msquery` takes it
as a last argument to `choice` and `zone`.

### The smallest feature

A lens can only use atoms that can be made. Every choice (one target, two, or any number) takes a
limit, `min_feature` in nm, and searches only the atoms whose **smallest feature** is at least
that. A limit applied after the choice would leave holes in the phase; inside the choice, every
target phase gets the best atom that can be made.

The smallest feature is the least of:
- **the solid widths:** a post's diameter, a ring's wall and outer diameter, a square's or fin's
  narrower side, a cross's arm, an ellipse's minor axis, the wall between two holes;
- **the openings:** a hole's diameter, a ring's hole;
- **the gaps:** the least distance from the atom to its copy at each neighboring site (4 by
  symmetry in a square lattice, 6 in a hexagonal one), exact for every atom, turned fins and
  ellipses included.

A stack takes the tighter of its two layers. A site with no atom has nothing to make, so it is
always allowed. Aspect ratio (height over the smallest feature) is not part of the limit: a
library has one height, so the limit sets it, as the tables below say.

| TiO₂ posts 700 nm tall, 300 nm lattice, chosen at 633 nm | Atoms searched | Design order |
|---|---|---|
| no limit (smallest used: 44 nm) | 801 | 0.964 |
| 60 nm | 721 | 0.961 |
| 70 nm | 641 | 0.942 |
| 80 nm | 561 | 0.896 |
| 90 nm | 481 | 0.816 |
| 100 nm | 401 | 0.694 |
| 110 nm | 321 | 0.530 |

Without a limit the choice uses radii 30–128 nm, so the widest posts stand 44 nm apart. An 80 nm
limit keeps radii 40–110 nm, and 100 nm keeps 50–100 nm. A limit of a fifth of the period costs
almost nothing; a third of it costs over a quarter of the light.

In C++ the limit is the last argument of `choose`, `choose_pair` and `choose_targets` and of the
`Cache`'s choices; `msquery feature=<nm>` applies it to every choice it answers, and its `feature`
query gives any atom's smallest feature. In Python it is `min_feature=` on the same functions
(`ms_library.smallest_feature`), and in Optiland `min_feature=` on the surface, in every mode but
`"supercell"`, whose zones were solved from posts chosen without a limit.
`examples/optiland/feature_limit.py` prints the tables here.

## Choosing atoms for two targets

A lens corrected for two wavelengths needs, at each point, one phase at the first wavelength and
another at the second. With the same phase profile in optical path, they are φ(r)·λ₀/λ₁ and
φ(r)·λ₀/λ₂, and each is needed only modulo 2π. The same holds for two channels at one wavelength,
such as x and y. So `choose_pair` (`metasurface.hpp`; `ms_library.choose_pair`) takes two
**targets**, each a wavelength and a channel. For each pair of target phases (ψ₁, ψ₂), 120 steps
each, it picks the atom whose scaled amplitudes a₁ and a₂ minimize |a₁ − e^{iψ₁}|² + |a₂ − e^{iψ₂}|².
It searches the same candidates as the one-target choice.

This corrects the lens at the chosen wavelengths only: discrete lines, such as lasers or the
primaries of a display. Light in between gets neither phase. Correcting a continuous band also
needs the phase's slope with wavelength (the group delay). For the example lens that would take
about 174 rad of extra phase from 532 to 700 nm between center and edge, far beyond any one
layer of atoms. A broadband lens of this focal length would have to be about 0.2 mm across or
smaller.

**The design order.** Along the lens ψ₁ and ψ₂ wrap at different rates (their gradients are in the
ratio λ₂/λ₁), so over any stretch the atoms run through every pair. The field at wavelength 1 is
then a sum of orders c_mn e^{i(mψ₁ + nψ₂)}. The design order for target 1 is (1, 0), the average
over every pair of J·e^{−iψ₁}; for target 2 it is (0, 1). `zone_average(L, pair, k)` returns it as
a library, as the one-target zone average does. Orders such as (−4, 6), whose gradients nearly
match the design order's, focus near it; they are weak and left out.

**What atoms can do it.** A pillar's phase at 532 nm is tied to its phase at 633 nm, roughly in the
ratio of the wavelengths. To reach every pair, the atoms need a wide spread of phase difference
between the two wavelengths, and that grows with height. Design-order power at normal incidence,
TiO₂ on glass, 300 nm square lattice, from the zone average (no sampling factor):

| Atoms | Height | 532 + 633 nm | 532 + 700 nm | 633 + 700 nm |
|---|---|---|---|---|
| any, one wavelength alone | 700 nm | 0.95–0.98 | | |
| posts | 700 nm | 0.41 / 0.71 | 0.42 / 0.67 | 0.49 / 0.38 |
| rings | 700 nm | 0.50 / 0.70 | 0.54 / 0.77 | 0.42 / 0.52 |
| crosses | 700 nm | 0.47 / 0.75 | 0.51 / 0.72 | 0.47 / 0.41 |
| rings | 1000 nm | 0.70 / 0.84 | 0.78 / 0.86 | 0.58 / 0.54 |
| rings | 1400 nm | 0.86 / 0.91 | 0.87 / 0.92 | 0.67 / 0.68 |
| rings | 2000 nm | 0.94 / 0.96 | 0.93 / 0.96 | 0.74 / 0.83 |
| rings, features ≥ 40 nm | 1400 nm | 0.74 / 0.88 | 0.80 / 0.87 | 0.62 / 0.58 |
| rings, features ≥ 40 nm | 2000 nm | 0.89 / 0.93 | 0.90 / 0.95 | 0.68 / 0.77 |

Each cell is the power at the first and the second wavelength. Rings: outer radius 60–145 nm,
inner radius 0.1–0.8 of the outer. Crosses: arms 120–290 nm long and 40–120 nm wide. "Features" are
the ring's wall, its hole and the gap to the next ring. Wavelengths close together are harder,
since their phases are more alike. These choices take no account of fabrication: the full ring
grid has walls 12 nm thick and gaps of 10 nm, and pillars 1.4–2 µm tall with 40 nm features are
very high aspect ratios. The choice can now hold to a minimum feature itself
([The smallest feature](#the-smallest-feature)); the atoms' response at oblique incidence is
next.

`msquery` answers `pair` and `pairzone` queries; `check_port.py` checks the port's choice for two
targets and both design orders against it.

**Any number of targets.** `choose_targets` (`metasurface.hpp`; `ms_library.choose_targets`) does the
same for K targets, with the sum over all of them, tabulated in bins^K cells; `choose_pair` is its
case K = 2, and `zone_average(L, choice, k)` gives target k's design order. `msquery` answers
`targets` and `targetzone`. The work is bins^K times the candidates: three targets in 36 steps over
the example stack's 385 × 385 candidates take about 80 s in the Python port.

## Stacked layers for three wavelengths

**The goal.** A lens corrected at 750, 850 and 960 nm: three discrete wavelengths, chosen together
(`choose_targets`, above). Efficiencies below are design orders at normal incidence, from the
zone average over every combination of the three target phases, without the sampling factor.

**Why amorphous silicon in the near infrared.** a-Si has an index near 3.6–3.7 there (here
3.70 + 0.01i, 3.63 + 0.003i, 3.58 + 0.001i at 750, 850 and 960 nm: typical published values for
hydrogenated a-Si, not a measured film), so its posts reach 2π at about half the height of TiO₂.
In the visible it absorbs: chosen for 532 and 633 nm together, a-Si rings 500 nm tall reach
0.07 / 0.36 with a typical film (532 nm: 4.5 + 0.45i) and 0.29 / 0.68 with a low-loss film
(4.0 + 0.10i), against 0.86 / 0.91 for TiO₂ rings 1400 nm tall. From 750 to 960 nm a-Si posts reach
0.80–0.97 at any one wavelength.

**One layer is not enough.** One adjustable size per site against three target phases. Square
lattice 400 nm (under λ/n of the glass at 750 nm), atoms in air on glass:

| One layer | Smallest feature | 750 / 850 / 960 nm |
|---|---|---|
| rings 1100 nm | none (walls to 12 nm) | 0.46 / 0.52 / 0.68 |
| rings 1100 nm | 60 nm | 0.37 / 0.35 / 0.43 |
| rings 1100 nm | 80 nm | 0.20 / 0.16 / 0.20 |
| posts 1500 nm | 80 nm | 0.46 / 0.41 / 0.63 |
| crosses 1500 nm | 80 nm | 0.25 / 0.58 / 0.63 |
| posts 900, 1100, 1300, 1800 nm | 80 nm | 0.23–0.36 / 0.41–0.50 / 0.43–0.59 |

The smallest feature is the narrowest wall, hole, post or gap. An 80 nm limit leaves 6% of the ring
shapes in a 400 nm cell. Any two of the three wavelengths do better, 0.6–0.8 each.

**Two layers** (`atom=stack`): two layers of round posts on the same sites, in oxide (1.45), with an
oxide spacer; radii 40–160 nm in each (features of at least 80 nm). Each site has two sizes. With
the layers modeled as below and scanned over heights 400–1400 nm and spacers 600–900 nm:

| Layers | 750 / 850 / 960 nm | Tallest post (aspect ratio at 80 nm) |
|---|---|---|
| 500 + 800 nm | 0.51 / 0.50 / 0.72 | 800 nm (10:1) |
| 500 + 1100 nm | 0.55 / 0.68 / 0.78 | 1100 nm (14:1) |
| 500 + 1200 nm | 0.55 / 0.69 / 0.79 | 1200 nm (15:1) |
| 500 + 1300 nm | 0.59 / 0.60 / 0.77 | 1300 nm (16:1) |

The best spacer in 600–900 nm is taken (720 nm for 500 + 1100); any in that range changes these by
about 0.01. A short layer with a tall one works best: their delays change differently with
wavelength. The loss is light not transmitted (|t|² ≈ 0.63 at 750 nm, mostly reflected near
resonances), not the phase.

**Modeling the two layers.** Zhou et al. (2018; check 10) design stacks as non-interacting,
t = t₁ t₂ e^{iks}. At these spacings that is off by 0.06 rms, and by up to 0.7, against both layers
solved together. With the light bouncing between them,
t = t₁ t₂ e^{iks} / (1 − r₁ r₂ e^{2iks}) (r each layer's reflection, s the spacer, k in the spacer),
it agrees to 2 × 10⁻³ at a 600 nm spacer and 8 × 10⁻⁶ at 1000 nm (CHECKS.md, check 12). The scan
above used that model; the library solves every pair whole and needs no model.

**The example library** (`examples/libraries/asi_stack_nir.csv`, 14,406 solves, 7 minutes):

```
library atom=stack radius1=40:160:2.5 radius2=40:160:2.5 period=400 height=500 spacer=720         height2=1100 post=3.70+0.01i,3.63+0.003i,3.58+0.001i substrate=1.4542,1.4525,1.4510         top=1.4542,1.4525,1.4510 wavelengths=750,850,960 orders=6 out=asi_stack_nir.csv
```

The three-target choice from it (36 steps per target, 148,225 interpolated candidates) gives
0.551 / 0.683 / 0.790. Interpolating between radii 2.5 nm apart is poor near the stack's sharp
resonances: for the 21,723 pairs the choice uses, the interpolated transmission differs from a
direct solve by 0.05–0.11 rms and up to 0.74. The design orders hardly change, though: with every
chosen pair solved directly they are 0.571 / 0.684 / 0.789, since the errors scatter in phase and
largely average out over a zone. A finer library, or a choice restricted to the stored radii, would
remove them.

**At oblique incidence** (`examples/libraries/asi_stack_nir_angles.csv`, 86,436 more solves, 2 hours
on 16 threads): the same command with `thetas=1:6:1 phis=0`, one run per theta, merged with the
rows at theta 0. Azimuth 0 only, which by the C4v symmetry also covers incidence in the y-z plane.
The stack is far more sensitive to the angle than the TiO2 posts: at 4 degrees in the glass its
t differs from normal incidence by 0.17 to 0.31 rms over the radii, and up to 0.86. Between the
1 degree steps, interpolation differs from direct solves by 0.011 rms at 2.07 degrees and 0.029 at
4.13 (the 3 and 6 degree fields in air), up to 0.24 near resonances; the lens's focusing
efficiency and Strehl from a library solved at those angles agree to 0.003.

**A choice for the angles too** (`ms_library.choose_targets_angles`): the cost summed over angles
of incidence and over s and p, each angle with its own common phase (the lens does not see a
phase shared by all its atoms; taken from the previous round's design order, two rounds). With
theta 0 alone it gives choose_targets's choice bin for bin. For the three-color lens, focusing
efficiency by wave optics (examples/optiland/wave_offaxis.py), 0 / 3 / 6 degree fields:

| Chosen at | 750 nm | 850 nm | 960 nm | Sum of the nine |
|---|---|---|---|---|
| 0 degrees (the lens) | 0.434 / 0.293 / 0.138 | 0.535 / 0.353 / 0.179 | 0.636 / 0.497 / 0.288 | 3.353 |
| 0, 2, 4 degrees in the glass | 0.426 / 0.293 / 0.144 | 0.560 / 0.388 / 0.210 | 0.620 / 0.487 / 0.282 | 3.410 |
| 0 and 4 degrees | 0.428 / 0.295 / 0.146 | 0.550 / 0.375 / 0.210 | 0.627 / 0.492 / 0.287 | 3.410 |

A small gain, 2% in all, almost all at 850 nm (+0.03 at 6 degrees); 960 nm gives up about 0.01.
The pairs that serve three wavelengths are near resonances whichever way they are chosen, and the
library has few that are also steady with the angle, so the loss off axis is mostly the stack's,
not the choice's. The example lens keeps the choice at normal incidence.

**Several posts of two heights in one cell** (`atom=quad`, `atom=pair`): a-Si posts in oxide, a
450 nm cell (the largest that keeps one transmitted order at 750 nm out to 4 degrees in the
glass), gaps of at least 80 nm, scored like the stack above but choosing only among the solved
atoms (no interpolation; the stack scored so: 0.550 / 0.682 / 0.780, mean 0.670):

| Atom, heights | Atoms | 750 / 850 / 960 nm | Mean |
|---|---|---|---|
| quad, 4 posts at the quarter points, 400 / 900 nm | 256 | 0.365 / 0.153 / 0.047 | 0.188 |
| quad, 700 / 1400 nm | 256 | 0.359 / 0.317 / 0.156 | 0.277 |
| pair, corner and center, 400 / 1200 nm | 583 | 0.485 / 0.524 / 0.553 | 0.521 |
| pair, 500 / 1100 nm | 583 | 0.501 / 0.456 / 0.564 | 0.507 |
| pair, 500 / 1500 nm | 583 | 0.502 / 0.568 / 0.659 | 0.576 |
| pair, 600 / 1300 nm | 583 | 0.522 / 0.546 / 0.700 | 0.589 |
| pair, 700 / 1400 nm | 583 | 0.493 / 0.594 / 0.767 | 0.618 |
| pair, 800 / 1600 nm | 583 | 0.458 / 0.621 / 0.701 | 0.593 |

The quad's posts are 225 nm apart, so none is over 72.5 nm across in radius and a-Si fills at
most a third of the cell: at 960 nm every quad lies within about 150 degrees of phase (the best
for that wavelength alone is 0.63). The pair's posts are 318 nm apart and reach 185 nm, and it
keeps C4v, but it does not reach the stack, whose two posts each have a 400 nm cell to
themselves. The pairs were solved with 7 orders (600 / 1300 nm with 9: 0.523 / 0.545 / 0.700);
the quads with 9.
`examples/optiland/wave_offaxis.py` uses it to take the three-color lens off axis.

**Under a fabrication limit** ([The smallest feature](#the-smallest-feature)). The library's radii
already keep every feature at 80 nm or more. Raising the limit costs the stack little:

| Smallest feature | Pairs searched | 750 / 850 / 960 nm | 850 nm alone | Tallest post's aspect ratio |
|---|---|---|---|---|
| 80 nm (the library) | 148,225 | 0.551 / 0.683 / 0.790 | 0.976 | 14:1 |
| 90 nm | 124,609 | 0.543 / 0.681 / 0.784 | 0.974 | 12:1 |
| 100 nm | 103,041 | 0.535 / 0.668 / 0.774 | 0.971 | 11:1 |
| 110 nm | 83,521 | 0.525 / 0.658 / 0.760 | 0.967 | 10:1 |
| 120 nm | 66,049 | 0.507 / 0.647 / 0.740 | 0.962 | 9:1 |
| 130 nm | 50,625 | 0.449 / 0.608 / 0.722 | 0.955 | 8.5:1 |

Up to 120 nm each 10 nm costs 0.01–0.02 at each wavelength; at 130 nm the loss quickens, to 0.06
at 750 nm. The stack holds up far better than single posts. At a limit of a third of the period
(130 nm here, 100 nm for the TiO₂ posts above), the stack chosen at 850 nm alone still reaches
0.955, while the posts fall to 0.694. With two radii at each site, many pairs give nearly the same
phases, and the limit removes only some of them. The aspect ratio is the 1100 nm layer's height
over the limit.

**Misaligned layers.** The layers are patterned in separate steps. In a periodic array a sideways
shift of one layer changes nothing at normal incidence; in a lens it matters where neighboring
sites use quite different pairs (15–31% of neighbors in the lenses below), since a shifted post then
sits partly over its neighbor. Modeled locally periodically at every point (the pair that overlaps
there), a lens 1 mm across, the shift averaged over its direction, 500 + 1100 nm:

| Shift | f = 2 mm (NA 0.24) | f = 5 mm (NA 0.10) |
|---|---|---|
| none | 0.57 / 0.69 / 0.79 | 0.60 / 0.72 / 0.80 |
| 50 nm | 0.55 / 0.66 / 0.75 | 0.59 / 0.70 / 0.78 |
| 100 nm | 0.52 / 0.63 / 0.72 | 0.57 / 0.68 / 0.76 |
| 200 nm | 0.47 / 0.57 / 0.65 | 0.55 / 0.64 / 0.72 |

Overlay of 10–50 nm, typical of lithography, costs 0.01–0.03.

**Published work.** Zhou et al. (Nano Lett. 2018) stacked two a-Si post layers for two wavelengths;
Avayu et al. (Nat. Commun. 2017) stacked three metal layers for red, green and blue, one layer each;
Arbabi et al. (Optica 2016) used two sizes per site in one a-Si layer for two wavelengths; single
layers have corrected three (Aieta et al., Science 2015; Khorasaninejad et al., Nano Lett. 2015;
Baek et al., Photon. Res. 2022, interleaved). Two stacked dielectric layers with both radii chosen
together for three wavelengths did not turn up in a few searches, which is not a full review.

**A lens traced in Optiland.** The Optiland surface takes the targets as `targets=` and gives each
its own phase, scaled as 1 / λ (`examples/optiland/three_color_metalens.py`). A lens 1 mm across
with f = 2 mm in air (NA 0.24), on axis, focuses all three wavelengths at 2.000 mm and sends
0.54 / 0.67 / 0.78 of the light there, the design orders less the sampling loss of the edge zones.
The same posts chosen at 850 nm alone send 0.955 there at 850 nm, but focus 750 nm at 2.28 mm and
960 nm at 1.76 mm, blurred to 43 and 48 µm RMS in the 2 mm plane.

**Open:** the stack at oblique incidence (off-axis fields; a library over angles takes hours), and a
measured a-Si index.

## Limits and next steps

- **Supercells** are built of round posts only, so a library of other atoms uses the zone
  average, with or without the sampling factor.
- **Several targets in a lens.** The choice, its design orders and the Optiland surface take any
  number of targets. Each target's efficiency is the design order averaged over every combination
  of target phases, not the lens's own combinations (within 0.02 for the example). The stack at
  oblique incidence comes next.
- **Fabrication limits.** The choice holds to a minimum feature, but not to an aspect ratio. It
  takes each atom against copies of itself. For round atoms that is enough: two different
  neighbors are P − r₁ − r₂ apart, the mean of each one's gap to its own copy, so they meet the
  limit too. Fins or ellipses turned differently at neighboring sites can come closer than
  either does to its own copy; that gap is not checked.
- **Interpolating fin angles in a turning frame** (above).
- **Light outside the design order** is dropped rather than traced, and coupling between
  neighboring zones is ignored. A full-wave check of a finished lens against the ray trace remains
  the real test.
- **Between the stored azimuths.** Rays at 45° and 135° are interpolated; a few solves there would
  bound that error, which may matter at 532 nm and at steep angles. N = 8 at 90° is filled from 0°
  and 180°.
- **Optimization.** The Optiland surface runs on Optiland's NumPy backend. On its PyTorch backend
  the phase coefficients could be optimized with the metasurface's efficiency in the merit
  function.
