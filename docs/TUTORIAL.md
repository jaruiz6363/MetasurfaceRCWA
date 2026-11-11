# Metasurfaces from the ground up

This is a plain-language introduction to what this repository computes and why it works. It
assumes some optics (wavelength, phase, refraction, a lens's focal length) and nothing about
metasurfaces or RCWA. [METASURFACE.md](METASURFACE.md) and [RCWA.md](RCWA.md) give the details;
the glossary at the end defines every term used here.

## 1. A lens is a phase profile

A glass lens focuses light because it is thicker in the middle: light through the center is
delayed more than light near the edge, and the delay is just right for every part of the wavefront
to reach the focus in step. What matters is the **phase delay** φ at each point of the aperture,
not the glass itself. For a lens of focal length f, at radius r,

    φ(r) = −(2π / λ) (√(r² + f²) − f)

Light only cares about phase modulo 2π, so a delay of 2π + 0.3 rad works the same as 0.3 rad. A
flat surface that delays light by φ(r) mod 2π focuses like the lens. Each band of radius in which
the phase runs once from 0 to 2π is a **zone**. The example lens in `examples/optiland` (f = 2 mm,
1 mm across, at 633 nm) has about 100 zones, wide at the center and narrow at the edge.

## 2. A metasurface makes that profile with tiny posts

A **metalens** is a flat substrate covered with posts of a high-index material (TiO₂, silicon),
far smaller than the wavelength, on a regular grid, the **lattice**:

```
   side view (light comes up from the glass)

      |  |   | |    |  |   | |  |    ||    |  |       posts: height ~0.5–1.5 µm,
      |  |   | |    |  |   | |  |    ||    |  |       radius ~40–160 nm
   ===========================================      glass substrate
      <-->
     period (lattice spacing, ~300–400 nm, under the wavelength)
```

Each post acts as a tiny waveguide, and light that passes through it is delayed by an amount that
depends on its width: a wider post holds more of the light in the high-index material and delays
it more. So the designer chooses, at each lattice site, the post width whose delay equals the
lens's φ(r) there. The posts never move; only their widths change across the lens.

Because the lattice is finer than the wavelength (more precisely, under λ divided by the
substrate's index), the array sends light only straight through or straight back: no extra beams
at large angles. That is what lets each post act as a simple "phase pixel".

### How the phase sets a ray's angle

A ray is the direction in which a wavefront travels, perpendicular to the wavefront. Suppose the
posts delay light by a phase that grows steadily along x: φ(x) = G·x, with G the phase gradient in
radians per unit length. Light passing at x + Δx is delayed by G·Δx more than light at x, so the
wavefront coming out is tilted:

![Side view: posts on glass widen from left to right; a flat wavefront enters from below and leaves tilted, lagging on the right, and the ray bends toward the side delayed more](images/phase_ray_angle.svg)

*Side view. The posts' delay grows steadily from left to right, so the wavefront leaving them is
tilted, and the ray, which runs perpendicular to the wavefront, bends toward the side delayed
more. The tilt is exaggerated.*

The tilt is set by matching the phase along the surface on both sides. Light arriving at angle θᵢ
in a medium of index nᵢ leaves at angle θₜ in a medium of index nₜ with

    nₜ sin θₜ = nᵢ sin θᵢ + (λ / 2π) dφ/dx

the **generalized Snell's law**. With no gradient it is ordinary refraction. The extra term is the
phase gradient converted to a tilt: the larger the gradient, the steeper the bend.

**The same thing as a grating.** If the phase rises by 2π over a distance Λ and then wraps, the
gradient is 2π/Λ, and the law becomes nₜ sin θₜ = nᵢ sin θᵢ + λ/Λ: the first order of a grating of
period Λ. The zones of a metalens are such a grating, with a period that changes across the lens.
That is why a ray tracer bends a ray at a metasurface with the grating equation, using the local
gradient of φ (in two dimensions, the gradient vector ∇φ, whose direction sets which way the ray
turns).

**For a lens.** The lens phase φ(r) = −(2π/λ)(√(r² + f²) − f) has gradient
dφ/dr = −(2π/λ) r / √(r² + f²). Put in the law at normal incidence: sin θₜ = −r / √(r² + f²), which
is exactly the angle that aims the ray from radius r at the focus, a distance f away on the axis.
The gradient steepens toward the edge, so the zones narrow: the local zone width is
Λ = λ / sin θₜ. For the example lens (f = 2 mm, edge radius 0.5 mm, 633 nm), sin θₜ = 0.24 at the
edge, so the zones there are 2.6 µm wide, about 8.8 posts of the 300 nm lattice.

**Two consequences.**
- **The posts set how much light, the zones set where it goes.** The bend comes from the
  gradient of the target phase, that is from the zone layout. A post's own properties decide only
  how much light follows that bend (the efficiency) and in what polarization.
- **The bend depends on wavelength.** The zones are fixed in the glass, so the λ/Λ term grows with
  λ: red light bends more than blue, the opposite of a glass lens and much stronger. Correcting
  that is the subject of section 6.

## 3. What RCWA computes, and why only for periodic structures

**RCWA** (rigorous coupled-wave analysis) solves Maxwell's equations exactly, but only for a
structure that repeats forever in the plane. You give it one **cell**, say one post of radius r in
a square of side equal to the period, and it treats the pattern as tiled endlessly:

```
   what RCWA solves: one cell, repeated forever

   . o . o . o . o . o .        o = the same post, radius r, in every cell
   . o . o . o . o . o .
   . o . o . o . o . o .
```

For such an infinite array, light that comes in as a plane wave goes out as a few plane waves (the
**diffraction orders**). With a fine lattice only one of them goes forward: the **zero order**,
straight through. RCWA gives its complex amplitude **t**: |t|² is the share of the power
transmitted, and arg t is the phase delay. For tilted light and for polarization it gives a
2 × 2 **Jones matrix** in place of the single number.

## 4. The locally periodic approximation

A metalens is **not** periodic: the post widths change across it. So how can a periodic solver
design one? Through an approximation used throughout the metasurface literature:

1. **Make a library.** Solve many separate infinite arrays, one for each post radius (40 nm,
   42.5 nm, 45 nm, ...), at each wavelength and angle of incidence. Each row of a library file is
   one of these imaginary arrays of identical posts.
2. **Assume each post behaves as it would among copies of itself.** At each site of the lens, look
   up the post whose infinite array gives the phase needed there.

```
   the real lens: widths change slowly from site to site

   . o . o . O . O . 0 . 0 .       each post is close in size to its neighbors,
   . o . o . O . O . 0 . 0 .       so it behaves almost as it would among
                                   copies of itself
```

This works because the phase, and so the post width, usually changes slowly from one site to the
next. The example lens has about 3,300 posts across and some 9 million in all, and even at its edge
one 2π zone spans about 9 posts. Locally the lens looks like a nearly periodic array.

**Where it breaks down:** wherever neighbors are very different.
- At each **zone edge**, where the phase wraps from 2π back to 0, the widest post stands next to
  the narrowest.
- In **narrow zones**, at the edge of a fast (high-NA) lens, only 3–4 posts make a whole 2π cycle,
  so no post resembles its neighbors.

**How the repository checks it: supercells.** The trick is to find a structure that is periodic
again but contains different posts side by side. Take the run of posts across one zone, N posts
whose widths step the phase from 0 to 2π, and make that whole run the repeating cell:

```
   a supercell (N = 4): one zone of four different posts, repeated forever

   | .  o  O  @ | .  o  O  @ | .  o  O  @ |      . o O @ = posts of increasing width,
   |<- 1 zone ->|                                phase 0, π/2, π, 3π/2
     = N periods
```

This is a blazed grating: a periodic structure with period N times the lattice spacing. RCWA
solves it exactly, with every post among its real, different neighbors, so the coupling between
them is included. A grating with a period this large sends light into several orders. The one the
phase ramp aims for is the design order, and RCWA gives its share of the power directly: the
efficiency of a zone N posts wide.

**Where it comes from.** Solving one whole blazed period of different subwavelength pillars as a
single periodic grating goes back at least to Lalanne, Astilean, Chavel, Cambril and Launois,
"Blazed binary subwavelength gratings with efficiencies larger than those of conventional
échelette gratings," Optics Letters 23, 1081 (1998). Rating a metalens zone by zone with such
gratings, one per zone width, averaged over where the posts fall within the zone, is the grating
averaging technique of Arbabi et al., Scientific Reports (2020), arXiv:2004.06182, which the
supercell library here follows. "Supercell" is a common word in the metasurface literature; who
first used it was not traced.

In a real lens the zone width N changes with radius: wide zones at the center, narrow ones at the
edge. So the repository solves supercells for several N (3, 4, 5, 6, 8 posts per zone) and many
angles, and stores them as a supercell library. When a ray hits the lens, the ray tracer looks up
how wide the zones are at that point and takes the efficiency for that N
([METASURFACE.md, Supercells](METASURFACE.md#supercells)).

A supercell is still an approximation, since a real zone is curved and its neighbors are slightly
wider or narrower zones. But it is much closer than one post among copies of itself, and the
difference between the two measures the error of the simpler model. For the example TiO₂ posts at
633 nm:

| Posts per zone | Whole zone solved exactly | Post-by-post estimate |
|---:|---:|---:|
| 3 (fast lens edge) | 0.77 | 0.66 |
| 8 (slow lens) | 0.84 | 0.91 |

So the approximation is good to roughly ±10% in efficiency here, worse for fast lenses. The final
test of any finished design remains a full-wave simulation of the whole lens (FDTD, such as MEEP),
which needs no periodicity but is very costly for a lens millions of posts across.

### Does FDTD make the same approximation?

Not necessarily: it depends on how it is used. FDTD (finite-difference time-domain) steps
Maxwell's equations forward in time on a grid of small cells (voxels), and unlike RCWA it does not
need a repeating structure. It is used in two different ways:

1. **One unit cell with periodic boundaries.** The box is one cell and its edges wrap around, so
   the post is again one of an infinite array of identical copies. Most libraries made with FDTD
   (Lumerical, MEEP, Tidy3D) are built this way, and they carry exactly the same locally periodic
   approximation as an RCWA library. All of this repository's MEEP runs (`fdtd/`) are of this
   kind: they check that the RCWA engine solves each cell correctly, not the approximation itself.
2. **The whole lens with absorbing boundaries.** Every post is in the grid at its real size and
   place. There is no periodicity assumption; the only errors are the grid's. This is the true
   test of a design.

**Does anyone simulate a whole lens?** Yes, when it is small or has a symmetry to exploit; not a
typical millimeter lens in full 3D. The cost grows with the volume: a 1 mm lens at a 20 nm grid, a
few µm deep, is some 10¹¹–10¹² voxels, each stepped thousands of times. What has been done:

- **Small lenses, full 3D:** routine up to tens of wavelengths across (Flexcompute's Tidy3D
  tutorial: a 10 × 10 µm metalens in about a minute; a perspective paper on large-area simulation
  reports a 3D lens 100λ × 100λ in under 5 minutes on GPU hardware).
- **Large round lenses, by their symmetry:** in cylindrical coordinates a rotationally symmetric
  lens becomes nearly a 2D problem. arXiv:2501.07979 (2025) used a GPU FDTD of this kind to
  simulate whole metalenses 1 mm and 2 mm across, and 0.8 cm in the long-wave infrared, with the
  atoms arranged in rings rather than on a square lattice.
- **Other full-wave methods:** a GPU T-matrix method has simulated a 1 × 1 mm metasurface
  (npj Computational Materials, 2022).

So the usual practice is to design with a unit-cell library, propagate to the focus with a
diffraction integral, and check by whole-lens full-wave simulation where the lens is small enough,
or on a piece of it. This repository has not yet simulated a whole lens.

## 5. From the library to a ray trace

A ray tracer cannot follow waves through 9 million posts. The repository puts the metasurface into
a ray trace like this ([METASURFACE.md](METASURFACE.md)):

- **Direction.** The ray is bent by the phase profile, as by a diffractive surface (the grating
  equation with the phase's gradient). The zones, not the posts, set the direction.
- **How much light, in what polarization.** Over one zone the posts run through every phase from
  0 to 2π. Averaging their library entries over a zone, each weighted by e^{−iψ} for its target
  phase ψ, gives the part of the light that goes into the focus: the **design order**. Its square
  magnitude is the **efficiency**. Each ray is multiplied by that zone average's Jones matrix at
  the ray's own wavelength and angle. The rest of the light (reflected, scattered into other
  orders) is dropped rather than traced.

## 6. More than one wavelength

A post's delay changes with wavelength, and the lens needs a different phase at each wavelength.
For a lens corrected at several chosen wavelengths (say 750, 850 and 960 nm), each site needs a
post whose delays match the lens's phase at all of them at once. Equivalently, every combination of
target phases must be reachable by some post. A single post width is one adjustable number, and
three phases are three targets, so it cannot hit them all. The choice then picks the post that
comes closest on all three together, and each wavelength loses some efficiency.

More adjustable dimensions help. Rings (two radii), crosses (length and width), taller posts, or
**two stacked layers of posts**, each with its own radius, offer more combinations. A stacked pair
is still solved as one periodic cell: two posts one above the other, repeated forever. In a lens
the two layers' widths both vary from site to site. The locally periodic approximation then
assumes that each pair behaves as it would among copies of itself.

This corrects only the chosen wavelengths, not a continuous band. A continuous band needs the
right phase at every wavelength in between, which a lens wider than a fraction of a millimeter
cannot get from one layer of posts.

## 7. One lens, many field angles

A camera lens images many field points at once: light from straight ahead, and light arriving
tilted by up to the half field of view. Yet the lens has only one set of posts. So how can one
layout serve every field?

**What is fixed, and what is chosen once.** All posts are etched together from one film, so they
share one **height** (for a stack, one height per layer). The height is a property of the whole
lens, chosen before the layout. It sets what the posts can do at all: whether their delays cover a
full 2π, and how well they can serve several wavelengths at once. Then the **layout**, which post
width goes at each site, is chosen once, from each post's response at normal incidence and the
design wavelength. Neither is chosen per field. There is nothing to choose per field: every field
passes through the same posts.

### Why one post radius per site serves every field

The radius at a site is picked in two steps, and the fields enter only the first:

1. **The lens designer picks one phase profile φ(x, y) for all fields at once.** This is ordinary
   lens design. A glass lens has one surface shape, yet it must image every field; the designer
   optimizes that shape (its curvature and aspheric terms) in a ray tracer so that all fields
   together image as well as possible. A metalens is the same, with the phase profile in place of
   the shape: its coefficients are optimized over all fields, treating the metasurface as a
   diffractive surface. The result is one target phase at each point of the lens, already the
   best compromise between the fields. Nothing about the posts is needed for this step.
2. **The radius realizes that one phase.** At each site, the choice takes the post whose delay
   equals φ there (at normal incidence and the design wavelength). Since φ at a site is a single
   number, so is the radius.

So the question "which radius serves every field?" is answered by the phase profile, not by the
radius: the radius only has to deliver the profile's phase, and the profile was already designed
for all fields. The hyperbolic profile of section 1, for example, is perfect on axis only; off axis
it gives coma. A wide-field metalens uses a different profile, or two metasurfaces (a doublet),
chosen by optimizing over the fields exactly as for glass.

**Which fields use which part of the lens** depends on where the aperture stop is:
- **Stop at the metasurface:** every field passes through every part of the lens, so each site
  serves all fields and its phase is a compromise between them.
- **Stop away from the metasurface** (in front of it, as in published wide-angle metalens
  doublets): each field lights a different patch of the lens, and a site serves only a narrow range
  of fields. Its phase, and so its radius, can then be tailored to those fields, as an asphere near
  an image plane corrects each field separately.

**What step 2 neglects.** Light from an off-axis field arrives at the site tilted, and the post's
delay for tilted light differs a little from its delay at normal incidence. So the delivered phase
is not exactly φ for that field, and less light may follow the bend. That is the subject of the
rest of this section.

**What changes with field.** Tilted light passes through a post differently. Its delay and
transmission change somewhat with the angle of incidence θ and with the direction of the tilt φ,
and s- and p-polarized light start to differ. So at an off-axis field the same posts give a
slightly different phase and less light in the design order. Two things soften this:

- **Direction comes from the zones.** By the generalized Snell's law above, the bend comes from the
  phase gradient across many posts, so off-axis rays still go roughly where a diffractive surface
  would send them. The posts' angle dependence mostly changes how much light follows, and adds a
  small extra phase.
- **Short, high-index posts guide light strongly**, so they tend to care less about the angle at which it
  enters. That is one reason to prefer the lowest height that does the job.

**How the ray trace handles it.** This is why the libraries here are solved not only at normal
incidence but over angles (θ and φ). The layout is chosen at normal incidence, but when a ray
from any field hits the lens, the ray tracer looks up the design order at that ray's own angle,
wavelength and polarization. So the image at every field includes what the fixed posts actually
do there: dimmer, polarization-dependent and slightly aberrated off axis, instead of a
phase-only surface's ideal answer.

**So how is the height picked for a wide-field lens?** In practice it is a trade, judged over the
fields: generate libraries at a few candidate heights, over the angles the lens will see, and
compare the lens's efficiency and image quality at the edge of the field as well as on axis. The
choice of atoms itself could also weigh several angles (pick, at each site, the post that is best
on average over the angles that site receives), or the lens design could limit those angles, for
example with an aperture stop in front of the metasurface, as in published wide-angle metalens
doublets. Neither is in this repository yet: the choice uses normal incidence, and the
three-wavelength stack has so far been studied only at normal incidence.

## Glossary

- **Phase delay (φ):** how far, in radians, light passing through a point lags behind light that
  passes elsewhere; 2π is one wavelength of lag.
- **Zone:** a band of the lens over which the phase runs once from 0 to 2π.
- **Lattice, period:** the regular grid of post sites, and its spacing.
- **Cell:** one period by one period of the lattice, holding one post: what RCWA solves.
- **Meta-atom:** the structure in one cell: a post, a ring, a fin, a stacked pair of posts.
- **Diffraction order:** each plane wave a periodic structure sends out; the **zero order** goes
  straight through.
- **t (transmission amplitude):** the zero order's complex amplitude; |t|² is the power fraction
  transmitted, arg t the phase delay.
- **Jones matrix:** the 2 × 2 version of t for two polarizations in and out.
- **s and p:** the two polarizations of tilted light, with the electric field across and in the
  plane of incidence.
- **θ, φ (angles):** θ is the angle of incidence from the normal; φ (the azimuth) is the direction
  the light is tilted toward, measured around the normal.
- **Library:** a table of t, or of Jones matrices, for many meta-atoms, wavelengths and angles,
  each row from one RCWA solve of an infinite array.
- **Locally periodic approximation:** treating each meta-atom in a lens as if it stood among
  copies of itself.
- **Supercell:** a cell holding a whole zone of N different posts, solved exactly as one repeating
  unit (a grating N periods long); its design order is the efficiency of a zone N posts wide.
- **Design order, efficiency:** the part of the light that goes where the phase profile sends it
  (to the focus), and its share of the incident power.
- **NA (numerical aperture):** the sine of the steepest angle the lens bends light to; a fast lens
  has a high NA and narrow zones at its edge.
