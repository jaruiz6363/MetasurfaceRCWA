# Checks

Run them all with `ctest --test-dir engine/build -C Release` after building (see the README).

## 1. Uniform layers against BerremanCalculator (`engine/tests/uniform.cpp`)

With no pattern, RCWA must give the thin-film result. The reference is BerremanCalculator's 4×4
engine. The stacks are defined once, in the test; `uniform write` writes them as Berreman stack
files in `references/uniform`, and Berreman's results are kept beside them as CSV:

```
engine/build/Release/uniform write references/uniform
for f in references/uniform/*.berr; do berreman evaluate "$f" --csv "${f%.berr}.csv"; done
```

| Case | Stack | Wavelength |
|---|---|---|
| `ar_mgf2` | air / MgF₂ 99.64 nm / glass 1.52 | 550 nm |
| `absorbing` | air / TiO₂ (2.4 + 0.01i) 120 nm / SiO₂ 200 nm / Ag (0.056 + 4.28i) 30 nm / glass | 633 nm |
| `tir` | glass 1.5 / 1.38, 100 nm / air: beyond 41.8° every order is evanescent | 600 nm |
| `quarter_wave` | air / 10 × (2.35, 58.5 nm; 1.46, 94.2 nm) / glass | 600 nm |
| `thick_metal` | air / Au-like (0.18 + 3.0i) 200 nm / glass | 633 nm |
| `thick_silicon` | air / Si (3.7 + 0.006i) 2 µm / glass 1.45 | 800 nm |

Angles 0 to 85° in steps of 5°, s and p. Each case is solved five ways: the closed form for uniform
layers; the general eigenvector path with the zero order only; with orders −3..3 (period 0.8 λ, so
some higher orders propagate in the gap and the media); with orders −3..3 at conical incidence,
φ = 35°; and as a 2D stack (y period 0.7 λ), orders −2..2 by −2..2, φ = 35°.

**Result (2026-11-05):** every R and T agrees with Berreman to 5 × 10⁻¹¹, which is the precision
Berreman prints to, all five ways.

## 2. Energy in a lossless grating (`engine/tests/energy.cpp`)

Two binary gratings, offset, with a uniform layer between, all lossless: R + T summed over orders
must be 1, for orders −0..0, −5..5 and −15..15, θ 0°, 20°, 50°, φ 0° and 30°, TE and TM.

**Result:** R + T = 1 to about 10⁻¹⁴. This checks only the bookkeeping of the patterned path; its
accuracy is the next check.

## The reference solvers themselves (`tools/wsl/smoke.py`)

Before they judge our engine, S4 and MEEP must reproduce a result already known: the MgF₂ coating
of `ar_mgf2`.

- **S4**, s and p, 0–60°, against Berreman: agrees to 5 × 10⁻¹¹.
- **MEEP**, 1D, normal incidence, 450–650 nm, 2.5 nm grid, against the single-film formula: agrees
  to 2 × 10⁻⁵ in R, as expected of FDTD at this resolution.

(2026-11-05.) MEEP warns that the cell is rounded to whole pixels; it is harmless.

## 3. Gratings against S4 (`engine/tests/grating.cpp`)

Four gratings, defined once in the test; `grating write` writes them as JSON in
`references/gratings`, and `references/gratings/run_s4.py` (in WSL, about 20 minutes) runs S4 on
them and keeps every order's efficiency beside them as CSV:

| Case | Structure | Wavelength |
|---|---|---|
| `dielectric_ridges` | air / ridges n 3.5, half filled, 300 nm / glass 1.5; period 800 nm | 633 nm |
| `three_layers` | the energy test's two offset gratings with a film between | 633 nm |
| `metal_lamellar` | air / gold-like ridges (0.18 + 3.0i), 40% filled, 100 nm / glass; period 500 nm | 633 nm |
| `two_segments` | glass / two unequal segments per period, one absorbing (2.0 + 0.05i), one 3.0, 250 nm / film 1.6, 400 nm / air; period 1000 nm | 700 nm |

Angles (θ, φ): (0, 0), (20, 0), (50, 0), (20, 30), (50, 60); TE and TM; every reflected and
transmitted order.

**Why two comparisons.** S4 and the engine treat TM differently. The engine uses Li's inverse rule
for the field normal to the ridge walls. S4's default uses Laurent's rule throughout, and its
polarization decomposition ("Normal" basis) is not Li's rule in 1D. So at a given number of orders
they need not agree in TM, and the first run did differ by up to 0.2. Two comparisons separate a
formulation bug from that difference:

1. **The same rule, the same orders.** The engine has an option, `laurent_only`, to use Laurent's
   rule as S4 does. Then two correct codes must agree to rounding: TE and TM, conical incidence,
   absorbing segments and several layers.
2. **Converged.** The engine with Li's rule (orders −50..50) against S4 extrapolated to infinitely
   many orders. In TM, Laurent's rule converges like 1/M, so 2 R(200) − R(100) estimates the limit.

**Result (2026-11-05):**

| Case | 1. Laurent, −5..5 and −15..15 | 2. Li against S4 extrapolated |
|---|---|---|
| `dielectric_ridges` | 1.4 × 10⁻¹³ | 5 × 10⁻⁵ |
| `three_layers` | 1.2 × 10⁻¹³ | 9 × 10⁻⁵ |
| `metal_lamellar` | 6 × 10⁻¹⁴ | not possible (below) |
| `two_segments` | 1 × 10⁻¹⁴ | 1.4 × 10⁻⁴ |

(The worst difference in any R or T, over 420 efficiencies in 1 and 1010 in 2.)

Comparison 2 is limited by the engine's own truncation at −50..50, not by a disagreement: in the
worst case (`two_segments`, θ 50°, TM, order −1) the engine gives T 0.254160 at −50..50 and 0.254020
at −200..200, and S4 extrapolated gives 0.254023. The tolerance is 2 × 10⁻⁴.

Convergence, `dielectric_ridges`, θ 50°, TM, R of order 0:

| Orders | Li (engine) | Laurent (engine = S4) |
|---|---|---|
| ±25 | 0.225024 | 0.213403 |
| ±50 | 0.225291 | 0.219428 |
| ±100 | 0.225326 | 0.222372 |
| ±200 | 0.225332 | 0.223850 |
| ±400 | 0.225333 | 0.224591 |

Laurent extrapolated: 2 × 0.224591 − 0.223850 = 0.225332. S4's "Normal" basis gives 0.21926 at
±200, further off than plain Laurent, so it is not used.

**The metal.** For `metal_lamellar` in TM, Laurent's rule has not settled even at ±400 orders: R of
order 0 at θ 20° goes 0.3690, 0.3688, 0.3679, 0.3672 for ±50 to ±400, drifting away from the limit,
while Li's rule goes 0.3806, 0.3816, 0.3821 (±50 to ±200), toward about 0.3826. This is the slow
Laurent convergence for metallic gratings in TM that Li (JOSA A 13, 1870, 1996) explains. S4 cannot
give the converged answer here; MEEP (check 5) or published numbers must. Li's rule also converges
only like 1/M for this metal, so ±50 orders is good to about 2 × 10⁻³ in R.

## 5. The metal grating against MEEP (`fdtd/metal_lamellar.py`)

`metal_lamellar` (check 3) in FDTD, the independent method, since S4 cannot converge it in TM:
θ 0°, 20°, 50° in the plane of incidence, TE (E along the ridges) and TM, every propagating order.

- The metal is a Drude medium fitted to ε = (0.18 + 3.0i)² exactly at 633 nm.
- A 2D cell, Bloch-periodic in x, PML above and below; the ridge edges lie on the grid.
- Each order's efficiency is the Fourier coefficient of the DFT field on a line in air (scattered
  field: the run minus one without the grating) and on a line in glass. Their sum agrees with
  MEEP's flux monitors to 3 × 10⁻⁴ or better.
- The source pulse must stay clear of grazing orders (Rayleigh anomalies): with the Bloch phase
  fixed, a frequency where an order grazes launches a wave along the grating that never reaches the
  PML. A first run with a broad pulse disagreed with its own flux monitors by 3 × 10⁻², and one
  case took 1.6 hours. The pulse width is now a fifth of the distance to the nearest anomaly.
- Grids of 10, 5 and 2.5 nm (the skin depth is 17 nm); 2 f(h/2) − f(h) extrapolates the two finest.

The engine's side is `grating limit`: Li's rule at ±100 and ±200 orders, extrapolated (TE has
converged to 10⁻⁶; TM moves like 1/M). `fdtd/compare_metal.py` prints them side by side.

**Result (2026-11-05):** MEEP extrapolated agrees with the engine to 2.3 × 10⁻⁴ in TE and
2.4 × 10⁻³ in TM, over 24 efficiencies.

| θ | Pol | Order | MEEP 10 nm | 5 nm | 2.5 nm | MEEP extrapolated | Engine |
|---|---|---|---|---|---|---|---|
| 0 | TE | R₀ | 0.25889 | 0.27152 | 0.27788 | 0.28423 | 0.28424 |
| 0 | TM | R₀ | 0.03789 | 0.02727 | 0.02380 | 0.02034 | 0.02095 |
| 0 | TM | T₀ | 0.38757 | 0.41096 | 0.42043 | 0.42989 | 0.42973 |
| 0 | TM | T±1 | 0.21719 | 0.21955 | 0.22312 | 0.22669 | 0.22872 |
| 20 | TM | R₀ | 0.37252 | 0.37284 | 0.37652 | 0.38020 | 0.38257 |
| 20 | TM | R₋₁ | 0.27837 | 0.27786 | 0.27743 | 0.27699 | 0.27700 |
| 20 | TM | T₀ | 0.11423 | 0.10846 | 0.10688 | 0.10531 | 0.10531 |
| 20 | TM | T₋₁ | 0.12370 | 0.12760 | 0.12991 | 0.13223 | 0.13387 |
| 50 | TM | R₀ | 0.13365 | 0.13147 | 0.12833 | 0.12518 | 0.12513 |
| 50 | TM | T₀ | 0.29154 | 0.29054 | 0.29387 | 0.29721 | 0.29847 |

(TE converges cleanly to first order in the grid step. TM, with the field singular at the metal
corners, does not yet: in the worst rows, R₀ at 20° and T±1 at 0°, the steps are not halving, so the
two-point extrapolation is uncertain there. Every TM value moves toward the engine as the grid is
refined.)

## 6. 2D patterns: posts (`engine/tests/two_d.cpp`, `engine/tests/posts.cpp`)

The engine now takes layers periodic in x and y (`Stack::period_y`), patterned with rectangles and
circles (`Shape`), whose Fourier coefficients are analytic (sinc products; 2 J₁(g)/g for a
circle, an ellipse in cell units when the periods differ). A 1D grating is the special case with
one order in y. By default 2D uses the normal-vector factorization (check 7); `laurent_only` gives
Laurent's rule, as S4 uses, for the same-rule comparison below.

1. **Uniform layers as a 2D stack:** the fifth way of check 1, 5 × 10⁻¹¹ against Berreman.
2. **Stripes:** a 1D grating (three layers, one absorbing segment) written as a 2D stack, orders
   −7..7 by −2..2, must give the 1D answer: (m, 0) the same and every other order no power. Agrees
   to 2 × 10⁻¹⁴, θ 0° and 30°, φ 0° and 40°, TE and TM.
3. **Energy:** lossless posts and blocks, two patterned layers, a rectangular lattice, a post
   crossing the cell's corner: R + T = 1 to 2 × 10⁻¹⁴ for orders up to −4..4 by −4..4.
4. **S4, the same rule and the same orders.** Four cases, written by `posts write` to
   `references/posts` and run by `references/posts/run_s4.py` (S4's default formulation, about
   20 seconds); S4 truncates the orders in a circle, and the engine is given exactly the orders S4
   kept:

| Case | Structure | Orders | Worst difference |
|---|---|---|---|
| `silicon_posts` | air / posts n 3.5, r 120, 400 nm, square 500 / glass | 37, 101 | 1.4 × 10⁻¹³ |
| `tio2_posts` | glass / posts n 2.4, r 100, 600 nm, square 400 / air (a metalens cell) | 37, 101 | 1.9 × 10⁻¹³ |
| `two_layers` | absorbing blocks over posts, one crossing the corner, 600 by 500 | 41, 99 | 2.8 × 10⁻¹³ |
| `metal_disks` | air / gold-like disks (0.18 + 3.0i), r 100, 50 nm, square 400 / glass | 37, 101 | 3.8 × 10⁻¹⁴ |

θ, φ: (0, 0), (30, 0), (30, 40); TE and TM; every order (3,324 efficiencies in all).

**A bug found on the way.** The first run agreed to 10⁻¹³ everywhere but one place: `tio2_posts`,
101 orders, normal incidence, off by 4 × 10⁻⁸, and the engine's answer changed by that much with
the order in which the harmonics were listed. At normal incidence the symmetric post gives modes
with equal eigenvalues; the eigensolver returned two nearly parallel eigenvectors for one such pair
(W's condition number 1.7 × 10¹², against 10² otherwise), so one direction of that eigenspace was
lost to rounding. The engine now gives each cluster of equal eigenvalues their mean and an
orthonormal basis of its eigenspace, found by inverse iteration when the eigenvectors returned are
nearly dependent. Both orderings now agree to 10⁻¹⁴, and with S4.

## 7. The normal-vector factorization (`engine/tests/two_d.cpp`, `fdtd/silicon_posts.py`)

Laurent's rule converges slowly for posts, as it does for a 1D grating in TM. The normal-vector
method (Schuster et al., JOSA A 24, 2880 (2007)) applies Li's inverse rule to the field component
normal to each boundary and Laurent's rule to the tangential one. With n(x, y) a unit vector field
normal to the boundaries, ⟦ε⟧ the Toeplitz matrix of ε, ⟦1/ε⟧⁻¹ the inverse rule and
D = ⟦ε⟧ − ⟦1/ε⟧⁻¹:

    εxx = ⟦ε⟧ − ½(D ⟦nx²⟧ + ⟦nx²⟧ D)
    εxy = εyx = −½(D ⟦nx ny⟧ + ⟦nx ny⟧ D)
    εyy = ⟦ε⟧ − ½(D ⟦ny²⟧ + ⟦ny²⟧ D)

Two choices matter, both found by testing:

- **Symmetrize.** The product D ⟦n n⟧ alone, not symmetrized, breaks energy conservation in lossless
  posts by 2 × 10⁻².
- **A smooth field.** The normal is defined only on the boundary; away from it the field is a
  choice. A field that switched abruptly made R oscillate with the number of orders. For a circle, n
  is radial, weighted by sin²(πρ/2r) inside, which removes the singularity at the center, and
  tapered as cos² outside, to zero at the inscribed circle of the cell. A rectangle takes the normal
  of its nearest edge. With several shapes, each point takes the field of the nearest boundary. A
  stripe that spans the cell has edges in one direction only, so n = x̂ and the method reduces
  exactly to Li's rule.

⟦nx²⟧ and the others come from n sampled on a grid of at least 256 × 256 (16 points per order),
by a DFT.

**Exact checks:** the stripes of check 6 with the normal-vector method agree with the 1D Li answer
to 2.5 × 10⁻¹⁴; lossless posts conserve energy to 2 × 10⁻¹³ (θ 30°, φ 40°, TE and TM).

**Convergence (2026-11-06):** `silicon_posts`, E in the plane of incidence along x, orders −M..M by
−M..M:

| M (orders) | Normal-vector, θ 0°: R₀₀ | Laurent, θ 0°: R₀₀ | Normal-vector, θ 30°: T | Laurent, θ 30°: T |
|---|---|---|---|---|
| 4 (81) | 0.102472 | 0.114353 | 0.712949 | 0.755210 |
| 6 (169) | 0.079779 | 0.089731 | 0.710334 | 0.739473 |
| 8 (289) | 0.074235 | 0.082406 | 0.710300 | 0.732628 |
| 10 (441) | 0.072195 | 0.079097 | 0.710367 | 0.728575 |
| 12 (625) | 0.071274 | 0.077229 | | |
| 16 (1089) | 0.070542 | | | |
| 20 (1681) | 0.070279 | | | |

S4 (Laurent, circular truncation) at 797 orders gives R₀₀ 0.076120 and T 0.723921. At 30° the
normal-vector T has settled to 10⁻⁴ by M = 6, while Laurent still moves by 4 × 10⁻³ at M = 10 and
its extrapolations (in 1/M, or in 1/√N for S4) give 0.712 to 0.716. At normal incidence R₀₀
converges more slowly with either rule: the values at M = 8, 10, 12 fit a + b M⁻³ with a = 0.0700,
and that fit predicted M = 16 and 20 (0.07053, 0.07027) before they were run, with mirror symmetry
(below). Laurent's extrapolate to between 0.068 and 0.072, depending on the assumed rate.

**MEEP:** the same posts in 3D FDTD, normal incidence, R and T from flux planes. The x and y mirror
symmetries cut the cell to a quarter; without them the 5 nm run was stopped for lack of memory.

| Grid | R | T | R + T |
|---|---|---|---|
| 20 nm | 0.006012 | 0.993254 | 0.999266 |
| 10 nm | 0.046280 | 0.952713 | 0.998993 |
| 5 nm | 0.060488 | 0.939245 | 0.999733 |

MEEP is still far from converged at 5 nm (the post radius is 24 cells). The steps, 0.040 then 0.014,
suggest an order near 1.5 and a limit near 0.068; first order would give 0.075 and second 0.065. So
MEEP places R between 0.065 and 0.075: consistent with the normal-vector 0.070, but not precise
enough to separate it from Laurent's limit. A 2.5 nm run (about 10 hours) would narrow it.

## Batches on threads (`engine/tests/batch.cpp`)

`solve_all` solves independent jobs (wavelengths, angles, post sizes) on several threads. A sweep of
64 jobs, the silicon posts and a 1D grating over 32 wavelengths, must give bit-identical results to
solving them one by one, and a job that throws must reach the caller. Both hold.

Speed-up on this machine (10 cores, 16 hardware threads), 2026-11-06:

| Orders | One by one | 4 threads | 8 threads | 16 threads | Peak memory, 16 threads |
|---|---|---|---|---|---|
| −4..4 by −4..4 | 14.2 s | | | 1.8 s (7.9×) | 0.18 GB |
| −6..6 by −6..6 | 84.8 s | 24.9 s (3.4×) | 15.4 s (5.5×) | 11.6 s (7.3×) | |
| −8..8 by −8..8 | 350 s | | | 55.6 s (6.3×) | 2.0 GB |

The speed-up falls as the matrices grow past the caches. Memory is about 0.12 GB per thread at ±8
and 0.7 GB at ±12, so at ±12 fewer threads than 16 may be needed.

## Mirror symmetry (`engine/tests/symmetry.cpp`)

When every layer is mirror symmetric about x = 0 (the same mirror as about the cell's center) and
kx = 0, the fields split into parts even and odd under that mirror, which do not couple; likewise
for y. With Ex even under the mirror, Ey and Hx are odd and Hy even, so a part is fixed by the
parity of Ex. The incident order excites at most two parts (Ex even, Ey even), and each is solved
in a basis of combinations of a harmonic and its mirror images: a quarter of the size at normal
incidence (both mirrors), a half in the xz or yz plane (one mirror). `Options::symmetry`, on by
default, finds the mirrors from the shapes; the normal-vector field is made exactly symmetric for a
symmetric layer, since rounding could otherwise break a tie differently at a point and its image.

Every R and T, every order, against the full solve: the posts, two patterned layers on a
rectangular lattice (blocks at the cell's corner and edge, a post at its center), and 2D stripes,
at θ, φ = (0, 0), (0, 30), (30, 0), (30, 90), (30, 40), with s, p and mixed polarization, agree to
5 × 10⁻¹⁴. A post off center in x agrees to 6 × 10⁻¹¹ at normal incidence: it keeps a mirror about
its own center, which the sampled normal field breaks by about 10⁻⁹, so the full solve has pairs of
modes 10⁻¹¹ apart that it takes as equal; the symmetric solve keeps them apart.

Speed, the silicon posts, one solve (2026-11-06):

| Orders | Full | Symmetric |
|---|---|---|
| −8..8, normal | 8.6 s | 0.49 s (18×) |
| −10..10, normal | about 60 s | 1.7 s (35×) |
| −12..12, normal | about 90 s | 4.4 s (20×) |
| −16..16, normal | | 22.6 s |
| −20..20, normal | | 82 s |
| −10..10, θ 30° (one mirror) | 30.7 s | 5.0 s (6×) |

The P and Q matrices of each layer are still built over all the harmonics, which now limits the
speed-up at the larger orders; building them by parts would give more.

## Complex amplitudes (`engine/tests/amplitudes.cpp`)

Each order now carries its complex s and p amplitudes, reflected and transmitted (`Order::rs, rp,
ts, tp`), in exp(−iωt), with phases referred to x = y = 0, the top of the stack for reflection and
its bottom for transmission; the convention for p is in `rcwa.hpp`. Against the Airy formulas
for a film, s and p, 0 to 80°, solved as a uniform layer and as a 2D layer by eigenvectors:

| Case | Worst difference |
|---|---|
| air / n 2.0, 180 nm / glass 1.5 | 6 × 10⁻¹⁶ |
| air / absorbing 2.4 + 0.3i, 120 nm / 1.45 | 3 × 10⁻¹⁵ |
| glass / 1.38, 100 nm / air, through total internal reflection | 2 × 10⁻¹⁵ |

Two bugs were found this way, both in Eigen's handling of complex vectors: `a.dot(b)`
conjugates `a`, and `cross()` conjugated k; s and p are now written out. The symmetry test
also compares every amplitude, symmetric against full: 2 × 10⁻¹³.

## A post library against MEEP (`engine/tools/library.cpp`, `fdtd/post_phase.py`)

`library` tabulates a metasurface post's zero-order transmission against its radius and the
wavelength, on threads and with symmetry: T, the complex t and its phase, unwrapped along the
radius. The default case, a metalens cell: glass 1.46 / posts n 2.4, 600 nm tall, square lattice
400 nm / air, 633 nm, light from the glass. Nineteen radii take 2 s at orders ±8; the phase moves
by less than 0.5° from ±8 to ±16.

MEEP measures the same: the mean of Ey on a plane in air is the zero order, and its ratio to the
run with no post is t(r) / t(0). Phase in degrees, relative to no post:

| Radius (nm) | RCWA ±16 | MEEP 20 nm | MEEP 10 nm | MEEP extrapolated |
|---|---|---|---|---|
| 20 | 2.09 | 2.40 | 2.14 | 2.05 |
| 60 | 28.39 | 28.98 | 28.53 | 28.38 |
| 80 | 70.22 | 70.72 | 70.58 | 70.53 |
| 100 | 157.98 | 159.40 | 158.49 | 158.18 |
| 120 | 252.58 | 254.80 | 253.15 | 252.60 |
| 140 | 313.80 | 316.49 | 314.57 | 313.93 |
| 160 | 348.67 | 354.74 | 350.27 | 348.78 |
| 180 | 381.41 | 386.48 | 382.99 | 381.83 |

(Extrapolated as second order in the grid step, which MEEP's subpixel averaging gives a lossless
dielectric.) MEEP converges onto the engine, to about 0.4° extrapolated. T agrees likewise: with
no post MEEP gives 0.96529 at 10 nm against the Fresnel 0.96503 the engine gives exactly, and at
160 nm, the worst, 0.8685 against 0.8634, moving toward it.

## Power absorbed in each layer (`engine/tests/absorption.cpp`)

`Options::absorption` gives the power absorbed in each layer (`Result::absorbed`), from the flux
at each interface: the fields in the gap medium there come from the S-matrices on either side.
In Rumpf's normalized fields the flux is Im Σ(Ex Hy* − Ey Hx*), and it equals (1 − R) kz pin at the
top and T kz pin at the bottom exactly, which fixes the scale with nothing fitted.

- A uniform stack of four films, three absorbing (one a metal), s and p, 0 to 80°, against Born
  and Wolf's characteristic matrices layer by layer: 2 × 10⁻¹⁵.
- Absorbing posts between a lossless film and an absorbing one, on a lossy substrate: R + T + the
  absorbed powers = 1 to 10⁻¹⁵, the lossless film absorbs 2 × 10⁻¹⁵, and symmetric against full
  solves agree to 3 × 10⁻¹⁴.

## 8. A published multilayer device: Schlipf and Fischer 2021 (`engine/tests/schlipf.cpp`)

J. Schlipf and I. A. Fischer, Opt. Express 29, 36201 (2021): a germanium photodiode under an
aluminum nanohole array, a refractive-index sensor. The analyte (index n) fills the holes and the
space above; below are SiO2, Si 20 nm, Ge 20 nm, Ge 480 nm and a Si substrate, at 1300 nm and
normal incidence. Table 1 gives six designs (pitch, hole diameter, Al and SiO2 thicknesses) with
their responsivity R_opt = A λ e / hc (A the power absorbed in Ge) and FOM* = |dR_opt/dn| / R_opt.
The stack and materials (Rakić Al, Malitson SiO2, the Nunley Ge and Schinke Si tables) are taken
from the authors' code, RigorousCoupledWaveAnalysis.jl; the tables are in `references/schlipf`.

**Against the authors' code.** Their code uses Laurent's rule, the inverse of the ε matrix for
Ez and square truncation −N..N, which is the engine's `laurent_only`. Run on all six designs at
n = 1.349, 1.35 and 1.351 (`references/schlipf/run_rcwa_jl.jl`), its R, T and power flow into
every layer agree with the engine to 5 × 10⁻¹² at N = 5 and 7 × 10⁻¹² at N = 10.

**Against Table 1.** Neither code reproduces the table at its stated settings. At N = 10, the
authors' code gives R_opt = 39.9 mA/W for the design of Augel et al. (Table 1: 189) and 162 for
r = 100 (202). The authors' example counts the power absorbed in both Ge layers, 20 and 480 nm;
counting only the 480 nm layer lowers R_opt by about 5 %, which does not explain the gap. With
more orders, and with the normal-vector rule (which converges much faster for a metal; check 7):

| Design | Table 1 R_opt | Laurent N 10 | Laurent N 20 | NV N 10 | NV N 15 | NV N 20 | Table 1 FOM* | NV N 20 FOM* |
|---|---|---|---|---|---|---|---|---|
| Augel et al. | 189 | 39.9 | 49.2 | 57.9 | 62.6 | 64.4 | 49 | 139 |
| r=10 | 276 | 215.0 | 244.9 | 278.7 | 291.0 | 291.8 | 15 | 6.6 |
| r=30 | 244 | 188.5 | 222.2 | 258.3 | 272.2 | 273.7 | 26 | 13.9 |
| r=100 | 202 | 162.0 | 199.4 | 234.2 | 247.7 | 251.1 | 48 | 23.1 |
| r=300 | 173 | 130.5 | 158.7 | 175.1 | 203.9 | 204.4 | 82 | 63.0 |
| r=1000 | 118 | 98.1 | 129.0 | 149.3 | 161.0 | 166.4 | 116 | 84.3 |

(R_opt in mA/W, both Ge layers; FOM* in RIU⁻¹ from n ± 0.001.) Laurent creeps toward the
normal-vector values, which move by 3 % or less from N = 15 to 20. The converged responsivities
of the five optimized designs are 6–41 % above the table and keep its ranking, but their FOM* are
25–55 % lower, and the Augel design is a factor of three lower in R_opt and three higher in FOM*.
Since the authors' code and the engine agree to rounding, the gap is in the inputs to Table 1
(the material data, the definition of A or the dimensions as printed), not in the solver; the
check here is the agreement with their code.

## 9. Silicon posts for a metalens: Arbabi et al. 2015 (`references/arbabi`)

A. Arbabi et al., Nat. Commun. 6, 7069 (2015), Fig. 1d: transmission and phase of a hexagonal
lattice (800 nm) of amorphous silicon posts (n = 3.43, 940 nm tall) on fused silica, at 1550 nm,
against the post diameter, 200 to 550 nm. The paper gives the curves only as a figure, and
neither its solver nor the silica index (1.444 is used here), so the comparison is by eye.

`tools/library` now takes `lattice=hexagonal`, solved as the rectangular cell 800 × 800√3 nm
with a post at the center and at the corners, and `from=top` for light from the air side. At
1550 nm only the zero order propagates. Orders ±7 and ±9 (±12 and ±16 in y) agree to 0.001 in T
and 0.002 × 2π in phase from 200 to 520 nm, away from the resonance; ±9 takes 75 s for 56 diameters on 4 threads.

| Diameter (nm) | 200 | 250 | 300 | 350 | 400 | 450 | 500 |
|---|---|---|---|---|---|---|---|
| T | 0.980 | 0.991 | 0.992 | 0.941 | 0.980 | 0.970 | 0.947 |
| Phase / 2π, from D = 200 | 0 | 0.047 | 0.155 | 0.446 | 0.754 | 0.863 | 0.953 |

The curves (`references/arbabi/fig1d_engine.png`) have the shape of Fig. 1d from 200 to 520 nm: T above
0.94 except at one narrow resonance, a shallow dip near 350 nm, and the phase rising through
0.5 near 355 nm and nearly 2π by 520 nm. The resonance falls at 431 nm (T down to 0.26),
against about 420 nm in the figure's shaded band, a shift of 2–3 %, about what an unstated
silica index or a coarse FDTD grid would give. As the paper says, the square lattice of the same
period behaves almost the same: the phase within 0.05 × 2π and T within 0.04 up to 500 nm.

## 4. Binary gratings: Moharam et al. 1995 (`engine/tests/moharam.cpp`, `references/moharam`)

M. G. Moharam et al., JOSA A 12, 1068 (1995), Figs. 2 and 3: ridges of n = 2.04 in air on a
substrate of 2.04, light from air at 10°, TE, TM and conical (φ = 30°, ψ = 45°), periods λ and
10λ. The paper has no tables, only curves of the first transmitted order DE1 against depth
(Fig. 2) and against the number of harmonics (Fig. 3), and it leaves three things to infer: the
fill factor (0.5 fits), which first order (kx = k0(sin θ − λ/Λ), the engine's m = −1) and the
sign of p in ψ = 45° (theirs points the other way from the engine's, so te = 1/√2, tm = −1/√2;
the other sign gives 0.455 instead of 0.32).

| Depth 0.5λ | Period λ: TE | TM | conical | Period 10λ: TE | TM | conical |
|---|---|---|---|---|---|---|
| Fig. 3, read off | 0.29 | 0.47 | 0.32 | 0.36 | 0.36 | 0.36 |
| Engine | 0.2940 | 0.4713 | 0.3275 | 0.3544 | 0.3568 | 0.3564 |

R + T = 1 to 10⁻¹³, the paper's criterion being 10⁻¹⁰. Fig. 2 drawn by the engine
(`references/moharam/fig2_engine.png`, 6006 solves) matches the paper's panel for panel: the five
peaks of 0.36–0.40 at period 10λ, the small oscillations at 45–50λ, and at period λ the
irregular curves peak for peak (TE 0.58 at 1.35λ, TM 0.58 at 48.4λ). The one value that does not
agree is Fig. 3's deepest case, period λ and depth 50λ: the engine gives TE 0.183, TM 0.357,
conical 0.014 (converged to 10⁻³), where the figure reads about 0.27, 0.38 and 0.02. At that
depth DE1 changes by 0.4 per wavelength of depth, the engine's value at 50λ continues the curve
of their own Fig. 2, and TM in their code (Laurent) is still climbing in Fig. 3; so this is left
as a reading of the figure rather than a failure.

## 10. Stacked metasurfaces: Zhou et al. 2018 (`engine/tools/stacked.cpp`, `references/zhou`)

Y. Zhou et al., Nano Lett. 18, 7529 (2018): amorphous silicon posts 750 nm tall in PDMS (1.4),
square lattice 600 nm, at 1180 nm (n_Si 3.547) and 1680 nm (3.47). Two such layers, a few µm
apart, focus both wavelengths; the design assumes the layers do not interact, t = t1 t2.

**One layer (Fig. 2b,c).** The paper computed it with S4. The engine
(`references/zhou/fig2bc_engine.png`) reproduces the curves away from resonances: at 1680 nm the
phase rises smoothly to 0.62 × 2π at r = 250 nm (figure about 0.65) with T falling to 0.85 near
240 nm; at 1180 nm the phase rises through 0.25 × 2π at 120 nm, the dip at 132 nm goes to zero,
and the phase reaches 2π at about 240 nm. Outside the resonances the normal-vector rule and
Laurent's agree to 0.013 in T and 2° in phase at ±11.

In the paper's second gray stripe (1180 nm, r ≈ 205–212 nm) the rules disagree. Laurent at ±4
to ±8, which is what S4 gives by default, has two deep dips at 206–210 nm, as in Fig. 2b; at ±15
one is left, at 210.5 nm, and its floor is rising (0.000 at ±11, 0.023 at ±15). The normal-vector
rule, stable from ±8 to ±15, has no dip there (T ≥ 0.91, the phase winding fast through 211 nm)
and instead a dip only 0.1 nm wide at 184.4 nm where T reaches 0. The paper excludes these radii
from its library, so its design does not depend on which is right.

**MEEP settles it (`fdtd/zhou_resonance.py`).** Holding r = 210 nm and sweeping the wavelength
instead, one broadband pulse gives the spectrum 1140–1220 nm; both rules see the resonance there,
but differently (`references/zhou/resonance_engine_meep.png`):

| | Dip (nm) | Peak after it (nm) | T at 1190 nm |
|---|---|---|---|
| MEEP, resolution 80 / 120 / 160 µm⁻¹ | 1176.5 / 1176.0 / 1175.5 | 1180.0 / 1179.0 / 1179.0 | 0.892 / 0.890 / 0.884 |
| Normal vector, ±8 / ±15 | 1175.0 / 1175.0 | 1178.0 / 1178.0 | 0.884 / 0.885 |
| Laurent, ±8 / ±15 | two dips, 1177 and 1182.5 / one, 1176–1179 | 1190 or later / 1184.0 | 0.998 / 0.938 |

MEEP has the normal-vector rule's line shape: a Fano dip to about 0.1, T back to 1.0 three
nanometers later, then 0.88. At resolution 160 (3.75 nm grid) its edge lies about 0.5 nm to the
red of the normal-vector rule's at ±15, which moves the same way with orders (0.2–0.3 nm from ±8
to ±15); off the edge they agree to 0.01. MEEP's flux varies by about 0.01 between resolutions
and its peak overshoots 1 by 0.016, so it does not resolve the last half nanometer. Laurent's rule
puts the peak 5 nm too far to the red, keeps T near zero for 4 nm, and leaves T 0.05–0.1 too high
past the resonance, still changing with orders, so the deep dips at 205–212 nm in the paper's Fig. 2b (S4, Laurent by default) are
an artifact of the factorization rule, not of the posts. (2026-11-08; MEEP, 2 processes, 4907 s
at resolution 160.)

**Two layers.** `tools/stacked` solves the stack posts / PDMS spacer / posts for every pair of
radii (100–250 nm in 10 nm steps, without the resonances at 1180 nm) and compares the zero-order
t with the noninteracting t1 t2 e^{ikns}:

| Spacer (µm) | 0.1 | 0.25 | 0.5 | 1 | 2 | 5 |
|---|---|---|---|---|---|---|
| 1180 nm: t1 t2, worst \|Δt\| | 0.91 | 0.099 | 0.081 | 0.074 | 0.087 | 0.088 |
| 1180 nm: with bounces, worst | 0.89 | 3.2 × 10⁻² | 8.2 × 10⁻³ | 1.9 × 10⁻⁴ | 7.5 × 10⁻⁸ | 2.4 × 10⁻¹⁵ |
| 1680 nm: t1 t2, worst \|Δt\| | 0.13 | 0.11 | 0.13 | 0.12 | 0.12 | 0.12 |
| 1680 nm: with bounces, worst | 4.8 × 10⁻² | 2.1 × 10⁻² | 1.3 × 10⁻³ | 2.7 × 10⁻⁵ | 2.8 × 10⁻⁹ | 2.5 × 10⁻¹⁵ |

"With bounces" is t1 t2 e^{ikns} / (1 − r1 r2 e^{2ikns}), the light reflected back and forth
between the layers. Only the zero order propagates in PDMS, so once the evanescent orders have
died across the spacer this is exact, and the engine's stacked solution meets it to 2 × 10⁻¹⁵ at
5 µm: a check of the multilayer S-matrices against single layers. The residual falls by a factor of
about 50 per 500 nm, which is the near-field coupling: it matters only below about 1 µm. The
noninteracting product misses the bounces at every spacing, by up to 0.16 in |t|² and 8° in phase
at the paper's 5 µm (rms 0.03–0.04 in t), which bears on the doublet efficiencies the paper
reports below a single layer's.

## The metasurface surface in Optiland (`examples/optiland`)

`check_port.py` checks the Python port of `metasurface.hpp` against the header itself, through
`engine/tools/msquery`: 400 random lookups in each example library (inside and outside the grids,
azimuths from −400° to 400°, so every fold and mirror), the media, the choice of posts (all 3600
phase bins) and 200 lookups in the zone average. The port agrees to 7 × 10⁻¹⁶, and on which
lookups fall outside the library, and chooses the same post in every bin.

`check_optiland.py` checks the surface in Optiland against references that share none of its
frame code: Optiland's own phase surface, and the engine solved at each ray's own angles by
`tools/library` and `tools/supercell` (their raw output, in the engine's s and p).

| Check | Worst difference |
|---|---|
| 200 rays: direction and path against Optiland's phase surface with the same phase | 0 |
| One post at the vertex, s and p in, θ = 0, 10, 20° in the glass, φ = 0, 15, 30, 45° and 75, 105, −15, 195° (folded by the lattice): the field after the surface, polarized trace, against the engine's zero order at that azimuth | 4.6 × 10⁻¹⁶ |
| The same, unpolarized trace: the ray's intensity against the engine's transmitted power | 9.4 × 10⁻¹¹ (the file's 10 digits) |
| Supercells, a ray where the zone is 3 posts wide, 10° in the glass and ±60° from the grating vector: direction and field against the engine's order (1, 0) at that azimuth | 0 and 2.4 × 10⁻¹⁶ |
| Three targets, 600, 633 and 700 nm chosen together, 20 rays: direction and path at each target against the design wavelength's | 2.2 × 10⁻¹⁶ and 6.9 × 10⁻¹⁸ |
| The same: each ray's power against its own target's zone average, with the sampling loss of its zone width at that wavelength | 1.7 × 10⁻¹⁶ |
| The same: a ray at 650 nm, no target, is vignetted | exactly |

Both run on Optiland 0.6.2 and on its main branch of 2026-11-08. (2026-11-09; the three
targets 2026-11-10.)

## The C interface (`engine/tests/c_api.c`)

The shared library (`rcwa_c`), through its C interface only, from a program compiled as C:

| Check | Worst difference |
|---|---|
| A bare interface, air to glass at 30°: t_s and t_p against the Fresnel coefficients | 1.4 × 10⁻¹⁶ |
| Lossless TiO₂ posts at θ 20°, φ 30°, mixed polarization, orders −4..4 by −4..4: R + T = 1 | 8 × 10⁻¹⁴ |
| The same posts twice in a batch on two threads, against the single solve | 0 (bit for bit) |
| A lossy grating over a film: absorbed power reported per layer, R + T + absorbed = 1 | 3 × 10⁻¹⁶ |
| A lossy incident medium, and a shape in a layer that does not exist: refused with a message | |
| A fin at 30°, an ellipse, a triangle and a ring through the new functions, lossless: R + T = 1; a fin across the ring's edge refused when solved | 10⁻¹³ |

The same results on Windows (MSVC 19.44) and Linux (GCC 11.4, Ubuntu 22.04), where the library
exports only the `rcwa_*` functions. (2026-11-09.)

## 11. Turned rectangles, ellipses, polygons and nested shapes (`engine/tests/shapes.cpp`, `engine/tests/posts.cpp`)

The 2D shapes now include rectangles turned by any angle, ellipses, polygons, and shapes nested
inside others (a ring is a circle with a circle of the layer's material inside it). Their Fourier
coefficients are exact: sincs in the rectangle's own axes, 2 J₁(g)/g for an ellipse with g in its
own axes, and for a polygon a sum over its edges by the divergence theorem,
(j/|k|²) Σ (kx ey − ky ex) e^{−ik·m} sinc(k·e/2), for each edge e with midpoint m. A nested shape
adds the difference between its material and the one it lies in. Rectangles along the axes and
circles keep their former formulas, so the results of checks 1–10 do not change. The normal field
comes from the nearest point of each new shape's outline (an ellipse's as a polygon of 128
corners), weighted inside an ellipse as inside a circle.

**Against S4, the same rule and the same orders**, as in check 6, three more cases:

| Case | Structure | Orders | Worst difference |
|---|---|---|---|
| `tio2_fins` | glass / TiO₂ fins 260 × 80, turned 30°, 600 nm, square 400 / air (a geometric-phase cell) | 37, 101 | 2.4 × 10⁻¹³ |
| `ellipses_rings` | air / a silicon ellipse turned −20° and a TiO₂ ring, off center, 500 by 400 / glass | 41, 99 | 2.2 × 10⁻¹³ |
| `polygons_nested` | glass / a silicon triangle; then a TiO₂ circle holding an absorbing square turned 20°, holding a quadrilateral hole, in a film, 500 by 450 / air | 41, 101 | 1.7 × 10⁻¹³ |

θ, φ: (0, 0), (30, 0), (30, 40); TE and TM; every order. S4 takes polygon corners
counterclockwise; `run_s4.py` orders them so. (2026-11-09.)

**Without reference data** (`shapes`), each pair the same structure:

| Check | Worst difference |
|---|---|
| Laurent: a rectangle turned by 180°, and by 90° with its widths swapped, against the rectangle | 2.9 × 10⁻¹³ |
| Laurent: the rectangle as a polygon, either way round, square and 400 by 300 lattices | 3.5 × 10⁻¹³ |
| Laurent: a circle as an ellipse of equal axes, turned 33°, on a 400 by 300 lattice | 5.7 × 10⁻¹³ |
| Laurent: an ellipse turned by 90° with its axes swapped; a circle holding a circle of its own material | 0 |
| Normal vectors: the problem turned by 90° about z (fin at 30° in x polarization against the fin at 120° in y, likewise an ellipse and a triangle): order (m, n) against (−n, m) | 1.1 × 10⁻¹³ |
| Normal vectors: six lossless shapes in one layer, three nested, conical incidence: R + T = 1 | 2.5 × 10⁻¹³ |
| Normal vectors: a mirror-symmetric layer (ellipse, diamond, ring, triangle), symmetric against full solve | 1.8 × 10⁻¹³ |
| A fin at 30°, which shares no mirror with the cell: symmetry on and off give the same | 0 |
| Refused: overlapping circles, a later circle covering an earlier one, a fin across a circle's edge, a polygon of two corners; touching shapes allowed | |

**Convergence**, T₀₀ at 633 nm, orders −M..M by −M..M. Fin, ellipse and triangle at θ 20°, φ 30°,
s in:

| M | TiO₂ fin 30°, normal vectors | Laurent | Si ellipse 25°, normal vectors | Laurent | Si triangle, normal vectors | Laurent |
|---|---|---|---|---|---|---|
| 4 | 0.945649 | 0.939965 | 0.836485 | 0.882895 | 0.163943 | 0.200918 |
| 6 | 0.945780 | 0.942289 | 0.898938 | 0.897719 | 0.159560 | 0.190893 |
| 8 | 0.945596 | 0.942623 | 0.905530 | 0.901732 | 0.160686 | 0.183042 |
| 10 | 0.945585 | 0.943437 | 0.906883 | 0.903702 | 0.160946 | 0.178042 |
| 12 | 0.945557 | 0.943582 | 0.907163 | 0.904900 | 0.160623 | 0.174717 |

A silicon ring (radii 180 and 90 nm, 400 nm tall, square 500, on glass), normal incidence:

| M | 8 | 12 | 16 | 20 | 24 |
|---|---|---|---|---|---|
| Normal vectors | 0.472193 | 0.450746 | 0.444237 | 0.441450 | 0.440812 |
| Laurent | 0.322178 | 0.354390 | 0.371667 | 0.383386 | 0.392607 |

As for posts (check 7), the normal-vector rule settles within 2 × 10⁻³ by M = 8 for the fin, the
ellipse and the triangle, where Laurent's still moves by 10⁻⁴ to 3 × 10⁻³ per step at M = 12. The
ring, two close boundaries 90 nm apart in silicon, is the slowest: the normal-vector rule settles
to 0.441 by M = 20–24, while Laurent's creeps up as 1/M and is still 0.05 short at M = 24; its
extrapolation in 1/M from M = 20 and 24, (24 T₂₄ − 20 T₂₀) / 4, gives 0.439, so the two meet.

**Ties in the normal field.** Inside a corner, a point on the bisector is equally near two edges.
The normal there was taken from whichever edge came first in the outline, so a shape's own turns
and mirrors did not map the field onto itself. A cross lit at azimuths 15° and 285°, the same
problem turned by 270°, differed by 2 × 10⁻⁵ (check 12). Such a point now takes the direction of
the sum of the tied edges' directions, which the shape's symmetries keep, and the two agree to
5 × 10⁻¹¹. Where the directions cancel (midway between two parallel edges) either one serves,
since the method uses only n nᵀ. The tables above are unchanged to the digits shown, and checks
1–10 do not use outlines.

## 12. Meta-atom libraries (`engine/tests/atoms.cpp`)

A library can now be made of seven meta-atoms (post, hole, ring, square, cross, fin, ellipse;
[METASURFACE.md](METASURFACE.md#the-library)), each set by named parameters, and states the
symmetry its cells share. The lookup folds any azimuth into the range the library covers by that
symmetry, and interpolates in every parameter. Each case below is a small library (TiO₂-like
n = 2.4, 500 nm tall, period 400, on glass, from the glass side, 633 nm, orders −4..4), solved,
written, loaded back and looked up:

| Library | Symmetry | Azimuths stored | Folded azimuths against a direct solve | Worst difference |
|---|---|---|---|---|
| round posts, square lattice | C4v | 0, 15, 30, 45 | 105, 60, 330 | 4 × 10⁻¹¹ |
| rings (ratio 0.5), square | C4v | 0, 15, 30, 45 | 75, 195 | 5 × 10⁻¹¹ |
| holes, hexagonal, Laurent's rule | C6v | 0, 15, 30 | 45, 75, 195, 315 | 6 × 10⁻¹¹ |
| holes, hexagonal, normal vectors | C6v | 0, 15, 30 | 45, 75, 195, 315 | 8 × 10⁻⁸ |
| squares, hexagonal | C2v | 0, 30, 60, 90 | 120, 240, 330 | 6 × 10⁻¹¹ |
| crosses, square | C4v | 0, 15, 30, 45 | 60, 165, 285 | 6 × 10⁻¹¹ |
| fins at 0°, square | C2v | 0, 30, 60, 90 | 150, 240, 300 | 6 × 10⁻¹¹ |
| fins at 30°, square | C2 | 0 to 180 by 30 | 210, 300, −90 | 6 × 10⁻¹¹ |
| ellipses at 25°, hexagonal | C2 | 0 to 180 by 60 | 240, 300 | 5 × 10⁻¹¹ |

θ = 20°; the Jones matrix entries compared. A folded azimuth that lands on the grid must give the
direct solve at that azimuth, to the 10 decimals the file keeps. That checks the symmetry claimed
for each atom and the sign a mirror gives t_sp and t_ps. At the grid points themselves the lookup
returns the solve to 7 × 10⁻¹¹. At θ = 0 the same folds agree as well: to 6 × 10⁻¹¹, and to
6 × 10⁻⁹ for hexagonal holes with normal vectors.

**Hexagonal lattices.** The first run folded hexagonal holes with errors of 10⁻²: the lattice is
solved as its rectangular cell, and a rectangular block of orders does not keep the lattice's 60°
turns, so the fold was off by the truncation error. The orders are now the hexagonal reciprocal
lattice within a circle (`atoms.hpp`, `lattice_options`), leaving out the cell's orders with
m + n odd, which carry nothing. With Laurent's rule the fold is then exact. With normal vectors it
is good to 8 × 10⁻⁸: the normal field is sampled on the rectangular cell's grid, which is not
sixfold symmetric; a turn by 180°, which that grid keeps, agrees to 7 × 10⁻¹¹.

Also checked: a fin library at 0° and 30° is C2; the lookup refuses a parameter outside the grid
and the wrong number of parameters; the choice of atoms refuses a library of several parameters;
the catalog refuses a cross wider than long, a ring whose hole is as large as the ring, a fin or
a square that reaches its neighbors, a negative size and an unknown atom; and the example post
and supercell libraries, written before meta-atoms, load as round posts (C4v) and supercells
(C1v). (2026-11-09.)

**The geometric phase** (`atoms`, part 6). TiO₂-like fins (n 2.4) 230 × 100 nm, 700 nm tall, in a
300 nm square lattice on glass, at angles every 7.5°, normal incidence, 633 nm, orders −4..4. The
fins are chosen for each circular channel, then each chosen fin is solved directly:

| Channel | Phase against the target | Fin turn over a 2π zone | Conversion | Zone average: design / unconverted / other conversion |
|---|---|---|---|---|
| x+iy > x−iy | within 1.9° | +180.0° | 0.758–0.824 | 0.785 / 8 × 10⁻¹⁶ / 0.024 |
| x−iy > x+iy | within 1.9° | −180.0° | 0.758–0.824 | 0.785 / 8 × 10⁻¹⁶ / 0.024 |

The phase error is the lookup's interpolation in angle; it falls with the step: 5.1° at 15°, 2.6°
at 7.5°, 1.4° at 5° (24 phases each). The unconverted light averages out exactly: it repeats every
90° of fin angle (the fin's C2 and the lattice's C4), so over a zone it cancels. The 0.024 left in
the other conversion does not shrink with finer angles. It is the lattice: a turned fin is not
exactly the fin turned (its conversion varies by 8% with angle, its phase by up to 3.5° from 2α).

The first version of this check used a 400 nm period and failed by 10°. Scanning the angle showed
a sharp dip in conversion near 15°, where 7.5° and 22.5° converted well, with both rules and at
−4..4 and −8..8 orders. The cell was beside a lattice resonance: λ/(nΛ) = 1.08 in the glass, just
above the point where a diffraction order appears. The 300 nm period (1.45) is smooth in angle.

**Interpolating through zero.** The port check first disagreed in a C2 fin library, by 1.1,
between azimuths 60° and 120°. There t_sp at the two azimuths are exact opposites, mirror images
about the fin's axis. Interpolating in magnitude and phase "the shorter way" is undefined for a
phase difference of exactly π, and C++ and NumPy round the half differently, so they turned
opposite ways. Both answers were wrong anyway, since the entry is zero at 90° and never reached
it. Both lookups now interpolate opposite entries linearly through zero. No pair in the example
post libraries is opposite, so their results are unchanged: the example metalens gives the same
efficiencies (0.90 at 633 nm, 0.80 at 700 nm, about 0.2 at 532 nm) and spots as before.

**The Python port** (`examples/optiland/check_port.py`) now reads any library and takes more
libraries on its command line. Against `msquery`, for the example posts and supercells and for
small libraries of fins (C2, two wavelengths, two widths), hexagonal holes (C6v) and rings (two
parameters):
- **Lookups:** agree to 1.1 × 10⁻¹⁵ at 400 random points each, inside and outside the grids,
  every azimuth.
- **Choice of atoms:** identical in all 3,600 bins (fins for x+iy > x−iy, the rest for y > y).
- **Zone average:** agrees to 5 × 10⁻¹⁶.

`check_optiland.py` passes unchanged. (2026-11-09.)

**The frame at normal incidence** (`atoms`, part 7). The example fin library
(`examples/libraries/tio2_300_fins.csv`) traced in Optiland (`fin_metalens.py`) sent 0.37 of the
opposite hand to the focus at 532 nm and 3°. A fine scan in θ at 532 nm showed why. From θ = 0 to
0.5°, at φ = 90°, t_ss and t_pp traded values and t_sp and t_ps changed sign, then varied smoothly.
The engine takes s = y at normal incidence whatever φ is, while at any θ > 0, s = z × k turns with
φ. So below the first oblique θ the lookup blended matrices in two frames 90° apart. A round post's
matrix is the same in every frame at normal incidence (t_ss = t_pp and t_sp = t_ps = 0, to 10⁻¹⁰ in
the example post library), so the post libraries never showed it. `solve_library` now writes the
θ = 0 rows in the limit along their own φ, s = (−sin φ, cos φ, 0), which is y at φ = 0. Rows at
φ = 0 are unchanged. The θ = 0 rows of the fin library were solved again and replaced. The test now
checks every atom: a row at θ = 0 against a direct solve at θ = 0.01°, at each azimuth, agrees to
1.2 × 10⁻⁶. After the fix the opposite hand gets 0.012 at 3° and 0.027 at 6°. The unpolarized
efficiency did not change, since the power a matrix transmits does not depend on the frame it is
written in. The supercell library was right all along: its reader expects s = y at θ = 0.
(2026-11-10.)

**The geometric-phase metalens** (`examples/optiland/fin_metalens.py`). It is the example metalens
(f = 2 mm, aperture 1 mm, on 0.5 mm of fused silica, designed at 633 nm) with the fin library
(TiO₂ fins 230 × 100 × 700 nm, 300 nm lattice, angles every 7.5°, orders −6..6, within 0.011 of
−8..8), chosen for x+iy in and x−iy out, in the sampled mode. The share of the light reaching the
focus, averaged over the pupil, at fields 0°, 3° and 6°:

| Input | 532 nm | 633 nm | 700 nm |
|---|---|---|---|
| x+iy (the design's hand) | 0.880 / 0.786 / 0.687 | 0.875 / 0.879 / 0.884 | 0.578 / 0.581 / 0.583 |
| x−iy (the other hand) | 0.010 / 0.012 / 0.027 | 0.001 / 0.001 / 0.001 | 0.002 / 0.002 / 0.002 |
| unpolarized | 0.445 / 0.399 / 0.357 | 0.438 / 0.440 / 0.443 | 0.290 / 0.291 / 0.293 |

The other hand gets the opposite phase and leaves in another order, so unpolarized light delivers
half. At the focus, x+iy in arrives as x−iy to 0.985 at 633 nm. The phase is the same at every
wavelength, so the focal length goes as 1/λ: 2.394 mm at 532 nm and 1.800 mm at 700 nm, against
2.000 mm at 633 nm. At 532 nm the fins lose efficiency with the angle of incidence (in a fine scan,
T_s falls from 0.47 to 0.22 between 0.5° and 6° in the glass), hence 0.69 at 6°. (2026-11-10.)

**The choice for two targets** (`atoms`, part 8; [METASURFACE.md](METASURFACE.md#choosing-atoms-for-two-targets)).
With the example posts, 120 phase steps per target:
- **The same target twice** (633 nm, y > y): along the diagonal ψ₁ = ψ₂, the choice is the
  one-target choice, atom for atom.
- **532 and 633 nm:** in all 14,400 pairs, the chosen atom costs no more than the one-target
  choice for either phase.
- **The design orders** at normal incidence are 0.407 at 532 nm and 0.706 at 633 nm. These match
  the coverage study's prototype exactly.

**The port** (`check_port.py`) now also compares the choice for two targets (the library's first
wavelength and 633 nm) and both design orders against `msquery`. The posts, fins, 1400 nm-tall
rings and 700 nm-tall crosses give identical choices in all 14,400 pairs, and design orders that
agree to 6 × 10⁻¹⁶. Libraries with θ = 0 only are now looked up at θ = 0 rather than missed.
(2026-11-10.)

**Stacked posts** (`atoms`, parts 1–3 and 9; [METASURFACE.md](METASURFACE.md#stacked-layers-for-three-wavelengths)).
`atom=stack` is two layers of round posts (500 and 300 nm tall here, 400 nm spacer) in the top
medium. It folds by C4v like round posts: azimuths 105°, 60° and 330° against direct solves, at
θ = 20° and 0°, to 6.4 × 10⁻¹¹ (the 10 decimals written), and θ = 0 against θ = 0.01° to 1 × 10⁻⁶. A stack
whose second layer is empty must be its first layer followed by the top medium, as thick as the
spacer and the second layer: the single post's Jones matrix times e^{i kz d}. It is, to 1.2 × 10⁻¹⁵,
light from the substrate and from the top, at θ = 0 and 20°; this checks the order of the layers
both ways.

**The choice for any number of targets** (`atoms`, part 10). With the example posts, 12 steps per
target: one target gives `choose()` atom for atom; 633 nm three times gives the one-target choice
along the diagonal; for 532, 633 and 700 nm no cell's atom costs more than any of the three
one-target choices; and two targets give `choose_pair`'s atoms and design orders exactly
(`choose_pair` is now the case K = 2). The port (`check_port.py`) compares the three-target choice
and each target's design order against `msquery` for every library of three wavelengths: posts and
fins (532, 633, 700 nm) and the stack (750, 850, 960 nm) give identical choices in every cell and
design orders within 3.3 × 10⁻¹⁶. (2026-11-10.)

**Two layers modeled against solved whole** (`engine/tools/stacked`). a-Si posts (3.63) 1000 nm
tall in oxide (1.4525), 400 nm lattice, 850 nm, radii 40–160 nm every 10 (169 pairs), orders −6..6:

| Spacer | t₁ t₂ e^{iks} against the whole: worst / rms | with the bounces: worst / rms |
|---|---|---|
| 300 nm | 0.23 / 0.069 | 5.4 × 10⁻² / 6.3 × 10⁻³ |
| 600 nm | 0.25 / 0.068 | 1.6 × 10⁻³ / 1.9 × 10⁻⁴ |
| 1000 nm | 0.23 / 0.061 | 7.8 × 10⁻⁶ / 1.7 × 10⁻⁶ |
| 2000 nm | 0.72 / 0.083 | 2.5 × 10⁻¹⁰ / 2.2 × 10⁻¹¹ |

The non-interacting product is not good enough at these spacings; with the bounces between the
layers the model is exact once the evanescent orders have died in the spacer. For the 500 + 1100 nm
design (720 nm spacer, complex indices, three wavelengths) every one of the 1,464 pairs its
three-target choice used, from radii on a 2.5 nm grid, was solved whole: the model agrees to
1.4 × 10⁻³ and the design orders to three decimals (0.550 / 0.682 / 0.780).

**The example stack library between its radii.** The three-target choice from
`examples/libraries/asi_stack_nir.csv` (36 steps per target, interpolated candidates) uses 21,723
pairs. Solved directly, they differ from the interpolated lookup by 0.069 / 0.11 / 0.048 rms (worst
0.40 / 0.65 / 0.74) at 750 / 850 / 960 nm: the stack's resonances are sharp on a 2.5 nm grid. The
design orders barely move: 0.571 / 0.684 / 0.789 from the direct solves, against 0.551 / 0.683 /
0.790 from the library. (2026-11-10.)

**The smallest feature** (`atoms`, part 11; [METASURFACE.md](METASURFACE.md#the-smallest-feature)).
`smallest_feature` gives the narrowest solid part, opening or gap to a neighboring atom, exactly,
for every atom. Against a brute force (the least distance between outlines sampled at 1,500 points
and their copies at every lattice site within two periods, the widths and openings by hand), 16
atoms of all eight kinds in square and hexagonal lattices, fins and ellipses at 0°, 20°, 30°, 33°,
57° and 75°, agree to 1.3 × 10⁻⁴ nm, always on the side the sampling allows (sampled outlines can
only be farther apart). By hand: posts of radius 100 nm in a 300 nm hexagonal lattice, 100 nm; of
130 nm in a square one, the 40 nm gap; a 230 × 100 nm fin, 70 nm from its neighbor; no atom, none;
a stack, its tighter layer. The choice under a limit: a limit of 0 is the choice without one; the
example posts chosen at 633 nm with an 80 nm limit, and for 532, 633 and 700 nm together, use only
atoms of at least 80 nm, where without the limit some are under it; a limit no atom meets (200 nm)
gives no choice. The port (`check_port.py`) computes the same feature for 40 random atoms of every
kind in both lattices, identically (`msquery`'s `feature` query), and makes the same choices under a
limit (`msquery feature=80`): posts at 633 nm and for three targets, the stack at 100 nm for three
targets, identical in every bin and cell, the zone average within 4.7 × 10⁻¹⁶. In Optiland
(`check_optiland.py`, part 5) the surface with `min_feature=150` carries the power of the choice
made under that limit to 1.7 × 10⁻¹⁶, 0.12 from the unlimited one's, and mode `"supercell"`
refuses a limit. (2026-11-11.)
