# The RCWA library

A C++ solver for light scattered by periodic structures: rigorous coupled-wave analysis (RCWA),
also called the Fourier modal method. Give it a stack of layers that repeats in x, or in x and y,
between two half-spaces, and a plane wave falling on it. It returns every diffraction order,
reflected and transmitted: the share of the power it carries and its complex field amplitudes.
It can also return the power absorbed in each layer.

Metasurface posts are one use of it, the one the rest of this repository builds on. The solver
itself knows nothing about posts: thin films, gratings, hole arrays, multilayer devices and
stacked metasurfaces are all the same kind of problem to it.

The solver is `engine/include/rcwa/rcwa.hpp` (C++), and `engine/include/rcwa/rcwa_c.h` exposes it
to C and other languages through a shared library. [BUILDING.md](BUILDING.md) explains how to build
both.

## What it can model

**A stack.** An incident half-space (lossless), any number of layers, and an exit half-space
(lossy or not). The stack repeats with period `period` in x, and also with `period_y` in y when
that is set (2D); otherwise it is 1D, uniform in y.

**Each layer** is one of these:

| Layer | Described by | Examples |
|---|---|---|
| Uniform | a thickness and a permittivity | thin films, spacers, substrates of finite thickness |
| 1D pattern | segments of the period, each in its own material | binary and lamellar gratings, wire grids; several segments per period for multilevel or blazed profiles |
| 2D pattern | shapes in the unit cell, each in its own material, on a background | posts, holes, fins, blocks, crosses, dimers and supercells (several shapes per cell), rings and core–shell posts (nested shapes) |

The 2D shapes:

| Shape | `rcwa::Shape::` | Described by |
|---|---|---|
| Rectangle | `rectangle(cx, cy, wx, wy, eps, angle)` | center, full widths, and the turn of its `wx` side from x in degrees (default 0) |
| Circle | `circle(cx, cy, r, eps)` | center and radius |
| Ellipse | `ellipse(cx, cy, rx, ry, eps, angle)` | center, semi-axes, and the turn of its `rx` axis from x |
| Polygon | `polygon({{x0, y0}, {x1, y1}, ...}, eps)` | its corners in order around it, either way; edges must not cross |

A hole is a shape whose material is the hole's filling, cut through a layer made of the solid. A
shape may cross the edge of the cell, and the cell is periodic, so it continues in the
neighboring cell; but it must fit in one cell.

**Nesting.** Shapes in one layer must not overlap, except that a shape may lie wholly inside an
earlier shape, and then replaces that shape's material within it. A ring is a circle with a
smaller circle of the layer's material inside it. A hollow post, a core–shell post, a square
ring, or a block inside a ring's hole are made the same way, to any depth. List the outer shape
first. `solve` refuses shapes that overlap partly, or a later shape that covers an earlier one.

**Materials** are isotropic, given per layer and per shape as a complex permittivity
ε = (n + ik)²: dielectrics, absorbers and metals. For dispersion, solve each wavelength with that
wavelength's permittivities.

**Incidence** is a plane wave at any angle θ from the normal and any azimuth φ of the plane of
incidence (conical incidence included), with any polarization (complex s and p amplitudes).

Stacks the checks have used, all through the same interface:

- thin films and coatings, including absorbing and metal films and total internal reflection;
- binary and metallic gratings, several gratings stacked with films between them;
- dielectric posts in square and hexagonal lattices, and TiO₂ fins turned at an angle (a
  geometric-phase metasurface cell) (a hexagonal lattice is solved as its
  rectangular cell, with a post at the center and one at each corner);
- an aluminum nanohole array on a multilayer germanium photodiode;
- two layers of posts stacked with a spacer;
- ellipses, rings, triangles, and a turned square inside a circle with a hole in it.

### What it cannot model yet

- **Curved outlines other than circles and ellipses**, except as polygons of many corners.
- **Anisotropic materials** such as liquid crystals and birefringent crystals.
- **Sloped or curved walls** directly. A tapered post or a sinusoidal grating can be approximated
  as a staircase of thin layers.
- **Oblique lattices** other than those that have a rectangular supercell, as the hexagonal one
  does.
- Single, non-periodic objects. RCWA treats every structure as repeating.

## The method

- **Scattering matrices** for the stack (Rumpf's formulation), so any number of layers and any
  thickness stay stable, including layers in which orders are evanescent.
- **Fourier factorization.** In 1D, Li's inverse rule for the field normal to the walls. In 2D,
  the normal-vector method (Schuster et al., JOSA A 24, 2880 (2007)): the same rule applied to the
  field normal to each boundary, with a smooth field of normals built from the shapes. Both converge
  much faster than Laurent's rule, which S4 uses by default; `laurent_only` switches to Laurent's
  rule for comparisons.
- **Exact Fourier coefficients** of the shapes: products of sincs for rectangles, Bessel functions
  for circles and ellipses, and a sum over the edges for polygons (by the divergence theorem). A
  nested shape contributes the difference between its material and the one around it.
- **The normal field** for the normal-vector method comes from the nearest boundary of any shape:
  radial and tapered around circles, from the nearest point of the outline for the other shapes.
- **Mirror symmetry.** When every layer is mirror symmetric and the light arrives in a mirror
  plane, the field splits into even and odd parts, each solved in a smaller basis. This is
  automatic and gives the same result 6 to 35 times faster.
- **Degenerate modes.** Symmetric cells have modes with equal eigenvalues. The solver gives each
  cluster an orthonormal basis, so that rounding cannot lose a direction of it.
- **Batches.** `solve_all` solves independent problems on several threads, with results identical
  to solving them one at a time.

## Conventions

- **Lengths** in any one unit: the wavelength, periods, thicknesses and shapes share it.
- **Time dependence** exp(−iωt), losses positive: ε = (n + ik)².
- **Diffraction orders** (m, n): kx = kx,incident + 2πm/period, ky = ky,incident + 2πn/period_y.
  In 1D every n is 0.
- **Polarization.** Each wave has its own s = ẑ × k̂ (along y for a wave along z), and
  p = k̂ × s / n. At normal incidence the incident and transmitted p point along −x and the
  reflected p along +x. A bare interface then gives the textbook Fresnel coefficients:
  t_p = 2 n₁ cos θ₁ / (n₂ cos θ₁ + n₁ cos θ₂), r_p = (n₂ cos θ₁ − n₁ cos θ₂) / (n₂ cos θ₁ + n₁ cos θ₂).
- **Phase reference.** The point x = y = 0, at the top of the stack for reflected waves and at its
  bottom for transmitted waves.
- **Power and amplitude.** `R` and `T` are shares of the incident power. The amplitudes `rs`, `rp`,
  `ts`, `tp` are ratios of electric fields, not of powers. Between lossless media a transmitted
  order carries T = |t|² n_out cos θ_out / (n_in cos θ_in), so |t|² can exceed 1 when light leaves
  a denser medium. For an evanescent order the amplitudes are only a formal decomposition.

## Using it from C++

Link the static library `rcwa` (CMake target) and include `rcwa/rcwa.hpp`:

```cpp
#include "rcwa/rcwa.hpp"
#include <cstdio>

int main() {
    using rcwa::eps_from_nk;

    // TiO2 posts (n 2.4), radius 90 nm and 700 nm tall, in a 300 nm square lattice, standing on
    // fused silica (n 1.46) in air; light from the glass.
    rcwa::Stack posts;
    posts.period = 300;
    posts.period_y = 300;
    posts.eps_incident = eps_from_nk(1.46);
    posts.eps_exit = 1.0;
    posts.layers.push_back({700, 1.0, {}, {rcwa::Shape::circle(150, 150, 90, eps_from_nk(2.4))}});

    rcwa::Options opt;
    opt.max_order = 5;  // orders -5..5 in x and in y
    const rcwa::Result r = rcwa::solve(posts, {633, 0, 0, 1.0, 0.0}, opt);
    for (const rcwa::Order& o : r.orders)
        if (o.m == 0 && o.n == 0) std::printf("posts: T00 %.4f, t_s %.4f%+.4fi\n", o.T, o.ts.real(), o.ts.imag());

    // The complement: holes of radius 90 nm through a 100 nm aluminum film (n 1.2 + 7.26i at
    // 633 nm) on glass, light from the air, with the power absorbed in the film.
    rcwa::Stack holes;
    holes.period = 300;
    holes.period_y = 300;
    holes.eps_incident = 1.0;
    holes.eps_exit = eps_from_nk(1.46);
    holes.layers.push_back({100, eps_from_nk(1.2, 7.26), {}, {rcwa::Shape::circle(150, 150, 90, 1.0)}});
    opt.absorption = true;
    const rcwa::Result h = rcwa::solve(holes, {633, 0, 0, 1.0, 0.0}, opt);
    std::printf("holes: R %.4f, T %.4f, absorbed %.4f\n", h.R, h.T, h.absorbed[0]);
}
```

It prints `posts: T00 0.9555, t_s -1.0328-0.5731i` and `holes: R 0.8450, T 0.0280, absorbed 0.1270`.

A `Layer` is `{thickness, background permittivity, segments, shapes}`. An `Incidence` is
`{wavelength, θ, φ, s amplitude, p amplitude}`. In `Options`:

| Option | Default | Meaning |
|---|---|---|
| `max_order` | 0 | Orders −M..M in x |
| `max_order_y` | −1 (as x) | Orders in y, for 2D |
| `orders` | empty | An explicit list of orders (m, n) to keep instead, which must include (0, 0) |
| `symmetry` | true | Use mirror symmetry when the cell and the incidence allow it |
| `absorption` | false | Also the power absorbed in each layer (`Result::absorbed`) |
| `laurent_only` | false | Laurent's rule throughout, as S4 does by default |
| `force_eigen` | false | Solve uniform layers by eigenvectors too (a check of that path) |

`solve` throws `std::invalid_argument` for a stack it cannot solve, such as a lossy incident
medium, shapes in a 1D stack, or a segment outside the period.

## Using it from C and other languages

The shared library (`rcwa_c.dll`, `librcwa_c.dylib`, `librcwa_c.so`) exports a C interface,
`rcwa/rcwa_c.h`, with the same stacks, options and results. Any language that can call C can use
it. A stack and a result are handles that the library creates and frees. A failed call returns
NULL or −1, and `rcwa_last_error()` says why.

```c
#include "rcwa/rcwa_c.h"

rcwa_stack* s = rcwa_stack_new(300, 300, 1.46 * 1.46, 0, 1, 0);   /* periods, eps in, eps out */
int layer = rcwa_stack_add_layer(s, 700, 1, 0);                   /* 700 thick, air */
rcwa_layer_add_circle(s, layer, 150, 150, 90, 2.4 * 2.4, 0);      /* a TiO2 post */

rcwa_options opt;
rcwa_options_default(&opt);
opt.max_order = 5;
rcwa_incidence in = {633, 0, 0, 1, 0, 0, 0};                      /* lambda, theta, phi, s, p */
rcwa_result* r = rcwa_solve(s, &in, &opt);

rcwa_order o;
rcwa_result_find_order(r, 0, 0, &o);                              /* o.T, o.ts_re, o.ts_im, ... */
rcwa_result_free(r);
rcwa_stack_free(s);
```

The other shapes have their own functions: `rcwa_layer_add_rotated_rectangle`,
`rcwa_layer_add_ellipse` (both with an angle in degrees) and `rcwa_layer_add_polygon` (the corners
as x0, y0, x1, y1, ...). `rcwa_solve_batch` solves many problems on several threads.

From Python, `ctypes` loads the library with no compiler and no extra packages:
[examples/python/rcwa_ctypes.py](../examples/python/rcwa_ctypes.py) wraps the interface and solves
a coating, a grating, a post library, and fins turned by an angle α, whose cross-circular light
picks up the geometric phase 2α (to within 1° on a square lattice, and exactly at 90° and 180°,
which turn the lattice into itself).

## Accuracy and cost

**Orders.** The answer converges as the number of orders kept grows. Check by raising
`max_order` until the numbers you need stop moving. As a guide:

- uniform layers are exact with order 0;
- dielectric gratings in 1D settle at a few tens of orders;
- dielectric posts give the zero order's phase to about 0.5° at ±8 orders, and a few tenths of a
  percent in power at ±5;
- metals in TM converge slowly, about as 1/M, so they need ±50 orders or more in 1D.

**Time and memory in 2D** grow steeply with the orders: the matrices have (2M + 1)² rows for
±M orders. For silicon posts, one solve at normal incidence takes 0.5 s at ±8 and 4.4 s at ±12
with symmetry (8.6 s and about 90 s without). Each thread of a batch holds one problem's matrices:
about 0.12 GB at ±8 and 0.7 GB at ±12.

## How it is checked

Every claim above is tested, against closed forms, other codes and published results.
[CHECKS.md](CHECKS.md) gives each check and its numbers. In short:

| Against | Agreement |
|---|---|
| A 4 × 4 thin-film code (BerremanCalculator), six stacks, 0–85° | 5 × 10⁻¹¹, the reference's printed precision |
| Airy formulas for the complex amplitudes of a film | 3 × 10⁻¹⁵ |
| S4 (open-source RCWA), same rule and same orders: gratings, posts, turned fins, ellipses, rings, polygons and nested shapes | 3 × 10⁻¹³ |
| The same shape described two ways (a turned rectangle, a polygon, an ellipse of equal axes), and the whole problem turned by 90° | 6 × 10⁻¹³ |
| S4 extrapolated to infinitely many orders: gratings | 1.4 × 10⁻⁴ |
| MEEP (open-source FDTD): a metal grating | 2 × 10⁻⁴ (TE), 2 × 10⁻³ (TM) |
| MEEP: a post's transmission phase against its radius | 0.4° |
| Moharam et al. 1995, binary gratings | the published curves |
| Schlipf and Fischer 2021's own code, a multilayer nanohole device | to rounding, with the same rule |
| Two stacked post layers against the single layers with multiple reflections | 2 × 10⁻¹⁵ |
| Energy conservation in lossless gratings and posts | 10⁻¹³ |
| The C interface from C: Fresnel coefficients, energy, batches and errors | 10⁻¹⁶ to 10⁻¹³ |

## Built on it

- `engine/tools/library`: a metasurface post library, the Jones matrix of one post in a lattice
  over radius, wavelength, angle and azimuth.
- `engine/tools/supercell`: whole metasurface zones solved as gratings.
- `engine/tools/stacked`: two post layers with a spacer, against the single layers.

These tools are for round posts. [METASURFACE.md](METASURFACE.md) describes the metasurface model
they feed.
