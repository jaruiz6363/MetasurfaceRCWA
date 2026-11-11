"""A metalens corrected at three wavelengths in Optiland: stacked a-Si posts, 500 and 1100 nm tall
with a 720 nm spacer, in oxide, in a 400 nm square lattice (examples/libraries/asi_stack_nir.csv),
on the back of a 0.5 mm fused silica plate, under a 5 um oxide cladding; focal length 2 mm in air,
aperture 1 mm (NA 0.24). The two radii at each site are chosen together for 750, 850 and 960 nm
(ms_library.choose_targets), and each wavelength gets its own phase, the same optical path, so all
three focus at 2 mm. For comparison, the same posts chosen at 850 nm alone: one fixed phase, whose
focus moves as 1 / wavelength. Prints, on axis (the library is at normal incidence only):

  - the share of the light that reaches the focus, the design order's efficiency averaged over
    the pupil, with the sampling loss of the narrow zones;
  - where each wavelength focuses, and its RMS spot radius there and at the 850 nm focus.

    python three_color_metalens.py

The choice for three targets takes a minute or two.
"""

from __future__ import annotations

import os

import numpy as np
from optiland import optic
from optiland.materials import IdealMaterial, Material

from ms_optiland import add_metasurface

HERE = os.path.dirname(os.path.abspath(__file__))
LIBRARY = os.path.normpath(os.path.join(HERE, "..", "libraries", "asi_stack_nir.csv"))
WAVELENGTHS = (0.750, 0.850, 0.960)
DESIGN = 0.850
CLADDING = 0.005   # mm of oxide over the metasurface, the posts within it
FOCUS = 2.0        # mm of air behind the cladding
RADIUS = 0.5       # mm, the aperture's


def oxide():
    return Material("SiO2", reference="Malitson")


def design_phase() -> list:
    """The phase at DESIGN, phi = sum A_i rho^(2i), rho = r / RADIUS, that sends every point of the
    metasurface to one focus through the cladding and the air: minus the optical path to the focus,
    past its value on the axis, found by Fermat's principle and fitted with eight terms."""
    n = float(np.ravel(oxide().n(DESIGN))[0])
    r = np.linspace(0, RADIUS, 2001)
    lo, hi = np.zeros_like(r), r.copy()
    for _ in range(80):   # where the path to the focus crosses into the air
        a = (lo + hi) / 2
        slope = -n * (r - a) / np.hypot(CLADDING, r - a) + a / np.hypot(FOCUS, a)
        lo, hi = np.where(slope < 0, a, lo), np.where(slope < 0, hi, a)
    a = (lo + hi) / 2
    path = n * np.hypot(CLADDING, r - a) + np.hypot(FOCUS, a)
    phi = -2 * np.pi / (DESIGN * 1e-3) * (path - path[0])
    rho2 = (r / RADIUS) ** 2
    terms = np.stack([rho2 ** (i + 1) for i in range(8)], axis=1)
    A, *_ = np.linalg.lstsq(terms, phi, rcond=None)
    worst = np.max(np.abs(terms @ A - phi)) / (2 * np.pi)
    assert worst < 1e-3, f"the fit is off by {worst:.1e} waves"
    return list(A)


def metalens(corrected: bool) -> optic.Optic:
    lens = optic.Optic()
    lens.surfaces.add(index=0, thickness=np.inf)
    lens.surfaces.add(index=1, thickness=0.5, material=oxide(), is_stop=True)
    add_metasurface(lens, LIBRARY, DESIGN, design_phase(), RADIUS, mode="sampled", index=2,
                    thickness=CLADDING, material=oxide(), targets=WAVELENGTHS if corrected else None)
    lens.surfaces.add(index=3, thickness=FOCUS, material=IdealMaterial(n=1.0))
    lens.surfaces.add(index=4)
    lens.set_aperture("EPD", 2 * RADIUS)
    lens.fields.set_type("angle")
    lens.fields.add(y=0.0)
    for w in WAVELENGTHS:
        lens.wavelengths.add(w, is_primary=w == DESIGN)
    return lens


def main() -> None:
    lenses = {"three": metalens(True), "850 only": metalens(False)}
    print("On axis, unpolarized. Efficiency: the share of the light reaching the focus.")
    print("Focus: from the cladding's top (mm). Spot: RMS radius (um) at that focus, and at 2 mm.")
    print(f"{'chosen for':10s} {'nm':>4s} {'efficiency':>11s} {'focus':>7s} {'spot':>6s} {'at 2 mm':>8s}")
    for name, lens in lenses.items():
        for w in WAVELENGTHS:
            rays = lens.trace(0, 0, w, 64, "uniform")
            i, x, y = np.asarray(rays.i), np.asarray(rays.x), np.asarray(rays.y)
            u, v = np.asarray(rays.L) / np.asarray(rays.N), np.asarray(rays.M) / np.asarray(rays.N)
            dz = -np.sum(i * (x * u + y * v)) / np.sum(i * (u * u + v * v))   # least squares
            best = np.sqrt(np.average((x + dz * u) ** 2 + (y + dz * v) ** 2, weights=i))
            at = np.sqrt(np.average(x ** 2 + y ** 2, weights=i))
            # Every ray of the pupil is traced; the vignetted carry none of the light.
            print(f"{name:10s} {w * 1000:4.0f} {np.mean(i):11.3f} {FOCUS + dz:7.3f} "
                  f"{1000 * best:6.2f} {1000 * at:8.2f}")


if __name__ == "__main__":
    main()
