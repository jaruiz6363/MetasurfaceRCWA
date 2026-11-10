"""A geometric-phase metalens in Optiland: the lens of metalens.py, with TiO2 fins 230 x 100 nm and
700 nm tall in a 300 nm square lattice (examples/libraries/tio2_300_fins.csv) in place of the
posts. A fin turned by alpha gives circularly polarized light of the opposite hand a phase of
2 alpha, at every wavelength; the fins are chosen at 633 nm for x+iy in, x-iy out. Prints, for
fields of 0, 3 and 6 degrees:

  - the share of the light that reaches the focus, the design order's efficiency averaged over
    the pupil, at 532, 633 and 700 nm, for x+iy in (the design's hand), x-iy in (the other hand,
    which the fins send to the opposite order, away from the focus) and unpolarized (half of each);
  - in a polarized trace at 633 nm, x+iy in, the share of the field's power at the focus in x-iy;
  - the RMS spot radius at 633 nm, and on axis, where each wavelength focuses: the phase is the
    same at every wavelength, so the focal length goes as 1 / wavelength.

    python fin_metalens.py
"""

from __future__ import annotations

import os

import numpy as np
from optiland import optic
from optiland.materials import IdealMaterial, Material
from optiland.rays.polarization_state import PolarizationState

from metalens import FIELDS, PHASE, WAVELENGTHS
from ms_optiland import add_metasurface

HERE = os.path.dirname(os.path.abspath(__file__))
LIBRARY = os.path.normpath(os.path.join(HERE, "..", "libraries", "tio2_300_fins.csv"))
CHANNEL = "x+iy>x-iy"
# Optiland's polarization (Ex, Ey e^(i phase_y)) along x and y at normal incidence.
HANDS = {"x+iy": PolarizationState(True, 1.0, 1.0, 0.0, np.pi / 2),
         "x-iy": PolarizationState(True, 1.0, 1.0, 0.0, -np.pi / 2)}


def fin_metalens() -> optic.Optic:
    lens = optic.Optic()
    lens.surfaces.add(index=0, thickness=np.inf)
    lens.surfaces.add(index=1, thickness=0.5, material=Material("SiO2", reference="Malitson"), is_stop=True)
    add_metasurface(lens, LIBRARY, 0.633, PHASE, 0.5, mode="sampled", channel=CHANNEL, index=2,
                    thickness=2.0, material=IdealMaterial(n=1.0))
    lens.surfaces.add(index=3)
    lens.set_aperture("EPD", 1.0)
    lens.fields.set_type("angle")
    for f in FIELDS:
        lens.fields.add(y=f)
    for w in WAVELENGTHS:
        lens.wavelengths.add(w, is_primary=w == 0.633)
    return lens


def trace(lens, f, w):
    return lens.trace(0, f / FIELDS[-1], w, 64, "uniform")


def main() -> None:
    lens = fin_metalens()
    print("Design-order efficiency, averaged over the pupil")
    print(f"{'':16s}" + "".join(f"{f:>7.0f} deg" for f in FIELDS))
    for hand in ("x+iy", "x-iy", "unpolarized"):
        lens.updater.set_polarization(HANDS.get(hand, PolarizationState(False)))
        for w in WAVELENGTHS:
            row = [float(np.mean(np.asarray(trace(lens, f, w).i))) for f in FIELDS]
            print(f"{hand:11s} {w * 1000:3.0f}" + "".join(f"{e:11.3f}" for e in row))

    print("\nPolarized, x+iy in, 633 nm: the share of |E|^2 at the focus in x-iy")
    lens.updater.set_polarization(HANDS["x+iy"])
    for f in FIELDS:
        rays = trace(lens, f, 0.633)
        # The incident field as Optiland builds it: x+iy in the plane across the incident direction.
        k = np.array([0.0, np.sin(np.radians(f)), np.cos(np.radians(f))])
        p = np.cross(k, [1.0, 0.0, 0.0])
        p /= np.linalg.norm(p)
        E = np.asarray(rays.p) @ ((np.cross(p, k) + 1j * p) / np.sqrt(2))
        out = np.array([1.0, -1j, 0.0]) / np.sqrt(2)
        print(f"{f:5.0f} deg  {np.sum(np.abs(E @ out.conj()) ** 2) / np.sum(np.abs(E) ** 2):.4f}")

    lens.updater.set_polarization(PolarizationState(False))
    print("\nRMS spot radius at 633 nm (um)")
    for f in FIELDS:
        rays = trace(lens, f, 0.633)
        i, x, y = np.asarray(rays.i), np.asarray(rays.x), np.asarray(rays.y)
        cx, cy = np.average(x, weights=i), np.average(y, weights=i)
        print(f"{f:5.0f} deg  {1000 * np.sqrt(np.average((x - cx) ** 2 + (y - cy) ** 2, weights=i)):6.2f}")

    print("\nOn axis: best focus from the metasurface (mm), and its RMS spot radius there (um)")
    for w in WAVELENGTHS:
        rays = trace(lens, 0.0, w)
        i, x, y = np.asarray(rays.i), np.asarray(rays.x), np.asarray(rays.y)
        u, v = np.asarray(rays.L) / np.asarray(rays.N), np.asarray(rays.M) / np.asarray(rays.N)
        dz = -np.sum(i * (x * u + y * v)) / np.sum(i * (u * u + v * v))   # least squares
        r2 = (x + dz * u) ** 2 + (y + dz * v) ** 2
        print(f"{w * 1000:5.0f} nm  {2.0 + dz:6.3f}  {1000 * np.sqrt(np.average(r2, weights=i)):6.2f}")


if __name__ == "__main__":
    main()
