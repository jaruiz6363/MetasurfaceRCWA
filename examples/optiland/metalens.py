"""A metalens in Optiland: TiO2 posts, 700 nm tall in a 300 nm square lattice, on the back of a
0.5 mm fused silica plate; focal length 2 mm, aperture 1 mm (NA 0.24), designed at 633 nm, with
the example libraries (examples/libraries). Prints, for fields of 0, 3 and 6 degrees:

  - the share of the light that reaches the focus, the design order's efficiency averaged over
    the pupil, at 532, 633 and 700 nm: the zone average sampled by the posts, and the zones solved
    whole (supercells);
  - the RMS spot radius at 633 nm;
  - in a polarized trace at 633 nm, x polarization in, the share of the field's power at the focus
    along y: what the posts turn, with the field's own turn as the rays bend towards the focus.

    python metalens.py
"""

from __future__ import annotations

import os

import numpy as np
from optiland import optic
from optiland.materials import IdealMaterial, Material
from optiland.rays.polarization_state import create_polarization

from ms_optiland import add_metasurface

HERE = os.path.dirname(os.path.abspath(__file__))
LIBRARY = os.path.normpath(os.path.join(HERE, "..", "libraries", "tio2_300.csv"))
# The design phase, phi = sum A_i rho^(2i) radians, rho = r / 0.5 mm: a perfect focus at 2 mm.
PHASE = [-620.377696206515, 9.6934015032268, -0.302918796975838, 0.0118327655068687,
         -0.000517683490925504, 2.4266413637133e-05, -1.19165424110921e-06, 6.0513691931327e-08]
FIELDS = (0.0, 3.0, 6.0)
WAVELENGTHS = (0.532, 0.633, 0.700)


def metalens(mode: str) -> optic.Optic:
    lens = optic.Optic()
    lens.surfaces.add(index=0, thickness=np.inf)
    lens.surfaces.add(index=1, thickness=0.5, material=Material("SiO2", reference="Malitson"), is_stop=True)
    add_metasurface(lens, LIBRARY, 0.633, PHASE, 0.5, mode=mode, index=2, thickness=2.0,
                    material=IdealMaterial(n=1.0))
    lens.surfaces.add(index=3)
    lens.set_aperture("EPD", 1.0)
    lens.fields.set_type("angle")
    for f in FIELDS:
        lens.fields.add(y=f)
    for w in WAVELENGTHS:
        lens.wavelengths.add(w, is_primary=w == 0.633)
    return lens


def main() -> None:
    print("Design-order efficiency, unpolarized, averaged over the pupil")
    print(f"{'':12s}" + "".join(f"{f:>7.0f} deg" for f in FIELDS))
    lenses = {}
    for mode in ("sampled", "supercell"):
        lenses[mode] = lens = metalens(mode)
        for w in WAVELENGTHS:
            row = []
            for f in FIELDS:
                rays = lens.trace(0, f / FIELDS[-1], w, 64, "uniform")
                row.append(float(np.mean(np.asarray(rays.i))))
            print(f"{mode:9s} {w * 1000:3.0f}" + "".join(f"{e:11.3f}" for e in row))

    print("\nRMS spot radius at 633 nm (um), supercells")
    lens = lenses["supercell"]
    for f in FIELDS:
        rays = lens.trace(0, f / FIELDS[-1], 0.633, 64, "uniform")
        i, x, y = np.asarray(rays.i), np.asarray(rays.x), np.asarray(rays.y)
        cx, cy = np.average(x, weights=i), np.average(y, weights=i)
        print(f"{f:5.0f} deg  {1000 * np.sqrt(np.average((x - cx) ** 2 + (y - cy) ** 2, weights=i)):6.2f}")

    print("\nPolarized, x in, 633 nm: the share of |E|^2 at the focus along y")
    lens.updater.set_polarization(create_polarization("H"))
    for f in FIELDS:
        rays = lens.trace(0, f / FIELDS[-1], 0.633, 64, "uniform")
        E = np.asarray(rays.p) @ np.array([1.0, 0.0, 0.0])
        print(f"{f:5.0f} deg  {np.sum(np.abs(E[:, 1]) ** 2) / np.sum(np.abs(E) ** 2):.2e}")


if __name__ == "__main__":
    main()
