"""A fast metalens in Optiland, traced three ways: the same TiO2 posts as metalens.py (700 nm tall,
300 nm square lattice, on the back of a 0.5 mm fused silica plate, designed at 633 nm), with a 1 mm
aperture focused at 0.6 mm, NA 0.64. At the pupil's edge a zone is 3.3 posts wide, near the
narrowest zone the supercell library holds (3 posts, local NA 0.70), so the effects the slow lens
of metalens.py hides show here. Every ray is traced through

  - phase only:  Optiland's own phase surface, which bends each ray but passes all of its power;
  - sampled:     the zone average of the posts times sinc(pi/N), N the posts in the ray's zone: the
                 usual shortcut;
  - supercell:   the zone solved whole, with the coupling of the posts inside it.

It prints, at 633 nm, unpolarized:

  - on axis, the share of the light reaching the focus at a few pupil radii, by zone width;
  - for fields of 0, 10, 20 and 30 degrees in air, the share averaged over the pupil and over each
    half of it, at the two ends of its y diameter, and the share of the pupil from which no light
    reaches the focus (where the design order would leave beyond grazing; Optiland's phase surface
    drops those rays too).

The stop is the metasurface, and rays are aimed iteratively, so the pupil is the lens at every
field. A single metalens this fast has coma of hundreds of micrometers at these fields, so spots
are not printed; the point here is how much of the pupil sends light, and from which side.

With an output folder it also saves high_na_pupil.png: the share along the pupil's y diameter for
each field.

    python high_na_metalens.py [output folder]
"""

from __future__ import annotations

import os
import sys

import numpy as np
from optiland import optic
from optiland.materials import IdealMaterial, Material
from optiland.phase import RadialPhaseProfile

from ms_optiland import add_metasurface

HERE = os.path.dirname(os.path.abspath(__file__))
LIBRARY = os.path.normpath(os.path.join(HERE, "..", "libraries", "tio2_300.csv"))
DESIGN = 0.633      # um
FOCUS = 0.6         # mm, in air from the posts
RADIUS = 0.5        # mm, the aperture's radius
PERIOD = 0.3        # um
FIELDS = (0.0, 10.0, 20.0, 30.0)
MODELS = ("phase only", "sampled", "supercell")


def design_phase() -> list:
    """phi = sum A_i rho^(2i), rho = r / RADIUS: minus the path from each point of the metasurface to
    the focus in air, past its value on the axis; a perfect focus on axis, fitted with eight terms."""
    r = np.linspace(0, RADIUS, 4001)
    phi = -2 * np.pi / (DESIGN * 1e-3) * (np.hypot(r, FOCUS) - FOCUS)
    rho2 = (r / RADIUS) ** 2
    terms = np.stack([rho2 ** (i + 1) for i in range(8)], axis=1)
    A, *_ = np.linalg.lstsq(terms, phi, rcond=None)
    worst = np.max(np.abs(terms @ A - phi)) / (2 * np.pi)
    assert worst < 1e-3, f"the fit is off by {worst:.1e} waves"
    return list(A)


PHASE = design_phase()


def metalens(model: str) -> optic.Optic:
    lens = optic.Optic()
    lens.surfaces.add(index=0, thickness=np.inf)
    lens.surfaces.add(index=1, thickness=0.5, material=Material("SiO2", reference="Malitson"))
    if model == "phase only":
        radial = [a / RADIUS ** (2 * (i + 1)) for i, a in enumerate(PHASE)]
        lens.surfaces.add(index=2, thickness=FOCUS, material=IdealMaterial(n=1.0), is_stop=True,
                          phase_profile=RadialPhaseProfile(coefficients=radial))
    else:
        add_metasurface(lens, LIBRARY, DESIGN, PHASE, RADIUS, mode=model, index=2, thickness=FOCUS, is_stop=True,
                        material=IdealMaterial(n=1.0))
    lens.surfaces.add(index=3)
    lens.set_aperture("EPD", 2 * RADIUS)
    lens.fields.set_type("angle")
    for f in FIELDS:
        lens.fields.add(y=f)
    lens.wavelengths.add(DESIGN, is_primary=True)
    lens.ray_tracer.set_aiming("iterative")   # the pupil on the lens at every field, through the plate
    return lens


def trace(lens: optic.Optic, field: float, px, py):
    """Real rays from normalized pupil points: the power each brings to the focus (0 where the
    surface vignettes it), and where it lands."""
    px, py = np.atleast_1d(np.asarray(px, float)), np.atleast_1d(np.asarray(py, float))
    rays = lens.trace_generic(0.0, field / FIELDS[-1], px, py, DESIGN)
    i, x, y = (np.nan_to_num(np.asarray(v, float)) for v in (rays.i, rays.x, rays.y))
    return np.where(np.isfinite(np.asarray(rays.i, float)), i, 0.0), x, y


def pupil_grid(n: int = 121):
    g = np.linspace(-1, 1, n)
    px, py = np.meshgrid(g, g)
    inside = px ** 2 + py ** 2 <= 1
    return px[inside], py[inside]


def zone_posts(rho: float) -> float:
    """Posts in the zone at rho on axis: the zone is lambda / sin(theta) wide, theta the angle to
    the focus."""
    r = rho * RADIUS
    return DESIGN / (r / np.hypot(r, FOCUS)) / PERIOD


def main() -> None:
    out = sys.argv[1] if len(sys.argv) > 1 else None
    lenses = {m: metalens(m) for m in MODELS}

    rhos = np.array([0.2, 0.4, 0.6, 0.8, 0.9, 1.0])
    print(f"NA {RADIUS / np.hypot(RADIUS, FOCUS):.2f}, f {FOCUS} mm, aperture {2 * RADIUS} mm, "
          f"{-PHASE[0] / (2 * np.pi):.0f} zones (A1); 633 nm, unpolarized")
    print("\nOn axis: the share reaching the focus by pupil radius")
    print(f"{'rho':>5s} {'posts/zone':>11s} {'local NA':>9s}" + "".join(f"{m:>12s}" for m in MODELS))
    shares = {m: trace(lenses[m], 0.0, 0 * rhos, rhos * 0.9999)[0] for m in MODELS}
    for k, rho in enumerate(rhos):
        r = rho * RADIUS
        print(f"{rho:5.1f} {zone_posts(rho):11.1f} {r / np.hypot(r, FOCUS):9.2f}"
              + "".join(f"{shares[m][k]:12.3f}" for m in MODELS))

    px, py = pupil_grid()
    edge = np.array([-0.97, 0.97])
    print("\nBy field (in air): the share reaching the focus over the pupil, from its -y and +y"
          "\nhalves, at the ends of its y diameter, and the share of the pupil that sends none")
    print(f"{'field':>5s} {'model':>11s} {'pupil':>7s} {'-y half':>8s} {'+y half':>8s}"
          f" {'-y edge':>8s} {'+y edge':>8s} {'dark':>6s}")
    for f in FIELDS:
        for m in MODELS:
            i = trace(lenses[m], f, px, py)[0]
            e = trace(lenses[m], f, 0 * edge, edge)[0]
            print(f"{f:5.0f} {m:>11s} {np.mean(i):7.3f} {np.mean(i[py < 0]):8.3f} {np.mean(i[py > 0]):8.3f}"
                  f" {e[0]:8.3f} {e[1]:8.3f} {np.mean(i < 1e-3):6.3f}")

    if out:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        os.makedirs(out, exist_ok=True)
        fan = np.linspace(-0.995, 0.995, 399)
        fig, axes = plt.subplots(1, len(FIELDS), figsize=(13, 3.4), sharey=True)
        for ax, f in zip(axes, FIELDS):
            for m, style in zip(MODELS, (":", "--", "-")):
                ax.plot(fan, trace(lenses[m], f, 0 * fan, fan)[0], style, label=m)
            ax.set_title(f"{f:.0f}° field")
            ax.set_xlabel("pupil y (normalized)")
            ax.set_ylim(0, 1.05)
            ax.grid(alpha=0.3)
        axes[0].set_ylabel("share reaching the focus")
        axes[0].legend(loc="lower left", fontsize=8)
        fig.suptitle("NA 0.64 TiO₂ metalens at 633 nm, unpolarized")
        fig.tight_layout()
        path = os.path.join(out, "high_na_pupil.png")
        fig.savefig(path, dpi=150)
        print(f"\nsaved {path}")


if __name__ == "__main__":
    with np.errstate(invalid="ignore"):   # rays past grazing, which the surface vignettes
        main()
