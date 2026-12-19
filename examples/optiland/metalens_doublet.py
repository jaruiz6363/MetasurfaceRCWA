"""A metalens doublet in Optiland, corrected over a +-20 degree field, after Arbabi et al., "Miniature
optical planar camera based on a wide-angle metasurface doublet corrected for monochromatic
aberrations" (Nat. Commun. 7, 13682, 2016): a corrector at the aperture stop and a focusing
metasurface behind it. Both are TiO2 posts from the example library (700 nm tall, 300 nm square
lattice, 633 nm), each on the back of its own 0.5 mm fused silica plate, as the library has them
(light from the glass into air); Arbabi's two are on the two faces of one substrate. Focal length
1 mm, aperture 0.6 mm (f/1.7, NA 0.29).

The two phases are fitted to the smallest spots at 0 to 20 degrees by Optiland's own phase surface
(phase only), with the focal length held; the stored result is below, and --design fits it again
(about two minutes). Then the doublet is traced with the posts, as the sampled zone average and as
zones solved whole (supercells), beside a single metalens of the same focal length and aperture. It
prints, at 633 nm, unpolarized:

  - the RMS spot radius by field, against the Airy radius: the single lens, and the doublet phase
    only and with each ray weighted by the power the posts bring to the image;
  - the share of the light reaching the image through both metasurfaces, over the pupil and over
    each half of it, and the share of the pupil that sends none;
  - the narrowest zone, in posts, where the beam lands on each metasurface.

With an output folder it also saves doublet_pupil.png: the share along the pupil's y diameter for
each field.

    python metalens_doublet.py [output folder] [--design]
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
DESIGN = 0.633          # um
FOCAL = 1.0             # mm
EPD = 0.6               # mm, the stop on the corrector
PLATE = 0.5             # mm of fused silica under each metasurface
PERIOD = 0.3            # um
FIELDS = (0.0, 5.0, 10.0, 15.0, 20.0)
# phi = sum A_i rho^(2i) radians; rho = r / NORM. Fitted by design() (--design).
NORM = {"corrector": EPD / 2, "focuser": 1.0}
DOUBLET = {
    "corrector": [38.60214385263225, 10.866726685179268, 0.6023981128583354, -0.052577362106830006],
    "focuser": [-4968.718332780152, -60.49189575982687, 281.562397386859, -458.0257354800855,
                305.72761111141733],
    "gap": 0.6342119324494102,     # mm of air between the plates
    "back": 1.0839388829343384,    # mm from the focuser to the image
}
MODELS = ("phase only", "sampled", "supercell")


def glass():
    return Material("SiO2", reference="Malitson")


def phase_surface(lens, model, coefficients, norm, **surface):
    if model == "phase only":
        radial = [a / norm ** (2 * (i + 1)) for i, a in enumerate(coefficients)]
        lens.surfaces.add(phase_profile=RadialPhaseProfile(coefficients=radial), **surface)
    else:
        add_metasurface(lens, LIBRARY, DESIGN, coefficients, norm, mode=model, **surface)


def finish(lens):
    lens.set_aperture("EPD", EPD)
    lens.fields.set_type("angle")
    for f in FIELDS:
        lens.fields.add(y=f)
    lens.wavelengths.add(DESIGN, is_primary=True)
    lens.ray_tracer.set_aiming("iterative")   # the pupil on the stop at every field, through the plate
    return lens


def doublet(model: str, d: dict = DOUBLET) -> optic.Optic:
    lens = optic.Optic()
    lens.surfaces.add(index=0, thickness=np.inf)
    lens.surfaces.add(index=1, thickness=PLATE, material=glass())
    phase_surface(lens, model, d["corrector"], NORM["corrector"], index=2, thickness=d["gap"],
                  material=IdealMaterial(n=1.0), is_stop=True)
    lens.surfaces.add(index=3, thickness=PLATE, material=glass())
    phase_surface(lens, model, d["focuser"], NORM["focuser"], index=4, thickness=d["back"],
                  material=IdealMaterial(n=1.0))
    lens.surfaces.add(index=5)
    return finish(lens)


def singlet_phase() -> list:
    """A perfect focus on axis at FOCAL in air, fitted with eight terms, rho = r / NORM focuser."""
    r = np.linspace(0, EPD / 2, 2001)
    phi = -2 * np.pi / (DESIGN * 1e-3) * (np.hypot(r, FOCAL) - FOCAL)
    rho2 = (r / NORM["focuser"]) ** 2
    terms = np.stack([rho2 ** (i + 1) for i in range(8)], axis=1)
    return list(np.linalg.lstsq(terms, phi, rcond=None)[0])


def singlet(model: str) -> optic.Optic:
    lens = optic.Optic()
    lens.surfaces.add(index=0, thickness=np.inf)
    lens.surfaces.add(index=1, thickness=PLATE, material=glass())
    phase_surface(lens, model, singlet_phase(), NORM["focuser"], index=2, thickness=FOCAL,
                  material=IdealMaterial(n=1.0), is_stop=True)
    lens.surfaces.add(index=3)
    return finish(lens)


def pupil(n: int):
    g = np.linspace(-1, 1, n)
    px, py = np.meshgrid(g, g)
    inside = px ** 2 + py ** 2 <= 1
    return px[inside], py[inside]


def trace(lens, field: float, px, py):
    """The power each ray brings to the image (0 where it is lost) and where it lands."""
    px, py = np.atleast_1d(np.asarray(px, float)), np.atleast_1d(np.asarray(py, float))
    rays = lens.trace_generic(0.0, field / FIELDS[-1], px, py, DESIGN)
    i = np.asarray(rays.i, float)
    x, y = np.asarray(rays.x, float), np.asarray(rays.y, float)
    ok = np.isfinite(i) & np.isfinite(x) & np.isfinite(y)
    return np.where(ok, i, 0.0), np.where(ok, x, 0.0), np.where(ok, y, 0.0)


def rms(i, x, y) -> float:
    """RMS radius about the centroid, each ray weighted by its power, in um."""
    if not np.any(i > 0):
        return np.nan
    cx, cy = np.average(x, weights=i), np.average(y, weights=i)
    return 1000 * np.sqrt(np.average((x - cx) ** 2 + (y - cy) ** 2, weights=i))


def zone_posts(lens, surface: int, field: float, px, py) -> np.ndarray:
    """Posts in the zone where each ray lands on a metasurface: 2 pi / |d phi / dr| over the period."""
    trace(lens, field, px, py)
    sg = lens.surfaces
    r = np.hypot(np.asarray(sg.x)[surface], np.asarray(sg.y)[surface])
    c = sg.surfaces[surface].interaction_model.phase_profile.coefficients
    slope = np.abs(sum(2 * (k + 1) * a * r ** (2 * k + 1) for k, a in enumerate(c)))   # rad / mm
    with np.errstate(divide="ignore"):
        return 2 * np.pi / slope * 1000 / PERIOD


def design() -> dict:
    """Fits both phases and the two spacings, phase only: the transverse ray errors at five fields
    over a half pupil, with the focal length held by a ray at 2 degrees."""
    from scipy.optimize import least_squares

    nc, nf = len(DOUBLET["corrector"]), len(DOUBLET["focuser"])
    lens = doublet("phase only")
    S = lens.surfaces.surfaces
    g = np.linspace(-1, 1, 9)
    px, py = np.meshgrid(g, g)
    keep = (px ** 2 + py ** 2 <= 1) & (px >= 0)
    px, py = px[keep], py[keep]

    def unpack(v):
        return {"corrector": list(v[:nc] * 1000), "focuser": list(v[nc:nc + nf] * 1000),
                "gap": float(v[-2]), "back": float(v[-1])}

    def apply(d):
        for s, name in ((2, "corrector"), (4, "focuser")):
            S[s].interaction_model.phase_profile.coefficients = [
                a / NORM[name] ** (2 * (k + 1)) for k, a in enumerate(d[name])]
        lens.updater.set_thickness(d["gap"], 2)
        lens.updater.set_thickness(d["back"], 4)

    def residuals(v):
        apply(unpack(v))
        out = []
        for f in FIELDS:
            i, x, y = trace(lens, f, px, py)
            yc = trace(lens, f, 0.0, 0.0)[2][0]
            lost = i <= 0
            out += list(np.where(lost, 50.0, 1000 * x)) + list(np.where(lost, 50.0, 1000 * (y - yc)))
        y2 = trace(lens, 2.0, 0.0, 0.0)[2][0]
        out.append(30 * 1000 * (y2 - FOCAL * np.tan(np.radians(2.0))))
        return np.array(out)

    a1 = -np.pi / (DESIGN * 1e-3 * FOCAL) * NORM["focuser"] ** 2 / 1000   # a thin lens of FOCAL
    start = np.r_[np.zeros(nc), a1, np.zeros(nf - 1), 1.0, 0.9 * FOCAL]
    low = np.r_[[-np.inf] * (nc + nf), 0.2, 0.1]
    high = np.r_[[np.inf] * (nc + nf), 3.0, 5.0]
    fit = least_squares(residuals, start, bounds=(low, high), x_scale="jac", max_nfev=400)
    return unpack(fit.x)


def main() -> None:
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    out = args[0] if args else None
    d = DOUBLET
    if "--design" in sys.argv:
        d = design()
        print("fitted:", d)
    lenses = {m: doublet(m, d) for m in MODELS}
    single = singlet("phase only")
    px, py = pupil(61)
    airy = 1.22 * DESIGN / (2 * np.sin(np.arctan(EPD / 2 / FOCAL)))

    print(f"f {FOCAL} mm, aperture {EPD} mm (NA {np.sin(np.arctan(EPD / 2 / FOCAL)):.2f}), plates {PLATE} mm, "
          f"gap {d['gap']:.3f} mm, back focus {d['back']:.3f} mm; 633 nm, unpolarized")
    print(f"\nRMS spot radius (um); the Airy radius is {airy:.2f} um")
    print(f"{'field':>5s} {'singlet':>9s} {'doublet':>9s} {'sampled':>9s} {'supercell':>10s}")
    for f in FIELDS:
        row = [rms(*trace(single, f, px, py))] + [rms(*trace(lenses[m], f, px, py)) for m in MODELS]
        print(f"{f:5.0f} " + "".join(f"{v:9.2f} " for v in row))

    edge = np.array([-0.97, 0.97])
    print("\nThe share reaching the image through both metasurfaces: over the pupil, from its -y and +y"
          "\nhalves, at the ends of its y diameter, and the share of the pupil that sends none")
    print(f"{'field':>5s} {'model':>10s} {'pupil':>7s} {'-y half':>8s} {'+y half':>8s}"
          f" {'-y edge':>8s} {'+y edge':>8s} {'dark':>6s}")
    for f in FIELDS:
        for m in ("sampled", "supercell"):
            i = trace(lenses[m], f, px, py)[0]
            e = trace(lenses[m], f, 0 * edge, edge)[0]
            print(f"{f:5.0f} {m:>10s} {np.mean(i):7.3f} {np.mean(i[py < 0]):8.3f} {np.mean(i[py > 0]):8.3f}"
                  f" {e[0]:8.3f} {e[1]:8.3f} {np.mean(i <= 1e-3):6.3f}")

    print("\nThe narrowest zone where the beam lands (posts; the supercells go down to 3)")
    print(f"{'field':>5s} {'corrector':>10s} {'focuser':>8s}")
    for f in FIELDS:
        c = zone_posts(lenses["phase only"], 2, f, px, py)
        g = zone_posts(lenses["phase only"], 4, f, px, py)
        print(f"{f:5.0f} {c.min():10.1f} {g.min():8.1f}")

    if out:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        os.makedirs(out, exist_ok=True)
        fan = np.linspace(-0.995, 0.995, 399)
        fig, axes = plt.subplots(1, len(FIELDS), figsize=(15, 3.4), sharey=True)
        for ax, f in zip(axes, FIELDS):
            for m, style in zip(MODELS, (":", "--", "-")):
                ax.plot(fan, trace(lenses[m], f, 0 * fan, fan)[0], style, label=m)
            ax.set_title(f"{f:.0f}° field")
            ax.set_xlabel("pupil y (normalized)")
            ax.set_ylim(0, 1.05)
            ax.grid(alpha=0.3)
        axes[0].set_ylabel("share reaching the image")
        axes[0].legend(loc="lower left", fontsize=8)
        fig.suptitle("TiO₂ metalens doublet, f/1.7, ±20°, 633 nm, unpolarized")
        fig.tight_layout()
        path = os.path.join(out, "doublet_pupil.png")
        fig.savefig(path, dpi=150)
        print(f"\nsaved {path}")


if __name__ == "__main__":
    with np.errstate(invalid="ignore"):   # rays the surfaces vignette
        main()
