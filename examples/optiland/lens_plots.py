"""Optiland's own analyses of the example metalenses: the 2D layout, the spot diagram and the FFT
MTF, saved as PNG files, with the RMS spot radii and a few MTF values printed.

  - posts:       metalens.py, TiO2 posts chosen at 633 nm (the zone average, sampled);
  - fins:        fin_metalens.py, the geometric phase, unpolarized;
  - three-color: three_color_metalens.py, the stacked a-Si posts corrected at 750, 850 and 960 nm;
  - 850-only:    the same posts chosen at 850 nm alone, for comparison.

The spot diagrams are geometric: every ray counts the same, whatever the metasurface's efficiency
for it, and rays it vignettes are left out. The printed RMS radii are not the diagram's (its
hexapolar rings over-weight the pupil's edge, by 6-12% here) but integrals over the pupil by
Gaussian quadrature, about the chief ray: weighted by the metasurface's efficiency for each ray,
as OpticStudio does (it agrees to 0.01% through US_METASURFACE.dll), and with every ray alike. The MTF is the FFT of the pupil function, with the
efficiency as the pupil's amplitude and the metasurface's phase in the optical path, for the
design wavelength (posts, fins) or for each wavelength alone (the stacked posts); it is
normalized to 1 at zero frequency, so the efficiency's level does not show, only its variation
over the pupil.

    python lens_plots.py [output folder, default lens_plots]

The two choices for the stacked posts take a minute or two.
"""

from __future__ import annotations

import os
import sys
import warnings

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from optiland.analysis import SpotDiagram  # noqa: E402
from optiland.distribution import GaussianQuadrature  # noqa: E402
from optiland.mtf import FFTMTF  # noqa: E402

import three_color_metalens as three  # noqa: E402
from fin_metalens import fin_metalens  # noqa: E402
from metalens import metalens  # noqa: E402

FREQUENCIES = (100, 200, 400)   # cycles/mm for the printed MTF values


def save(fig, path: str) -> None:
    fig.savefig(path, dpi=120, bbox_inches="tight")
    plt.close("all")
    print(f"  wrote {path}")


def layout(lens, name: str, out: str, wavelengths="primary") -> None:
    fig, ax = lens.draw(wavelengths=wavelengths, num_rays=7, title=name)
    save(fig, os.path.join(out, f"{name}_layout.png"))


def rms_radius(lens, field: float, wavelength: float, rings: int = 32) -> tuple[float, float]:
    """The RMS spot radius about the chief ray, um, by Gaussian quadrature over the pupil:
    (weighted by each ray's transmitted intensity, as OpticStudio does; every ray alike)."""
    q = GaussianQuadrature()
    q.generate_points(rings)
    hy = field / lens.fields.max_field if lens.fields.max_field else 0.0
    chief = lens.trace_generic(0.0, hy, 0.0, 0.0, wavelength)
    rays = lens.trace_generic(np.zeros_like(q.x), np.full_like(q.x, hy), q.x, q.y, wavelength)
    x, y, i = (np.asarray(v, dtype=float) for v in (rays.x, rays.y, rays.i))
    d2 = (x - float(np.ravel(chief.x)[0])) ** 2 + (y - float(np.ravel(chief.y)[0])) ** 2
    w = np.asarray(q.weights, dtype=float)
    seen = i > 0
    weighted = np.sqrt(np.sum(w * i * d2) / np.sum(w * i))
    alike = np.sqrt(np.sum((w * d2)[seen]) / np.sum(w[seen]))
    return 1000 * weighted, 1000 * alike


def spots(lens, name: str, out: str, wavelengths="all") -> None:
    sd = SpotDiagram(lens, wavelengths=wavelengths, num_rings=8)
    fig, _ = sd.view(add_airy_disk=True)
    waves = [w.value for w in lens.wavelengths.wavelengths] if wavelengths == "all" else list(wavelengths)
    tag = "" if wavelengths == "all" else "_" + "_".join(f"{w * 1000:.0f}" for w in waves)
    fig.suptitle(f"{name}: spot diagram{tag.replace('_', ' ')}{' nm' if tag else ''}, Airy disk in black", y=1.02)
    save(fig, os.path.join(out, f"{name}_spots{tag}.png"))
    fields = [f.y for f in lens.fields.fields]
    print("  RMS spot radius (um) about the chief ray: weighted by efficiency (as OpticStudio) / every ray alike")
    print("    field " + "".join(f"{w * 1000:>14.0f} nm" for w in waves))
    for f in fields:
        print(f"    {f:3.0f} deg" + "".join("{:>9.2f} /{:>6.2f}".format(*rms_radius(lens, f, w)) for w in waves))


def mtf_values(m: FFTMTF, k: int) -> str:
    """The tangential and sagittal MTF of field k at FREQUENCIES."""
    f = np.asarray(m.freq_tang[k] if hasattr(m, "freq_tang") else m.freq)
    t, s = (np.asarray(m.mtf[k][j]) for j in (0, 1))
    return "  ".join(f"{np.interp(v, f, t):.2f}/{np.interp(v, f, s):.2f}" for v in FREQUENCIES)


def mtf(lens, name: str, out: str, wavelength="primary") -> None:
    m = FFTMTF(lens, wavelength=wavelength, num_rays=128, grid_size=512)
    nm = f"{float(m.resolved_wavelength) * 1000:.0f}"
    fig, ax = m.view(add_reference=True)
    ax.set_title(f"{name}: FFT MTF at {nm} nm (dashed black: diffraction limit)")
    save(fig, os.path.join(out, f"{name}_mtf_{nm}.png"))
    fields = [f.y for f in lens.fields.fields]
    print(f"  MTF at {nm} nm, tangential/sagittal at " + ", ".join(f"{v}" for v in FREQUENCIES) + " cycles/mm"
          f" (cutoff {m.max_freq:.0f})")
    for k, f in enumerate(fields):
        print(f"    {f:3.0f} deg  {mtf_values(m, k)}")


def main() -> None:
    out = os.path.abspath(sys.argv[1] if len(sys.argv) > 1 else "lens_plots")
    os.makedirs(out, exist_ok=True)
    warnings.filterwarnings("ignore")

    for name, lens in (("posts", metalens("sampled")), ("fins", fin_metalens())):
        print(f"\n{name}")
        layout(lens, name, out, "all")
        spots(lens, name, out)
        spots(lens, name, out, [0.633])   # the design wavelength alone, at its own scale
        mtf(lens, name, out)

    for name, corrected in (("three-color", True), ("850-only", False)):
        print(f"\n{name}")
        lens = three.metalens(corrected)
        layout(lens, name, out, "all")
        spots(lens, name, out)
        for w in three.WAVELENGTHS:
            mtf(lens, name, out, wavelength=w)


if __name__ == "__main__":
    main()
