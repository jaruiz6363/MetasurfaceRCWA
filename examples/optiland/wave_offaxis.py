"""The focus of the example metalenses off axis by wave optics: the field the atoms leave, site by
site on the square lattice, propagated to the image plane. The TiO2 posts and fins of metalens.py
and fin_metalens.py, at fields of 0, 3 and 6 degrees, 633 nm (their libraries go to 25 and 20
degrees of incidence; the stacked a-Si posts' only to 0, so they are not here).

THE FIELD. A plane wave at the field angle in air enters the 0.5 mm plate through the stop (1 mm
across, on its front) and reaches the metasurface on its back at the refracted angle, its footprint
shifted by the plate (geometrically: the stop's diffraction in the plate is left out). At each site
of the lattice the field leaving is the chosen atom's Jones matrix at that angle of incidence and
azimuth (ms_library.jones, the atom chosen for the design phase at the site as the "local" mode
picks it) applied to the incident field there, with the incident wave's phase across the sites:
the locally periodic approximation, site by site, each site's field filling its cell. Both polarizations leaving are kept; the light
in is unpolarized (x and y in, the intensities averaged), and for the fins also the design's hand,
x+iy. The design phase itself, lossless, on the same sites, is the reference ("ideal"): what the
ray trace models.

THE PROPAGATION. Scalar, by the angular spectrum: the sites' field, Fourier transformed, is cut to
the plane waves within sin 0.45 of the axis (with a smooth edge from 0.40); steeper ones cannot
reach the focus, and dropping them lets the band-limited field go on a coarser grid, zero-padded
wide enough that the periodic copies of the halo miss the window around the focus. Then 2 mm of air,
and the field in a 64 um window around the focus, at 0.1 um, by a direct (matrix) Fourier sum.

PRINTED, per lens, light and field (powers as shares of the power reaching the metasurface):
  - at image: the power leaving in propagating waves, all of which reaches the image plane;
  - focusing efficiency: the power in a circle 3 FWHM wide about the peak (the perfect lens's FWHM
    on axis, as in wave_focus.py);
  - Strehl: the peak over the perfect lens's on axis (wave_focus.py's, a lossless lens focusing
    without aberration), so with the efficiency and the aberrations of the design phase;
  - the MTF, tangential / sagittal at 100, 200 and 400 cycles/mm, normalized by all the light
    reaching the image plane.

    python wave_offaxis.py [output folder, default wave_offaxis]

Takes several minutes and about 2 GB of memory.
"""

from __future__ import annotations

import os
import sys
import time
import warnings

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from scipy import fft as sfft  # noqa: E402

import ms_library as ms  # noqa: E402
import wave_focus as wf  # noqa: E402
from metalens import FIELDS, PHASE  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
LIBS = os.path.join(HERE, "..", "libraries")
W = 0.633           # um
APERTURE = 500.0    # um, the stop's radius
PLATE = 500.0       # um of fused silica before the metasurface
FOCUS = 2000.0      # um of air after it
CUT, EDGE = 0.45, 0.40   # the band kept, sin of the angle in air
WINDOW, STEP = 64.0, 0.1  # um, the window about the focus
FREQUENCIES = (100, 200, 400)
phi = wf.polynomial(PHASE, APERTURE)


def basis(azimuth_deg):
    """The engine's s and p (transverse parts) for incidence in the plane at this azimuth: s = z x k,
    p = k x s (ms_optiland), at a small angle."""
    a = np.radians(azimuth_deg)
    s = np.array([-np.sin(a), np.cos(a)])
    p = np.array([-np.cos(a), -np.sin(a)])
    return s, p


def jones_xy(L, atoms, theta_deg, azimuth_deg):
    """The chosen atoms' Jones matrices in x and y, [atoms, out, in], scaled so that powers come out
    (sqrt(n_exit / n_incident))."""
    j, ok = ms.jones(L, W * 1000, atoms, theta_deg, azimuth_deg)
    if not ok.all():
        raise ValueError("atoms outside the library")
    ni, ne = ms.media(L, W * 1000)
    s, p = basis(azimuth_deg)
    vs = j[:, 0, None] * s + j[:, 2, None] * p    # leaving for s in
    vp = j[:, 1, None] * s + j[:, 3, None] * p    # leaving for p in
    J = vs[:, :, None] * s[None, None, :] + vp[:, :, None] * p[None, None, :]
    return J * np.sqrt(float(ne) / float(ni))


class Grid:
    """The lattice's sites covering the footprint, the footprint and its incident phase."""

    def __init__(self, period_um, field_deg, n_glass):
        self.P = period_um
        self.sin_air = np.sin(np.radians(field_deg))
        self.theta_glass = np.degrees(np.arcsin(self.sin_air / n_glass))
        self.shift = PLATE * np.tan(np.radians(self.theta_glass))
        half = APERTURE + self.shift + 30.0
        self.N = int(2 * np.ceil(half / self.P))
        self.x0 = -(self.N // 2) * self.P            # sites at multiples of P, one at the axis
        c = self.x0 + np.arange(self.N) * self.P
        self.coords = c
        X, Y = c[None, :].astype(np.float32), c[:, None].astype(np.float32)   # [y, x]
        self.inside = X ** 2 + (Y - self.shift) ** 2 <= APERTURE ** 2
        self.r = np.sqrt(X.astype(np.float64) ** 2 + Y.astype(np.float64) ** 2)
        self.tilt = np.exp(2j * np.pi * self.sin_air / W * c)[:, None].astype(np.complex64)   # along y
        self.power_in = float(np.count_nonzero(self.inside)) * self.P ** 2

    def field(self, values):
        """The field over the sites: values (at every site) times the incident wave."""
        return np.where(self.inside, values, 0).astype(np.complex64) * self.tilt


class Propagated:
    """A site field taken to the image plane: its power there and its band-limited spectrum on a
    padded grid."""

    def __init__(self, g: Grid, u: np.ndarray):
        N, P = g.N, g.P
        F = sfft.fft2(u, workers=-1)
        f = sfft.fftfreq(N, P)
        # Each site's field fills its cell, a square P across: the samples' spectrum times the
        # cell's, sinc(fx P) sinc(fy P) (the staircase of wave_focus.py's rings, in 2D).
        cell = np.sinc(f * P).astype(np.float32)
        F *= cell[None, :] * cell[:, None]
        F2 = np.abs(F) ** 2
        alive = (f[None, :] ** 2 + f[:, None] ** 2) < 1 / W ** 2
        self.total = float(np.sum(F2)) * P ** 2 / N ** 2
        self.at_image = float(np.sum(F2[alive])) * P ** 2 / N ** 2
        del F2
        # The band, on a coarse grid of the same extent.
        fc = CUT / W
        m = int(np.ceil(fc * N * P))
        K = 2 * m + 2
        idx = np.r_[0:m + 1, N - m:N]
        Fb = F[np.ix_(idx, idx)]
        del F
        fb = f[idx]
        rb = np.sqrt(fb[None, :] ** 2 + fb[:, None] ** 2) * W
        taper = np.where(rb <= EDGE, 1.0, np.where(rb >= CUT, 0.0, np.cos(np.pi / 2 * (rb - EDGE) / (CUT - EDGE)) ** 2))
        Fb = Fb * taper
        C = np.zeros((K, K), np.complex64)
        kk = np.r_[0:m + 1, K - m:K]
        C[np.ix_(kk, kk)] = Fb
        coarse = sfft.ifft2(C, workers=-1) * (K / N) ** 2       # the field at x0 + j dc
        self.dc = N * P / K
        # Padded so the copies of everything within the band miss the window about the focus.
        reach = APERTURE + g.shift + FOCUS * CUT / np.sqrt(1 - CUT ** 2)
        M = int(2 * np.ceil((reach + 450.0) / self.dc / 2))
        pad = np.zeros((M, M), np.complex64)
        p0 = (M - K) // 2
        pad[p0:p0 + K, p0:p0 + K] = coarse
        self.X0 = g.x0 - p0 * self.dc
        S = sfft.fft2(pad, workers=-1)
        self.f = sfft.fftfreq(M, self.dc)
        rr = np.sqrt(self.f[None, :] ** 2 + self.f[:, None] ** 2)
        kz = np.sqrt(np.maximum(1 / W ** 2 - rr ** 2, 0))
        self.S = (S * np.exp(2j * np.pi * FOCUS * kz) * (rr * W < CUT)).astype(np.complex64)
        self.M = M

    def coarse_intensity(self):
        return np.abs(sfft.ifft2(self.S, workers=-1)) ** 2

    def window(self, xc, yc):
        """The field in the window about (xc, yc), [y, x]."""
        n = int(round(WINDOW / STEP))
        x = xc + (np.arange(n) - n // 2) * STEP
        y = yc + (np.arange(n) - n // 2) * STEP
        Ex = np.exp(2j * np.pi * np.outer(self.f, x - self.X0)).astype(np.complex64)   # [f, x]
        Ey = np.exp(2j * np.pi * np.outer(y - self.X0, self.f)).astype(np.complex64)   # [y, f]
        return (Ey @ (self.S @ Ex)) / self.M ** 2, x, y


def mtf2(I, total):
    """Tangential (along y) and sagittal (along x) MTF of the PSF I [y, x] at STEP, normalized by
    `total`, and the frequencies in cycles/mm."""
    n = 2048
    O = np.abs(sfft.fft2(I, s=(n, n), workers=-1)) * STEP ** 2 / total
    nu = sfft.fftfreq(n, STEP) * 1000
    k = nu >= 0
    return nu[k], O[k, 0], O[0, k]   # [nu_y, nu_x=0] is tangential


def main() -> None:
    out_dir = os.path.abspath(sys.argv[1] if len(sys.argv) > 1 else "wave_offaxis")
    os.makedirs(out_dir, exist_ok=True)
    warnings.filterwarnings("ignore")

    # The perfect lens on axis (wave_focus.py): the reference for Strehl, and its FWHM for the iris.
    fine = np.linspace(0, APERTURE, 8 * 1668)
    perfect = wf.Rings(fine, np.exp(1j * phi((fine[:-1] + fine[1:]) / 2)))
    radii = np.arange(0, 10, 0.01)
    I0, _, _ = wf.propagate(perfect, W, [(1.0, FOCUS)], radii)
    peak0, fwhm0 = I0[0], wf.fwhm(radii, I0)
    print(f"perfect lens on axis: peak {peak0:.6g}, FWHM {fwhm0:.3f} um", flush=True)

    lenses = [("posts", "tio2_300.csv", "y>y", {"unpolarized": [(1, 0), (0, 1)]}),
              ("fins", "tio2_300_fins.csv", "x+iy>x-iy",
               {"x+iy": [(np.sqrt(0.5), 1j * np.sqrt(0.5))], "unpolarized": [(1, 0), (0, 1)]})]
    print("Powers as shares of the power reaching the metasurface. MTF: tangential/sagittal at "
          + ", ".join(map(str, FREQUENCIES)) + " cycles/mm, normalized by all the light at the image.")
    print(f"{'lens':6s} {'light':12s} {'field':>5s} {'at image':>9s} {'focus eff.':>11s} {'Strehl':>7s} "
          f"{'peak at y um':>13s}   MTF")
    rows = []
    for lens_name, lib, channel, lights in [("ideal", None, None, {"design phase": [(1, 0)]})] + lenses:
        L = ms.cached_library(os.path.join(LIBS, lib)) if lib else ms.cached_library(os.path.join(LIBS, "tio2_300.csv"))
        n_glass = float(ms.media(L, W * 1000)[0])
        if lib:
            choice = ms.cached_choice(os.path.join(LIBS, lib), W * 1000, channel)
        for field_deg in FIELDS:
            start = time.time()
            g = Grid(L.period / 1000.0, field_deg, n_glass)
            psi = phi(g.r)
            if lib:
                bins = choice.shape[0]
                u = np.fmod(psi / (2 * np.pi), 1.0)
                b = np.minimum(bins - 1, ((u + (u < 0)) * bins).astype(np.int32))
                del u
                J = jones_xy(L, choice, g.theta_glass, 90.0).astype(np.complex64)   # [bins, out, in]
            else:
                ideal = np.exp(1j * psi).astype(np.complex64)
            del psi
            for light, inputs in lights.items():
                # Each input polarization's x and y leaving; the inputs added in intensity.
                if lib:
                    props = [Propagated(g, g.field(J[b, o, 0] * e[0] + J[b, o, 1] * e[1]))
                             for e in inputs for o in (0, 1)]
                else:
                    props = [Propagated(g, g.field(ideal))]
                weight = 1.0 / len(inputs)
                at_image = sum(weight * p.at_image for p in props)
                Ic = sum(weight * p.coarse_intensity() for p in props)
                j = np.unravel_index(int(np.argmax(Ic)), Ic.shape)
                yc, xc = props[0].X0 + j[0] * props[0].dc, props[0].X0 + j[1] * props[0].dc
                del Ic
                I = 0
                for p in props:
                    Uw, x, y = p.window(xc, yc)
                    I = I + weight * np.abs(Uw) ** 2
                del props
                k = np.unravel_index(int(np.argmax(I)), I.shape)
                X, Y = np.meshgrid(x - x[k[1]], y - y[k[0]])
                iris = float(np.sum(I[X ** 2 + Y ** 2 <= (1.5 * fwhm0) ** 2])) * STEP ** 2 / g.power_in
                strehl = float(I.max()) / peak0
                nu, mt, ms_ = mtf2(I, at_image)
                pick = lambda v: [np.interp(f, nu, v) for f in FREQUENCIES]   # noqa: E731
                name = "ideal" if not lib else lens_name
                print(f"{name:6s} {light:12s} {field_deg:5.0f} {at_image / g.power_in:9.3f} {iris:11.3f} {strehl:7.3f} "
                      f"{y[k[0]]:13.1f}   " + "  ".join(f"{a:.2f}/{b:.2f}" for a, b in zip(pick(mt), pick(ms_)))
                      + f"   ({time.time() - start:.0f} s)", flush=True)
                rows.append((name, light, field_deg, x - x[k[1]], y - y[k[0]], I / peak0, nu, mt, ms_))
    plot(rows, out_dir)


def plot(rows, out_dir):
    groups = {}
    for r in rows:
        groups.setdefault((r[0], r[1]), []).append(r)
    for (name, light), rs in groups.items():
        fig, axes = plt.subplots(2, len(rs), figsize=(5 * len(rs), 9), squeeze=False)
        for c, (_, _, field_deg, x, y, I, nu, mt, ms_) in enumerate(rs):
            ax = axes[0, c]
            ax.imshow(np.log10(np.maximum(I, 1e-6)), extent=(x[0], x[-1], y[0], y[-1]), origin="lower",
                      vmin=-5, vmax=0, cmap="magma")
            ax.set_xlim(-12, 12)
            ax.set_ylim(-12, 12)
            ax.set_title(f"{name}, {light}, {field_deg:.0f} deg: PSF (log10, / perfect peak)")
            ax.set_xlabel("x (um)")
            ax.set_ylabel("y (um) from the peak")
            ax = axes[1, c]
            ax.plot(nu, mt, label="tangential")
            ax.plot(nu, ms_, "--", label="sagittal")
            ax.set_xlim(0, 800)
            ax.set_ylim(0, 1.05)
            ax.grid(alpha=0.3)
            ax.set_xlabel("cycles/mm")
            ax.set_ylabel("MTF (all the light)")
            ax.legend()
        fig.tight_layout()
        path = os.path.join(out_dir, f"{name}_{light.replace(' ', '_').replace('+', 'p')}_offaxis.png")
        fig.savefig(path, dpi=100)
        plt.close(fig)
        print(f"  wrote {path}", flush=True)


if __name__ == "__main__":
    main()
