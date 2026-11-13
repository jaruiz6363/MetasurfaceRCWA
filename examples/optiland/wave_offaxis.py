"""The focus of the example metalenses off axis by wave optics: the field the atoms leave, site by
site on the square lattice, propagated to the image plane, at fields of 0, 3 and 6 degrees:

  - posts, fins: the TiO2 posts and fins of metalens.py and fin_metalens.py at 633 nm (their
    libraries go to 25 and 20 degrees of incidence);
  - three-color, 850-only: the stacked a-Si posts of three_color_metalens.py at 750, 850 and 960
    nm, from examples/libraries/asi_stack_nir_angles.csv (0 to 6 degrees in the glass, the
    azimuth 0 only: fields along x or y), left out if that file is missing.

THE FIELD. A plane wave at the field angle in air enters the 0.5 mm plate through the stop (1 mm
across, on its front) and reaches the metasurface on its back at the refracted angle, its footprint
shifted by the plate (geometrically: the stop's diffraction in the plate is left out). At each site
of the lattice the field leaving is the chosen atom's Jones matrix at that angle of incidence and
azimuth (ms_library.jones; the atom chosen for the design phase at the site as the "local" mode
picks it, or for the three targets' phases for the three-color lens) applied to the incident field
there, with the incident wave's phase across the sites: the locally periodic approximation, site by
site, each site's field filling its cell. Both polarizations leaving are kept; the light in is
unpolarized (x and y in, the intensities averaged), and for the fins also the design's hand, x+iy.
The design phase itself, lossless, on the same sites, is the reference ("ideal"): what the ray
trace models.

THE PROPAGATION. Scalar, by the angular spectrum: the sites' field, Fourier transformed, is cut to
the plane waves within sin 0.45 of the axis in air (with a smooth edge from 0.40); steeper ones
cannot reach the focus, and dropping them lets the band-limited field go on a coarser grid,
zero-padded wide enough that the periodic copies of the halo miss the window around the focus.
Then the layers after the metasurface (2 mm of air; for the stack 5 um of oxide cladding first,
with its Fresnel loss into the air, s and p averaged), and the field in a 64 um window around the
focus, at 0.1 um, by a direct (matrix) Fourier sum.

PRINTED, per lens, wavelength, light and field (powers as shares of the power reaching the
metasurface):
  - at image: the power leaving in waves that reach the image plane;
  - focusing efficiency: the power in a circle 3 FWHM wide about the peak (the perfect lens's FWHM
    on axis, as in wave_focus.py);
  - Strehl: the peak over the perfect lens's on axis at that wavelength (wave_focus.py's, a
    lossless lens focusing without aberration), so with the efficiency and the aberrations of the
    design phase;
  - the MTF, tangential / sagittal at 100, 200 and 400 cycles/mm, normalized by all the light
    reaching the image plane.

    python wave_offaxis.py [output folder, default wave_offaxis] [lens ...]

The lenses: ideal, posts, fins, "stack ideal", three-color, 850-only (default all). The TiO2 lenses take several
minutes, the stacked ones about half an hour, with 2-3 GB of memory.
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
import three_color_metalens as three  # noqa: E402
import wave_focus as wf  # noqa: E402
from metalens import FIELDS, PHASE  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
LIBS = os.path.join(HERE, "..", "libraries")
STACK = os.path.join(LIBS, "asi_stack_nir.csv")              # the choice, as the lens was designed
STACK_ANGLES = os.path.join(LIBS, "asi_stack_nir_angles.csv")  # the same atoms, 0 to 6 degrees
APERTURE = 500.0    # um, the stop's radius
PLATE = 500.0       # um of fused silica before the metasurface
FOCUS = 2000.0      # um of air after it
CUT, EDGE = 0.45, 0.40   # the band kept, sin of the angle in air
WINDOW, STEP = 64.0, 0.1  # um, the window about the focus
FREQUENCIES = (100, 200, 400)
UNPOLARIZED = [(1, 0), (0, 1)]


def basis(azimuth_deg):
    """The engine's s and p (transverse parts) for incidence in the plane at this azimuth: s = z x k,
    p = k x s (ms_optiland), at a small angle."""
    a = np.radians(azimuth_deg)
    s = np.array([-np.sin(a), np.cos(a)])
    p = np.array([-np.cos(a), -np.sin(a)])
    return s, p


def jones_xy(L, atoms, w_um, theta_deg, azimuth_deg):
    """The atoms' Jones matrices in x and y, [atoms, out, in], scaled so that powers come out
    (sqrt(n_exit / n_incident))."""
    j, ok = ms.jones(L, w_um * 1000, atoms, theta_deg, azimuth_deg)
    if not ok.all():
        raise ValueError("atoms or the angle outside the library")
    ni, ne = ms.media(L, w_um * 1000)
    s, p = basis(azimuth_deg)
    vs = j[:, 0, None] * s + j[:, 2, None] * p    # leaving for s in
    vp = j[:, 1, None] * s + j[:, 3, None] * p    # leaving for p in
    J = vs[:, :, None] * s[None, None, :] + vp[:, :, None] * p[None, None, :]
    return J * np.sqrt(float(ne) / float(ni))


class Grid:
    """The lattice's sites covering the footprint, the footprint and its incident phase."""

    def __init__(self, period_um, field_deg, n_glass, w_um):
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
        self.tilt = np.exp(2j * np.pi * self.sin_air / w_um * c)[:, None].astype(np.complex64)   # along y
        self.power_in = float(np.count_nonzero(self.inside)) * self.P ** 2

    def field(self, values):
        """The field over the sites: values (at every site) times the incident wave."""
        return np.where(self.inside, values, 0).astype(np.complex64) * self.tilt


def transfer(f, w_um, layers):
    """The angular spectrum's factor through `layers` [(n, thickness_um), ...] at spatial frequency
    f (1/um): the phase in each, and the Fresnel amplitude sqrt(T) at each interface; 0 for waves
    that do not reach the last layer's far side."""
    h = np.ones(f.shape, np.complex128)
    alive = np.ones(f.shape, bool)
    for k, (n, t) in enumerate(layers):
        kz2 = (n / w_um) ** 2 - f ** 2
        alive &= kz2 > 0
        h = h * np.exp(2j * np.pi * t * np.sqrt(np.maximum(kz2, 0)))
        if k + 1 < len(layers):
            h = h * np.sqrt(wf.fresnel_power(n, layers[k + 1][0], np.clip(f * w_um / n, 0, 1)))
    return np.where(alive, h, 0)


class Propagated:
    """A site field taken to the image plane: its power there and its band-limited spectrum on a
    padded grid."""

    def __init__(self, g: Grid, u: np.ndarray, w_um: float, layers):
        N, P = g.N, g.P
        n_last = layers[-1][0]
        F = sfft.fft2(u, workers=-1)
        f = sfft.fftfreq(N, P)
        # Each site's field fills its cell, a square P across: the samples' spectrum times the
        # cell's, sinc(fx P) sinc(fy P) (the staircase of wave_focus.py's rings, in 2D).
        cell = np.sinc(f * P).astype(np.float32)
        F *= cell[None, :] * cell[:, None]
        # The power reaching the image plane, row by row (the Fresnel factor is radial).
        at_image = 0.0
        for i in range(N):
            fr = np.sqrt(f[i] ** 2 + f ** 2)
            at_image += float(np.sum(np.abs(F[i]) ** 2 * np.abs(transfer(fr, w_um, layers)) ** 2))
        self.at_image = at_image * P ** 2 / N ** 2
        # The band, on a coarse grid of the same extent.
        fc = CUT * n_last / w_um
        m = int(np.ceil(fc * N * P))
        K = 2 * m + 2
        idx = np.r_[0:m + 1, N - m:N]
        Fb = F[np.ix_(idx, idx)]
        del F
        fb = f[idx]
        rb = np.sqrt(fb[None, :] ** 2 + fb[:, None] ** 2) * w_um / n_last
        taper = np.where(rb <= EDGE, 1.0, np.where(rb >= CUT, 0.0, np.cos(np.pi / 2 * (rb - EDGE) / (CUT - EDGE)) ** 2))
        Fb = Fb * taper
        C = np.zeros((K, K), np.complex64)
        kk = np.r_[0:m + 1, K - m:K]
        C[np.ix_(kk, kk)] = Fb
        coarse = sfft.ifft2(C, workers=-1) * (K / N) ** 2       # the field at x0 + j dc
        self.dc = N * P / K
        # Padded so the copies of everything within the band miss the window about the focus.
        reach = APERTURE + g.shift
        for n, t in layers:
            s = CUT * n_last / n
            reach += t * s / np.sqrt(1 - s ** 2)
        M = int(2 * np.ceil((reach + 450.0) / self.dc / 2))
        pad = np.zeros((M, M), np.complex64)
        p0 = (M - K) // 2
        pad[p0:p0 + K, p0:p0 + K] = coarse
        self.X0 = g.x0 - p0 * self.dc
        S = sfft.fft2(pad, workers=-1)
        self.f = sfft.fftfreq(M, self.dc)
        rr = np.sqrt(self.f[None, :] ** 2 + self.f[:, None] ** 2)
        self.S = (S * transfer(rr, w_um, layers) * (rr * w_um / n_last < CUT)).astype(np.complex64)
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


def bin_of(psi, bins):
    """The choice's bin for target phase psi (radians), as ms_library.atom_for picks it."""
    u = np.fmod(psi / (2 * np.pi), 1.0)
    return np.minimum(bins - 1, ((u + (u < 0)) * bins).astype(np.int32))


class Lens:
    """A lens to propagate: its library for the Jones matrices, the wavelengths, the design phase at
    each (phase(r_um, w_um)), the layers after the metasurface (layers(w_um)), the atoms at the sites
    (atoms(r_um): a table of atoms [K, parameters] and each site's row in it; None for the ideal
    lens) and the lights in."""

    def __init__(self, name, library, waves, phase, layers, atoms, lights):
        self.name, self.L, self.waves, self.phase = name, library, waves, phase
        self.layers, self.atoms, self.lights = layers, atoms, lights


def tio2_lenses(which):
    phi = wf.polynomial(PHASE, APERTURE)
    phase = lambda r, w: phi(r)   # noqa: E731
    air = lambda w: [(1.0, FOCUS)]   # noqa: E731
    out = []
    if "ideal" in which:
        out.append(Lens("ideal", ms.cached_library(os.path.join(LIBS, "tio2_300.csv")), (0.633,), phase, air,
                        None, {"design phase": [(1, 0)]}))
    for name, lib, channel, lights in (
            ("posts", "tio2_300.csv", "y>y", {"unpolarized": UNPOLARIZED}),
            ("fins", "tio2_300_fins.csv", "x+iy>x-iy",
             {"x+iy": [(np.sqrt(0.5), 1j * np.sqrt(0.5))], "unpolarized": UNPOLARIZED})):
        if name not in which:
            continue
        path = os.path.join(LIBS, lib)
        choice = ms.cached_choice(path, 633.0, channel)
        out.append(Lens(name, ms.cached_library(path), (0.633,), phase, air,
                        lambda r, c=choice: (c, bin_of(phi(r), c.shape[0])), lights))
    return out


def stack_lenses(which):
    want = [n for n in ("three-color", "850-only", "stack ideal") if n in which]
    if not want:
        return []
    if not os.path.exists(STACK_ANGLES):
        print(f"(no {STACK_ANGLES}: the stacked posts are left out)")
        return []
    L = ms.cached_library(STACK_ANGLES)
    phi = wf.polynomial(three.design_phase(), three.RADIUS * 1000)
    phase = lambda r, w: phi(r) * three.DESIGN / w   # noqa: E731
    n_ox = lambda w: float(np.ravel(three.oxide().n(w))[0])   # noqa: E731
    clad = lambda w: [(n_ox(w), three.CLADDING * 1000), (1.0, three.FOCUS * 1000)]   # noqa: E731
    out = []
    if "stack ideal" in which:
        out.append(Lens("stack ideal", L, three.WAVELENGTHS, phase, clad, None, {"design phase": [(1, 0)]}))
    if "three-color" in which:
        targets = tuple((round(w * 1000, 6), "y>y") for w in three.WAVELENGTHS)
        choice = ms.cached_targets_choice(STACK, targets, 36)   # [36, 36, 36, 2]

        def three_atoms(r):
            bins = choice.shape[0]
            code = np.zeros(r.shape, np.int32)
            for w in three.WAVELENGTHS:
                code = code * bins + bin_of(phase(r, w), bins)
            used, row = np.unique(code, return_inverse=True)
            return choice.reshape(-1, choice.shape[-1])[used], row.reshape(r.shape).astype(np.int32)
        out.append(Lens("three-color", L, three.WAVELENGTHS, phase, clad, three_atoms, {"unpolarized": UNPOLARIZED}))
    if "850-only" in which:
        one = ms.cached_choice(STACK, three.DESIGN * 1000, "y>y")
        out.append(Lens("850-only", L, three.WAVELENGTHS, phase, clad,
                        lambda r: (one, bin_of(phi(r), one.shape[0])), {"unpolarized": UNPOLARIZED}))
    return out


def perfect_focus(lens: Lens, w):
    """The perfect lens on axis at w (wave_focus.py): its peak, the reference for Strehl, and its
    FWHM, for the iris."""
    fine = np.linspace(0, APERTURE, 8 * int(APERTURE / (lens.L.period / 1000.0)) + 1)
    perfect = wf.Rings(fine, np.exp(1j * lens.phase((fine[:-1] + fine[1:]) / 2, w)))
    radii = np.arange(0, 10, 0.01)
    I0, _, _ = wf.propagate(perfect, w, lens.layers(w), radii)
    return I0[0], wf.fwhm(radii, I0)


def main() -> None:
    args = [a for a in sys.argv[1:]]
    out_dir = os.path.abspath(args.pop(0) if args else "wave_offaxis")
    which = set(args) or {"ideal", "posts", "fins", "stack ideal", "three-color", "850-only"}
    os.makedirs(out_dir, exist_ok=True)
    warnings.filterwarnings("ignore")

    print("Powers as shares of the power reaching the metasurface. MTF: tangential/sagittal at "
          + ", ".join(map(str, FREQUENCIES)) + " cycles/mm, normalized by all the light at the image.")
    print(f"{'lens':12s} {'nm':>4s} {'light':12s} {'field':>5s} {'at image':>9s} {'focus eff.':>11s} {'Strehl':>7s} "
          f"{'peak at y um':>13s}   MTF")
    rows = []
    for lens in tio2_lenses(which) + stack_lenses(which):
        P = lens.L.period / 1000.0
        for w in lens.waves:
            peak0, fwhm0 = perfect_focus(lens, w)
            n_glass = float(ms.media(lens.L, w * 1000)[0])
            for field_deg in FIELDS:
                start = time.time()
                g = Grid(P, field_deg, n_glass, w)
                if lens.atoms is not None:
                    table, row = lens.atoms(g.r)
                    J = jones_xy(lens.L, table, w, g.theta_glass, 90.0).astype(np.complex64)   # [K, out, in]
                else:
                    ideal = np.exp(1j * lens.phase(g.r, w)).astype(np.complex64)
                for light, inputs in lens.lights.items():
                    # Each input polarization's x and y leaving; the inputs added in intensity.
                    if lens.atoms is not None:
                        props = [Propagated(g, g.field(J[row, o, 0] * e[0] + J[row, o, 1] * e[1]), w, lens.layers(w))
                                 for e in inputs for o in (0, 1)]
                    else:
                        props = [Propagated(g, g.field(ideal), w, lens.layers(w))]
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
                    print(f"{lens.name:12s} {w * 1000:4.0f} {light:12s} {field_deg:5.0f} {at_image / g.power_in:9.3f} "
                          f"{iris:11.3f} {strehl:7.3f} {y[k[0]]:13.1f}   "
                          + "  ".join(f"{a:.2f}/{b:.2f}" for a, b in zip(pick(mt), pick(ms_)))
                          + f"   ({time.time() - start:.0f} s)", flush=True)
                    rows.append((f"{lens.name} {w * 1000:.0f} nm", light, field_deg, x - x[k[1]], y - y[k[0]],
                                 I / peak0, nu, mt, ms_))
                if lens.atoms is not None:
                    del J, row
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
        tag = f"{name}_{light}".replace(" ", "_").replace("+", "p")
        path = os.path.join(out_dir, f"{tag}_offaxis.png")
        fig.savefig(path, dpi=100)
        plt.close(fig)
        print(f"  wrote {path}", flush=True)


if __name__ == "__main__":
    main()
