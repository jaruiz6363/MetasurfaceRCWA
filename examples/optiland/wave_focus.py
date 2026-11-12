"""The focus of the example metalenses on axis by wave optics, from the atoms themselves: the field
the chosen atoms leave, ring by ring, propagated to the image plane. Gives the actual PSF, MTF,
Strehl ratio and focusing efficiency, where the ray trace (lens_plots.py) gives those of the
design phase.

THE FIELD. On axis every site is lit at normal incidence. Each site gets the atom chosen for the
design phase there, as the surface's "local" mode picks it (ms_library.atom_for, or atom_for_targets
for the lens corrected at three wavelengths); its amplitude, from the library, is scaled so its
square is the power it transmits (ms_library.amplitudes). The lenses are round, so the sites are
taken as rings one lattice period wide, each with the atom chosen at its middle: the field is a
staircase in r, its steps the lattice's. Both polarizations leaving are kept, the design's and the
other: for fins, the light of the other hand (the zero order) is all in the other.

THE PROPAGATION. The angular spectrum of a field constant on rings is exact: the Hankel transform of
a ring between r1 and r2 is [r J1(2 pi rho r) / rho] from r1 to r2. Each plane wave crosses the
layers after the metasurface with its own phase, and at an interface loses its Fresnel
reflection (s and p averaged); waves evanescent anywhere are dropped. Scalar: at NA 0.24 the
vector corrections are a few percent of the peak.

WHAT IS PRINTED, per lens and wavelength, all as shares of the power reaching the metasurface:
  - transmitted: the power leaving it in propagating waves, every order;
  - at image: what of that reaches the image plane;
  - focusing efficiency: the power inside a circle 3 FWHM wide (the perfect lens's FWHM) at the
    image plane, the usual metalens measure;
  - Strehl: the peak intensity over that of a perfect, lossless lens of the same aperture focusing
    at the image plane (so it includes the efficiency);
  - FWHM of the PSF, and the perfect lens's;
  - best focus: where the intensity on the axis peaks, from the image plane, and the Strehl there;
  - the MTF at 100, 200 and 400 cycles/mm: the actual one, normalized by all the light reaching
    the image plane (light outside the focus, in a wide halo, lowers the contrast at every
    frequency above a few cycles/mm), and the perfect lens's.

    python wave_focus.py [output folder, default wave_focus]

The choices for the stacked posts take a few minutes.
"""

from __future__ import annotations

import os
import sys
import warnings

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from scipy.special import j0, j1  # noqa: E402

import ms_library as ms  # noqa: E402
import three_color_metalens as three  # noqa: E402
from metalens import PHASE  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
LIBS = os.path.join(HERE, "..", "libraries")
FREQUENCIES = (100, 200, 400)   # cycles/mm
R_IMAGE = 40.0                  # um: the PSF is computed out to this radius
FOCUS_SCAN = 400.0              # um either side of the image plane, for the best focus


def polynomial(coefficients, radius_um):
    """phi(r) = sum A_i (r / radius)^(2i), radians."""
    def phi(r):
        rho2 = (np.asarray(r) / radius_um) ** 2
        return sum(a * rho2 ** (i + 1) for i, a in enumerate(coefficients))
    return phi


def fresnel_power(n1, n2, sin1):
    """The share of power a plane wave keeps crossing from n1 into n2 at sin(angle) sin1 in n1, s
    and p averaged; 0 where it is totally reflected."""
    sin2 = n1 * sin1 / n2
    ok = sin2 < 1
    c1 = np.sqrt(1 - sin1 ** 2)
    c2 = np.sqrt(np.clip(1 - sin2 ** 2, 0, 1))
    rs = (n1 * c1 - n2 * c2) / (n1 * c1 + n2 * c2)
    rp = (n2 * c1 - n1 * c2) / (n2 * c1 + n1 * c2)
    return np.where(ok, 1 - 0.5 * (rs ** 2 + rp ** 2), 0.0)


class Rings:
    """A field constant on rings: edges[0] = 0 < edges[1] < ... (um), amplitudes per ring, one row
    per polarization leaving."""

    def __init__(self, edges, amplitudes):
        self.edges = np.asarray(edges, float)
        self.a = np.atleast_2d(np.asarray(amplitudes, complex))
        # The jump at each edge, inner ring less outer: A(rho) = sum_e jump_e r_e J1(2 pi rho r_e) / rho.
        padded = np.concatenate([np.zeros((self.a.shape[0], 1)), self.a, np.zeros((self.a.shape[0], 1))], axis=1)
        self.jump = padded[:, :-1] - padded[:, 1:]   # [pol, edges]; the edge at 0 adds nothing

    def power(self):
        """The power in the field, sum |a|^2 times each ring's area."""
        area = np.pi * np.diff(self.edges ** 2)
        return float(np.sum(np.abs(self.a) ** 2 * area))

    def spectrum(self, rho):
        """The angular spectrum at spatial frequencies rho (1/um), [pol, rho]."""
        out = np.zeros((self.a.shape[0], rho.size), complex)
        r = self.edges[1:]
        for s in range(0, rho.size, 512):
            q = rho[s:s + 512]
            M = r[:, None] * j1(2 * np.pi * r[:, None] * q[None, :]) / q[None, :]   # [edges, rho]
            out[:, s:s + 512] = self.jump[:, 1:] @ M
        return out


def propagate(field: Rings, w_um, layers, radii, scan=None, na=0.6, oversample=8):
    """The field's intensity at radii (um) in the image plane, after `layers` [(n, thickness_um), ...]
    (the first the medium the metasurface leaves into), its power reaching that plane, and the
    intensity on the axis at the image plane moved by each of `scan` (um)."""
    n_last = layers[-1][0]
    depth = sum(t for _, t in layers)
    # The spectrum that can reach the image (and the axis near it) is within about the aperture's
    # NA; sample it finely enough for the phase of the longest path.
    rho_max = na * n_last / w_um
    a = field.edges[-1]
    reach = depth + (FOCUS_SCAN if scan is not None else 0.0)
    rate = 2 * np.pi * (reach * na / np.sqrt(1 - na ** 2) + a + radii[-1])   # radians per (1/um)
    d_rho = min(2 * np.pi / rate / oversample, 1 / (12 * a))
    rho = (np.arange(int(np.ceil(rho_max / d_rho))) + 0.5) * d_rho

    def transfer(rho):
        h = np.ones(rho.size, complex)
        alive = np.ones(rho.size, bool)
        for k, (n, t) in enumerate(layers):
            kz2 = (n / w_um) ** 2 - rho ** 2
            alive &= kz2 > 0
            h = h * np.exp(2j * np.pi * t * np.sqrt(np.maximum(kz2, 0)))
            if k + 1 < len(layers):
                h = h * np.sqrt(fresnel_power(n, layers[k + 1][0], np.clip(rho * w_um / n, 0, 1)))
        return np.where(alive, h, 0), alive

    A = field.spectrum(rho)
    H, _ = transfer(rho)
    weight = 2 * np.pi * rho * d_rho
    U = np.zeros((A.shape[0], radii.size), complex)
    for s in range(0, radii.size, 256):
        R = radii[s:s + 256]
        U[:, s:s + 256] = (A * H * weight) @ j0(2 * np.pi * rho[:, None] * R[None, :])
    intensity = np.sum(np.abs(U) ** 2, axis=0)
    axis = None
    if scan is not None:
        kz = 2 * np.pi * np.sqrt(np.maximum((n_last / w_um) ** 2 - rho ** 2, 0))
        axis = np.sum(np.abs((A * H * weight) @ np.exp(1j * kz[:, None] * scan[None, :])) ** 2, axis=0)

    # All the power reaching the image plane: every propagating wave, on a grid fine enough for |A|^2.
    d_p = 1 / (12 * a)
    rho_p = (np.arange(int(np.ceil(n_last / w_um / d_p))) + 0.5) * d_p
    Hp, _ = transfer(rho_p)
    at_image = float(np.sum(np.abs(field.spectrum(rho_p) * Hp) ** 2 * 2 * np.pi * rho_p * d_p))
    return intensity, at_image, axis


def leaving(field: Rings, w_um, n_exit):
    """The power the metasurface sends into propagating waves (every order)."""
    a = field.edges[-1]
    d_p = 1 / (12 * a)
    rho = (np.arange(int(np.ceil(n_exit / w_um / d_p))) + 0.5) * d_p
    return float(np.sum(np.abs(field.spectrum(rho)) ** 2 * 2 * np.pi * rho * d_p))


def fwhm(radii, intensity):
    half = intensity[0] / 2
    k = int(np.argmax(intensity < half))
    if k == 0:
        return np.nan
    return 2 * np.interp(half, [intensity[k], intensity[k - 1]], [radii[k], radii[k - 1]])


def mtf(radii, intensity, total, nu_mm):
    """|OTF| at nu (cycles/mm) of a round PSF, normalized by `total`, the power over the plane."""
    nu = np.asarray(nu_mm) / 1000.0
    dr = radii[1] - radii[0]
    kernel = j0(2 * np.pi * nu[:, None] * radii[None, :]) * 2 * np.pi * radii[None, :] * dr
    return np.abs(kernel @ intensity) / total


def encircled(radii, intensity):
    dr = radii[1] - radii[0]
    return np.cumsum(intensity * 2 * np.pi * radii * dr)


# --- The lenses ------------------------------------------------------------------------------------

def other(channel: str) -> tuple:
    """The channel's input with the output polarization orthogonal to the design's."""
    cin, cout, _ = ms.parse_channel(channel)
    o = np.array([-np.conj(cout[1]), np.conj(cout[0])])   # orthogonal to cout
    return (cin, tuple(o), "other")


def amplitude_pair(L, atoms, w_nm, channel):
    """The atoms' amplitudes at normal incidence, design polarization and the other, scaled so the
    squares are powers."""
    ni, ne = ms.media(L, w_nm)
    j, ok = ms.jones(L, w_nm, atoms, 0.0, 0.0)
    if not ok.all():
        raise ValueError(f"{w_nm} nm or some atoms are outside the library")
    scale = np.sqrt(ne / ni)
    return np.stack([ms.channel_amplitude(j, ms.parse_channel(channel)) * scale,
                     ms.channel_amplitude(j, other(channel)) * scale])


def lenses():
    """(name, library, channel, design wavelength um, design phase phi(r_um), aperture radius um,
    atoms per ring function(centres_um), wavelengths um, layers(w_um))."""
    air = lambda w: [(1.0, 2000.0)]   # noqa: E731
    posts_phi = polynomial(PHASE, 500.0)
    out = []
    for name, lib, channel in (("posts", "tio2_300.csv", "y>y"), ("fins", "tio2_300_fins.csv", "x+iy>x-iy")):
        path = os.path.join(LIBS, lib)
        L = ms.cached_library(path)

        def atoms(c, path=path, channel=channel):
            choice = ms.cached_choice(path, 633.0, ms.parse_channel(channel)[2])
            return ms.atom_for(choice, posts_phi(c))
        out.append((name, L, channel, 0.633, posts_phi, 500.0, atoms, (0.633,), air))

    path = os.path.join(LIBS, "asi_stack_nir.csv")
    L = ms.cached_library(path)
    stack_phi = polynomial(three.design_phase(), three.RADIUS * 1000)
    n_ox = lambda w: float(np.ravel(three.oxide().n(w))[0])   # noqa: E731
    clad = lambda w: [(n_ox(w), three.CLADDING * 1000), (1.0, three.FOCUS * 1000)]   # noqa: E731
    targets = [(w * 1000, "y>y") for w in three.WAVELENGTHS]

    def three_atoms(c):
        choice = ms.cached_targets_choice(path, tuple((round(w, 6), ch) for w, ch in targets), 36)
        return ms.atom_for_targets(choice, [stack_phi(c) * three.DESIGN / w for w in three.WAVELENGTHS])

    def one_atoms(c):
        return ms.atom_for(ms.cached_choice(path, three.DESIGN * 1000, "y>y"), stack_phi(c))
    out.append(("three-color", L, "y>y", three.DESIGN, stack_phi, 500.0, three_atoms, three.WAVELENGTHS, clad))
    out.append(("850-only", L, "y>y", three.DESIGN, stack_phi, 500.0, one_atoms, three.WAVELENGTHS, clad))
    return out


def main() -> None:
    out_dir = os.path.abspath(sys.argv[1] if len(sys.argv) > 1 else "wave_focus")
    os.makedirs(out_dir, exist_ok=True)
    warnings.filterwarnings("ignore")
    radii = np.arange(0, R_IMAGE, 0.02)
    scan = np.arange(-FOCUS_SCAN, FOCUS_SCAN + 0.5, 1.0)
    nu = np.linspace(0, 1000, 401)

    print("On axis. Powers as shares of the power reaching the metasurface.")
    print(f"{'lens':12s} {'nm':>4s} {'transm.':>8s} {'at image':>9s} {'focus eff.':>11s} {'Strehl':>7s} "
          f"{'FWHM um':>8s} {'(perfect)':>9s} {'best focus um':>14s} {'Strehl there':>13s}   "
          f"MTF actual (perfect) at {', '.join(map(str, FREQUENCIES))} cycles/mm")
    for name, L, channel, design, phi, a, atoms, waves, layers in lenses():
        P = L.period / 1000.0
        edges = np.append(np.arange(0, a - 1e-9, P), a)
        centres = (edges[:-1] + edges[1:]) / 2
        q = atoms(centres)
        fine = np.linspace(0, a, 8 * edges.size)   # the perfect lens: finely sampled, lossless
        fine_c = (fine[:-1] + fine[1:]) / 2
        fig, axes = plt.subplots(len(waves), 3, figsize=(15, 4 * len(waves)), squeeze=False)
        for row, w in enumerate(waves):
            n_exit = float(ms.media(L, w * 1000)[1])
            field = Rings(edges, amplitude_pair(L, q, w * 1000, channel))
            # The perfect lens focusing at the image plane at w: the phase of the same optical path.
            perfect = Rings(fine, np.exp(1j * phi(fine_c) * design / w))
            P_in = np.pi * a ** 2
            I, at_img, axis = propagate(field, w, layers(w), radii, scan)
            I0, at_img0, axis0 = propagate(perfect, w, layers(w), radii, scan)
            transmitted = leaving(field, w, n_exit)
            f0 = fwhm(radii, I0)
            f = fwhm(radii, I)
            ee = encircled(radii, I)
            ee0 = encircled(radii, I0)
            iris = np.interp(1.5 * f0, radii, ee) / P_in
            strehl = I[0] / I0[0]
            best = int(np.argmax(axis))
            m = mtf(radii, I, at_img, nu)
            m0 = mtf(radii, I0, at_img0, nu)
            pick = lambda v: [np.interp(x, nu, v) for x in FREQUENCIES]   # noqa: E731
            mf, m0f = pick(m), pick(m0)
            print(f"{name:12s} {w * 1000:4.0f} {transmitted / P_in:8.3f} {at_img / P_in:9.3f} {iris:11.3f} "
                  f"{strehl:7.3f} {f:8.2f} {f0:9.2f} {scan[best]:14.0f} {axis[best] / axis0.max():13.3f}   "
                  + "  ".join(f"{x:.2f} ({y:.2f})" for x, y in zip(mf, m0f)), flush=True)

            ax = axes[row]
            ax[0].semilogy(radii, I0 / I0[0], "k--", label="perfect lens")
            ax[0].semilogy(radii, np.maximum(I / I0[0], 1e-7), label="atoms")
            ax[0].set_xlim(0, 15)
            ax[0].set_ylim(1e-6, 1.5)
            ax[0].set_xlabel("r (um)")
            ax[0].set_ylabel("intensity / perfect lens's peak")
            ax[0].set_title(f"{name}, {w * 1000:.0f} nm: PSF at the image plane")
            ax[1].plot(radii, ee0 / P_in, "k--", label="perfect lens")
            ax[1].plot(radii, ee / P_in, label="atoms")
            ax[1].axvline(1.5 * f0, color="gray", lw=0.8)
            ax[1].set_xlabel("r (um)")
            ax[1].set_ylabel("encircled power / power incident")
            ax[1].set_ylim(0, 1.05)
            ax[1].set_title("encircled energy (gray: the 3 FWHM iris)")
            ax[2].plot(nu, m0, "k--", label="perfect lens")
            ax[2].plot(nu, m, label="atoms, all the light")
            ax[2].plot(nu, m * at_img / max(ee[-1], 1e-30), ":", label=f"atoms, the light within {R_IMAGE:.0f} um")
            ax[2].set_xlabel("cycles/mm")
            ax[2].set_ylabel("MTF")
            ax[2].set_ylim(0, 1.05)
            ax[2].set_xlim(0, 800 if w < 0.7 else 650)
            ax[2].set_title("MTF (the halo's drop from 1 is below 5 cycles/mm)")
            for x in ax:
                x.grid(alpha=0.3)
                x.legend(fontsize=8)
        fig.tight_layout()
        path = os.path.join(out_dir, f"{name}_wave.png")
        fig.savefig(path, dpi=110)
        plt.close(fig)
        print(f"  wrote {path}", flush=True)


if __name__ == "__main__":
    main()
