"""MEEP (FDTD) reference for the metal grating of the grating check (engine/tests/grating.cpp,
case metal_lamellar), which S4 cannot converge in TM.

air / gold-like ridges, eps = (0.18 + 3.0i)^2, 40% filled (x from 0.3 to 0.7 of the period), 100 nm
thick / glass 1.5; period 500 nm; 633 nm; theta 0, 20 and 50 degrees in the plane of incidence;
TE (E along the ridges, Ez here) and TM (H along the ridges, Hz).

The metal is a Drude medium fitted to eps exactly at 633 nm. The cell is periodic in x (Bloch phase
for oblique incidence) and stacked in y, with PML above and below. Each diffraction order's
efficiency comes from the Fourier series of the DFT field on a line in air (scattered field: the
run minus a run without the grating) and on a line in glass:

    TE: power of order m ~ |Ez_m|^2 Re(ky_m),   TM: ~ |Hz_m|^2 Re(ky_m / eps)

normalized by the incident wave. Their sums are checked against MEEP's own flux monitors.

    wsl -d Ubuntu-22.04 -- bash -c "source ~/miniforge3/bin/activate emsim && cd /tmp && \
        mpirun -np 8 python /mnt/c/GIT/MetasurfaceRCWA/fdtd/metal_lamellar.py 200 400 800"

Writes fdtd/results/metal_lamellar_res<resolution>.csv: resolution (pixels per um), theta, pol, side (R/T), order,
efficiency; and, per run, the flux R and T as order "flux".
"""
import os
import sys
import time

import meep as mp
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))

LAM = 0.633            # um (MEEP unit of length: 1 um)
F0 = 1 / LAM
PERIOD = 0.5
X0, X1 = 0.3, 0.7      # ridge, fractions of the period
THICK = 0.1
EPS_METAL = (0.18 + 3.0j) ** 2
N_GLASS = 1.5
DPML = 0.6
# y layout, from the bottom (incident side): PML, source, reflection line, gap, ridge, gap,
# transmission line, PML. Every position is a whole number of pixels at 200, 400 and 800 per um.
SY = 2 * DPML + 1.4
Y_SRC = -SY / 2 + DPML + 0.1
Y_REFL = Y_SRC + 0.1
Y_RIDGE = Y_REFL + 0.5          # bottom of the ridge
Y_TRAN = Y_RIDGE + THICK + 0.5


def drude(eps, f):
    """A Drude medium (eps_inf 1) with permittivity eps at frequency f.

    MEEP: chi = sigma fn^2 / (-f^2 - i f gamma); with fn = 1, -1/chi = (f^2 + i f gamma) / sigma.
    """
    w = -1 / (eps - 1)
    sigma = f ** 2 / w.real
    gamma = w.imag * sigma / f
    return mp.Medium(epsilon=1, E_susceptibilities=[mp.DrudeSusceptibility(frequency=1, gamma=gamma, sigma=sigma)])


METAL = drude(EPS_METAL, F0)
GLASS = mp.Medium(index=N_GLASS)


def source_width(kx):
    """Pulse bandwidth that stays clear of every grazing order (Rayleigh anomaly).

    The Bloch phase kx is fixed, so at the frequency where an order m grazes a medium,
    |kx + m / period| = n f, the source would launch a wave running along the grating that never
    reaches the PML and spoils the field recorded at F0. The pulse's spectrum must be negligible
    there: its width is a fifth of the distance to the nearest such frequency.
    """
    nearest = min(abs(abs(kx + m / PERIOD) / n - F0) for m in range(-4, 5) for n in (1.0, N_GLASS))
    return nearest / 5


def run(res, theta, pol, with_grating):
    kx = F0 * np.sin(np.radians(theta))          # incident medium is air
    comp = mp.Ez if pol == "TE" else mp.Hz
    geometry = []
    if with_grating:
        geometry = [
            mp.Block(size=mp.Vector3(mp.inf, SY / 2 - Y_RIDGE - THICK), material=GLASS,
                     center=mp.Vector3(0, (Y_RIDGE + THICK + SY / 2) / 2)),
            mp.Block(size=mp.Vector3((X1 - X0) * PERIOD, THICK), material=METAL,
                     center=mp.Vector3(((X0 + X1) / 2 - 0.5) * PERIOD, Y_RIDGE + THICK / 2)),
        ]
    source = mp.Source(mp.GaussianSource(F0, fwidth=source_width(kx)), component=comp,
                       center=mp.Vector3(0, Y_SRC), size=mp.Vector3(PERIOD, 0),
                       amp_func=lambda p: np.exp(2j * np.pi * kx * p.x))
    sim = mp.Simulation(cell_size=mp.Vector3(PERIOD, SY), resolution=res, geometry=geometry,
                        boundary_layers=[mp.PML(DPML, direction=mp.Y)], sources=[source],
                        k_point=mp.Vector3(kx, 0), force_complex_fields=True)
    line = lambda y: dict(center=mp.Vector3(0, y), size=mp.Vector3(PERIOD, 0))
    flux_r = sim.add_flux(F0, 0, 1, mp.FluxRegion(**line(Y_REFL)))
    flux_t = sim.add_flux(F0, 0, 1, mp.FluxRegion(**line(Y_TRAN)))
    dft_r = sim.add_dft_fields([comp], F0, 0, 1, **line(Y_REFL))
    dft_t = sim.add_dft_fields([comp], F0, 0, 1, **line(Y_TRAN))
    sim.run(until_after_sources=mp.stop_when_dft_decayed(1e-8))
    meta = sim.get_array_metadata(dft_cell=dft_r)
    x, w = np.asarray(meta[0]), np.asarray(meta[3]).ravel()   # points and integration weights
    fields = (sim.get_dft_array(dft_r, comp, 0), sim.get_dft_array(dft_t, comp, 0))
    fluxes = (mp.get_fluxes(flux_r)[0], mp.get_fluxes(flux_t)[0])
    sim.reset_meep()
    return (x, w), fields, fluxes


def orders(line, field, kx, eps, pol, M=6):
    """Power of each propagating order in a field sampled on a line, up to a common factor."""
    x, w = line
    out = {}
    for m in range(-M, M + 1):
        kxm = kx + m / PERIOD
        ky2 = eps * F0 ** 2 - kxm ** 2
        if ky2 <= 0:
            continue
        c = np.sum(w * field * np.exp(-2j * np.pi * kxm * x)) / np.sum(w)
        ky = np.sqrt(ky2)
        out[m] = abs(c) ** 2 * (ky if pol == "TE" else ky / eps)
    return out


def main():
    resolutions = [int(r) for r in sys.argv[1:]] or [200]
    for res in resolutions:
        rows = []
        for theta in (0, 20, 50):
            for pol in ("TE", "TM"):
                t0 = time.time()
                kx = F0 * np.sin(np.radians(theta))
                line, (inc_r, _), (inc_flux, _) = run(res, theta, pol, False)
                _, (full_r, full_t), (flux_r, flux_t) = run(res, theta, pol, True)
                incident = orders(line, inc_r, kx, 1.0, pol)[0]
                R = {m: p / incident for m, p in orders(line, full_r - inc_r, kx, 1.0, pol).items()}
                T = {m: p / incident for m, p in orders(line, full_t, kx, N_GLASS ** 2, pol).items()}
                # The flux line in air sees the incident and reflected waves: R = incident - net.
                fR, fT = (inc_flux - flux_r) / inc_flux, flux_t / inc_flux
                if mp.am_master():
                    print(f"res {res} theta {theta:2d} {pol}: R {sum(R.values()):.6f} (flux {fR:.6f})  "
                          f"T {sum(T.values()):.6f} (flux {fT:.6f})  "
                          + "  ".join(f"R{m:+d} {v:.6f}" for m, v in R.items()) + "  "
                          + "  ".join(f"T{m:+d} {v:.6f}" for m, v in T.items())
                          + f"  [{time.time() - t0:.0f} s]", flush=True)
                rows += [f"{res},{theta},{pol},R,{m},{v:.10f}" for m, v in R.items()]
                rows += [f"{res},{theta},{pol},T,{m},{v:.10f}" for m, v in T.items()]
                rows += [f"{res},{theta},{pol},R,flux,{fR:.10f}", f"{res},{theta},{pol},T,flux,{fT:.10f}"]
        if mp.am_master():
            os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
            name = f"metal_lamellar_res{res}.csv"
            with open(os.path.join(HERE, "results", name), "w", newline="\n") as f:
                f.write("resolution,theta,pol,side,order,efficiency\n" + "\n".join(rows) + "\n")
            print(f"wrote fdtd/results/{name}", flush=True)


if __name__ == "__main__":
    mp.verbosity(0)
    main()
