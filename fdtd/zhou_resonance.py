"""MEEP (FDTD, 3D) on the resonance of Zhou et al.'s posts near 1180 nm, where the engine's two
factorization rules disagree (docs/CHECKS.md, check 10).

Amorphous silicon posts (n 3.547, no dispersion), 750 nm tall, radius 210 nm, square lattice 600 nm,
in PDMS (1.4) on both sides; normal incidence, E along y. One broadband pulse gives the spectrum
1140-1220 nm; only the zero order propagates there (the first order appears below 840 nm).

T is from a flux plane past the posts, normalized by a run in PDMS only. The mean of the DFT Ey on
that plane, divided by the same in PDMS only, is t(posts) / t(PDMS 750 nm): the engine's zero-order
t divided by exp(i k 1.4 * 750 nm). The x and y mirrors cut the cell to a quarter.

    wsl -d Ubuntu-22.04 -- bash -c "source ~/miniforge3/bin/activate emsim && cd /tmp && \
        mpirun -np 2 python /mnt/c/GIT/MetasurfaceRCWA/fdtd/zhou_resonance.py 40 60 80"

Writes fdtd/results/zhou_resonance_res<resolution>.csv.
"""
import os
import sys
import time

import meep as mp
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))

PERIOD = 0.6  # um
HEIGHT = 0.75
RADIUS = 0.21
N_POST, N_PDMS = 3.547, 1.4
LAMBDAS = np.arange(1.140, 1.2201, 0.0005)
FREQS = 1 / LAMBDAS
F0 = 0.5 * (FREQS.min() + FREQS.max())
DF = 2.5 * (FREQS.max() - FREQS.min())
DPML = 1.0
GAP = 0.8                       # source to posts, posts to the flux plane
SZ = 2 * DPML + 0.2 + GAP + HEIGHT + GAP + 0.2
Z_SRC = -SZ / 2 + DPML + 0.1
Z_POST = Z_SRC + GAP            # bottom of the posts
Z_TRAN = Z_POST + HEIGHT + GAP


def run(res, posts):
    """(flux, mean Ey) at the transmission plane, per frequency."""
    geometry = []
    if posts:
        geometry.append(mp.Cylinder(radius=RADIUS, height=HEIGHT, material=mp.Medium(index=N_POST),
                                    center=mp.Vector3(0, 0, Z_POST + HEIGHT / 2)))
    source = mp.Source(mp.GaussianSource(F0, fwidth=DF), component=mp.Ey,
                       center=mp.Vector3(0, 0, Z_SRC), size=mp.Vector3(PERIOD, PERIOD, 0))
    sim = mp.Simulation(cell_size=mp.Vector3(PERIOD, PERIOD, SZ), resolution=res, geometry=geometry,
                        default_material=mp.Medium(index=N_PDMS),
                        boundary_layers=[mp.PML(DPML, direction=mp.Z)], sources=[source],
                        k_point=mp.Vector3(), symmetries=[mp.Mirror(mp.X), mp.Mirror(mp.Y, phase=-1)])
    plane = mp.Volume(center=mp.Vector3(0, 0, Z_TRAN), size=mp.Vector3(PERIOD, PERIOD, 0))
    flux = sim.add_flux(FREQS, mp.FluxRegion(volume=plane))
    dft = sim.add_dft_fields([mp.Ey], FREQS, where=plane)
    sim.run(until_after_sources=mp.stop_when_dft_decayed(1e-8))
    _, _, _, w = sim.get_array_metadata(dft_cell=dft)
    means = []
    for i in range(len(FREQS)):
        ey = sim.get_dft_array(dft, mp.Ey, i)
        wi = np.asarray(w).reshape(np.shape(ey))
        means.append(np.sum(wi * ey) / np.sum(wi))
    f = np.array(mp.get_fluxes(flux))
    sim.reset_meep()
    return f, np.array(means)


def main():
    for res in [int(r) for r in sys.argv[1:]] or [40]:
        t0 = time.time()
        f0, e0 = run(res, False)
        f1, e1 = run(res, True)
        if mp.am_master():
            os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
            path = os.path.join(HERE, "results", f"zhou_resonance_res{res}.csv")
            with open(path, "w", newline="\n") as out:
                out.write("wavelength_nm,T,t_re,t_im\n")
                for lam, a, b, ea, eb in zip(LAMBDAS, f0, f1, e0, e1):
                    t = eb / ea
                    out.write(f"{lam * 1000:.1f},{b / a:.8f},{t.real:.8f},{t.imag:.8f}\n")
            print(f"res {res}: {time.time() - t0:.0f} s, written {path}", flush=True)


if __name__ == "__main__":
    mp.verbosity(0)
    main()
