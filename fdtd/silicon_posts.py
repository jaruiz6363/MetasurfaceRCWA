"""MEEP (FDTD, 3D) reference for the posts: the silicon_posts case of engine/tests/posts.cpp.

air / silicon-like posts (n 3.5), radius 120 nm, 400 nm tall, square lattice 500 nm / glass 1.5;
633 nm; normal incidence, E along x. Only the zero order propagates in air, so R is R(0,0); T is
the total over the orders transmitted into glass.

MEEP's subpixel averaging makes a lossless dielectric converge fast (about second order in the
grid step). The pulse stays clear of the frequencies where an order grazes (here the (1, 0) orders
in glass at 750 nm), which would otherwise never decay. R and T from flux planes, normalized by a
run without the posts and glass. The two mirror symmetries cut memory and time by four.

    wsl -d Ubuntu-22.04 -- bash -c "source ~/miniforge3/bin/activate emsim && cd /tmp && \
        mpirun -np 2 python /mnt/c/GIT/MetasurfaceRCWA/fdtd/silicon_posts.py 50 100 200"

Writes fdtd/results/silicon_posts_res<resolution>.csv.
"""
import os
import sys
import time

import meep as mp
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))

LAM = 0.633  # um
F0 = 1 / LAM
PERIOD = 0.5
RADIUS = 0.12
HEIGHT = 0.4
N_POST, N_GLASS = 3.5, 1.5
DPML = 0.5
SZ = 2 * DPML + 1.4
Z_SRC = -SZ / 2 + DPML + 0.1
Z_REFL = Z_SRC + 0.1
Z_POST = Z_REFL + 0.3           # bottom of the posts
Z_TRAN = Z_POST + HEIGHT + 0.3


def source_width():
    """A fifth of the distance from F0 to the nearest frequency at which an order grazes."""
    nearest = min(abs(np.hypot(m, n) / PERIOD / idx - F0)
                  for m in range(-3, 4) for n in range(-3, 4) if (m, n) != (0, 0) for idx in (1.0, N_GLASS))
    return nearest / 5


def run(res, with_posts):
    geometry = []
    if with_posts:
        geometry = [
            mp.Block(size=mp.Vector3(mp.inf, mp.inf, SZ / 2 - Z_POST - HEIGHT), material=mp.Medium(index=N_GLASS),
                     center=mp.Vector3(0, 0, (Z_POST + HEIGHT + SZ / 2) / 2)),
            mp.Cylinder(radius=RADIUS, height=HEIGHT, material=mp.Medium(index=N_POST),
                        center=mp.Vector3(0, 0, Z_POST + HEIGHT / 2)),
        ]
    source = mp.Source(mp.GaussianSource(F0, fwidth=source_width()), component=mp.Ex,
                       center=mp.Vector3(0, 0, Z_SRC), size=mp.Vector3(PERIOD, PERIOD, 0))
    sim = mp.Simulation(cell_size=mp.Vector3(PERIOD, PERIOD, SZ), resolution=res, geometry=geometry,
                        boundary_layers=[mp.PML(DPML, direction=mp.Z)], sources=[source],
                        k_point=mp.Vector3(),
                        # Ex along x: odd under the x mirror, even under the y mirror; a quarter of the cell
                        symmetries=[mp.Mirror(mp.X, phase=-1), mp.Mirror(mp.Y)])
    plane = lambda z: mp.FluxRegion(center=mp.Vector3(0, 0, z), size=mp.Vector3(PERIOD, PERIOD, 0))
    flux_r = sim.add_flux(F0, 0, 1, plane(Z_REFL))
    flux_t = sim.add_flux(F0, 0, 1, plane(Z_TRAN))
    sim.run(until_after_sources=mp.stop_when_dft_decayed(1e-8))
    fluxes = mp.get_fluxes(flux_r)[0], mp.get_fluxes(flux_t)[0]
    sim.reset_meep()
    return fluxes


def main():
    for res in [int(r) for r in sys.argv[1:]] or [50]:
        t0 = time.time()
        incident, _ = run(res, False)
        net_r, net_t = run(res, True)
        R, T = (incident - net_r) / incident, net_t / incident
        if mp.am_master():
            print(f"res {res}: R {R:.6f}  T {T:.6f}  R+T {R + T:.6f}  [{time.time() - t0:.0f} s]", flush=True)
            os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
            with open(os.path.join(HERE, "results", f"silicon_posts_res{res}.csv"), "w", newline="\n") as f:
                f.write(f"resolution,R,T\n{res},{R:.10f},{T:.10f}\n")


if __name__ == "__main__":
    mp.verbosity(0)
    main()
