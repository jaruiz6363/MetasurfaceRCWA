"""MEEP (FDTD, 3D) reference for the post library: the complex zero-order transmission of a square
lattice of round posts against their radius, the case of engine/tools/library.cpp's defaults.

glass 1.46 / TiO2-like posts (n 2.4), 600 nm tall, square lattice 400 nm / air; 633 nm; normal
incidence from the glass, E along y. Only the zero order propagates, in both media.

For each radius the mean of the DFT Ey over a plane in air is the zero order's field there; its
ratio to the same with no post (radius 0) is t(r) / t(0), whose phase is the library's phase and
does not depend on where the plane is. T is from a flux plane, normalized by a run in glass only.
The x and y mirrors cut the cell to a quarter (Ey: even in x, odd in y as a vector field).

    wsl -d Ubuntu-22.04 -- bash -c "source ~/miniforge3/bin/activate emsim && cd /tmp && \
        mpirun -np 2 python /mnt/c/GIT/MetasurfaceRCWA/fdtd/post_phase.py 50 100"

Writes fdtd/results/post_phase_res<resolution>.csv.
"""
import os
import sys
import time

import meep as mp
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))

LAM = 0.633  # um
F0 = 1 / LAM
PERIOD = 0.4
HEIGHT = 0.6
N_POST, N_GLASS = 2.4, 1.46
RADII = [0.0, 0.02, 0.04, 0.06, 0.08, 0.10, 0.12, 0.14, 0.16, 0.18]
DPML = 0.5
SZ = 2 * DPML + 1.8
Z_SRC = -SZ / 2 + DPML + 0.1
Z_POST = Z_SRC + 0.5            # bottom of the posts, the top of the glass
Z_TRAN = Z_POST + HEIGHT + 0.4  # in air


def source_width():
    """A fifth of the distance from F0 to the nearest frequency at which an order grazes."""
    nearest = min(abs(np.hypot(m, n) / PERIOD / idx - F0)
                  for m in range(-3, 4) for n in range(-3, 4) if (m, n) != (0, 0) for idx in (1.0, N_GLASS))
    return nearest / 5


def run(res, radius, glass_only=False):
    """(flux, mean Ey) at the transmission plane."""
    glass = mp.Medium(index=N_GLASS)
    if glass_only:
        geometry = [mp.Block(size=mp.Vector3(mp.inf, mp.inf, mp.inf), material=glass)]
    else:
        geometry = [mp.Block(size=mp.Vector3(mp.inf, mp.inf, Z_POST + SZ / 2), material=glass,
                             center=mp.Vector3(0, 0, (Z_POST - SZ / 2) / 2))]
        if radius > 0:
            geometry.append(mp.Cylinder(radius=radius, height=HEIGHT, material=mp.Medium(index=N_POST),
                                        center=mp.Vector3(0, 0, Z_POST + HEIGHT / 2)))
    source = mp.Source(mp.GaussianSource(F0, fwidth=source_width()), component=mp.Ey,
                       center=mp.Vector3(0, 0, Z_SRC), size=mp.Vector3(PERIOD, PERIOD, 0))
    sim = mp.Simulation(cell_size=mp.Vector3(PERIOD, PERIOD, SZ), resolution=res, geometry=geometry,
                        boundary_layers=[mp.PML(DPML, direction=mp.Z)], sources=[source],
                        k_point=mp.Vector3(), symmetries=[mp.Mirror(mp.X), mp.Mirror(mp.Y, phase=-1)])
    plane = mp.Volume(center=mp.Vector3(0, 0, Z_TRAN), size=mp.Vector3(PERIOD, PERIOD, 0))
    flux = sim.add_flux(F0, 0, 1, mp.FluxRegion(volume=plane))
    dft = sim.add_dft_fields([mp.Ey], F0, 0, 1, where=plane)
    sim.run(until_after_sources=mp.stop_when_dft_decayed(1e-8))
    ey = sim.get_dft_array(dft, mp.Ey, 0)
    _, _, _, w = sim.get_array_metadata(dft_cell=dft)
    w = np.asarray(w).reshape(np.shape(ey))
    mean = np.sum(w * ey) / np.sum(w)
    f = mp.get_fluxes(flux)[0]
    sim.reset_meep()
    return f, mean


def main():
    for res in [int(r) for r in sys.argv[1:]] or [50]:
        t0 = time.time()
        incident, _ = run(res, 0.0, glass_only=True)
        rows = []
        for r in RADII:
            f, ey = run(res, r)
            rows.append((r, f / incident, ey))
        ref = rows[0][2]
        if mp.am_master():
            os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
            path = os.path.join(HERE, "results", f"post_phase_res{res}.csv")
            with open(path, "w", newline="\n") as out:
                out.write("radius_nm,T,amplitude_ratio,phase_deg\n")
                phase_prev = 0.0
                for r, T, ey in rows:
                    ph = np.degrees(np.angle(ey / ref))
                    ph += 360 * np.round((phase_prev - ph) / 360)  # unwrap along the radius
                    phase_prev = ph
                    out.write(f"{r * 1000:g},{T:.8f},{abs(ey / ref):.8f},{ph:.4f}\n")
                    print(f"res {res}  r {r * 1000:3.0f} nm  T {T:.6f}  phase {ph:9.3f} deg", flush=True)
            print(f"res {res}: {time.time() - t0:.0f} s", flush=True)


if __name__ == "__main__":
    mp.verbosity(0)
    main()
