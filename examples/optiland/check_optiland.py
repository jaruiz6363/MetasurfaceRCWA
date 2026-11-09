"""Checks the Optiland metasurface surface (ms_optiland.py) against references that share none of
its frame code: Optiland's own phase surface, and the RCWA engine solved at each ray's own angles
by engine/tools/library and engine/tools/supercell (their raw output, in the engine's s and p).

  1. The deflection and the path are those of Optiland's phase surface with the same phase.
  2. One post (period 400 nm, 600 nm tall, n 2.4, glass 1.46 to air), at the vertex where nothing
     deflects: for s and p in, at theta 0, 10 and 20 degrees in the glass and at azimuths inside
     the library's 0-45 and outside it (folded by the lattice's turns and mirrors), the field after
     the surface in a polarized trace is the engine's zero order solved at that very azimuth; in an
     unpolarized trace the ray keeps the engine's transmitted power.
  3. Supercells, a skew ray: where the zone is 3 posts wide, a ray 10 degrees from the normal and
     +-60 degrees from the grating vector leaves along the grating's order (1, 0) with that
     order's field, averaged over the zone's phase, solved at that very azimuth.

    python check_optiland.py [engine build folder]   # default: engine/build/Release
"""

from __future__ import annotations

import os
import subprocess
import sys
import tempfile

import numpy as np
from optiland import optic
from optiland.materials import IdealMaterial
from optiland.phase import RadialPhaseProfile
from optiland.rays import PolarizedRays, RealRays

from ms_optiland import add_metasurface

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, "..", ".."))
N_GLASS, LAMBDA_NM = 1.46, 633.0
CELL = ["period=400", "height=600", "post=2.4", f"substrate={N_GLASS}", "top=1", f"wavelengths={LAMBDA_NM:g}"]

failures = 0
checks = 0


def check(ok: bool, what: str, value: float) -> None:
    global failures, checks
    checks += 1
    failures += not ok
    if not ok:
        print(f"FAIL {what}: {value:.3e}")


def run(tool: str, args: list[str], cwd: str) -> None:
    subprocess.run([tool] + args, cwd=cwd, check=True, capture_output=True, text=True)


def raw_rows(path: str) -> dict:
    """The rows of a tool's file by (theta, phi): the Jones matrix t_ss, t_sp, t_ps, t_pp and the
    power columns, as written (the engine's s and p)."""
    rows = {}
    with open(path, encoding="utf-8") as f:
        lines = [s for s in f.read().splitlines() if s and not s.startswith("#")]
    for line in lines[1:]:
        v = [float(x) for x in line.split(",")]
        rows[(v[2], v[3])] = (np.array(v[6::2]) + 1j * np.array(v[7::2]), v[4], v[5])
    return rows


def unit(v):
    return np.asarray(v, float) / np.linalg.norm(v)


def bench(library: str, mode: str, a1: float, phase_only: bool = False):
    """Glass, then the surface, then air: the surface (index 2), with phase a1 rho^2, rho = r / 1 mm."""
    o = optic.Optic()
    o.surfaces.add(index=0, thickness=np.inf)
    o.surfaces.add(index=1, thickness=1.0, material=IdealMaterial(n=N_GLASS))
    if phase_only:
        o.surfaces.add(index=2, thickness=1.0, material=IdealMaterial(n=1.0), phase_profile=RadialPhaseProfile([a1]))
    else:
        add_metasurface(o, library, LAMBDA_NM / 1000, [a1], 1.0, mode=mode, index=2, thickness=1.0,
                        material=IdealMaterial(n=1.0))
    o.surfaces.add(index=3)
    return o.surfaces[2]


def through(surface, kind, x, y, d):
    """Rays at (x, y, 0) along the unit directions d (one per row), through the surface."""
    n = len(x)
    rays = kind(np.array(x, float), np.array(y, float), np.zeros(n), d[:, 0].copy(), d[:, 1].copy(),
                d[:, 2].copy(), np.ones(n), np.full(n, LAMBDA_NM / 1000))
    return surface.interaction_model.interact_real_rays(rays)


def main() -> int:
    build = sys.argv[1] if len(sys.argv) > 1 else os.path.join(ROOT, "engine", "build", "Release")
    exe = ".exe" if os.name == "nt" else ""
    library, supercell = os.path.join(build, "library" + exe), os.path.join(build, "supercell" + exe)
    work = tempfile.mkdtemp(prefix="ms_optiland_")

    # 1. The deflection and the path, against Optiland's phase surface.
    run(library, CELL + ["radii=0:180:10", "thetas=0", "phis=0", "orders=3", "out=radii.csv"], work)
    radii = os.path.join(work, "radii.csv")
    rng = np.random.default_rng(2)
    n = 200
    x, y = rng.uniform(-0.4, 0.4, n), rng.uniform(-0.4, 0.4, n)
    d = np.array([unit(v) for v in np.column_stack([rng.uniform(-0.15, 0.15, (n, 2)), np.ones(n)])])
    ours = through(bench(radii, "sampled", -2000), RealRays, x, y, d)
    theirs = through(bench(radii, "sampled", -2000, phase_only=True), RealRays, x, y, d)
    worst = max(float(np.max(np.abs(np.asarray(getattr(ours, a)) - np.asarray(getattr(theirs, a))))) for a in "LMN")
    check(worst < 1e-15, "phase only: the direction is Optiland's phase surface's", worst)
    worst = float(np.max(np.abs(np.asarray(ours.opd) - np.asarray(theirs.opd))))
    check(worst < 1e-15, "phase only: the path is Optiland's phase surface's", worst)
    print(f"1. deflection and path: {n} rays as Optiland's phase surface")

    # 2. One post, against the engine at each ray's own azimuth.
    thetas, phis = [0.0, 10.0, 20.0], [0.0, 15.0, 30.0, 45.0, 75.0, 105.0, -15.0, 195.0]
    run(library, CELL + ["radii=120:120:1", "thetas=0,10,20", "phis=0,15,30,45", "orders=5", "out=post.csv"], work)
    run(library, CELL + ["radii=120:120:1", "thetas=0,10,20", "phis=" + ",".join(f"{p:g}" for p in phis), "orders=5",
                         "out=post_ref.csv"], work)
    ref = raw_rows(os.path.join(work, "post_ref.csv"))
    surface = bench(os.path.join(work, "post.csv"), "local", 0.0)
    worst_field = worst_dir = worst_T = 0.0
    for th in thetas:
        for ph in phis:
            if th == 0 and ph != 0:
                continue
            t, p = np.radians(th), np.radians(ph)
            d = np.array([np.sin(t) * np.cos(p), np.sin(t) * np.sin(p), np.cos(t)])
            s = np.array([0.0, 1.0, 0.0]) if th == 0 else unit(np.cross([0, 0, 1], d))
            pin = np.cross(d, s)
            st = N_GLASS * np.sin(t)
            dt = np.array([st * np.cos(p), st * np.sin(p), np.sqrt(1 - st * st)])
            pt = np.cross(dt, s)
            J, T_s, T_p = ref[(th, ph)]
            rays = through(surface, PolarizedRays, [0.0, 0.0], [0.0, 0.0], np.array([d, d]))
            P = np.asarray(rays.p)[0]
            for e_in, want in ((s, J[0] * s + J[2] * pt), (pin, J[1] * s + J[3] * pt)):
                worst_field = max(worst_field, float(np.max(np.abs(P @ e_in - want))))
            out = np.array([float(np.asarray(rays.L)[0]), float(np.asarray(rays.M)[0]), float(np.asarray(rays.N)[0])])
            worst_dir = max(worst_dir, float(np.max(np.abs(out - dt))))
            rays = through(surface, RealRays, [0.0], [0.0], np.array([d]))
            worst_T = max(worst_T, abs(float(np.asarray(rays.i)[0]) - 0.5 * (T_s + T_p)))
    check(worst_field < 1e-9, "one post: the field is the engine's zero order at the ray's azimuth", worst_field)
    check(worst_dir < 1e-14, "one post: the direction is the refracted ray's", worst_dir)
    check(worst_T < 1e-9, "one post: unpolarized, the ray keeps the engine's transmitted power", worst_T)
    print(f"2. one post: field {worst_field:.1e}, direction {worst_dir:.1e}, power {worst_T:.1e} from the engine's,"
          f" at {len(thetas) * len(phis) - len(phis) + 1} angles")

    # 3. Supercells, a skew ray, against the engine's order (1, 0) at the ray's own azimuth.
    a, a1 = 400.0, -2000.0
    run(supercell, ["library=radii.csv", f"design={LAMBDA_NM:g}", "posts=3,4", "phases=2", "thetas=0,10",
                    "phis=0,60,180", "orders=3", "out=radii_supercells.csv"], work)
    run(supercell, ["library=radii.csv", f"design={LAMBDA_NM:g}", "posts=3", "phases=2", "thetas=10",
                    "phis=60,-60", "orders=3", "out=skew_ref.csv"], work)
    ref = raw_rows(os.path.join(work, "skew_ref.csv"))
    surface = bench(radii, "supercell", a1)
    # At (0, h) the phase gradient, the grating's +x, points along -y; its y (z x x_g) is +x.
    h = 2 * np.pi / (2 * abs(a1) * 3 * a * 1e-6)
    xg, yg = np.array([0.0, -1.0, 0.0]), np.array([1.0, 0.0, 0.0])
    worst_field = worst_dir = 0.0
    for deg in (60.0, -60.0):
        t, p = np.radians(10.0), np.radians(deg)
        d = np.sin(t) * (np.cos(p) * xg + np.sin(p) * yg) + np.cos(t) * np.array([0, 0, 1.0])
        s = unit(np.cross([0, 0, 1], d))
        pin = np.cross(d, s)
        kx, ky = N_GLASS * np.sin(t) * np.cos(p) + LAMBDA_NM / (3 * a), N_GLASS * np.sin(t) * np.sin(p)
        dk = kx * xg + ky * yg + np.sqrt(1 - kx * kx - ky * ky) * np.array([0, 0, 1.0])
        s1 = unit(np.cross([0, 0, 1], dk))
        p1 = np.cross(dk, s1)
        st = N_GLASS * np.sin(t)
        flux = np.sqrt(dk[2] / np.sqrt(1 - st * st))   # referred to the refracted zero order
        C = ref[(10.0, deg)][0]
        rays = through(surface, PolarizedRays, [0.0, 0.0], [h, h], np.array([d, d]))
        P = np.asarray(rays.p)[0]
        for e_in, want in ((s, flux * (C[0] * s1 + C[2] * p1)), (pin, flux * (C[1] * s1 + C[3] * p1))):
            worst_field = max(worst_field, float(np.max(np.abs(P @ e_in - want))))
        out = np.array([float(np.asarray(rays.L)[0]), float(np.asarray(rays.M)[0]), float(np.asarray(rays.N)[0])])
        worst_dir = max(worst_dir, float(np.max(np.abs(out - dk))))
    check(worst_dir < 1e-12, "supercells, skew ray: the direction of order (1, 0)", worst_dir)
    check(worst_field < 1e-9, "supercells, skew ray: the field of the engine's order (1, 0)", worst_field)
    print(f"3. supercells, skew ray at +-60 degrees: field {worst_field:.1e}, direction {worst_dir:.1e} from the engine's")

    print(f"{checks} checks, {failures} failures")
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
