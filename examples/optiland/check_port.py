"""Checks ms_library.py against metasurface.hpp, value by value, through engine/tools/msquery:
random lookups in the post and supercell libraries (inside and outside their grids, every
azimuth, so the folds and mirrors), the media, the choice of posts and the zone average.

    python check_port.py [path to msquery]   # default: engine/build/Release/msquery(.exe)
"""

from __future__ import annotations

import os
import subprocess
import sys

import numpy as np

import ms_library as ms

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, "..", ".."))
POSTS = os.path.join(ROOT, "examples", "libraries", "tio2_300.csv")
SUPERCELLS = os.path.join(ROOT, "examples", "libraries", "tio2_300_supercells.csv")
DESIGN = 633.0


def query(tool: str, lines: list[str]) -> list[str]:
    out = subprocess.run([tool], input="\n".join(lines) + "\n", capture_output=True, text=True, check=True)
    return out.stdout.splitlines()


def as_jones(line: str):
    if line == "none":
        return None
    v = np.array([float(x) for x in line.split()])
    return v[0::2] + 1j * v[1::2]


def main() -> int:
    exe = "msquery.exe" if os.name == "nt" else "msquery"
    tool = sys.argv[1] if len(sys.argv) > 1 else os.path.join(ROOT, "engine", "build", "Release", exe)
    rng = np.random.default_rng(1)
    failures = 0

    def check(name: str, worst: float, tol: float) -> None:
        nonlocal failures
        ok = worst <= tol
        failures += not ok
        print(f"{'ok  ' if ok else 'FAIL'} {name}: worst difference {worst:.2e} (tolerance {tol:.0e})")

    for path, radii in ((POSTS, (20.0, 140.0)), (SUPERCELLS, (1 / 9, 1 / 2.5))):
        L = ms.load(path)
        n = 400
        w = rng.choice(np.concatenate([L.wavelength, rng.uniform(520, 710, 6)]), n)
        r = rng.uniform(*radii, n)
        t = rng.uniform(0, L.theta[-1] + 3, n)
        p = rng.uniform(-400, 400, n)
        lines = [f"jones {path} {w[i]:.17g} {r[i]:.17g} {t[i]:.17g} {p[i]:.17g}" for i in range(n)]
        want = [as_jones(s) for s in query(tool, lines)]
        got, ok = ms.jones(L, w, r, t, p)
        same_ok = all((want[i] is not None) == bool(ok[i]) for i in range(n))
        worst = max((np.max(np.abs(got[i] - want[i])) for i in range(n) if want[i] is not None), default=0.0)
        name = os.path.basename(path)
        check(f"{name}: jones, {int(ok.sum())} of {n} inside the library", worst if same_ok else np.inf, 1e-12)

    L = ms.load(POSTS)
    ws = rng.uniform(500, 720, 20)
    want = np.array([[float(x) for x in s.split()] for s in query(tool, [f"media {POSTS} {x:.17g}" for x in ws])])
    got = np.stack(ms.media(L, ws), axis=1)
    check("media", float(np.max(np.abs(got - want))), 1e-14)

    want = np.array([float(x) for x in query(tool, [f"choice {POSTS} {DESIGN:.17g}"])[0].split()])
    got = ms.choose(L, DESIGN)
    check(f"choice of posts: {int(np.sum(got != want))} of {got.size} bins differ", float(np.max(np.abs(got - want))), 0.0)

    Z = ms.zone_average(L, got)
    n = 200
    w = rng.choice(L.wavelength, n)
    t = rng.uniform(0, L.theta[-1], n)
    p = rng.uniform(-200, 200, n)
    lines = [f"zone {POSTS} {DESIGN:.17g} {w[i]:.17g} {t[i]:.17g} {p[i]:.17g}" for i in range(n)]
    want = [as_jones(s) for s in query(tool, lines)]
    got, ok = ms.jones(Z, w, 0.0, t, p)
    same_ok = all((want[i] is not None) == bool(ok[i]) for i in range(n))
    worst = max((np.max(np.abs(got[i] - want[i])) for i in range(n) if want[i] is not None), default=0.0)
    check(f"zone average, {int(ok.sum())} of {n} inside the library", worst if same_ok else np.inf, 1e-12)

    print("all passed" if failures == 0 else f"{failures} failed")
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
