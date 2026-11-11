"""Checks ms_library.py against metasurface.hpp, value by value, through engine/tools/msquery:
random lookups in each library (inside and outside its grids, every azimuth, so the folds and
mirrors), the media, the choice of atoms and the zone average; every atom's smallest feature,
and the choices under a limit on it (msquery feature=).

    python check_port.py [path to msquery] [more libraries .csv ...]

The default msquery is engine/build/Release/msquery(.exe); the example post, supercell and
stacked-post libraries are always checked. A library of three or more wavelengths also has its
choice for three targets checked. A fin or ellipse library is chosen for the geometric phase
(x+iy>x-iy), any other for y>y.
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
STACK = os.path.join(ROOT, "examples", "libraries", "asi_stack_nir.csv")
DESIGN = 633.0


def query(tool: str, lines: list[str], *args: str) -> list[str]:
    out = subprocess.run([tool, *args], input="\n".join(lines) + "\n", capture_output=True, text=True, check=True)
    return out.stdout.splitlines()


def as_jones(line: str):
    if line == "none":
        return None
    v = np.array([float(x) for x in line.split()])
    return v[0::2] + 1j * v[1::2]


def main() -> int:
    exe = "msquery.exe" if os.name == "nt" else "msquery"
    tool = os.path.join(ROOT, "engine", "build", "Release", exe)
    libraries = [POSTS, SUPERCELLS, STACK]
    for a in sys.argv[1:]:
        if a.endswith(".csv"):
            libraries.append(os.path.abspath(a))
        else:
            tool = a
    rng = np.random.default_rng(1)
    failures = 0

    def check(name: str, worst: float, tol: float) -> None:
        nonlocal failures
        ok = worst <= tol
        failures += not ok
        print(f"{'ok  ' if ok else 'FAIL'} {name}: worst difference {worst:.2e} (tolerance {tol:.0e})")

    def compare(want, got, ok):
        same_ok = all((want[i] is not None) == bool(ok[i]) for i in range(len(want)))
        worst = max((np.max(np.abs(got[i] - want[i])) for i in range(len(want)) if want[i] is not None), default=0.0)
        return worst if same_ok else np.inf

    for path in libraries:
        L = ms.load(path)
        name = os.path.basename(path)
        n = 400
        w = rng.choice(np.concatenate([L.wavelength, rng.uniform(L.wavelength[0] - 10, L.wavelength[-1] + 10, 6)]), n)
        # Each parameter mostly inside its grid, now and then a little outside; one of a single value
        # at that value.
        q = np.stack([np.full(n, g[0]) if g.size == 1 else rng.uniform(g[0] - 0.02 * (g[-1] - g[0]), g[-1] + 0.02 * (g[-1] - g[0]), n)
                      for g in L.params], axis=1)
        if L.supercell:
            q = rng.uniform(1 / 9, 1 / 2.5, (n, 1))
        t = rng.uniform(0, L.theta[-1] + 3, n) if L.theta.size > 1 else np.where(rng.uniform(size=n) < 0.9, 0.0, 1.0)
        p = rng.uniform(-400, 400, n)
        lines = [f"jones {path} {w[i]:.17g} {','.join(f'{x:.17g}' for x in q[i])} {t[i]:.17g} {p[i]:.17g}" for i in range(n)]
        want = [as_jones(s) for s in query(tool, lines)]
        got, ok = ms.jones(L, w, q, t, p)
        check(f"{name} ({L.atom}, {L.symmetry}): jones, {int(ok.sum())} of {n} inside the library", compare(want, got, ok), 1e-12)

        # The choice for three targets, the library's first three wavelengths, coarsely binned.
        if not L.supercell and L.wavelength.size >= 3:
            channel = "x+iy>x-iy" if L.atom in ("fin", "ellipse") else "y>y"
            targets = [(w, channel) for w in L.wavelength[:3]]
            spec = ",".join(f"{w:.17g}:{c}" for w, c in targets)
            bins = 12 if len(L.params) == 1 else 6
            want = np.array([float(x) for x in query(tool, [f"targets {path} {bins} {spec}"])[0].split()])
            got = ms.choose_targets(L, targets, bins)
            want = want.reshape(got.shape)
            differ = int(np.sum(np.any(got != want, axis=-1)))
            check(f"{name}: choice for {', '.join(f'{w:.0f}' for w, _ in targets)} nm, {differ} of {bins ** 3} cells differ",
                  float(np.max(np.abs(got - want))), 0.0)
            for k in (1, 2, 3):
                Z = ms.zone_average_targets(L, got, k)
                n = 30
                w = rng.choice(L.wavelength, n)
                t = rng.uniform(0, L.theta[-1], n)
                p = rng.uniform(-200, 200, n)
                lines = [f"targetzone {path} {bins} {spec} {k} {w[i]:.17g} {t[i]:.17g} {p[i]:.17g}" for i in range(n)]
                want_z = [as_jones(s) for s in query(tool, lines)]
                got_z, ok = ms.jones(Z, w, 0.0, t, p)
                check(f"{name}: design order of target {k} of 3, {int(ok.sum())} of {n} inside the library",
                      compare(want_z, got_z, ok), 1e-12)

        if L.supercell or DESIGN not in L.wavelength:
            continue

        channel = "x+iy>x-iy" if L.atom in ("fin", "ellipse") else "y>y"
        want = np.array([float(x) for x in query(tool, [f"choice {path} {DESIGN:.17g} {channel}"])[0].split()])
        got = ms.choose(L, DESIGN, channel)
        want = want.reshape(got.shape)
        differ = int(np.sum(np.any(got != want, axis=1)))
        check(f"{name}: choice of atoms for {channel}, {differ} of {got.shape[0]} bins differ", float(np.max(np.abs(got - want))), 0.0)

        Z = ms.zone_average(L, got)
        n = 200
        w = rng.choice(L.wavelength, n)
        t = rng.uniform(0, L.theta[-1], n)
        p = rng.uniform(-200, 200, n)
        lines = [f"zone {path} {DESIGN:.17g} {w[i]:.17g} {t[i]:.17g} {p[i]:.17g} {channel}" for i in range(n)]
        want = [as_jones(s) for s in query(tool, lines)]
        got, ok = ms.jones(Z, w, 0.0, t, p)
        check(f"{name}: zone average, {int(ok.sum())} of {n} inside the library", compare(want, got, ok), 1e-12)

        # The choice for two targets: the library's first wavelength and the design wavelength.
        other = L.wavelength[0] if L.wavelength[0] != DESIGN else L.wavelength[-1]
        if other == DESIGN:
            continue
        pair = f"{other:.17g} {channel} {DESIGN:.17g} {channel}"
        want = np.array([float(x) for x in query(tool, [f"pair {path} {pair}"])[0].split()])
        got = ms.choose_pair(L, (other, channel), (DESIGN, channel))
        want = want.reshape(got.shape)
        differ = int(np.sum(np.any(got != want, axis=2)))
        check(f"{name}: choice for {other:.0f} and {DESIGN:.0f} nm, {differ} of {got.shape[0] * got.shape[1]} pairs differ",
              float(np.max(np.abs(got - want))), 0.0)
        for k in (1, 2):
            Z = ms.zone_average_pair(L, got, k)
            n = 60
            w = rng.choice(L.wavelength, n)
            t = rng.uniform(0, L.theta[-1], n)
            p = rng.uniform(-200, 200, n)
            lines = [f"pairzone {path} {pair} {k} {w[i]:.17g} {t[i]:.17g} {p[i]:.17g}" for i in range(n)]
            want = [as_jones(s) for s in query(tool, lines)]
            got_z, ok = ms.jones(Z, w, 0.0, t, p)
            check(f"{name}: design order of target {k}, {int(ok.sum())} of {n} inside the library", compare(want, got_z, ok), 1e-12)

    # The smallest feature: random atoms of every kind, in both lattices.
    period = 300.0
    kinds = {
        "post": lambda: [rng.uniform(0, 149)], "hole": lambda: [rng.uniform(0, 149)],
        "ring": lambda: [rng.uniform(10, 149), rng.uniform(0, 0.95)], "stack": lambda: [rng.uniform(0, 149), rng.uniform(0, 149)],
        "square": lambda: [rng.uniform(10, 210)], "cross": lambda: (lambda l: [l, rng.uniform(5, l)])(rng.uniform(20, 210)),
        "fin": lambda: [rng.uniform(20, 200), rng.uniform(10, 100), rng.uniform(-180, 180)],
        "ellipse": lambda: [rng.uniform(10, 100), rng.uniform(10, 100), rng.uniform(-180, 180)],
    }
    worst = 0.0
    for atom, make in kinds.items():
        for lattice in ("square", "hexagonal"):
            qs = np.array([make() for _ in range(40)])
            lines = [f"feature {atom} {period:.17g} {lattice} {','.join(f'{x:.17g}' for x in q)}" for q in qs]
            want = np.array([float(s) for s in query(tool, lines)])
            got = ms.smallest_feature(atom, qs, period, lattice == "hexagonal")
            worst = max(worst, float(np.max(np.abs(got - want))))
    check(f"smallest feature, {len(kinds)} atoms x 2 lattices x 40", worst, 1e-9)

    # The choices under a limit on it: posts at 80 nm (one target and three), the stack at 100 nm
    # (three targets).
    for path, limit, one in ((POSTS, 80.0, True), (STACK, 100.0, False)):
        L = ms.load(path)
        name = os.path.basename(path)
        targets = [(w, "y>y") for w in L.wavelength[:3]]
        spec = ",".join(f"{w:.17g}:{c}" for w, c in targets)
        bins = 12 if len(L.params) == 1 else 6
        feature = f"feature={limit:g}"
        want = np.array([float(x) for x in query(tool, [f"targets {path} {bins} {spec}"], feature)[0].split()])
        got = ms.choose_targets(L, targets, bins, min_feature=limit)
        want = want.reshape(got.shape)
        least = float(np.min(ms.library_feature(L, got)))
        check(f"{name}: choice for three targets within {limit:g} nm (least feature {least:.1f} nm), "
              f"{int(np.sum(np.any(got != want, axis=-1)))} of {bins ** 3} cells differ",
              float(np.max(np.abs(got - want))) + (np.inf if least < limit - 1e-9 else 0.0), 0.0)
        if one:
            want = np.array([float(x) for x in query(tool, [f"choice {path} {DESIGN:.17g} y>y"], feature)[0].split()])
            got = ms.choose(L, DESIGN, min_feature=limit)
            want = want.reshape(got.shape)
            check(f"{name}: choice at {DESIGN:.0f} nm within {limit:g} nm, {int(np.sum(np.any(got != want, axis=1)))} of "
                  f"{got.shape[0]} bins differ", float(np.max(np.abs(got - want))), 0.0)
            Z = ms.zone_average(L, got)
            n = 60
            w, t, p = rng.choice(L.wavelength, n), rng.uniform(0, L.theta[-1], n), rng.uniform(-200, 200, n)
            lines = [f"zone {path} {DESIGN:.17g} {w[i]:.17g} {t[i]:.17g} {p[i]:.17g} y>y" for i in range(n)]
            want_z = [as_jones(s) for s in query(tool, lines, feature)]
            got_z, ok = ms.jones(Z, w, 0.0, t, p)
            check(f"{name}: zone average within {limit:g} nm", compare(want_z, got_z, ok), 1e-12)

    L = ms.load(POSTS)
    ws = rng.uniform(500, 720, 20)
    want = np.array([[float(x) for x in s.split()] for s in query(tool, [f"media {POSTS} {x:.17g}" for x in ws])])
    got = np.stack(ms.media(L, ws), axis=1)
    check("media", float(np.max(np.abs(got - want))), 1e-14)

    print("all passed" if failures == 0 else f"{failures} failed")
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
