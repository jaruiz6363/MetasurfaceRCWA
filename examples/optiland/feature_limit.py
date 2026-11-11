"""What a fabrication limit costs: the design order's efficiency when the choice of atoms may use
only atoms whose smallest feature (narrowest post, hole or gap to a neighbor) is at least a given
size (ms_library.smallest_feature, docs/METASURFACE.md).

- TiO2 posts 700 nm tall on a 300 nm lattice (examples/libraries/tio2_300.csv), chosen at 633 nm:
  radii 30 to 130 nm, so diameters from 60 nm and gaps from 40 nm.
- The stacked a-Si posts on a 400 nm lattice (examples/libraries/asi_stack_nir.csv), chosen for
  750, 850 and 960 nm together: radii 40 to 160 nm in each layer, so features from 80 nm.

The efficiency is the power in the design order at normal incidence, |c_1|^2 n_exit / n_incident,
the zone average's (the sampling of the zones by the posts comes on top, the same for any limit).

    python feature_limit.py
"""

from __future__ import annotations

import os
import time

import numpy as np

import ms_library as ms

HERE = os.path.dirname(os.path.abspath(__file__))
LIBS = os.path.join(HERE, "..", "libraries")


def efficiency(L: ms.Library, Z: ms.Library, w: float) -> float:
    j, ok = ms.jones(Z, w, 0.0, 0.0, 0.0)
    ni, ne = ms.media(L, w)
    return float(np.abs(ms.channel_amplitude(j, ms.parse_channel("y>y"))) ** 2 * ne / ni) if ok else float("nan")


def span(L: ms.Library, atoms: np.ndarray) -> str:
    f = ms.library_feature(L, atoms.reshape(-1, atoms.shape[-1]))
    return f"{np.min(f):.0f}"


def main() -> None:
    posts = ms.load(os.path.join(LIBS, "tio2_300.csv"))
    print("TiO2 posts, 300 nm lattice, chosen at 633 nm")
    print(f"{'limit nm':>9} {'atoms searched':>15} {'least feature used':>19} {'efficiency':>11}")
    for limit in (0, 60, 70, 80, 90, 100, 110):
        try:
            choice = ms.choose(posts, 633.0, min_feature=limit)
        except ValueError:
            print(f"{limit:>9} {0:>15} {'-':>19} {'no choice':>11}")
            continue
        Z = ms.zone_average(posts, choice)
        print(f"{limit:>9} {len(ms.candidates(posts, limit)):>15} {span(posts, choice):>19} {efficiency(posts, Z, 633.0):>11.3f}")

    stack = ms.load(os.path.join(LIBS, "asi_stack_nir.csv"))
    targets = [(w, "y>y") for w in (750.0, 850.0, 960.0)]
    print("\nStacked a-Si posts, 400 nm lattice, chosen for 750, 850 and 960 nm together (36 steps each)")
    print(f"{'limit nm':>9} {'atoms searched':>15} {'least feature used':>19} {'750 nm':>8} {'850 nm':>8} {'960 nm':>8}  {'(alone at 850)':>14}")
    for limit in (0, 90, 100, 110, 120, 130):
        start = time.time()
        choice = ms.choose_targets(stack, targets, 36, min_feature=limit)
        e = [efficiency(stack, ms.zone_average_targets(stack, choice, k + 1), w) for k, (w, _) in enumerate(targets)]
        alone = efficiency(stack, ms.zone_average(stack, ms.choose(stack, 850.0, min_feature=limit)), 850.0)
        print(f"{limit:>9} {len(ms.candidates(stack, limit)):>15} {span(stack, choice):>19} "
              f"{e[0]:>8.3f} {e[1]:>8.3f} {e[2]:>8.3f}  {alone:>14.3f}   ({time.time() - start:.0f} s)", flush=True)


if __name__ == "__main__":
    main()
