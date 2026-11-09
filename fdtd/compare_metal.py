"""The metal grating: MEEP at each resolution, extrapolated, against the engine's converged answer.

Reads fdtd/results/metal_lamellar_res*.csv (metal_lamellar.py) and metal_lamellar_engine.csv
(`grating limit`, Li's rule at -100..100 and -200..200 extrapolated). MEEP converges to first order in
the grid step here (Drude metal, staircase-free edges), so the two finest grids extrapolate as
2 f(h/2) - f(h).

    python fdtd/compare_metal.py          (plain Python with numpy is enough; no MEEP needed)
"""
import csv
import glob
import os
import re

HERE = os.path.dirname(os.path.abspath(__file__))
RESULTS = os.path.join(HERE, "results")


def main():
    meep = {}  # (theta, pol, side, order) -> {resolution: efficiency}
    for path in glob.glob(os.path.join(RESULTS, "metal_lamellar_res*.csv")):
        with open(path) as f:
            for r in csv.DictReader(f):
                if r["order"] == "flux":
                    continue
                key = (int(r["theta"]), r["pol"], r["side"], int(r["order"]))
                meep.setdefault(key, {})[int(r["resolution"])] = float(r["efficiency"])
    with open(os.path.join(RESULTS, "metal_lamellar_engine.csv")) as f:
        engine = {(int(float(r["theta"])), r["pol"], r["side"], int(r["order"])): float(r["extrapolated"])
                  for r in csv.DictReader(f)}

    resolutions = sorted({res for v in meep.values() for res in v})
    steps = "  ".join(f"{1000 / r:>6.2f}nm" for r in resolutions)
    print(f"theta pol  order   MEEP at {steps}   MEEP extrap.   engine     diff")
    worst = {"TE": 0.0, "TM": 0.0}
    for key in sorted(engine):
        theta, pol, side, m = key
        values = meep.get(key, {})
        cells = "  ".join(f"{values[r]:8.5f}" if r in values else " " * 8 for r in resolutions)
        if len(values) >= 2:
            fine, coarse = sorted(values)[-1], sorted(values)[-2]
            extrap = values[fine] + (values[fine] - values[coarse]) * coarse / (fine - coarse)
            diff = extrap - engine[key]
            worst[pol] = max(worst[pol], abs(diff))
            tail = f"{extrap:10.5f}   {engine[key]:8.5f}  {diff:+.5f}"
        else:
            tail = f"{'':10}   {engine[key]:8.5f}"
        print(f"{theta:5d} {pol}  {side}{m:+d}      {cells}   {tail}")
    print(f"worst |MEEP extrapolated - engine|: TE {worst['TE']:.1e}, TM {worst['TM']:.1e}")


if __name__ == "__main__":
    main()
