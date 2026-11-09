"""S4 reference for the grating check (engine/tests/grating.cpp).

For each <case>.json in this folder (written by `grating write`), runs S4 in its default formulation
(Laurent's rule throughout) and writes <case>.csv: the efficiency of every reflected and transmitted
order, TE and TM, at every angle of the case, for the case's orders kept (-5..5, -15..15) and for
-100..100 and -200..200. Orders that carry no power (evanescent) are left out.

The engine with laurent_only must agree with the first sets to rounding. The last two let the check
extrapolate S4 to infinitely many orders (in TM, Laurent's rule converges like 1/M), where it must
meet the engine with Li's rule. (S4's PolarizationDecomposition is no help: in 1D it is not Li's
rule, and at oblique incidence in TM it is further from the converged answer than plain Laurent.)

    wsl -d Ubuntu-22.04 -- bash -c \
        "source ~/miniforge3/bin/activate emsim && cd /tmp && python /mnt/c/GIT/MetasurfaceRCWA/references/gratings/run_s4.py"
(from /tmp, so that `import S4` does not find a source folder; it takes about 20 minutes.)
"""
import glob
import json
import os

import S4

HERE = os.path.dirname(os.path.abspath(__file__))
EXTRAPOLATION_M = [100, 200]  # must match kExtrapolationM in grating.cpp


def simulate(case, theta, phi, pol, M):
    a = case["period"]
    S = S4.New(Lattice=a, NumBasis=2 * M + 1)
    eps = lambda e: complex(e[0], e[1])
    S.SetMaterial(Name="inc", Epsilon=eps(case["eps_incident"]))
    S.SetMaterial(Name="exit", Epsilon=eps(case["eps_exit"]))
    S.AddLayer(Name="in", Thickness=0, Material="inc")
    for i, layer in enumerate(case["layers"]):
        host = f"host{i}"
        S.SetMaterial(Name=host, Epsilon=eps(layer["eps"]))
        S.AddLayer(Name=f"L{i}", Thickness=layer["thickness"], Material=host)
        for j, seg in enumerate(layer["segments"]):
            name = f"seg{i}_{j}"
            S.SetMaterial(Name=name, Epsilon=eps(seg["eps"]))
            S.SetRegionRectangle(Layer=f"L{i}", Material=name, Center=((seg["x0"] + seg["x1"]) / 2 * a, 0),
                                 Angle=0, Halfwidths=((seg["x1"] - seg["x0"]) / 2 * a, 0.5 * a))
    S.AddLayer(Name="out", Thickness=0, Material="exit")
    S.SetExcitationPlanewave(IncidenceAngles=(theta, phi), sAmplitude=1.0 if pol == "TE" else 0.0,
                             pAmplitude=1.0 if pol == "TM" else 0.0, Order=0)
    S.SetFrequency(1.0 / case["wavelength"])
    incident = S.GetPowerFlux(Layer="in", zOffset=0)[0].real
    G = S.GetBasisSet()  # S4's G index is the order: kx = kx_incident + m 2 pi / period
    back = S.GetPowerFluxByOrder(Layer="in", zOffset=0)
    fwd = S.GetPowerFluxByOrder(Layer="out", zOffset=0)
    return {g[0]: (-b[1].real / incident, f[0].real / incident) for g, b, f in zip(G, back, fwd)}


def main():
    for path in sorted(glob.glob(os.path.join(HERE, "*.json"))):
        with open(path) as f:
            case = json.load(f)
        rows = []
        for theta, phi in case["angles"]:
            for pol in ("TE", "TM"):
                for M in case["max_orders"] + EXTRAPOLATION_M:
                    for m, (R, T) in sorted(simulate(case, theta, phi, pol, M).items()):
                        if max(abs(R), abs(T)) >= 1e-14:
                            rows.append(f"{theta:g},{phi:g},{pol},{M},{m},{R:.17g},{T:.17g}")
        out = path[:-5] + ".csv"
        with open(out, "w", newline="\n") as f:
            f.write("theta,phi,pol,M,m,R,T\n" + "\n".join(rows) + "\n")
        print(f"{case['name']}: {len(rows)} efficiencies -> references/gratings/{os.path.basename(out)}", flush=True)


if __name__ == "__main__":
    main()
