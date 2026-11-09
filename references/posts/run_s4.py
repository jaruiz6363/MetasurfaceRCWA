"""S4 reference for the posts check (engine/tests/posts.cpp).

For each <case>.json in this folder (written by `posts write`), runs S4 in its default formulation
(Laurent's rule throughout, circular truncation of the orders) and writes <case>.csv: for every
angle, polarization and number of orders asked for, every order S4 kept, with its reflected and
transmitted efficiency (zero for evanescent orders). The engine is then given exactly those orders.

    wsl -d Ubuntu-22.04 -- bash -c \
        "source ~/miniforge3/bin/activate emsim && cd /tmp && python /mnt/c/GIT/MetasurfaceRCWA/references/posts/run_s4.py"
(from /tmp, so that `import S4` does not find a source folder.) Case names after the script run only
those cases.
"""
import glob
import json
import os
import sys

import S4

HERE = os.path.dirname(os.path.abspath(__file__))


def simulate(case, theta, phi, pol, num_basis):
    px, py = case["period"]
    S = S4.New(Lattice=((px, 0), (0, py)), NumBasis=num_basis)
    eps = lambda e: complex(e[0], e[1])
    S.SetMaterial(Name="inc", Epsilon=eps(case["eps_incident"]))
    S.SetMaterial(Name="exit", Epsilon=eps(case["eps_exit"]))
    S.AddLayer(Name="in", Thickness=0, Material="inc")
    for i, layer in enumerate(case["layers"]):
        host = f"host{i}"
        S.SetMaterial(Name=host, Epsilon=eps(layer["eps"]))
        S.AddLayer(Name=f"L{i}", Thickness=layer["thickness"], Material=host)
        for k, sh in enumerate(layer["shapes"]):
            name = f"shape{i}_{k}"
            S.SetMaterial(Name=name, Epsilon=eps(sh["eps"]))
            center = (sh["cx"], sh["cy"])
            if sh["kind"] == "circle":
                S.SetRegionCircle(Layer=f"L{i}", Material=name, Center=center, Radius=sh["r"])
            elif sh["kind"] == "rectangle":
                S.SetRegionRectangle(Layer=f"L{i}", Material=name, Center=center, Angle=sh.get("angle", 0),
                                     Halfwidths=(sh["wx"] / 2, sh["wy"] / 2))
            elif sh["kind"] == "ellipse":
                S.SetRegionEllipse(Layer=f"L{i}", Material=name, Center=center, Angle=sh["angle"],
                                   Halfwidths=(sh["rx"], sh["ry"]))
            else:
                # S4 takes the corners relative to the center, counterclockwise.
                v = [(x - center[0], y - center[1]) for x, y in sh["vertices"]]
                area2 = sum(a[0] * b[1] - b[0] * a[1] for a, b in zip(v, v[1:] + v[:1]))
                S.SetRegionPolygon(Layer=f"L{i}", Material=name, Center=center, Angle=0,
                                   Vertices=tuple(v if area2 > 0 else v[::-1]))
    S.AddLayer(Name="out", Thickness=0, Material="exit")
    S.SetExcitationPlanewave(IncidenceAngles=(theta, phi), sAmplitude=1.0 if pol == "TE" else 0.0,
                             pAmplitude=1.0 if pol == "TM" else 0.0, Order=0)
    S.SetFrequency(1.0 / case["wavelength"])
    incident = S.GetPowerFlux(Layer="in", zOffset=0)[0].real
    G = S.GetBasisSet()  # (m, n): kx = kx_incident + m 2 pi / px, ky = ky_incident + n 2 pi / py
    back = S.GetPowerFluxByOrder(Layer="in", zOffset=0)
    fwd = S.GetPowerFluxByOrder(Layer="out", zOffset=0)
    return [(g[0], g[1], -b[1].real / incident, f[0].real / incident) for g, b, f in zip(G, back, fwd)]


def main():
    only = set(sys.argv[1:])  # case names; none: every case
    for path in sorted(glob.glob(os.path.join(HERE, "*.json"))):
        if only and os.path.basename(path)[:-5] not in only:
            continue
        with open(path) as f:
            case = json.load(f)
        rows = []
        for theta, phi in case["angles"]:
            for pol in ("TE", "TM"):
                for nb in case["num_basis"]:
                    for m, n, R, T in simulate(case, theta, phi, pol, nb):
                        rows.append(f"{theta:g},{phi:g},{pol},{nb},{m},{n},{R:.17g},{T:.17g}")
        out = path[:-5] + ".csv"
        with open(out, "w", newline="\n") as f:
            f.write("theta,phi,pol,num_basis,m,n,R,T\n" + "\n".join(rows) + "\n")
        print(f"{case['name']}: {len(rows)} efficiencies -> references/posts/{os.path.basename(out)}", flush=True)


if __name__ == "__main__":
    main()
