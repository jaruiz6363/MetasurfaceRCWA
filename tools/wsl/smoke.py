"""Smoke test of the reference solvers: each must reproduce a known thin-film result.

S4:   air / MgF2 (1.38, 99.64 nm) / glass 1.52 at 550 nm, s and p, 0 to 60 degrees, against the
      Berreman values in references/uniform/ar_mgf2.csv.
MEEP: the same coating at normal incidence, 450-650 nm, against the single-film (Airy) formula.

    wsl -d Ubuntu-22.04 -- bash -c "source ~/miniforge3/bin/activate emsim && python tools/wsl/smoke.py"
(run from the repository root)
"""
import csv
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REF = os.path.join(HERE, "..", "..", "references", "uniform", "ar_mgf2.csv")
N1, D1, NS, LAM0 = 1.38, 99.64, 1.52, 550.0


def s4_check():
    import S4
    worst = 0.0
    with open(REF, encoding="utf-8-sig") as f:
        for row in csv.DictReader(f):
            th = float(row["angle_deg"])
            if th > 60:
                continue
            for pol, key_r, key_t in (("s", "R_s", "T_s"), ("p", "R_p", "T_p")):
                S = S4.New(Lattice=1000.0, NumBasis=1)
                S.SetMaterial(Name="air", Epsilon=1.0)
                S.SetMaterial(Name="mgf2", Epsilon=N1**2)
                S.SetMaterial(Name="glass", Epsilon=NS**2)
                S.AddLayer(Name="in", Thickness=0, Material="air")
                S.AddLayer(Name="film", Thickness=D1, Material="mgf2")
                S.AddLayer(Name="out", Thickness=0, Material="glass")
                S.SetExcitationPlanewave(IncidenceAngles=(th, 0),
                                         sAmplitude=1.0 if pol == "s" else 0.0,
                                         pAmplitude=1.0 if pol == "p" else 0.0, Order=0)
                S.SetFrequency(1.0 / LAM0)
                fwd, back = S.GetPowerFlux(Layer="in", zOffset=0)
                fwd_out, _ = S.GetPowerFlux(Layer="out", zOffset=0)
                R, T = -back.real / fwd.real, fwd_out.real / fwd.real
                worst = max(worst, abs(R - float(row[key_r])), abs(T - float(row[key_t])))
    print(f"S4:   air / MgF2 / glass, s and p, 0-60 deg: worst |dR|,|dT| against Berreman {worst:.1e}")
    return worst < 1e-8


def airy_r(lam):
    k = 2 * np.pi / lam
    r01, r12 = (1 - N1) / (1 + N1), (N1 - NS) / (N1 + NS)
    e = np.exp(2j * k * N1 * D1)
    return np.abs((r01 + r12 * e) / (1 + r01 * r12 * e)) ** 2


def meep_check():
    import meep as mp
    mp.verbosity(0)
    a = 1000.0                       # MEEP length unit: 1 um, in nm
    res = 400                        # pixels per um: 2.5 nm, MgF2 film is ~40 pixels
    dpml, pad = 0.5, 0.6
    sz = np.ceil((2 * dpml + 2 * pad + D1 / a) * res) / res   # a whole number of pixels
    fmin, fmax, nfreq = a / 650, a / 450, 41
    fcen, df = (fmin + fmax) / 2, (fmax - fmin) * 1.5
    z_src, z_flux = -sz / 2 + dpml + 0.1, -sz / 2 + dpml + 0.3
    film_lo = z_flux + 0.2

    def run(with_stack, flux_data=None):
        geom = []
        if with_stack:
            geom = [mp.Block(size=mp.Vector3(mp.inf, mp.inf, D1 / a), center=mp.Vector3(z=film_lo + D1 / a / 2),
                             material=mp.Medium(index=N1)),
                    mp.Block(size=mp.Vector3(mp.inf, mp.inf, sz), center=mp.Vector3(z=film_lo + D1 / a + sz / 2),
                             material=mp.Medium(index=NS))]
        sim = mp.Simulation(cell_size=mp.Vector3(z=sz), dimensions=1, resolution=res,
                            boundary_layers=[mp.PML(dpml)], geometry=geom,
                            sources=[mp.Source(mp.GaussianSource(fcen, fwidth=df), component=mp.Ex,
                                               center=mp.Vector3(z=z_src))])
        fl = sim.add_flux(fcen, df, nfreq, mp.FluxRegion(center=mp.Vector3(z=z_flux)))
        if flux_data is not None:
            sim.load_minus_flux_data(fl, flux_data)
        sim.run(until_after_sources=mp.stop_when_fields_decayed(50, mp.Ex, mp.Vector3(z=z_flux), 1e-9))
        return sim, fl

    sim0, fl0 = run(False)
    incident = np.array(mp.get_fluxes(fl0))
    data = sim0.get_flux_data(fl0)
    sim1, fl1 = run(True, data)
    R = -np.array(mp.get_fluxes(fl1)) / incident
    lam = a / np.array(mp.get_flux_freqs(fl1))
    worst = np.max(np.abs(R - airy_r(lam)))
    i = np.argmin(np.abs(lam - LAM0))
    print(f"MEEP: air / MgF2 / glass, normal incidence, 450-650 nm: worst |dR| against the Airy formula "
          f"{worst:.1e} (R at {lam[i]:.0f} nm: MEEP {R[i]:.5f}, Airy {airy_r(lam[i]):.5f})")
    return worst < 2e-3


if __name__ == "__main__":
    ok = s4_check() & meep_check()
    print("both reference solvers OK" if ok else "FAILED")
    raise SystemExit(0 if ok else 1)
