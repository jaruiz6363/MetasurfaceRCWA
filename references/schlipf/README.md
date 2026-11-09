# Schlipf and Fischer 2021: reference data

For `engine/tests/schlipf.cpp`: the nanohole-array refractive-index sensor of J. Schlipf and
I. A. Fischer, "Rigorous coupled-wave analysis of a multi-layered plasmonic integrated refractive
index sensor," Opt. Express 29, 36201 (2021).

| File | What | Source |
|---|---|---|
| `ge_nunley.txt` | Ge n, k against wavelength (µm) | T. N. Nunley et al., J. Vac. Sci. Technol. B 34, 061205 (2016), as tabulated in the authors' code |
| `si_schinke.txt` | Si n, k against wavelength (µm) | C. Schinke et al., AIP Advances 5, 067168 (2015), likewise |
| `run_rcwa_jl.jl` | Runs the six devices of Table 1 in the authors' code | Written here; calls their package |
| `rcwa_jl_N5.csv`, `rcwa_jl_N10.csv` | Its output: R, T and the power flow into each layer | RigorousCoupledWaveAnalysis.jl at a6496a7 |

The two tables are published measurement data, copied from the authors' repository
(https://github.com/jonschlipf/RigorousCoupledWaveAnalysis.jl, `src/BasicMaterials`). Their code
is GPL-3 and none of it is copied here; the engine's test writes its own Lorentz–Drude aluminum
(Rakić et al., Appl. Opt. 37, 5271 (1998)) and Sellmeier silica (Malitson, JOSA 55, 1205 (1965)).
Setting up their code to regenerate the CSV files is described at the top of `run_rcwa_jl.jl`.
