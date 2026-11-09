# MetasurfaceRCWA

Private exploration: a multilayer RCWA engine for metasurfaces of isotropic materials, checked against FDTD.
If it pans out, the code moves to a new repository that may be made public.

## Goals

1. A C++ RCWA (Fourier modal method) engine, written so it can later be ported to the GPU.
   - Scattering matrices from the start, so any number of layers.
   - 1D gratings first, then 2D (crossed) periodic structures: metasurface unit cells.
   - Li's Fourier factorization rules; normal-vector method later for round posts.
   - Isotropic materials only, dispersive (n, k by wavelength).
2. Checks, in order:
   - Uniform layers: must reproduce thin-film results exactly (BerremanCalculator, ThinFilmDesigner).
   - Binary gratings: Moharam et al. 1995's published numbers.
   - Our RCWA against S4 (open-source RCWA): separates formulation bugs from method differences.
   - Our RCWA against MEEP (open-source FDTD): an independent method.
   - Published cases: single layer of posts (Arbabi 2015), multilayer (Schlipf 2021, Zhou 2018).
3. Later: phase and transmission tables from RCWA feed a metasurface surface in AberrationCalculator
   and WavefrontErrorCalculator, so a metalens can be modeled in a lens.

## Layout

| Folder | What |
|---|---|
| `engine/` | The C++ RCWA engine (CMake, Eigen); `tools/library` and `tools/supercell` build metasurface libraries, `include/metasurface` looks them up per ray, `tools/msquery` answers lookups for checking ports. |
| `examples/libraries/` | Example post and supercell libraries (TiO₂ posts, 300 nm lattice, 633 nm). |
| `examples/optiland/` | A metasurface surface in Optiland (Python), with an example metalens and its checks. |
| `fdtd/` | MEEP scripts (run in WSL Ubuntu) for the reference results. |
| `references/` | Published numbers digitized for the checks, and S4 scripts. |
| `tools/wsl/` | Setup of the reference solvers in WSL, and their smoke test. |
| `docs/` | Notes: formulation, checks, reading list, the metasurface model (`METASURFACE.md`). |

## Building and checking

Needs CMake 3.20 or later and a C++17 compiler (Visual Studio 2022 on Windows). Eigen 3.4 is
downloaded by CMake.

```
cmake -S engine -B engine/build
cmake --build engine/build --config Release
ctest --test-dir engine/build -C Release
```

## Reference solvers (WSL)

MEEP (FDTD) and S4 (RCWA) run in WSL Ubuntu 22.04, in the conda environment `emsim`. One script
installs Miniforge, MEEP 1.35 from conda-forge, and builds S4 (phoebe-p's Python 3 fork, pinned)
from source; a second checks that both reproduce a known thin-film result:

```
wsl -d Ubuntu-22.04 -- bash /mnt/c/GIT/MetasurfaceRCWA/tools/wsl/setup.sh
wsl -d Ubuntu-22.04 --cd /mnt/c/GIT/MetasurfaceRCWA -- bash -c "source ~/miniforge3/bin/activate emsim && python tools/wsl/smoke.py"
```

From Git Bash, put `MSYS_NO_PATHCONV=1` in front, or it rewrites the `/mnt/c/...` paths.

[docs/CHECKS.md](docs/CHECKS.md) lists the checks and their results. See
[docs/READING.md](docs/READING.md) for the literature.
