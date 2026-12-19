# MetasurfaceRCWA

An RCWA solver for periodic optical structures, written in C++, and a metasurface surface for ray
tracing built on it.

- **The solver** finds how light scatters from any stack of layers that repeats in one or two
  directions: thin films, gratings, posts, holes, fins, rings, multilayer devices and stacked
  metasurfaces, with cells built from rectangles, circles, ellipses and polygons. It
  returns every diffraction order's power and complex amplitudes, s and p, at any angle and
  polarization. It also works with absorbing and metallic materials. It builds as a C++ static
  library and as a shared library with a C interface (DLL, dylib or so), so it can be called from
  C, Python and other languages. [docs/RCWA.md](docs/RCWA.md) describes it.
- **The metasurface surface** puts a metalens into a sequential ray trace. A target phase is
  realized by posts from an RCWA library, and each ray gets the design order's Jones matrix at its
  own wavelength, angle of incidence and azimuth. That covers efficiency, polarization change and
  the effect of narrow zones. The example host is [Optiland](https://github.com/HarrisonKramer/optiland),
  the open-source Python ray tracer. [docs/METASURFACE.md](docs/METASURFACE.md) describes the model
  and its results.

New to metasurfaces or RCWA? [docs/TUTORIAL.md](docs/TUTORIAL.md) explains from the ground up how a
solver for periodic structures can design a lens that is not periodic.

For an overview of the work and what it shows, read the write-up
[Metalenses in a ray trace: an open RCWA solver and what it shows](https://claude.ai/artifact/7obdpoRHNkHp9ZFVyzHQ7S).

The solver is checked against closed forms, S4 (RCWA), MEEP (FDTD) and published results; see
[docs/CHECKS.md](docs/CHECKS.md).

## Building

There is no installer; build from source with CMake 3.20 or later and a C++17 compiler (Visual
Studio 2022, Apple Clang, GCC or Clang). CMake downloads Eigen 3.4, the only dependency.

Windows:

```
cmake -S engine -B engine/build
cmake --build engine/build --config Release
ctest --test-dir engine/build -C Release
```

macOS and Linux:

```
cmake -S engine -B engine/build -DCMAKE_BUILD_TYPE=Release
cmake --build engine/build -j 4
ctest --test-dir engine/build
```

This builds the shared library (`rcwa_c.dll`, `librcwa_c.dylib` or `librcwa_c.so`), the static
library, the metasurface tools and the tests. [docs/BUILDING.md](docs/BUILDING.md) explains where
the outputs go, how to collect them with `cmake --install`, and how to use them from C++, C and
Python.

## Layout

| Folder | What |
|---|---|
| `engine/include/rcwa/` | The solver's interfaces: `rcwa.hpp` (C++) and `rcwa_c.h` (C, for the shared library). |
| `engine/src/` | The solver. |
| `engine/include/metasurface/` | `metasurface.hpp`: the metasurface library lookup a ray tracer needs, header-only. |
| `engine/tools/` | `library` builds metasurface libraries of any meta-atom (posts, holes, rings, squares, crosses, fins, ellipses); `supercell` builds supercell libraries; `stacked` compares stacked post layers with single layers; `msquery` answers lookups, for checking ports. |
| `engine/tests/` | The checks run by `ctest`. |
| `examples/python/` | The shared library from Python through `ctypes`: a coating, a grating and a post library. |
| `examples/libraries/` | Example libraries: TiO₂ posts, their supercells and turned fins, 300 nm lattice, 532, 633 and 700 nm; stacked amorphous-silicon posts, 750, 850 and 960 nm. |
| `examples/optiland/` | The metasurface surface in Optiland, with an example metalens and its checks. |
| `fdtd/` | MEEP scripts for the reference results. |
| `references/` | Published numbers digitized for the checks, and S4 scripts. |
| `tools/wsl/` | Setup of the reference solvers (MEEP, S4) in WSL, and their smoke test. |
| `docs/` | [TUTORIAL.md](docs/TUTORIAL.md), [RCWA.md](docs/RCWA.md), [BUILDING.md](docs/BUILDING.md), [METASURFACE.md](docs/METASURFACE.md), [CHECKS.md](docs/CHECKS.md), [PRIOR_ART.md](docs/PRIOR_ART.md), [READING.md](docs/READING.md). |

## Reference solvers

The checks compare against MEEP (FDTD) and S4 (RCWA), which run on Linux; on Windows, in WSL
Ubuntu 22.04, in the conda environment `emsim`. One script installs Miniforge, MEEP 1.35 from
conda-forge, and builds S4 (phoebe-p's Python 3 fork, pinned) from source. A second script checks
that both reproduce a known thin-film result:

```
wsl -d Ubuntu-22.04 -- bash /mnt/c/GIT/MetasurfaceRCWA/tools/wsl/setup.sh
wsl -d Ubuntu-22.04 --cd /mnt/c/GIT/MetasurfaceRCWA -- bash -c "source ~/miniforge3/bin/activate emsim && python tools/wsl/smoke.py"
```

From Git Bash, put `MSYS_NO_PATHCONV=1` in front, or it rewrites the `/mnt/c/...` paths. The
reference results are committed, so they are needed only to rerun those comparisons.

## Status

The solver covers isotropic materials and shapes made of rectangles and ellipses at any angle,
circles, polygons, and shapes nested inside others (rings, hollow and core–shell posts). Metasurface
libraries can be made of eight meta-atoms (posts, holes, rings, squares, crosses, fins, ellipses, and
two stacked layers of posts),
each set by named parameters, with the symmetry their cells share stated in the file. The choice
of meta-atoms for a phase and the zone average take any of them, for a stated polarization channel,
so turned fins give a geometric phase; the Python port for Optiland does the same, with an example
geometric-phase metalens. The supercells
still take round posts. Atoms can also be chosen for two or more targets at once (wavelengths or
channels), the start of lenses corrected for discrete wavelengths, in the Optiland surface too, and
every choice can hold to a minimum feature size. Next: the stacked posts at oblique incidence,
supercells of any atom, and interpolating fin angles in a frame that turns with the fin.

## License

MIT; see [LICENSE](LICENSE). Authors: Javier Ruiz and Claude Code ([AUTHORS](AUTHORS)).
