# Building

The engine is C++17, built with CMake. There is no installer: you build the libraries and tools
from source on Windows, macOS or Linux. The only dependency, Eigen 3.4 (header-only), is downloaded
by CMake during the first configure.

## What gets built

| Output | Windows | macOS | Linux | What |
|---|---|---|---|---|
| Shared library | `rcwa_c.dll` (+ `rcwa_c.lib` to link) | `librcwa_c.dylib` | `librcwa_c.so` | The solver behind the C interface `include/rcwa/rcwa_c.h`, for C, Python, C# and other languages |
| Static library | `rcwa.lib` | `librcwa.a` | `librcwa.a` | The solver for C++ programs, `include/rcwa/rcwa.hpp` |
| Tools | `library.exe`, `supercell.exe`, `stacked.exe`, `msquery.exe` | the same, without `.exe` | the same | Metasurface libraries and lookups ([METASURFACE.md](METASURFACE.md)) |
| Tests | `uniform.exe`, `posts.exe`, `c_api.exe`, ... | | | The checks, run by `ctest` ([CHECKS.md](CHECKS.md)) |

The shared library exports only the C functions in `rcwa_c.h`, because a C++ interface cannot
safely cross a DLL boundary between different compilers or runtime libraries.

## Requirements

- CMake 3.20 or later.
- A C++17 compiler, and a C compiler for the C interface's test:
  - Windows: Visual Studio 2022 (MSVC), with the "Desktop development with C++" workload;
  - macOS: Apple Clang (Xcode or its Command Line Tools: `xcode-select --install`);
  - Linux: GCC 9 or later, or Clang 10 or later.
- Internet access the first time you configure, to download Eigen.

Tested so far on Windows 11 with MSVC 19.44 (Visual Studio 2022) and on Ubuntu 22.04 with
GCC 11.4. macOS uses the same CMake files but has not been tested yet.

## Windows

In a Developer PowerShell or Command Prompt for Visual Studio, or any shell where `cmake` is on
the path:

```
cmake -S engine -B engine/build
cmake --build engine/build --config Release
ctest --test-dir engine/build -C Release
```

Visual Studio is a multi-configuration generator, so the outputs land in
`engine/build/Release/`: `rcwa_c.dll`, its import library `rcwa_c.lib`, and the tools and tests.

## macOS and Linux

```
cmake -S engine -B engine/build -DCMAKE_BUILD_TYPE=Release
cmake --build engine/build -j 4
ctest --test-dir engine/build
```

The outputs land in `engine/build/`: `librcwa_c.dylib` or `librcwa_c.so`, `librcwa.a`, and the
tools and tests.

Always build Release for real work: a Debug build of the solver is many times slower.

## Copying the library somewhere else

To collect the shared library and its header in one folder (here `dist`):

```
cmake --install engine/build --config Release --prefix dist
```

This puts the library in `dist/bin` (Windows DLL) or `dist/lib` (macOS, Linux, and the Windows
import library), and the header in `dist/include/rcwa/rcwa_c.h`. A program that uses the library
needs it on its search path at run time: next to the program or on `PATH` on Windows, on
`DYLD_LIBRARY_PATH` on macOS, on `LD_LIBRARY_PATH` on Linux, or loaded by its full path.

## Using the libraries

**From C++ with CMake.** Add the engine to your project and link the static library:

```cmake
add_subdirectory(path/to/MetasurfaceRCWA/engine rcwa)
target_link_libraries(your_program PRIVATE rcwa)
```

**From C, or C++ built with a different compiler.** Include `rcwa/rcwa_c.h` and link `rcwa_c`:
`rcwa_c.lib` with MSVC, `-lrcwa_c` with GCC or Clang. Inside the same CMake project, link the
`rcwa_c` target. `engine/tests/c_api.c` is a complete example.

**From Python.** `ctypes`, from the standard library, loads the shared library directly:

```
python examples/python/rcwa_ctypes.py
```

It finds the library in `engine/build/Release` or `engine/build`, or takes the library's path as
its argument.

**From other languages.** Any foreign-function interface that can call C works the same way, for
example C#'s P/Invoke and Julia's `ccall`. The structs in `rcwa_c.h` hold only `int`, `double`
and one pointer, laid out as C lays them out.

## Troubleshooting

- **The first configure fails to download Eigen.** It needs access to gitlab.com. Behind a proxy,
  set `HTTPS_PROXY` before running CMake.
- **"cannot open shared object file" or "DLL not found".** The program cannot find the shared
  library at run time; see the search paths above.
- **Python says the library is the wrong architecture** (`%1 is not a valid Win32 application`,
  `wrong ELF class`, `incompatible architecture`). The Python interpreter and the library must
  both be 64-bit, and on macOS both arm64 or both x86_64.
- **The solver is very slow.** Check that you built Release.
