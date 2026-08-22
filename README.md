# naca-cfd-solver

A standalone C++17 computational fluid dynamics solver for NACA aerofoils, written
from scratch. Geometry generation, structured mesh generation, finite-volume
discretisation, SIMPLE pressure-velocity coupling and turbulence modelling are all
implemented in this project rather than delegated to an existing CFD package.

Eigen is used only as a linear algebra backend for sparse matrix assembly and
linear-system solving. It does not provide any discretisation logic.

## Layout

```
naca-cfd-solver/
├── CMakeLists.txt
├── include/      # public headers
├── src/          # solver sources
│   ├── main.cpp
│   └── geometry.cpp
├── output/       # solver results (gitignored)
├── python/       # post-processing scripts
├── docs/         # notes and derivations
└── README.md
```

## Requirements

| Component | Version | Source |
|---|---|---|
| g++ (MinGW-w64 UCRT64) | 16.2.0 | MSYS2, `C:\msys64\ucrt64\bin` |
| CMake | 4.4.2 | `C:\Users\jadba\Tools\cmake\bin` |
| Ninja | 1.13.2 | MSYS2 |
| Eigen | 3.4.0 | header-only, `C:\Users\jadba\Tools\eigen3` |
| Python | 3.14.6 | post-processing only |

Note: MSYS2's `mingw-w64-ucrt-x86_64-eigen3` package now ships Eigen 5.x, so Eigen
3.4.0 is installed separately from the upstream release tarball instead.

## Build

From PowerShell, in the project root:

```powershell
cmake -S . -B build -G Ninja
cmake --build build
```

This produces two executables in `build\`:

| Target | Purpose |
|---|---|
| `naca_cfd_solver.exe` | the solver, a placeholder for now |
| `naca_geometry.exe` | writes NACA 4-digit surface coordinates to `naca0012.csv` |

`naca_geometry` writes its CSV to the current working directory, so run it from
`output\` to keep results out of the source tree:

```powershell
.\build\naca_cfd_solver.exe
cd output; ..\build\naca_geometry.exe; cd ..
```

To start from a clean configure, delete `build` first:

```powershell
Remove-Item -Recurse -Force build
```

## Post-processing

Python dependencies: numpy, scipy, pandas, matplotlib, pyvista, vtk.

```powershell
python -m pip install numpy scipy pandas matplotlib pyvista vtk
```
