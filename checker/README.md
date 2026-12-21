# The C++ engine, kept as a checker

The September to November 2026 engine: time-marching axisymmetric reacting flow with turbulence, spray, adaptive mesh, a CUDA port, first MHD
and particle pieces, and the first version of the shared ledger. It is no longer developed. Its job is to be a second, independent answer.

```sh
cd checker
cmake -S . -B build/check -DCMAKE_BUILD_TYPE=Release && cmake --build build/check -j 7
ctest --test-dir build/check -j 4
```

Needs Cantera 3.2.0 built in `~/src/cantera`; Qt 6.5+ and VTK 9.3+ for the old app (`-DCRUCIBLE_BUILD_APP=OFF` skips it).

- `docs/evidence/` holds every verification record ([index](docs/evidence/README.md)); known failures are in `INTEGRATION_2026-11-29.md`.
- `docs/validation` is a link to the repository's `docs/validation`.
- `build/tables/` (not in git) holds the built equilibrium tables.
- `.venv-cea/` (not in git) runs NASA CEA through RocketCEA: `.venv-cea/bin/python tools/cea_point.py`.
- Records written before 21 December 2026 name paths from the old root, such as `core/` or `docs/evidence/`. Read them from this folder.
