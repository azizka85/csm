# Caspian Sea Model (CSM)

[![License: MIT](https://img.shields.io/badge/license-MIT-blue.svg)](LICENSE.txt)

The **Caspian Sea Model (CSM)** is a C++ toolkit for the numerical modelling of wind-driven currents in the Caspian Sea. It implements the linear, three-dimensional, sigma-coordinate model of wind-induced currents of Davies (1985) in two versions:

- a multicore CPU version, parallelised with OpenMP;
- a GPU version, written in OpenCL, in double and single precision.

Both versions use the same discretisation and order of operations, and they share the libraries that generate the input data, evaluate the physical formulas, solve the tridiagonal systems and write the results. The project is built with CMake, and its dependencies are managed by vcpkg.

## Project Structure

The project consists of two applications and five libraries.

### Applications

- [`wind_induced_currents/davies85`](wind_induced_currents/davies85/): the multicore CPU version (OpenMP).
- [`parallel/wind_induced_currents/davies85`](parallel/wind_induced_currents/davies85/): the GPU version (OpenCL, double and single precision).

### Libraries

- [`calc`](calc/): physical formulas and numerical building blocks: time-step control, wind stress, eddy viscosity (turbulence), vertical grid spacing and geographic bounds.
- [`generators`](generators/): generators of the simulation input: domain size (uniform or projected from geographic bounds), vertical grid (uniform or surface-refined), bathymetry (uniform or GEBCO), wind (uniform or ERA5) and eddy viscosity (uniform, linear in depth or wind-dependent).
- [`slae`](slae/): solvers of systems of linear algebraic equations, including the direct (Thomas) solver for tridiagonal systems.
- [`writers`](writers/): writers of the simulation output (VTK files of the surface and volume fields, CSV files of monitored quantities).
- [`utils`](utils/): shared utilities, including the validation of dimensions, bounds, vectors, time parameters, physical parameters and file paths.

### Other folders

- [`opencl`](opencl/): OpenCL kernels of the GPU version, in `double_precision` and `single_precision` variants.
- [`data`](data/): input NetCDF files: `data/bathymetry` (GEBCO) and `data/wind` (ERA5).
- [`tests`](tests/): unit tests, written with doctest.
- [`overlay_vcpkg`](overlay_vcpkg/): vcpkg overlay port of libaec, used by the NetCDF libraries.

## Getting Started

### Prerequisites

- [CMake](https://cmake.org/) 3.28 or later.
- A C++20 compiler. The provided preset uses Visual Studio 2026 (MSVC); OpenMP is used with the LLVM runtime (`/openmp:llvm`).
- [vcpkg](https://vcpkg.io/), with the environment variable `VCPKG_ROOT` pointing to its installation.
- For the GPU version: the OpenCL driver of the GPU vendor.

The libraries listed in [`vcpkg.json`](vcpkg.json) (OpenCL, GeographicLib, netCDF-C++4, Boost.Math and doctest) are installed automatically by vcpkg during configuration.

### Build

From the root directory:

```bash
cmake --preset csm
cmake --build --preset Release
```

Use `--preset Debug` for a debug build. After each build, the folders `opencl`, `data/bathymetry` and `data/wind` are copied next to the executables, so each executable can be run from its own build directory.

### Input Data

The idealised cases need no input files. The Caspian Sea cases read two NetCDF files, which must be placed in the `data` folder before the build:

- **Bathymetry**: the GEBCO_2026 grid (15 arc-second resolution), cut to 36–47° N and 46–56° E, saved as `data/bathymetry/gebco_2026_n47_s36_w46_e56.nc`.
- **Wind**: hourly 10 m wind components (`u10`, `v10`) from the ERA5 reanalysis on single levels, for the same area, saved as
  - `data/wind/ecmwf_2025_09_11_n47_e56_s36_w46.nc` for 1 September–30 November 2025;
  - `data/wind/ecmwf_2003_n47_e56_s36_w46.nc` for the year 2003.

### Run

All settings of a simulation are constants in the `main.cpp` file of each application. The README file of each application lists the supported cases and gives the settings for each of them. The results are written to the folder `out` next to the executable.

### Test

The unit tests are in the [`tests`](tests/) folder. Build the tests target with the same preset and run its executable from the build directory.

## Documentation

- [Multicore CPU version](wind_induced_currents/davies85/README.md): features, parameters and examples.
- [GPU version](parallel/wind_induced_currents/davies85/README.md): features, parameters and examples.

## Contributing

Contributions are welcome. Please open an issue or a pull request.

## License

This project is licensed under the [MIT License](LICENSE.txt).
