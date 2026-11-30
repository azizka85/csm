# Wind-Induced Currents: Multicore CPU Version

The `wind_induced_currents/davies85` project is the multicore CPU implementation of the linear, three-dimensional, sigma-coordinate model of wind-induced currents of Davies (1985), parallelised with OpenMP.

## Overview

The model computes the currents of a sea of homogeneous density driven by the wind stress. The velocity is split into its depth mean and the deviation from it:

- the depth-mean equations for the elevation and the depth-mean velocity are integrated explicitly with a forward–backward scheme;
- the deviation equations are integrated with the Crank–Nicolson scheme, which gives one tridiagonal system per water column, solved by the Thomas algorithm;
- the Coriolis terms of both sets of equations are treated in forward–backward order, and the same bed velocity is used for the bed stress in both;
- after each wind update, the time step restarts from the explicit diffusion limit and grows by the factor `b` per step up to its maximum.

Each loop over the water columns is parallelised with OpenMP (static schedule). Each thread solves the tridiagonal systems of its own columns, and land columns are skipped.

A simulation is defined by five generators (domain, vertical grid, bathymetry, wind and eddy viscosity) and by the constants in [`main.cpp`](main.cpp). The main constants are:

| Constant | Meaning |
|---|---|
| `b` | growth factor of the time step after a restart (1.1) |
| `f`, `g`, `rho` | Coriolis parameter (s⁻¹), gravity (m s⁻²), water density (kg m⁻³) |
| `kb` | linear bottom-friction coefficient (m s⁻¹) |
| `k0`, `k`, `sigma`, `nu0` | von Kármán constant, coefficient of the deep viscosity, frequency of the deep viscosity (s⁻¹), molecular viscosity (m² s⁻¹) |
| `rhoAir`, `Cd` | air density (kg m⁻³), wind drag coefficient |
| `dx`, `dy` | horizontal grid spacing (m) |
| `dzMin`, `dzMax`, `zm` | smallest and largest dimensionless layer thickness and the depth of the largest one, for the surface-refined grid |
| `refDepth`, `minDepth` | reference sea level (m) and the depth below which cells are treated as land (m) |
| `endTime`, `outputTimeStep` | simulated time and output interval (s) |
| `calcNU` | compute the wind-dependent viscosity at every step |
| `interpolateWind` | interpolate the hourly wind linearly in time |
| `writeOutput` | write the results at every output interval |

## Features

- **Uniform depth, constant eddy viscosity**: spin-up of a wind-driven current in a 260 m deep, horizontally periodic domain after a wind stress is applied suddenly, for viscosities of 0.4, 0.1, 0.05, 0.01 and 0.005 m² s⁻¹; profiles at 3.5 h and 150 h.
- **Uniform depth, depth-varying eddy viscosity**: viscosity decreasing linearly from its surface value μs to μm at the depth h′ and constant below, for (μs, μm) = (0.005, 0.4), (0.2, 0.4), (0.4, 0.2) and (0.4, 0.05) m² s⁻¹, each with h′ = 25 and 100 m.
- **Vertical grids**: uniform grids of 10, 25, 50, 125, 250 and 500 levels, and a 45-level surface-refined grid whose layer thickness is a quartic function of depth, for vertical grid-convergence studies.
- **Performance series**: a vertical series on 441 water columns with 10–500 levels, and a scaling series on 441, 1 681, 6 561, 25 921 and 103 041 water columns with 10, 45 and 125 levels, on one core or on all cores.
- **Caspian Sea, September–November 2025**: 91-day simulation with GEBCO bathymetry, hourly ERA5 wind and wind-dependent viscosity on a 6.5 km grid, with hourly output of the sea level and currents.
- **Horizontal grid convergence**: the Caspian Sea from 1 September to 12 October 2025 on nested grids of 52, 26, 13, 6.5 and 3.25 km.
- **One-year simulation**: the Caspian Sea for the whole of 2003 with ERA5 wind, with daily output.

## Examples

### Uniform depth, constant viscosity

The complete `main.cpp` for a 260 m deep domain of 21 × 21 water columns, a northerly wind stress of 1.5 N m⁻² applied at t = 0, a constant viscosity of 0.4 m² s⁻¹ and the 45-level surface-refined grid. With an output interval of 1800 s, outputs 7 and 300 correspond to t = 3.5 h and 150 h.

```cpp
#include <iostream>

#include <calc/time.h>

#include <generators/area/uniform_generator.h>
#include <generators/dz/triple_point_generator.h>
#include <generators/bathymetry/uniform_generator.h>
#include <generators/wind/uniform_generator.h>
#include <generators/viscosity/uniform_generator.h>

#include "solver.h"

using namespace WindInducedCurrents::Davies85;

int main() {
	const double b = 1.1;

	const double f = 1.2e-4;
	const double g = 9.81;
	const double rho = 1025;
	const double kb = 0.002;

	const double dx = 13;
	const double dy = 13;

	const double l = 260;
	const double w = 260;
	const double hm = 260;

	const double dzMin = 0.002;
	const double dzMax = 0.1;
	const double zm = 0.51;

	const double mu = 0.4;

	const double u10 = 0;
	const double v10 = -22;
	const double qx = 0;
	const double qy = -1.5;

	const double endTime = 540000;
	const double outputTimeStep = 1800;

	const string outDir = "out";

	const bool calcNU = false;
	const bool interpolateWind = false;
	const bool writeOutput = true;
	const bool symmetrise = false;

	try {
		auto timeStep = make_shared<Calc::Time::DefaultAdjustTimeStep>(
			Calc::Time::DefaultAdjustTimeStepParams{
				.b = b,
				.tMax = outputTimeStep
			}
		);

		auto areaGenerator = make_shared<Generators::Area::UniformGenerator>(
			Generators::Area::Geometry{
				.l = l,
				.w = w
			}
		);

		auto dzGenerator = make_shared<Generators::DZ::TriplePointGenerator>(
			Generators::DZ::TriplePointGeneratorParams{
				.vertStep = make_shared<Calc::Grid::TriplePointVerticalStepSize>(
					Calc::Grid::TriplePointVerticalStepSizeParams{
						.zm = zm,
						.dzMin = dzMin,
						.dzMax = dzMax
					}
				)
			}
		);

		auto hGenerator = make_shared<Generators::Bathymetry::UniformGenerator>(hm);

		auto qGenerator = make_shared<Generators::Wind::UniformGenerator>(
			Generators::Wind::UniformGeneratorParams{
				.speed = Calc::Wind::SpeedVector{
					.u10 = u10,
					.v10 = v10
				},
				.stress = Calc::Wind::StressVector{
					.qx = qx,
					.qy = qy
				}
			}
		);

		auto nuGenerator = make_shared<Generators::Viscosity::UniformGenerator>(mu);

		Solver solver(
			PhysicalParams{ .rho = rho, .f = f },
			g, kb,
			dx, dy, symmetrise, calcNU, interpolateWind, writeOutput,
			endTime, outputTimeStep, outDir,
			timeStep,
			areaGenerator,
			dzGenerator,
			hGenerator,
			qGenerator,
			nuGenerator
		);

		solver.solve();
	}
	catch (const exception& e) {
		cout << "Caught exception: " << e.what() << std::endl;
	}

	return 0;
}
```

For the other viscosities, set `mu` to 0.1, 0.05, 0.01 or 0.005.

### Uniform depth, depth-varying viscosity

Start from the previous example and replace the viscosity generator with the linear one:

```cpp
#include <generators/viscosity/linear_generator.h>

const double mus = 0.005;   // viscosity at the surface (m2 s-1)
const double mum = 0.4;     // viscosity at depth h' and below (m2 s-1)
const double hp = 25;       // depth h' (m)

auto nuGenerator = make_shared<Generators::Viscosity::LinearGenerator>(
	hp,
	Calc::Turbulence::ViscosityState{
		.nut = mum,
		.nus = mus
	}
);
```

The eight cases are:

| `mus` (m² s⁻¹) | `mum` (m² s⁻¹) | `hp` (m) |
|---|---|---|
| 0.005 | 0.4 | 25, 100 |
| 0.2 | 0.4 | 25, 100 |
| 0.4 | 0.2 | 25, 100 |
| 0.4 | 0.05 | 25, 100 |

### Vertical grids

The 45-level surface-refined grid is the `TriplePointGenerator` of the first example, with `dzMin = 0.002`, `dzMax = 0.1` and `zm = 0.51`. For a uniform grid of `Nz` levels, replace it with the uniform generator, whose argument is the dimensionless layer thickness 1/Nz:

```cpp
#include <generators/dz/uniform_generator.h>

const double Nz = 125;

auto dzGenerator = make_shared<Generators::DZ::UniformGenerator>(1.0 / Nz);
```

| Nz | 10 | 25 | 50 | 125 | 250 | 500 |
|---|---|---|---|---|---|---|
| 1/Nz | 0.1 | 0.04 | 0.02 | 0.008 | 0.004 | 0.002 |

The grid with 500 levels serves as the reference solution for the depth-varying viscosity.

### Performance series

Both series use the first example with `mu = 0.4` and `writeOutput = false`, and set `endTime = 11 * outputTimeStep`. The time per step is obtained from the last ten output intervals; the output interval is chosen so that these take at least about 100 s.

- **Vertical series**: 21 × 21 water columns (`l = w = 260`) with uniform grids of 10, 25, 50, 125, 250 and 500 levels.
- **Scaling series**: the 45-level grid, and uniform grids of 10 and 125 levels, on domains of increasing size with `dx = dy = 13`:

| `l = w` (m) | 260 | 520 | 1040 | 2080 | 4160 |
|---|---|---|---|---|---|
| Water columns | 441 | 1 681 | 6 561 | 25 921 | 103 041 |

The number of threads is set by OpenMP environment variables before the run. One thread per physical core, for example on a 16-core CPU (PowerShell):

```powershell
$env:OMP_NUM_THREADS = 16
$env:OMP_PLACES = "cores"
$env:OMP_PROC_BIND = "close"
```

For the single-core reference, set `OMP_NUM_THREADS = 1`.

### Caspian Sea, September–November 2025

The complete `main.cpp` for the 91-day simulation with GEBCO bathymetry, hourly ERA5 wind interpolated in time, wind-dependent viscosity and the 45-level grid on a 6.5 km grid:

```cpp
#include <iostream>

#include <calc/time.h>

#include <generators/area/proj_generator.h>
#include <generators/dz/triple_point_generator.h>
#include <generators/bathymetry/gebco_generator.h>
#include <generators/wind/ecmwf_generator.h>
#include <generators/viscosity/wind_speed_generator.h>

#include "solver.h"

using namespace WindInducedCurrents::Davies85;

int main() {
	const double b = 1.1;

	const double f = 0.98e-4;
	const double g = 9.81;
	const double rho = 1025;
	const double kb = 0.002;

	const double k0 = 0.4;
	const double k = 2e-5;
	const double sigma = 1e-4;
	const double nu0 = 1.15e-6;

	const double rhoAir = 1.225;
	const double Cd = 2.5e-3;

	const double latMin = 36;
	const double latMax = 47;
	const double lonMin = 46;
	const double lonMax = 56;

	const double refDepth = -29.5;
	const double minDepth = 2;

	const double dx = 6500;
	const double dy = 6500;

	const double dzMin = 0.002;
	const double dzMax = 0.1;
	const double zm = 0.51;

	const double endTime = 7862400;
	const double outputTimeStep = 3600;

	const string gebcoFilePath = "data/bathymetry/gebco_2026_n47_s36_w46_e56.nc";
	const string ecmwfFilePath = "data/wind/ecmwf_2025_09_11_n47_e56_s36_w46.nc";

	const string outDir = "out";

	const bool calcNU = true;
	const bool interpolateWind = true;
	const bool writeOutput = true;
	const bool symmetrise = false;

	try {
		auto timeStep = make_shared<Calc::Time::DefaultAdjustTimeStep>(
			Calc::Time::DefaultAdjustTimeStepParams{
				.b = b,
				.tMax = outputTimeStep
			}
		);

		Calc::Data::GeoBound geoBound{
			.latMin = latMin,
			.lonMin = lonMin,
			.latMax = latMax,
			.lonMax = lonMax
		};

		auto areaGenerator = make_shared<Generators::Area::ProjGenerator>(geoBound);

		auto dzGenerator = make_shared<Generators::DZ::TriplePointGenerator>(
			Generators::DZ::TriplePointGeneratorParams{
				.vertStep = make_shared<Calc::Grid::TriplePointVerticalStepSize>(
					Calc::Grid::TriplePointVerticalStepSizeParams{
						.zm = zm,
						.dzMin = dzMin,
						.dzMax = dzMax
					}
				)
			}
		);

		auto hGenerator = make_shared<Generators::Bathymetry::GEBCOGenerator>(
			Generators::Bathymetry::GEBCOGeneratorParams{
				.bound = geoBound,
				.refDepth = refDepth,
				.minDepth = minDepth,
				.filePath = gebcoFilePath
			}
		);

		auto qGenerator = make_shared<Generators::Wind::ECMWFGenerator>(
			Generators::Wind::ECMWFGeneratorParams{
				.bound = geoBound,
				.windStress = make_shared<Calc::Wind::DefaultStress>(
					Calc::Wind::DefaultStressParams{
						.rhoAir = rhoAir,
						.cd = Cd
					}
				),
				.filePath = ecmwfFilePath
			}
		);

		PhysicalParams phys{ .rho = rho, .f = f };

		Calc::Turbulence::Params turbulence{
			.k0 = k0,
			.k = k,
			.sigma = sigma,
			.num = nu0
		};

		auto viscosity = make_shared<Calc::Turbulence::DefaultViscosity>(
			Calc::Turbulence::DefaultViscosityParams{
				.turbulence = turbulence,
				.phys = phys
			}
		);

		auto nuGenerator = make_shared<Generators::Viscosity::WindSpeedGenerator>(
			viscosity, viscosity, viscosity, ""
		);

		Solver solver(
			phys,
			g, kb,
			dx, dy, symmetrise, calcNU, interpolateWind, writeOutput,
			endTime, outputTimeStep, outDir,
			timeStep,
			areaGenerator,
			dzGenerator,
			hGenerator,
			qGenerator,
			nuGenerator
		);

		solver.solve();
	}
	catch (const exception& e) {
		cout << "Caught exception: " << e.what() << std::endl;
	}

	return 0;
}
```

The domain covers 36–47° N and 46–56° E and is projected onto a Cartesian grid (UTM zone 39N). Cells shallower than `minDepth` are treated as land. For timing runs, set `writeOutput = false`.

### Horizontal grid convergence

Start from the Caspian Sea example and run it once for each grid spacing, from 1 September to 12 October 2025 with hourly output:

```cpp
const double dx = 52000;          // 52000, 26000, 13000, 6500 and 3250
const double dy = dx;

const double endTime = 3542400;   // 41 days
const double outputTimeStep = 3600;

const bool writeOutput = true;
```

Each grid contains every node of the next coarser one, so the solutions can be compared at the shared nodes. Output 941 corresponds to 10 October 2025, 05:00 UTC.

### One-year simulation for 2003

Start from the Caspian Sea example and change the reference sea level, the land threshold, the wind file and the output interval:

```cpp
const double refDepth = -27;
const double minDepth = 3;

const double endTime = 31536000;      // 365 days
const double outputTimeStep = 86400;  // daily output

const string ecmwfFilePath = "data/wind/ecmwf_2003_n47_e56_s36_w46.nc";

const bool writeOutput = true;
```

## Modules

- [`main.cpp`](main.cpp): settings of the simulation and set-up of the generators and the solver.
- [`solver.h`](solver.h), [`solver.cpp`](solver.cpp): the solver: time stepping of the depth-mean and deviation equations, OpenMP-parallel loops over the water columns, and output.
- [`CMakeLists.txt`](CMakeLists.txt): build of the executable, linked with the `utils`, `slae`, `calc`, `generators` and `writers` libraries and with OpenMP.
