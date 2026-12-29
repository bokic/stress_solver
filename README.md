# STRESS Solver

[![Documentation](https://github.com/bokic/stress_solver/actions/workflows/docs.yml/badge.svg)](https://bokic.github.io/stress_solver/)

A modern implementation of the structural analysis solver for **CIVILSOFT STRESS Plus** `.DAT` files. This project provides a high-performance C implementation with a shared library and a standalone executable.

![STRESS Solver — 15 Structural Analysis Examples in Action](assets/examples_showcase.png)

## Features

- **High-Performance C Engine**: Built with zero external dependencies.
- **Structural Analysis Engine**:
  - Implements Finite Element Method (FEM) for `PLANE GRID` elements.
  - Accounts for both bending ($EI$) and torsional ($GJ$) stiffness.
  - Supports support joint releases (FORCE Z, MOMENT X, MOMENT Y).
- **Loading Conditions**:
  - Joint concentrated loads.
  - Member uniform and concentrated loads.
- **Clean Architecture**: Decoupled library logic (`libstress.so`) from the console-based UI.

## Project Structure

- `stress.h / .c`: Core structural analysis library in C.
- `main.c`: C command-line wrapper.
- `examples/`: Standalone C API example programs (`example01` .. `example15`) progressing from simple 2D trusses to 3D multi-story frames (pass `--png` to generate a looping animated PNG of forces and dislocations).
- `Doxyfile`: Doxygen configuration for generating public C API HTML documentation.
- `CMakeLists.txt`: Build configuration for the C project.
- `build.sh`: Script for building the project with strict compiler flags.

## Getting Started

### Prerequisites

- GCC (with support for C11)
- CMake 3.10+

### Building the Project

```bash
# Using the provided build script
./build.sh

# Or manually using CMake
mkdir -p build && cd build
cmake ..
make
```

### Running the Solver

```bash
# Run the solver on a .DAT file
./build/stress path/to/input.dat
```

## Installing & Using the Library

### Installing

```bash
cmake -B build -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_PREFIX=/usr/local
cmake --build build
cmake --install build
```

Pass `-DBUILD_SHARED_LIBS=OFF` to build and install a static library (`libstress.a`) instead of a shared library.

### CMake (`find_package` or `add_subdirectory`)

```cmake
find_package(stress 1.1 REQUIRED CONFIG)
target_link_libraries(my_app PRIVATE stress::stress)
```

Or embed the repository directly via `add_subdirectory(stress_solver)` and link `stress::stress`.

### `pkg-config`

```bash
# Shared library
cc my_app.c $(pkg-config --cflags --libs stress) -o my_app

# Static library
cc my_app.c $(pkg-config --cflags --libs --static stress) -o my_app
```

## API Documentation

Online public C API documentation (generated from `stress.h` with Doxygen) is published on GitHub Pages:

- **Online Docs**: https://bokic.github.io/stress_solver/
- **Workflow**: Automatically built and deployed via [`.github/workflows/docs.yml`](.github/workflows/docs.yml) on pushes to `main` and version tags (in GitHub repository **Settings → Pages**, set **Source** to **GitHub Actions**).

To build and preview the HTML documentation locally:

```bash
# Via CMake (outputs to build/docs/html/index.html)
cmake --build build --target docs

# Or directly with Doxygen
mkdir -p build && doxygen Doxyfile
```

## Input File Format

The solver parses `.DAT` files used by the legacy CIVILSOFT STRESS Plus software. These files are text-based and define:
- `JOINT COOR`: Node positions (X, Y).
- `MEMB INCI`: Topology (connectivity).
- `MEMBER PROPERTIES`: Sectional data ($A_z, I_y, I_x$).
- `LOADING`: Forces and moments applied to the structure.

## Accuracy

The solver has been verified against original STRESS output. It correctly handles load distribution and structural equilibrium within high numerical precision.

---
*Developed as part of an Advanced Agentic Coding task.*
