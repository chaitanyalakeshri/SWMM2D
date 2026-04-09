# src/swmm2d/ — 2D Flood Modelling Module

All new 2D code lives here. This module is developed independently from the 1D engine (`src/swmm5/`).

## Directory Structure

- `gpu/` — GPU compute abstraction layer (backend-agnostic via `gpu.h`)
- `mesh/` — Triangular mesh data structures, connectivity, boundary conditions
- `solver/` — 2D shallow water equations solver (finite volume, GPU-accelerated)
- `coupling/` — 1D-2D coupling interface (node overflow, inlet capture, volume exchange)
- `io/` — Input parsing (mesh files) and result output

## Floating-Point Precision Rules

- All GPU kernel data: **FP32 (float)**, NOT double
- Conserved variable: **water depth**, NOT water surface elevation (avoids catastrophic cancellation)
- FP64 (double) only for: volume/mass balance accumulation on CPU, and at the 1D-2D coupling boundary
- See `docs/floating_point_precision.md` for full rationale

## Coding Conventions

- All source is C (not C++)
- Minimize reliance on globals; prefer passing state explicitly via structs
- Use the `gpu.h` abstraction for all GPU operations — never call OpenCL directly from solver code
- Keep coupling with `src/swmm5/` to well-defined interface points

## Team Coordination

- **Architect** teammate makes key design decisions (numerical scheme, mesh format, data structures)
- **Research** teammate provides literature and technical references
- When facing a design crossroads, consult Architect before implementing
- All plans require user approval before implementation begins

## Dependencies Between Submodules

```
mesh/       (foundation — data structures for the computational domain)
  |
  +-- solver/   (operates on mesh, produces results)
  +-- io/       (reads mesh input, writes solver output)
  |
  +-- coupling/ (connects solver to 1D engine)
```
