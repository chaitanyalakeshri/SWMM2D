# solver/ — 2D Shallow Water Equations Solver

This module implements the 2D shallow water equations (SWE) solver on unstructured triangular meshes, accelerated via GPU using the `gpu.h` abstraction.

## Scope

- Finite volume discretisation of the 2D shallow water equations
- Numerical flux computation across cell edges
- Time stepping (stability constraints, CFL condition)
- Wetting/drying treatment for shallow flows
- Friction source terms (e.g., Manning's equation)
- Bed slope source terms (well-balanced scheme to preserve lake-at-rest)

## Floating-Point Rules (Critical)

- All GPU kernel data: **FP32 (float)**
- Conserved variable: **water depth (h)**, not water surface elevation (h + z)
- Bed elevation (z) is stored separately and never subtracted from a total elevation on GPU
- FP64 (double) only for volume/mass balance accumulation on CPU
- See `docs/floating_point_precision.md`

## GPU Usage

- Use `gpu.h` interface exclusively — never call OpenCL API directly
- Kernels should operate on structure-of-arrays data from the mesh module
- Minimize host-device transfers; keep simulation state on GPU between time steps

## Coordination

- **Numerical scheme** (flux function, time integration method): decided by Architect based on Research findings
- **Mesh data structures**: provided by the Mesh teammate
- All plans require user approval before implementation
