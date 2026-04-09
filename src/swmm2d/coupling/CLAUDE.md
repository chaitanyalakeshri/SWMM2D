# coupling/ — 1D-2D Coupling Interface

This module manages the exchange of water volume and flow between the 1D drainage network (SWMM) and the 2D surface domain.

## Scope

- **Node overflow (1D -> 2D)**: When 1D nodes surcharge/flood, excess volume transfers to the 2D surface at the corresponding mesh cell(s)
- **Inlet capture (2D -> 1D)**: Surface water re-entering the 1D network through inlets
- **Volume conservation**: Ensure mass balance across the 1D-2D boundary
- **Temporal synchronization**: Coordinate 1D and 2D time steps

## Key 1D Engine Interfaces

Read these files in `src/swmm5/` (prefer not to modify):
- `swmm5.h` — `swmm_getValue`/`swmm_setValue` for runtime access to node state
- `node.c` — Node flooding/surcharge computation
- `inlet.c` / `inlet.h` — Inlet capture from surface
- `routing.c` — Where the 2D step will be called from

## Precision at Boundary

- 1D engine uses FP64 (double) throughout
- 2D solver uses FP32 (float) on GPU
- At the coupling boundary, use **FP64** for volume exchange to prevent accumulation errors
- Convert to/from FP32 only when crossing into/out of GPU domain

## Coordination

- Coupling strategy: decided by **Architect**
- Any proposed changes to `src/swmm5/` files must be reviewed by Architect and approved by user
- All plans require user approval before implementation
