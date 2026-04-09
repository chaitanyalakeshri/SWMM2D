# mesh/ — Triangular Mesh Module

This module implements the 2D computational mesh using **unstructured triangular elements**.

## Scope

- Mesh data structures: cells (triangles), edges, vertices, neighbor connectivity
- Boundary condition representation (open, closed, inflow, outflow boundaries)
- Mesh quality metrics and validation
- Spatial indexing for point-in-cell queries (needed for 1D-2D coupling)

## Design Constraints

- Data structures must be GPU-friendly: prefer structure-of-arrays (SoA) over array-of-structures (AoS) for coalesced memory access on GPU
- All coordinate/geometry data on GPU side: FP32 (float)
- Vertex elevations stored separately from water depths (depth is the conserved variable, not water surface elevation)
- Mesh is static during simulation (no adaptive remeshing in initial implementation)

## Key Interfaces

This module provides data structures consumed by:
- `solver/` — needs cell areas, edge lengths, edge normals, neighbor indices
- `io/` — needs to populate mesh from input files and export mesh geometry with results
- `coupling/` — needs point-in-cell lookup to map 1D node locations to 2D cells

## Coordination

- Mesh input format: consult **Architect** for the decision on file format
- Data structure layout: consult **Architect** if choosing between alternative representations
- All plans require user approval before implementation
