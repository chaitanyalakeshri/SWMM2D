# Phase 2 Mesh Module Decisions — SWMM2D

**Date:** 2026-03-23
**Status:** FINALIZED by project lead

These decisions were finalized during Phase 2 planning, based on the Mesh teammate's proposed plan and project lead review.

---

## 1. Ghost Cells

**DECIDED:** Approved.

Ghost cells are virtual cells placed outside boundary edges so the solver can process all edges uniformly without branching. Each boundary edge gets one ghost cell. Ghost cell indices start at `num_cells` (e.g., ghost cell 0 = index `num_cells + 0`). Ghost cell state is synthesized based on the boundary condition type:

- **WALL:** Mirror interior cell's depth, reverse normal velocity
- **NORMAL:** Copy interior cell's state (free outflow)
- **INFLOW:** Prescribed discharge
- **WLEVEL:** Prescribed water level

## 2. Manning's n Default

**DECIDED:** Teammate's discretion (proposed 0.03). Per-cell storage confirmed in Phase 1 decisions.

## 3. Cell Bed Elevation

**DECIDED:** Average of the 3 vertex z-values.

## 4. Boundary Condition Types

**DECIDED:** Edge-based boundary conditions (not cell-based), matching the ghost-cell approach.

```c
typedef enum {
    MESH_BC_INTERIOR = 0,   /* Internal edge */
    MESH_BC_WALL     = 1,   /* Closed/reflective wall */
    MESH_BC_NORMAL   = 2,   /* Normal condition — free outflow, zero-gradient */
    MESH_BC_INFLOW   = 3,   /* Prescribed discharge */
    MESH_BC_WLEVEL   = 4    /* Prescribed water level */
} Mesh2D_BCType;
```

Note: `NORMAL` (renamed from `OUTFLOW`) refers to the "normal condition" from open channel / free surface flow hydraulics — water leaves freely based on local flow conditions (zero-gradient extrapolation).

## 5. Spatial Indexing (mesh_query)

**DECIDED:** Deferred to Phase 4 (1D-2D Coupling). Not needed until the coupling module requires point-in-cell queries to map 1D node locations to 2D cells.

## 6. Triangle Orientation

**DECIDED:** `mesh2d_orient_cells()` is a separate explicit step, not called automatically inside `mesh2d_build_connectivity()`. This gives the caller control and makes debugging easier — if orientation is already correct (most Gmsh outputs), the step can be skipped.

## 7. Mesh Generation (NEW REQUIREMENT)

**DECIDED:** Built-in terrain-adaptive mesh generation is required. This is a pre-simulation step exposed as an independent API call.

**Inputs:**
1. Area of interest polygon (defines model boundary)
2. GeoTIFF file (terrain elevation / DEM)
3. User parameters: minimum triangle size, maximum triangle size

**Behavior:**
- Mesh adapts to terrain: fine triangles in areas of steep elevation change, coarse triangles in flat areas
- Triangle sizes clamped between user-specified min and max
- Output: mesh file on disk ready for the solver to consume

**Dependencies introduced:**
- GDAL library (for GeoTIFF reading)
- Gmsh library / API (for programmatic mesh generation with size fields)

**Phasing:** This requires Phase 1 research on terrain-adaptive meshing with Gmsh (size fields, GDAL integration). Mesh data structures and MSH 2.2 reader will proceed as Phase 2A. Mesh generation will be Phase 2B after research is complete.

---

## Data Structure Summary

The `Mesh2D` struct uses SoA layout with FP32 for all geometry:

| Array Group | Arrays | Size | Type |
|---|---|---|---|
| Vertices | `vert_x`, `vert_y`, `vert_z` | `[num_verts]` | `float` |
| Cells | `cell_verts` | `[num_cells * 3]` | `int` |
| Cells | `cell_edges` | `[num_cells * 3]` | `int` |
| Cells | `cell_neighbors` | `[num_cells * 3]` | `int` (-1 = boundary) |
| Cells | `cell_area`, `cell_cx`, `cell_cy`, `cell_z` | `[num_cells]` | `float` |
| Cells | `cell_manning` | `[num_cells]` | `float` |
| Edges | `edge_cells` | `[num_edges * 2]` | `int` (-1 = boundary) |
| Edges | `edge_verts` | `[num_edges * 2]` | `int` |
| Edges | `edge_nx`, `edge_ny`, `edge_mx`, `edge_my`, `edge_len` | `[num_edges]` | `float` |
| Edges | `edge_bc` | `[num_edges]` | `int` (Mesh2D_BCType) |
| Ghost | `ghost_edge`, `ghost_z` | `[num_ghost_cells]` | `int` / `float` |

## API Call Sequence

```
mesh2d_create(num_verts, num_cells)
  -> fill vert_x/y/z and cell_verts (from parser)
  -> mesh2d_orient_cells()          [explicit, separate step]
  -> mesh2d_build_connectivity()    [builds edges, neighbors]
  -> mesh2d_compute_geometry()      [areas, centroids, normals, lengths]
  -> assign edge_bc values          [from physical group tags]
  -> mesh2d_build_ghost_cells()     [creates ghost cells for boundary edges]
  -> mesh2d_validate()              [checks mesh integrity]
```
