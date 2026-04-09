# Phase 1 Architectural Decisions — SWMM2D

**Date:** 2026-03-22
**Author:** Architect teammate
**Status:** DRAFT — awaiting project lead approval

> **Note on Research input:** The Research teammate's literature review
> (`docs/research/phase1_literature_review.md`) was not yet available at the
> time of writing. The decisions below are based on established knowledge of
> GPU-accelerated shallow water solvers on unstructured meshes. If the
> literature review surfaces a strong reason to revise any decision, an
> amendment will be issued.

---

## Table of Contents

1. [Numerical Scheme](#1-numerical-scheme)
2. [Numerical Flux Function](#2-numerical-flux-function)
3. [Mesh Input Format](#3-mesh-input-format)
4. [Output / Results Format](#4-output--results-format)
5. [Module Structure](#5-module-structure)

---

## 1. Numerical Scheme

### Decision

Cell-centered finite volume method (FVM) on unstructured triangular meshes, with:

- **Spatial discretisation:** First-order cell-centered FVM (with an upgrade path to second-order MUSCL reconstruction)
- **Time integration:** Explicit forward Euler (with an upgrade path to SSP-RK2)
- **Wet/dry treatment:** Depth threshold with edge-based deactivation
- **Well-balanced property:** Surface-gradient method (hydrostatic reconstruction) to preserve lake-at-rest exactly

### Rationale

**Cell-centered (not vertex-centered):**

- Cell-centered FVM stores conserved variables (h, hu, hv) at triangle centroids. Each triangle is a control volume. This is the dominant approach in GPU-accelerated flood solvers.
- Vertex-centered schemes store unknowns at mesh vertices and use dual (median-dual or Voronoi-dual) control volumes. They are less natural on triangular meshes and complicate boundary condition handling.
- Cell-centered FVM maps directly to GPU parallelism: one work item per cell or per edge. No dual-mesh construction is needed.
- Flux computation is edge-based, with each internal edge shared by exactly two triangles. This is straightforward to parallelize.

**First-order initially:**

- First order is simpler to implement, debug, and verify. It is diffusive but stable.
- For flood modelling (urban/fluvial flooding with DEM-derived meshes), first-order accuracy is often sufficient given the dominant errors from terrain data and roughness uncertainty.
- Second-order MUSCL reconstruction with slope limiting can be added later as a clearly separable enhancement (it only changes how left/right states are computed at edges, without altering the flux function or time integration).

**Forward Euler time integration:**

- Simplest explicit method. One flux evaluation and one state update per time step.
- CFL-limited: the time step is constrained by `dt <= CFL * dx / (|u| + sqrt(gh))` where CFL < 1.0 (typically 0.5 for first-order).
- SSP-RK2 (two-stage strong-stability-preserving Runge-Kutta) doubles the work per time step but allows CFL up to 1.0, roughly halving the number of time steps. This is a natural upgrade when performance profiling warrants it. The code structure should accommodate this by separating the flux evaluation from the state update.

**Wet/dry treatment:**

- A depth threshold `h_dry` (e.g., 1e-4 m) below which a cell is considered dry. Momentum is zeroed for dry cells.
- Fluxes across edges where both cells are dry are skipped (zero flux).
- Edges where one cell is wet and the other is dry are handled by the Riemann solver with the dry cell having h=0, u=0, v=0. The hydrostatic reconstruction ensures this produces physically correct wetting fronts.
- This approach is standard in robust flood solvers and avoids the numerical difficulties of near-zero depth division.

**Well-balanced (hydrostatic reconstruction):**

- The 2D SWE with variable bed topography requires special treatment to avoid spurious flows over a flat water surface with varying bed elevation (the "lake at rest" or "C-property").
- The surface-gradient method reconstructs left/right water surface elevations at each edge, then converts back to depth. This ensures that a flat water surface produces zero net flux even over irregular topography.
- This is computed at FP32. The reconstruction computes `eta_L = z_L + h_L` and `eta_R = z_R + h_R`, applies a common interface elevation, then subtracts back to get effective depths. Because both cells share a common edge elevation for the reconstruction, cancellation errors are controlled.

### Alternatives Considered

| Alternative | Why rejected |
|---|---|
| Vertex-centered FVM | Dual mesh construction adds complexity; less GPU-friendly; less common in flood modelling |
| Second-order from the start | Premature optimization; adds slope limiter complexity; first-order sufficient for initial validation |
| Implicit/semi-implicit time integration | Requires linear system solves on GPU (SpMV, preconditioners); massive implementation complexity; explicit methods are standard for GPU flood solvers |
| Godunov-type with exact Riemann solver | Expensive; iterative; not GPU-friendly. Approximate solvers are standard. |

### Implementation Implications

- The mesh module must provide: cell areas, edge lengths, edge unit outward normals, left/right cell indices per edge, cell-to-edge connectivity, bed elevation per cell (or per vertex, interpolated to edges for hydrostatic reconstruction).
- The solver stores three conserved variables per cell: `h`, `hu`, `hv` (all FP32).
- Bed elevation `z` is stored per cell (FP32), constant during simulation.
- The GPU kernel structure is: (1) compute fluxes at all edges, (2) update cell states. These are two separate kernel launches per time step (forward Euler) or four launches for SSP-RK2.
- CFL-based adaptive time stepping is computed on CPU via a reduction kernel that finds the minimum stable time step across all wet cells.

---

## 2. Numerical Flux Function

### Decision

**HLLC (Harten-Lax-van Leer-Contact) approximate Riemann solver** for the inter-cell numerical flux.

### Rationale

The flux function computes the numerical flux `F(U_L, U_R, n)` at each edge given left and right states and the edge normal. The key requirements are:

1. **Robustness with wet/dry fronts** — must handle h=0 on one side without crashing
2. **Accuracy** — should resolve contact discontinuities (shear waves) as well as gravity waves
3. **GPU-friendliness** — branch-free or low-branch; no iterative loops; fixed computational cost per edge
4. **Simplicity** — implementable in a single, self-contained kernel function

**Why HLLC over HLL:**

- HLL (two-wave solver) is simpler but excessively diffusive on contact/shear waves. It smears out velocity discontinuities. For 2D flood modelling where flow fields meet at different angles (e.g., around buildings), this matters.
- HLLC adds a middle wave (the contact wave) that correctly captures shear. The additional complexity is modest: one extra wave speed estimate and a few more arithmetic operations.

**Why HLLC over Roe:**

- Roe's solver requires an entropy fix to avoid expansion shocks and special handling for zero-depth states. It involves computing eigenvalues and matrix operations that are more complex on GPU.
- HLLC is naturally entropy-satisfying (no fix needed) and handles dry states gracefully with the wave speed estimates.

**Wave speed estimates:**

Use the standard estimates from Toro (2001) / Batten et al. (1997):

```
a_L = sqrt(g * h_L),  a_R = sqrt(g * h_R)
S_L = min(u_L - a_L, u_star - a_star)
S_R = max(u_R + a_R, u_star + a_star)
```

where `u_star` and `a_star` are Roe-averaged values, or simply:

```
S_L = min(u_L - a_L, u_R - a_R)
S_R = max(u_L + a_L, u_R + a_R)
```

The simpler wave speed estimates (second form) are preferred initially for their branch-free nature and robustness. They are slightly more diffusive but completely avoid the need for Roe averages.

**Dry-state handling:**

When one side is dry (h < h_dry):
- Set the dry side velocity to zero
- Wave speed estimates remain valid (a = 0 for the dry side)
- The HLLC solver naturally produces the correct rarefaction fan for dam-break over dry bed

### Alternatives Considered

| Alternative | Why rejected |
|---|---|
| HLL | Too diffusive on contact/shear waves; loses velocity structure |
| Roe | Needs entropy fix; more complex eigendecomposition; fragile at dry states |
| Exact Riemann solver | Iterative (Newton); variable cost per edge; not GPU-friendly |
| Rusanov/Lax-Friedrichs | Excessively diffusive; acceptable only as a debugging baseline |
| Central-upwind (Kurganov-Tadmor) | Viable alternative; semi-discrete approach mixes spatial and temporal discretisation differently; less standard on unstructured triangular meshes |

### Implementation Implications

- The HLLC flux function is implemented as a device function (OpenCL helper function) called from the edge-flux kernel.
- Input: left/right states (h, hu, hv), edge unit normal (nx, ny), gravity constant g.
- Output: three flux components (mass flux, x-momentum flux, y-momentum flux).
- The normal/tangential velocity decomposition is: `un = u*nx + v*ny`, `ut = -u*ny + v*nx`. The HLLC solver operates on the normal flux, then rotates back.
- All arithmetic is FP32. The `sqrt()` calls use `native_sqrt()` or `half_sqrt()` on GPU for speed where compiler options permit (`-cl-fast-relaxed-math`).

---

## 3. Mesh Input Format

### Decision

**Gmsh MSH format version 2.2 (ASCII)** as the primary mesh input format.

### Rationale

The 2D module needs to read an unstructured triangular mesh with:
- Vertex coordinates (x, y, z — where z is bed elevation)
- Triangle-to-vertex connectivity
- Boundary condition tags (physical groups identifying open/closed/inflow/outflow boundaries)

**Why Gmsh MSH 2.2:**

1. **Open-source ecosystem:** Gmsh is the most widely used open-source mesh generator. It is free, actively maintained, and runs on all platforms. Users can generate meshes with a GUI or via the Gmsh scripting language / Python API.

2. **Simple ASCII format:** MSH 2.2 is a well-documented, line-oriented ASCII format that is straightforward to parse in C with `fscanf` / `fgets` + `sscanf`. No external library dependencies.

3. **Contains all required information:**
   - `$Nodes` section: node ID, x, y, z coordinates
   - `$Elements` section: element ID, element type (triangles = type 2), physical group tags, vertex list
   - `$PhysicalNames` section: maps physical group IDs to human-readable names (e.g., "wall", "inflow", "outflow")

4. **Boundary conditions via physical groups:** Gmsh physical groups are the standard way to tag boundary edges and regions. The parser reads these tags and maps them to SWMM2D boundary condition types.

5. **Wide tool support:** Many other mesh tools can export to Gmsh format, and conversion tools (meshio, etc.) support it.

**Why version 2.2 (not 4.x):**

- MSH 2.2 is simpler to parse. The format is flat: one node per line, one element per line, fixed column layout.
- MSH 4.x introduced entity blocks, parametric coordinates, and a more complex hierarchical structure. The additional features are not needed for our use case.
- MSH 2.2 is the "legacy" format but is still fully supported by Gmsh (use `gmsh -format msh2` or `Mesh.MshFileVersion = 2.2` in the `.geo` file).
- Almost every mesh conversion tool supports MSH 2.2.

**What the parser needs to extract:**

1. Read all nodes: store (x, y, z) per vertex. z is bed elevation.
2. Read all triangular elements (type 2): store three vertex indices per triangle, plus physical group tag.
3. Read line elements (type 1) on physical groups tagged as boundaries: these define boundary edges.
4. Build edge connectivity from the triangle-vertex table (internal operation, not read from file).
5. Map physical group tags to boundary condition types via a configuration section in the SWMM input file or a separate mapping file.

### Alternatives Considered

| Alternative | Why rejected |
|---|---|
| MSH 4.x | More complex parser for no additional benefit; entity-block structure adds parsing complexity |
| VTK / VTU | Primarily an output/visualization format; not a natural mesh input format; XML parsing in C is heavy |
| Triangle (.node/.ele/.poly) | Simple but limited: no physical group tags for boundary conditions; less widely used outside academic settings |
| CGNS | Overkill; requires HDF5 library dependency; aimed at CFD-scale problems |
| GeoJSON | Not a mesh format; would need custom schema; JSON parsing in C is non-trivial |
| Custom binary format | No ecosystem support; users cannot generate meshes easily |

### Implementation Implications

- The I/O module implements a Gmsh MSH 2.2 parser: ~300-500 lines of C code, no external dependencies.
- The parser reads the file in a single pass, allocating arrays for nodes and elements.
- After parsing, the mesh module builds the internal edge-based data structure (edge list, cell-to-edge, edge-to-cell mappings) needed by the solver.
- The boundary condition mapping (physical group name to BC type) can be specified in the SWMM input file's `[2D_MESH]` section or in a separate small configuration file alongside the `.msh` file.

---

## 4. Output / Results Format

### Decision

**Custom binary format with a fixed header, per-timestep frames, and an offset index** — designed for incremental writes, random access by time step, and post-processing with Python tools.

### Rationale

The 2D solver produces large time-varying datasets: for each output time step, every cell has depth (h), velocity components (vx, vy), and optionally water surface elevation (eta = z + h). A mesh with 500,000 cells writing at 60-second intervals over a 6-hour event produces ~6.5 GB of raw FP32 data (4 variables * 4 bytes * 500k cells * 360 steps). The output format must handle this efficiently.

**Requirements:**

1. **Incremental writes / crash safety:** Data is written frame-by-frame during the simulation. If the engine crashes, all completed frames are recoverable. This rules out formats that require a finalization step (e.g., writing a footer or updating a header count).

2. **Random access by time step:** Post-processing tools should be able to read frame N without scanning frames 0..N-1. This requires either fixed-size frames or a frame offset index.

3. **Compact storage:** FP32 for field data. No per-cell metadata repeated every frame.

4. **Simple C implementation:** No external library dependencies for the writer. The writer is a small module (~200-300 lines of C).

5. **Python-readable:** Post-processing and visualization happen in Python. The format must be easy to read with numpy/struct.

**Format design:**

```
[Header]
  Magic bytes: "S2D\0" (4 bytes)
  Version: uint32 (= 1)
  Num cells: uint32
  Num output variables: uint32
  Variable IDs: uint32[] (e.g., 0=depth, 1=vx, 2=vy, 3=wse)
  Mesh file path: null-terminated string (relative path to the .msh file)
  Header size: uint32 (byte offset to first frame — allows header extensions)

[Frame 0]
  Time: float64 (simulation time in seconds — FP64 for long simulations)
  Data: float32[num_vars * num_cells] (interleaved per variable, not per cell)
     i.e., [h_cell0, h_cell1, ..., h_cellN, vx_cell0, ..., vx_cellN, vy_cell0, ..., vy_cellN]

[Frame 1]
  ...

[Frame Index] (written at end of simulation, or on clean shutdown)
  Num frames: uint32
  Offsets: int64[num_frames] (byte offset of each frame from start of file)
  Index marker: "IDX\0" (4 bytes) — signals that the index is present
```

**Crash recovery:** If the index at the end is missing (crash), a recovery tool or the Python reader scans forward from the header, reading frame-by-frame using the known frame size (`8 + 4 * num_vars * num_cells` bytes). Since frame size is fixed and known from the header, this scan is trivial.

**Variable-by-variable layout (not cell-by-cell):** Storing all values of one variable contiguously per frame allows efficient reading of a single variable across all cells (e.g., "give me all depths at time T") without skipping interleaved data. This matches numpy's default C-contiguous array layout.

### Alternatives Considered

| Alternative | Why rejected |
|---|---|
| NetCDF | Requires the netCDF-C library (plus HDF5 dependency). Adds significant build complexity. Would be the natural choice if we could accept the dependency, but we prioritize zero external dependencies for the core engine. A separate Python post-processor can convert our binary format to NetCDF. |
| HDF5 | Same dependency concern as NetCDF. Also, HDF5's internal chunking and compression add write latency that conflicts with real-time incremental output. |
| CSV / text | Unacceptably large file sizes; slow to write and parse; no random access. |
| GeoParquet | Excellent for geospatial analytics but requires Arrow/Parquet C library; column-oriented storage is not a natural fit for frame-by-frame simulation output. Better suited as a post-processing export format. |
| XDMF + HDF5 | Standard for FEM visualization (ParaView), but again requires HDF5. We can provide a Python converter from our binary format to XDMF+HDF5 for ParaView users. |
| SWMM's own binary format (output.c) | Tightly coupled to the 1D object model (nodes, links, subcatchments). Not suitable for cell-based 2D field data. |

### Implementation Implications

- The I/O module implements a binary writer (~200-300 lines of C). Opened at simulation start, one `fwrite` call per frame, index written at `swmm_end` or on clean shutdown.
- A companion Python package (outside the C engine, in a `tools/` or `python/` directory) provides a reader class that memory-maps the file and returns numpy arrays.
- For ParaView visualization, the Python package includes a converter to XDMF+HDF5 or VTK formats.
- The mesh geometry is not repeated in the output file — the reader loads the `.msh` file referenced in the header to get cell coordinates and connectivity.

---

## 5. Module Structure

### Decision

The `src/swmm2d/` directory is organized into five subdirectories with clear ownership boundaries and a header convention that mirrors the 1D engine's approach (one public header per subdirectory).

### Directory Layout

```
src/swmm2d/
  swmm2d.h            -- Public API for the 2D module (called by 1D engine or CLI)
  swmm2d.c            -- Top-level 2D simulation control

  gpu/                 -- GPU abstraction layer [EXISTING]
    gpu.h              -- Backend-agnostic GPU interface (opaque handles)
    gpu_opencl.c       -- OpenCL 1.2 backend implementation

  mesh/                -- Mesh data structures and operations
    mesh.h             -- Public mesh interface (types, create/destroy, accessors)
    mesh.c             -- Mesh construction, edge building, connectivity
    mesh_query.c       -- Spatial queries (point-in-cell, cell neighbors)

  solver/              -- 2D SWE solver
    solver.h           -- Public solver interface (init, step, finalize)
    solver.c           -- Solver orchestration (time stepping, CFL, kernel dispatch)
    flux_hllc.cl       -- OpenCL kernel: HLLC flux computation at edges
    update.cl          -- OpenCL kernel: cell state update from accumulated fluxes
    reduction.cl       -- OpenCL kernel: min-reduction for CFL time step

  coupling/            -- 1D-2D interface
    coupling.h         -- Public coupling interface
    coupling.c         -- Volume exchange logic (node overflow, inlet capture)

  io/                  -- Input parsing and result output
    io.h               -- Public I/O interface
    mesh_reader.c      -- Gmsh MSH 2.2 parser
    result_writer.c    -- Binary result output (frame-based)
```

### Header Convention

Each subdirectory exposes exactly one public header (`mesh.h`, `solver.h`, `coupling.h`, `io.h`). Internal implementation details use `static` functions or file-scoped declarations. No `_internal.h` headers unless complexity demands it.

The top-level `swmm2d.h` includes only what external callers need. Internal modules include each other's public headers as needed (e.g., `solver.c` includes `mesh.h` and `gpu.h`).

### Key Data Structures (Conceptual)

These are the core structs that flow between modules:

**Mesh2D** (defined in `mesh.h`):

```c
typedef struct {
    int    num_cells;       // Number of triangles
    int    num_edges;       // Number of unique edges
    int    num_verts;       // Number of vertices

    // Vertex data (SoA layout)
    float *vert_x;          // [num_verts] vertex x-coordinates
    float *vert_y;          // [num_verts] vertex y-coordinates
    float *vert_z;          // [num_verts] vertex bed elevation

    // Cell data (SoA layout)
    int   *cell_verts;      // [num_cells * 3] vertex indices per cell
    float *cell_area;       // [num_cells] cell area
    float *cell_z;          // [num_cells] cell bed elevation (avg of vertices)
    int   *cell_edges;      // [num_cells * 3] edge indices per cell
    int   *cell_bc;         // [num_cells] boundary condition type (0 = interior)

    // Edge data (SoA layout)
    int   *edge_cells;      // [num_edges * 2] left/right cell indices (-1 for boundary)
    float *edge_nx;         // [num_edges] edge outward normal x (w.r.t. left cell)
    float *edge_ny;         // [num_edges] edge outward normal y
    float *edge_len;        // [num_edges] edge length
    float *edge_z;          // [num_edges] edge bed elevation (for hydrostatic recon)
    int   *edge_bc;         // [num_edges] boundary condition type (0 = interior)
} Mesh2D;
```

**Solver2D** (defined in `solver.h`):

```c
typedef struct {
    const Mesh2D *mesh;     // Reference to mesh (not owned)
    GPU_Context  *gpu;      // GPU context

    // GPU buffers for cell state (conserved variables)
    GPU_Buffer *buf_h;      // [num_cells] water depth
    GPU_Buffer *buf_hu;     // [num_cells] x-momentum (h * u)
    GPU_Buffer *buf_hv;     // [num_cells] y-momentum (h * v)

    // GPU buffers for mesh geometry (uploaded once)
    GPU_Buffer *buf_cell_area;
    GPU_Buffer *buf_cell_z;
    GPU_Buffer *buf_edge_cells;
    GPU_Buffer *buf_edge_nx;
    GPU_Buffer *buf_edge_ny;
    GPU_Buffer *buf_edge_len;
    GPU_Buffer *buf_edge_z;

    // GPU buffers for flux accumulation
    GPU_Buffer *buf_flux_h;  // [num_cells] net mass flux into cell
    GPU_Buffer *buf_flux_hu; // [num_cells] net x-momentum flux
    GPU_Buffer *buf_flux_hv; // [num_cells] net y-momentum flux

    // Compiled GPU program and kernels
    GPU_Program *program;
    GPU_Kernel  *kern_flux;
    GPU_Kernel  *kern_update;
    GPU_Kernel  *kern_cfl;

    // Time stepping
    float  cfl_number;       // CFL coefficient (e.g., 0.5)
    float  dt;               // Current time step (seconds)
    double sim_time;          // Current simulation time (FP64 for accumulation)

    // Mass balance (FP64 on CPU)
    double total_volume;
    double volume_in;
    double volume_out;

    // Parameters
    GPU_Buffer *buf_manning_n; // [num_cells] per-cell Manning's n
    float  h_dry;            // Dry depth threshold (m)
    float  gravity;          // Gravitational acceleration (m/s^2)
} Solver2D;
```

### Module Interaction Flow

```
                  swmm2d.c (orchestrator)
                 /    |    \        \
           mesh.h  solver.h  io.h  coupling.h
              |       |        |       |
           mesh.c  solver.c  mesh_reader.c  coupling.c
                    |         result_writer.c
                  gpu.h
                    |
                gpu_opencl.c
```

**Initialization sequence:**
1. `io/mesh_reader.c` reads the `.msh` file and populates a `Mesh2D` struct
2. `mesh/mesh.c` builds edge connectivity from the triangle-vertex table
3. `solver/solver.c` uploads mesh geometry to GPU and initializes state buffers
4. `coupling/coupling.c` maps 1D node locations to 2D mesh cells

**Per-timestep sequence (called from the 1D routing loop):**
1. `coupling.c` reads 1D node overflow volumes, converts to 2D source terms
2. `solver.c` executes: CFL reduction -> flux kernel -> update kernel
3. `coupling.c` reads 2D depths at inlet locations, computes capture volumes, feeds back to 1D
4. `io/result_writer.c` writes a frame if the output interval has elapsed

### CMake Integration

The existing `CMakeLists.txt` already collects sources with `file(GLOB ...)`. The subdirectory sources should be collected explicitly to maintain clarity:

```cmake
file(GLOB SWMM_2D_MESH_SRC    ${PROJECT_SOURCE_DIR}/src/swmm2d/mesh/*.c)
file(GLOB SWMM_2D_SOLVER_SRC  ${PROJECT_SOURCE_DIR}/src/swmm2d/solver/*.c)
file(GLOB SWMM_2D_COUPLING_SRC ${PROJECT_SOURCE_DIR}/src/swmm2d/coupling/*.c)
file(GLOB SWMM_2D_IO_SRC      ${PROJECT_SOURCE_DIR}/src/swmm2d/io/*.c)
```

OpenCL kernel source files (`.cl`) should be installed alongside the executable or embedded as string constants in the C source at build time using a CMake custom command.

---

## Cross-Cutting Concerns

### Boundary Conditions

The solver supports the following boundary condition types, tagged via Gmsh physical groups:

| Type | Gmsh tag name | Behavior |
|---|---|---|
| Closed wall | `wall` | Reflective BC: normal velocity = 0, tangential velocity preserved |
| Open outflow | `outflow` | Transmissive BC: zero-gradient extrapolation of all variables |
| Water level | `waterlevel` | Prescribed depth (e.g., tidal boundary) |
| Inflow | `inflow` | Prescribed discharge per unit width |

Boundary conditions are applied at boundary edges (edges with only one adjacent cell). The ghost-cell approach is used: the "missing" cell state is synthesized based on the BC type, then the standard HLLC flux function is applied. This keeps the flux kernel uniform — no special boundary kernel needed.

### Friction Source Term

Manning's friction is applied as a semi-implicit source term in the update kernel:

```
hu_new = hu_new / (1 + dt * g * n^2 * |u| / h^(4/3))
hv_new = hv_new / (1 + dt * g * n^2 * |v| / h^(4/3))
```

where `|u| = sqrt(u^2 + v^2)` uses the old time-step velocity. Semi-implicit treatment avoids the CFL restriction that explicit friction would impose at shallow depths. Manning's n is stored per-cell, uploaded to GPU as a buffer.

### Units

The 2D solver operates internally in SI units (meters, seconds, m/s, m^3/s). Unit conversion to/from SWMM's internal US customary units happens at the 1D-2D coupling boundary in `coupling.c`. This keeps the 2D solver clean and unit-system-independent.

### Error Handling

Functions return error codes (int, 0 = success, negative = error) following the pattern established by `gpu.h`. No exceptions (this is C). Error messages are written to the SWMM report file via the 1D engine's reporting mechanism.

---

## Open Questions for Research / Project Lead

1. **Per-cell Manning's n:** **DECIDED** — Manning's n is stored per-cell from the start. Input source (mesh file attribute, separate roughness map, or region-based assignment) to be determined.

2. **Rainfall on 2D domain:** **DECIDED** — For POC: only 1D node overflow → 2D mesh and 2D mesh → 1D nodes (inlet capture). Post-POC: add direct rainfall on 2D mesh cells that don't overlap with 1D subcatchments.

3. **Maximum mesh size:** **DECIDED** — No hard limit. Design for large meshes from the start. GPU memory strategy should auto-detect available VRAM and handle allocation accordingly.

4. **Kernel source embedding:** **DECIDED** — Embed `.cl` kernel source as C string constants at build time by default (simpler deployment). CMake option `SWMM2D_EXTERNAL_KERNELS` enables loading `.cl` files from disk at runtime for development/debugging.

---

## Summary Table

| Decision | Choice | Key Driver |
|---|---|---|
| FVM type | Cell-centered on triangles | GPU parallelism; standard approach |
| Spatial order | First-order (MUSCL upgrade path) | Simplicity; sufficient for flood modelling |
| Time integration | Forward Euler (SSP-RK2 upgrade path) | Simplicity; explicit = GPU-friendly |
| Flux function | HLLC | Robust wet/dry; resolves shear waves; GPU-friendly |
| Well-balanced | Hydrostatic reconstruction | Preserves lake-at-rest; standard |
| Mesh input | Gmsh MSH 2.2 (ASCII) | Open-source; simple to parse in C; has BC tags |
| Output format | Custom binary (frame-indexed) | Zero dependencies; crash-safe; random access |
| Module layout | 5 subdirectories with public headers | Clear ownership; clean interfaces |
