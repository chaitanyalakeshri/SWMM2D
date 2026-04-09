# Phase 3 Solver Implementation Decisions -- SWMM2D

**Date:** 2026-03-23
**Author:** Architect teammate
**Status:** DRAFT -- awaiting project lead approval

> These decisions cover six implementation details for the Phase 3 Solver and
> I/O work.  They build on the Phase 1 architectural decisions
> (`phase1_decisions.md`) and the Phase 2 mesh module (`src/swmm2d/mesh/`).

---

## Table of Contents

1. [Kernel Embedding Strategy](#1-kernel-embedding-strategy)
2. [Edge Flux Buffer Layout](#2-edge-flux-buffer-layout)
3. [Ghost Cell State Buffers](#3-ghost-cell-state-buffers)
4. [CFL Reduction Approach](#4-cfl-reduction-approach)
5. [Boundary Condition Value Passing](#5-boundary-condition-value-passing)
6. [Solver2D Struct Ownership](#6-solver2d-struct-ownership)

---

## 1. Kernel Embedding Strategy

### Decision

**CMake custom command** that auto-generates `kernels_source.h` from `.cl` files
at build time.

### Rationale

Phase 1 decided to embed `.cl` kernel source as C string constants.  The
question is *how* the embedding happens.

A CMake custom command (`add_custom_command`) runs a small script (or CMake's
`file(READ)` + `configure_file`) that reads each `.cl` file and writes a
header containing:

```c
static const char KERNELS_CL_SOURCE[] = "...escaped source...";
```

**Why auto-generate, not manually maintain:**

- **Single source of truth.** The `.cl` files remain normal, syntax-highlighted
  OpenCL C files.  Developers edit `.cl` files with proper editor support
  (syntax highlighting, linting).  The build system converts them.
- **No drift risk.** A manually maintained header inevitably drifts from the
  `.cl` source.  Auto-generation eliminates that class of bug entirely.
- **Low complexity.** The CMake custom command is ~15 lines.  It uses
  `file(READ)` to read the `.cl` file into a CMake variable, escapes
  backslashes/quotes/newlines, and writes a `.h` file via `configure_file`.
  No external tool (Python, xxd) is required.
- **Rebuild correctness.** CMake's dependency tracking ensures `kernels_source.h`
  is regenerated whenever any `.cl` file changes.

**The `SWMM2D_EXTERNAL_KERNELS` option** (decided in Phase 1) remains: when
enabled, the solver loads `.cl` files from disk at runtime instead of using
the embedded string.  This is for development/debugging only.

### Implementation for Solver teammate

- Place kernel files at:
  - `src/swmm2d/solver/kernels.cl` (main file, can `#include` sub-files if needed)
- CMake generates: `${CMAKE_BINARY_DIR}/generated/kernels_source.h`
- Solver code: `#include "kernels_source.h"` and passes `KERNELS_CL_SOURCE`
  to `gpu_program_build()`.
- Add `${CMAKE_BINARY_DIR}/generated` to `target_include_directories`.

---

## 2. Edge Flux Buffer Layout

### Decision

**Option A -- Single interleaved buffer** of size `[num_edges * 3]`.

Access pattern: `edge_flux[eid * 3 + 0]` = F_h, `edge_flux[eid * 3 + 1]` = F_hu,
`edge_flux[eid * 3 + 2]` = F_hv.

### Rationale

**GPU memory coalescing.** The flux kernel is launched with one work item per
edge.  Each work item writes exactly 3 consecutive floats.  With an interleaved
layout `[F_h_0, F_hu_0, F_hv_0, F_h_1, F_hu_1, F_hv_1, ...]`, adjacent work
items write to adjacent 12-byte regions.  On GPUs with 128-byte cache lines,
this produces coalesced writes -- 10-11 writes per cache line rather than
scattering across 3 separate buffers.

The update kernel reads fluxes per-edge (iterating over the 3 edges of each
cell), so it also benefits from the 3 values being contiguous in memory
(single cache line fetch per edge).

**Kernel argument count.** One buffer argument instead of three.  With the
number of buffers the solver already manages (h, hu, hv, cell_area, cell_z,
edge_cells, edge_nx, edge_ny, edge_len, edge_z, edge_bc, manning_n), keeping
the argument count down matters for readability and the OpenCL argument limit
(which is typically 256 bytes of total argument size).

**Code clarity.** The stride-3 access `flux[eid*3+k]` is a common GPU pattern
and is self-documenting.

### Alternative rejected

Three separate buffers would give perfect coalescing for a hypothetical kernel
that reads *only* F_h across all edges -- but no such kernel exists in our
design.  The flux kernel writes all three and the update kernel reads all three
per edge, so interleaved is the natural layout.

### Implementation for Solver teammate

- Allocate one `GPU_Buffer *buf_edge_flux` of size `num_edges * 3 * sizeof(float)`.
- The flux kernel writes `flux[eid*3+0..2]`.
- The update kernel reads `flux[eid*3+0..2]`.
- Update the `Solver2D` struct to have `buf_edge_flux` instead of three
  separate `buf_flux_h/hu/hv`.

**Note:** The Phase 1 Solver2D struct sketch showed three separate buffers
`buf_flux_h`, `buf_flux_hu`, `buf_flux_hv` sized `[num_cells]` for
*accumulated* cell fluxes.  The actual design uses *per-edge* fluxes (the
update kernel scatters them to cells).  This decision supersedes the Phase 1
sketch.

---

## 3. Ghost Cell State Buffers

### Decision

**Option A -- Extended buffers.** Allocate h/hu/hv buffers for
`num_cells + num_ghost_cells` elements.  Ghost cell states occupy indices
`[num_cells .. num_cells + num_ghost - 1]`.

### Rationale

**Kernel simplicity (no branching).** The flux kernel reads left and right
cell states from `h[cell_L]` and `h[cell_R]`.  With extended buffers,
`cell_R` can be a ghost index (>= num_cells) and the same array access works.
No `if (cell_R >= num_cells) { read from ghost buffer }` branch is needed.

This is critical for GPU performance.  Divergent branching within a warp/
wavefront forces serialization.  Boundary edges are typically a small fraction
of total edges, but they are not contiguous in the edge list, so boundary and
interior edges will share warps.  Branch-free code avoids the penalty entirely.

**Memory layout consistency with mesh module.** The mesh module already uses
this convention: `mesh2d_build_ghost_cells()` assigns ghost cell indices
starting at `num_cells` and stores them in `edge_cells[eid*2+1]`.  The solver
buffers simply mirror this indexing.

**Negligible memory overhead.** Ghost cells are typically 1-5% of total cells
(only boundary edges).  For a 500k-cell mesh with ~2k boundary edges, the
extra memory is `2000 * 3 * 4 bytes = 24 KB` -- trivial.

### Implementation for Solver teammate

- Allocate `buf_h`, `buf_hu`, `buf_hv` with size
  `(num_cells + num_ghost_cells) * sizeof(float)`.
- Before each flux kernel launch, run a ghost-cell kernel (or host-side write)
  that fills `h[num_cells+k]`, `hu[num_cells+k]`, `hv[num_cells+k]` based on
  BC type and interior cell state.  This is a small kernel over
  `num_ghost_cells` work items.
- Also allocate `buf_cell_z` and `buf_cell_area` with extended size.
  Ghost z values come from `mesh->ghost_z`.  Ghost areas are unused by the
  update kernel (ghost cells are not updated), but having the buffer be the
  right size avoids out-of-bounds reads if the flux kernel references them.

---

## 4. CFL Reduction Approach

### Decision

**Option C -- GPU reduction for production, CPU fallback when OpenCL is not
available.** However, for the initial Phase 3 implementation, start with
**Option B (CPU readback)** and add the GPU reduction as a performance
optimization before Phase 3 completion.

### Rationale

**Phase 3 priority is correctness, not peak performance.** The CPU readback
approach is straightforward:

1. After the update kernel, read back `h`, `hu`, `hv` to host memory.
2. Loop over all cells on CPU, compute `dt_i = dx_i / (|u_i| + sqrt(g * h_i))`,
   find the minimum.
3. Use `dt = CFL * min(dt_i)`.

This requires a GPU-to-CPU transfer of `3 * num_cells * 4 bytes` per time step.
For 500k cells that is 6 MB per step -- significant at thousands of steps per
second, but acceptable for initial development and validation.

**The GPU reduction will be added before Phase 3 sign-off.** A standard
two-pass parallel min-reduction is well-understood:

1. Each work item computes its local `dt_i`.
2. Work-group reduction via local memory produces one minimum per work group.
3. A second kernel (or CPU scan of ~256-1024 work-group results) finds the
   global minimum.

This eliminates the 6 MB readback, replacing it with a ~4 KB readback (one
float per work group).

**CPU fallback for `SWMM2D_GPU_BACKEND=none`:** When there is no GPU, the
entire solver runs on CPU, so the CFL computation is naturally part of the
CPU update loop.  No separate reduction needed.

### Implementation for Solver teammate

1. **First:** Implement CPU-side CFL after `gpu_buffer_read` of h/hu/hv.
   This lets you validate the solver end-to-end.
2. **Then:** Add `reduction.cl` with a parallel min kernel.  The solver
   dispatches it after the update kernel and reads back a small result buffer.
3. The `Solver2D` struct needs:
   - `GPU_Buffer *buf_cfl_block` -- per-work-group minimums (small buffer)
   - `float *host_cfl_block` -- host-side staging for readback
4. The host-side final reduction over work-group results is a simple loop
   (~256 iterations) -- no need for a second GPU kernel.

---

## 5. Boundary Condition Value Passing

### Decision

**Option B -- Per-edge BC value buffers.**

### Rationale

**Phase 4 requires per-edge values and retrofitting is expensive.** In Phase 4
(1D-2D coupling), each 1D node that surcharges will inject overflow into
specific 2D boundary edges.  Different nodes will have different overflow
depths/discharges at the same time step.  If the solver only supports a single
global inflow value, Phase 4 would require a significant kernel refactor.

**The implementation cost difference is small.**  Two additional GPU buffers:

- `buf_bc_value_h[num_ghost_cells]` -- prescribed depth (for WLEVEL) or
  discharge-derived depth (for INFLOW)
- `buf_bc_value_q[num_ghost_cells]` -- prescribed unit discharge (for INFLOW)

The ghost cell kernel reads `bc_type` from the edge and looks up the
corresponding value from these buffers.  For WALL and OUTFLOW BCs, the values
are ignored (the ghost state is computed from the interior cell).

**Simple test cases still work.** For Phase 3 testing with uniform boundary
conditions, the solver initialization simply fills all INFLOW ghost entries
with the same value and all WLEVEL ghost entries with the same value.  The
per-edge machinery is there but happens to have uniform data.

### Implementation for Solver teammate

- Add to `Solver2D`:
  - `GPU_Buffer *buf_bc_values` -- size `num_ghost_cells * 2 * sizeof(float)`,
    interleaved as `[h_prescribed, q_prescribed]` per ghost cell.
  - Host-side array `float *host_bc_values` for setting values before upload.
- The ghost cell kernel signature:
  ```
  kernel void ghost_cells(
      global float *h, global float *hu, global float *hv,
      global const float *cell_z,
      global const int *ghost_edge,
      global const int *edge_cells,
      global const int *edge_bc,
      global const float *edge_nx,
      global const float *edge_ny,
      global const float *bc_values,
      int num_cells, int num_ghost_cells)
  ```
- For each ghost cell `k`, the kernel reads `bc_type = edge_bc[ghost_edge[k]]`,
  then applies:
  - WALL: reflect normal velocity, copy tangential velocity and depth
  - OUTFLOW: copy interior state (zero-gradient)
  - WLEVEL: set `h = bc_values[k*2+0] - cell_z[ghost_idx]` (prescribed eta
    minus bed), `hu = hu_interior`, `hv = hv_interior`
  - INFLOW: set from `bc_values[k*2+1]` (prescribed unit discharge)

---

## 6. Solver2D Struct -- What is Owned vs Referenced

### Decision

**The solver allocates and owns host-side staging buffers** for h, hu, hv
readback.  The caller does not provide them.

### Rationale

**Encapsulation.** The solver knows when it needs to read back data (for CFL
computation, for result output, for coupling).  It should own the memory it
uses for these transfers.  Requiring the caller to pre-allocate staging buffers
leaks implementation details (buffer sizes, when readback happens) into the
caller's code.

**Lifetime management.** The staging buffers must live as long as the solver.
If the caller provides them, the solver must trust they remain valid -- an
unnecessary fragility.  Solver-owned buffers are allocated in `solver2d_init`
and freed in `solver2d_destroy`.

**Result output integration.** The I/O module's `result_writer` needs cell
data (h, vx, vy) at output intervals.  Rather than the orchestrator manually
coordinating readback and passing pointers, the solver provides an accessor:

```c
int solver2d_get_state(const Solver2D *solver,
                       float **out_h, float **out_hu, float **out_hv);
```

This returns pointers to the solver's internal staging buffers, valid until
the next `solver2d_step` call.  The I/O writer calls this to get data for
a frame.

### Ownership summary

| Resource | Owned by | Notes |
|---|---|---|
| `Mesh2D *mesh` | Caller | Solver holds `const Mesh2D *` reference |
| `GPU_Context *gpu` | Caller | Solver holds a non-const reference (enqueues work) |
| `GPU_Buffer *buf_h/hu/hv` | Solver | Allocated in init, freed in destroy |
| `GPU_Buffer *buf_edge_flux` | Solver | Allocated in init, freed in destroy |
| `GPU_Buffer *buf_*` (geometry) | Solver | Uploaded from mesh in init, freed in destroy |
| `GPU_Program`, `GPU_Kernel` | Solver | Compiled in init, freed in destroy |
| `float *host_h/hu/hv` | Solver | Staging buffers for readback |
| `float *host_bc_values` | Solver | BC value staging, set by caller via API, uploaded by solver |

### Implementation for Solver teammate

- `solver2d_init` allocates `host_h`, `host_hu`, `host_hv` arrays of size
  `(num_cells + num_ghost_cells) * sizeof(float)`.
- `solver2d_destroy` frees them.
- `solver2d_get_state` triggers a `gpu_buffer_read` if the host buffers are
  stale (dirty flag), then returns pointers.  This avoids redundant readbacks
  if called multiple times between steps.
- For BC values: provide `solver2d_set_bc_values(Solver2D *solver, const float *values)`
  that copies into `host_bc_values` and marks them for upload at the next step.

---

## Summary Table

| Decision | Choice | Key Driver |
|---|---|---|
| Kernel embedding | CMake auto-generate from .cl files | Single source of truth; no drift |
| Edge flux layout | Single interleaved buffer [num_edges * 3] | Coalesced GPU access; fewer kernel args |
| Ghost cell buffers | Extended h/hu/hv buffers [num_cells + num_ghost] | Branch-free flux kernel; matches mesh indexing |
| CFL reduction | CPU readback first, then GPU reduction | Correctness first; known optimization path |
| BC value passing | Per-edge value buffers | Phase 4 coupling needs per-edge; small upfront cost |
| Solver ownership | Solver owns staging buffers | Encapsulation; clean API for I/O writer |
