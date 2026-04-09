# Meshgen Quality & Performance Architectural Plan

**Date**: 2026-03-27
**Author**: Architect agent
**Status**: Awaiting approval

## Problem Statement

1. **Poor mesh quality**: Abrupt fine-to-coarse transitions. The height check in
   `triangle_is_bad()` is binary: height deviation > threshold drives refinement
   all the way to `area_min` with no proportional intermediate sizing. There is
   no transition zone because the size field pipeline is entirely disabled
   (`size_field = NULL` at meshgen.c:287).

2. **Slow generation**: Several O(N^2) or O(T*P) bottlenecks make fine meshes
   impractical.

## Root Cause Analysis

### Quality

The size field infrastructure exists but is disconnected:

- `sizefield.c` (deleted but recoverable from git HEAD) has a complete pipeline:
  Van Herk sliding-window height deviation, proportional h_dev-to-edge-length
  mapping, spatially varying gradient limiting via Chamfer-distance sweeps.
- `discretize_boundary_edges()` (meshgen_delaunay.c:1255) falls back to
  corners-only when `sf == NULL` (line 1271).
- `sizefield_guided_steiner()` (meshgen_delaunay.c:1519) falls back to
  off-center-only when `sf == NULL` or `R <= 1.5*h` (line 1549).
- `triangle_is_bad()` (meshgen_delaunay.c:1864) accepts an `sf` parameter but
  **never uses it** — the size field gradation criterion documented in the
  function header (criterion 4: "longest edge > 1.5 * target") has no
  implementation. The only terrain-sensitive check is the binary DEM height
  threshold.
- Interior seeding (`seed_interior_sizefield`, line ~1400) queries the size
  field but is also dead code.

**Result**: Without the size field, every triangle that exceeds the height
threshold gets refined to `area_min` regardless of how much it exceeds the
threshold. No proportional sizing, no transition zone, no frontal placement.

### Performance

| Bottleneck | Location | Complexity | Impact |
|---|---|---|---|
| `find_encroached_segment()` | meshgen_delaunay.c:1974 | O(S) per Steiner candidate, S grows with splits | **High** — called every iteration |
| `point_in_polygon()` in refinement loop | meshgen_delaunay.c:2231 | O(P) per Steiner candidate | **Medium** — P is polygon vertex count |
| PIP safety pass | meshgen_delaunay.c:587-690 | O(T*P) — every triangle * every polygon edge | **Medium** — runs once but T can be large |
| `dt_find_edge()` inside `find_encroached_segment` | delaunay_core.c:342 | O(fan) per segment, total O(S * fan) | **Low** — fan is small |

## Proposed Changes

### Phase 1: Restore Size Field Pipeline (Quality Fix)

**Goal**: Connect the existing size field code to the mesher so refinement
produces smooth grading instead of binary fine/coarse.

#### 1A: Restore sizefield.c/h from git HEAD

- **Files**: `src/swmm2d/meshgen/sizefield.c`, `sizefield.h`
- **Change**: `git checkout HEAD -- src/swmm2d/meshgen/sizefield.c src/swmm2d/meshgen/sizefield.h`
- **Why**: These files contain the complete height-deviation-to-size mapping
  with gradient limiting. All the math is already written and tested.
- **Boundary risk**: None. These files compute a raster grid; they do not touch
  the triangulation.
- **Dependencies**: None.

#### 1B: Compute and pass size field in meshgen_generate()

- **Files**: `src/swmm2d/meshgen/meshgen.c`
- **Change**: In `meshgen_generate()`, after reading the DEM (step 1), call
  `sizefield_from_heightdev()` to compute the size grid, optionally call
  `sizefield_downsample()`, then build a `MeshSizeField` struct and pass it
  as `dt_cfg.size_field` instead of NULL (line 287).
- **Why**: This is the single line that disables the entire quality pipeline.
  Once `size_field != NULL`, three dormant subsystems activate automatically:
  boundary discretization, frontal Steiner placement, and interior seeding.
- **Boundary risk**: **Low**. Boundary discretization with the size field
  inserts intermediate vertices *on* polygon edges (meshgen_delaunay.c:1351-1353
  show `nx = poly_x[i] + walked * ux`). Vertices are placed exactly along edge
  direction vectors. This preserves boundary conformity by construction.
- **Mitigation**: The existing boundary discretization code already handles this
  correctly. Test by verifying all boundary edges in the output mesh lie on
  polygon edges (the existing PIP safety pass provides a backstop).
- **Dependencies**: 1A.

#### 1C: Implement size field criterion in triangle_is_bad()

- **Files**: `src/swmm2d/meshgen/meshgen_delaunay.c`
- **Change**: After the DEM height check (line 1928), add the documented but
  unimplemented criterion 4: query the size field at the triangle centroid,
  compute the longest edge length, and return bad if longest_edge > 1.5 * target.
  The code should be:
  ```
  if (sf) {
      double ctx = (x0 + x1 + x2) / 3.0;
      double cty = (y0 + y1 + y2) / 3.0;
      float h_target = sizefield_sample_internal(sf,
          ctx + tri->shift_x, cty + tri->shift_y);
      if (h_target > 0.0f) {
          double lmax2 = lab2;
          if (lbc2 > lmax2) lmax2 = lbc2;
          if (lca2 > lmax2) lmax2 = lca2;
          double threshold = 1.5 * (double)h_target;
          if (lmax2 > threshold * threshold) return 1;
      }
  }
  ```
- **Why**: This is what drives proportional refinement. Instead of the binary
  "height deviation exceeds threshold -> refine to area_min", the size field
  gives each location a proportional target edge length. Triangles larger than
  1.5x the local target get refined; those at or below the target are left
  alone. Combined with gradient limiting in the size field, this produces smooth
  transitions.
- **Boundary risk**: None. This only changes which triangles are flagged for
  refinement, not where Steiner points are placed or how boundaries are handled.
- **Dependencies**: 1A, 1B.

#### 1D: Consider removing or demoting the binary DEM height check

- **Files**: `src/swmm2d/meshgen/meshgen_delaunay.c`
- **Change**: Once the size field criterion (1C) is active, evaluate whether the
  binary DEM height check (lines 1908-1928) is still needed. Options:
  (a) Remove it entirely (the size field subsumes it).
  (b) Keep it as a secondary safety net but with a much larger threshold
      (e.g., 2x the configured threshold) to catch extreme cases the size field
      gradient limiting might smooth over.
  (c) Keep it but only as an additional trigger that sets a local ceiling, not
      a floor — i.e., it marks the triangle bad but the size field determines
      *how much* to refine, not the binary area_min.
- **Why**: With the size field active, the binary check becomes redundant and
  can cause over-refinement. The size field already encodes terrain variation
  proportionally.
- **Boundary risk**: None.
- **Dependencies**: 1C. Requires testing to decide between options (a), (b), (c).

#### Phase 1 Testing

1. Generate a mesh on the existing test DEM + polygon with size field enabled.
2. Compare triangle count, min/max area, and visual grading against the current
   binary-threshold mesh.
3. Verify all boundary mesh edges lie on the AOI polygon boundary (automated
   check: for each boundary edge, verify both endpoints lie on a polygon segment
   within merge tolerance).
4. Measure generation time to establish baseline for Phase 2.

---

### Phase 2: Encroached Segment Acceleration (Performance Fix)

**Goal**: Replace the O(S) linear scan in `find_encroached_segment()` with a
spatial lookup, reducing per-iteration cost from O(S) to O(1) amortized.

#### 2A: Uniform grid spatial index for constrained segments

- **Files**: `src/swmm2d/meshgen/meshgen_delaunay.c` (or a new small
  `segment_grid.c` if the code exceeds ~150 lines)
- **Change**: Build a uniform grid (cell size = typical segment length) over the
  domain bounding box. Each cell stores a list of segment indices whose
  diametral circles overlap that cell. When checking encroachment for a
  candidate point (px, py), only test segments in the cell containing (px, py)
  and its 8 neighbors (3x3 neighborhood).

  Data structure:
  ```
  typedef struct {
      int *cell_start;    /* [num_cells + 1] prefix sums */
      int *seg_indices;   /* packed segment indices */
      int  nx, ny;        /* grid dimensions */
      double ox, oy;      /* grid origin */
      double cell_size;   /* cell width/height */
  } SegmentGrid;
  ```

  Operations:
  - `segment_grid_build()`: Sort segments into cells. O(S) build time.
  - `segment_grid_query()`: Check 9 cells for encroachment. O(k) where k is
    the number of segments in the neighborhood (typically 2-5).
  - After a segment split: rebuild the grid (O(S), infrequent relative to
    queries). Alternatively, use a dirty flag and rebuild lazily every N splits.

- **Why**: `find_encroached_segment()` is called once per refinement iteration.
  With S segments and N iterations, the current cost is O(N*S). After Phase 1
  enables boundary discretization, S will be larger (more boundary segments),
  making this bottleneck worse. The grid reduces per-query cost to O(1)
  amortized, making the total O(N).
- **Boundary risk**: None. This is purely a lookup acceleration — the same
  segments are tested, just found faster. The split logic is unchanged.
- **Dependencies**: None (independent of Phase 1, but Phase 1 makes it more
  important).

#### Phase 2 Testing

1. Verify identical mesh output (bit-for-bit vertex coordinates and
   connectivity) with and without the spatial index — the index must not change
   which segments are found, only the speed of finding them.
2. Time the refinement loop on a mesh with >10,000 triangles before and after.
   Target: >5x speedup on fine meshes.

---

### Phase 3: PIP Acceleration (Performance Fix)

**Goal**: Reduce the O(P) point-in-polygon cost in the refinement loop and the
O(T*P) PIP safety pass.

#### 3A: Precomputed edge bounding box for fast PIP rejection

- **Files**: `src/swmm2d/meshgen/meshgen_delaunay.c`
- **Change**: Before the refinement loop, precompute the polygon's axis-aligned
  bounding box. In the `point_in_polygon()` calls at lines 2231 and 2237, add
  a fast AABB rejection test: if the point is inside the polygon's AABB by a
  margin greater than the largest possible off-center displacement, skip the
  PIP test entirely (the point is guaranteed inside for convex-ish regions).

  More precisely: for each Steiner point, if it is inside the polygon AABB
  shrunk by `max_circumradius`, it cannot be outside the polygon unless the
  polygon is severely concave at that location. This is a heuristic fast path.

- **Why**: Most Steiner points are well inside the polygon. The AABB check
  eliminates the O(P) ray cast for the common case.
- **Boundary risk**: None. This is a conservative fast path — if the AABB test
  is inconclusive, it falls through to the full PIP test.
- **Dependencies**: None.

#### 3B: Bucket-based PIP for the safety pass

- **Files**: `src/swmm2d/meshgen/meshgen_delaunay.c`
- **Change**: For the PIP safety pass (lines 587-690), the O(T*P) cost comes
  from testing every triangle centroid and vertex against every polygon edge.
  Use an edge-bucket optimization: sort polygon edges into horizontal strip
  buckets. For each PIP query, only test edges whose y-range overlaps the query
  point's y-coordinate.

  Alternative (simpler): Since the CDT already encodes the polygon boundary as
  constrained edges, use a flood-fill from a known-interior triangle to mark
  all interior triangles, eliminating the PIP pass entirely. The CDT guarantees
  that constrained edges partition the triangulation into interior and exterior.
  A flood-fill that stops at constrained edges will correctly identify all
  interior triangles in O(T) time.

- **Why**: The flood-fill approach reduces the PIP safety pass from O(T*P) to
  O(T). It is also more robust than ray-casting PIP for vertices on or near
  polygon edges.
- **Boundary risk**: **Medium** for flood-fill. If a constrained edge is missing
  or the adjacency has a gap, the flood could leak across the boundary.
  **Mitigation**: After flood-fill, run a validation pass that checks every
  boundary-adjacent triangle: verify its constrained edges match expected
  polygon segments. Keep the PIP safety pass as a debug-mode fallback (enabled
  by `verbosity >= 2`).
- **Dependencies**: None (independent of Phases 1-2).

#### Phase 3 Testing

1. **3A**: Verify identical mesh output with AABB fast path on/off.
2. **3B flood-fill**: Compare interior/exterior triangle classification between
   flood-fill and PIP on multiple test polygons (convex, concave, with holes).
   They must agree on 100% of triangles.
3. Time the PIP safety pass before and after on a mesh with >50,000 triangles.

---

### Phase 4: Growth Rate Tuning (Quality Polish)

**Goal**: Fine-tune the gradient limiting parameters for optimal transition
smoothness.

#### 4A: Validate gradient limiting convergence

- **Files**: `src/swmm2d/meshgen/sizefield.c`
- **Change**: The current Chamfer-distance sweep uses 10 iterations with
  early-exit on no change. Verify this is sufficient by logging the number of
  iterations actually used and the maximum remaining gradient violation after
  convergence. If 10 iterations is not enough for large domains, increase the
  cap or switch to an adaptive stopping criterion (stop when max violation <
  1% of h_min).
- **Why**: Under-converged gradient limiting leaves abrupt transitions in the
  size field, which propagate into the mesh as abrupt triangle size changes.
- **Boundary risk**: None.
- **Dependencies**: 1A.

#### 4B: Tune default growth rates

- **Files**: `src/swmm2d/meshgen/meshgen.h` (default constants)
- **Change**: The current defaults are `growth_tight = 0.15`, `growth_relax =
  0.50`. Based on the research finding that OceanMesh2D recommends 0.20-0.25
  gradient, consider:
  - `growth_tight = 0.20` (allowing slightly faster transitions near steep
    terrain, reducing triangle count without visible quality loss).
  - `growth_relax = 0.35` (tightening flat-zone transitions for smoother
    grading overall).
  Test with several DEMs before changing defaults.
- **Why**: The current 0.50 relaxed growth rate allows size to more than double
  per element width, which can produce visible grading steps.
- **Boundary risk**: None.
- **Dependencies**: Phase 1 complete with test meshes available.

#### Phase 4 Testing

1. Generate meshes with growth_tight = {0.15, 0.20, 0.25} and growth_relax =
   {0.30, 0.35, 0.50} on the test DEM.
2. Measure: triangle count, min angle histogram, maximum size ratio between
   adjacent triangles.
3. Select defaults that minimize max adjacent-size-ratio while keeping triangle
   count within 20% of the current count.

---

## Implementation Order and Dependencies

```
Phase 1A (restore sizefield.c)
  |
  v
Phase 1B (wire size field in meshgen.c)  ----+
  |                                          |
  v                                          |
Phase 1C (add sf criterion to triangle_is_bad)
  |                                          |
  v                                          |
Phase 1D (evaluate binary height check)      |
                                             |
Phase 2 (segment grid) ---- independent -----+
                                             |
Phase 3A (AABB fast path) -- independent ----+
Phase 3B (flood-fill PIP) -- independent ----+
                                             |
Phase 4 (tuning) --- after Phase 1 ----------+
```

Phases 2, 3A, and 3B are independent of Phase 1 and of each other. They can be
developed in parallel or in any order.

## Boundary Conformity Invariant

All changes must preserve this invariant:

> Every boundary mesh edge (an edge on the convex hull of the interior
> triangulation with no neighbor on one side) must have both endpoints lying
> on a polygon boundary segment, within merge tolerance.

Verification method (to be run after every phase):
1. Identify all boundary edges in the output Mesh2D (edges with `edge_cells[e*2+1] == -1` or ghost cell).
2. For each boundary edge, verify both endpoint vertices lie within
   `merge_tol` of some polygon segment (point-to-segment distance check).
3. If any boundary edge fails, the test fails.

This check should be added to the test script as an automated assertion.

## Risk Summary

| Phase | Quality Impact | Performance Impact | Boundary Risk | Complexity |
|---|---|---|---|---|
| 1A | None (restore) | None | None | Trivial |
| 1B | **High** (enables grading) | Slight overhead (SF computation) | Low | Low |
| 1C | **High** (proportional refinement) | None | None | Low |
| 1D | Medium (cleaner logic) | Slight reduction in over-refinement | None | Low |
| 2 | None | **High** (O(S) -> O(1) per query) | None | Medium |
| 3A | None | Low-Medium | None | Trivial |
| 3B | None | **High** (O(T*P) -> O(T)) | Medium | Medium |
| 4A | Low (correctness) | None | None | Low |
| 4B | Medium (smoother grading) | Medium (fewer triangles) | None | Low |
