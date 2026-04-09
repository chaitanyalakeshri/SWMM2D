# Mesh Generator: Quality and Performance Improvement Plan

**Author:** Architect
**Date:** 2026-03-27
**Status:** DRAFT -- requires project lead approval before implementation

## Problem Statement

Two problems with the current mesh generator:

1. **Poor mesh quality**: Abrupt transitions from dense tiny triangles to large coarse ones. The terrain height check in `triangle_is_bad()` (meshgen_delaunay.c:1911-1928) is binary: if vertex height range exceeds `height_threshold`, refine all the way to `area_min`. There is no proportional response or gradual transition zone.

2. **Slow generation**: O(N^2) bottlenecks on fine meshes, primarily from `find_encroached_segment()` doing O(S) linear scan per Steiner candidate, and `point_in_polygon()` doing O(P) ray casting per insertion.

## Root Cause Analysis

The size field pipeline is fully coded but disconnected:

- `sizefield.c` (deleted, recoverable from git HEAD) computes height-deviation-based target edge lengths with Chamfer-distance gradient limiting
- `meshgen_delaunay.c` has `MeshSizeField` support wired through: `discretize_boundary_edges()`, `seed_interior_points()`, `sizefield_guided_steiner()`, and criterion 5 in `triangle_is_bad()`
- **meshgen.c line 287**: `dt_cfg.size_field = NULL` -- this single line disables all four subsystems

Without the size field:
- Boundary discretization falls back to corners-only (line 1271-1278)
- Interior seeding uses uniform `h_max` grid (line 1433-1434)
- Steiner placement always uses off-center mode A (line 1549)
- The only terrain-adaptive mechanism is the binary DEM height check

## Proposed Changes

### Overview

Four phases, each independently testable:

| Phase | Goal | Files Modified | Risk to Boundary |
|-------|------|---------------|-----------------|
| 1 | Restore size field pipeline | meshgen.c, sizefield.c/h | None |
| 2 | Proportional terrain refinement | meshgen_delaunay.c | None |
| 3 | Segment encroachment spatial index | delaunay_core.c, delaunay_internal.h, meshgen_delaunay.c | Low |
| 4 | PIP acceleration | meshgen_delaunay.c | None |

---

### Phase 1: Restore the Size Field Pipeline

**Goal:** Connect the existing size field computation to the existing size-field-aware mesher code. This is the single highest-impact change -- it activates boundary discretization, frontal Steiner placement, and the smooth size field criterion, all in one shot.

#### Change 1.1: Restore sizefield.c and sizefield.h

- **Files:** `src/swmm2d/meshgen/sizefield.c`, `src/swmm2d/meshgen/sizefield.h`
- **Action:** Restore from git HEAD (`git checkout HEAD -- src/swmm2d/meshgen/sizefield.c src/swmm2d/meshgen/sizefield.h`). These files are deleted in the working tree but intact at HEAD.
- **What it does:** Provides `sizefield_from_heightdev()` (Van Herk sliding window + Chamfer gradient limiting) and `sizefield_downsample()` (min-pooling).
- **Why it helps:** This is the engine that converts raw DEM terrain into a smooth, gradient-limited target edge length field. Without it, no smooth transitions are possible.
- **Risk to boundary conformity:** None. These functions compute a raster grid; they do not touch the triangulation.
- **Dependencies:** None.

#### Change 1.2: Add sizefield.c to CMakeLists.txt

- **File:** `CMakeLists.txt`
- **Action:** Ensure `sizefield.c` is listed in the meshgen source set.
- **Risk to boundary conformity:** None.
- **Dependencies:** Change 1.1.

#### Change 1.3: Wire size field into meshgen_generate()

- **File:** `src/swmm2d/meshgen/meshgen.c`
- **Action:** Between DEM reading (Step 1, ~line 235) and Delaunay mesher invocation (Step 3, ~line 266), add the size field computation and assignment:
  1. Compute `h_min` and `h_max` from `area_min` and `area_max` (already done at line 252-254 for logging)
  2. Call `sizefield_from_heightdev(&dem, h_min, h_max, config->height_threshold, config->growth_tight, config->growth_relax, &size_grid)`
  3. Optionally downsample via `sizefield_downsample()` if the grid is very large (e.g., >4M pixels)
  4. Build a `MeshSizeField` struct from the result grid
  5. Set `dt_cfg.size_field = &sf` instead of `dt_cfg.size_field = NULL`
  6. Free the size grid after meshing completes
- **What it does:** Activates all four dormant subsystems in one step:
  - `discretize_boundary_edges()` will subdivide boundary edges at size-field spacing
  - `seed_interior_points()` will use spatially varying spacing
  - `sizefield_guided_steiner()` will use frontal placement for oversized triangles
  - `triangle_is_bad()` criterion 5 will enforce `longest_edge <= 1.5 * target_h`
- **Why it helps:** The gradient-limited size field ensures smooth transitions. A triangle in a flat zone (target h = h_max) adjacent to a steep zone (target h = h_min) will have a chain of intermediate target sizes, producing a smooth grading.
- **Risk to boundary conformity:** None. The size field only guides WHERE to place interior Steiner points and how to subdivide boundary edges. Boundary edges are still constrained segments in the CDT, and `split_segment()` preserves boundary conformity by placing midpoints exactly on the original polygon edge.
- **Dependencies:** Changes 1.1, 1.2.

#### Change 1.4: Decide whether to keep the binary DEM height check

- **File:** `src/swmm2d/meshgen/meshgen_delaunay.c`
- **Action:** Evaluate whether `triangle_is_bad()` criterion 4 (binary DEM height check, lines 1911-1928) should be kept, removed, or weakened now that criterion 5 (size field) is active.
- **Recommendation:** Keep it but only as a safety net -- the size field criterion (5) should do the heavy lifting. To prevent the binary check from overriding the size field's smooth grading, consider adding a condition: only apply the binary height check when the triangle area exceeds a threshold proportional to the size field target (e.g., area > 4 * target_area). This way the binary check only catches triangles the size field somehow missed.
- **Risk to boundary conformity:** None. This only affects the badness predicate.
- **Dependencies:** Change 1.3 (needs to be evaluated after the size field is active).

#### Testing Phase 1

- Generate mesh with current code (size_field=NULL) as baseline
- Generate mesh with size field enabled
- Compare visually in QGIS: look for smooth grading from steep to flat zones
- Verify boundary edges still lie exactly on the polygon (check that all constrained boundary edges in the output mesh match the input polygon edges -- same test as existing `test_meshgen.bat`)
- Compare triangle count and generation time

---

### Phase 2: Proportional Terrain Refinement

**Goal:** Replace the binary DEM height check with a proportional criterion that works with the size field for a belt-and-suspenders approach.

#### Change 2.1: Proportional height criterion in triangle_is_bad()

- **File:** `src/swmm2d/meshgen/meshgen_delaunay.c`
- **Action:** Replace the binary height check (lines 1908-1928) with a proportional criterion:
  ```
  // Instead of: if height_range > threshold then refine
  // Use:        target_area = f(height_range, threshold, area_min, area_max)
  //             if area > target_area then refine

  // Proportional mapping:
  //   t = clamp(height_range / height_threshold, 0, 1)
  //   target_area = area_max - t * (area_max - area_min)
  //   if (area > target_area) -> bad
  ```
  This makes the height check produce intermediate target areas instead of jumping straight to `area_min`.
- **Why it helps:** Even without the size field (e.g., if the DEM is unavailable for size field computation but `dem_field` is set for per-triangle checks), the refinement is now proportional. With the size field active, this serves as a complementary check that catches individual triangles where the size field grid resolution was too coarse to capture small terrain features.
- **Risk to boundary conformity:** None. This only modifies which triangles are flagged as bad. The refinement loop, Steiner placement, and segment splitting remain unchanged.
- **Dependencies:** Phase 1 should be done first so the size field handles the bulk of grading. Phase 2 is a refinement of the fallback.

#### Testing Phase 2

- Compare meshes generated with binary vs proportional height check
- Verify that steep-to-flat transitions have intermediate-sized triangles
- Stress test: very low height_threshold (0.5m) should not cause area_min everywhere

---

### Phase 3: Segment Encroachment Spatial Index

**Goal:** Replace the O(S) linear scan in `find_encroached_segment()` with an O(1) amortized lookup using a uniform grid spatial index.

#### Change 3.1: Add segment spatial index to Triangulation

- **File:** `src/swmm2d/meshgen/delaunay_internal.h`
- **Action:** Add a uniform grid spatial index to the `Triangulation` struct:
  ```
  /* Segment spatial index (uniform grid) */
  int     *seg_grid;        /* [grid_nx * grid_ny]: head of linked list */
  int     *seg_grid_next;   /* [cap_segs]: next segment in same cell */
  int      seg_grid_nx;     /* Grid dimensions */
  int      seg_grid_ny;
  double   seg_grid_x0;     /* Grid origin (shifted coords) */
  double   seg_grid_y0;
  double   seg_grid_dx;     /* Cell size */
  double   seg_grid_dy;
  ```
- **Why:** The grid allows O(1) lookup of segments near a given point. Each cell stores a linked list of segment indices whose bounding box overlaps that cell.
- **Risk to boundary conformity:** Low. The spatial index is a read-only acceleration structure; it does not modify any geometry. The actual encroachment test and segment splitting logic remain unchanged.
- **Dependencies:** None.

#### Change 3.2: Grid lifecycle and maintenance functions

- **File:** `src/swmm2d/meshgen/delaunay_core.c`
- **Action:** Add functions:
  - `dt_seg_grid_init(T, xmin, ymin, xmax, ymax, cell_size)` -- allocate grid, insert all current segments
  - `dt_seg_grid_insert(T, seg_idx)` -- insert one segment into the grid cells its bbox overlaps
  - `dt_seg_grid_remove(T, seg_idx)` -- remove one segment from the grid
  - `dt_seg_grid_destroy(T)` -- free grid memory
  - Modify `dt_add_segment()` to also call `dt_seg_grid_insert()`
  - Modify `dt_remove_segment()` to also call `dt_seg_grid_remove()`
- **Cell size choice:** Use `2 * h_max` (twice the maximum edge length). This keeps the average number of segments per cell small (~2-4) while ensuring the encroachment diametral circle fits in a 3x3 neighborhood of cells.
- **Risk to boundary conformity:** Low. `dt_add_segment()` and `dt_remove_segment()` are the only places segments are created/removed, and they already handle the `seg_pairs` list correctly. Adding index maintenance is a safe augmentation.
- **Dependencies:** Change 3.1.

#### Change 3.3: Replace linear scan in find_encroached_segment()

- **File:** `src/swmm2d/meshgen/meshgen_delaunay.c`
- **Action:** Replace the `for (int i = 0; i < tri->num_segs; i++)` loop (lines 1979-2006) with a grid query:
  1. Compute the query point's grid cell (cx, cy)
  2. Iterate only over segments in the 3x3 neighborhood of cells around (cx, cy)
  3. For each segment in those cells, perform the same `point_encroaches_segment()` test
- **Complexity:** O(k) where k is the number of segments in nearby cells (~10-20), instead of O(S) where S can be thousands.
- **Risk to boundary conformity:** None. The encroachment test itself is unchanged. The grid just reduces the search space.
- **Dependencies:** Changes 3.1, 3.2.

#### Change 3.4: Initialize grid before refinement loop

- **File:** `src/swmm2d/meshgen/meshgen_delaunay.c`
- **Action:** In `ruppert_refine()`, just before the initial queue fill (line 2147), call `dt_seg_grid_init()` with the polygon bounding box and cell size = `2 * sqrt(4 * area_max / sqrt(3))`.
- **Risk to boundary conformity:** None.
- **Dependencies:** Changes 3.1-3.3.

#### Testing Phase 3

- Verify meshes are bit-for-bit identical with and without the spatial index (the index is a pure acceleration; the output must not change)
- Time the refinement loop on a large test case (e.g., 50k+ triangles) and compare before/after
- Run the existing test suite to verify boundary conformity is preserved

---

### Phase 4: PIP Acceleration

**Goal:** Speed up the O(T*P) PIP safety pass and the O(P) per-Steiner PIP check.

#### Change 4.1: Pre-compute polygon edge bounding boxes for PIP

- **File:** `src/swmm2d/meshgen/meshgen_delaunay.c`
- **Action:** Before the PIP safety pass (line 587), pre-compute the polygon's bounding box. Add an early-exit to `point_in_polygon()`: if the query point is outside the polygon's axis-aligned bounding box, return 0 immediately. This is a simple 4-comparison test.
- **Why it helps:** Many centroids near the boundary will be tested against the polygon. The bbox check eliminates obviously-outside points in O(1).
- **Risk to boundary conformity:** None. This is a pure optimization; the PIP result is unchanged for points inside the bbox.
- **Dependencies:** None.

#### Change 4.2: Segment-based PIP using CDT topology

- **File:** `src/swmm2d/meshgen/meshgen_delaunay.c`
- **Action:** The PIP safety pass (lines 587-690) iterates over all T triangles and does O(P) PIP for each centroid. Instead, use the CDT's topology:
  1. After `dt_remove_exterior()` (which uses flood fill from super-triangle vertices, stopping at constrained edges), the remaining triangles are by definition inside the domain.
  2. The PIP safety pass exists because some triangles survive `dt_remove_exterior()` incorrectly in concave regions. This happens when the flood fill fails to reach certain exterior triangles because of topology gaps.
  3. Rather than fixing this with brute-force PIP, improve `dt_remove_exterior()` to handle concave polygons correctly. Specifically, after flood fill, do a second pass: for each surviving triangle that has a face on the convex hull (adj = -1) AND that face is NOT a constrained edge, it is exterior and should be removed.
  4. If the topology-based approach proves insufficient, keep the PIP safety pass but use the segment spatial index (Phase 3) or a simplified winding-number test on just the boundary edges visible from the triangle (using adjacency traversal).
- **Why it helps:** Eliminates O(T*P) with O(T) topology traversal.
- **Risk to boundary conformity:** Medium. Changes to `dt_remove_exterior()` could accidentally remove interior triangles or keep exterior ones. Mitigation: keep the existing PIP safety pass as a debug-mode validation (when `verbosity >= 2`), run it after the topology-based removal, and assert that it finds zero additional triangles to remove.
- **Dependencies:** Should be done after Phases 1-3 since it is the most invasive change.

#### Change 4.3: Cache PIP result for Steiner containment check

- **File:** `src/swmm2d/meshgen/meshgen_delaunay.c`
- **Action:** In `ruppert_refine()`, the PIP check at line 2231 tests every Steiner point candidate. Since the mesher only operates on interior triangles, and the Steiner point (circumcenter/off-center) is usually inside the domain, most PIP checks return true. Optimization:
  1. If the Steiner point's containing triangle (found by `dt_locate_triangle()`) has no boundary-adjacent edges (all 3 `tri_adj` entries are >= 0), the point is guaranteed to be interior -- skip PIP entirely.
  2. Only do the full PIP check when the Steiner point is in a triangle that has at least one boundary edge.
- **Complexity:** Reduces PIP calls from one per Steiner insertion to only those near the boundary (~5-10% of insertions in a typical concave polygon).
- **Risk to boundary conformity:** None. When the optimization applies (triangle has no boundary edges), the point is provably inside the domain. When it does not apply, the full PIP check runs as before.
- **Dependencies:** None (can be done independently).

#### Testing Phase 4

- Verify identical output meshes before/after
- Time the PIP safety pass on a test case with a concave polygon and 10k+ triangles
- Verify that no exterior triangles survive in the final mesh (visual check in QGIS)

---

## Boundary Conformity Safeguards

Across all phases, these invariants must be maintained:

1. **Every polygon edge is a constrained segment** in the CDT. The `dt_recover_constraint()` function enforces this by edge-flipping, and `split_segment()` creates two constrained sub-segments when a segment is split.

2. **Segment midpoints lie exactly on the original polygon edge.** The `split_segment()` function (lines 2018-2072) computes the midpoint as `(ax + t * dx, ay + t * dy)` where `(ax, ay)` and `(bx, by)` are the segment endpoints. Since both endpoints lie on the polygon edge (by induction from the original corner vertices), the midpoint does too.

3. **Boundary vertices are locked during Laplacian smoothing.** The `laplacian_smooth()` function identifies boundary vertices (those on constrained edges with no neighbor) and excludes them from smoothing.

4. **The PIP safety pass is a last-resort cleanup.** It should never need to remove triangles if the CDT and `dt_remove_exterior()` work correctly. If it removes more than 0 triangles, that is a warning sign of a topology bug.

No proposed change in any phase modifies `split_segment()`, `dt_recover_constraint()`, `laplacian_smooth()` boundary locking, or the fundamental CDT constraint recovery algorithm.

## Implementation Order

```
Phase 1 (Size field restoration)  -- Highest impact, lowest risk
  |
  v
Phase 2 (Proportional height check)  -- Small change, independent
  |
  v
Phase 3 (Segment spatial index)  -- Performance, low risk
  |
  v
Phase 4 (PIP acceleration)  -- Performance, medium risk on 4.2
```

Phases 1 and 2 address mesh quality. Phases 3 and 4 address performance.

Phase 1 alone should fix the primary quality complaint (abrupt transitions) and provide a noticeable speedup (fewer triangles generated due to better grading = less work overall).

## Expected Impact

| Metric | Before | After Phase 1 | After All Phases |
|--------|--------|---------------|-----------------|
| Size grading | Binary (area_min or area_max) | Smooth (gradient-limited) | Smooth |
| Triangle count | High (many unnecessary small triangles) | Lower (right-sized triangles) | Same as Phase 1 |
| Refinement time (50k tris) | O(N * S) ~minutes | O(N * S) slightly faster | O(N * k) ~seconds |
| PIP safety pass | O(T * P) | O(T * P) unchanged | O(T) or eliminated |

## Open Questions

1. **Downsample threshold:** At what DEM pixel count should we invoke `sizefield_downsample()`? The current code in `sizefield.c` supports it but the threshold needs to be set. Suggestion: downsample if `width * height > 4,000,000` (4M pixels), using factor = `ceil(max(width, height) / 2000)`.

2. **Size field vs DEM height check interaction:** With the size field active, should we disable the binary DEM height check entirely (`dem_field = NULL`) or keep it as a safety net? Recommendation: keep it with the proportional modification from Phase 2, as a belt-and-suspenders approach for terrain features smaller than the size field grid resolution.

3. **Grid cell size for segment index:** `2 * h_max` is the initial recommendation. Should it be adaptive? For very large ratio `h_max / h_min`, a quadtree might be better than a uniform grid. However, the uniform grid is simpler and likely sufficient for typical flood modeling domains where `h_max / h_min` is 5-20x.
