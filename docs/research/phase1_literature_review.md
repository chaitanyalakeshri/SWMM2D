# Phase 1 Literature Review: 2D Shallow Water Equation Solvers for Flood Modelling

**Date:** 2026-03-22
**Role:** Research Teammate
**Purpose:** Inform the Architect's decisions on numerical scheme, mesh format, and solver architecture for the SWMM2D 2D flood modelling module.

---

## Table of Contents

1. [Finite Volume Methods on Unstructured Triangular Meshes](#1-finite-volume-methods-on-unstructured-triangular-meshes)
2. [Numerical Flux Functions (Riemann Solvers)](#2-numerical-flux-functions-riemann-solvers)
3. [Mesh Input Formats](#3-mesh-input-formats)
4. [GPU-Accelerated SWE Solvers](#4-gpu-accelerated-swe-solvers)
5. [Recommendations for SWMM2D](#5-recommendations-for-swmm2d)
6. [References](#6-references)

---

## 1. Finite Volume Methods on Unstructured Triangular Meshes

### 1.1 Overview

The finite volume method (FVM) is the dominant spatial discretization for 2D shallow water equation (SWE) solvers in flood modelling. The 2D SWE in conservative form are:

```
dU/dt + dF(U)/dx + dG(U)/dy = S(U)

where U = [h, hu, hv]^T   (conserved variables: depth, x-momentum, y-momentum)
      F, G = flux functions
      S = source terms (bed slope, friction)
```

FVM naturally enforces conservation by computing fluxes across cell edges. On unstructured triangular meshes, this provides geometric flexibility to represent complex terrain, buildings, and channel geometries that structured grids cannot efficiently handle.

### 1.2 Cell-Centered vs. Vertex-Centered (Node-Centered)

Two main FVM formulations exist on unstructured meshes:

**Cell-centered (CCFV):**
- Control volumes are the mesh triangles themselves.
- Solution unknowns (h, hu, hv) are stored at triangle centroids.
- Fluxes are computed across triangle edges.
- Advantages: simpler data structure, lower memory per unknown, straightforward parallelism, well-suited for GPU.
- Disadvantage: second-order reconstruction requires neighbor information (gradient reconstruction from centroid values).

**Vertex-centered / Node-centered (NCFV):**
- Control volumes are dual cells constructed around mesh vertices (e.g., median dual).
- Solution unknowns are stored at vertices.
- Advantages: natural boundary condition application, can achieve higher accuracy on the same mesh.
- Disadvantages: more complex data structures, higher memory overhead, larger stencil width, harder to parallelize on GPU.

**Comparison (Nikolos & Delis, 2011):** A direct comparison for shallow water flows on unstructured grids found that cell-centered schemes are more computationally efficient per degree of freedom and require less storage. Node-centered schemes can be slightly more accurate on equivalent meshes but at higher cost. For GPU implementations, cell-centered is strongly preferred due to simpler memory access patterns.

### 1.3 Spatial Accuracy: First-Order vs. Second-Order

**First-order (piecewise constant):**
- Solution is assumed constant within each cell.
- Simple, robust, and computationally cheap.
- Excessive numerical diffusion smears sharp fronts and can under-predict peak depths.
- Acceptable for many practical flood modelling applications, especially on fine meshes.

**Second-order (MUSCL reconstruction):**
- Uses gradient reconstruction to obtain a piecewise linear representation within each cell.
- Requires a slope limiter to prevent oscillations near discontinuities.
- Standard approach: MUSCL (Monotone Upstream-centered Schemes for Conservation Laws) with a limiter (minmod, van Leer, Barth-Jespersen, etc.).
- On triangular meshes, gradient reconstruction is typically done via least-squares fitting from neighbor cell values.
- Hubbard (1999) developed multidimensional slope limiters specifically for MUSCL-type FV schemes on triangular grids.
- Hou et al. (2018) proposed a multislope MUSCL scheme exploiting triangular geometry to reduce cost while maintaining accuracy.

**Practical note:** Many production flood models (LISFLOOD-FP, TRITON) use first-order schemes and rely on mesh refinement for accuracy. Second-order schemes are more important when mesh resolution is limited or when accurate representation of wave fronts and shocks is critical.

### 1.4 Well-Balanced Schemes

A scheme is "well-balanced" if it exactly preserves steady-state solutions, particularly the "lake at rest" condition (h + z_b = constant, velocity = 0) where z_b is bed elevation. Without well-balancing, the numerical scheme generates spurious velocities over uneven bathymetry, which can dominate the physical solution on realistic terrain.

**Hydrostatic reconstruction (Audusse et al., 2004):** The foundational technique. At each cell interface, the bed elevation and water depth are locally reconstructed to ensure that the flux computation respects the hydrostatic balance. Key properties:
- Can be applied on top of any numerical flux function.
- Guarantees non-negative water depth (positivity preserving).
- Handles wet/dry fronts naturally.
- Computationally inexpensive -- only modifies the interface states, not the flux function itself.
- Widely adopted in practice. This is the recommended approach.

**Central-upwind well-balanced schemes (Kurganov & Petrova, 2007; Bryson et al., 2011):** Extended the central-upwind framework to triangular grids with well-balanced and positivity-preserving properties. These are Riemann-solver-free methods that achieve good accuracy without requiring eigenstructure computation.

### 1.5 Wet/Dry Front Treatment

Handling the wetting and drying of cells is critical for flood modelling. Standard approaches:

- **Depth threshold:** Cells with depth below a small threshold (e.g., 1e-6 m) are treated as dry. Momentum is zeroed in dry cells.
- **Positivity-preserving reconstruction:** During MUSCL reconstruction, reconstructed depths at cell interfaces are clipped to be non-negative.
- **Hydrostatic reconstruction** naturally handles wet/dry fronts by reconstructing consistent interface states.
- **Local bed modification:** At wet/dry interfaces, the bed elevation at the dry side is raised to the water surface elevation of the wet side, reducing the problem to a dam-break on a flat bed.

### 1.6 Time Integration

**Explicit Euler (forward Euler):** Simplest, first-order in time. Combined with a first-order spatial scheme, gives an overall first-order method. Ideal for GPU due to embarrassingly parallel nature.

**SSP Runge-Kutta methods:** Strong Stability Preserving RK methods (e.g., SSP-RK2, SSP-RK3) maintain the TVD property of the spatial scheme. SSP-RK2 (Heun's method) is common for second-order accuracy in both space and time.

**CFL condition:** All explicit schemes require a time step satisfying:

```
dt <= CFL * min_i( A_i / (sum of max wave speeds * edge lengths) )
```

where A_i is the cell area, and CFL is typically 0.3--0.9. For GPU solvers, a global reduction to find the minimum stable time step is needed each step (or every few steps with a safety margin).

**Local time stepping (LTS):** Allows different cells to advance with different time steps based on local CFL conditions. Can significantly improve efficiency when mesh sizes vary widely. More complex to implement on GPU but has been demonstrated.

---

## 2. Numerical Flux Functions (Riemann Solvers)

### 2.1 Overview

At each cell interface, the FVM requires a numerical flux that approximates the solution of the Riemann problem (discontinuity between left and right states). The choice of flux function affects accuracy, robustness, and computational cost.

### 2.2 Flux Functions Compared

#### Rusanov / Local Lax-Friedrichs (LLF)

- **Formulation:** F = 0.5*(F_L + F_R) - 0.5*s_max*(U_R - U_L), where s_max is the maximum wave speed.
- **Pros:** Extremely simple, cheap, robust, trivial to implement. No eigenstructure needed.
- **Cons:** Most diffusive of all common solvers. Smears contact discontinuities and shear waves significantly.
- **GPU suitability:** Excellent -- minimal computation, no branching.

#### HLL (Harten-Lax-van Leer)

- **Formulation:** Assumes two waves (fastest left-going and right-going) separating three constant states.
- **Pros:** Simple, robust, handles strong shocks well. Only requires wave speed estimates.
- **Cons:** Cannot resolve contact/shear waves (only two waves in a three-wave system). Excessive diffusion on shear flows.
- **GPU suitability:** Excellent -- slightly more work than Rusanov but still branch-free.

#### HLLC (HLL with Contact restoration)

- **Formulation:** Restores the missing middle wave (contact/shear), giving three waves and four states. Introduced by Toro, Spruce & Speares (1994).
- **Pros:** Resolves contact discontinuities and shear waves. Good balance of accuracy and robustness. Moderate computational cost.
- **Cons:** Slightly more complex than HLL. Can have issues at sonic points without correction.
- **GPU suitability:** Good -- moderate branching, widely used in GPU flood solvers.

#### Roe (with entropy fix)

- **Formulation:** Linearizes the Riemann problem using Roe-averaged states. Requires eigenvalues and eigenvectors of the flux Jacobian.
- **Pros:** Sharp resolution of all wave types. Well-established theory.
- **Cons:** Most expensive per interface. Requires an entropy fix to prevent expansion shocks. More complex to implement. Can fail at sonic rarefactions without the fix.
- **GPU suitability:** Acceptable but not ideal -- eigendecomposition adds branching and computation. Used in TRITON and some GPU solvers.

#### Central-Upwind (Kurganov-Tadmor / Kurganov-Noelle-Petrova)

- **Formulation:** Riemann-solver-free. Uses one-sided local wave speed estimates to construct a non-oscillatory central scheme with upwind character.
- **Pros:** No Riemann solver needed. Well-balanced versions exist for triangular meshes. Competitive accuracy with HLLC at lower cost.
- **Cons:** Can be slightly more diffusive than HLLC for some test cases.
- **GPU suitability:** Excellent -- no eigenstructure computation, minimal branching.

### 2.3 Summary Comparison

| Solver          | Accuracy       | Robustness | Cost/interface | Complexity | GPU fit |
|-----------------|----------------|------------|----------------|------------|---------|
| Rusanov/LLF     | Low            | Excellent  | Lowest         | Trivial    | Best    |
| HLL             | Low-Medium     | Excellent  | Low            | Simple     | Best    |
| HLLC            | Medium-High    | Good       | Medium         | Moderate   | Good    |
| Roe             | High           | Moderate   | Highest        | Complex    | Fair    |
| Central-Upwind  | Medium-High    | Good       | Low-Medium     | Moderate   | Good    |

### 2.4 Research Consensus

For GPU-accelerated flood modelling:
- **HLL** is the workhorse for first-order schemes where simplicity and speed are paramount.
- **HLLC** is the most common choice when shear wave resolution matters (e.g., urban flooding with flow around buildings).
- **Roe** is used in established models (TRITON) but its extra cost and complexity are harder to justify on GPU.
- The **hybrid approach** (Rusanov in smooth regions, HLLC at discontinuities) has been shown to match HLLC accuracy with significant speedup.

---

## 3. Mesh Input Formats

### 3.1 Overview

The 2D module needs a mesh input format for unstructured triangular meshes. Key requirements:
- Must be parseable in pure C (no C++ dependencies).
- Must support: node coordinates, triangle connectivity, boundary markers/tags, material/region IDs.
- Preferably human-readable (ASCII) with optional binary mode for large meshes.
- Should be well-documented and supported by mesh generation tools.

### 3.2 Format Comparison

#### Gmsh MSH (versions 2.2 and 4.1)

- **Description:** Native format of Gmsh, a widely-used open-source mesh generator.
- **Structure:** Section-based ASCII (or binary). Sections: $MeshFormat, $Nodes, $Elements, $PhysicalNames.
- **Version 2.2:** Simple, flat structure. Nodes listed as `node_id x y z`. Elements as `elem_id elem_type num_tags tag1 ... node1 node2 node3`. Easy to parse.
- **Version 4.1:** Entity-based hierarchical structure. More complex to parse but supports partitioned meshes and parametric information.
- **Pros:** Very widely supported. Gmsh can generate high-quality triangular meshes with size control. Both structured and unstructured. Physical groups for boundary/region tagging. Well-documented format spec. Open-source tooling.
- **Cons:** Version 4 format is considerably more complex than version 2. Many third-party parsers only support version 2.2. Gmsh can output version 2.2 with `-format msh22` flag.
- **C parsing:** Straightforward for version 2.2 -- line-oriented text parsing with fscanf. Several open-source C parsers exist.
- **Recommendation:** Strong candidate. Use version 2.2 for simplicity.

#### Triangle .node/.ele/.poly (Shewchuk)

- **Description:** Native format of Jonathan Shewchuk's Triangle library, a high-quality 2D Delaunay mesh generator.
- **Structure:** Three separate files. `.poly` defines input geometry (vertices, segments, holes). `.node` stores vertex coordinates with optional attributes and boundary markers. `.ele` stores triangle connectivity with optional attributes.
- **Format example (.node):** `num_vertices dim num_attributes num_boundary_markers` then `vertex_id x y [attributes] [boundary_marker]`.
- **Format example (.ele):** `num_triangles nodes_per_triangle num_attributes` then `triangle_id n1 n2 n3 [attributes]`.
- **Pros:** Extremely simple to parse. Triangle is a proven, high-quality mesh generator (Delaunay with quality guarantees). Boundary markers on vertices and segments. Very lightweight.
- **Cons:** No standard for higher-order elements. Three separate files can be cumbersome. Less widely supported outside the Triangle ecosystem. No binary format. No built-in support for mesh hierarchy or partitioning.
- **C parsing:** Trivial -- plain text with fixed column layout. Triangle itself is a single C file.
- **Recommendation:** Strong candidate for simplicity. Triangle can be compiled into SWMM2D as a built-in mesh generator.

#### VTK / VTU (Visualization Toolkit)

- **Description:** Widely used for scientific visualization. VTK is legacy ASCII/binary; VTU is XML-based.
- **Structure:** Header, then POINTS section (coordinates), then CELLS section (connectivity and types).
- **Pros:** Excellent visualization tool support (ParaView, VisIt). Supports cell data and point data. Can store solution fields alongside mesh.
- **Cons:** Primarily a visualization/output format, not a mesh generation input format. VTU (XML) parsing in pure C is painful. VTK legacy format is simpler but less flexible. No boundary marker concept built in.
- **C parsing:** VTK legacy is feasible. VTU (XML) requires an XML parser.
- **Recommendation:** Better suited as an output format for visualization, not as the primary mesh input format.

#### CGNS (CFD General Notation System)

- **Description:** Standardized format for CFD data, including meshes and solution fields.
- **Structure:** HDF5-based binary format with a tree-structured data model.
- **Pros:** Industry standard for CFD. Supports complex mesh topologies, boundary conditions, and solution data. Self-describing.
- **Cons:** Requires HDF5 library dependency. Complex to implement. Overkill for 2D flood modelling. Steep learning curve.
- **C parsing:** Requires CGNS library (C API available) which depends on HDF5. Heavy dependency chain.
- **Recommendation:** Not recommended for SWMM2D. Too complex and too many dependencies for the use case.

### 3.3 Summary

| Format         | Parse ease (C) | Tool support | Boundary markers | Dependencies | Binary option |
|----------------|----------------|--------------|------------------|--------------|---------------|
| Gmsh MSH 2.2   | Easy           | Excellent    | Yes (physical groups) | None    | Yes           |
| Triangle .node/.ele | Trivial   | Good         | Yes (vertex/segment) | None    | No            |
| VTK legacy     | Moderate       | Excellent    | Limited          | None         | Yes           |
| VTU (XML)      | Hard           | Excellent    | Limited          | XML parser   | Yes           |
| CGNS           | Hard           | Good (CFD)   | Yes              | HDF5+CGNS   | Yes (HDF5)   |

---

## 4. GPU-Accelerated SWE Solvers

### 4.1 Survey of Open-Source GPU Flood Models

#### TRITON (Oak Ridge National Laboratory)

- **URL:** https://code.ornl.gov/hydro/triton
- **Language:** C++ with CUDA + MPI + OpenMP
- **Mesh:** Structured (Cartesian) grid
- **Scheme:** First-order Godunov with Augmented Roe solver. Careful bed slope treatment and local implicit friction.
- **Key features:** Multi-GPU support via MPI domain decomposition. Operational flood forecasting.
- **Lessons for SWMM2D:** Demonstrates that first-order schemes are practical for operational flood modelling. Augmented Roe solver handles bed slope source terms well. Structured grid limits geometric flexibility.

#### HiPIMS (Loughborough / Newcastle University)

- **URL:** https://github.com/HEMLab/HiPIMS-CUDA
- **Language:** CUDA C++
- **Mesh:** Both structured and unstructured grids
- **Scheme:** Godunov-type FVM with HLLC Riemann solver. Second-order MUSCL reconstruction available.
- **Key features:** GPU-accelerated with ~75x speedup. Includes rainfall, infiltration, friction source terms. Python API (Pypims).
- **Lessons for SWMM2D:** Demonstrates HLLC on GPU for unstructured meshes. Good reference for source term integration. Modular architecture with Python bindings.

#### LISFLOOD-FP 8.0/8.1 (University of Bristol)

- **URL:** https://www.seamlesswave.com/LISFLOOD8.0.html (GPL v3)
- **Language:** C++ with CUDA
- **Mesh:** Structured (raster) grid
- **Scheme:** Multiple solvers: ACC (simplified SWE), FV1 (first-order FVM), DG2 (second-order Discontinuous Galerkin). GPU versions of FV1 and DG2.
- **Key features:** Multi-solver architecture lets users choose accuracy vs. speed. DG2-GPU is 2.5-4x faster than 16-core CPU on meshes > 1M elements.
- **Lessons for SWMM2D:** Multi-solver approach is elegant. DG2 provides higher accuracy on coarse meshes. FV1 (first-order) is often sufficient for practical applications.

#### SERGHEI-SWE (Oak Ridge / University of California)

- **URL:** Published in GMD (2023); uses Kokkos abstraction layer
- **Language:** C++ with Kokkos (supports CUDA, OpenMP, HIP, SYCL, Pthreads)
- **Mesh:** Structured grid
- **Scheme:** First-order Godunov-type FVM
- **Key features:** Performance-portable across GPU architectures. Scales to 256 GPUs. Only fully performance-portable SWE solver available.
- **Lessons for SWMM2D:** Performance portability is valuable but adds abstraction cost. Kokkos is C++; SWMM2D uses OpenCL for portability instead. Demonstrates that portability layers work but require kernel optimization.

#### SW2D-GPU

- **URL:** Published in Environmental Modelling & Software (2021)
- **Language:** CUDA C/C++
- **Mesh:** Structured grid
- **Scheme:** FVM with Roe Riemann solver
- **Key features:** ~34x speedup over sequential CPU. Includes wetting/drying, rainfall, infiltration.
- **Lessons for SWMM2D:** Roe solver works on GPU but HLLC or HLL would be simpler and comparably accurate.

#### SWEpy (2025 preprint)

- **URL:** Published as EGUsphere preprint (2025)
- **Language:** GPU-accelerated (details in preprint)
- **Mesh:** Unstructured
- **Scheme:** FVM for near-field applications
- **Lessons for SWMM2D:** Recent work on GPU + unstructured mesh SWE solving.

### 4.2 Common Architectural Patterns

Across these solvers, several patterns emerge:

1. **Data layout:** Structure-of-Arrays (SoA) rather than Array-of-Structures (AoS) for GPU memory coalescing. Cell data (h, hu, hv, z_b) stored as separate contiguous arrays.

2. **Kernel decomposition:** Typical per-time-step kernels:
   - Compute interface fluxes (one thread per edge or per cell)
   - Update conserved variables (one thread per cell)
   - Apply source terms -- friction, rainfall (one thread per cell)
   - Compute CFL time step (parallel reduction)
   - Apply boundary conditions (one thread per boundary edge)

3. **Memory management:** All mesh and solution data resident on GPU. Transfers to CPU only for output, CFL reduction, and coupling.

4. **Double buffering:** Two copies of solution arrays -- read from one, write to the other, then swap.

5. **Edge-based vs. cell-based flux computation:**
   - Edge-based: one thread per edge, each edge computes its flux once, then atomically adds to both neighboring cells. Risk of atomic contention.
   - Cell-based: one thread per cell, each cell computes fluxes for all its edges. Redundant computation (each interior edge computed twice) but no atomic operations. Generally preferred on GPU.

6. **Structured vs. unstructured:** Most GPU flood models use structured grids for simpler memory access patterns. Unstructured mesh GPU solvers exist (HiPIMS, research codes) but require indirect addressing (connectivity arrays), which reduces memory bandwidth efficiency.

### 4.3 GPU Considerations for Unstructured Meshes

Unstructured triangular meshes on GPU present challenges:
- **Indirect memory access:** Neighbor lookups through connectivity arrays cause cache misses. Mesh renumbering (e.g., Hilbert curve ordering, Cuthill-McKee) can improve locality.
- **Variable number of neighbors:** Vertex-based schemes have variable valence. Cell-centered on triangles always has exactly 3 neighbors, which is favorable for GPU.
- **Load balancing:** Uniform triangles give good load balance. Highly graded meshes may have imbalance.
- **Atomic operations:** If using edge-based flux computation, atomic adds are needed. Cell-based (redundant) computation avoids this.

---

## 5. Recommendations for SWMM2D

Based on the literature review and SWMM2D's constraints (C language, OpenCL GPU backend, FP32 on GPU with FP64 mass balance, depth as conserved variable, triangular unstructured mesh), the following recommendations are offered for the Architect's consideration.

### 5.1 Numerical Scheme

**Recommended: Cell-centered finite volume method, first-order Godunov-type scheme, with optional second-order MUSCL upgrade path.**

Rationale:
- Cell-centered is simpler, more memory-efficient, and better suited for GPU than vertex-centered.
- Each triangle has exactly 3 edges/neighbors, giving uniform work per cell -- ideal for GPU kernels.
- First-order is robust, simple to implement, and sufficient for many flood modelling applications.
- The architecture should allow upgrading to second-order (MUSCL + limiter) later without redesigning the data structures.

**Well-balancing: Hydrostatic reconstruction (Audusse et al., 2004).**

Rationale:
- Simple, proven, works with any flux function.
- Guarantees positivity of water depth (essential for FP32 robustness).
- Handles wet/dry fronts.
- Minimal computational overhead.
- Compatible with depth as the conserved variable (reconstructs depth and bed at interfaces).

**Time integration: Explicit forward Euler initially, with upgrade path to SSP-RK2.**

Rationale:
- Forward Euler is simplest and maps directly to GPU.
- CFL-limited time step is computed via parallel reduction each step.
- SSP-RK2 can be added later for second-order temporal accuracy.

### 5.2 Numerical Flux Function

**Recommended: HLL as the default, with HLLC as an option.**

Rationale:
- HLL is simple, robust, cheap, and branch-free -- ideal for a first GPU implementation.
- HLL is sufficient for most flood modelling scenarios (overland flow, channel flooding).
- HLLC should be available as an option for cases where shear wave resolution matters (urban flooding with flow around obstacles).
- Roe is not recommended due to complexity, cost, and marginal accuracy benefit over HLLC.
- The Central-Upwind scheme is a viable alternative to HLL/HLLC and should be considered by the Architect if a Riemann-solver-free approach is preferred.

### 5.3 Mesh Input Format

**Recommended: Gmsh MSH version 2.2 as the primary format, with Triangle .node/.ele as a secondary supported format.**

Rationale:
- MSH 2.2 is simple to parse in C (line-oriented, fscanf-based), well-documented, and supported by the most widely-used open-source mesh generator.
- Physical groups in Gmsh provide boundary condition and region tagging.
- Triangle format is even simpler and allows embedding Triangle as a built-in mesh generator (single C file, permissive license).
- Version 4 of MSH is unnecessarily complex for this use case.
- VTK should be supported as an output format for visualization (ParaView compatibility) but not as an input format.
- CGNS is too heavy a dependency.

### 5.4 GPU Architecture

**Recommended patterns based on existing solvers:**

1. **Data layout:** Structure-of-Arrays. Separate contiguous arrays for h[], hu[], hv[], z_b[], each of size num_cells.
2. **Flux computation:** Cell-based (one work-item per cell, each cell computes its 3 edge fluxes). Redundant computation of interior edge fluxes is acceptable and avoids atomic operations, which is better for OpenCL portability.
3. **Kernel structure:** Separate kernels for flux computation, solution update, source terms, CFL reduction, and boundary conditions.
4. **Memory:** All mesh topology and solution data GPU-resident. CPU-GPU transfers only for output writing, CFL time step (single scalar), and 1D-2D coupling data exchange.
5. **Mesh renumbering:** Consider Hilbert curve or Cuthill-McKee reordering at setup time to improve memory locality for indirect mesh access.
6. **Double buffering:** Two solution arrays, swap after each time step.
7. **FP32/FP64 boundary:** All GPU kernel computation in FP32. Volume/mass balance accumulation done on CPU in FP64. 1D-2D coupling interface exchanges data in FP64.

### 5.5 Depth as Conserved Variable

The decision to use depth (h) rather than water surface elevation (eta = h + z_b) as the conserved variable is well-supported by the literature:
- Most modern well-balanced schemes (Audusse et al., 2004; Kurganov & Petrova, 2007) work directly with depth.
- Hydrostatic reconstruction operates on depth and bed elevation separately.
- This avoids catastrophic cancellation in FP32 at high elevations (see docs/floating_point_precision.md).
- WSE is computed only for output: eta = h + z_b (addition, not subtraction).

---

## 6. References

### Foundational Papers

- Audusse, E., Bouchut, F., Bristeau, M.-O., Klein, R., & Perthame, B. (2004). *A Fast and Stable Well-Balanced Scheme with Hydrostatic Reconstruction for Shallow Water Flows.* SIAM Journal on Scientific Computing, 25(6), 2050-2065. https://epubs.siam.org/doi/10.1137/S1064827503431090

- Toro, E.F. (2009). *Riemann Solvers and Numerical Methods for Fluid Dynamics: A Practical Introduction.* 3rd Edition, Springer. https://link.springer.com/chapter/10.1007/978-3-662-03490-3_10

- Toro, E.F. (2019). *The HLLC Riemann Solver.* Shock Waves, 29, 1065-1082. https://link.springer.com/article/10.1007/s00193-019-00912-4

### FVM on Triangular Meshes

- Nikolos, I.K. & Delis, A.I. (2011). *Performance and Comparison of Cell-Centered and Node-Centered Unstructured Finite Volume Discretizations for Shallow Water Free Surface Flows.* Archives of Computational Methods in Engineering, 18, 57. https://link.springer.com/article/10.1007/s11831-011-9057-6

- Hubbard, M.E. (1999). *Multidimensional Slope Limiters for MUSCL-Type Finite Volume Schemes on Unstructured Grids.* Journal of Computational Physics, 155(1), 54-74. https://www.sciencedirect.com/science/article/abs/pii/S0021999199963295

- Hou, J., Wang, T., Li, P., Li, Z., Zhang, X., Zhao, J., & Hinkelmann, R. (2018). *A Novel Multislope MUSCL Scheme for Solving 2D Shallow Water Equations on Unstructured Grids.* Water, 10(4), 524. https://www.mdpi.com/2073-4441/10/4/524

- Liu, X., Landry, B.J., & Garcia, M.H. (2008). *Two-dimensional scour simulations based on coupled model of shallow water equations and sediment transport on unstructured meshes.* Coastal Engineering, 55(10), 800-813.

### Well-Balanced and Central-Upwind Schemes

- Kurganov, A. & Petrova, G. (2007). *A Second-Order Well-Balanced Positivity Preserving Central-Upwind Scheme for the Saint-Venant System.* Communications in Mathematical Sciences, 5(1), 133-160. https://projecteuclid.org/journals/communications-in-mathematical-sciences/volume-5/issue-1/A-Second-Order-Well-Balanced-Positivity-Preserving-Central-Upwind-Scheme/cms/1175797625.full

- Bryson, S., Epshteyn, Y., Kurganov, A., & Petrova, G. (2011). *Well-Balanced Positivity Preserving Central-Upwind Scheme on Triangular Grids for the Saint-Venant System.* ESAIM: M2AN, 45(3), 423-446. http://www.numdam.org/item/M2AN_2011__45_3_423_0/

- Kurganov, A. & Levy, D. (2002). *Balanced Central Schemes for the Shallow Water Equations on Unstructured Grids.* SIAM Journal on Scientific Computing. https://epubs.siam.org/doi/10.1137/040605539

### Riemann Solver Comparisons

- Echeverribar, I., Morales-Hernandez, M., Brufau, P., & Garcia-Navarro, P. (2019). *Comparison of Shallow Water Solvers: Applications for Dam-Break and Tsunami Cases with Reordering Strategy for Efficient Vectorization on Modern Hardware.* Water, 11(4), 639. https://www.mdpi.com/2073-4441/11/4/639

- Murillo, J. & Garcia-Navarro, P. (2012). *Augmented versions of the HLL and HLLC Riemann solvers including source terms in one and two dimensions for shallow flow applications.* Journal of Computational Physics, 231(20), 6861-6906. https://www.sciencedirect.com/science/article/abs/pii/S0021999112003464

### GPU SWE Solvers

- Morales-Hernandez, M., Sharif, M.B., Kalyanapu, A., Ghafoor, S.K., Dullo, T.T., Gangrade, S., Kao, S.-C., Norman, M.R., & Evans, K.J. (2021). *TRITON: A Multi-GPU open source 2D hydrodynamic flood model.* Environmental Modelling & Software, 141, 105034. https://www.sciencedirect.com/science/article/abs/pii/S1364815221000773

- Xia, X., Liang, Q., Ming, X., & Hou, J. (2017). *An efficient and stable hydrodynamic model with novel source term discretization schemes for overland flow and flood simulations.* Water Resources Research, 53(5), 3730-3759. (HiPIMS foundation paper)

- Shaw, J., Sherwin, S.J., & McRae, A.T.T. (2021). *LISFLOOD-FP 8.0: the new discontinuous Galerkin shallow water solver for multi-core CPUs and GPUs.* Geoscientific Model Development, 14, 3577-3602. https://gmd.copernicus.org/articles/14/3577/2021/

- Morales-Hernandez, M. et al. (2023). *LISFLOOD-FP 8.1: new GPU-accelerated solvers for faster fluvial/pluvial flood simulations.* Geoscientific Model Development, 16, 2391-2413. https://gmd.copernicus.org/articles/16/2391/2023/

- Chaudhry, A.A. et al. (2023). *SERGHEI (SERGHEI-SWE) v1.0: a performance-portable high-performance parallel-computing shallow-water solver for hydrology and environmental hydraulics.* Geoscientific Model Development, 16, 977-1008. https://gmd.copernicus.org/articles/16/977/2023/

- Escalante, C. et al. (2022). *Efficient GPU Implementation of Multidimensional Incomplete Riemann Solvers for Hyperbolic Nonconservative Systems.* Journal of Scientific Computing, 92, 80. https://link.springer.com/article/10.1007/s10915-022-01880-1

### Floating-Point Precision

- Kloewer, M., Duben, P.D., & Palmer, T.N. (2020). *Number Formats, Error Mitigation, and Scope for 16-Bit Arithmetics in Weather and Climate Modeling Analyzed With a Shallow Water Model.* JAMES, 12(10). doi:10.1029/2020MS002246

### Mesh Formats and Tools

- Gmsh: https://gmsh.info/ -- Geuzaine, C. & Remacle, J.-F. (2009). *Gmsh: A 3-D finite element mesh generator with built-in pre- and post-processing facilities.* International Journal for Numerical Methods in Engineering, 79(11), 1309-1331.
- Triangle: https://www.cs.cmu.edu/~quake/triangle.html -- Shewchuk, J.R. (1996). *Triangle: Engineering a 2D Quality Mesh Generator and Delaunay Triangulator.*
- meshio (format conversion): https://github.com/nschloe/meshio

### Open-Source Repositories

- TRITON: https://code.ornl.gov/hydro/triton
- HiPIMS-CUDA: https://github.com/HEMLab/HiPIMS-CUDA
- LISFLOOD-FP: https://www.seamlesswave.com/LISFLOOD8.0.html
- Clawpack (Riemann solver reference): https://www.clawpack.org/riemann/Shallow_water_Riemann_solvers.html
