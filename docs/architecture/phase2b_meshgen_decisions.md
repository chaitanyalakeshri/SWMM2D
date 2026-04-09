# Phase 2B Mesh Generation Decisions -- SWMM2D

**Date:** 2026-03-23
**Author:** Architect teammate
**Status:** DRAFT -- awaiting project lead approval
**Depends on:** Phase 1 decisions, Phase 2 mesh decisions, Research mesh generation review

---

## Table of Contents

1. [Mesh Generator Choice](#1-mesh-generator-choice)
2. [DEM Reader](#2-dem-reader)
3. [Module Placement](#3-module-placement)
4. [API Design](#4-api-design)
5. [Slope-to-Size Mapping](#5-slope-to-size-mapping)
6. [Polygon Input Format](#6-polygon-input-format)
7. [Output Workflow](#7-output-workflow)
8. [Breaklines and Refinement Zones](#8-breaklines-and-refinement-zones)
9. [CMake Integration](#9-cmake-integration)

---

## 1. Mesh Generator Choice

### Decision

**Gmsh, invoked as a subprocess** (not linked as a library).

SWMM2D generates a `.geo` script programmatically, then invokes the `gmsh` executable via `popen()` / `_popen()` to produce a MSH 2.2 file. The Gmsh library (`libgmsh`) is NOT linked into SWMM2D.

### Rationale

**License conflict prevents library linking.** SWMM2D is MIT-licensed. Gmsh is GPL v2+ with a linking exception that only covers specific libraries (Netgen, METIS, OpenCASCADE, ParaView) -- it does not grant a general linking exception. Dynamically linking `libgmsh` into an MIT-licensed binary creates a combined work that must satisfy GPL terms. This would either force SWMM2D to adopt GPL (unacceptable -- we want to remain MIT) or create a license violation.

The subprocess approach cleanly avoids this. Invoking `gmsh` as a separate process is not "linking" under any interpretation of the GPL. The two programs communicate only through files on disk (a `.geo` input and a `.msh` output). This is the standard GPL-safe interoperability pattern.

**What we lose:** The `setSizeCallback` C API, which is the most elegant way to implement terrain-adaptive sizing. With the subprocess approach, the size field must be encoded in the `.geo` script or provided as a background mesh / post-processing view.

**What we use instead:** Gmsh's **Structured PostView background mesh** approach. The workflow:

1. SWMM2D computes the slope grid from the DEM (in C, no external dependency)
2. SWMM2D maps slope values to desired mesh sizes (in C)
3. SWMM2D writes a `.pos` file (Gmsh parsed post-processing format) containing the size field as a regular grid of scalar values
4. The `.geo` script references this `.pos` file as a PostView background field
5. `gmsh` reads the `.geo`, applies the size field, generates the mesh, writes `.msh`

The `.pos` file format for a regular grid (ElementData on quadrangles covering the DEM extent) is simple to write from C -- it is an ASCII text format. Alternatively, we can use the `MathEval` field or write a structured background mesh in `.msh` format. The `.pos` approach is the most direct.

**Why not Triangle (Shewchuk)?** The license explicitly restricts commercial distribution without the author's permission. This is not an OSI-approved open-source license. Even though SWMM2D is currently open-source, using Triangle would prevent any future commercial distribution and is incompatible with our MIT license intent.

**Why not Mmg?** Mmg is primarily a remeshing tool that adapts an existing mesh. It is not a generator -- it needs a coarse initial mesh as input. Adding a dependency on both a generator and a remesher adds unnecessary complexity for our use case.

**Why not CGAL?** C++ only. SWMM2D is a C project. The dependency weight and GPL license for the 2D meshing module are additional disqualifiers.

### Gmsh Availability

The user must have `gmsh` installed and available on `PATH` (or provide the path via a configuration parameter). Gmsh is:
- Available as a binary download for Windows, Linux, and macOS from https://gmsh.info
- Available in system package managers: `apt install gmsh`, `brew install gmsh`, `conda install gmsh`
- Not bundled with SWMM2D (GPL binary cannot be distributed inside an MIT project)

If `gmsh` is not found at mesh generation time, the function returns an error with a clear message directing the user to install Gmsh.

### Implementation Implications

- No Gmsh headers or libraries in the SWMM2D build
- The mesh generation module writes temporary `.geo` and `.pos` files, invokes `gmsh -2 -format msh2 -o output.msh input.geo`, reads the exit code, and cleans up temp files
- The resulting `.msh` file is consumed by the existing MSH 2.2 parser
- Error handling: parse Gmsh's stderr output for error messages

---

## 2. DEM Reader

### Decision

**GDAL as the sole DEM reader dependency** (required when mesh generation is enabled).

### Rationale

GDAL (MIT license) is the standard geospatial library. Using it as the only DEM backend:
- Handles any raster format (GeoTIFF, ASCII grid, NetCDF, HDF5, etc.)
- Handles any data type and compression automatically
- Provides geotransform, nodata, and CRS information via a clean C API
- Eliminates the complexity of maintaining a separate LibTIFF fallback reader
- Is available via vcpkg, conda, apt, brew on all platforms

The `SWMM2D_USE_GDAL` option has been removed. When `SWMM2D_MESH_GENERATION=ON`, GDAL is required.

---

## 3. Module Placement

### Decision

**New subdirectory: `src/swmm2d/meshgen/`**, separate from both `mesh/` and `io/`.

### Directory Layout

```
src/swmm2d/meshgen/
    meshgen.h           -- Public API for mesh generation
    meshgen.c           -- Orchestration: polygon -> geo script -> invoke Gmsh -> output MSH
    dem_reader.h        -- DEM reading interface
    dem_reader_gdal.c   -- GDAL-based DEM reader
    slope.h             -- Slope computation from DEM grid
    slope.c             -- Horn's method implementation
    geo_writer.h        -- Gmsh .geo script generation
    geo_writer.c        -- Writes .geo file with polygon geometry and size field reference
    sizefield.h         -- Size field computation and .pos file output
    sizefield.c         -- Slope-to-size mapping, writes Gmsh .pos background field
```

### Rationale

**Why not `src/swmm2d/mesh/`?** The mesh module (`mesh/`) owns the runtime mesh data structures (`Mesh2D` struct, connectivity building, geometry computation). Mesh generation is a pre-simulation step that produces a file on disk. It has different dependencies (Gmsh subprocess, GDAL), different lifetime (runs once before simulation, then is done), and different team ownership scope. Mixing generation code into the data-structure module would violate the single-responsibility principle and pollute the mesh module with DEM/GIS dependencies.

**Why not `src/swmm2d/io/`?** The I/O module reads MSH files and writes result files -- it handles the simulation's I/O. Mesh generation is a fundamentally different operation: it is a computational pipeline (read DEM, compute slopes, generate geometry, invoke external tool) that happens to produce a file. It does not fit the I/O module's scope.

**Why a new subdirectory?** Mesh generation is:
- Optional (the user might provide a pre-made `.msh` file)
- Has unique external dependencies (Gmsh on PATH, GDAL)
- Is a self-contained pipeline with its own internal modules (DEM reader, slope computation, .geo writer, size field writer)
- Will be conditionally compiled (`#ifdef SWMM2D_MESH_GENERATION`)

A separate directory makes the conditional compilation boundary clean and keeps the core simulation code (mesh, solver, coupling, io) free of mesh-generation-specific dependencies.

### Module Ownership

The `meshgen/` directory is owned by the **Mesh teammate** (extending their scope). The DEM reading and slope computation are implementation details of mesh generation, not general-purpose I/O -- so they belong here rather than in `io/`.

---

## 4. API Design

### Decision

A single public function with a configuration struct:

```c
/* meshgen.h */

#ifndef SWMM2D_MESHGEN_H
#define SWMM2D_MESHGEN_H

/*
 * Configuration for terrain-adaptive mesh generation.
 * All lengths are in the same coordinate system as the DEM (typically meters).
 */
typedef struct {
    /* Area of interest polygon (closed ring, first != last) */
    const double *polygon_x;     /* x-coordinates of polygon vertices */
    const double *polygon_y;     /* y-coordinates of polygon vertices */
    int           num_polygon_pts;

    /* DEM input */
    const char   *dem_file;      /* Path to GeoTIFF file */

    /* Triangle size controls */
    double        size_min;      /* Minimum triangle edge length (meters) */
    double        size_max;      /* Maximum triangle edge length (meters) */

    /* Slope thresholds (dimensionless rise/run) */
    double        slope_flat;    /* Slopes below this get size_max (default: 0.01) */
    double        slope_steep;   /* Slopes above this get size_min (default: 0.30) */

    /* Breaklines (optional, can be NULL) */
    const double *breakline_x;   /* x-coordinates of all breakline vertices */
    const double *breakline_y;   /* y-coordinates of all breakline vertices */
    const int    *breakline_sizes; /* number of vertices per breakline */
    int           num_breaklines;  /* number of separate breaklines */

    /* Boundary condition */
    int           default_bc;    /* Default BC for polygon edges (Mesh2D_BCType, default: MESH_BC_NORMAL) */

    /* Output */
    const char   *output_file;   /* Path for the output .msh file */

    /* Optional overrides */
    const char   *gmsh_path;     /* Path to gmsh executable (NULL = search PATH) */
    int           verbosity;     /* 0 = silent, 1 = summary, 2 = Gmsh output */
} MeshGenConfig;

/*
 * Generate a terrain-adaptive triangular mesh.
 *
 * Reads the DEM, computes terrain slope, and invokes Gmsh to generate
 * a triangular mesh with element sizes adapted to local slope magnitude.
 * The output is a Gmsh MSH 2.2 file ready for the solver.
 *
 * This is a pre-simulation step. It can take seconds to minutes depending
 * on domain size and resolution.
 *
 * Returns 0 on success, negative error code on failure.
 * Error codes:
 *   -1  DEM file not found or unreadable
 *   -2  DEM data error (unsupported format, nodata everywhere, etc.)
 *   -3  Invalid polygon (fewer than 3 points, self-intersecting, etc.)
 *   -4  Invalid parameters (size_min >= size_max, etc.)
 *   -5  Gmsh executable not found
 *   -6  Gmsh execution failed (mesh generation error)
 *   -7  Output file could not be written
 *   -8  Memory allocation failure
 */
int meshgen_generate(const MeshGenConfig *config);

/*
 * Set default values in a MeshGenConfig struct.
 * Caller should call this first, then override specific fields.
 */
void meshgen_config_defaults(MeshGenConfig *config);

#endif /* SWMM2D_MESHGEN_H */
```

### Rationale

**Config struct pattern:** A single struct groups all parameters. This avoids functions with 15+ arguments, makes the API self-documenting, and allows adding new parameters without breaking the function signature. The `meshgen_config_defaults()` function ensures sensible defaults -- the caller only needs to set the mandatory fields (polygon, DEM file, output file, size_min, size_max).

**Pre-simulation step:** This function is called independently of the simulation. A typical workflow:

```c
MeshGenConfig cfg;
meshgen_config_defaults(&cfg);
cfg.polygon_x = poly_x;
cfg.polygon_y = poly_y;
cfg.num_polygon_pts = n;
cfg.dem_file = "terrain.tif";
cfg.size_min = 5.0;    /* 5 meter minimum triangle edge */
cfg.size_max = 50.0;   /* 50 meter maximum triangle edge */
cfg.output_file = "mesh.msh";

int err = meshgen_generate(&cfg);
if (err != 0) { /* handle error */ }

/* Later, in the simulation: */
/* mesh2d_read("mesh.msh") via the existing I/O module */
```

**No mesh return value:** The function writes a file, not a `Mesh2D` struct. The separation between mesh generation (writes `.msh`) and mesh loading (reads `.msh` into `Mesh2D`) is intentional. It keeps the generation module decoupled from the runtime data structures and allows users to inspect, edit, or regenerate the mesh file independently.

**Breaklines in the config:** Breaklines are included in the initial API (see Decision 8) because they are critical for hydraulic accuracy and the API should not need to change to add them. The fields are optional (NULL when not used).

---

## 5. Slope-to-Size Mapping

### Decision

**Linear mapping** between slope and triangle size, with user-controllable slope thresholds.

```
t = (slope - slope_flat) / (slope_steep - slope_flat)
t = clamp(t, 0.0, 1.0)
size = size_max - t * (size_max - size_min)
```

Where:
- `slope` is the dimensionless gradient magnitude (rise/run) from Horn's method
- `slope_flat` is the slope below which the maximum element size is used (default: 0.01, i.e., 1% grade)
- `slope_steep` is the slope above which the minimum element size is used (default: 0.30, i.e., 30% grade)
- `size_min`, `size_max` are the user-specified triangle size bounds

### Rationale

**Why linear?** Linear mapping is simple, predictable, and easy to reason about. The user specifies four intuitive parameters: minimum size, maximum size, and the slope range over which refinement occurs. There are no power-law exponents or logarithmic parameters to tune.

**Why not logarithmic or power-law?** These mappings are harder to explain to users, harder to predict the resulting mesh density, and provide marginal benefit for flood modelling meshes. If a user needs more control over the refinement curve, they can adjust `slope_flat` and `slope_steep` to compress or expand the transition zone. This provides sufficient flexibility without introducing a mapping function choice.

**Why user-controllable slope thresholds?** Different terrains have different slope ranges. A mountainous catchment might have slopes ranging from 0% to 100%, while an urban floodplain might range from 0% to 5%. The default thresholds (1% and 30%) are reasonable for general use, but the user should be able to adjust them. This is more useful than choosing between linear/log/power-law mappings.

### Slope Computation

**Horn's method** (3rd-order finite difference on a 3x3 window) as documented in the Research review. This is the most widely used method in GIS and produces stable results with noisy DEM data.

**Optional smoothing:** A 3x3 box filter on the slope grid before mapping to sizes. This prevents sharp size transitions that would produce poor-quality elements. The smoothing is applied internally (not user-configurable in v1) -- it is always beneficial and has negligible cost.

### Nodata Handling

DEM cells with nodata values are assigned `slope = 0` (flat), resulting in coarse mesh elements. If a polygon vertex falls on a nodata cell, the elevation is interpolated from the nearest valid neighbors. If the entire polygon is over nodata, the function returns error -2.

---

## 6. Polygon Input Format

### Decision

**GeoJSON file** as the primary format. The API also accepts coordinates directly via the `polygon_x` / `polygon_y` arrays in `MeshGenConfig`.

### Rationale

The polygon input has two paths:

**1. Programmatic (C API):** The caller passes raw coordinate arrays (`polygon_x`, `polygon_y`, `num_polygon_pts`) directly in the `MeshGenConfig` struct. This is used when the polygon comes from code (e.g., parsed from an input file, generated programmatically). No file format needed.

**2. File-based:** For users who define their area of interest in a GIS tool and want to pass it directly. The function `meshgen_read_polygon_geojson()` reads a GeoJSON file and populates the coordinate arrays.

```c
/*
 * Read a polygon from a GeoJSON file.
 * Allocates polygon_x and polygon_y arrays (caller must free).
 * Returns 0 on success, negative on error.
 */
int meshgen_read_polygon_geojson(const char *geojson_file,
                                  double **polygon_x, double **polygon_y,
                                  int *num_pts);
```

**Why GeoJSON?**
- JSON-based, human-readable, widely supported by all GIS tools
- Simple to parse in C with a lightweight JSON parser (~200 lines for the subset we need)
- No external library dependency (we do not need a full JSON parser -- GeoJSON Polygon is a fixed schema with nested coordinate arrays)
- The GeoJSON spec is an IETF standard (RFC 7946)
- Single file (unlike Shapefile which requires .shp + .shx + .dbf + .prj)

**Why not Shapefile?** Requires either GDAL or a dedicated shapefile reader (multiple files, binary format, DBF table parsing). Heavyweight for passing a single polygon.

**Why not WKT?** WKT is a string format, not a file format. It could work as a string parameter but is less ergonomic than a file for GIS users. Could be added later as a convenience.

**Why not CSV?** No standard schema for polygons. Ambiguous (what are the column names? is it closed? CRS?). Not a GIS-interoperable format.

**Why not embedded in the SWMM input file?** The mesh generation step is independent of the SWMM simulation. Coupling the polygon definition to the SWMM `.inp` file would create an unnecessary dependency on the 1D engine's input parser. This can be added later as a convenience integration when the 1D-2D coupling is implemented.

### Coordinate Reference System

The polygon coordinates must be in the **same CRS as the DEM**. No coordinate reprojection is performed by the mesh generator. If the DEM is in UTM meters and the polygon is in lat/lon, the user must reproject one or the other before calling `meshgen_generate()`. This is documented clearly.

When GDAL is available, a future enhancement could auto-reproject the polygon to match the DEM's CRS using GDAL's OGRSpatialReference API. This is out of scope for the initial implementation.

---

## 7. Output Workflow

### Decision

**Confirmed.** The mesh generator writes a Gmsh MSH 2.2 (ASCII) file to disk. The solver reads this file via the existing MSH 2.2 parser in `io/mesh_reader.c`.

### Workflow

```
meshgen_generate()
    |
    +--> Read DEM (GeoTIFF)
    +--> Compute slope grid (Horn's method)
    +--> Map slope to desired element sizes
    +--> Write size field as Gmsh .pos file (temp)
    +--> Write boundary polygon as Gmsh .geo script (temp)
    +--> Invoke: gmsh -2 -format msh2 -o output.msh input.geo
    +--> Verify output.msh exists and is valid
    +--> Read output.msh, interpolate DEM elevations onto vertex z-coordinates
    +--> Rewrite output.msh with corrected z-values
    +--> Clean up temp files (.geo, .pos)
    |
    v
  output.msh (MSH 2.2 with terrain elevations at vertices)
```

### Elevation Assignment

Gmsh generates the mesh in 2D (all vertices have z=0). After mesh generation, the mesh generator must assign terrain elevations to each vertex:

1. Read the generated `.msh` file (reuse the existing parser or a lightweight vertex-only reader)
2. For each vertex (x, y), look up the DEM and compute elevation via **bilinear interpolation** of the four surrounding DEM cells
3. Rewrite the `.msh` file with the interpolated z-values

This post-processing step is done in C within `meshgen.c`, after the Gmsh subprocess completes. It adds minimal overhead (one pass through the vertex list with a DEM lookup per vertex).

### Physical Groups

The `.geo` script assigns the boundary polygon edges to a physical group named `"normal"` (default open/free outflow boundary). The domain surface is assigned to a physical group named `"domain"`. The user can manually edit boundary conditions after mesh generation by modifying the `.msh` file's physical group assignments, or by providing a boundary condition mapping file to the solver.

Future enhancement: allow the user to tag individual polygon segments with different boundary condition names (e.g., "inflow", "outflow") in the mesh generation API.

---

## 8. Breaklines and Refinement Zones

### Decision

**Yes, the API supports optional breaklines from the initial release.** Refinement zones are deferred.

### Breaklines

Breaklines are polylines embedded in the mesh domain that force mesh edges to align with them. They are critical for hydraulic accuracy at:
- Levees and embankments (where elevation changes sharply along a line)
- Road edges and curbs
- Channel banks
- Walls and building edges

Without breaklines, mesh triangles may straddle these features, averaging their elevations and allowing non-physical flow paths (e.g., water flowing "through" a levee because the triangle that spans it has an averaged elevation lower than the levee crest).

**Implementation:** Breaklines are embedded in the Gmsh geometry as curves within the surface. In the `.geo` script:

```
// Breakline vertices
Point(100) = {x1, y1, 0, size};
Point(101) = {x2, y2, 0, size};
Point(102) = {x3, y3, 0, size};

// Breakline as a curve
Line(200) = {100, 101};
Line(201) = {101, 102};

// Embed the breakline curves in the surface
Line {200, 201} In Surface {1};
```

The `Line ... In Surface` directive tells Gmsh to force mesh edges along these curves. The resulting mesh will have edges exactly aligned with the breaklines.

**API:** Breakline coordinates are passed via the `MeshGenConfig` struct (see Decision 4). Multiple breaklines are supported, each defined by a sequence of (x, y) vertices. The `breakline_sizes` array specifies how many vertices each breakline has, and the `breakline_x`/`breakline_y` arrays contain all breakline vertices concatenated.

Example with 2 breaklines (5 vertices and 3 vertices):
```c
cfg.breakline_x = {x0,x1,x2,x3,x4, x5,x6,x7};
cfg.breakline_y = {y0,y1,y2,y3,y4, y5,y6,y7};
cfg.breakline_sizes = {5, 3};
cfg.num_breaklines = 2;
```

### Refinement Zones

User-defined polygonal refinement regions (e.g., "use 2m triangles inside this polygon") are **deferred to a future release**. The terrain-adaptive sizing handles the most common refinement needs automatically. If a user needs local refinement beyond what slope-based sizing provides, they can:
1. Adjust the global `size_min` to be smaller
2. Add breaklines in the region of interest (which naturally attract finer elements)
3. Post-process the mesh in Gmsh's GUI before running the solver

Refinement zones can be added later by extending `MeshGenConfig` with a list of `(polygon, target_size)` pairs and generating additional PostView fields or constraint regions in the `.geo` script.

---

## 9. CMake Integration

### Decision

Mesh generation is a **conditionally compiled optional feature** controlled by a CMake option. The Gmsh executable is NOT a build dependency -- it is a runtime dependency checked when `meshgen_generate()` is called.

### CMake Configuration

```cmake
# --- Mesh Generation (optional) ---
option(SWMM2D_MESH_GENERATION "Enable built-in mesh generation" ON)

if(SWMM2D_MESH_GENERATION)
    find_package(GDAL REQUIRED)

    # Collect meshgen sources
    file(GLOB SWMM_2D_MESHGEN_SRC ${PROJECT_SOURCE_DIR}/src/swmm2d/meshgen/*.c)
    file(GLOB SWMM_2D_MESHGEN_HDR ${PROJECT_SOURCE_DIR}/src/swmm2d/meshgen/*.h)

    # Add to the 2D library
    target_sources(swmm2d PRIVATE ${SWMM_2D_MESHGEN_SRC} ${SWMM_2D_MESHGEN_HDR})
    target_compile_definitions(swmm2d PRIVATE SWMM2D_MESH_GENERATION)
    target_link_libraries(swmm2d PRIVATE GDAL::GDAL)
endif()
```

### Dependency Summary

| Dependency | Type | When Needed | License | Notes |
|---|---|---|---|---|
| **GDAL** | Build-time (linked) | When meshgen enabled | MIT | DEM reading, full raster format support |
| **Gmsh** | Runtime only (executable) | When `meshgen_generate()` is called | GPL v2+ | Not linked; invoked as subprocess; user must install separately |

### Gmsh NOT a Build Dependency

The Gmsh executable is located at runtime via:
1. The `gmsh_path` field in `MeshGenConfig` (if provided by the caller)
2. Searching the system `PATH` for `gmsh` (Unix) or `gmsh.exe` (Windows)

If Gmsh is not found, `meshgen_generate()` returns error code -5 with a message explaining how to install Gmsh.

This means SWMM2D can be built without Gmsh installed. Users who do not need mesh generation (they provide pre-made `.msh` files) do not need Gmsh at all. Users who need mesh generation install Gmsh separately.

### Conditional Compilation

When `SWMM2D_MESH_GENERATION` is not defined:
- The `meshgen/` sources are not compiled
- `meshgen.h` is still available but all functions return error -5 ("mesh generation not available in this build") via stub implementations
- The rest of SWMM2D (mesh loading, solver, coupling, I/O) works normally

When `SWMM2D_MESH_GENERATION` is defined:
- `dem_reader_gdal.c` is compiled and GDAL is linked
- GDAL is the sole DEM reader (no LibTIFF fallback)

---

## Cross-Cutting Concerns

### Temporary File Management

The mesh generator creates temporary files (`.geo`, `.pos`) in the same directory as the output `.msh` file. Temp files are named with a prefix `_swmm2d_tmp_` and are deleted after successful mesh generation. On failure, temp files are preserved for debugging (with a warning message telling the user where they are).

### Thread Safety

`meshgen_generate()` is NOT thread-safe. It writes temp files to disk and invokes an external process. Multiple concurrent calls with different output directories would be safe in practice but this is not guaranteed. The function is intended to be called once, sequentially, as a pre-simulation step.

### Error Reporting

Errors are reported via return codes (see the API in Decision 4). Detailed error messages are written to stderr. A future enhancement could accept an error callback or message buffer in `MeshGenConfig`.

### Platform Compatibility

- **Windows:** Use `_popen()` / `_pclose()` and search for `gmsh.exe`
- **Linux/macOS:** Use `popen()` / `pclose()` and search for `gmsh`
- GDAL is cross-platform
- Temp file paths use forward slashes internally, converted as needed

---

## Summary Table

| Decision | Choice | Key Driver |
|---|---|---|
| Mesh generator | Gmsh subprocess (not linked) | MIT license preservation; GPL avoidance |
| DEM reader | GDAL (required when meshgen enabled) | Full raster format support; MIT license; single backend |
| Module placement | `src/swmm2d/meshgen/` (new) | Separation of concerns; different dependencies and lifecycle |
| API | Single function + config struct | Clean C API; extensible; self-documenting |
| Slope-to-size mapping | Linear with configurable thresholds | Simple; predictable; sufficient for flood modelling |
| Polygon input | GeoJSON file + direct coordinate arrays | GIS-interoperable; no heavy dependencies |
| Output | MSH 2.2 file with DEM-interpolated z-values | Reuses existing parser; standard format |
| Breaklines | Supported from initial release | Critical for hydraulic accuracy at linear features |
| CMake | Optional feature; Gmsh is runtime-only | Buildable without Gmsh; clean dependency management |

---

## Resolved Questions

1. **Default boundary condition for polygon edges:** **DECIDED** — Default is `NORMAL` (free outflow, zero-gradient), not `WALL`. This matches the "normal condition" from open channel hydraulics. The boundary condition type is an input parameter in `MeshGenConfig` (`default_bc`), so users can override it (e.g., to `WALL` for closed domains). Per-segment BC tagging deferred to a future enhancement.

2. **Gmsh meshing algorithm:** **DECIDED** — Hardcode **Frontal-Delaunay** (Gmsh algorithm 6). Produces the highest quality triangles (most equilateral) for unstructured FVM meshes, which improves solver stability and accuracy. Not user-configurable.

3. **Mesh size validation:** **DECIDED** — No hard limit or warning during mesh generation. Instead:
   - **At mesh generation time:** Print the final cell count as an informational message (no warning threshold).
   - **At solver initialization time:** Check available GPU VRAM, estimate memory required for the mesh, and fail with a clear error if the mesh won't fit. This is the right place to check because only at simulation time do we know the target GPU.
