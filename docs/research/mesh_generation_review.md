# Research Review: Terrain-Adaptive Mesh Generation for SWMM2D

**Date:** 2026-03-23
**Role:** Research Teammate
**Purpose:** Inform Phase 2B implementation of built-in terrain-adaptive mesh generation from DEM data.

---

## Table of Contents

1. [Gmsh C API for Programmatic Meshing](#1-gmsh-c-api-for-programmatic-meshing)
2. [Terrain-Adaptive Size Fields](#2-terrain-adaptive-size-fields)
3. [GeoTIFF / DEM Reading](#3-geotiff--dem-reading)
4. [Alternative Mesh Generators](#4-alternative-mesh-generators)
5. [How Other Open-Source Flood Models Handle Mesh Generation](#5-how-other-open-source-flood-models-handle-mesh-generation)
6. [Recommendations for SWMM2D](#6-recommendations-for-swmm2d)
7. [References](#7-references)

---

## 1. Gmsh C API for Programmatic Meshing

### 1.1 Gmsh as a Library

Gmsh can be used as a linked library, not just as a CLI tool. The Gmsh SDK provides:

- A shared library (`libgmsh.so` / `gmsh.dll`) that can be dynamically linked
- C and C++ header files (`gmshc.h` for C, `gmsh.h` for C++)
- The API is available in C, C++, Python, Julia, and Fortran

To build Gmsh as a shared library from source:

```bash
cd build
cmake -DENABLE_BUILD_DYNAMIC=1 ..
make
make install
```

This installs the Gmsh shared library and the C/C++ header files. External programs link against `libgmsh` and include `gmshc.h`.

Binary SDKs (prebuilt shared libraries + headers) are available for Windows, Linux, and macOS from https://gmsh.info/#Download.

### 1.2 Core C API Functions

The Gmsh C API uses a flat namespace with function names mirroring the object hierarchy (e.g., `gmshModelMeshGenerate` corresponds to `gmsh.model.mesh.generate` in Python). All C API functions take an `int *ierr` as their last parameter for error reporting. Key functions for our use case:

**Initialization / Finalization:**

```c
/* Initialize Gmsh. Must be called before any other API call. */
void gmshInitialize(int argc, char **argv, int readConfigFiles, int run, int *ierr);

/* Finalize Gmsh. Must be called when done. */
void gmshFinalize(int *ierr);
```

**Geometry Construction (Built-in kernel):**

```c
/* Add a point at (x, y, z) with target mesh size 'meshSize'. Returns point tag. */
int gmshModelGeoAddPoint(double x, double y, double z, double meshSize, int tag, int *ierr);

/* Add a straight line between points startTag and endTag. Returns line tag. */
int gmshModelGeoAddLine(int startTag, int endTag, int tag, int *ierr);

/* Add a curve loop from a list of curve tags. Returns loop tag. */
int gmshModelGeoAddCurveLoop(const int *curveTags, size_t curveTags_n, int tag, int reorient, int *ierr);

/* Add a plane surface from a curve loop tag. Returns surface tag. */
int gmshModelGeoAddPlaneSurface(const int *wireTags, size_t wireTags_n, int tag, int *ierr);

/* Synchronize the built-in CAD kernel with the Gmsh model. Must be called
   after geometry creation and before meshing. */
void gmshModelGeoSynchronize(int *ierr);
```

**Alternatively, the OCC (OpenCASCADE) kernel provides higher-level geometry:**

```c
/* Add a rectangle with corner at (x, y, z) and size (dx, dy). Returns surface tag. */
int gmshModelOccAddRectangle(double x, double y, double z, double dx, double dy,
                              int tag, double roundedRadius, int *ierr);

void gmshModelOccSynchronize(int *ierr);
```

**Physical Groups (for boundary condition tagging):**

```c
/* Add a physical group of dimension 'dim' containing entities in 'tags'. */
int gmshModelAddPhysicalGroup(int dim, const int *tags, size_t tags_n, int tag,
                               const char *name, int *ierr);
```

**Mesh Size Fields:**

```c
/* Add a mesh size field of the given type. Returns the field tag. */
int gmshModelMeshFieldAdd(const char *fieldType, int tag, int *ierr);

/* Set a numeric option for field 'tag'. */
void gmshModelMeshFieldSetNumber(int tag, const char *option, double value, int *ierr);

/* Set a string option for field 'tag'. */
void gmshModelMeshFieldSetString(int tag, const char *option, const char *value, int *ierr);

/* Set a list-of-numbers option for field 'tag'. */
void gmshModelMeshFieldSetNumbers(int tag, const char *option,
                                   const double *values, size_t values_n, int *ierr);

/* Set the given field as the background mesh size field. */
void gmshModelMeshFieldSetAsBackgroundMesh(int tag, int *ierr);
```

**Mesh Size Callback:**

```c
/* Set a global mesh size callback. The callback receives (dim, tag, x, y, z, lc)
   and returns the desired mesh size. Called each time the mesh size is queried. */
void gmshModelMeshSetSizeCallback(
    double (*callback)(int dim, int tag, double x, double y, double z, double lc, void *data),
    void *data, int *ierr);
```

**Mesh Generation and I/O:**

```c
/* Generate mesh up to dimension 'dim' (1, 2, or 3). */
void gmshModelMeshGenerate(int dim, int *ierr);

/* Write the model to a file. Format is determined by extension (.msh, .vtk, etc.). */
void gmshWrite(const char *fileName, int *ierr);

/* Set a numeric Gmsh option. */
void gmshOptionSetNumber(const char *name, double value, int *ierr);
```

### 1.3 Mesh Size Fields In Detail

Gmsh determines mesh element size by computing the minimum of several values:
1. Model bounding box size
2. Mesh sizes prescribed at geometry points (if `Mesh.MeshSizeFromPoints` is enabled)
3. Curvature-based sizing (if `Mesh.MeshSizeFromCurvature` is enabled)
4. The background mesh field (if set)
5. Per-entity mesh size constraints
6. The mesh size callback return value (if set)

The result is then clamped to `[Mesh.MeshSizeMin, Mesh.MeshSizeMax]` and multiplied by `Mesh.MeshSizeFactor`.

**Key field types for terrain-adaptive meshing:**

#### MathEval Field
Specifies mesh size as an explicit mathematical function of spatial coordinates (x, y, z).

```c
int f = gmshModelMeshFieldAdd("MathEval", -1, &ierr);
gmshModelMeshFieldSetString(f, "F", "0.01 * x + 0.005", &ierr);
```

The expression can reference `x`, `y`, `z` and standard math functions (`sin`, `cos`, `sqrt`, `abs`, etc.). This is useful when mesh size can be expressed as a closed-form function of position.

#### Threshold Field
Maps the output of another field (typically a Distance field) to a mesh size using a piecewise linear ramp:
- Below `DistMin`: use `LcMin`
- Above `DistMax`: use `LcMax`
- Between: linear interpolation (or sigmoid if `Sigmoid` is set)

```c
int f_thresh = gmshModelMeshFieldAdd("Threshold", -1, &ierr);
gmshModelMeshFieldSetNumber(f_thresh, "IField", distance_field_tag, &ierr);
gmshModelMeshFieldSetNumber(f_thresh, "LcMin", 0.01, &ierr);
gmshModelMeshFieldSetNumber(f_thresh, "LcMax", 0.1, &ierr);
gmshModelMeshFieldSetNumber(f_thresh, "DistMin", 0.05, &ierr);
gmshModelMeshFieldSetNumber(f_thresh, "DistMax", 0.5, &ierr);
```

#### Min Field
Takes the minimum of multiple fields. Used to combine several refinement criteria:

```c
int f_min = gmshModelMeshFieldAdd("Min", -1, &ierr);
double field_list[] = {f1, f2, f3};
gmshModelMeshFieldSetNumbers(f_min, "FieldsList", field_list, 3, &ierr);
gmshModelMeshFieldSetAsBackgroundMesh(f_min, &ierr);
```

#### PostView Field
Uses a scalar post-processing view as the mesh size field. Nodal values in the view are the target element sizes. This is the most general approach for spatially varying mesh sizes from external data (like DEM-derived slope).

#### Mesh Size Callback (Most Relevant for Our Use Case)
The `setSizeCallback` API function allows setting a C callback that is called each time Gmsh queries mesh size at a point. This is the most direct way to implement terrain-adaptive sizing:

```c
/* User data: pointer to DEM data and slope-to-size mapping parameters */
typedef struct {
    float *slope_grid;    /* precomputed slope magnitude grid */
    double ox, oy;        /* grid origin */
    double dx, dy;        /* grid cell size */
    int nx, ny;           /* grid dimensions */
    double size_min;      /* minimum triangle size */
    double size_max;      /* maximum triangle size */
    double slope_min;     /* slope below which size = size_max */
    double slope_max;     /* slope above which size = size_min */
} SlopeFieldData;

double terrain_size_callback(int dim, int tag,
                             double x, double y, double z,
                             double lc, void *data)
{
    SlopeFieldData *sf = (SlopeFieldData *)data;

    /* Map (x, y) to grid indices */
    int col = (int)((x - sf->ox) / sf->dx);
    int row = (int)((sf->oy - y) / sf->dy);  /* y-axis typically flipped in rasters */

    /* Clamp to grid bounds */
    if (col < 0) col = 0;
    if (col >= sf->nx) col = sf->nx - 1;
    if (row < 0) row = 0;
    if (row >= sf->ny) row = sf->ny - 1;

    float slope = sf->slope_grid[row * sf->nx + col];

    /* Linear mapping: steep -> small, flat -> large */
    double t = (slope - sf->slope_min) / (sf->slope_max - sf->slope_min);
    if (t < 0.0) t = 0.0;
    if (t > 1.0) t = 1.0;

    double size = sf->size_max - t * (sf->size_max - sf->size_min);
    return size;
}
```

Then in the mesh generation code:

```c
gmshModelMeshSetSizeCallback(terrain_size_callback, &slope_data, &ierr);
/* Disable other sizing sources so callback dominates */
gmshOptionSetNumber("Mesh.MeshSizeFromPoints", 0, &ierr);
gmshOptionSetNumber("Mesh.MeshSizeFromCurvature", 0, &ierr);
gmshOptionSetNumber("Mesh.MeshSizeMin", size_min, &ierr);
gmshOptionSetNumber("Mesh.MeshSizeMax", size_max, &ierr);
gmshModelMeshGenerate(2, &ierr);
```

### 1.4 Complete Workflow Example (Pseudocode in C)

```c
#include "gmshc.h"

void generate_terrain_mesh(
    const double *polygon_x, const double *polygon_y, int num_polygon_pts,
    const float *dem_data, int dem_nx, int dem_ny,
    double dem_ox, double dem_oy, double dem_dx, double dem_dy,
    double size_min, double size_max,
    const char *output_msh_file)
{
    int ierr;

    /* 1. Initialize Gmsh */
    gmshInitialize(0, NULL, 0, 0, &ierr);
    gmshModelAdd("terrain", &ierr);

    /* 2. Create polygon geometry (boundary of area of interest) */
    int *point_tags = malloc(num_polygon_pts * sizeof(int));
    int *line_tags  = malloc(num_polygon_pts * sizeof(int));

    for (int i = 0; i < num_polygon_pts; i++) {
        point_tags[i] = gmshModelGeoAddPoint(
            polygon_x[i], polygon_y[i], 0.0, size_max, -1, &ierr);
    }

    for (int i = 0; i < num_polygon_pts; i++) {
        int next = (i + 1) % num_polygon_pts;
        line_tags[i] = gmshModelGeoAddLine(point_tags[i], point_tags[next], -1, &ierr);
    }

    int loop = gmshModelGeoAddCurveLoop(line_tags, num_polygon_pts, -1, 0, &ierr);
    int surf = gmshModelGeoAddPlaneSurface(&loop, 1, -1, &ierr);
    gmshModelGeoSynchronize(&ierr);

    /* 3. Tag boundary as "wall" physical group */
    gmshModelAddPhysicalGroup(1, line_tags, num_polygon_pts, -1, "wall", &ierr);
    gmshModelAddPhysicalGroup(2, &surf, 1, -1, "domain", &ierr);

    /* 4. Compute slope grid from DEM */
    float *slope_grid = compute_slope_grid(dem_data, dem_nx, dem_ny, dem_dx, dem_dy);

    /* 5. Set up size callback */
    SlopeFieldData sf = {
        .slope_grid = slope_grid,
        .ox = dem_ox, .oy = dem_oy,
        .dx = dem_dx, .dy = dem_dy,
        .nx = dem_nx, .ny = dem_ny,
        .size_min = size_min, .size_max = size_max,
        .slope_min = 0.01,    /* slopes below 1% get coarsest mesh */
        .slope_max = 0.30     /* slopes above 30% get finest mesh */
    };
    gmshModelMeshSetSizeCallback(terrain_size_callback, &sf, &ierr);

    /* 6. Configure meshing options */
    gmshOptionSetNumber("Mesh.MeshSizeFromPoints", 0, &ierr);
    gmshOptionSetNumber("Mesh.MeshSizeFromCurvature", 0, &ierr);
    gmshOptionSetNumber("Mesh.MeshSizeMin", size_min, &ierr);
    gmshOptionSetNumber("Mesh.MeshSizeMax", size_max, &ierr);
    gmshOptionSetNumber("Mesh.Algorithm", 5, &ierr);  /* Delaunay */
    gmshOptionSetNumber("Mesh.MshFileVersion", 2.2, &ierr);  /* Output MSH 2.2 */

    /* 7. Generate 2D mesh */
    gmshModelMeshGenerate(2, &ierr);

    /* 8. Write mesh file */
    gmshWrite(output_msh_file, &ierr);

    /* 9. Clean up */
    gmshFinalize(&ierr);
    free(point_tags);
    free(line_tags);
    free(slope_grid);
}
```

### 1.5 Gmsh License Implications

**Gmsh is GPL v2+ with a linking exception.**

The Gmsh license is the GNU General Public License version 2 or later, with a specific exception: the copyright holders grant permission to combine Gmsh with code included in the standard releases of several libraries (Netgen, METIS, OpenCASCADE, ParaView) under their respective licenses.

**Implications for SWMM2D:**

- **Dynamic linking:** Linking against `libgmsh.so`/`gmsh.dll` dynamically is the safest approach. Under the FSF's interpretation, dynamic linking to a GPL library creates a combined work subject to GPL. However, this is legally debated, and many projects dynamically link to GPL libraries in practice.

- **SWMM2D is open source:** If SWMM2D is released under a GPL-compatible license (GPL v2+, or even MIT/BSD if the project is willing to accept that the combined binary distribution must satisfy GPL terms), then linking to Gmsh is straightforward.

- **Subprocess approach (GPL-free alternative):** If GPL contamination is a concern, SWMM2D can invoke `gmsh` as a subprocess (via `system()` or `popen()`) rather than linking against the library. This clearly avoids creating a combined work. The workflow would be: (a) write a `.geo` script to a temp file, (b) invoke `gmsh -2 -format msh2 temp.geo -o output.msh`, (c) read the resulting `.msh` file. However, this loses the callback-based size control and requires encoding the size field in the `.geo` script.

- **Practical recommendation:** Since SWMM2D is an open-source project built on EPA SWMM (public domain), releasing under GPL v2+ is reasonable and would make Gmsh linking fully compliant. The C API with `setSizeCallback` is far more powerful than the subprocess approach.

---

## 2. Terrain-Adaptive Size Fields

### 2.1 Computing Terrain Gradient/Slope from DEM

The slope (gradient magnitude) at each DEM cell is the primary input for terrain-adaptive sizing. The standard approach uses finite differences on a 3x3 window.

**Horn's Method (3rd-order finite difference, most widely used):**

Given a 3x3 window of elevation values around cell (i, j):

```
a  b  c
d  e  f
g  h  k
```

The partial derivatives are:

```
dz/dx = ((c + 2f + k) - (a + 2d + g)) / (8 * dx)
dz/dy = ((g + 2h + k) - (a + 2b + c)) / (8 * dy)
```

Slope magnitude:

```
slope = sqrt((dz/dx)^2 + (dz/dy)^2)
```

This gives slope as a dimensionless ratio (rise/run). For a 30% slope, `slope = 0.30`.

**Implementation in C:**

```c
/*
 * Compute slope magnitude grid from a DEM raster.
 *
 * dem:     row-major elevation array [ny * nx], top-to-bottom
 * nx, ny:  raster dimensions
 * dx, dy:  cell size in map units (meters)
 * out:     output slope array [ny * nx], caller-allocated
 *
 * Uses Horn's method. Boundary cells use one-sided differences.
 */
void compute_slope_horn(const float *dem, int nx, int ny,
                        double dx, double dy, float *out)
{
    for (int r = 0; r < ny; r++) {
        for (int c = 0; c < nx; c++) {
            /* Clamp neighbor indices to grid bounds */
            int r0 = (r > 0)      ? r - 1 : r;
            int r2 = (r < ny - 1) ? r + 1 : r;
            int c0 = (c > 0)      ? c - 1 : c;
            int c2 = (c < nx - 1) ? c + 1 : c;

            float a = dem[r0 * nx + c0];
            float b = dem[r0 * nx + c ];
            float cc_= dem[r0 * nx + c2];
            float d = dem[r  * nx + c0];
            /* e = dem[r * nx + c]; -- center cell, not used */
            float f = dem[r  * nx + c2];
            float g = dem[r2 * nx + c0];
            float h = dem[r2 * nx + c ];
            float k = dem[r2 * nx + c2];

            float dzdx = ((cc_ + 2.0f * f + k) - (a + 2.0f * d + g)) / (8.0f * (float)dx);
            float dzdy = ((g + 2.0f * h + k) - (a + 2.0f * b + cc_)) / (8.0f * (float)dy);

            out[r * nx + c] = sqrtf(dzdx * dzdx + dzdy * dzdy);
        }
    }
}
```

**Alternative: Zevenbergen-Thorne** -- uses a 2nd-order polynomial fit to the 3x3 window, which is smoother and less sensitive to noise. Appropriate for smooth terrain. For flood modelling where DEMs may have noise (e.g., LiDAR), Horn's method is more standard and recommended.

### 2.2 Mapping Slope to Triangle Size

The mapping from slope magnitude to desired element size should be:
- **Flat terrain (low slope):** Large triangles (up to `size_max`)
- **Steep terrain (high slope):** Small triangles (down to `size_min`)

**Linear mapping (simplest):**

```
size(slope) = size_max - (slope / slope_threshold) * (size_max - size_min)
clamped to [size_min, size_max]
```

Where `slope_threshold` is the slope value at which the minimum size is reached (e.g., 0.3 for 30% grade).

**Logarithmic mapping (better for wide slope ranges):**

```
t = log(1 + slope) / log(1 + slope_threshold)
size = size_max - t * (size_max - size_min)
clamped to [size_min, size_max]
```

This gives more gradual refinement for moderate slopes and sharper refinement at high slopes.

**Power-law mapping:**

```
t = (slope / slope_threshold) ^ alpha
size = size_max * (size_min / size_max) ^ t
```

With `alpha = 0.5` giving square-root behavior (moderate refinement), `alpha = 1.0` being linear, and `alpha = 2.0` giving aggressive refinement only at high slopes.

**Practical recommendation:** Start with linear mapping. It is simple, predictable, and gives good results. The user controls `size_min`, `size_max`, and the slope thresholds are set to sensible defaults (e.g., `slope_min = 0.01`, `slope_max = 0.30`). Power-law or logarithmic mappings can be offered as advanced options later.

### 2.3 Smoothing Considerations

Abrupt transitions in mesh size lead to poor-quality elements (highly anisotropic triangles). Gmsh's meshing algorithm handles some amount of size gradation internally, but it helps to:

1. **Smooth the slope grid** before mapping to sizes -- a simple Gaussian blur or box filter on the slope raster (e.g., 3x3 or 5x5 averaging) prevents sharp size jumps.
2. **Use Gmsh's `Mesh.MeshSizeExtendFromBoundary`** option, which extends mesh size information from boundary edges into the interior.
3. **Ensure the size ratio between adjacent cells is bounded** -- Gmsh's default gradation (controlled by `Mesh.MeshSizeExtendFromBoundary` and the internal algorithms) typically maintains a growth ratio of ~1.3-1.5x, which produces well-shaped elements.

### 2.4 Existing Examples of Gmsh + DEM-Based Meshing

No widely-cited examples of Gmsh specifically being used with DEM data for terrain-adaptive flood mesh generation were found in the literature. However:

- The SeisSol earthquake simulation project uses Gmsh with geographic data and size fields for generating terrain-conforming meshes from topographic data.
- The pyGIMLi geophysical inversion library demonstrates Gmsh-based mesh generation with spatially varying resolution driven by geographic data.
- The pandamesh library (Deltares) provides Gmsh-based mesh generation with size fields for hydrological modelling.

The approach of using a `setSizeCallback` that queries a precomputed slope raster is novel in terms of direct implementation but follows the standard Gmsh pattern. It is the most efficient approach for our use case because it avoids creating an intermediate PostView or background mesh.

---

## 3. GeoTIFF / DEM Reading

### 3.1 GDAL C API

GDAL (Geospatial Data Abstraction Library) is the standard library for reading raster geospatial data. It supports GeoTIFF and hundreds of other formats.

**License:** MIT/X11 (permissive). Fully compatible with GPL and any open-source license. However, note that GDAL can be built against dependencies with more restrictive licenses (LGPL, GPL); the GDAL core itself is MIT.

**Core C API for reading a GeoTIFF DEM:**

```c
#include "gdal.h"
#include "cpl_conv.h"  /* for CPLMalloc */

int read_dem_geotiff(const char *filename,
                     float **out_data, int *out_nx, int *out_ny,
                     double *out_geotransform)
{
    GDALAllRegister();  /* Register all GDAL drivers */

    GDALDatasetH dataset = GDALOpen(filename, GA_ReadOnly);
    if (dataset == NULL) return -1;

    int nx = GDALGetRasterXSize(dataset);
    int ny = GDALGetRasterYSize(dataset);

    /* Geotransform: [origin_x, pixel_width, 0, origin_y, 0, pixel_height]
     * pixel_height is typically negative (north-up convention).
     * origin_x, origin_y = top-left corner coordinates. */
    double gt[6];
    GDALGetGeoTransform(dataset, gt);

    /* Read band 1 (elevation) */
    GDALRasterBandH band = GDALGetRasterBand(dataset, 1);

    float *data = (float *)CPLMalloc(sizeof(float) * nx * ny);
    CPLErr err = GDALRasterIO(band,
                              GF_Read,       /* read mode */
                              0, 0,          /* x-offset, y-offset */
                              nx, ny,        /* source width, height */
                              data,          /* destination buffer */
                              nx, ny,        /* buffer width, height */
                              GDT_Float32,   /* output data type */
                              0, 0);         /* pixel/line spacing (0 = default) */

    GDALClose(dataset);

    if (err != CE_None) {
        CPLFree(data);
        return -2;
    }

    *out_data = data;
    *out_nx = nx;
    *out_ny = ny;
    memcpy(out_geotransform, gt, 6 * sizeof(double));
    return 0;
}
```

**Geotransform interpretation:**

```
pixel_x = gt[0] + col * gt[1] + row * gt[2]
pixel_y = gt[3] + col * gt[4] + row * gt[5]
```

For a standard north-up image: `gt[2] = 0`, `gt[4] = 0`, `gt[1] > 0` (pixel width), `gt[5] < 0` (pixel height, negative). So:

```
x = gt[0] + col * gt[1]           /* easting */
y = gt[3] + row * gt[5]           /* northing (decreases with row) */
```

**GDAL as a dependency:** GDAL is a large library with many optional dependencies. For SWMM2D, only the GeoTIFF driver is needed. GDAL can be built with minimal drivers (`-DGDAL_BUILD_OPTIONAL_DRIVERS=OFF -DOGR_BUILD_OPTIONAL_DRIVERS=OFF`) to reduce the dependency footprint. On most systems, GDAL is available as a system package (`libgdal-dev` on Debian/Ubuntu, `gdal` via vcpkg/conan on Windows).

### 3.2 Lighter Alternatives to GDAL

#### LibTIFF + LibGeoTIFF

**LibTIFF** (`libtiff`) is the foundational TIFF reading library. **LibGeoTIFF** (`libgeotiff`) sits on top of LibTIFF and adds GeoTIFF metadata parsing (coordinate systems, geotransform).

**License:** LibTIFF uses a permissive BSD-like license. LibGeoTIFF uses an MIT/X11-style license.

**Approach:** Use LibTIFF to read the raster pixels and LibGeoTIFF to extract the geospatial metadata.

```c
#include "tiffio.h"
#include "geotiff.h"
#include "geo_normalize.h"
#include "xtiffio.h"

int read_dem_libtiff(const char *filename,
                     float **out_data, int *out_nx, int *out_ny,
                     double *out_origin_x, double *out_origin_y,
                     double *out_pixel_w, double *out_pixel_h)
{
    TIFF *tif = XTIFFOpen(filename, "r");
    if (!tif) return -1;

    uint32_t w, h;
    uint16_t bps, spp, sf;
    TIFFGetField(tif, TIFFTAG_IMAGEWIDTH, &w);
    TIFFGetField(tif, TIFFTAG_IMAGELENGTH, &h);
    TIFFGetField(tif, TIFFTAG_BITSPERSAMPLE, &bps);
    TIFFGetField(tif, TIFFTAG_SAMPLESPERPIXEL, &spp);
    TIFFGetField(tif, TIFFTAG_SAMPLEFORMAT, &sf);

    /* Read geotransform from GeoTIFF tags */
    GTIF *gtif = GTIFNew(tif);
    /* ... extract ModelTiepoint and ModelPixelScale tags ... */
    GTIFFree(gtif);

    /* Read pixel data scanline-by-scanline */
    float *data = malloc(sizeof(float) * w * h);
    for (uint32_t row = 0; row < h; row++) {
        TIFFReadScanline(tif, data + row * w, row, 0);
    }

    XTIFFClose(tif);

    *out_data = data;
    *out_nx = (int)w;
    *out_ny = (int)h;
    return 0;
}
```

**Pros:**
- Much lighter dependency than GDAL (~500 KB vs ~50 MB)
- Only two small libraries (libtiff + libgeotiff)
- Both use permissive licenses

**Cons:**
- Only supports GeoTIFF (no other raster formats)
- More manual parsing of GeoTIFF metadata (tie points, pixel scale, coordinate transforms)
- No automatic handling of different data types (Int16, Float32, Float64) -- must handle each manually
- No automatic nodata value handling
- No coordinate reprojection

#### Minimal Custom GeoTIFF Reader

For absolute minimal dependencies, a custom GeoTIFF reader using only LibTIFF (without LibGeoTIFF) is feasible. The ModelPixelScale and ModelTiepoint TIFF tags (tags 33550 and 33922) provide the geotransform directly. This requires about 100-150 lines of C code.

### 3.3 Recommendation

**Use GDAL for initial implementation.** Reasons:

1. GDAL is the de facto standard. Any user who has GeoTIFF data already has GDAL installed (or can install it trivially).
2. GDAL handles all edge cases: different data types, nodata values, band interleaving, tiled vs. stripped TIFFs, compression.
3. The C API is minimal for our use case (6-8 function calls to read a band).
4. MIT license -- no issues.
5. GDAL is already a required dependency for most GIS workflows.

**Offer a LibTIFF-only fallback as a CMake option** (`SWMM2D_USE_GDAL=OFF`). This keeps the core buildable on systems without GDAL, at the cost of only supporting basic GeoTIFF files (Float32, uncompressed or deflate-compressed, north-up orientation).

---

## 4. Alternative Mesh Generators

### 4.1 Triangle (Shewchuk)

**Overview:** Triangle is a high-quality 2D Delaunay mesh generator written by Jonathan Shewchuk. It is a single C file (~30,000 lines) that implements constrained Delaunay triangulation with Ruppert's refinement algorithm.

**License:** Restrictive non-commercial. Triangle may be freely used for private, research, and institutional purposes. Distribution as part of a commercial system requires direct arrangement with the author. This is **not** a standard open-source license (not OSI-approved).

**Terrain-adaptive sizing capability:**

- **Per-triangle area constraints:** Triangle supports an `.area` file that specifies a maximum area for each triangle. Combined with a coarse initial mesh whose triangles are refined based on local slope, this enables terrain-adaptive refinement.

- **`triunsuitable()` callback:** The most powerful mechanism. By compiling with `-DEXTERNAL_TEST`, Triangle calls an external `triunsuitable()` function for every candidate triangle to decide whether to refine it. This function receives the triangle's vertex coordinates and area, and returns 1 (refine) or 0 (accept).

```c
/* Example triunsuitable callback for terrain-adaptive refinement */
int triunsuitable(double *v1, double *v2, double *v3, double area)
{
    /* Compute centroid */
    double cx = (v1[0] + v2[0] + v3[0]) / 3.0;
    double cy = (v1[1] + v2[1] + v3[1]) / 3.0;

    /* Look up slope at centroid from DEM */
    double slope = lookup_slope(cx, cy);

    /* Compute desired max area from slope */
    double max_area = slope_to_max_area(slope);

    return (area > max_area) ? 1 : 0;
}
```

- **No built-in size field mechanism** -- no equivalent of Gmsh's MathEval, Threshold, or Min fields. All adaptive sizing must go through the callback or area file.

**Pros:**
- Single C file -- trivially embeddable, no build system complexity
- Extremely well-tested, robust, high-quality output
- The `triunsuitable()` callback is a clean mechanism for terrain-adaptive sizing
- No external dependencies
- Produces Delaunay-quality meshes with guaranteed angle bounds

**Cons:**
- License prohibits commercial distribution without permission
- No built-in geometry kernel (user must define input as PSLG -- planar straight-line graph)
- No size field infrastructure -- only the callback
- Output is Triangle's own `.node`/`.ele` format (not MSH 2.2, would need conversion)
- Less actively maintained than Gmsh

### 4.2 CGAL (Computational Geometry Algorithms Library)

**Overview:** CGAL provides a 2D mesh generation package (`Mesh_2`) based on Delaunay refinement. It supports conforming and constrained Delaunay triangulations with size and shape criteria.

**License:** The `Mesh_2` package is **GPL**. Some CGAL packages are LGPL, but 2D meshing is GPL.

**Terrain-adaptive sizing:**
- Supports variable size bounds over the domain via a sizing field concept
- The size criterion can be any function that returns the maximum allowed edge length or circumradius at a given point
- `Adaptive_sizing_field` in Polygon Mesh Processing adapts edge lengths to local curvature

**Pros:**
- Mathematically rigorous with proven quality guarantees
- Rich geometry kernel
- Supports variable sizing

**Cons:**
- **C++ only** -- no C API. SWMM2D is a C project; using CGAL would require a C++ wrapper
- GPL license for the 2D meshing module
- Heavy dependency (large library, many template-heavy headers)
- Compilation is slow due to heavy template usage
- Overkill for 2D triangular mesh generation

**Verdict:** Not recommended for SWMM2D due to C++ requirement and dependency weight.

### 4.3 Mmg (Mmg Platform)

**Overview:** Open-source mesh adaptation platform. `mmg2d` handles 2D triangular mesh adaptation (remeshing with metric-based sizing).

**License:** LGPL v3.

**Terrain-adaptive sizing:** Supports metric-based adaptation -- a sizing metric tensor can be prescribed at each vertex, controlling both element size and anisotropy. Well-suited for terrain-adaptive meshes where one might want anisotropic elements aligned with contour lines.

**Pros:**
- LGPL license (can link dynamically without GPL contamination)
- C API available
- Supports anisotropic mesh adaptation (useful for terrain with strong directional features)

**Cons:**
- Primarily a *remeshing* tool (adapts an existing mesh), not a *generator*. Needs an initial mesh.
- Less widely used than Gmsh or Triangle
- Documentation is less extensive

### 4.4 Summary Comparison

| Generator | Language | License | Size Fields | Adaptive Sizing | Dependency Weight |
|-----------|----------|---------|------------|-----------------|-------------------|
| **Gmsh** | C/C++ API | GPL v2+ (with exception) | Rich (MathEval, Threshold, callback, PostView) | Excellent | Medium (shared lib) |
| **Triangle** | C | Non-commercial restriction | None (callback only) | Good (via callback) | Minimal (single file) |
| **CGAL** | C++ | GPL | Yes (sizing field) | Excellent | Heavy |
| **Mmg** | C | LGPL v3 | Metric-based | Good (anisotropic) | Medium |

---

## 5. How Other Open-Source Flood Models Handle Mesh Generation

### 5.1 HEC-RAS 2D (US Army Corps of Engineers)

HEC-RAS is a publicly available (not open-source in the traditional sense) hydraulic modelling system developed by the US Army Corps of Engineers Hydrologic Engineering Center.

**Mesh generation approach:**
- Uses Delaunay triangulation to create a computational mesh, then constructs a Voronoi diagram (dual mesh). The solver operates on the Voronoi cells, not the triangles directly.
- **Terrain-adaptive meshing:** HEC-RAS supports adaptive 2D meshing where element size and shape are determined by the underlying terrain elevation change. Fine elements are placed where terrain varies significantly; coarse elements are placed in flat areas.
- **Breaklines:** Users define polylines ("breaklines") along linear terrain features (levees, road embankments, channel banks). The mesh generator enforces cell faces along these breaklines. This is critical for hydraulic accuracy -- without breaklines, a cell could straddle a levee, averaging its elevation and allowing water to flow where it should not.
- **DEM preprocessing:** Rather than resolving all terrain detail in the mesh, HEC-RAS preprocesses the DEM to create detailed elevation-volume relationships for each cell. This means the effects of the underlying terrain are captured even with relatively coarse computational cells (the "subgrid" approach).
- **Iterative refinement:** The mesh can be locally refined in regions of interest by defining "refinement regions" with smaller cell sizes.

**Key takeaway for SWMM2D:** The breakline concept is powerful and should be considered as a future feature. The subgrid approach (precomputing elevation-volume tables per cell from the full DEM) is an important optimization that decouples mesh resolution from terrain resolution. The terrain-adaptive sizing is the primary feature we need for Phase 2B.

### 5.2 ANUGA (Geoscience Australia / ANU)

ANUGA is an open-source (GPL v2) Python-based 2D flood/tsunami model using finite volume methods on unstructured triangular meshes.

**Mesh generation approach:**
- Built-in mesh generator based on Triangle (Shewchuk's library).
- **`anuga.create_domain_from_regions()`:** The primary mesh creation function. Users specify:
  - A bounding polygon (model boundary)
  - A `maximum_triangle_area` for the base resolution
  - `interior_regions`: a list of `(polygon, resolution)` pairs for local refinement
  - `boundary_tags`: named boundary segments

```python
domain = anuga.create_domain_from_regions(
    bounding_polygon,
    boundary_tags={'south': [0], 'east': [1], 'north': [2], 'west': [3]},
    maximum_triangle_area=base_resolution,
    interior_regions=[[refined_polygon, fine_resolution]]
)
```

- **Terrain is applied AFTER meshing:** ANUGA generates the mesh based on geometric regions and resolution criteria, then *interpolates* the DEM onto the mesh vertices using `domain.set_quantity('elevation', filename='dem.tif')`. The mesh itself is not terrain-adaptive -- resolution is controlled by user-defined regions, not by terrain slope.

**Key takeaway for SWMM2D:** ANUGA's approach is simpler but less sophisticated -- the mesh does not adapt to terrain features automatically. Users must manually identify regions needing refinement. Our approach (automatic terrain-adaptive sizing from DEM slope) is more automated and should produce better meshes for general use. However, ANUGA's region-based refinement could be offered as a complementary feature (user-defined refinement polygons).

### 5.3 LISFLOOD-FP (University of Bristol)

LISFLOOD-FP is an open-source (GPL v3) raster-based flood model.

**Mesh generation approach:**
- **No mesh generation** in the traditional sense. LISFLOOD-FP operates on a regular raster grid -- the computational grid IS the DEM raster (or a resampled version of it). Every raster cell is a computational cell.
- More recent versions (8.0+) support non-uniform grids via multiresolution analysis (MRA) of multiwavelets. The DEM is projected onto a wavelet basis, and cells are refined/coarsened based on wavelet coefficients. This is a terrain-adaptive approach but operates on structured (quad-tree-like) grids, not unstructured triangles.
- The subgrid channel model represents narrow channels at sub-cell resolution using 1D cross-sections embedded in the 2D grid.

**Key takeaway for SWMM2D:** LISFLOOD-FP's wavelet-based non-uniform grid is an interesting approach but applies to structured grids. Not directly applicable to our unstructured triangular mesh approach. The subgrid concept (representing sub-cell features) is relevant as a future optimization.

### 5.4 Summary of Open-Source Flood Model Mesh Generation

| Model | Mesh Type | Generator | Terrain-Adaptive | DEM-Driven Sizing |
|-------|-----------|-----------|-------------------|-------------------|
| HEC-RAS | Voronoi (from Delaunay) | Built-in | Yes (elevation change) | Yes + breaklines + subgrid |
| ANUGA | Unstructured triangular | Triangle (built-in) | No (region-based only) | No (DEM interpolated after) |
| LISFLOOD-FP | Structured raster | None (uses DEM grid) | Via wavelets (structured) | N/A (grid = raster) |
| **SWMM2D (proposed)** | Unstructured triangular | Gmsh (library) | Yes (DEM slope) | Yes (slope-to-size callback) |

No existing open-source flood model implements exactly our proposed approach (Gmsh library with DEM-slope-driven size callback for unstructured triangular meshes). This makes SWMM2D's approach novel but well-grounded in established techniques (Gmsh's proven meshing algorithms + standard slope computation from DEM).

---

## 6. Recommendations for SWMM2D

### 6.1 Primary Recommendation: Gmsh Library with Size Callback

**Use Gmsh as a dynamically linked library with the `setSizeCallback` API for terrain-adaptive mesh generation.**

Rationale:
1. Gmsh is the most capable open-source mesh generator with a complete C API
2. The `setSizeCallback` mechanism is a perfect fit: precompute a slope grid from the DEM, then return appropriate mesh sizes based on slope lookup during meshing
3. Gmsh natively outputs MSH 2.2, which is our chosen mesh format -- no format conversion needed
4. Physical groups for boundary condition tagging work naturally with the geometry API
5. Gmsh handles mesh quality (Delaunay algorithms, size gradation) internally

### 6.2 DEM Reading: GDAL Primary, LibTIFF Fallback

Use GDAL as the primary GeoTIFF reader, with an optional LibTIFF-only build for minimal-dependency environments.

### 6.3 Slope Computation: Horn's Method

Use Horn's 3rd-order finite difference method for slope computation. Apply optional Gaussian smoothing to the slope grid before use as a size field.

### 6.4 Mesh Generation Pipeline

The complete pipeline for terrain-adaptive mesh generation:

```
1. Read DEM (GeoTIFF) via GDAL
2. Compute slope grid via Horn's method
3. (Optional) Smooth slope grid
4. Initialize Gmsh
5. Create polygon geometry (area of interest boundary)
6. Set up size callback with slope grid + size mapping parameters
7. Generate 2D mesh
8. Write MSH 2.2 file
9. Finalize Gmsh
10. Read MSH 2.2 file with existing parser -> Mesh2D struct
```

Steps 1-9 are the mesh generation module. Step 10 uses the existing I/O module.

### 6.5 Assigning Elevation to Mesh Vertices

After mesh generation, mesh vertex z-coordinates must be set from the DEM:

1. Gmsh generates the mesh in 2D (x, y plane)
2. For each mesh vertex, look up its (x, y) position in the DEM and interpolate the elevation
3. Bilinear interpolation of the four nearest DEM cells is standard and sufficient
4. Store the interpolated z-values in the MSH file's vertex z-coordinates

This can be done either:
- **Inside Gmsh** by setting z-coordinates on geometry points (only works for boundary points)
- **After meshing** by reading the MSH file, interpolating DEM elevations for all vertices, and rewriting the z-coordinates

The second approach is more general and recommended.

### 6.6 Future Enhancements (Post Phase 2B)

1. **Breaklines:** Allow users to define polylines that the mesh must conform to (channel banks, levees, roads). Gmsh supports embedding curves in surfaces, which forces mesh edges along the curve.
2. **User-defined refinement regions:** Allow polygon-based refinement regions with explicit size targets (like ANUGA's interior_regions).
3. **Curvature-based sizing:** Use terrain curvature (second derivative) in addition to slope for even better adaptation.
4. **Anisotropic meshing:** Elongated triangles aligned with contour lines in areas of uniform slope. Gmsh supports anisotropic size fields.
5. **Building footprint cutouts:** Remove building polygons from the mesh domain (holes in the geometry).

### 6.7 CMake Integration

```cmake
option(SWMM2D_MESH_GENERATION "Enable built-in mesh generation (requires Gmsh and GDAL)" ON)

if(SWMM2D_MESH_GENERATION)
    find_package(GDAL REQUIRED)
    find_library(GMSH_LIBRARY gmsh)
    find_path(GMSH_INCLUDE_DIR gmshc.h)

    if(GMSH_LIBRARY AND GMSH_INCLUDE_DIR)
        target_link_libraries(swmm2d PRIVATE ${GMSH_LIBRARY} GDAL::GDAL)
        target_include_directories(swmm2d PRIVATE ${GMSH_INCLUDE_DIR})
        target_compile_definitions(swmm2d PRIVATE SWMM2D_MESH_GENERATION)
    else()
        message(WARNING "Gmsh library not found. Mesh generation disabled.")
        set(SWMM2D_MESH_GENERATION OFF)
    endif()
endif()
```

### 6.8 File Organization

```
src/swmm2d/mesh/
    mesh.h              -- existing mesh data structures
    mesh.c              -- existing mesh construction
    mesh_generate.h     -- mesh generation API (new)
    mesh_generate.c     -- Gmsh-based mesh generation (new, #ifdef SWMM2D_MESH_GENERATION)
    dem_reader.h        -- DEM/GeoTIFF reading (new)
    dem_reader.c        -- GDAL-based DEM reader (new)
    slope.h             -- slope computation from DEM (new)
    slope.c             -- Horn's method implementation (new)
```

---

## 7. References

### Gmsh

- Geuzaine, C. & Remacle, J.-F. (2009). Gmsh: A 3-D finite element mesh generator with built-in pre- and post-processing facilities. International Journal for Numerical Methods in Engineering, 79(11), 1309-1331. https://gmsh.info/
- Gmsh reference manual (API documentation): https://gmsh.info/doc/texinfo/gmsh.html
- Gmsh C API header (gmshc.h): https://fossies.org/linux/gmsh/api/gmshc.h
- Gmsh tutorials (including t10 -- mesh size fields): https://gitlab.onelab.info/gmsh/gmsh/-/tree/master/tutorials
- Gmsh SDK downloads: https://gmsh.info/#Download
- Gmsh licensing (GPL v2+ with exception): https://spdx.org/licenses/Gmsh-exception.html

### Terrain Slope Computation

- Horn, B.K.P. (1981). Hill Shading and the Reflectance Map. Proceedings of the IEEE, 69(1), 14-47.
- Zevenbergen, L.W. & Thorne, C.R. (1987). Quantitative analysis of land surface topography. Earth Surface Processes and Landforms, 12(1), 47-56.
- Spatial Analysis Online -- Gradient, Slope and Aspect: https://spatialanalysisonline.com/HTML/gradient__slope_and_aspect.htm

### GDAL

- GDAL Raster API Tutorial: https://gdal.org/en/stable/tutorials/raster_api_tut.html
- GDAL C API Reference: https://gdal.org/en/stable/api/raster_c_api.html
- GDAL License (MIT/X11): https://gdal.org/en/stable/license.html

### LibTIFF / LibGeoTIFF

- LibGeoTIFF: https://github.com/OSGeo/libgeotiff
- LibTIFF: http://www.libtiff.org/

### Triangle

- Shewchuk, J.R. (1996). Triangle: Engineering a 2D Quality Mesh Generator and Delaunay Triangulator. Applied Computational Geometry: Towards Geometric Engineering, Springer LNCS 1148, 203-222.
- Triangle homepage: https://www.cs.cmu.edu/~quake/triangle.html
- Triangle license terms: https://www.soest.hawaii.edu/gmt/gmt/README.TRIANGLE
- CMake-enabled Triangle fork: https://github.com/wo80/Triangle

### CGAL

- CGAL 2D Conforming Triangulations and Meshes: https://doc.cgal.org/latest/Mesh_2/index.html

### Open-Source Flood Models

- ANUGA: https://anuga.anu.edu.au/ ; Documentation: https://anuga.readthedocs.io/
- A Review of Mesh Generation in ANUGA: https://link.springer.com/chapter/10.1007/978-981-16-5157-1_49
- LISFLOOD-FP: https://www.seamlesswave.com/LISFLOOD8.0.html
- Shaw, J. et al. (2021). LISFLOOD-FP 8.0: the new discontinuous Galerkin shallow-water solver. GMD, 14, 3577-3602.
- HEC-RAS 2D Mesh Generation: https://www.hec.usace.army.mil/confluence/rasdocs/r2dum/6.0/development-of-a-2d-or-combined-1d-2d-model/development-of-the-2d-computational-mesh

### Gmsh Size Fields and Mesh Adaptation

- Gmsh tutorial t10 (mesh size fields): https://gitlab.onelab.info/gmsh/gmsh/-/blob/master/tutorials/t10.geo
- pandamesh (Gmsh fields for hydrology): https://deltares.github.io/pandamesh/examples/03_gmsh-fields.html
- SeisSol Gmsh documentation: https://seissol.readthedocs.io/en/latest/gmsh.html
