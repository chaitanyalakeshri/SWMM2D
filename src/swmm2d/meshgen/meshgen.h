/**
 * @file meshgen.h
 * @brief Terrain-adaptive triangular mesh generation for SWMM2D.
 *
 * Generates an unstructured triangular mesh from a DEM (GeoTIFF) and an
 * area-of-interest polygon.  Element sizes adapt to local terrain height
 * deviation: steep areas get fine triangles, flat areas get coarse triangles.
 *
 * Uses a built-in Delaunay mesher (Bowyer-Watson + CDT + Ruppert's refinement)
 * with no external meshing dependencies.  The output can be a Mesh2D struct
 * returned directly, and/or a Gmsh MSH 2.2 file for debugging.
 *
 * Workflow:
 *   1. Read DEM (GeoTIFF via GDAL)
 *   2. Compute height deviation grid (van Herk/Gil-Werman sliding window)
 *   3. Map height deviation to element size with gradient limiting
 *   4. Build SizeField query struct from (optionally downsampled) grid
 *   5. Run custom Delaunay mesher (CDT + Ruppert's refinement)
 *   6. Interpolate DEM elevations onto mesh vertices
 *   7. Return Mesh2D and/or write MSH file
 *
 * Conditionally compiled: requires SWMM2D_MESH_GENERATION to be defined.
 */

#ifndef SWMM2D_MESHGEN_H
#define SWMM2D_MESHGEN_H

#include "../mesh/mesh.h"   /* for Mesh2D_BCType */
#include "meshgen_log.h"    /* for MeshGenLog    */

/* ---- Error codes -------------------------------------------------------- */

#define MESHGEN_OK                  0
#define MESHGEN_ERR_DEM_NOT_FOUND  -1  /**< DEM file not found or unreadable    */
#define MESHGEN_ERR_DEM_DATA       -2  /**< DEM data error (unsupported format,
                                            nodata everywhere, etc.)            */
#define MESHGEN_ERR_POLYGON        -3  /**< Invalid polygon (< 3 pts, etc.)     */
#define MESHGEN_ERR_PARAMS         -4  /**< Invalid parameters (area_min >=
                                            area_max, etc.)                     */
#define MESHGEN_ERR_TOPOLOGY       -5  /**< Mesh topology error during generation */
#define MESHGEN_ERR_QUALITY        -6  /**< Mesh quality target not achievable   */
#define MESHGEN_ERR_OUTPUT         -7  /**< Output file could not be written     */
#define MESHGEN_ERR_ALLOC          -8  /**< Memory allocation failure            */
#define MESHGEN_ERR_SIZEFIELD      -9  /**< Size field computation error         */
#define MESHGEN_ERR_BREAKLINE     -10  /**< Invalid breakline data               */
#define MESHGEN_ERR_HOLE          -11  /**< Invalid hole polygon                 */

/* ---- Configuration ------------------------------------------------------ */

/**
 * Configuration for terrain-adaptive mesh generation.
 * All lengths are in the same coordinate system as the DEM (typically meters).
 *
 * Usage:
 *   MeshGenConfig cfg;
 *   meshgen_config_defaults(&cfg);
 *   cfg.polygon_x = ...;    // mandatory
 *   cfg.polygon_y = ...;    // mandatory
 *   cfg.num_polygon_pts = ...;
 *   cfg.dem_file = "terrain.tif";
 *   cfg.area_min = 25.0;
 *   cfg.area_max = 2500.0;
 *   cfg.output_file = "mesh.msh";
 *   int err = meshgen_generate(&cfg);
 */
typedef struct {
    /* Area of interest polygon (closed ring, first != last) */
    const double *polygon_x;       /**< x-coordinates of polygon vertices   */
    const double *polygon_y;       /**< y-coordinates of polygon vertices   */
    int           num_polygon_pts; /**< Number of polygon vertices          */

    /* DEM input */
    const char   *dem_file;        /**< Path to GeoTIFF file                */

    /* Triangle size controls */
    double        area_max;        /**< Maximum triangle area (m^2) — flat
                                        terrain.  Default: 2500.0           */
    double        area_min;        /**< Minimum triangle area (m^2) — steep
                                        terrain.  Default: 25.0             */
    double        height_threshold;/**< Elevation range (m) triggering
                                        refinement.  Default: 2.0           */
    double        growth_tight;    /**< Growth rate in steep zones (m/m).
                                        Default: 0.15                       */
    double        growth_relax;    /**< Growth rate in flat zones (m/m).
                                        Default: 0.50                       */

    /* Breaklines (optional, can be NULL) */
    const double *breakline_x;     /**< x-coords of all breakline vertices  */
    const double *breakline_y;     /**< y-coords of all breakline vertices  */
    const int    *breakline_sizes; /**< Number of vertices per breakline    */
    int           num_breaklines;  /**< Number of separate breaklines       */

    /* Hole polygons — buildings, islands, exclusion zones (optional) */
    const double *hole_x;          /**< Concatenated x-coords of all hole
                                        polygons                            */
    const double *hole_y;          /**< Concatenated y-coords of all hole
                                        polygons                            */
    const int    *hole_sizes;      /**< Number of vertices per hole polygon */
    int           num_holes;       /**< Count of hole polygons              */

    /* Boundary condition */
    int           default_bc;      /**< Default BC for polygon edges
                                        (Mesh2D_BCType, default: MESH_BC_NORMAL) */

    /* Output */
    const char   *output_file;     /**< Path for the output .msh file
                                        (NULL to skip file output)          */
    Mesh2D       **output_mesh;   /**< Receives generated Mesh2D pointer
                                        (if non-NULL).  Caller must free
                                        with mesh2d_destroy().              */

    /* Verbosity: 0 = silent, 1 = summary, 2 = detailed */
    int           verbosity;

    /* Validation/logging output (optional, can be NULL).
     * When non-NULL, receives structured log entries (INFO/WARNING/ERROR)
     * that any consumer (CLI, API, Python bindings) can inspect.
     * When NULL, messages go to stderr only (backward-compatible default).
     * Caller owns this struct and must call meshgen_log_free() after use. */
    MeshGenLog   *log;
} MeshGenConfig;

/* ---- Default values (used by meshgen_config_defaults) ------------------- */

#define MESHGEN_DEFAULT_AREA_MAX          2500.0
#define MESHGEN_DEFAULT_AREA_MIN            25.0
#define MESHGEN_DEFAULT_HEIGHT_THRESHOLD     2.0
#define MESHGEN_DEFAULT_GROWTH_TIGHT         0.15
#define MESHGEN_DEFAULT_GROWTH_RELAX         0.50
#define MESHGEN_DEFAULT_BC                MESH_BC_NORMAL
#define MESHGEN_DEFAULT_VERBOSITY            1

/* ---- Public API --------------------------------------------------------- */

/**
 * Set default values in a MeshGenConfig struct.
 * Caller should call this first, then override specific fields.
 *
 * Default values:
 *   polygon_x/y = NULL, num_polygon_pts = 0
 *   dem_file = NULL, output_file = NULL, output_mesh = NULL
 *   area_max = 2500.0, area_min = 25.0
 *   height_threshold = 2.0
 *   growth_tight = 0.15, growth_relax = 0.50
 *   breakline_x/y = NULL, breakline_sizes = NULL, num_breaklines = 0
 *   hole_x/y = NULL, hole_sizes = NULL, num_holes = 0
 *   default_bc = MESH_BC_NORMAL
 *   verbosity = 1
 */
void meshgen_config_defaults(MeshGenConfig *config);

/**
 * Generate a terrain-adaptive triangular mesh.
 *
 * Reads the DEM, computes terrain height deviation, and runs the built-in
 * Delaunay mesher to generate a triangular mesh with element sizes adapted
 * to local relief.  Output is returned via output_mesh and/or written to
 * output_file (MSH 2.2 format) depending on which fields are set.
 *
 * This is a pre-simulation step.  It can take seconds to minutes depending
 * on domain size and resolution.
 *
 * @param config  Mesh generation configuration.
 * @return MESHGEN_OK on success, or a negative error code.
 */
int meshgen_generate(const MeshGenConfig *config);

/**
 * Read a polygon from any OGR-supported vector file.
 *
 * Reads the first Polygon or MultiPolygon geometry found in the file and
 * extracts its exterior ring coordinates.  Allocates polygon_x and
 * polygon_y arrays (caller must free with free()).
 *
 * The polygon is returned as an open ring (first != last).
 * Accepts any format GDAL/OGR can open: .shp, .geojson, .gpkg, .kml, etc.
 *
 * @param filepath   Path to the vector file (any OGR-supported format).
 * @param polygon_x  Receives allocated x-coordinate array.
 * @param polygon_y  Receives allocated y-coordinate array.
 * @param num_pts    Receives the number of polygon vertices.
 * @return 0 on success, negative on error.
 */
int meshgen_read_polygon(const char *filepath,
                          double **polygon_x, double **polygon_y,
                          int *num_pts);

/**
 * Read the CRS (coordinate reference system) from a vector file as WKT.
 *
 * Extracts the spatial reference from the first layer.  The returned WKT
 * string is allocated with malloc() — caller must free with free().
 * If the file has no CRS, *crs_wkt is set to NULL and 0 is returned.
 *
 * @param filepath  Path to the vector file (any OGR-supported format).
 * @param crs_wkt   Receives allocated WKT string (NULL if no CRS).
 * @return 0 on success, negative on error.
 */
int meshgen_read_polygon_crs(const char *filepath, char **crs_wkt);

#endif /* SWMM2D_MESHGEN_H */
