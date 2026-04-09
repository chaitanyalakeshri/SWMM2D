/**
 * @file meshgen_delaunay.h
 * @brief Public API for SWMM2D's custom Delaunay mesh generator.
 *
 * Provides a complete mesh generation pipeline: Bowyer-Watson incremental
 * Delaunay + Sloan's CDT edge recovery + Ruppert's refinement with
 * off-centers (Ungor 2004). Uses Shewchuk's public-domain exact predicates
 * for robustness.
 *
 * Usage:
 *   MeshGenDelaunayConfig cfg;
 *   meshgen_dt_config_defaults(&cfg);
 *   cfg.polygon_x = ...;  cfg.polygon_y = ...;  cfg.num_polygon_pts = ...;
 *   cfg.area_min = 25.0;  cfg.area_max = 2500.0;
 *   Mesh2D *mesh = NULL;
 *   int err = meshgen_dt_generate(&cfg, &mesh);
 *
 * SPDX-License-Identifier: MIT
 */

#ifndef SWMM2D_MESHGEN_DELAUNAY_H
#define SWMM2D_MESHGEN_DELAUNAY_H

#include "../mesh/mesh.h"

/* ---- Error codes -------------------------------------------------------- */

#define MESHGEN_DT_OK                0
#define MESHGEN_DT_ERR_NULL_PTR     -1
#define MESHGEN_DT_ERR_POLYGON      -2
#define MESHGEN_DT_ERR_PARAMS       -3
#define MESHGEN_DT_ERR_ALLOC        -4
#define MESHGEN_DT_ERR_TOPOLOGY     -5
#define MESHGEN_DT_ERR_QUALITY      -6
#define MESHGEN_DT_ERR_SIZEFIELD    -7
#define MESHGEN_DT_ERR_BREAKLINE    -8
#define MESHGEN_DT_ERR_HOLE         -9

/* ---- Size field query struct -------------------------------------------- */

/**
 * Raster-based size field for spatially varying mesh resolution.
 *
 * Each cell stores a target edge length (in CRS units, typically meters).
 * The mesher uses bilinear interpolation to query the field at arbitrary
 * world coordinates.
 *
 * This is a self-contained struct for the mesher API. It does not depend
 * on the Integration team's SizeField in sizefield.h.
 */
typedef struct {
    const float *data;          /**< Row-major grid of target edge lengths  */
    int          width;         /**< Number of columns                      */
    int          height;        /**< Number of rows                         */
    double       origin_x;     /**< X coordinate of top-left pixel center  */
    double       origin_y;     /**< Y coordinate of top-left pixel center  */
    double       pixel_size_x; /**< Cell width (positive)                  */
    double       pixel_size_y; /**< Cell height (positive, y decreases
                                    downward in the grid)                   */
} MeshSizeField;

/* ---- Configuration ------------------------------------------------------ */

/**
 * Configuration for the Delaunay mesh generator.
 *
 * All polygon/breakline/hole coordinate arrays use FP64 (double) for
 * maximum precision during meshing. Coordinates are in the project CRS
 * (typically a projected coordinate system in meters or feet).
 */
typedef struct {
    /* Polygon boundary (open ring, CCW preferred -- will be normalized) */
    const double *polygon_x;       /**< X-coordinates of boundary vertices  */
    const double *polygon_y;       /**< Y-coordinates of boundary vertices  */
    int           num_polygon_pts; /**< Number of boundary vertices         */

    /* Hole polygons -- buildings, islands, exclusion zones (optional).
     * Multiple holes are concatenated into flat arrays with a sizes array. */
    const double *hole_x;          /**< Concatenated X-coords of all holes  */
    const double *hole_y;          /**< Concatenated Y-coords of all holes  */
    const int    *hole_sizes;      /**< Number of vertices per hole polygon */
    int           num_holes;       /**< Number of hole polygons             */

    /* Breaklines -- internal constraint polylines (optional).
     * Multiple breaklines are concatenated with a sizes array. */
    const double *breakline_x;     /**< Concatenated X-coords              */
    const double *breakline_y;     /**< Concatenated Y-coords              */
    const int    *breakline_sizes; /**< Number of vertices per breakline   */
    int           num_breaklines;  /**< Number of breakline polylines      */

    /* Size control */
    double        area_min;        /**< Minimum triangle area (hard floor).
                                        Never refine below this.            */
    double        area_max;        /**< Maximum triangle area (hard ceiling).
                                        Always refine above this.           */
    double        min_angle;       /**< Minimum angle in degrees.
                                        Valid range: [10, 28]. Default 21.
                                        Theoretical guarantee up to 20.7.   */
    const MeshSizeField *size_field; /**< Spatially varying target edge
                                        lengths. NULL = uniform sizing
                                        based on area_max only.             */

    const MeshSizeField *dem_field;  /**< DEM elevation grid for per-triangle
                                        height variation check. Same struct
                                        as size_field but stores elevations.
                                        NULL = no terrain check.            */
    double        height_threshold;  /**< Maximum height variation (m) within
                                        a single triangle before it is
                                        refined. Only used if dem_field is
                                        set. Default: 0 (disabled).         */

    /* Boundary condition */
    int           default_bc;      /**< Default BC for boundary edges
                                        (cast from Mesh2D_BCType).
                                        Default: MESH_BC_WALL.              */

    /* Verbosity: 0=silent, 1=summary, 2=detailed */
    int           verbosity;
} MeshGenDelaunayConfig;

/* ---- API functions ------------------------------------------------------ */

/**
 * Set configuration to sensible defaults.
 *
 * Defaults:
 *   area_min   = 1.0
 *   area_max   = 10000.0
 *   min_angle  = 21.0
 *   default_bc = MESH_BC_WALL (1)
 *   verbosity  = 1
 *   All pointer fields = NULL, all counts = 0.
 */
void meshgen_dt_config_defaults(MeshGenDelaunayConfig *cfg);

/**
 * Generate a quality triangular mesh from a polygon boundary.
 *
 * Full pipeline:
 *   1. Validate and clean input
 *   2. Build constrained Delaunay triangulation (CDT)
 *   3. Remove exterior and hole triangles
 *   4. Refine via Ruppert's algorithm with off-centers
 *   5. Convert to Mesh2D (with connectivity, geometry, ghost cells)
 *   6. Print quality report (if verbosity >= 1)
 *
 * @param cfg       Configuration (polygon, holes, breaklines, size params).
 * @param out_mesh  On success, receives a fully constructed Mesh2D.
 *                  Caller owns the mesh and must free with mesh2d_destroy().
 * @return MESHGEN_DT_OK on success, or a negative error code.
 */
int meshgen_dt_generate(const MeshGenDelaunayConfig *cfg, Mesh2D **out_mesh);

/**
 * Generate a mesh and write a debug MSH 2.2 ASCII file.
 *
 * Same as meshgen_dt_generate(), but also writes the resulting mesh in
 * Gmsh MSH 2.2 format for visualization in QGIS, Gmsh, or ParaView.
 *
 * @param cfg       Configuration.
 * @param out_mesh  Receives the Mesh2D on success.
 * @param msh_path  Output file path for the MSH file. If NULL, no file
 *                  is written (behaves like meshgen_dt_generate).
 * @return MESHGEN_DT_OK on success, or a negative error code.
 */
int meshgen_dt_generate_with_msh(const MeshGenDelaunayConfig *cfg,
                                  Mesh2D **out_mesh,
                                  const char *msh_path);

#endif /* SWMM2D_MESHGEN_DELAUNAY_H */
