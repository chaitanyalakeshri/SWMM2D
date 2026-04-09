/**
 * @file mesh.h
 * @brief Triangular mesh data structures and operations for SWMM2D.
 *
 * Provides the Mesh2D struct (SoA layout, FP32 geometry) and functions to
 * build connectivity, compute geometry, create ghost cells, and validate
 * the mesh.  The mesh is the foundation of the 2D finite-volume solver.
 *
 * Typical call sequence:
 *   mesh2d_create          -- allocate struct + vertex/cell arrays
 *   (fill vert_x/y/z, cell_verts from parser)
 *   mesh2d_orient_cells    -- ensure counter-clockwise winding
 *   mesh2d_build_connectivity -- build edges, neighbors
 *   mesh2d_compute_geometry   -- areas, centroids, normals, lengths
 *   (assign edge_bc from physical group tags)
 *   mesh2d_build_ghost_cells  -- create ghost cells at boundary edges
 *   mesh2d_validate           -- integrity checks
 */

#ifndef SWMM2D_MESH_H
#define SWMM2D_MESH_H

/* ---- Error codes -------------------------------------------------------- */

#define MESH_OK               0
#define MESH_ERR_NULL_PTR    -1
#define MESH_ERR_ALLOC       -2
#define MESH_ERR_INVALID     -3
#define MESH_ERR_TOPOLOGY    -4

/* ---- Boundary condition types ------------------------------------------- */

typedef enum {
    MESH_BC_INTERIOR = 0,   /**< Internal edge (two adjacent cells)        */
    MESH_BC_WALL     = 1,   /**< Closed/reflective wall                    */
    MESH_BC_NORMAL   = 2,   /**< Normal (free outflow, zero-gradient)      */
    MESH_BC_INFLOW   = 3,   /**< Prescribed discharge                     */
    MESH_BC_WLEVEL   = 4    /**< Prescribed water level                   */
} Mesh2D_BCType;

/* ---- Mesh data structure ------------------------------------------------ */

/**
 * Unstructured triangular mesh with SoA layout.
 *
 * All geometry arrays use float (FP32) for GPU memory coalescing.
 * Integer index arrays use int.
 *
 * Ghost cells have indices starting at num_cells (i.e., ghost cell k
 * has index num_cells + k).
 */
typedef struct {
    /* Counts */
    int num_verts;          /**< Number of vertices                         */
    int num_cells;          /**< Number of triangular cells                 */
    int num_edges;          /**< Number of unique edges                     */
    int num_ghost_cells;    /**< Number of ghost cells (one per boundary edge) */

    /* ----- Vertex data [num_verts] ----- */
    float *vert_x;          /**< Vertex x-coordinates                      */
    float *vert_y;          /**< Vertex y-coordinates                      */
    float *vert_z;          /**< Vertex z-coordinates (bed elevation)      */

    /* ----- Cell data ----- */
    int   *cell_verts;      /**< [num_cells * 3] vertex indices per cell   */
    int   *cell_edges;      /**< [num_cells * 3] edge indices per cell     */
    int   *cell_neighbors;  /**< [num_cells * 3] neighbor cell index per edge
                                 (-1 = boundary, no neighbor)              */
    float *cell_area;       /**< [num_cells] cell area                     */
    float *cell_cx;         /**< [num_cells] centroid x                    */
    float *cell_cy;         /**< [num_cells] centroid y                    */
    float *cell_z;          /**< [num_cells] bed elevation (avg of 3 verts)*/
    float *cell_manning;    /**< [num_cells] Manning's n roughness coeff   */

    /* ----- Edge data ----- */
    int   *edge_cells;      /**< [num_edges * 2] left/right cell indices
                                 (-1 = boundary, no cell on that side)     */
    int   *edge_verts;      /**< [num_edges * 2] vertex indices of edge    */
    float *edge_nx;         /**< [num_edges] unit normal x (left->right)   */
    float *edge_ny;         /**< [num_edges] unit normal y (left->right)   */
    float *edge_mx;         /**< [num_edges] midpoint x                    */
    float *edge_my;         /**< [num_edges] midpoint y                    */
    float *edge_len;        /**< [num_edges] edge length                   */
    int   *edge_bc;         /**< [num_edges] boundary condition type
                                 (Mesh2D_BCType cast to int)               */

    /* ----- Ghost cell data ----- */
    int   *ghost_edge;      /**< [num_ghost_cells] boundary edge index     */
    float *ghost_z;         /**< [num_ghost_cells] mirrored bed elevation  */
} Mesh2D;

/* ---- Lifecycle ---------------------------------------------------------- */

/**
 * Allocate a Mesh2D struct and its vertex/cell arrays.
 * Edge arrays are allocated later by mesh2d_build_connectivity().
 * Ghost arrays are allocated later by mesh2d_build_ghost_cells().
 *
 * After creation, the caller fills vert_x/y/z and cell_verts from the parser.
 *
 * @param num_verts  Number of vertices.
 * @param num_cells  Number of triangular cells.
 * @param out_mesh   Receives a pointer to the allocated Mesh2D on success.
 * @return MESH_OK on success, or a negative error code.
 */
int mesh2d_create(int num_verts, int num_cells, Mesh2D **out_mesh);

/**
 * Free all arrays and the Mesh2D struct itself.
 * After this call, *mesh is set to NULL.
 */
void mesh2d_destroy(Mesh2D **mesh);

/* ---- Construction steps ------------------------------------------------- */

/**
 * Ensure all triangles have counter-clockwise vertex winding.
 * Checks the signed area of each cell; if negative (clockwise), swaps
 * vertices 1 and 2 to produce CCW winding.
 *
 * This is a separate explicit step -- not called automatically by
 * mesh2d_build_connectivity(). If the mesh already has CCW winding
 * (e.g., well-behaved Gmsh output), this step may be skipped.
 */
int mesh2d_orient_cells(Mesh2D *mesh);

/**
 * Build the edge data structure from the cell-vertex connectivity.
 *
 * Enumerates all unique edges, allocates edge arrays, and fills:
 *   edge_cells, edge_verts, cell_edges, cell_neighbors, edge_bc (all INTERIOR).
 *
 * Must be called after cell_verts is populated (and ideally after
 * mesh2d_orient_cells).
 */
int mesh2d_build_connectivity(Mesh2D *mesh);

/**
 * Compute all geometric quantities from vertex coordinates and connectivity.
 *
 * Fills: cell_area, cell_cx, cell_cy, cell_z, edge_len, edge_mx, edge_my,
 *        edge_nx, edge_ny.
 *
 * Must be called after mesh2d_build_connectivity().
 * Also initialises cell_manning to the default value (0.03).
 */
int mesh2d_compute_geometry(Mesh2D *mesh);

/**
 * Create ghost cells for all boundary edges (edges with edge_bc != INTERIOR).
 *
 * For each boundary edge, creates a ghost cell whose index is
 * num_cells + k (where k = 0..num_ghost_cells-1).  Sets ghost_z to
 * the bed elevation of the interior cell on the other side.
 *
 * Must be called after edge_bc values are assigned (i.e., after
 * mesh2d_build_connectivity and after the caller sets boundary tags).
 */
int mesh2d_build_ghost_cells(Mesh2D *mesh);

/**
 * Validate mesh integrity.
 *
 * Checks:
 *  - All cell areas are positive.
 *  - All vertex/cell/edge indices are within valid ranges.
 *  - Manifold property: each edge is shared by at most 2 cells.
 *  - Edge normals have unit length.
 *
 * @return MESH_OK if valid, MESH_ERR_INVALID or MESH_ERR_TOPOLOGY otherwise.
 */
int mesh2d_validate(const Mesh2D *mesh);

/* ---- Accessors ---------------------------------------------------------- */

/**
 * Get the three vertex indices of cell @p cell_id.
 * @param v0, v1, v2  Receives the vertex indices.
 */
int mesh2d_cell_vertices(const Mesh2D *mesh, int cell_id,
                         int *v0, int *v1, int *v2);

/**
 * Get the left and right cell indices of edge @p edge_id.
 * @param left, right  Receives the cell indices (-1 for boundary).
 */
int mesh2d_edge_cells(const Mesh2D *mesh, int edge_id,
                      int *left, int *right);

#endif /* SWMM2D_MESH_H */
