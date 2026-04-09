/**
 * @file mesh_reader.h
 * @brief Gmsh MSH 2.2 (ASCII) mesh file parser for SWMM2D.
 *
 * Reads an unstructured triangular mesh from a Gmsh MSH 2.2 file and
 * returns a fully constructed and validated Mesh2D struct.
 *
 * The parser extracts:
 *   - Vertex coordinates (x, y, z) from $Nodes
 *   - Triangular elements (type 2) from $Elements
 *   - Line elements (type 1) from $Elements for boundary condition tagging
 *   - Physical group names from $PhysicalNames to map to Mesh2D_BCType
 *
 * Physical group name mapping:
 *   "wall"   -> MESH_BC_WALL
 *   "normal" -> MESH_BC_NORMAL
 *   "inflow" -> MESH_BC_INFLOW
 *   "wlevel" -> MESH_BC_WLEVEL
 *   (unrecognized) -> MESH_BC_NORMAL
 */

#ifndef SWMM2D_MESH_READER_H
#define SWMM2D_MESH_READER_H

#include "../mesh/mesh.h"
#include "../unit_convert.h"

/* ---- Error codes -------------------------------------------------------- */

typedef enum {
    MESH_READ_OK            =  0,  /**< Success                               */
    MESH_READ_ERR_FILE      = -10, /**< Cannot open file                      */
    MESH_READ_ERR_FORMAT    = -11, /**< Invalid or unsupported format version  */
    MESH_READ_ERR_SYNTAX    = -12, /**< Parse error (malformed data)           */
    MESH_READ_ERR_NO_NODES  = -13, /**< No nodes found in file                */
    MESH_READ_ERR_NO_TRIS   = -14, /**< No triangular elements found          */
    MESH_READ_ERR_ALLOC     = -15, /**< Memory allocation failure             */
    MESH_READ_ERR_MESH      = -16  /**< Mesh construction/validation failed   */
} MeshReadError;

/* ---- Raw MSH data (lightweight parser) ---------------------------------- */

/**
 * Raw parsed data from a Gmsh MSH 2.2 file.
 * Provides FP64 node coordinates and triangle connectivity without
 * constructing a full Mesh2D.  Used by mesh_to_shp and other consumers
 * that need raw mesh data.
 */
typedef struct {
    int     num_nodes;
    int    *node_ids;     /**< [num_nodes] Gmsh 1-based IDs              */
    double *x, *y, *z;    /**< [num_nodes] FP64 coordinates               */
    int     max_node_id;
    int    *id_to_index;  /**< [max_node_id+1] Gmsh ID -> 0-based index  */

    int     num_tris;
    int    *tri_nodes;    /**< [num_tris * 3] 0-based vertex indices      */
} MshRawData;

/**
 * Parse a Gmsh MSH 2.2 file into raw node/triangle data.
 *
 * Lighter-weight than mesh_read_gmsh2(): returns FP64 coordinates and
 * triangle connectivity without building Mesh2D, computing geometry, or
 * validating topology.
 *
 * On success, the caller owns the data and must call msh_free_raw().
 *
 * @param filepath  Path to the .msh file.
 * @param raw       Receives the parsed data.
 * @return 0 on success, -1 on failure.
 */
int msh_read_raw(const char *filepath, MshRawData *raw);

/**
 * Free all arrays in an MshRawData struct.
 */
void msh_free_raw(MshRawData *raw);

/* ---- Public API --------------------------------------------------------- */

/**
 * Read a Gmsh MSH 2.2 file and return a fully constructed Mesh2D.
 *
 * The returned mesh has been through the full construction pipeline:
 *   mesh2d_create -> fill data -> mesh2d_orient_cells ->
 *   mesh2d_build_connectivity -> mesh2d_compute_geometry ->
 *   set edge_bc from physical groups -> mesh2d_build_ghost_cells ->
 *   mesh2d_validate
 *
 * On success, *out_mesh points to the new Mesh2D (caller owns it and
 * must call mesh2d_destroy when done).  On failure, *out_mesh is NULL
 * and err_msg contains a descriptive error message.
 *
 * @param filepath      Path to the .msh file.
 * @param out_mesh      Receives the constructed Mesh2D pointer.
 * @param unit_sys      Unit system of the mesh coordinates. If UNIT_SYS_US,
 *                      vertex coordinates are converted from feet to meters.
 * @param err_msg       Buffer for error message (may be NULL).
 * @param err_msg_len   Size of err_msg buffer in bytes.
 * @return MESH_READ_OK on success, or a negative MeshReadError code.
 */
int mesh_read_gmsh2(const char *filepath, Mesh2D **out_mesh,
                    UnitSystem unit_sys, char *err_msg, int err_msg_len);

#endif /* SWMM2D_MESH_READER_H */
