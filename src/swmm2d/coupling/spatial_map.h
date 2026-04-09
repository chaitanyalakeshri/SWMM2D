/**
 * @file spatial_map.h
 * @brief Grid-accelerated point-in-triangle spatial index for 1D-2D coupling.
 *
 * Maps (x,y) coordinates of 1D nodes to 2D mesh cells using a regular
 * grid acceleration structure over the triangular mesh. Point-in-triangle
 * test uses barycentric coordinates.
 */

#ifndef SWMM2D_SPATIAL_MAP_H
#define SWMM2D_SPATIAL_MAP_H

#include "../mesh/mesh.h"

/* ---- Error codes -------------------------------------------------------- */

#define SPATIAL_MAP_OK           0
#define SPATIAL_MAP_ERR_NULL    -1
#define SPATIAL_MAP_ERR_ALLOC   -2
#define SPATIAL_MAP_ERR_EMPTY   -3

/* ---- Opaque handle ------------------------------------------------------ */

typedef struct SpatialMap_S SpatialMap;

/* ---- Public API --------------------------------------------------------- */

/**
 * Build a spatial index over a triangular mesh.
 *
 * Creates a regular grid over the mesh bounding box. Each grid cell
 * stores a list of triangle indices whose bounding boxes overlap it.
 *
 * @param mesh   The triangular mesh (read-only reference).
 * @param out    Receives the spatial map handle on success.
 * @return SPATIAL_MAP_OK on success, or a negative error code.
 */
int spatial_map_build(const Mesh2D *mesh, SpatialMap **out);

/**
 * Find the mesh cell containing point (x, y).
 *
 * Uses the grid index to narrow candidates, then performs exact
 * point-in-triangle test using barycentric coordinates.
 *
 * @param map  The spatial map.
 * @param x    Query x-coordinate.
 * @param y    Query y-coordinate.
 * @return Cell index (>= 0) if found, or -1 if (x,y) is outside the mesh.
 */
int spatial_map_find_cell(const SpatialMap *map, double x, double y);

/**
 * Free the spatial map. Sets *map to NULL.
 */
void spatial_map_destroy(SpatialMap **map);

#endif /* SWMM2D_SPATIAL_MAP_H */
