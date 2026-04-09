/**
 * @file mesh_to_shp.h
 * @brief Convert a Gmsh MSH 2.2 mesh file to an ESRI Shapefile.
 *
 * Writes each triangle as a polygon feature with elevation attributes.
 * Uses the GDAL/OGR C API.
 */

#ifndef SWMM2D_MESH_TO_SHP_H
#define SWMM2D_MESH_TO_SHP_H

/**
 * Convert a Gmsh MSH 2.2 file to an ESRI Shapefile.
 *
 * Each triangle becomes a polygon feature with attributes:
 *   - tri_id   (integer)  — triangle index (0-based)
 *   - z_avg    (double)   — average vertex elevation
 *   - z_min    (double)   — minimum vertex elevation
 *   - z_max    (double)   — maximum vertex elevation
 *
 * @param msh_file   Path to the input .msh file.
 * @param shp_file   Path to the output .shp file.
 * @param crs_wkt    WKT string for the coordinate reference system (NULL to skip).
 * @return 0 on success, -1 on failure.
 */
int mesh_to_shapefile(const char *msh_file, const char *shp_file,
                      const char *crs_wkt);

#endif /* SWMM2D_MESH_TO_SHP_H */
