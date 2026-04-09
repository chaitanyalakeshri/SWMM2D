/**
 * @file meshgen_validate.h
 * @brief Pre-meshing validation checks for the SWMM2D mesh generator.
 *
 * All checks run to completion (no early-exit within a check group) so the
 * caller sees every problem at once rather than fix-one-rerun-fix-another.
 *
 * The checks use MeshGenLog to report errors and warnings.  When log is NULL,
 * messages are printed to stderr directly.
 */

#ifndef SWMM2D_MESHGEN_VALIDATE_H
#define SWMM2D_MESHGEN_VALIDATE_H

#include "meshgen.h"
#include "meshgen_log.h"
#include "dem_reader.h"

/**
 * Validate MeshGenConfig fields before any I/O or computation.
 *
 * Checks:
 *   - AOI polygon has >= 3 vertices and non-NULL coordinate arrays
 *   - area_min > 0, area_max > 0, area_min < area_max
 *   - height_threshold > 0
 *   - dem_file is non-NULL and non-empty
 *   - output_file or output_mesh is set
 *   - Each hole polygon has >= 3 vertices
 *
 * All checks run regardless of earlier failures so all errors are collected.
 *
 * @param config  Configuration to validate (must be non-NULL).
 * @param log     Receives error/warning entries (may be NULL → stderr only).
 * @return 0 if no errors were found, or the first error code encountered.
 */
int meshgen_validate_config(const MeshGenConfig *config, MeshGenLog *log);

/**
 * Validate that the AOI polygon falls within the DEM's geographic extent.
 *
 * The DEM extent is defined as the bounding box covering the outermost pixel
 * edges (not just pixel centres):
 *   x_min = origin_x - 0.5 * pixel_size_x
 *   x_max = origin_x + (width  - 0.5) * pixel_size_x
 *   y_max = origin_y + 0.5 * pixel_size_y
 *   y_min = origin_y - (height - 0.5) * pixel_size_y
 *
 * If any AOI vertex lies outside this bounding box an ERROR is logged with
 * the vertex index, its coordinates, and the DEM extent for context.
 *
 * @param config  Configuration (polygon arrays must be valid).
 * @param dem     DEM already loaded by dem_read().
 * @param log     Receives error entries (may be NULL → stderr only).
 * @return 0 if no errors, or MESHGEN_ERR_POLYGON if any vertex is outside.
 */
int meshgen_validate_aoi_dem(const MeshGenConfig *config, const DEM *dem,
                              MeshGenLog *log);

#endif /* SWMM2D_MESHGEN_VALIDATE_H */
