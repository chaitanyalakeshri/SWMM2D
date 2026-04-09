/**
 * @file dem_reader.h
 * @brief DEM (Digital Elevation Model) reading interface for SWMM2D.
 *
 * Provides the interface for reading GeoTIFF DEM files using GDAL.
 * Implementation: dem_reader_gdal.c
 *
 * The DEM is returned as a regular grid of float elevation values with
 * geotransform information (origin, pixel size).
 */

#ifndef SWMM2D_DEM_READER_H
#define SWMM2D_DEM_READER_H

/* ---- DEM data structure ------------------------------------------------- */

/**
 * Regular grid DEM data.
 *
 * The grid is stored in row-major order with the origin at the top-left
 * corner (standard GeoTIFF convention: north-up, west-left).
 *
 * Pixel (col, row) maps to world coordinates:
 *   x = origin_x + col * pixel_size_x
 *   y = origin_y - row * pixel_size_y   (note: y decreases downward)
 *
 * The elevation at pixel (col, row) is data[row * width + col].
 */
typedef struct {
    float  *data;           /**< Elevation grid [height * width], row-major   */
    int     width;          /**< Number of columns                             */
    int     height;         /**< Number of rows                                */
    double  origin_x;       /**< X-coordinate of top-left pixel center         */
    double  origin_y;       /**< Y-coordinate of top-left pixel center         */
    double  pixel_size_x;   /**< Pixel width in CRS units (positive)           */
    double  pixel_size_y;   /**< Pixel height in CRS units (positive)          */
    float   nodata;         /**< Nodata sentinel value                         */
    int     has_nodata;     /**< 1 if nodata value is defined, 0 otherwise     */
} DEM;

/* ---- Public API --------------------------------------------------------- */

/**
 * Read a GeoTIFF DEM file.
 *
 * Extracts the elevation grid, geotransform, and nodata value from
 * a GeoTIFF file.  Supports Float32 and Int16/Int32 data types
 * (integer data is converted to float).
 *
 * @param filepath  Path to the GeoTIFF file.
 * @param dem       Receives the DEM data (caller must call dem_free()).
 * @return 0 on success, negative error code on failure:
 *         -1 = file not found / cannot open
 *         -2 = unsupported format or data error
 */
int dem_read(const char *filepath, DEM *dem);

/**
 * Free DEM data allocated by dem_read().
 * After this call, dem->data is NULL and dimensions are zeroed.
 */
void dem_free(DEM *dem);

/**
 * Sample the DEM elevation at a world coordinate via bilinear interpolation.
 *
 * Returns the interpolated elevation at (x, y).  If the point is outside
 * the DEM extent or falls on nodata cells, returns the nodata value.
 *
 * @param dem  The DEM data.
 * @param x    World x-coordinate.
 * @param y    World y-coordinate.
 * @return Interpolated elevation, or dem->nodata if unavailable.
 */
float dem_sample(const DEM *dem, double x, double y);

#endif /* SWMM2D_DEM_READER_H */
