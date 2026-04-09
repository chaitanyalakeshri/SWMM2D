/**
 * @file polygon_reader.h
 * @brief OGR-based polygon reader for SWMM2D mesh generation.
 *
 * Reads a polygon boundary from any vector format supported by GDAL/OGR,
 * including Shapefile (.shp), GeoJSON (.geojson), GeoPackage (.gpkg),
 * KML (.kml), and any other format GDAL can open.
 *
 * Conditionally compiled: requires SWMM2D_MESH_GENERATION to be defined.
 */

#ifndef SWMM2D_POLYGON_READER_H
#define SWMM2D_POLYGON_READER_H

/**
 * Read a polygon from any OGR-supported vector file.
 *
 * Reads the first Polygon or MultiPolygon geometry found in the file and
 * extracts its exterior ring coordinates.  For a MultiPolygon, the exterior
 * ring of the first polygon is used.  Allocates polygon_x and polygon_y
 * arrays (caller must free with free()).
 *
 * The polygon is returned as an open ring (first != last).
 * Supports .shp, .geojson, .gpkg, .kml, and any other OGR-supported format.
 *
 * @param filepath   Path to the vector file (any OGR-supported format).
 * @param polygon_x  Receives allocated x-coordinate array.
 * @param polygon_y  Receives allocated y-coordinate array.
 * @param num_pts    Receives the number of polygon vertices.
 * @return 0 on success, negative on error.
 */
int polygon_read(const char *filepath,
                 double **polygon_x, double **polygon_y,
                 int *num_pts);

/**
 * Read the CRS (coordinate reference system) from a vector file as WKT.
 *
 * Reads the spatial reference from the first layer of the file and exports
 * it as a WKT string.  Allocates the string (caller must free with free()).
 *
 * @param filepath  Path to the vector file (any OGR-supported format).
 * @param crs_wkt   Receives allocated WKT string (NULL if no CRS found).
 * @return 0 on success, negative on error.
 */
int polygon_read_crs(const char *filepath, char **crs_wkt);

#endif /* SWMM2D_POLYGON_READER_H */
