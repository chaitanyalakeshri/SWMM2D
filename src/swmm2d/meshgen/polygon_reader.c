/**
 * @file polygon_reader.c
 * @brief GDAL/OGR-based polygon reader for SWMM2D mesh generation.
 *
 * Implements polygon_read() using the GDAL/OGR C API.  Supports every
 * vector format that GDAL can read: Shapefile, GeoJSON, GeoPackage, KML,
 * GPX, DXF, OpenStreetMap, and many more.
 *
 * Compiled only when SWMM2D_MESH_GENERATION is defined.
 */

#ifdef SWMM2D_MESH_GENERATION

#include "polygon_reader.h"

#include <gdal.h>
#include <ogr_api.h>
#include <ogr_srs_api.h>
#include <cpl_conv.h>

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

/* Defined in meshgen.c — sets PROJ_DATA so GDAL can find proj.db */
extern void setup_proj_data(void);

int polygon_read(const char *filepath,
                 double **polygon_x, double **polygon_y,
                 int *num_pts)
{
    if (!filepath || !polygon_x || !polygon_y || !num_pts) return -1;

    *polygon_x = NULL;
    *polygon_y = NULL;
    *num_pts = 0;

    /* Set PROJ_DATA so GDAL can find proj.db next to the executable */
    setup_proj_data();

    /* Register all GDAL/OGR drivers (idempotent) */
    GDALAllRegister();

    /* Open the vector dataset */
    GDALDatasetH ds = GDALOpenEx(filepath, GDAL_OF_VECTOR | GDAL_OF_READONLY,
                                 NULL, NULL, NULL);
    if (!ds) {
        fprintf(stderr, "meshgen: cannot open polygon file: %s\n"
                "  (Supported formats: shp, geojson, gpkg, kml, and any other "
                "OGR-supported vector format)\n",
                filepath);
        return -1;
    }

    /* Get the first layer */
    int layer_count = GDALDatasetGetLayerCount(ds);
    if (layer_count < 1) {
        fprintf(stderr, "meshgen: polygon file has no layers: %s\n", filepath);
        GDALClose(ds);
        return -1;
    }

    OGRLayerH layer = GDALDatasetGetLayer(ds, 0);
    if (!layer) {
        fprintf(stderr, "meshgen: cannot access layer 0 in: %s\n", filepath);
        GDALClose(ds);
        return -1;
    }

    /* Reset reading to iterate from the start */
    OGR_L_ResetReading(layer);

    /* Search for the first Polygon or MultiPolygon feature */
    OGRGeometryH poly_geom = NULL;
    OGRFeatureH  feature   = NULL;

    while ((feature = OGR_L_GetNextFeature(layer)) != NULL) {
        OGRGeometryH geom = OGR_F_GetGeometryRef(feature);
        if (!geom) {
            OGR_F_Destroy(feature);
            continue;
        }

        OGRwkbGeometryType geom_type = wkbFlatten(OGR_G_GetGeometryType(geom));

        if (geom_type == wkbPolygon) {
            /* Use this polygon directly */
            poly_geom = geom;
            break;
        }
        else if (geom_type == wkbMultiPolygon) {
            /* Use the first polygon within the MultiPolygon */
            if (OGR_G_GetGeometryCount(geom) > 0) {
                poly_geom = OGR_G_GetGeometryRef(geom, 0);
                if (poly_geom) break;
            }
        }

        OGR_F_Destroy(feature);
        feature = NULL;
    }

    if (!poly_geom) {
        fprintf(stderr, "meshgen: no Polygon or MultiPolygon geometry found "
                "in: %s\n", filepath);
        GDALClose(ds);
        return -1;
    }

    /* Get the exterior ring (ring 0) */
    OGRGeometryH ring = OGR_G_GetGeometryRef(poly_geom, 0);
    if (!ring) {
        fprintf(stderr, "meshgen: polygon has no exterior ring in: %s\n",
                filepath);
        if (feature) OGR_F_Destroy(feature);
        GDALClose(ds);
        return -1;
    }

    int n = OGR_G_GetPointCount(ring);
    if (n < 3) {
        fprintf(stderr, "meshgen: polygon exterior ring has fewer than 3 "
                "points in: %s\n", filepath);
        if (feature) OGR_F_Destroy(feature);
        GDALClose(ds);
        return -1;
    }

    /* Allocate coordinate arrays */
    double *px = (double *)malloc((size_t)n * sizeof(double));
    double *py = (double *)malloc((size_t)n * sizeof(double));
    if (!px || !py) {
        fprintf(stderr, "meshgen: out of memory reading polygon\n");
        free(px);
        free(py);
        if (feature) OGR_F_Destroy(feature);
        GDALClose(ds);
        return -1;
    }

    /* Extract coordinates */
    for (int i = 0; i < n; i++) {
        px[i] = OGR_G_GetX(ring, i);
        py[i] = OGR_G_GetY(ring, i);
    }

    /* Remove closing vertex if ring is closed (first == last).
     * OGR rings are always closed, so we strip the duplicate. */
    int count = n;
    if (count > 1 &&
        px[0] == px[count - 1] && py[0] == py[count - 1]) {
        count--;
    }

    if (count < 3) {
        fprintf(stderr, "meshgen: polygon has fewer than 3 unique vertices "
                "in: %s\n", filepath);
        free(px);
        free(py);
        if (feature) OGR_F_Destroy(feature);
        GDALClose(ds);
        return -1;
    }

    if (feature) OGR_F_Destroy(feature);
    GDALClose(ds);

    *polygon_x = px;
    *polygon_y = py;
    *num_pts   = count;

    return 0;
}

int polygon_read_crs(const char *filepath, char **crs_wkt)
{
    if (!filepath || !crs_wkt) return -1;

    *crs_wkt = NULL;

    setup_proj_data();
    GDALAllRegister();

    GDALDatasetH ds = GDALOpenEx(filepath, GDAL_OF_VECTOR | GDAL_OF_READONLY,
                                 NULL, NULL, NULL);
    if (!ds) return -1;

    OGRLayerH layer = GDALDatasetGetLayer(ds, 0);
    if (!layer) {
        GDALClose(ds);
        return -1;
    }

    OGRSpatialReferenceH srs = OGR_L_GetSpatialRef(layer);
    if (srs) {
        char *wkt = NULL;
        if (OSRExportToWkt(srs, &wkt) == OGRERR_NONE && wkt) {
            /* Copy to a stdlib-managed buffer so caller can use free() */
            size_t len = strlen(wkt);
            *crs_wkt = (char *)malloc(len + 1);
            if (*crs_wkt) {
                memcpy(*crs_wkt, wkt, len + 1);
            }
            CPLFree(wkt);
        }
    }

    GDALClose(ds);
    return 0;
}

#else /* !SWMM2D_MESH_GENERATION */

#include "polygon_reader.h"
#include <stdio.h>

int polygon_read(const char *filepath,
                 double **polygon_x, double **polygon_y,
                 int *num_pts)
{
    (void)filepath;
    (void)polygon_x;
    (void)polygon_y;
    (void)num_pts;
    fprintf(stderr,
        "meshgen: mesh generation is not available in this build.\n"
        "  Rebuild with -DSWMM2D_MESH_GENERATION=ON and ensure GDAL "
        "is installed.\n");
    return -1;
}

int polygon_read_crs(const char *filepath, char **crs_wkt)
{
    (void)filepath;
    (void)crs_wkt;
    fprintf(stderr,
        "meshgen: mesh generation is not available in this build.\n");
    return -1;
}

#endif /* SWMM2D_MESH_GENERATION */
