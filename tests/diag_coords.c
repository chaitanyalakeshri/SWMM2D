/**
 * Diagnostic: print DEM and polygon coordinates to check alignment.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <gdal.h>
#include <ogr_api.h>
#include <cpl_conv.h>

#ifdef _WIN32
#include <windows.h>
#endif

static void setup_proj_data(void)
{
    if (getenv("PROJ_DATA") || getenv("PROJ_LIB")) return;
#ifdef _WIN32
    char exe_path[1024];
    DWORD len = GetModuleFileNameA(NULL, exe_path, sizeof(exe_path));
    if (len == 0 || len >= sizeof(exe_path)) return;
    char *last_sep = strrchr(exe_path, '\\');
    if (!last_sep) last_sep = strrchr(exe_path, '/');
    if (last_sep) *(last_sep + 1) = '\0';
    else return;
    char proj_path[1024];
    snprintf(proj_path, sizeof(proj_path), "%sproj", exe_path);
    char db_path[1024];
    snprintf(db_path, sizeof(db_path), "%s\\proj.db", proj_path);
    FILE *f = fopen(db_path, "r");
    if (f) { fclose(f); CPLSetConfigOption("PROJ_DATA", proj_path); }
#endif
}

int main(int argc, char *argv[])
{
    if (argc < 3) {
        printf("Usage: diag_coords <dem.tif> <polygon.shp>\n");
        return 1;
    }

    setup_proj_data();
    GDALAllRegister();

    /* === DEM === */
    GDALDatasetH dem_ds = GDALOpen(argv[1], GA_ReadOnly);
    if (!dem_ds) { fprintf(stderr, "Cannot open DEM: %s\n", argv[1]); return 1; }

    int w = GDALGetRasterXSize(dem_ds);
    int h = GDALGetRasterYSize(dem_ds);
    double gt[6];
    GDALGetGeoTransform(dem_ds, gt);

    printf("=== DEM: %s ===\n", argv[1]);
    printf("Size: %d x %d\n", w, h);
    printf("GeoTransform: [%.6f, %.6f, %.6f, %.6f, %.6f, %.6f]\n",
           gt[0], gt[1], gt[2], gt[3], gt[4], gt[5]);
    printf("Top-left corner:     (%.2f, %.2f)\n", gt[0], gt[3]);
    printf("Bottom-right corner: (%.2f, %.2f)\n", gt[0]+w*gt[1], gt[3]+h*gt[5]);
    printf("Pixel center origin: (%.2f, %.2f)\n", gt[0]+gt[1]*0.5, gt[3]+gt[5]*0.5);
    printf("Pixel size: (%.6f, %.6f)\n", gt[1], gt[5]);

    const char *proj = GDALGetProjectionRef(dem_ds);
    if (proj && proj[0]) {
        /* Print just the first part of the WKT */
        char short_proj[200];
        strncpy(short_proj, proj, 199);
        short_proj[199] = '\0';
        printf("CRS (truncated): %s...\n", short_proj);
    }

    GDALClose(dem_ds);

    /* === Polygon === */
    GDALDatasetH vec_ds = GDALOpenEx(argv[2], GDAL_OF_VECTOR | GDAL_OF_READONLY,
                                      NULL, NULL, NULL);
    if (!vec_ds) { fprintf(stderr, "Cannot open polygon: %s\n", argv[2]); return 1; }

    OGRLayerH layer = GDALDatasetGetLayer(vec_ds, 0);
    if (!layer) { fprintf(stderr, "No layer found\n"); GDALClose(vec_ds); return 1; }

    OGRSpatialReferenceH srs = OGR_L_GetSpatialRef(layer);
    if (srs) {
        char *wkt = NULL;
        OSRExportToWkt(srs, &wkt);
        if (wkt) {
            char short_wkt[200];
            strncpy(short_wkt, wkt, 199);
            short_wkt[199] = '\0';
            printf("\n=== Polygon: %s ===\n", argv[2]);
            printf("CRS (truncated): %s...\n", short_wkt);
            CPLFree(wkt);
        }
    } else {
        printf("\n=== Polygon: %s ===\n", argv[2]);
        printf("CRS: NONE\n");
    }

    OGR_L_ResetReading(layer);
    OGRFeatureH feat = OGR_L_GetNextFeature(layer);
    if (feat) {
        OGRGeometryH geom = OGR_F_GetGeometryRef(feat);
        if (geom) {
            OGRwkbGeometryType gtype = wkbFlatten(OGR_G_GetGeometryType(geom));
            OGRGeometryH ring = NULL;

            if (gtype == wkbPolygon)
                ring = OGR_G_GetGeometryRef(geom, 0);
            else if (gtype == wkbMultiPolygon && OGR_G_GetGeometryCount(geom) > 0) {
                OGRGeometryH poly = OGR_G_GetGeometryRef(geom, 0);
                ring = OGR_G_GetGeometryRef(poly, 0);
            }

            if (ring) {
                int n = OGR_G_GetPointCount(ring);
                printf("Vertices (%d):\n", n);
                double minx = 1e30, miny = 1e30, maxx = -1e30, maxy = -1e30;
                for (int i = 0; i < n; i++) {
                    double x = OGR_G_GetX(ring, i);
                    double y = OGR_G_GetY(ring, i);
                    printf("  [%d] (%.6f, %.6f)\n", i, x, y);
                    if (x < minx) minx = x;
                    if (x > maxx) maxx = x;
                    if (y < miny) miny = y;
                    if (y > maxy) maxy = y;
                }
                printf("Extent: (%.2f, %.2f) to (%.2f, %.2f)\n", minx, miny, maxx, maxy);
                printf("Size: %.2f x %.2f\n", maxx - minx, maxy - miny);

                /* Check if polygon falls within DEM */
                double dem_minx = gt[0];
                double dem_maxx = gt[0] + w * gt[1];
                double dem_maxy = gt[3];
                double dem_miny = gt[3] + h * gt[5];

                printf("\n=== Overlap check ===\n");
                printf("DEM extent:     (%.2f, %.2f) to (%.2f, %.2f)\n",
                       dem_minx, dem_miny, dem_maxx, dem_maxy);
                printf("Polygon extent: (%.2f, %.2f) to (%.2f, %.2f)\n",
                       minx, miny, maxx, maxy);

                int overlap = !(maxx < dem_minx || minx > dem_maxx ||
                                maxy < dem_miny || miny > dem_maxy);
                printf("Overlaps: %s\n", overlap ? "YES" : "NO");

                if (overlap) {
                    /* Polygon center in pixel coords */
                    double cx = (minx + maxx) / 2.0;
                    double cy = (miny + maxy) / 2.0;
                    double pcol = (cx - (gt[0] + gt[1]*0.5)) / gt[1];
                    double prow = ((gt[3] + gt[5]*0.5) - cy) / (-gt[5]);
                    printf("Polygon center in DEM pixel coords: col=%.1f, row=%.1f\n",
                           pcol, prow);
                }
            }
        }
        OGR_F_Destroy(feat);
    }

    GDALClose(vec_ds);
    return 0;
}
