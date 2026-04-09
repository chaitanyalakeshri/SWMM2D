/**
 * @file mesh_to_shp.c
 * @brief Convert a Gmsh MSH 2.2 mesh to an ESRI Shapefile using GDAL/OGR.
 *
 * Parses the MSH file directly (FP64 precision for coordinates) and writes
 * each triangle as a polygon feature via the OGR C API.
 *
 * Compiled only when SWMM2D_MESH_GENERATION is defined.
 */

#ifdef SWMM2D_MESH_GENERATION

#include "mesh_to_shp.h"
#include "../io/mesh_reader.h"

#include <gdal.h>
#include <ogr_api.h>
#include <ogr_srs_api.h>

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* ---- Shapefile writer --------------------------------------------------- */

int mesh_to_shapefile(const char *msh_file, const char *shp_file,
                      const char *crs_wkt)
{
    if (!msh_file || !shp_file) return -1;

    /* Parse MSH */
    MshRawData msh;
    if (msh_read_raw(msh_file, &msh) != 0) return -1;

    /* Initialize GDAL/OGR */
    GDALAllRegister();

    GDALDriverH drv = OGRGetDriverByName("ESRI Shapefile");
    if (!drv) {
        fprintf(stderr, "mesh2shp: ESRI Shapefile driver not available\n");
        msh_free_raw(&msh);
        return -1;
    }

    /* Delete existing shapefile if present.
     * GDALDeleteDataset removes .shp, .shx, .dbf, .prj as a group.
     * If that fails (locked files, corrupt dataset), remove them manually. */
    GDALDeleteDataset(drv, shp_file);
    {
        /* Manual fallback: remove sidecar files if they still exist */
        static const char *exts[] = { ".shp", ".shx", ".dbf", ".prj" };
        size_t base_len = strlen(shp_file);
        const char *dot = strrchr(shp_file, '.');
        if (dot) base_len = (size_t)(dot - shp_file);
        for (int e = 0; e < 4; e++) {
            char path[1024];
            snprintf(path, sizeof(path), "%.*s%s", (int)base_len, shp_file, exts[e]);
            remove(path);
        }
    }

    GDALDatasetH ds = GDALCreate(drv, shp_file, 0, 0, 0, GDT_Unknown, NULL);
    if (!ds) {
        fprintf(stderr, "mesh2shp: cannot create shapefile: %s\n", shp_file);
        msh_free_raw(&msh);
        return -1;
    }

    /* Build spatial reference from WKT if provided */
    OGRSpatialReferenceH srs = NULL;
    if (crs_wkt && crs_wkt[0] != '\0') {
        srs = OSRNewSpatialReference(NULL);
        const char *wkt_ptr = crs_wkt;
        if (OSRImportFromWkt(srs, (char **)&wkt_ptr) != OGRERR_NONE) {
            fprintf(stderr, "mesh2shp: warning: failed to parse CRS WKT, "
                    "output will have no CRS\n");
            OSRDestroySpatialReference(srs);
            srs = NULL;
        }
    }

    OGRLayerH layer = GDALDatasetCreateLayer(ds, "mesh", srs, wkbPolygon, NULL);

    if (srs) OSRDestroySpatialReference(srs);
    if (!layer) {
        fprintf(stderr, "mesh2shp: cannot create layer\n");
        GDALClose(ds);
        msh_free_raw(&msh);
        return -1;
    }

    /* Create attribute fields */
    OGRFieldDefnH fld_id = OGR_Fld_Create("tri_id", OFTInteger);
    OGR_L_CreateField(layer, fld_id, TRUE);
    OGR_Fld_Destroy(fld_id);

    OGRFieldDefnH fld_zavg = OGR_Fld_Create("z_avg", OFTReal);
    OGR_L_CreateField(layer, fld_zavg, TRUE);
    OGR_Fld_Destroy(fld_zavg);

    OGRFieldDefnH fld_zmin = OGR_Fld_Create("z_min", OFTReal);
    OGR_L_CreateField(layer, fld_zmin, TRUE);
    OGR_Fld_Destroy(fld_zmin);

    OGRFieldDefnH fld_zmax = OGR_Fld_Create("z_max", OFTReal);
    OGR_L_CreateField(layer, fld_zmax, TRUE);
    OGR_Fld_Destroy(fld_zmax);

    OGRFeatureDefnH feat_defn = OGR_L_GetLayerDefn(layer);

    /* Write triangles as polygon features */
    for (int t = 0; t < msh.num_tris; t++) {
        int i0 = msh.tri_nodes[t * 3 + 0];
        int i1 = msh.tri_nodes[t * 3 + 1];
        int i2 = msh.tri_nodes[t * 3 + 2];

        double x0 = msh.x[i0], y0 = msh.y[i0], z0 = msh.z[i0];
        double x1 = msh.x[i1], y1 = msh.y[i1], z1 = msh.z[i1];
        double x2 = msh.x[i2], y2 = msh.y[i2], z2 = msh.z[i2];

        /* Build polygon ring (4 points: close the triangle) */
        OGRGeometryH ring = OGR_G_CreateGeometry(wkbLinearRing);
        OGR_G_AddPoint(ring, x0, y0, z0);
        OGR_G_AddPoint(ring, x1, y1, z1);
        OGR_G_AddPoint(ring, x2, y2, z2);
        OGR_G_AddPoint(ring, x0, y0, z0); /* close */

        OGRGeometryH poly = OGR_G_CreateGeometry(wkbPolygon);
        OGR_G_AddGeometryDirectly(poly, ring);

        OGRFeatureH feat = OGR_F_Create(feat_defn);
        OGR_F_SetGeometryDirectly(feat, poly);
        OGR_F_SetFieldInteger(feat, 0, t);
        OGR_F_SetFieldDouble(feat, 1, (z0 + z1 + z2) / 3.0);

        double zmin = z0; if (z1 < zmin) zmin = z1; if (z2 < zmin) zmin = z2;
        double zmax = z0; if (z1 > zmax) zmax = z1; if (z2 > zmax) zmax = z2;
        OGR_F_SetFieldDouble(feat, 2, zmin);
        OGR_F_SetFieldDouble(feat, 3, zmax);

        if (OGR_L_CreateFeature(layer, feat) != OGRERR_NONE) {
            fprintf(stderr, "mesh2shp: failed to write triangle %d\n", t);
        }
        OGR_F_Destroy(feat);
    }

    int num_written = msh.num_tris;
    GDALClose(ds);
    msh_free_raw(&msh);

    fprintf(stderr, "mesh2shp: wrote %d triangles to %s\n", num_written, shp_file);
    return 0;
}

#else /* !SWMM2D_MESH_GENERATION */

#include "mesh_to_shp.h"
#include <stdio.h>

int mesh_to_shapefile(const char *msh_file, const char *shp_file,
                      const char *crs_wkt)
{
    (void)msh_file;
    (void)shp_file;
    (void)crs_wkt;
    fprintf(stderr,
        "mesh2shp: not available in this build.\n"
        "  Rebuild with -DSWMM2D_MESH_GENERATION=ON and GDAL.\n");
    return -1;
}

#endif /* SWMM2D_MESH_GENERATION */
