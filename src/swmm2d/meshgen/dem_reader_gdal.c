/**
 * @file dem_reader_gdal.c
 * @brief GDAL-based GeoTIFF DEM reader for SWMM2D.
 *
 * Uses the GDAL C API for full GeoTIFF support including:
 *   - Any data type (Float32, Float64, Int16, etc.)
 *   - Any compression
 *   - Coordinate reprojection (future)
 *   - Non-TIFF raster formats
 *
 * Compiled only when SWMM2D_MESH_GENERATION is defined.
 * GDAL is the sole DEM reader backend (MIT license, full format support).
 */

#ifdef SWMM2D_MESH_GENERATION

#include "dem_reader.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <gdal.h>
#include <cpl_conv.h>

/* ---- Public API --------------------------------------------------------- */

int dem_read(const char *filepath, DEM *dem)
{
    if (!filepath || !dem) return -1;

    memset(dem, 0, sizeof(DEM));

    GDALAllRegister();

    GDALDatasetH ds = GDALOpen(filepath, GA_ReadOnly);
    if (!ds) {
        fprintf(stderr, "meshgen: cannot open DEM file: %s\n", filepath);
        return -1;
    }

    int width = GDALGetRasterXSize(ds);
    int height = GDALGetRasterYSize(ds);
    int band_count = GDALGetRasterCount(ds);

    if (width == 0 || height == 0) {
        fprintf(stderr, "meshgen: DEM has zero dimensions\n");
        GDALClose(ds);
        return -2;
    }

    if (band_count < 1) {
        fprintf(stderr, "meshgen: DEM has no bands\n");
        GDALClose(ds);
        return -2;
    }

    /* Get geotransform */
    double gt[6];
    if (GDALGetGeoTransform(ds, gt) != CE_None) {
        fprintf(stderr, "meshgen: DEM has no geotransform\n");
        GDALClose(ds);
        return -2;
    }

    /* Check for north-up (no rotation) */
    if (gt[2] != 0.0 || gt[4] != 0.0) {
        fprintf(stderr, "meshgen: DEM has rotation/skew (not supported)\n");
        GDALClose(ds);
        return -2;
    }

    /* Get the first band */
    GDALRasterBandH band = GDALGetRasterBand(ds, 1);
    if (!band) {
        fprintf(stderr, "meshgen: cannot access DEM band 1\n");
        GDALClose(ds);
        return -2;
    }

    /* Nodata */
    int has_nodata = 0;
    double nodata_val = GDALGetRasterNoDataValue(band, &has_nodata);

    /* Allocate output grid */
    float *data = (float *)malloc((size_t)width * height * sizeof(float));
    if (!data) {
        fprintf(stderr, "meshgen: cannot allocate DEM grid (%d x %d)\n",
                width, height);
        GDALClose(ds);
        return -2;
    }

    /* Read entire band as Float32 (GDAL handles type conversion) */
    CPLErr err = GDALRasterIO(band, GF_Read,
                              0, 0, width, height,
                              data, width, height,
                              GDT_Float32, 0, 0);
    if (err != CE_None) {
        fprintf(stderr, "meshgen: error reading DEM raster data\n");
        free(data);
        GDALClose(ds);
        return -2;
    }

    GDALClose(ds);

    /* Fill output struct */
    dem->data = data;
    dem->width = width;
    dem->height = height;
    dem->origin_x = gt[0] + gt[1] * 0.5;   /* pixel center */
    dem->origin_y = gt[3] + gt[5] * 0.5;   /* pixel center */
    dem->pixel_size_x = gt[1];
    dem->pixel_size_y = -gt[5];  /* make positive (gt[5] is negative for north-up) */
    dem->nodata = (float)nodata_val;
    dem->has_nodata = has_nodata;

    return 0;
}

void dem_free(DEM *dem)
{
    if (!dem) return;
    free(dem->data);
    dem->data = NULL;
    dem->width = 0;
    dem->height = 0;
}

float dem_sample(const DEM *dem, double x, double y)
{
    if (!dem || !dem->data) return -9999.0f;

    /* Convert world coords to fractional pixel coords */
    double col_f = (x - dem->origin_x) / dem->pixel_size_x;
    double row_f = (dem->origin_y - y) / dem->pixel_size_y;

    /* Check bounds */
    if (col_f < 0.0 || row_f < 0.0 ||
        col_f >= dem->width - 1.0 || row_f >= dem->height - 1.0) {
        if (col_f >= -0.5 && row_f >= -0.5 &&
            col_f <= dem->width - 0.5 && row_f <= dem->height - 0.5) {
            int col = (int)(col_f + 0.5);
            int row = (int)(row_f + 0.5);
            if (col < 0) col = 0;
            if (row < 0) row = 0;
            if (col >= dem->width) col = dem->width - 1;
            if (row >= dem->height) row = dem->height - 1;
            float val = dem->data[row * dem->width + col];
            if (dem->has_nodata && val == dem->nodata) return dem->nodata;
            return val;
        }
        return dem->has_nodata ? dem->nodata : -9999.0f;
    }

    /* Bilinear interpolation */
    int c0 = (int)col_f;
    int r0 = (int)row_f;
    int c1 = c0 + 1;
    int r1 = r0 + 1;

    if (c1 >= dem->width) c1 = dem->width - 1;
    if (r1 >= dem->height) r1 = dem->height - 1;

    float v00 = dem->data[r0 * dem->width + c0];
    float v10 = dem->data[r0 * dem->width + c1];
    float v01 = dem->data[r1 * dem->width + c0];
    float v11 = dem->data[r1 * dem->width + c1];

    if (dem->has_nodata) {
        float sum = 0.0f;
        int valid = 0;
        if (v00 != dem->nodata) { sum += v00; valid++; }
        if (v10 != dem->nodata) { sum += v10; valid++; }
        if (v01 != dem->nodata) { sum += v01; valid++; }
        if (v11 != dem->nodata) { sum += v11; valid++; }

        if (valid == 0) return dem->nodata;
        if (valid < 4) return sum / valid;
    }

    double fx = col_f - c0;
    double fy = row_f - r0;

    float val = (float)(
        v00 * (1.0 - fx) * (1.0 - fy) +
        v10 * fx * (1.0 - fy) +
        v01 * (1.0 - fx) * fy +
        v11 * fx * fy
    );

    return val;
}

#endif /* SWMM2D_MESH_GENERATION */
