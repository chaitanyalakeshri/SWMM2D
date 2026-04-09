/**
 * @file sizefield.c
 * @brief Size field computation, downsampling, and Gmsh Structured binary
 *        field output.
 *
 * Implements height-deviation-based size field computation with gradient
 * limiting, min-pooling downsampling, and writes the size field as a Gmsh
 * Structured binary field file.  The Structured format stores a regular grid
 * with bilinear interpolation and is read by Gmsh's Structured background
 * field.
 */

#ifdef SWMM2D_MESH_GENERATION

#include "sizefield.h"

#include <stdio.h>
#include <stdlib.h>
#include <math.h>

/* ---- Van Herk/Gil-Werman 1D sliding-window min/max --------------------- */

/**
 * Van Herk/Gil-Werman 1D sliding-window minimum.
 * Computes the minimum in a window of size (2*radius+1) for each position.
 * @param src   Input array of length N.
 * @param dst   Output array of length N (may alias src).
 * @param N     Array length.
 * @param radius  Half-window size.
 * @param buf   Scratch buffer of length >= N (caller provides).
 */
static void vhgw_min_1d(const float *src, float *dst, int N, int radius,
                         float *buf)
{
    int W = 2 * radius + 1;
    /* Forward and backward prefix arrays stored in buf:
     * fwd = buf[0..N-1], bwd = buf[N..2N-1] — but we only need buf of N,
     * so we do block processing with in-place writes to dst. */

    /* We need two scratch arrays of length N; use buf[0..N-1] for fwd
     * and dst itself for intermediate bwd. Process block by block. */

    /* Allocate bwd in buf; use a second pass approach. */
    /* Actually, let's use a simpler two-pass approach with buf as fwd. */

    float *fwd = buf;  /* length N */

    /* Forward prefix-min per block */
    for (int b = 0; b * W < N; b++) {
        int start = b * W;
        int end = start + W;
        if (end > N) end = N;
        fwd[start] = src[start];
        for (int i = start + 1; i < end; i++) {
            fwd[i] = (src[i] < fwd[i - 1]) ? src[i] : fwd[i - 1];
        }
    }

    /* Backward prefix-min per block, stored in dst temporarily */
    for (int b = 0; b * W < N; b++) {
        int start = b * W;
        int end = start + W;
        if (end > N) end = N;
        dst[end - 1] = src[end - 1];
        for (int i = end - 2; i >= start; i--) {
            dst[i] = (src[i] < dst[i + 1]) ? src[i] : dst[i + 1];
        }
    }

    /* Combine: result[i] = min(bwd[i], fwd[i + W - 1])
     * bwd is in dst, fwd is in buf */
    /* We need to be careful: we're writing to dst which holds bwd.
     * Process from the end so we don't clobber bwd values we still need. */
    /* Actually, fwd[i + W - 1] reads ahead, so process forward is fine
     * as long as we save bwd[i] before overwriting. */
    for (int i = 0; i < N; i++) {
        float bwd_i = dst[i];
        int j = i + W - 1;
        if (j < N) {
            float f = fwd[j];
            dst[i] = (bwd_i < f) ? bwd_i : f;
        } else {
            /* Window extends past end; use bwd value (partial window) */
            dst[i] = bwd_i;
        }
    }
}

/**
 * Van Herk/Gil-Werman 1D sliding-window maximum.
 * Same structure as vhgw_min_1d but computes max.
 */
static void vhgw_max_1d(const float *src, float *dst, int N, int radius,
                         float *buf)
{
    int W = 2 * radius + 1;

    float *fwd = buf;

    /* Forward prefix-max per block */
    for (int b = 0; b * W < N; b++) {
        int start = b * W;
        int end = start + W;
        if (end > N) end = N;
        fwd[start] = src[start];
        for (int i = start + 1; i < end; i++) {
            fwd[i] = (src[i] > fwd[i - 1]) ? src[i] : fwd[i - 1];
        }
    }

    /* Backward prefix-max per block, stored in dst */
    for (int b = 0; b * W < N; b++) {
        int start = b * W;
        int end = start + W;
        if (end > N) end = N;
        dst[end - 1] = src[end - 1];
        for (int i = end - 2; i >= start; i--) {
            dst[i] = (src[i] > dst[i + 1]) ? src[i] : dst[i + 1];
        }
    }

    /* Combine: result[i] = max(bwd[i], fwd[i + W - 1]) */
    for (int i = 0; i < N; i++) {
        float bwd_i = dst[i];
        int j = i + W - 1;
        if (j < N) {
            float f = fwd[j];
            dst[i] = (bwd_i > f) ? bwd_i : f;
        } else {
            dst[i] = bwd_i;
        }
    }
}

/* ---- Height-deviation size field ---------------------------------------- */

int sizefield_from_heightdev(const DEM *dem,
                              double h_min, double h_max,
                              double height_threshold,
                              double growth_tight, double growth_relax,
                              float **size_out)
{
    if (!dem || !dem->data || !size_out) return -1;

    int W = dem->width;
    int H = dem->height;
    size_t npix = (size_t)W * H;

    /* Window radius from h_max and pixel size */
    double max_pixel = dem->pixel_size_x;
    if (dem->pixel_size_y > max_pixel) max_pixel = dem->pixel_size_y;
    if (max_pixel <= 0.0) return -1;

    int radius = (int)ceil(h_max / max_pixel);
    if (radius < 1) radius = 1;
    {
        int half_min = W < H ? W : H;
        half_min /= 2;
        if (radius > half_min) radius = half_min;
        if (radius < 1) radius = 1;
    }

    /* Allocate working arrays */
    float *local_min = (float *)malloc(npix * sizeof(float));
    float *local_max = (float *)malloc(npix * sizeof(float));
    float *row_buf   = (float *)malloc((size_t)(W > H ? W : H) * sizeof(float));
    float *scratch   = (float *)malloc(npix * sizeof(float));

    if (!local_min || !local_max || !row_buf || !scratch) {
        free(local_min); free(local_max); free(row_buf); free(scratch);
        return -1;
    }

    /*
     * Step A: Compute 2D sliding-window min and max using separable passes.
     * Pass 1: rows (horizontal)
     * Pass 2: columns (vertical) on the row-pass result
     */

    /* --- Row pass for min --- */
    for (int r = 0; r < H; r++) {
        /* Replace nodata with +Inf for min, -Inf for max */
        for (int c = 0; c < W; c++) {
            float v = dem->data[r * W + c];
            if (dem->has_nodata && v == dem->nodata) {
                scratch[r * W + c] = 1e30f;  /* +large for min */
            } else {
                scratch[r * W + c] = v;
            }
        }
        vhgw_min_1d(&scratch[r * W], &local_min[r * W], W, radius, row_buf);
    }

    /* --- Column pass for min --- */
    {
        float *col_in  = (float *)malloc((size_t)H * sizeof(float));
        float *col_out = (float *)malloc((size_t)H * sizeof(float));
        float *col_buf = (float *)malloc((size_t)H * sizeof(float));
        if (!col_in || !col_out || !col_buf) {
            free(col_in); free(col_out); free(col_buf);
            free(local_min); free(local_max); free(row_buf); free(scratch);
            return -1;
        }
        for (int c = 0; c < W; c++) {
            for (int r = 0; r < H; r++) col_in[r] = local_min[r * W + c];
            vhgw_min_1d(col_in, col_out, H, radius, col_buf);
            for (int r = 0; r < H; r++) local_min[r * W + c] = col_out[r];
        }
        free(col_in); free(col_out); free(col_buf);
    }

    /* --- Row pass for max --- */
    for (int r = 0; r < H; r++) {
        for (int c = 0; c < W; c++) {
            float v = dem->data[r * W + c];
            if (dem->has_nodata && v == dem->nodata) {
                scratch[r * W + c] = -1e30f;  /* -large for max */
            } else {
                scratch[r * W + c] = v;
            }
        }
        vhgw_max_1d(&scratch[r * W], &local_max[r * W], W, radius, row_buf);
    }

    /* --- Column pass for max --- */
    {
        float *col_in  = (float *)malloc((size_t)H * sizeof(float));
        float *col_out = (float *)malloc((size_t)H * sizeof(float));
        float *col_buf = (float *)malloc((size_t)H * sizeof(float));
        if (!col_in || !col_out || !col_buf) {
            free(col_in); free(col_out); free(col_buf);
            free(local_min); free(local_max); free(row_buf); free(scratch);
            return -1;
        }
        for (int c = 0; c < W; c++) {
            for (int r = 0; r < H; r++) col_in[r] = local_max[r * W + c];
            vhgw_max_1d(col_in, col_out, H, radius, col_buf);
            for (int r = 0; r < H; r++) local_max[r * W + c] = col_out[r];
        }
        free(col_in); free(col_out); free(col_buf);
    }

    free(row_buf);
    free(scratch);

    /* Compute height deviation: h_dev = local_max - local_min */
    float *h_dev = local_min;  /* Reuse local_min array */
    for (size_t i = 0; i < npix; i++) {
        float dev = local_max[i] - h_dev[i];
        /* Nodata cells: if either min or max is extreme, set dev = 0 */
        if (dem->has_nodata && dem->data[i] == dem->nodata) {
            dev = 0.0f;
        }
        h_dev[i] = (dev > 0.0f) ? dev : 0.0f;
    }
    free(local_max);

    /*
     * Step B: Initial size assignment
     *   t = clamp(h_dev / height_threshold, 0, 1)
     *   size = h_max - t * (h_max - h_min)
     */
    float *sizes = (float *)malloc(npix * sizeof(float));
    if (!sizes) {
        free(h_dev);
        return -1;
    }

    double inv_ht = (height_threshold > 0.0) ? 1.0 / height_threshold : 1.0;
    double size_range = h_max - h_min;

    for (size_t i = 0; i < npix; i++) {
        double t = (double)h_dev[i] * inv_ht;
        if (t < 0.0) t = 0.0;
        if (t > 1.0) t = 1.0;
        sizes[i] = (float)(h_max - t * size_range);
    }

    /*
     * Step C: Gradient limiting (iterative Chamfer-distance sweeps)
     *
     * Compute spatially varying growth rate:
     *   g[i] = growth_tight + (1 - t) * (growth_relax - growth_tight)
     */
    float *g = (float *)malloc(npix * sizeof(float));
    if (!g) {
        free(sizes);
        free(h_dev);
        return -1;
    }

    double growth_range = growth_relax - growth_tight;
    for (size_t i = 0; i < npix; i++) {
        double t = (double)h_dev[i] * inv_ht;
        if (t < 0.0) t = 0.0;
        if (t > 1.0) t = 1.0;
        g[i] = (float)(growth_tight + (1.0 - t) * growth_range);
    }

    free(h_dev);
    h_dev = NULL;

    double pixel_dist = max_pixel;
    double diag_dist  = pixel_dist * sqrt(2.0);

    /* Iterative forward/backward sweeps */
    for (int iter = 0; iter < 10; iter++) {
        int changed = 0;

        /* Forward sweep: r=0..H-1, c=0..W-1 */
        for (int r = 0; r < H; r++) {
            for (int c = 0; c < W; c++) {
                int idx = r * W + c;
                float cur = sizes[idx];
                float gi  = g[idx];

                /* 4 forward neighbors: (r-1,c-1), (r-1,c), (r-1,c+1), (r,c-1) */
                /* (r-1, c-1) — diagonal */
                if (r > 0 && c > 0) {
                    int n = (r - 1) * W + (c - 1);
                    float limit = (float)(sizes[n] + gi * diag_dist);
                    if (limit < cur) { cur = limit; changed = 1; }
                }
                /* (r-1, c) — orthogonal */
                if (r > 0) {
                    int n = (r - 1) * W + c;
                    float limit = (float)(sizes[n] + gi * pixel_dist);
                    if (limit < cur) { cur = limit; changed = 1; }
                }
                /* (r-1, c+1) — diagonal */
                if (r > 0 && c < W - 1) {
                    int n = (r - 1) * W + (c + 1);
                    float limit = (float)(sizes[n] + gi * diag_dist);
                    if (limit < cur) { cur = limit; changed = 1; }
                }
                /* (r, c-1) — orthogonal */
                if (c > 0) {
                    int n = r * W + (c - 1);
                    float limit = (float)(sizes[n] + gi * pixel_dist);
                    if (limit < cur) { cur = limit; changed = 1; }
                }

                sizes[idx] = cur;
            }
        }

        /* Backward sweep: r=H-1..0, c=W-1..0 */
        for (int r = H - 1; r >= 0; r--) {
            for (int c = W - 1; c >= 0; c--) {
                int idx = r * W + c;
                float cur = sizes[idx];
                float gi  = g[idx];

                /* 4 backward neighbors: (r+1,c+1), (r+1,c), (r+1,c-1), (r,c+1) */
                /* (r+1, c+1) — diagonal */
                if (r < H - 1 && c < W - 1) {
                    int n = (r + 1) * W + (c + 1);
                    float limit = (float)(sizes[n] + gi * diag_dist);
                    if (limit < cur) { cur = limit; changed = 1; }
                }
                /* (r+1, c) — orthogonal */
                if (r < H - 1) {
                    int n = (r + 1) * W + c;
                    float limit = (float)(sizes[n] + gi * pixel_dist);
                    if (limit < cur) { cur = limit; changed = 1; }
                }
                /* (r+1, c-1) — diagonal */
                if (r < H - 1 && c > 0) {
                    int n = (r + 1) * W + (c - 1);
                    float limit = (float)(sizes[n] + gi * diag_dist);
                    if (limit < cur) { cur = limit; changed = 1; }
                }
                /* (r, c+1) — orthogonal */
                if (c < W - 1) {
                    int n = r * W + (c + 1);
                    float limit = (float)(sizes[n] + gi * pixel_dist);
                    if (limit < cur) { cur = limit; changed = 1; }
                }

                sizes[idx] = cur;
            }
        }

        if (!changed) break;
    }

    free(g);

    /* Final clamp */
    for (size_t i = 0; i < npix; i++) {
        if (sizes[i] < (float)h_min) sizes[i] = (float)h_min;
        if (sizes[i] > (float)h_max) sizes[i] = (float)h_max;
    }

    *size_out = sizes;
    return 0;
}

int sizefield_downsample(const float *grid, int width, int height,
                         int factor,
                         float **out_grid, int *out_width, int *out_height)
{
    if (!grid || !out_grid || !out_width || !out_height) return -1;

    if (factor <= 1) {
        /* Copy input unchanged */
        size_t n = (size_t)width * height;
        float *copy = (float *)malloc(n * sizeof(float));
        if (!copy) return -1;
        for (size_t i = 0; i < n; i++) copy[i] = grid[i];
        *out_grid   = copy;
        *out_width  = width;
        *out_height = height;
        return 0;
    }

    /* Output dimensions: ceiling division */
    int ow = (width  + factor - 1) / factor;
    int oh = (height + factor - 1) / factor;

    float *result = (float *)malloc((size_t)ow * oh * sizeof(float));
    if (!result) return -1;

    for (int or_ = 0; or_ < oh; or_++) {
        for (int oc = 0; oc < ow; oc++) {
            /* Input block bounds */
            int r0 = or_ * factor;
            int c0 = oc  * factor;
            int r1 = r0 + factor;
            int c1 = c0 + factor;
            if (r1 > height) r1 = height;
            if (c1 > width)  c1 = width;

            /* Find minimum in block (conservative: preserve fine-mesh signals) */
            float minval = grid[r0 * width + c0];
            for (int r = r0; r < r1; r++) {
                for (int c = c0; c < c1; c++) {
                    float v = grid[r * width + c];
                    if (v < minval) minval = v;
                }
            }

            result[or_ * ow + oc] = minval;
        }
    }

    *out_grid   = result;
    *out_width  = ow;
    *out_height = oh;
    return 0;
}

int sizefield_write_structured(const char *filepath,
                               const float *size_grid,
                               int width, int height,
                               double origin_x, double origin_y,
                               double pixel_size_x, double pixel_size_y)
{
    if (!filepath || !size_grid) return -1;

    FILE *fp = fopen(filepath, "wb");
    if (!fp) {
        fprintf(stderr, "meshgen: cannot create size field file: %s\n",
                filepath);
        return -1;
    }

    /*
     * Gmsh Structured binary field format:
     *   6 x float64: Ox, Oy, Oz, Dx, Dy, Dz
     *   3 x int32:   nx, ny, nz
     *   nx*ny*nz x float64: values, rightmost index (ix) varies fastest
     *
     * For a north-up DEM the origin_y is the top of the grid and
     * pixel_size_y is positive (the caller normalises the sign).
     * We negate Dy so that Gmsh's coordinate increases downward through
     * the rows, matching the row-major storage order used below.
     */

    double header_d[6];
    header_d[0] = origin_x;        /* Ox */
    header_d[1] = origin_y;        /* Oy — top of grid */
    header_d[2] = 0.0;             /* Oz */
    header_d[3] = pixel_size_x;    /* Dx */
    header_d[4] = -pixel_size_y;   /* Dy (negative: y decreases with row) */
    header_d[5] = 0.0;             /* Dz */
    fwrite(header_d, sizeof(double), 6, fp);

    int header_i[3];
    header_i[0] = width;   /* nx */
    header_i[1] = height;  /* ny */
    header_i[2] = 1;       /* nz */
    fwrite(header_i, sizeof(int), 3, fp);

    /* Values: float32 -> float64.
     * Gmsh Structured field uses index = ix * ny * nz + iy * nz + iz,
     * so the x-index (columns) varies SLOWEST and y-index (rows) varies
     * fastest.  We must write column-by-column, not row-by-row. */
    for (int c = 0; c < width; c++) {
        for (int r = 0; r < height; r++) {
            double val = (double)size_grid[r * width + c];
            fwrite(&val, sizeof(double), 1, fp);
        }
    }

    fclose(fp);
    return 0;
}

#endif /* SWMM2D_MESH_GENERATION */
