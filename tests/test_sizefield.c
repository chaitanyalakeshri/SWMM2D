/**
 * @file test_sizefield.c
 * @brief Unit tests for the size field module (sizefield.h / sizefield.c).
 *
 * Tests the height-deviation-based mesh sizing algorithm including:
 *   - Flat DEM produces uniform h_max
 *   - Step DEM produces refinement at the step
 *   - Gradient limiting ensures smooth transitions
 *   - Nodata handling
 *   - Downsample preserves minimum values
 *
 * Returns 0 on success, nonzero on first failure.
 */

#include "sizefield.h"
#include "dem_reader.h"

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <float.h>

/* ---- Test harness ------------------------------------------------------- */

static int tests_passed = 0;
static int tests_failed = 0;

#define ASSERT(cond, msg) do { \
    if (!(cond)) { \
        fprintf(stderr, "FAIL [%s:%d]: %s\n", __FILE__, __LINE__, (msg)); \
        tests_failed++; \
        return 1; \
    } else { \
        tests_passed++; \
    } \
} while (0)

#define ASSERT_EQ_INT(a, b, msg) ASSERT((a) == (b), msg)
#define ASSERT_NEAR(a, b, tol, msg) ASSERT(fabs((double)(a) - (double)(b)) < (tol), msg)

/* ---- Helper: create a DEM filled with a constant elevation -------------- */

static DEM make_flat_dem(int width, int height, float elevation,
                         double pixel_size)
{
    DEM dem;
    int i;
    size_t npix = (size_t)width * height;

    dem.width       = width;
    dem.height      = height;
    dem.pixel_size_x = pixel_size;
    dem.pixel_size_y = pixel_size;
    dem.origin_x    = 0.0;
    dem.origin_y    = 0.0;
    dem.has_nodata  = 0;
    dem.nodata      = -9999.0f;

    dem.data = (float *)malloc(npix * sizeof(float));
    for (i = 0; i < (int)npix; i++)
        dem.data[i] = elevation;

    return dem;
}

/* ---- Helper: create a step DEM (left half = z0, right half = z1) -------- */

static DEM make_step_dem(int width, int height, float z_left, float z_right,
                         double pixel_size)
{
    DEM dem;
    int r, c;

    dem.width       = width;
    dem.height      = height;
    dem.pixel_size_x = pixel_size;
    dem.pixel_size_y = pixel_size;
    dem.origin_x    = 0.0;
    dem.origin_y    = 0.0;
    dem.has_nodata  = 0;
    dem.nodata      = -9999.0f;

    dem.data = (float *)malloc((size_t)width * height * sizeof(float));
    for (r = 0; r < height; r++) {
        for (c = 0; c < width; c++) {
            dem.data[r * width + c] = (c < width / 2) ? z_left : z_right;
        }
    }

    return dem;
}

/* ---- Test 1: Flat DEM produces uniform size_max ------------------------- */

static int test_flat_dem_uniform_hmax(void)
{
    DEM dem;
    float *sizes = NULL;
    int rc, r, c;
    double h_min = 5.0, h_max = 50.0;
    double height_threshold = 2.0;
    double growth_tight = 0.15, growth_relax = 0.5;
    float tol = 0.01f;

    printf("  Test 1: Flat DEM produces uniform h_max...\n");

    dem = make_flat_dem(50, 50, 100.0f, 1.0);
    ASSERT(dem.data != NULL, "flat DEM allocation");

    rc = sizefield_from_heightdev(&dem, h_min, h_max, height_threshold,
                                   growth_tight, growth_relax, &sizes);
    ASSERT_EQ_INT(rc, 0, "sizefield_from_heightdev returns 0");
    ASSERT(sizes != NULL, "sizes allocated");

    /* All cells should have size == h_max since height deviation is 0 */
    for (r = 0; r < dem.height; r++) {
        for (c = 0; c < dem.width; c++) {
            float s = sizes[r * dem.width + c];
            ASSERT_NEAR(s, (float)h_max, tol,
                        "flat DEM: all cells should be h_max");
        }
    }

    free(sizes);
    free(dem.data);
    return 0;
}

/* ---- Test 2: Step DEM produces refinement at the step ------------------- */

static int test_step_dem_refinement(void)
{
    DEM dem;
    float *sizes = NULL;
    int rc, r;
    double h_min = 5.0, h_max = 10.0;
    double height_threshold = 2.0;
    double growth_tight = 0.15, growth_relax = 0.5;

    printf("  Test 2: Step DEM produces refinement at step...\n");

    /*
     * Use h_max=10 so the sliding window radius is ceil(10/1)=10 pixels.
     * The step is at column 100 (in a 200-wide grid), so cells at column 0
     * or 199 are well outside the window and should remain at h_max.
     */
    dem = make_step_dem(200, 50, 0.0f, 10.0f, 1.0);
    ASSERT(dem.data != NULL, "step DEM allocation");

    rc = sizefield_from_heightdev(&dem, h_min, h_max, height_threshold,
                                   growth_tight, growth_relax, &sizes);
    ASSERT_EQ_INT(rc, 0, "sizefield_from_heightdev returns 0");
    ASSERT(sizes != NULL, "sizes allocated");

    /*
     * The step is at column 100.  Window radius = 10 pixels, so cells beyond
     * ~10 pixels from the step should have zero height deviation -> size = h_max
     * (before gradient limiting).  Cells right at the step see the full 10m
     * deviation -> size = h_min.
     */

    /* Check a row in the middle */
    r = 25;
    {
        /* Near the step (column 100) - should be close to h_min */
        float s_near = sizes[r * dem.width + 100];
        ASSERT(s_near < h_min + 1.0,
               "step DEM: near-step cell should be close to h_min");

        /* Far from the step (column 0) - should be larger */
        float s_far = sizes[r * dem.width + 0];
        ASSERT(s_far > s_near,
               "step DEM: far cell should be larger than near-step cell");
    }

    free(sizes);
    free(dem.data);
    return 0;
}

/* ---- Test 3: Gradient limiting ensures smooth transitions --------------- */

static int test_gradient_limiting(void)
{
    DEM dem;
    float *sizes = NULL;
    int rc, r, c;
    double h_min = 5.0, h_max = 10.0;
    double height_threshold = 2.0;
    double growth_tight = 0.15, growth_relax = 0.5;
    double pixel_size = 1.0;
    int violations = 0;

    printf("  Test 3: Gradient limiting ensures smooth transitions...\n");

    dem = make_step_dem(200, 50, 0.0f, 10.0f, pixel_size);
    ASSERT(dem.data != NULL, "step DEM allocation");

    rc = sizefield_from_heightdev(&dem, h_min, h_max, height_threshold,
                                   growth_tight, growth_relax, &sizes);
    ASSERT_EQ_INT(rc, 0, "sizefield_from_heightdev returns 0");
    ASSERT(sizes != NULL, "sizes allocated");

    /*
     * Check that adjacent cells differ by at most growth_relax * pixel * sqrt(2).
     * This is the maximum possible growth per diagonal step (the most permissive
     * case).  We use growth_relax as the upper bound since growth_tight <= growth_relax.
     */
    {
        double max_grad_ortho = growth_relax * pixel_size;
        double max_grad_diag  = growth_relax * pixel_size * sqrt(2.0);
        /* Add small tolerance for FP32 rounding */
        double tol = 0.01;

        for (r = 0; r < dem.height; r++) {
            for (c = 0; c < dem.width; c++) {
                float cur = sizes[r * dem.width + c];

                /* Right neighbor (orthogonal) */
                if (c < dem.width - 1) {
                    float nbr = sizes[r * dem.width + (c + 1)];
                    double diff = fabs((double)cur - (double)nbr);
                    if (diff > max_grad_ortho + tol) {
                        violations++;
                        if (violations <= 3) {
                            fprintf(stderr,
                                "  gradient violation at (%d,%d)->(%d,%d): "
                                "diff=%.4f limit=%.4f\n",
                                r, c, r, c+1, diff, max_grad_ortho);
                        }
                    }
                }

                /* Down neighbor (orthogonal) */
                if (r < dem.height - 1) {
                    float nbr = sizes[(r + 1) * dem.width + c];
                    double diff = fabs((double)cur - (double)nbr);
                    if (diff > max_grad_ortho + tol) {
                        violations++;
                        if (violations <= 3) {
                            fprintf(stderr,
                                "  gradient violation at (%d,%d)->(%d,%d): "
                                "diff=%.4f limit=%.4f\n",
                                r, c, r+1, c, diff, max_grad_ortho);
                        }
                    }
                }

                /* Diagonal neighbor (down-right) */
                if (r < dem.height - 1 && c < dem.width - 1) {
                    float nbr = sizes[(r + 1) * dem.width + (c + 1)];
                    double diff = fabs((double)cur - (double)nbr);
                    if (diff > max_grad_diag + tol) {
                        violations++;
                        if (violations <= 3) {
                            fprintf(stderr,
                                "  gradient violation at (%d,%d)->(%d,%d): "
                                "diff=%.4f limit=%.4f\n",
                                r, c, r+1, c+1, diff, max_grad_diag);
                        }
                    }
                }
            }
        }
    }

    if (violations > 0)
        fprintf(stderr, "  total gradient violations: %d\n", violations);
    ASSERT_EQ_INT(violations, 0, "no gradient limiting violations");

    free(sizes);
    free(dem.data);
    return 0;
}

/* ---- Test 4: Nodata handling -------------------------------------------- */

static int test_nodata_handling(void)
{
    DEM dem;
    float *sizes = NULL;
    int rc, r, c;
    double h_min = 5.0, h_max = 50.0;
    double height_threshold = 2.0;
    double growth_tight = 0.15, growth_relax = 0.5;
    float nodata_val = -9999.0f;

    printf("  Test 4: Nodata handling...\n");

    /* Create a 30x30 DEM with some nodata cells */
    dem = make_flat_dem(30, 30, 100.0f, 1.0);
    ASSERT(dem.data != NULL, "DEM allocation");

    dem.has_nodata = 1;
    dem.nodata     = nodata_val;

    /* Set a block of nodata in the center */
    for (r = 10; r < 20; r++) {
        for (c = 10; c < 20; c++) {
            dem.data[r * dem.width + c] = nodata_val;
        }
    }

    /* Should not crash */
    rc = sizefield_from_heightdev(&dem, h_min, h_max, height_threshold,
                                   growth_tight, growth_relax, &sizes);
    ASSERT_EQ_INT(rc, 0, "sizefield_from_heightdev with nodata returns 0");
    ASSERT(sizes != NULL, "sizes allocated");

    /* All sizes should be within [h_min, h_max] */
    for (r = 0; r < dem.height; r++) {
        for (c = 0; c < dem.width; c++) {
            float s = sizes[r * dem.width + c];
            ASSERT(s >= (float)h_min - 0.01f && s <= (float)h_max + 0.01f,
                   "nodata DEM: sizes within [h_min, h_max]");
        }
    }

    /* Nodata cells specifically should get h_max (deviation = 0 for nodata) */
    for (r = 10; r < 20; r++) {
        for (c = 10; c < 20; c++) {
            float s = sizes[r * dem.width + c];
            /* Nodata cells get zero deviation -> initial size = h_max,
             * but gradient limiting may pull them down if neighbors are refined.
             * So just check they are still reasonable. */
            ASSERT(s >= (float)h_min - 0.01f,
                   "nodata cell has valid size");
        }
    }

    free(sizes);
    free(dem.data);
    return 0;
}

/* ---- Test 5: sizefield_downsample preserves min values ------------------ */

static int test_downsample(void)
{
    float *grid = NULL;
    float *out  = NULL;
    int out_w, out_h;
    int rc, r, c;
    int w = 7, h = 5;
    int factor = 2;

    printf("  Test 5: sizefield_downsample preserves min values...\n");

    /* Create a known grid */
    grid = (float *)malloc((size_t)w * h * sizeof(float));
    ASSERT(grid != NULL, "grid allocation");

    /* Fill with values: use (r * w + c) as values so each cell is unique */
    for (r = 0; r < h; r++) {
        for (c = 0; c < w; c++) {
            grid[r * w + c] = (float)(r * w + c + 1);
        }
    }

    rc = sizefield_downsample(grid, w, h, factor, &out, &out_w, &out_h);
    ASSERT_EQ_INT(rc, 0, "downsample returns 0");
    ASSERT(out != NULL, "output allocated");

    /* Output dimensions: ceil(7/2) = 4, ceil(5/2) = 3 */
    ASSERT_EQ_INT(out_w, 4, "output width = ceil(7/2) = 4");
    ASSERT_EQ_INT(out_h, 3, "output height = ceil(5/2) = 3");

    /* Verify each output cell is the minimum of its 2x2 input block */
    for (r = 0; r < out_h; r++) {
        for (c = 0; c < out_w; c++) {
            int r0 = r * factor;
            int c0 = c * factor;
            int r1 = r0 + factor;
            int c1 = c0 + factor;
            float expected_min;
            int ir, ic;

            if (r1 > h) r1 = h;
            if (c1 > w) c1 = w;

            expected_min = grid[r0 * w + c0];
            for (ir = r0; ir < r1; ir++) {
                for (ic = c0; ic < c1; ic++) {
                    float v = grid[ir * w + ic];
                    if (v < expected_min) expected_min = v;
                }
            }

            ASSERT_NEAR(out[r * out_w + c], expected_min, 1e-6,
                        "downsample: output cell is min of input block");
        }
    }

    free(out);
    free(grid);
    return 0;
}

/* ---- Test 5b: downsample with factor=1 copies input --------------------- */

static int test_downsample_factor1(void)
{
    float grid[] = {1.0f, 2.0f, 3.0f, 4.0f};
    float *out = NULL;
    int out_w, out_h, rc, i;

    printf("  Test 5b: downsample factor=1 copies input...\n");

    rc = sizefield_downsample(grid, 2, 2, 1, &out, &out_w, &out_h);
    ASSERT_EQ_INT(rc, 0, "downsample factor=1 returns 0");
    ASSERT_EQ_INT(out_w, 2, "output width unchanged");
    ASSERT_EQ_INT(out_h, 2, "output height unchanged");

    for (i = 0; i < 4; i++) {
        ASSERT_NEAR(out[i], grid[i], 1e-6, "factor=1: output == input");
    }

    free(out);
    return 0;
}

/* ---- Test 6: NULL input handling ---------------------------------------- */

static int test_null_inputs(void)
{
    float *sizes = NULL;
    float *out = NULL;
    int out_w, out_h;
    int rc;
    float dummy_grid[] = {1.0f};

    printf("  Test 6: NULL input handling...\n");

    /* sizefield_from_heightdev with NULL dem */
    rc = sizefield_from_heightdev(NULL, 5.0, 50.0, 2.0, 0.15, 0.5, &sizes);
    ASSERT_EQ_INT(rc, -1, "NULL dem returns -1");

    /* sizefield_from_heightdev with NULL size_out */
    {
        DEM dem = make_flat_dem(10, 10, 100.0f, 1.0);
        rc = sizefield_from_heightdev(&dem, 5.0, 50.0, 2.0, 0.15, 0.5, NULL);
        ASSERT_EQ_INT(rc, -1, "NULL size_out returns -1");
        free(dem.data);
    }

    /* sizefield_downsample with NULL grid */
    rc = sizefield_downsample(NULL, 10, 10, 2, &out, &out_w, &out_h);
    ASSERT_EQ_INT(rc, -1, "downsample NULL grid returns -1");

    /* sizefield_downsample with NULL out_grid */
    rc = sizefield_downsample(dummy_grid, 1, 1, 1, NULL, &out_w, &out_h);
    ASSERT_EQ_INT(rc, -1, "downsample NULL out_grid returns -1");

    return 0;
}

/* ---- Test 7: Size values monotonically related to height deviation ------ */

static int test_size_monotonicity(void)
{
    DEM dem;
    float *sizes = NULL;
    int rc, r;
    double h_min = 5.0, h_max = 10.0;
    double height_threshold = 2.0;
    double growth_tight = 0.15, growth_relax = 0.5;

    printf("  Test 7: Size values at step are <= size values far away...\n");

    /* Use h_max=10 so window radius = 10 pixels. Step at col 100 in 200-wide grid. */
    dem = make_step_dem(200, 50, 0.0f, 10.0f, 1.0);
    ASSERT(dem.data != NULL, "step DEM allocation");

    rc = sizefield_from_heightdev(&dem, h_min, h_max, height_threshold,
                                   growth_tight, growth_relax, &sizes);
    ASSERT_EQ_INT(rc, 0, "sizefield_from_heightdev returns 0");

    /* For every row, the minimum size should be at or near the step (col 100).
     * Check that the minimum in each row is near the step location.
     * Window radius is 10, so minimum should be within ~10 cols of the step. */
    for (r = 0; r < dem.height; r++) {
        int c;
        float min_val = sizes[r * dem.width + 0];
        int min_col = 0;
        for (c = 1; c < dem.width; c++) {
            float v = sizes[r * dem.width + c];
            if (v < min_val) { min_val = v; min_col = c; }
        }
        /* The minimum should be near the step (column ~100, within window radius) */
        ASSERT(min_col >= 80 && min_col <= 120,
               "minimum size is near the step location");
    }

    free(sizes);
    free(dem.data);
    return 0;
}

/* ---- Main --------------------------------------------------------------- */

int main(void)
{
    int fail = 0;

    printf("Running sizefield module unit tests...\n\n");

    fail |= test_flat_dem_uniform_hmax();
    fail |= test_step_dem_refinement();
    fail |= test_gradient_limiting();
    fail |= test_nodata_handling();
    fail |= test_downsample();
    fail |= test_downsample_factor1();
    fail |= test_null_inputs();
    fail |= test_size_monotonicity();

    printf("\n--- Results: %d passed, %d failed ---\n",
           tests_passed, tests_failed);

    return tests_failed > 0 ? 1 : 0;
}
