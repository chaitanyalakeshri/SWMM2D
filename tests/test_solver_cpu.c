/**
 * @file test_solver_cpu.c
 * @brief Unit tests for the 2D SWE solver using the CPU fallback backend.
 *
 * Tests the solver on small hand-built meshes to verify:
 *   1. Lake-at-rest (C-property): flat water surface over variable bed
 *   2. Solver lifecycle: init, time query, destroy
 *   3. Dam break volume conservation
 *
 * These tests use the CPU fallback backend. If gpu_init fails, it is
 * treated as a real failure (exit code 1), since the CPU backend should
 * always be available.
 *
 * Compile:
 *   (via CMake -- see CMakeLists.txt test_solver_cpu target)
 *
 * Returns 0 on success, nonzero on failure.
 */

#include "solver.h"
#include "mesh.h"
#include "gpu.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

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
#define ASSERT_NEAR(a, b, tol, msg) ASSERT(fabsf((a) - (b)) < (tol), msg)

/* ---- Helper: build a 4-triangle mesh on a unit square -------------------
 *
 * 5 vertices:
 *   0: (0, 0, z0)
 *   1: (1, 0, z1)
 *   2: (1, 1, z2)
 *   3: (0, 1, z3)
 *   4: (0.5, 0.5, z4) -- center vertex
 *
 * 4 triangles (CCW):
 *   Cell 0: (0, 1, 4)
 *   Cell 1: (1, 2, 4)
 *   Cell 2: (2, 3, 4)
 *   Cell 3: (3, 0, 4)
 *
 * All boundary edges are set to WALL.
 */
static int build_4tri_mesh(Mesh2D **mesh,
                           float z0, float z1, float z2, float z3, float z4)
{
    int rc, i;

    rc = mesh2d_create(5, 4, mesh);
    if (rc != MESH_OK) return rc;

    /* Vertices */
    (*mesh)->vert_x[0] = 0.0f; (*mesh)->vert_y[0] = 0.0f; (*mesh)->vert_z[0] = z0;
    (*mesh)->vert_x[1] = 1.0f; (*mesh)->vert_y[1] = 0.0f; (*mesh)->vert_z[1] = z1;
    (*mesh)->vert_x[2] = 1.0f; (*mesh)->vert_y[2] = 1.0f; (*mesh)->vert_z[2] = z2;
    (*mesh)->vert_x[3] = 0.0f; (*mesh)->vert_y[3] = 1.0f; (*mesh)->vert_z[3] = z3;
    (*mesh)->vert_x[4] = 0.5f; (*mesh)->vert_y[4] = 0.5f; (*mesh)->vert_z[4] = z4;

    /* Cells (CCW winding) */
    (*mesh)->cell_verts[0]  = 0; (*mesh)->cell_verts[1]  = 1; (*mesh)->cell_verts[2]  = 4;
    (*mesh)->cell_verts[3]  = 1; (*mesh)->cell_verts[4]  = 2; (*mesh)->cell_verts[5]  = 4;
    (*mesh)->cell_verts[6]  = 2; (*mesh)->cell_verts[7]  = 3; (*mesh)->cell_verts[8]  = 4;
    (*mesh)->cell_verts[9]  = 3; (*mesh)->cell_verts[10] = 0; (*mesh)->cell_verts[11] = 4;

    /* Construction pipeline */
    rc = mesh2d_orient_cells(*mesh);
    if (rc != MESH_OK) return rc;

    rc = mesh2d_build_connectivity(*mesh);
    if (rc != MESH_OK) return rc;

    rc = mesh2d_compute_geometry(*mesh);
    if (rc != MESH_OK) return rc;

    /* Mark all boundary edges as WALL */
    for (i = 0; i < (*mesh)->num_edges; i++) {
        if ((*mesh)->edge_cells[i * 2 + 1] == -1)
            (*mesh)->edge_bc[i] = MESH_BC_WALL;
    }

    rc = mesh2d_build_ghost_cells(*mesh);
    if (rc != MESH_OK) return rc;

    rc = mesh2d_validate(*mesh);
    if (rc != MESH_OK) return rc;

    return MESH_OK;
}

/* ---- Test 1: Lake at rest (C-property) ---------------------------------- */

/**
 * The most critical test for a well-balanced scheme.
 *
 * Set up a flat water surface (eta = 2.0) over a variable bed
 * (center vertex raised to z=0.5). Zero initial velocity.
 * After 100 time steps, the water depth should not have changed
 * (within tolerance) and velocities should remain near zero.
 */
static int test_lake_at_rest(GPU_Context *gpu)
{
    Mesh2D *mesh = NULL;
    Solver2D *solver = NULL;
    int rc;
    float tol = 1e-4f;
    float eta = 2.0f;  /* flat water surface elevation */

    /* Build mesh with raised center vertex */
    rc = build_4tri_mesh(&mesh, 0.0f, 0.0f, 0.0f, 0.0f, 0.5f);
    ASSERT_EQ_INT(rc, MESH_OK, "lake: build mesh");

    /* Init solver with default params */
    Solver2D_Params params = solver2d_default_params();
    rc = solver2d_init(mesh, gpu, &params, &solver);
    ASSERT_EQ_INT(rc, SOLVER_OK, "lake: init solver");

    /* Set initial state: h[i] = eta - cell_z[i], hu=0, hv=0 */
    float h0[4];
    for (int i = 0; i < 4; i++) {
        h0[i] = eta - mesh->cell_z[i];
    }

    rc = solver2d_set_state(solver, h0, NULL, NULL);
    ASSERT_EQ_INT(rc, SOLVER_OK, "lake: set initial state");

    /* Run 100 time steps */
    int steps = 0;
    for (int s = 0; s < 100; s++) {
        float dt;
        rc = solver2d_step(solver, &dt);
        ASSERT_EQ_INT(rc, SOLVER_OK, "lake: solver step");
        steps++;
    }
    ASSERT(steps == 100, "lake: completed 100 steps");

    /* Read state back */
    rc = solver2d_read_state(solver);
    ASSERT_EQ_INT(rc, SOLVER_OK, "lake: read state");

    const float *depth = solver2d_get_depth(solver);
    const float *hu    = solver2d_get_hu(solver);
    const float *hv    = solver2d_get_hv(solver);
    ASSERT(depth != NULL, "lake: depth not NULL");
    ASSERT(hu != NULL, "lake: hu not NULL");
    ASSERT(hv != NULL, "lake: hv not NULL");

    /* Verify: depth should be unchanged, velocities near zero */
    for (int i = 0; i < 4; i++) {
        char msg[128];

        sprintf(msg, "lake: cell %d depth preserved (expected %.4f, got %.4f)",
                i, h0[i], depth[i]);
        ASSERT_NEAR(depth[i], h0[i], tol, msg);

        sprintf(msg, "lake: cell %d hu near zero (got %.6f)", i, hu[i]);
        ASSERT_NEAR(hu[i], 0.0f, tol, msg);

        sprintf(msg, "lake: cell %d hv near zero (got %.6f)", i, hv[i]);
        ASSERT_NEAR(hv[i], 0.0f, tol, msg);
    }

    /* Also verify via computed variable: WSE should equal eta everywhere */
    {
        float wse[4];
        rc = solver2d_compute_variable(solver, SOLVER_VAR_WSE, wse);
        ASSERT_EQ_INT(rc, SOLVER_OK, "lake: compute WSE");
        for (int i = 0; i < 4; i++) {
            char msg[128];
            sprintf(msg, "lake: cell %d WSE = eta (expected %.4f, got %.4f)",
                    i, eta, wse[i]);
            ASSERT_NEAR(wse[i], eta, tol, msg);
        }
    }

    solver2d_destroy(&solver);
    ASSERT(solver == NULL, "lake: solver set to NULL after destroy");

    mesh2d_destroy(&mesh);
    return 0;
}

/* ---- Test 2: Solver lifecycle ------------------------------------------- */

static int test_solver_lifecycle(GPU_Context *gpu)
{
    Mesh2D *mesh = NULL;
    Solver2D *solver = NULL;
    int rc;

    /* Build a simple flat mesh */
    rc = build_4tri_mesh(&mesh, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f);
    ASSERT_EQ_INT(rc, MESH_OK, "lifecycle: build mesh");

    /* Init */
    rc = solver2d_init(mesh, gpu, NULL, &solver);
    ASSERT_EQ_INT(rc, SOLVER_OK, "lifecycle: init returns SOLVER_OK");
    ASSERT(solver != NULL, "lifecycle: solver is not NULL");

    /* Time starts at zero */
    double t = solver2d_get_time(solver);
    ASSERT(fabs(t) < 1e-12, "lifecycle: initial time is 0.0");

    /* Destroy */
    solver2d_destroy(&solver);
    ASSERT(solver == NULL, "lifecycle: solver set to NULL");

    /* Double destroy is safe */
    solver2d_destroy(&solver);
    solver2d_destroy(NULL);

    mesh2d_destroy(&mesh);
    return 0;
}

/* ---- Test 3: Dam break (volume conservation) ---------------------------- */

/**
 * Flat bed (all z=0). Left 2 cells start with h=1.0, right 2 cells
 * start near-dry (h=0.001). All boundaries WALL.
 *
 * After 50 steps, total volume (sum of h[i] * area[i]) should be
 * conserved within tolerance.
 */
static int test_dam_break_conservation(GPU_Context *gpu)
{
    Mesh2D *mesh = NULL;
    Solver2D *solver = NULL;
    int rc;

    /* Build flat mesh */
    rc = build_4tri_mesh(&mesh, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f);
    ASSERT_EQ_INT(rc, MESH_OK, "dam: build mesh");

    /* Init solver */
    Solver2D_Params params = solver2d_default_params();
    rc = solver2d_init(mesh, gpu, &params, &solver);
    ASSERT_EQ_INT(rc, SOLVER_OK, "dam: init solver");

    /* Set initial state: cells 0,1 = 1.0, cells 2,3 = 0.001 */
    float h0[4] = { 1.0f, 1.0f, 0.001f, 0.001f };
    rc = solver2d_set_state(solver, h0, NULL, NULL);
    ASSERT_EQ_INT(rc, SOLVER_OK, "dam: set initial state");

    /* Compute initial volume (FP64 for accuracy) */
    double initial_volume = 0.0;
    for (int i = 0; i < 4; i++) {
        initial_volume += (double)h0[i] * (double)mesh->cell_area[i];
    }
    ASSERT(initial_volume > 0.0, "dam: initial volume > 0");

    /* Run 50 steps */
    for (int s = 0; s < 50; s++) {
        float dt;
        rc = solver2d_step(solver, &dt);
        ASSERT_EQ_INT(rc, SOLVER_OK, "dam: solver step");
    }

    /* Read state back */
    rc = solver2d_read_state(solver);
    ASSERT_EQ_INT(rc, SOLVER_OK, "dam: read state");

    const float *depth = solver2d_get_depth(solver);
    ASSERT(depth != NULL, "dam: depth not NULL");

    /* Compute final volume (FP64) */
    double final_volume = 0.0;
    for (int i = 0; i < 4; i++) {
        final_volume += (double)depth[i] * (double)mesh->cell_area[i];
    }

    /* Check conservation: relative error < 1e-3 */
    double rel_error = fabs(final_volume - initial_volume) / initial_volume;
    {
        char msg[256];
        sprintf(msg, "dam: volume conservation (initial=%.6f, final=%.6f, "
                "rel_err=%.2e)", initial_volume, final_volume, rel_error);
        ASSERT(rel_error < 1e-3, msg);
    }

    /* Verify that water has moved: depths should not all be the same
     * as initial condition (some redistribution must have occurred) */
    {
        int changed = 0;
        for (int i = 0; i < 4; i++) {
            if (fabsf(depth[i] - h0[i]) > 1e-6f)
                changed = 1;
        }
        ASSERT(changed, "dam: water has redistributed");
    }

    /* Verify all depths are non-negative */
    for (int i = 0; i < 4; i++) {
        char msg[128];
        sprintf(msg, "dam: cell %d depth >= 0 (got %.6f)", i, depth[i]);
        ASSERT(depth[i] >= -1e-6f, msg);
    }

    /* Verify simulation time has advanced */
    {
        double t = solver2d_get_time(solver);
        ASSERT(t > 0.0, "dam: simulation time has advanced");
    }

    solver2d_destroy(&solver);
    mesh2d_destroy(&mesh);
    return 0;
}

/* ---- Main --------------------------------------------------------------- */

int main(void)
{
    GPU_Context *gpu = NULL;

    printf("Running CPU solver unit tests...\n\n");

    /* CPU backend's gpu_init should always succeed */
    if (gpu_init(&gpu) != GPU_OK) {
        fprintf(stderr, "ERROR: gpu_init failed for CPU backend\n");
        return 1;
    }

    printf("CPU device: %s\n\n", gpu_device_name(gpu));

    int fail = 0;

    fail |= test_lake_at_rest(gpu);
    fail |= test_solver_lifecycle(gpu);
    fail |= test_dam_break_conservation(gpu);

    gpu_shutdown(gpu);

    printf("\n--- Results: %d passed, %d failed ---\n",
           tests_passed, tests_failed);

    return tests_failed > 0 ? 1 : 0;
}
