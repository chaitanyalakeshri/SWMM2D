/**
 * @file test_spatial_map.c
 * @brief Unit tests for coupling/spatial_map module.
 *
 * Tests point-in-triangle lookup, grid acceleration, and edge cases.
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "spatial_map.h"
#include "mesh.h"

static int tests_run = 0;
static int tests_passed = 0;

#define ASSERT_EQ(a, b, msg) do { \
    tests_run++; \
    if ((a) == (b)) { tests_passed++; } \
    else { printf("  FAIL: %s: expected %d, got %d\n", msg, (int)(b), (int)(a)); } \
} while(0)

#define ASSERT_NEQ(a, b, msg) do { \
    tests_run++; \
    if ((a) != (b)) { tests_passed++; } \
    else { printf("  FAIL: %s: values should differ\n", msg); } \
} while(0)

/**
 * Create a simple 2-triangle mesh:
 *
 *   v2 (0,10)----v3 (10,10)
 *     |  \  cell1  |
 *     |   \        |
 *     | cell0 \    |
 *   v0 (0,0)----v1 (10,0)
 *
 * cell0: v0, v1, v2 (lower-left triangle)
 * cell1: v1, v3, v2 (upper-right triangle)
 */
static Mesh2D *create_test_mesh(void)
{
    Mesh2D *mesh = NULL;
    int rc;

    rc = mesh2d_create(4, 2, &mesh);
    if (rc != MESH_OK) return NULL;

    /* Vertices */
    mesh->vert_x[0] = 0.0f;  mesh->vert_y[0] = 0.0f;  mesh->vert_z[0] = 0.0f;
    mesh->vert_x[1] = 10.0f; mesh->vert_y[1] = 0.0f;  mesh->vert_z[1] = 0.0f;
    mesh->vert_x[2] = 0.0f;  mesh->vert_y[2] = 10.0f; mesh->vert_z[2] = 0.0f;
    mesh->vert_x[3] = 10.0f; mesh->vert_y[3] = 10.0f; mesh->vert_z[3] = 0.0f;

    /* Cell vertex indices */
    mesh->cell_verts[0] = 0; mesh->cell_verts[1] = 1; mesh->cell_verts[2] = 2;
    mesh->cell_verts[3] = 1; mesh->cell_verts[4] = 3; mesh->cell_verts[5] = 2;

    /* Build mesh topology */
    mesh2d_orient_cells(mesh);
    mesh2d_build_connectivity(mesh);
    mesh2d_compute_geometry(mesh);

    return mesh;
}

/* ---- Test: basic point lookup ------------------------------------------- */

static void test_basic_lookup(void)
{
    Mesh2D *mesh;
    SpatialMap *map = NULL;
    int rc, cell;

    printf("test_basic_lookup...\n");

    mesh = create_test_mesh();
    ASSERT_NEQ((size_t)mesh, (size_t)0, "mesh created");
    if (!mesh) return;

    rc = spatial_map_build(mesh, &map);
    ASSERT_EQ(rc, SPATIAL_MAP_OK, "spatial map built");

    /* Point clearly inside cell 0 (lower-left triangle) */
    cell = spatial_map_find_cell(map, 2.0, 2.0);
    ASSERT_EQ(cell, 0, "point (2,2) in cell 0");

    /* Point clearly inside cell 1 (upper-right triangle) */
    cell = spatial_map_find_cell(map, 8.0, 8.0);
    ASSERT_EQ(cell, 1, "point (8,8) in cell 1");

    /* Point outside mesh */
    cell = spatial_map_find_cell(map, -1.0, -1.0);
    ASSERT_EQ(cell, -1, "point (-1,-1) outside mesh");

    cell = spatial_map_find_cell(map, 15.0, 5.0);
    ASSERT_EQ(cell, -1, "point (15,5) outside mesh");

    spatial_map_destroy(&map);
    mesh2d_destroy(&mesh);
}

/* ---- Test: points on edges/vertices ------------------------------------- */

static void test_edge_cases(void)
{
    Mesh2D *mesh;
    SpatialMap *map = NULL;
    int cell;

    printf("test_edge_cases...\n");

    mesh = create_test_mesh();
    if (!mesh) return;
    spatial_map_build(mesh, &map);

    /* Point on vertex (0,0) — should be found in one of the cells */
    cell = spatial_map_find_cell(map, 0.0, 0.0);
    ASSERT_NEQ(cell, -1, "vertex (0,0) found");

    /* Point on shared diagonal edge — should be in some cell */
    cell = spatial_map_find_cell(map, 5.0, 5.0);
    ASSERT_NEQ(cell, -1, "diagonal midpoint found");

    /* Point on bottom edge */
    cell = spatial_map_find_cell(map, 5.0, 0.0);
    ASSERT_NEQ(cell, -1, "bottom edge found");

    spatial_map_destroy(&map);
    mesh2d_destroy(&mesh);
}

/* ---- Test: centroid lookup ---------------------------------------------- */

static void test_centroid_lookup(void)
{
    Mesh2D *mesh;
    SpatialMap *map = NULL;
    int cell;

    printf("test_centroid_lookup...\n");

    mesh = create_test_mesh();
    if (!mesh) return;
    spatial_map_build(mesh, &map);

    /* Centroid of cell 0: (0+10+0)/3, (0+0+10)/3 = (3.33, 3.33) */
    cell = spatial_map_find_cell(map, 3.333, 3.333);
    ASSERT_EQ(cell, 0, "centroid of cell 0");

    /* Centroid of cell 1: (10+10+0)/3, (0+10+10)/3 = (6.67, 6.67) */
    cell = spatial_map_find_cell(map, 6.667, 6.667);
    ASSERT_EQ(cell, 1, "centroid of cell 1");

    spatial_map_destroy(&map);
    mesh2d_destroy(&mesh);
}

/* ---- Test: NULL / error handling ---------------------------------------- */

static void test_null_handling(void)
{
    int rc, cell;

    printf("test_null_handling...\n");

    rc = spatial_map_build(NULL, NULL);
    ASSERT_EQ(rc, SPATIAL_MAP_ERR_NULL, "NULL mesh -> error");

    cell = spatial_map_find_cell(NULL, 0.0, 0.0);
    ASSERT_EQ(cell, -1, "NULL map -> -1");

    /* Destroy NULL should not crash */
    {
        SpatialMap *map = NULL;
        spatial_map_destroy(&map);
        spatial_map_destroy(NULL);
        tests_run++;
        tests_passed++;
    }
}

/* ---- Main --------------------------------------------------------------- */

int main(void)
{
    printf("\n=== test_spatial_map ===\n\n");

    test_basic_lookup();
    test_edge_cases();
    test_centroid_lookup();
    test_null_handling();

    printf("\n%d / %d tests passed.\n\n", tests_passed, tests_run);
    return (tests_passed == tests_run) ? 0 : 1;
}
