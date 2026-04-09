/**
 * @file spatial_map.c
 * @brief Grid-accelerated point-in-triangle spatial index.
 */

#include "spatial_map.h"
#include <stdlib.h>
#include <math.h>

/* ---- Internal types ----------------------------------------------------- */

/** Linked list node for cell indices in a grid bucket. */
typedef struct CellNode_S {
    int cell_index;
    struct CellNode_S *next;
} CellNode;

struct SpatialMap_S {
    const Mesh2D *mesh;

    /* Grid dimensions */
    double x_min, y_min, x_max, y_max;
    double dx, dy;              /* grid cell size */
    int    nx, ny;              /* grid dimensions */

    /* Grid buckets: array of linked lists [nx * ny] */
    CellNode **buckets;
};

/* ---- Helpers ------------------------------------------------------------ */

static double dmin3(double a, double b, double c)
{
    double m = (a < b) ? a : b;
    return (m < c) ? m : c;
}

static double dmax3(double a, double b, double c)
{
    double m = (a > b) ? a : b;
    return (m > c) ? m : c;
}

/** Clamp integer to [lo, hi]. */
static int iclamp(int v, int lo, int hi)
{
    if (v < lo) return lo;
    if (v > hi) return hi;
    return v;
}

/**
 * Point-in-triangle test using barycentric coordinates.
 * Returns 1 if point (px,py) is inside triangle (x0,y0)-(x1,y1)-(x2,y2).
 */
static int point_in_triangle(
    double px, double py,
    double x0, double y0,
    double x1, double y1,
    double x2, double y2)
{
    double denom = (y1 - y2) * (x0 - x2) + (x2 - x1) * (y0 - y2);
    if (fabs(denom) < 1e-30) return 0;  /* degenerate triangle */

    double a = ((y1 - y2) * (px - x2) + (x2 - x1) * (py - y2)) / denom;
    double b = ((y2 - y0) * (px - x2) + (x0 - x2) * (py - y2)) / denom;
    double c = 1.0 - a - b;

    /* Include points on edges with tolerance suitable for float-precision coords */
    return (a >= -1e-6 && b >= -1e-6 && c >= -1e-6);
}

/* ---- Public API --------------------------------------------------------- */

int spatial_map_build(const Mesh2D *mesh, SpatialMap **out)
{
    SpatialMap *map;
    int i, gx, gy, gi;
    int ix0, ix1, iy0, iy1;
    double tx_min, tx_max, ty_min, ty_max;
    int target_cells_per_bucket;
    int v0, v1, v2;

    if (!mesh || !out) return SPATIAL_MAP_ERR_NULL;
    if (mesh->num_cells <= 0) return SPATIAL_MAP_ERR_EMPTY;

    map = (SpatialMap *)calloc(1, sizeof(SpatialMap));
    if (!map) return SPATIAL_MAP_ERR_ALLOC;
    map->mesh = mesh;

    /* Compute bounding box from cell centroids (faster than all vertices) */
    map->x_min = map->x_max = mesh->cell_cx[0];
    map->y_min = map->y_max = mesh->cell_cy[0];
    for (i = 0; i < mesh->num_cells; i++) {
        /* Use vertex coordinates for accurate bounding box */
        v0 = mesh->cell_verts[i * 3];
        v1 = mesh->cell_verts[i * 3 + 1];
        v2 = mesh->cell_verts[i * 3 + 2];
        tx_min = dmin3(mesh->vert_x[v0], mesh->vert_x[v1], mesh->vert_x[v2]);
        tx_max = dmax3(mesh->vert_x[v0], mesh->vert_x[v1], mesh->vert_x[v2]);
        ty_min = dmin3(mesh->vert_y[v0], mesh->vert_y[v1], mesh->vert_y[v2]);
        ty_max = dmax3(mesh->vert_y[v0], mesh->vert_y[v1], mesh->vert_y[v2]);
        if (tx_min < map->x_min) map->x_min = tx_min;
        if (tx_max > map->x_max) map->x_max = tx_max;
        if (ty_min < map->y_min) map->y_min = ty_min;
        if (ty_max > map->y_max) map->y_max = ty_max;
    }

    /* Add small padding */
    map->x_min -= 1.0;
    map->y_min -= 1.0;
    map->x_max += 1.0;
    map->y_max += 1.0;

    /* Choose grid size: aim for ~10 cells per bucket */
    target_cells_per_bucket = 10;
    {
        double total_area = (map->x_max - map->x_min) * (map->y_max - map->y_min);
        double cell_size = sqrt(total_area * target_cells_per_bucket / mesh->num_cells);
        if (cell_size < 1e-6) cell_size = 1.0;
        map->nx = (int)ceil((map->x_max - map->x_min) / cell_size);
        map->ny = (int)ceil((map->y_max - map->y_min) / cell_size);
        if (map->nx < 1) map->nx = 1;
        if (map->ny < 1) map->ny = 1;
        if (map->nx > 1000) map->nx = 1000;
        if (map->ny > 1000) map->ny = 1000;
        map->dx = (map->x_max - map->x_min) / map->nx;
        map->dy = (map->y_max - map->y_min) / map->ny;
    }

    /* Allocate grid buckets */
    map->buckets = (CellNode **)calloc((size_t)map->nx * map->ny, sizeof(CellNode *));
    if (!map->buckets) {
        free(map);
        return SPATIAL_MAP_ERR_ALLOC;
    }

    /* Insert each triangle into all grid cells its bounding box overlaps */
    for (i = 0; i < mesh->num_cells; i++) {
        v0 = mesh->cell_verts[i * 3];
        v1 = mesh->cell_verts[i * 3 + 1];
        v2 = mesh->cell_verts[i * 3 + 2];

        tx_min = dmin3(mesh->vert_x[v0], mesh->vert_x[v1], mesh->vert_x[v2]);
        tx_max = dmax3(mesh->vert_x[v0], mesh->vert_x[v1], mesh->vert_x[v2]);
        ty_min = dmin3(mesh->vert_y[v0], mesh->vert_y[v1], mesh->vert_y[v2]);
        ty_max = dmax3(mesh->vert_y[v0], mesh->vert_y[v1], mesh->vert_y[v2]);

        ix0 = iclamp((int)((tx_min - map->x_min) / map->dx), 0, map->nx - 1);
        ix1 = iclamp((int)((tx_max - map->x_min) / map->dx), 0, map->nx - 1);
        iy0 = iclamp((int)((ty_min - map->y_min) / map->dy), 0, map->ny - 1);
        iy1 = iclamp((int)((ty_max - map->y_min) / map->dy), 0, map->ny - 1);

        for (gy = iy0; gy <= iy1; gy++) {
            for (gx = ix0; gx <= ix1; gx++) {
                CellNode *node = (CellNode *)malloc(sizeof(CellNode));
                if (!node) {
                    spatial_map_destroy(&map);
                    return SPATIAL_MAP_ERR_ALLOC;
                }
                gi = gy * map->nx + gx;
                node->cell_index = i;
                node->next = map->buckets[gi];
                map->buckets[gi] = node;
            }
        }
    }

    *out = map;
    return SPATIAL_MAP_OK;
}

int spatial_map_find_cell(const SpatialMap *map, double x, double y)
{
    int gx, gy, gi;
    CellNode *node;
    const Mesh2D *mesh;

    if (!map) return -1;
    mesh = map->mesh;

    /* Find grid cell */
    gx = (int)((x - map->x_min) / map->dx);
    gy = (int)((y - map->y_min) / map->dy);
    if (gx < 0 || gx >= map->nx || gy < 0 || gy >= map->ny)
        return -1;

    gi = gy * map->nx + gx;

    /* Search candidates in this grid cell */
    for (node = map->buckets[gi]; node; node = node->next) {
        int ci = node->cell_index;
        int v0 = mesh->cell_verts[ci * 3];
        int v1 = mesh->cell_verts[ci * 3 + 1];
        int v2 = mesh->cell_verts[ci * 3 + 2];

        if (point_in_triangle(x, y,
                (double)mesh->vert_x[v0], (double)mesh->vert_y[v0],
                (double)mesh->vert_x[v1], (double)mesh->vert_y[v1],
                (double)mesh->vert_x[v2], (double)mesh->vert_y[v2]))
        {
            return ci;
        }
    }

    return -1;
}

void spatial_map_destroy(SpatialMap **map)
{
    int i, n;
    SpatialMap *m;

    if (!map || !*map) return;
    m = *map;

    if (m->buckets) {
        n = m->nx * m->ny;
        for (i = 0; i < n; i++) {
            CellNode *node = m->buckets[i];
            while (node) {
                CellNode *next = node->next;
                free(node);
                node = next;
            }
        }
        free(m->buckets);
    }

    free(m);
    *map = NULL;
}
