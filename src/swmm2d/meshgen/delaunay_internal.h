/*  delaunay_internal.h -- Internal header for Delaunay triangulation engine
 *
 *  Shared between delaunay_core.c (algorithms) and meshgen_delaunay.c
 *  (Ruppert's refinement, Mesh2D conversion).  Not part of the public API.
 *
 *  SPDX-License-Identifier: MIT
 */

#ifndef SWMM2D_DELAUNAY_INTERNAL_H
#define SWMM2D_DELAUNAY_INTERNAL_H

#ifdef SWMM2D_MESH_GENERATION

#include <stddef.h>

/* ------------------------------------------------------------------ */
/*  Error codes (match meshgen_delaunay.h)                            */
/* ------------------------------------------------------------------ */

#define DT_OK             0
#define DT_ERR_ALLOC     -4
#define DT_ERR_TOPOLOGY  -5
#define DT_ERR_LOCATE    -10   /* point location failed              */
#define DT_ERR_COINCIDENT -11  /* inserted point coincides with existing */

/* ------------------------------------------------------------------ */
/*  Constants                                                         */
/* ------------------------------------------------------------------ */

/* Static cavity / work-stack size before dynamic fallback */
#define DT_STACK_STATIC   256

/* Sentinel values stored in tri_adj */
#define DT_ADJ_BOUNDARY   (-1)   /* edge is on the convex hull / boundary */

/* Super-triangle vertex indices (always 0, 1, 2) */
#define DT_SUPER_V0  0
#define DT_SUPER_V1  1
#define DT_SUPER_V2  2
#define DT_NUM_SUPER 3

/* ------------------------------------------------------------------ */
/*  Triangulation data structure (Section 4.1 of design doc)          */
/* ------------------------------------------------------------------ */

typedef struct {
    /* ----- Vertices (FP64 for predicate accuracy) ----- */
    int      num_verts;
    int      cap_verts;
    double  *vx;                /* [cap_verts]   x-coordinates         */
    double  *vy;                /* [cap_verts]   y-coordinates         */

    /* ----- Triangles -- SoA layout ----- */
    int      num_tris;          /* total allocated slots (incl. dead)  */
    int      cap_tris;
    int     *tri_verts;         /* [cap_tris * 3]  vertex indices, CCW */
    int     *tri_adj;           /* [cap_tris * 3]  neighbor opposite
                                   vertex k: tri_adj[t*3+k]
                                   -1 = boundary edge                  */
    int     *tri_constrained;   /* [cap_tris * 3]  1 if edge opposite
                                   vertex k is a constrained segment   */
    int     *tri_alive;         /* [cap_tris]  1 = live, 0 = deleted   */

    /* ----- Vertex-to-triangle map (for O(1) fan start) ----- */
    int     *vert_tri;          /* [cap_verts]  any live triangle that
                                   contains this vertex                */

    /* ----- Free list for deleted triangles ----- */
    int      free_head;         /* first free triangle index, -1=none
                                   When deleted, tri_adj[t*3+0] stores
                                   next-free index.                    */

    /* ----- Point location hint ----- */
    int      last_tri;          /* last triangle found -- walk start   */

    /* ----- Coordinate shift (large UTM coords) ----- */
    double   shift_x;
    double   shift_y;

    /* ----- Merge tolerance for coincident points ----- */
    double   merge_tol;

    /* ----- Constrained segment list (for O(S) encroachment check) ----- */
    int     *seg_pairs;         /* [cap_segs * 2]: vertex pairs (va, vb) */
    int      num_segs;
    int      cap_segs;

    /* ----- Segment spatial index (uniform grid for O(1) encroachment) ----- */
    int     *seg_grid;          /* [seg_grid_nx * seg_grid_ny]: head of linked
                                   list of segment indices per cell (-1=empty) */
    int     *seg_grid_next;     /* [cap_segs]: next segment index in same cell,
                                   -1 = end of list                            */
    int      seg_grid_nx;       /* Grid dimensions (0 = index not initialised) */
    int      seg_grid_ny;
    double   seg_grid_x0;       /* Grid origin (in shifted coordinates)        */
    double   seg_grid_y0;
    double   seg_grid_dx;       /* Cell size                                   */
    double   seg_grid_dy;

} Triangulation;

/* ------------------------------------------------------------------ */
/*  Boundary edge descriptor (used during cavity retriangulation)     */
/* ------------------------------------------------------------------ */

typedef struct {
    int v_start;        /* first vertex of edge (CCW around cavity)    */
    int v_end;          /* second vertex of edge                       */
    int outer_tri;      /* triangle outside cavity sharing this edge
                           (-1 if convex-hull boundary)                */
    int outer_adj_idx;  /* local edge index in outer_tri pointing into
                           the cavity                                  */
    int constrained;    /* 1 if this boundary edge is constrained      */
} DT_CavityEdge;

/* ------------------------------------------------------------------ */
/*  Lifecycle                                                         */
/* ------------------------------------------------------------------ */

/*  Create a triangulation pre-sized for est_verts vertices and
 *  est_tris triangles.  Initialises the super-triangle from the given
 *  bounding box [xmin,xmax] x [ymin,ymax].  Calls exactinit().
 *  Returns NULL on allocation failure.                                */
Triangulation *dt_create(int est_verts, int est_tris,
                         double xmin, double ymin,
                         double xmax, double ymax);

/*  Free all memory associated with T.  Safe to call with NULL.       */
void dt_destroy(Triangulation *T);

/* ------------------------------------------------------------------ */
/*  Vertex insertion (Bowyer-Watson)                                   */
/* ------------------------------------------------------------------ */

/*  Insert a vertex at (x,y) into the triangulation.
 *
 *  Returns:
 *    >= 0  the index of the newly inserted (or existing) vertex
 *    DT_ERR_ALLOC   allocation failure
 *    DT_ERR_LOCATE  point location failed (should not happen)
 *
 *  If the point is within merge_tol of an existing vertex, returns
 *  that vertex index without inserting (DT_ERR_COINCIDENT is NOT
 *  returned -- the existing index is returned directly).              */
int dt_insert_vertex(Triangulation *T, double x, double y);

/*  Extended insertion: same as dt_insert_vertex but also returns the
 *  fan triangle indices created during Bowyer-Watson retriangulation.
 *
 *  out_fan     -- caller-supplied buffer for fan triangle indices
 *                 (may be NULL to skip fan output)
 *  out_fan_count -- receives the number of fan triangles written
 *                   (may be NULL if out_fan is NULL)
 *  fan_cap     -- capacity of out_fan buffer
 *
 *  If the fan has more triangles than fan_cap, only fan_cap are
 *  written and *out_fan_count is set to the actual count (caller
 *  can detect truncation by comparing *out_fan_count > fan_cap).   */
int dt_insert_vertex_ex(Triangulation *T, double x, double y,
                        int *out_fan, int *out_fan_count, int fan_cap);

/*  Pre-located insertion: same as dt_insert_vertex_ex but skips the
 *  O(V) coincident check and O(walk) point location.  Caller provides
 *  the containing triangle (loc_tri) and on_edge flag from a prior
 *  dt_locate_triangle call.
 *
 *  loc_tri  -- triangle containing (x,y)
 *  on_edge  -- -1 if strictly inside, 0/1/2 if on that edge           */
int dt_insert_vertex_at(Triangulation *T, double x, double y,
                        int loc_tri, int on_edge,
                        int *out_fan, int *out_fan_count, int fan_cap);

/* ------------------------------------------------------------------ */
/*  Constrained segment list helpers                                   */
/* ------------------------------------------------------------------ */

/*  Append segment (va, vb) to T->seg_pairs.  Returns 0 on success,
 *  -1 on allocation failure.                                          */
int dt_add_segment(Triangulation *T, int va, int vb);

/*  Remove segment (va, vb) from T->seg_pairs.  O(1) via swap-with-last.
 *  Returns 0 if found and removed, -1 if not found.                   */
int dt_remove_segment(Triangulation *T, int va, int vb);

/* ----- Segment spatial index lifecycle ----- */

/*  Build a uniform grid spatial index over all current segments.
 *  xmin/ymin/xmax/ymax are the domain bounds (shifted coords).
 *  cell_size sets the grid cell edge length (recommend 2 * h_max).
 *  Returns 0 on success, -1 on allocation failure.                    */
int dt_seg_grid_init(Triangulation *T,
                     double xmin, double ymin,
                     double xmax, double ymax,
                     double cell_size);

/*  Insert segment at index seg_idx into the spatial index.
 *  Called automatically by dt_add_segment() when the grid is active.  */
void dt_seg_grid_insert(Triangulation *T, int seg_idx);

/*  Remove segment at index seg_idx from the spatial index.
 *  Called automatically by dt_remove_segment() when the grid is active.
 *  Uses linear scan of the cell's linked list (short list, O(k)).      */
void dt_seg_grid_remove(Triangulation *T, int seg_idx);

/*  Free segment grid memory and zero the grid fields.                  */
void dt_seg_grid_destroy(Triangulation *T);

/* ------------------------------------------------------------------ */
/*  Point location (Lawson's oriented walk)                           */
/* ------------------------------------------------------------------ */

/*  Locate the triangle containing point (px,py).
 *
 *  start  -- triangle to start walking from (use T->last_tri)
 *  on_edge -- output: -1 if strictly inside, 0/1/2 = edge index
 *             if the point lies on that edge.  May be NULL.
 *
 *  Returns triangle index, or -1 on failure.                         */
int dt_locate_triangle(const Triangulation *T, double px, double py,
                       int start, int *on_edge);

/* ------------------------------------------------------------------ */
/*  Constrained Delaunay -- Sloan's edge-flip recovery                */
/* ------------------------------------------------------------------ */

/*  Recover the constrained edge (va, vb).
 *
 *  If the edge already exists, it is simply marked constrained.
 *  If a vertex lies exactly on segment (va,vb), the segment is
 *  split into sub-segments at that vertex and each is recovered
 *  recursively.
 *
 *  Returns DT_OK on success, or a negative error code.               */
int dt_recover_constraint(Triangulation *T, int va, int vb);

/* ------------------------------------------------------------------ */
/*  Domain classification / exterior + hole removal                   */
/* ------------------------------------------------------------------ */

/*  Remove all exterior triangles (flood fill from super-triangle
 *  vertices, stopping at constrained edges) and all hole-interior
 *  triangles.
 *
 *  hole_seed_x/y  -- seed point coordinates inside each hole polygon
 *  num_holes      -- number of hole polygons (0 = no holes)
 *
 *  Returns DT_OK, or DT_ERR_LOCATE if a hole seed does not land
 *  inside any triangle.                                              */
int dt_remove_exterior(Triangulation *T,
                       const double *hole_seed_x,
                       const double *hole_seed_y,
                       int num_holes);

/* ------------------------------------------------------------------ */
/*  Validation (debug builds)                                         */
/* ------------------------------------------------------------------ */

/*  Full topology validation.  Returns DT_OK (0) if valid, or
 *  DT_ERR_TOPOLOGY.  Checks:
 *    1. All live triangles are CCW
 *    2. Neighbor pointers are symmetric
 *    3. Shared edges have matching vertices
 *    4. Delaunay property on non-constrained edges
 *    5. vert_tri map consistency
 *  Expensive -- O(num_tris^2) for the Delaunay check.                */
int dt_validate(const Triangulation *T);

/* ------------------------------------------------------------------ */
/*  Helpers -- also used by meshgen_delaunay.c (Refinement team)      */
/* ------------------------------------------------------------------ */

/*  Allocate a triangle slot (from free list or array growth).
 *  Returns triangle index, or -1 on allocation failure.              */
int dt_alloc_tri(Triangulation *T);

/*  Delete triangle t and add to free list.                           */
void dt_delete_tri(Triangulation *T, int t);

/*  Ensure vertex arrays have room for at least one more vertex.
 *  Returns 0 on success, -1 on allocation failure.                   */
int dt_ensure_vert_capacity(Triangulation *T);

/*  Ensure triangle arrays have room for at least one more triangle.
 *  Returns 0 on success, -1 on allocation failure.                   */
int dt_ensure_tri_capacity(Triangulation *T);

/*  Flip the shared edge between tri t1 (edge k1) and its neighbor.
 *  The quadrilateral MUST be convex (caller is responsible for check).
 *  Does NOT flip constrained edges -- caller must check.             */
void dt_flip_edge(Triangulation *T, int t1, int k1);

/*  Find which local edge index (0,1,2) in triangle 'adj' points
 *  back to triangle 'tri'.  Returns -1 if not adjacent.              */
int dt_find_adj_index(const Triangulation *T, int adj, int tri);

/*  Test if two open segments (a,b) and (c,d) properly intersect.
 *  Returns 1 if they cross, 0 otherwise.  Uses exact orient2d.       */
int dt_segments_intersect(const Triangulation *T,
                          int va, int vb, int vc, int vd);

/*  Check whether edge (va,vb) exists in the triangulation.
 *  If found, sets *out_tri and *out_edge to the triangle and local
 *  edge index.  Returns 1 if found, 0 otherwise.                    */
int dt_find_edge(const Triangulation *T, int va, int vb,
                 int *out_tri, int *out_edge);

/*  Mark edge k of triangle t (and the matching edge of the neighbor)
 *  as constrained.                                                   */
void dt_mark_constrained(Triangulation *T, int t, int k);

/*  Test whether vertex v is a super-triangle vertex (index < 3).     */
static inline int dt_is_super(int v) { return v < DT_NUM_SUPER; }

#endif /* SWMM2D_MESH_GENERATION */
#endif /* SWMM2D_DELAUNAY_INTERNAL_H */
