/*  delaunay_core.c -- Core Delaunay triangulation algorithms
 *
 *  Implements:
 *    - Bowyer-Watson incremental point insertion
 *    - Lawson's oriented walk for point location
 *    - Sloan's edge-flip CDT constraint recovery
 *    - Flood-fill domain classification (exterior + hole removal)
 *    - Topology validation
 *
 *  All coordinates are FP64 during meshing.  Exact predicates
 *  (orient2d, incircle) are used for every topological decision.
 *
 *  SPDX-License-Identifier: MIT
 */

#ifdef SWMM2D_MESH_GENERATION

#include "delaunay_internal.h"
#include "predicates.h"

#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ================================================================== */
/*  Internal helpers -- not exposed in the header                     */
/* ================================================================== */

/*  Grow a capacity value by 1.5x (amortised O(1) per insertion).    */
static int grow_cap(int cap)
{
    int nc = cap + cap / 2;
    if (nc < cap + 64) nc = cap + 64;
    return nc;
}

/* ------------------------------------------------------------------ */
/*  Triangle allocation / deletion                                    */
/* ------------------------------------------------------------------ */

int dt_ensure_vert_capacity(Triangulation *T)
{
    if (T->num_verts < T->cap_verts) return 0;

    int new_cap = grow_cap(T->cap_verts);
    double *nvx = (double *)realloc(T->vx, (size_t)new_cap * sizeof(double));
    double *nvy = (double *)realloc(T->vy, (size_t)new_cap * sizeof(double));
    int    *nvt = (int *)   realloc(T->vert_tri, (size_t)new_cap * sizeof(int));
    if (!nvx || !nvy || !nvt) {
        /* At least one realloc failed -- old pointers still valid if
         * their individual realloc succeeded, but we must not leave
         * the struct in an inconsistent state. */
        if (nvx) T->vx = nvx;
        if (nvy) T->vy = nvy;
        if (nvt) T->vert_tri = nvt;
        return -1;
    }
    T->vx       = nvx;
    T->vy       = nvy;
    T->vert_tri = nvt;
    /* Zero-initialise new vert_tri entries */
    memset(T->vert_tri + T->cap_verts, 0,
           (size_t)(new_cap - T->cap_verts) * sizeof(int));
    T->cap_verts = new_cap;
    return 0;
}

int dt_ensure_tri_capacity(Triangulation *T)
{
    if (T->num_tris < T->cap_tris) return 0;

    int new_cap = grow_cap(T->cap_tris);
    int *nv  = (int *)realloc(T->tri_verts,
                               (size_t)new_cap * 3 * sizeof(int));
    int *na  = (int *)realloc(T->tri_adj,
                               (size_t)new_cap * 3 * sizeof(int));
    int *nc  = (int *)realloc(T->tri_constrained,
                               (size_t)new_cap * 3 * sizeof(int));
    int *nal = (int *)realloc(T->tri_alive,
                               (size_t)new_cap * sizeof(int));
    if (!nv || !na || !nc || !nal) {
        if (nv)  T->tri_verts       = nv;
        if (na)  T->tri_adj         = na;
        if (nc)  T->tri_constrained = nc;
        if (nal) T->tri_alive       = nal;
        return -1;
    }
    T->tri_verts       = nv;
    T->tri_adj         = na;
    T->tri_constrained = nc;
    T->tri_alive       = nal;
    /* Zero-initialise new slots */
    memset(T->tri_constrained + T->cap_tris * 3, 0,
           (size_t)(new_cap - T->cap_tris) * 3 * sizeof(int));
    memset(T->tri_alive + T->cap_tris, 0,
           (size_t)(new_cap - T->cap_tris) * sizeof(int));
    T->cap_tris = new_cap;
    return 0;
}

int dt_alloc_tri(Triangulation *T)
{
    /* Try free list first */
    if (T->free_head >= 0) {
        int t = T->free_head;
        T->free_head = T->tri_adj[t * 3 + 0];  /* next-free stored here */
        T->tri_alive[t] = 1;
        T->tri_constrained[t * 3 + 0] = 0;
        T->tri_constrained[t * 3 + 1] = 0;
        T->tri_constrained[t * 3 + 2] = 0;
        return t;
    }
    /* Grow array if needed */
    if (dt_ensure_tri_capacity(T) != 0) return -1;
    int t = T->num_tris++;
    T->tri_alive[t] = 1;
    T->tri_constrained[t * 3 + 0] = 0;
    T->tri_constrained[t * 3 + 1] = 0;
    T->tri_constrained[t * 3 + 2] = 0;
    return t;
}

void dt_delete_tri(Triangulation *T, int t)
{
    T->tri_alive[t] = 0;
    T->tri_verts[t * 3 + 0] = -1;
    T->tri_verts[t * 3 + 1] = -1;
    T->tri_verts[t * 3 + 2] = -1;
    /* Push onto free list via tri_adj[t*3+0] */
    T->tri_adj[t * 3 + 0] = T->free_head;
    T->tri_adj[t * 3 + 1] = -1;
    T->tri_adj[t * 3 + 2] = -1;
    T->tri_constrained[t * 3 + 0] = 0;
    T->tri_constrained[t * 3 + 1] = 0;
    T->tri_constrained[t * 3 + 2] = 0;
    T->free_head = t;
}

/* ------------------------------------------------------------------ */
/*  Adjacency helpers                                                 */
/* ------------------------------------------------------------------ */

int dt_find_adj_index(const Triangulation *T, int adj, int tri)
{
    if (T->tri_adj[adj * 3 + 0] == tri) return 0;
    if (T->tri_adj[adj * 3 + 1] == tri) return 1;
    if (T->tri_adj[adj * 3 + 2] == tri) return 2;
    return -1;
}

/* Find which local vertex index (0,1,2) in triangle t holds vertex v */
static int find_vert_index(const Triangulation *T, int t, int v)
{
    if (T->tri_verts[t * 3 + 0] == v) return 0;
    if (T->tri_verts[t * 3 + 1] == v) return 1;
    if (T->tri_verts[t * 3 + 2] == v) return 2;
    return -1;
}

/* ------------------------------------------------------------------ */
/*  Edge flip                                                         */
/* ------------------------------------------------------------------ */

/*
 * Edge flip between t1 (edge k1) and its neighbor t2.
 *
 * Before flip:
 *   t1 = (A, B, C) with the shared edge opposite vertex at local
 *        index (k1+2)%3, i.e. edge connects verts at k1 and (k1+1)%3.
 *
 * Neighbor convention: tri_adj[t*3+k] = neighbor opposite vertex k.
 *   Edge opposite vertex k connects tri_verts[t*3+(k+1)%3] to
 *   tri_verts[t*3+(k+2)%3].
 *
 * So for t1, the shared edge is opposite vertex k1, connecting:
 *   B = tri_verts[t1*3 + (k1+1)%3]
 *   C = tri_verts[t1*3 + (k1+2)%3]
 * And A = tri_verts[t1*3 + k1] is the opposite vertex in t1.
 *
 * t2 shares edge BC.  Let k2 = the local index in t2 such that
 * tri_adj[t2*3+k2] == t1.  Then D = tri_verts[t2*3 + k2] is the
 * opposite vertex in t2.
 *
 * After flip the shared edge becomes AD:
 *   new t1 = (A, B, D) -- CCW
 *   new t2 = (A, D, C) -- CCW
 */
void dt_flip_edge(Triangulation *T, int t1, int k1)
{
    int t2 = T->tri_adj[t1 * 3 + k1];
    int k2 = dt_find_adj_index(T, t2, t1);

    /* Vertices of the quadrilateral */
    int A = T->tri_verts[t1 * 3 + k1];
    int B = T->tri_verts[t1 * 3 + (k1 + 1) % 3];
    int C = T->tri_verts[t1 * 3 + (k1 + 2) % 3];
    int D = T->tri_verts[t2 * 3 + k2];

    /* Save external neighbours and constraint flags BEFORE mutation.
     *
     * t1 edges (before flip):
     *   edge k1         : B--C  (internal, adj=t2)
     *   edge (k1+1)%3   : C--A  external
     *   edge (k1+2)%3   : A--B  external
     *
     * t2 edges (before flip):
     *   edge k2         : shared edge (adj=t1)
     *     The shared edge in t2 goes from t2[(k2+1)%3] to t2[(k2+2)%3].
     *     Since t2 shares BC with t1 in reversed direction:
     *       t2[(k2+1)%3] = C,  t2[(k2+2)%3] = B   (CCW in t2)
     *   edge (k2+1)%3   : B--D  external
     *   edge (k2+2)%3   : D--C  external
     */
    int ext_CA = T->tri_adj[t1 * 3 + (k1 + 1) % 3];
    int ext_AB = T->tri_adj[t1 * 3 + (k1 + 2) % 3];
    int ext_BD = T->tri_adj[t2 * 3 + (k2 + 1) % 3];
    int ext_DC = T->tri_adj[t2 * 3 + (k2 + 2) % 3];

    int con_CA = T->tri_constrained[t1 * 3 + (k1 + 1) % 3];
    int con_AB = T->tri_constrained[t1 * 3 + (k1 + 2) % 3];
    int con_BD = T->tri_constrained[t2 * 3 + (k2 + 1) % 3];
    int con_DC = T->tri_constrained[t2 * 3 + (k2 + 2) % 3];

    /* Write new t1 = (A, B, D)
     *   edge 0 (opp A): B--D  -> ext_BD
     *   edge 1 (opp B): D--A  -> t2  (new internal edge)
     *   edge 2 (opp D): A--B  -> ext_AB
     */
    T->tri_verts[t1 * 3 + 0] = A;
    T->tri_verts[t1 * 3 + 1] = B;
    T->tri_verts[t1 * 3 + 2] = D;

    T->tri_adj[t1 * 3 + 0] = ext_BD;
    T->tri_adj[t1 * 3 + 1] = t2;
    T->tri_adj[t1 * 3 + 2] = ext_AB;

    T->tri_constrained[t1 * 3 + 0] = con_BD;
    T->tri_constrained[t1 * 3 + 1] = 0;  /* new edge AD unconstrained */
    T->tri_constrained[t1 * 3 + 2] = con_AB;

    /* Write new t2 = (A, D, C)
     *   edge 0 (opp A): D--C  -> ext_DC
     *   edge 1 (opp D): C--A  -> ext_CA
     *   edge 2 (opp C): A--D  -> t1  (new internal edge)
     */
    T->tri_verts[t2 * 3 + 0] = A;
    T->tri_verts[t2 * 3 + 1] = D;
    T->tri_verts[t2 * 3 + 2] = C;

    T->tri_adj[t2 * 3 + 0] = ext_DC;
    T->tri_adj[t2 * 3 + 1] = ext_CA;
    T->tri_adj[t2 * 3 + 2] = t1;

    T->tri_constrained[t2 * 3 + 0] = con_DC;
    T->tri_constrained[t2 * 3 + 1] = con_CA;
    T->tri_constrained[t2 * 3 + 2] = 0;  /* new edge AD unconstrained */

    /* Update external neighbours that changed triangle ownership.
     *
     * ext_AB was in t1 before and stays in t1 -> no update needed.
     * ext_CA was in t1 before, now in t2 -> update ext_CA's back-ptr.
     * ext_DC was in t2 before and stays in t2 -> no update needed.
     * ext_BD was in t2 before, now in t1 -> update ext_BD's back-ptr.
     */
    if (ext_BD >= 0) {
        int ek = dt_find_adj_index(T, ext_BD, t2);
        if (ek >= 0) T->tri_adj[ext_BD * 3 + ek] = t1;
    }
    if (ext_CA >= 0) {
        int ek = dt_find_adj_index(T, ext_CA, t1);
        if (ek >= 0) T->tri_adj[ext_CA * 3 + ek] = t2;
    }

    /* Update vert_tri map for all four vertices */
    T->vert_tri[A] = t1;
    T->vert_tri[B] = t1;
    T->vert_tri[D] = t1;
    T->vert_tri[C] = t2;
}

/* ------------------------------------------------------------------ */
/*  Constrained-edge marking                                          */
/* ------------------------------------------------------------------ */

void dt_mark_constrained(Triangulation *T, int t, int k)
{
    T->tri_constrained[t * 3 + k] = 1;
    int adj = T->tri_adj[t * 3 + k];
    if (adj >= 0) {
        int ak = dt_find_adj_index(T, adj, t);
        if (ak >= 0) T->tri_constrained[adj * 3 + ak] = 1;
    }

    /* Register in the segment list */
    int va = T->tri_verts[t * 3 + (k + 1) % 3];
    int vb = T->tri_verts[t * 3 + (k + 2) % 3];
    dt_add_segment(T, va, vb);
}

/* ------------------------------------------------------------------ */
/*  Segment intersection test (exact, using orient2d)                 */
/* ------------------------------------------------------------------ */

int dt_segments_intersect(const Triangulation *T,
                          int va, int vb, int vc, int vd)
{
    /* Shared endpoint -> not a proper intersection */
    if (va == vc || va == vd || vb == vc || vb == vd)
        return 0;

    /* orient2d takes double[2] arrays; our vx/vy are separate.
     * We need to build temporary arrays. */
    double pa[2] = { T->vx[va], T->vy[va] };
    double pb[2] = { T->vx[vb], T->vy[vb] };
    double pc[2] = { T->vx[vc], T->vy[vc] };
    double pd[2] = { T->vx[vd], T->vy[vd] };

    double o1 = orient2d(pa, pb, pc);
    double o2 = orient2d(pa, pb, pd);

    /* c and d must be on strictly opposite sides of line a-b */
    if (o1 * o2 >= 0.0) return 0;

    double o3 = orient2d(pc, pd, pa);
    double o4 = orient2d(pc, pd, pb);

    /* a and b must be on strictly opposite sides of line c-d */
    if (o3 * o4 >= 0.0) return 0;

    return 1;
}

/* ------------------------------------------------------------------ */
/*  Edge finder: check if edge (va,vb) exists                         */
/* ------------------------------------------------------------------ */

int dt_find_edge(const Triangulation *T, int va, int vb,
                 int *out_tri, int *out_edge)
{
    /* Start from any triangle containing va, walk the fan in both
     * directions to find an edge connecting va to vb. */
    int start = T->vert_tri[va];
    if (start < 0 || !T->tri_alive[start]) return 0;

    /* Helper: check one triangle for the edge */
    #define CHECK_TRI(tt) do { \
        int ki_ = find_vert_index(T, (tt), va); \
        if (ki_ >= 0) { \
            int vn_ = T->tri_verts[(tt)*3 + (ki_+1)%3]; \
            int vp_ = T->tri_verts[(tt)*3 + (ki_+2)%3]; \
            if (vn_ == vb) { \
                if (out_tri)  *out_tri  = (tt); \
                if (out_edge) *out_edge = (ki_+2)%3; \
                return 1; \
            } \
            if (vp_ == vb) { \
                if (out_tri)  *out_tri  = (tt); \
                if (out_edge) *out_edge = (ki_+1)%3; \
                return 1; \
            } \
        } \
    } while(0)

    /* Walk CCW (cross edge opposite v_next = edge at (ki+1)%3) */
    int t = start;
    for (int iter = 0; iter < T->num_tris; iter++) {
        CHECK_TRI(t);
        int ki = find_vert_index(T, t, va);
        if (ki < 0) break;
        /* Cross edge (ki+1)%3 (opposite v_next) to move CCW around va.
         * Edge (ki+1)%3 connects v_prev to va; crossing gives the
         * triangle that shares this edge. */
        int next = T->tri_adj[t * 3 + (ki + 1) % 3];
        if (next < 0 || next == start) break;
        t = next;
    }

    /* Walk CW from start (cross edge (ki+2)%3) */
    t = start;
    for (int iter = 0; iter < T->num_tris; iter++) {
        int ki = find_vert_index(T, t, va);
        if (ki < 0) break;
        int next = T->tri_adj[t * 3 + (ki + 2) % 3];
        if (next < 0 || next == start) break;
        t = next;
        CHECK_TRI(t);
    }

    #undef CHECK_TRI
    return 0;
}

/* ================================================================== */
/*  Point location -- Lawson's oriented walk                          */
/* ================================================================== */

/*  Brute-force fallback (defensive, should rarely be needed).        */
static int locate_brute_force(const Triangulation *T,
                              double px, double py, int *on_edge)
{
    double pt[2] = { px, py };
    if (on_edge) *on_edge = -1;

    for (int t = 0; t < T->num_tris; t++) {
        if (!T->tri_alive[t]) continue;

        int v0 = T->tri_verts[t * 3 + 0];
        int v1 = T->tri_verts[t * 3 + 1];
        int v2 = T->tri_verts[t * 3 + 2];

        double p0[2] = { T->vx[v0], T->vy[v0] };
        double p1[2] = { T->vx[v1], T->vy[v1] };
        double p2[2] = { T->vx[v2], T->vy[v2] };

        double o0 = orient2d(p1, p2, pt);
        double o1 = orient2d(p2, p0, pt);
        double o2 = orient2d(p0, p1, pt);

        if (o0 >= 0.0 && o1 >= 0.0 && o2 >= 0.0) {
            if (on_edge) {
                if      (o0 == 0.0) *on_edge = 0;
                else if (o1 == 0.0) *on_edge = 1;
                else if (o2 == 0.0) *on_edge = 2;
                else                *on_edge = -1;
            }
            return t;
        }
    }
    return -1;
}

int dt_locate_triangle(const Triangulation *T, double px, double py,
                       int start, int *on_edge)
{
    double pt[2] = { px, py };
    if (on_edge) *on_edge = -1;

    /* Validate start */
    if (start < 0 || start >= T->num_tris || !T->tri_alive[start]) {
        /* Find any live triangle */
        start = -1;
        for (int i = 0; i < T->num_tris; i++) {
            if (T->tri_alive[i]) { start = i; break; }
        }
        if (start < 0) return -1;
    }

    int t = start;
    int max_steps = T->num_tris * 2;  /* safety bound */

    for (int step = 0; step < max_steps; step++) {
        int v0 = T->tri_verts[t * 3 + 0];
        int v1 = T->tri_verts[t * 3 + 1];
        int v2 = T->tri_verts[t * 3 + 2];

        double p0[2] = { T->vx[v0], T->vy[v0] };
        double p1[2] = { T->vx[v1], T->vy[v1] };
        double p2[2] = { T->vx[v2], T->vy[v2] };

        /* Compute all three orientation tests upfront.
         * Edge opposite vertex k goes from tri[(k+1)%3] to tri[(k+2)%3].
         * orient2d < 0 means point is on the wrong side of that edge. */
        double o0 = orient2d(p1, p2, pt);
        double o1 = orient2d(p2, p0, pt);
        double o2 = orient2d(p0, p1, pt);

        /* All >= 0: point is inside (or on edge) */
        if (o0 >= 0.0 && o1 >= 0.0 && o2 >= 0.0) {
            if (on_edge) {
                if      (o0 == 0.0) *on_edge = 0;
                else if (o1 == 0.0) *on_edge = 1;
                else if (o2 == 0.0) *on_edge = 2;
                else                *on_edge = -1;
            }
            return t;
        }

        /* Find the most-negative orient to decide crossing direction.
         * When a point is on a boundary edge, FP arithmetic in computing
         * the point (e.g., segment split midpoint) may place it
         * infinitesimally outside.  If the other two orients are >= 0,
         * the point is effectively on the boundary edge. */
        int cross_edge = -1;
        double worst = 0.0;
        if (o0 < 0.0 && o0 < worst) { worst = o0; cross_edge = 0; }
        if (o1 < 0.0 && o1 < worst) { worst = o1; cross_edge = 1; }
        if (o2 < 0.0 && o2 < worst) { worst = o2; cross_edge = 2; }

        if (cross_edge < 0) {
            /* Shouldn't happen (all >= 0 handled above) */
            break;
        }

        int next = T->tri_adj[t * 3 + cross_edge];
        if (next < 0) {
            /* Hit domain boundary.  Check if the point is on this
             * boundary edge: the other two orients must be >= 0.
             * This handles segment split points that land
             * infinitesimally outside due to FP arithmetic. */
            int other_ok = 1;
            double orients[3] = { o0, o1, o2 };
            for (int k = 0; k < 3; k++) {
                if (k != cross_edge && orients[k] < 0.0)
                    other_ok = 0;
            }
            if (other_ok) {
                if (on_edge) *on_edge = cross_edge;
                return t;
            }
            return locate_brute_force(T, px, py, on_edge);
        }
        t = next;
    }

    /* Walk exceeded limit -- fall back to brute force */
    return locate_brute_force(T, px, py, on_edge);
}

/* ================================================================== */
/*  Bowyer-Watson point insertion                                     */
/* ================================================================== */

/*  Check for coincidence with an existing vertex within merge_tol.
 *  Returns the existing vertex index, or -1 if no coincidence.       */
static int check_coincident(const Triangulation *T, double x, double y)
{
    double tol2 = T->merge_tol * T->merge_tol;
    /* Only check vertices near the located triangle.
     * For a full check we'd need a spatial hash, but for now
     * check all vertices (acceptable for typical mesh sizes).       */
    for (int i = 0; i < T->num_verts; i++) {
        double dx = T->vx[i] - x;
        double dy = T->vy[i] - y;
        if (dx * dx + dy * dy < tol2)
            return i;
    }
    return -1;
}

int dt_insert_vertex(Triangulation *T, double x, double y)
{
    return dt_insert_vertex_ex(T, x, y, NULL, NULL, 0);
}

/*  insert_at_location -- core Bowyer-Watson insertion once the containing
 *  triangle is already known.  Extracted from dt_insert_vertex_ex so that
 *  callers who already know the location can skip locate + coincident check.
 *
 *  vi      -- vertex index (already added to T->vx/vy, T->num_verts bumped)
 *  t0      -- triangle containing (x,y)
 *  on_edge -- -1 if strictly inside, 0/1/2 if on that edge
 *
 *  Returns vi on success, or a negative error code.                       */
static int insert_at_location(Triangulation *T, int vi, double x, double y,
                              int t0, int on_edge,
                              int *out_fan, int *out_fan_count, int fan_cap)
{
    if (out_fan_count) *out_fan_count = 0;

    /* --- Find the cavity via BFS (incircle test) --- */

    /* Use static stack with dynamic fallback */
    int stack_static[DT_STACK_STATIC];
    int *stack = stack_static;
    int stack_top = 0;
    int stack_cap = DT_STACK_STATIC;

    /* Cavity list (triangles to delete) */
    int cavity_static[DT_STACK_STATIC];
    int *cavity = cavity_static;
    int num_cavity = 0;
    int cavity_cap = DT_STACK_STATIC;

    /* On-edge constrained edge handling:
     * If the point lies on a constrained edge, the BFS must be allowed
     * to cross that edge (we are splitting the constraint, not violating
     * it). After fan creation, the two sub-edges must be re-marked. */
    int split_va = -1, split_vb = -1;  /* vertices of split constrained edge */
    if (on_edge >= 0 && T->tri_constrained[t0 * 3 + on_edge]) {
        split_va = T->tri_verts[t0 * 3 + (on_edge + 1) % 3];
        split_vb = T->tri_verts[t0 * 3 + (on_edge + 2) % 3];
    }

    /* Pre-declare pointers that are freed in cleanup labels */
    DT_CavityEdge *boundary = NULL;
    int *fan_tris = NULL;

    char *visited = (char *)calloc((size_t)T->num_tris + 1, 1);
    if (!visited) {
        T->num_verts--;
        return DT_ERR_ALLOC;
    }

    double pt[2] = { x, y };

    /* Seed the BFS with the located triangle */
    stack[stack_top++] = t0;
    visited[t0] = 1;

    while (stack_top > 0) {
        int t = stack[--stack_top];

        int v0 = T->tri_verts[t * 3 + 0];
        int v1 = T->tri_verts[t * 3 + 1];
        int v2 = T->tri_verts[t * 3 + 2];

        double pa[2] = { T->vx[v0], T->vy[v0] };
        double pb[2] = { T->vx[v1], T->vy[v1] };
        double pc[2] = { T->vx[v2], T->vy[v2] };

        /* incircle > 0 means pt is INSIDE circumcircle (abc CCW).
         * incircle == 0 means ON circumcircle -> include in cavity. */
        double ic = incircle(pa, pb, pc, pt);

        if (ic >= 0.0) {
            /* Triangle is in the cavity */

            /* Grow cavity list if needed */
            if (num_cavity >= cavity_cap) {
                int new_cap = grow_cap(cavity_cap);
                if (cavity == cavity_static) {
                    int *nc = (int *)malloc((size_t)new_cap * sizeof(int));
                    if (!nc) goto insert_fail;
                    memcpy(nc, cavity, (size_t)num_cavity * sizeof(int));
                    cavity = nc;
                } else {
                    int *nc = (int *)realloc(cavity, (size_t)new_cap * sizeof(int));
                    if (!nc) goto insert_fail;
                    cavity = nc;
                }
                cavity_cap = new_cap;
            }
            cavity[num_cavity++] = t;

            /* Expand to neighbors (stop at constrained edges,
             * UNLESS the edge is the one being split) */
            for (int k = 0; k < 3; k++) {
                /* CDT modification: do NOT cross constrained edges */
                if (T->tri_constrained[t * 3 + k]) {
                    /* Exception: allow crossing the constrained edge that
                     * the new point lies on (we're splitting it). */
                    if (split_va >= 0) {
                        int ea = T->tri_verts[t * 3 + (k + 1) % 3];
                        int eb = T->tri_verts[t * 3 + (k + 2) % 3];
                        if (!((ea == split_va && eb == split_vb) ||
                              (ea == split_vb && eb == split_va)))
                            continue;  /* Not the edge being split */
                    } else {
                        continue;
                    }
                }

                int adj = T->tri_adj[t * 3 + k];
                if (adj < 0) continue;
                if (visited[adj]) continue;
                visited[adj] = 1;

                /* Grow stack if needed */
                if (stack_top >= stack_cap) {
                    int new_cap = grow_cap(stack_cap);
                    if (stack == stack_static) {
                        int *ns = (int *)malloc((size_t)new_cap * sizeof(int));
                        if (!ns) goto insert_fail;
                        memcpy(ns, stack, (size_t)stack_top * sizeof(int));
                        stack = ns;
                    } else {
                        int *ns = (int *)realloc(stack, (size_t)new_cap * sizeof(int));
                        if (!ns) goto insert_fail;
                        stack = ns;
                    }
                    stack_cap = new_cap;
                }
                stack[stack_top++] = adj;
            }
        }
    }

    if (num_cavity == 0) {
        /* Should not happen -- the containing triangle must be in cavity */
        goto insert_fail;
    }

    /* --- Mark cavity triangles in visited[] for quick membership test --- */
    /* Reuse visited: set to 2 for cavity members */
    for (int i = 0; i < num_cavity; i++)
        visited[cavity[i]] = 2;

    /* --- Extract boundary edges of the cavity --- */
    int num_boundary = 0;
    int boundary_cap = num_cavity * 3;  /* upper bound */
    boundary = (DT_CavityEdge *)malloc((size_t)boundary_cap * sizeof(DT_CavityEdge));
    if (!boundary) goto insert_fail;

    for (int i = 0; i < num_cavity; i++) {
        int t = cavity[i];
        for (int k = 0; k < 3; k++) {
            int adj = T->tri_adj[t * 3 + k];

            /* Boundary edge if neighbor is outside cavity */
            int is_boundary = 0;
            if (adj < 0) {
                is_boundary = 1;
            } else if (visited[adj] != 2) {
                is_boundary = 1;
            }
            /* Also boundary if we stopped at a constrained edge */
            if (T->tri_constrained[t * 3 + k] && adj >= 0 && visited[adj] != 2) {
                is_boundary = 1;
            }
            /* Edge might be constrained but adj is in cavity -- that
             * shouldn't happen because BFS stops at constrained edges.
             * But to be safe: if adj IS in cavity, it's not a boundary. */
            if (adj >= 0 && visited[adj] == 2)
                is_boundary = 0;

            if (is_boundary) {
                /* Edge opposite vertex k goes from (k+1)%3 to (k+2)%3 */
                int k1 = (k + 1) % 3;
                int k2 = (k + 2) % 3;
                boundary[num_boundary].v_start = T->tri_verts[t * 3 + k1];
                boundary[num_boundary].v_end   = T->tri_verts[t * 3 + k2];
                boundary[num_boundary].outer_tri = adj;
                boundary[num_boundary].constrained = T->tri_constrained[t * 3 + k];

                if (adj >= 0) {
                    boundary[num_boundary].outer_adj_idx =
                        dt_find_adj_index(T, adj, t);
                } else {
                    boundary[num_boundary].outer_adj_idx = -1;
                }
                num_boundary++;
            }
        }
    }

    /* --- On-edge degenerate removal ---
     * If the new point lies on a boundary edge of the cavity (collinear
     * with its two vertices), a fan triangle for that edge would have
     * zero area.  Remove such edges from the boundary list.  The resulting
     * gap in the fan ring naturally creates two boundary-adjacent edges
     * (adj = -1) in the fan triangles, which we then mark constrained
     * if the removed edge was constrained. */
    if (split_va >= 0) {
        for (int i = 0; i < num_boundary; i++) {
            int ea = boundary[i].v_start;
            int eb = boundary[i].v_end;
            if ((ea == split_va && eb == split_vb) ||
                (ea == split_vb && eb == split_va)) {
                /* Remove by shifting down */
                memmove(&boundary[i], &boundary[i + 1],
                        (size_t)(num_boundary - i - 1) * sizeof(DT_CavityEdge));
                num_boundary--;
                break;
            }
        }
    }

    /* --- Delete cavity triangles --- */
    for (int i = 0; i < num_cavity; i++)
        dt_delete_tri(T, cavity[i]);

    /* --- Create fan triangles --- */
    fan_tris = (int *)malloc((size_t)num_boundary * sizeof(int));
    if (!fan_tris) goto insert_fail_after_delete;

    for (int i = 0; i < num_boundary; i++) {
        int nt = dt_alloc_tri(T);
        if (nt < 0) {
            goto insert_fail_after_delete;
        }
        fan_tris[i] = nt;

        /* New triangle: (v_start, v_end, vi) -- CCW order.
         * Because v_start->v_end is the CCW edge of the cavity
         * triangle as seen from inside the cavity, and vi is inside
         * the cavity, the triangle (v_start, v_end, vi) is CCW. */
        T->tri_verts[nt * 3 + 0] = boundary[i].v_start;
        T->tri_verts[nt * 3 + 1] = boundary[i].v_end;
        T->tri_verts[nt * 3 + 2] = vi;

        /* Edge 2 (opposite vi): connects v_start to v_end -> outer */
        T->tri_adj[nt * 3 + 0] = -1;  /* filled below */
        T->tri_adj[nt * 3 + 1] = -1;  /* filled below */
        T->tri_adj[nt * 3 + 2] = boundary[i].outer_tri;

        /* Preserve constraint flag on the outer edge */
        T->tri_constrained[nt * 3 + 2] = boundary[i].constrained;

        /* Update outer triangle to point to new triangle */
        if (boundary[i].outer_tri >= 0 && boundary[i].outer_adj_idx >= 0) {
            T->tri_adj[boundary[i].outer_tri * 3 +
                        boundary[i].outer_adj_idx] = nt;
        }

        /* Update vert_tri for boundary vertices */
        T->vert_tri[boundary[i].v_start] = nt;
        T->vert_tri[boundary[i].v_end]   = nt;
    }
    T->vert_tri[vi] = fan_tris[0];

    /* --- Link fan triangles to each other ---
     *
     * For fan triangle i with vertices (v_start, v_end, vi):
     *   edge 0 (opposite v_start): connects v_end to vi
     *     -> neighbor is the fan triangle whose v_start == v_end
     *   edge 1 (opposite v_end): connects vi to v_start
     *     -> neighbor is the fan triangle whose v_end == v_start
     *   edge 2 (opposite vi): outer edge (already set)
     */
    for (int i = 0; i < num_boundary; i++) {
        int ve_i = boundary[i].v_end;
        int vs_i = boundary[i].v_start;

        for (int j = 0; j < num_boundary; j++) {
            if (i == j) continue;
            /* Does fan triangle j have v_start == ve_i? */
            if (boundary[j].v_start == ve_i) {
                T->tri_adj[fan_tris[i] * 3 + 0] = fan_tris[j];
                T->tri_adj[fan_tris[j] * 3 + 1] = fan_tris[i];
            }
        }
    }

    T->last_tri = fan_tris[0];

    /* --- Re-mark constrained sub-edges after splitting ---
     * If we crossed a constrained edge (split_va, split_vb), the two
     * new sub-edges (split_va, vi) and (vi, split_vb) must be marked
     * constrained in the resulting fan triangles. */
    if (split_va >= 0) {
        for (int i = 0; i < num_boundary; i++) {
            int nt = fan_tris[i];
            for (int k = 0; k < 3; k++) {
                int ea = T->tri_verts[nt * 3 + (k + 1) % 3];
                int eb = T->tri_verts[nt * 3 + (k + 2) % 3];
                if ((ea == split_va && eb == vi) ||
                    (ea == vi && eb == split_va) ||
                    (ea == split_vb && eb == vi) ||
                    (ea == vi && eb == split_vb)) {
                    dt_mark_constrained(T, nt, k);
                }
            }
        }
    }

    /* --- Copy fan triangle indices to caller --- */
    if (out_fan && out_fan_count) {
        int copy_n = num_boundary;
        if (copy_n > fan_cap) copy_n = fan_cap;
        for (int i = 0; i < copy_n; i++)
            out_fan[i] = fan_tris[i];
        *out_fan_count = num_boundary;
    }

    /* Cleanup */
    free(fan_tris);
    free(boundary);
    if (cavity != cavity_static) free(cavity);
    if (stack != stack_static)   free(stack);
    free(visited);

    return vi;

insert_fail_after_delete:
    /* We've already deleted cavity triangles but failed to rebuild.
     * The triangulation is now corrupted -- this is a fatal error. */
    free(fan_tris);
    free(boundary);
    if (cavity != cavity_static) free(cavity);
    if (stack != stack_static)   free(stack);
    free(visited);
    return DT_ERR_ALLOC;

insert_fail:
    /* Caller is responsible for rolling back num_verts if needed */
    free(fan_tris);
    free(boundary);
    if (cavity != cavity_static) free(cavity);
    if (stack != stack_static)   free(stack);
    free(visited);
    return DT_ERR_ALLOC;
}

int dt_insert_vertex_ex(Triangulation *T, double x, double y,
                        int *out_fan, int *out_fan_count, int fan_cap)
{
    if (out_fan_count) *out_fan_count = 0;

    /* --- Check for coincident vertex --- */
    int existing = check_coincident(T, x, y);
    if (existing >= 0)
        return existing;

    /* --- Ensure capacity for one more vertex --- */
    if (dt_ensure_vert_capacity(T) != 0)
        return DT_ERR_ALLOC;

    int vi = T->num_verts;
    T->vx[vi] = x;
    T->vy[vi] = y;
    T->num_verts++;

    /* --- Locate containing triangle --- */
    int on_edge = -1;
    int t0 = dt_locate_triangle(T, x, y, T->last_tri, &on_edge);
    if (t0 < 0) {
        T->num_verts--;   /* roll back */
        return DT_ERR_LOCATE;
    }

    int rc = insert_at_location(T, vi, x, y, t0, on_edge,
                                out_fan, out_fan_count, fan_cap);
    if (rc < 0) {
        T->num_verts--;   /* roll back */
    }
    return rc;
}

int dt_insert_vertex_at(Triangulation *T, double x, double y,
                        int loc_tri, int on_edge,
                        int *out_fan, int *out_fan_count, int fan_cap)
{
    if (out_fan_count) *out_fan_count = 0;

    /* --- Ensure capacity for one more vertex --- */
    if (dt_ensure_vert_capacity(T) != 0)
        return DT_ERR_ALLOC;

    int vi = T->num_verts;
    T->vx[vi] = x;
    T->vy[vi] = y;
    T->num_verts++;

    int rc = insert_at_location(T, vi, x, y, loc_tri, on_edge,
                                out_fan, out_fan_count, fan_cap);
    if (rc < 0) {
        T->num_verts--;   /* roll back */
    }
    return rc;
}

/* ================================================================== */
/*  Lifecycle -- create / destroy                                     */
/* ================================================================== */

Triangulation *dt_create(int est_verts, int est_tris,
                         double xmin, double ymin,
                         double xmax, double ymax)
{
    /* Initialise exact predicates (idempotent) */
    exactinit();

    /* Enforce minimums */
    if (est_verts < 256) est_verts = 256;
    if (est_tris  < 256) est_tris  = 256;

    Triangulation *T = (Triangulation *)calloc(1, sizeof(Triangulation));
    if (!T) return NULL;

    T->cap_verts = est_verts + DT_NUM_SUPER;
    T->cap_tris  = est_tris;

    T->vx       = (double *)calloc((size_t)T->cap_verts, sizeof(double));
    T->vy       = (double *)calloc((size_t)T->cap_verts, sizeof(double));
    T->vert_tri = (int *)   calloc((size_t)T->cap_verts, sizeof(int));

    T->tri_verts       = (int *)calloc((size_t)T->cap_tris * 3, sizeof(int));
    T->tri_adj         = (int *)calloc((size_t)T->cap_tris * 3, sizeof(int));
    T->tri_constrained = (int *)calloc((size_t)T->cap_tris * 3, sizeof(int));
    T->tri_alive       = (int *)calloc((size_t)T->cap_tris,     sizeof(int));

    if (!T->vx || !T->vy || !T->vert_tri ||
        !T->tri_verts || !T->tri_adj || !T->tri_constrained ||
        !T->tri_alive)
    {
        dt_destroy(T);
        return NULL;
    }

    T->free_head = -1;

    /* --- Constrained segment list --- */
    T->cap_segs  = 256;
    T->num_segs  = 0;
    T->seg_pairs = (int *)calloc((size_t)T->cap_segs * 2, sizeof(int));
    if (!T->seg_pairs) {
        dt_destroy(T);
        return NULL;
    }

    /* --- Coordinate shift --- */
    double cx = 0.5 * (xmin + xmax);
    double cy = 0.5 * (ymin + ymax);
    T->shift_x = cx;
    T->shift_y = cy;

    /* Work in shifted coordinates: subtract centroid */
    double sxmin = xmin - cx, sxmax = xmax - cx;
    double symin = ymin - cy, symax = ymax - cy;

    /* --- Merge tolerance --- */
    double dx = sxmax - sxmin;
    double dy = symax - symin;
    double dmax = (dx > dy) ? dx : dy;
    if (dmax < 1e-10) dmax = 1.0;
    T->merge_tol = dmax * 1e-10;

    /* --- Super-triangle (10x bounding box margin) --- */
    double margin = 10.0 * dmax;
    double scx = 0.5 * (sxmin + sxmax);  /* should be ~0 after shift */
    double scy = 0.5 * (symin + symax);

    double sv0x = scx - 2.0 * margin;
    double sv0y = scy - margin;
    double sv1x = scx + 2.0 * margin;
    double sv1y = scy - margin;
    double sv2x = scx;
    double sv2y = scy + 2.0 * margin;

    /* Ensure CCW */
    double pa[2] = { sv0x, sv0y };
    double pb[2] = { sv1x, sv1y };
    double pc[2] = { sv2x, sv2y };
    if (orient2d(pa, pb, pc) < 0.0) {
        /* Swap v1 and v2 */
        double tmp;
        tmp = sv1x; sv1x = sv2x; sv2x = tmp;
        tmp = sv1y; sv1y = sv2y; sv2y = tmp;
    }

    T->vx[0] = sv0x;  T->vy[0] = sv0y;
    T->vx[1] = sv1x;  T->vy[1] = sv1y;
    T->vx[2] = sv2x;  T->vy[2] = sv2y;
    T->num_verts = DT_NUM_SUPER;

    T->vert_tri[0] = 0;
    T->vert_tri[1] = 0;
    T->vert_tri[2] = 0;

    /* Create the initial super-triangle */
    T->tri_verts[0] = 0;
    T->tri_verts[1] = 1;
    T->tri_verts[2] = 2;
    T->tri_adj[0] = DT_ADJ_BOUNDARY;
    T->tri_adj[1] = DT_ADJ_BOUNDARY;
    T->tri_adj[2] = DT_ADJ_BOUNDARY;
    T->tri_alive[0] = 1;
    T->num_tris = 1;
    T->last_tri = 0;

    return T;
}

void dt_destroy(Triangulation *T)
{
    if (!T) return;
    free(T->vx);
    free(T->vy);
    free(T->vert_tri);
    free(T->tri_verts);
    free(T->tri_adj);
    free(T->tri_constrained);
    free(T->tri_alive);
    free(T->seg_pairs);
    free(T->seg_grid);
    free(T->seg_grid_next);
    free(T);
}

/* ================================================================== */
/*  Constrained segment list helpers                                   */
/* ================================================================== */

int dt_add_segment(Triangulation *T, int va, int vb)
{
    /* Canonicalise: store with smaller index first for consistency */
    int a = (va < vb) ? va : vb;
    int b = (va < vb) ? vb : va;

    /* Check for duplicate */
    for (int i = 0; i < T->num_segs; i++) {
        if (T->seg_pairs[i * 2] == a && T->seg_pairs[i * 2 + 1] == b)
            return 0;  /* already present */
    }

    /* Grow seg_pairs if needed */
    if (T->num_segs >= T->cap_segs) {
        int new_cap = T->cap_segs + T->cap_segs / 2 + 64;
        int *ns = (int *)realloc(T->seg_pairs,
                                  (size_t)new_cap * 2 * sizeof(int));
        if (!ns) return -1;
        T->seg_pairs = ns;

        /* Also grow seg_grid_next to match new capacity */
        if (T->seg_grid_nx > 0) {
            int *nn = (int *)realloc(T->seg_grid_next,
                                     (size_t)new_cap * sizeof(int));
            if (!nn) return -1;
            /* Initialise new slots to -1 */
            for (int k = T->cap_segs; k < new_cap; k++)
                nn[k] = -1;
            T->seg_grid_next = nn;
        }

        T->cap_segs = new_cap;
    }

    int idx = T->num_segs;
    T->seg_pairs[idx * 2]     = a;
    T->seg_pairs[idx * 2 + 1] = b;
    T->num_segs++;

    /* Maintain spatial index if active */
    if (T->seg_grid_nx > 0)
        dt_seg_grid_insert(T, idx);

    return 0;
}

int dt_remove_segment(Triangulation *T, int va, int vb)
{
    int a = (va < vb) ? va : vb;
    int b = (va < vb) ? vb : va;

    for (int i = 0; i < T->num_segs; i++) {
        if (T->seg_pairs[i * 2] == a && T->seg_pairs[i * 2 + 1] == b) {
            /* Remove from spatial index before swapping */
            if (T->seg_grid_nx > 0)
                dt_seg_grid_remove(T, i);

            /* Swap with last for O(1) removal */
            int last = T->num_segs - 1;
            if (i != last) {
                /* The last segment is about to move to position i.
                 * Remove it from the grid at its old index (last),
                 * then re-insert it at its new index (i). */
                if (T->seg_grid_nx > 0)
                    dt_seg_grid_remove(T, last);

                T->seg_pairs[i * 2]     = T->seg_pairs[last * 2];
                T->seg_pairs[i * 2 + 1] = T->seg_pairs[last * 2 + 1];

                if (T->seg_grid_nx > 0)
                    dt_seg_grid_insert(T, i);
            }
            T->num_segs--;
            return 0;
        }
    }
    return -1;  /* not found */
}

/* ================================================================== */
/*  Segment spatial index                                              */
/* ================================================================== */

/*  Map a 1D coordinate to a grid cell index, clamped to [0, n-1].   */
static int seg_grid_cell(double coord, double origin, double cell_sz, int n)
{
    int c = (int)((coord - origin) / cell_sz);
    if (c < 0) c = 0;
    if (c >= n) c = n - 1;
    return c;
}

int dt_seg_grid_init(Triangulation *T,
                     double xmin, double ymin,
                     double xmax, double ymax,
                     double cell_size)
{
    if (cell_size <= 0.0) return -1;

    /* Destroy any previous grid */
    dt_seg_grid_destroy(T);

    /* Add one cell margin so segments right at boundary stay in grid */
    double margin = cell_size;
    T->seg_grid_x0 = xmin - margin;
    T->seg_grid_y0 = ymin - margin;
    T->seg_grid_dx = cell_size;
    T->seg_grid_dy = cell_size;

    double width  = (xmax + margin) - T->seg_grid_x0;
    double height = (ymax + margin) - T->seg_grid_y0;
    T->seg_grid_nx = (int)(width  / cell_size) + 1;
    T->seg_grid_ny = (int)(height / cell_size) + 1;

    /* Safety cap to avoid huge grids on extreme inputs */
    if (T->seg_grid_nx > 4096) T->seg_grid_nx = 4096;
    if (T->seg_grid_ny > 4096) T->seg_grid_ny = 4096;

    int ncells = T->seg_grid_nx * T->seg_grid_ny;
    T->seg_grid = (int *)malloc((size_t)ncells * sizeof(int));
    if (!T->seg_grid) { T->seg_grid_nx = 0; T->seg_grid_ny = 0; return -1; }

    /* Initialise all cell heads to -1 (empty) */
    for (int k = 0; k < ncells; k++)
        T->seg_grid[k] = -1;

    /* Allocate seg_grid_next at current segment capacity */
    int cap = (T->cap_segs < 64) ? 64 : T->cap_segs;
    T->seg_grid_next = (int *)malloc((size_t)cap * sizeof(int));
    if (!T->seg_grid_next) {
        free(T->seg_grid); T->seg_grid = NULL;
        T->seg_grid_nx = 0; T->seg_grid_ny = 0;
        return -1;
    }
    for (int k = 0; k < cap; k++)
        T->seg_grid_next[k] = -1;

    /* Insert all existing segments */
    for (int i = 0; i < T->num_segs; i++)
        dt_seg_grid_insert(T, i);

    return 0;
}

void dt_seg_grid_insert(Triangulation *T, int seg_idx)
{
    if (!T->seg_grid || seg_idx < 0 || seg_idx >= T->cap_segs) return;

    int va = T->seg_pairs[seg_idx * 2];
    int vb = T->seg_pairs[seg_idx * 2 + 1];

    double ax = T->vx[va], ay = T->vy[va];
    double bx = T->vx[vb], by = T->vy[vb];

    /* Bounding box of this segment */
    double sxmin = (ax < bx) ? ax : bx;
    double sxmax = (ax > bx) ? ax : bx;
    double symin = (ay < by) ? ay : by;
    double symax = (ay > by) ? ay : by;

    /* Grid cells overlapped by the segment bbox */
    int cx0 = seg_grid_cell(sxmin, T->seg_grid_x0, T->seg_grid_dx, T->seg_grid_nx);
    int cx1 = seg_grid_cell(sxmax, T->seg_grid_x0, T->seg_grid_dx, T->seg_grid_nx);
    int cy0 = seg_grid_cell(symin, T->seg_grid_y0, T->seg_grid_dy, T->seg_grid_ny);
    int cy1 = seg_grid_cell(symax, T->seg_grid_y0, T->seg_grid_dy, T->seg_grid_ny);

    for (int gy = cy0; gy <= cy1; gy++) {
        for (int gx = cx0; gx <= cx1; gx++) {
            int cell = gy * T->seg_grid_nx + gx;
            /* Prepend to the cell's linked list */
            T->seg_grid_next[seg_idx] = T->seg_grid[cell];
            T->seg_grid[cell] = seg_idx;
        }
    }
}

void dt_seg_grid_remove(Triangulation *T, int seg_idx)
{
    if (!T->seg_grid || seg_idx < 0 || seg_idx >= T->cap_segs) return;

    int va = T->seg_pairs[seg_idx * 2];
    int vb = T->seg_pairs[seg_idx * 2 + 1];

    double ax = T->vx[va], ay = T->vy[va];
    double bx = T->vx[vb], by = T->vy[vb];

    double sxmin = (ax < bx) ? ax : bx;
    double sxmax = (ax > bx) ? ax : bx;
    double symin = (ay < by) ? ay : by;
    double symax = (ay > by) ? ay : by;

    int cx0 = seg_grid_cell(sxmin, T->seg_grid_x0, T->seg_grid_dx, T->seg_grid_nx);
    int cx1 = seg_grid_cell(sxmax, T->seg_grid_x0, T->seg_grid_dx, T->seg_grid_nx);
    int cy0 = seg_grid_cell(symin, T->seg_grid_y0, T->seg_grid_dy, T->seg_grid_ny);
    int cy1 = seg_grid_cell(symax, T->seg_grid_y0, T->seg_grid_dy, T->seg_grid_ny);

    for (int gy = cy0; gy <= cy1; gy++) {
        for (int gx = cx0; gx <= cx1; gx++) {
            int cell = gy * T->seg_grid_nx + gx;
            /* Remove seg_idx from this cell's linked list */
            int *cur = &T->seg_grid[cell];
            while (*cur != -1) {
                if (*cur == seg_idx) {
                    *cur = T->seg_grid_next[seg_idx];
                    break;
                }
                cur = &T->seg_grid_next[*cur];
            }
        }
    }
    T->seg_grid_next[seg_idx] = -1;
}

void dt_seg_grid_destroy(Triangulation *T)
{
    free(T->seg_grid);      T->seg_grid      = NULL;
    free(T->seg_grid_next); T->seg_grid_next = NULL;
    T->seg_grid_nx = 0;
    T->seg_grid_ny = 0;
    T->seg_grid_x0 = 0.0;
    T->seg_grid_y0 = 0.0;
    T->seg_grid_dx = 0.0;
    T->seg_grid_dy = 0.0;
}

/* ================================================================== */
/*  Constrained Delaunay -- Sloan's edge-flip recovery                */
/* ================================================================== */

/*  Walk the fan around vertex va, collecting triangles that the
 *  segment (va, vb) passes through.  Returns the list of edges
 *  that intersect the open segment (va, vb).
 *
 *  intersecting[] stores pairs: (triangle_index, local_edge_index).
 *  Returns the count of intersecting edges, or -1 on error.         */
static int collect_intersecting_edges(Triangulation *T,
                                      int va, int vb,
                                      int *inter_tri,
                                      int *inter_edge,
                                      int max_inter)
{
    int num_inter = 0;

    double pa[2] = { T->vx[va], T->vy[va] };
    double pb[2] = { T->vx[vb], T->vy[vb] };

    /* Find a triangle containing va where the segment va->vb exits
     * through the edge opposite va.                                  */
    int start = T->vert_tri[va];
    if (start < 0 || !T->tri_alive[start]) return -1;

    int entry_tri = -1;
    int entry_edge = -1;

    /* Walk the fan around va to find the starting triangle */
    int t = start;
    int max_fan = T->num_tris;
    for (int iter = 0; iter < max_fan; iter++) {
        int ki = find_vert_index(T, t, va);
        if (ki < 0) return -1;

        /* The two other vertices of this triangle */
        int vn = T->tri_verts[t * 3 + (ki + 1) % 3];
        int vp = T->tri_verts[t * 3 + (ki + 2) % 3];

        /* If vb is one of these, the edge already exists */
        if (vn == vb || vp == vb)
            return 0;  /* edge exists, no intersecting edges */

        double pn[2] = { T->vx[vn], T->vy[vn] };
        double pp[2] = { T->vx[vp], T->vy[vp] };

        double o_n = orient2d(pa, pb, pn);
        double o_p = orient2d(pa, pb, pp);

        /* Segment va->vb exits through the edge opposite va if:
         * vn is on one side and vp is on the other (or one is on the line).
         *
         * The edge opposite va in this triangle is at local index ki,
         * connecting vn to vp.
         *
         * For the segment to exit through this edge, we need:
         *   o_n <= 0 and o_p >= 0  (vn is right/on, vp is left/on)
         *   OR
         *   o_n >= 0 and o_p <= 0  (vn is left/on, vp is right/on)
         *
         * But we also need the exit to be STRICTLY through (not at va
         * vertex), so at least one must be strict.
         */
        if ((o_n < 0.0 && o_p > 0.0) || (o_n > 0.0 && o_p < 0.0)) {
            /* Segment exits through edge ki (opposite va) */
            entry_tri = t;
            entry_edge = ki;
            break;
        }

        /* Handle case where segment goes exactly through vn or vp:
         * if o_n == 0, the segment passes through vn -> split constraint
         * at vn (handled by caller).  For now, check this case. */
        if (o_n == 0.0 && vn != va && vn != vb) {
            /* Segment passes through vertex vn -- check if vn is between
             * va and vb */
            double d_ab2 = (pb[0]-pa[0])*(pb[0]-pa[0]) +
                           (pb[1]-pa[1])*(pb[1]-pa[1]);
            double d_an2 = (pn[0]-pa[0])*(pn[0]-pa[0]) +
                           (pn[1]-pa[1])*(pn[1]-pa[1]);
            double d_bn2 = (pn[0]-pb[0])*(pn[0]-pb[0]) +
                           (pn[1]-pb[1])*(pn[1]-pb[1]);
            if (d_an2 < d_ab2 && d_bn2 < d_ab2) {
                /* vn is between va and vb on the segment */
                /* Return special code: use -2 - vn to signal vertex-on-segment */
                if (max_inter > 0) {
                    inter_tri[0] = vn;  /* vertex index */
                    inter_edge[0] = -1; /* sentinel */
                }
                return -2;  /* special: vertex on segment */
            }
        }
        if (o_p == 0.0 && vp != va && vp != vb) {
            double d_ab2 = (pb[0]-pa[0])*(pb[0]-pa[0]) +
                           (pb[1]-pa[1])*(pb[1]-pa[1]);
            double d_ap2 = (pp[0]-pa[0])*(pp[0]-pa[0]) +
                           (pp[1]-pa[1])*(pp[1]-pa[1]);
            double d_bp2 = (pp[0]-pb[0])*(pp[0]-pb[0]) +
                           (pp[1]-pb[1])*(pp[1]-pb[1]);
            if (d_ap2 < d_ab2 && d_bp2 < d_ab2) {
                if (max_inter > 0) {
                    inter_tri[0] = vp;
                    inter_edge[0] = -1;
                }
                return -2;
            }
        }

        /* Move to the next triangle in the fan around va (CCW).
         * Cross the edge opposite v_next (edge at index (ki+1)%3). */
        int next = T->tri_adj[t * 3 + (ki + 1) % 3];
        if (next < 0) {
            /* Hit boundary -- try the other direction from start */
            break;
        }
        if (next == start) break;  /* full loop */
        t = next;
    }

    /* If we didn't find entry from CCW walk, try CW */
    if (entry_tri < 0) {
        t = start;
        for (int iter = 0; iter < max_fan; iter++) {
            int ki = find_vert_index(T, t, va);
            if (ki < 0) return -1;
            int next = T->tri_adj[t * 3 + (ki + 2) % 3];
            if (next < 0 || next == start) break;
            t = next;

            ki = find_vert_index(T, t, va);
            if (ki < 0) return -1;
            int vn = T->tri_verts[t * 3 + (ki + 1) % 3];
            int vp = T->tri_verts[t * 3 + (ki + 2) % 3];
            if (vn == vb || vp == vb) return 0;

            double pn[2] = { T->vx[vn], T->vy[vn] };
            double pp[2] = { T->vx[vp], T->vy[vp] };

            double o_n = orient2d(pa, pb, pn);
            double o_p = orient2d(pa, pb, pp);

            if ((o_n < 0.0 && o_p > 0.0) || (o_n > 0.0 && o_p < 0.0)) {
                entry_tri = t;
                entry_edge = ki;
                break;
            }

            if (o_n == 0.0 && vn != va && vn != vb) {
                double d_ab2 = (pb[0]-pa[0])*(pb[0]-pa[0]) + (pb[1]-pa[1])*(pb[1]-pa[1]);
                double d_an2 = (pn[0]-pa[0])*(pn[0]-pa[0]) + (pn[1]-pa[1])*(pn[1]-pa[1]);
                double d_bn2 = (pn[0]-pb[0])*(pn[0]-pb[0]) + (pn[1]-pb[1])*(pn[1]-pb[1]);
                if (d_an2 < d_ab2 && d_bn2 < d_ab2) {
                    if (max_inter > 0) { inter_tri[0] = vn; inter_edge[0] = -1; }
                    return -2;
                }
            }
            if (o_p == 0.0 && vp != va && vp != vb) {
                double d_ab2 = (pb[0]-pa[0])*(pb[0]-pa[0]) + (pb[1]-pa[1])*(pb[1]-pa[1]);
                double d_ap2 = (pp[0]-pa[0])*(pp[0]-pa[0]) + (pp[1]-pa[1])*(pp[1]-pa[1]);
                double d_bp2 = (pp[0]-pb[0])*(pp[0]-pb[0]) + (pp[1]-pb[1])*(pp[1]-pb[1]);
                if (d_ap2 < d_ab2 && d_bp2 < d_ab2) {
                    if (max_inter > 0) { inter_tri[0] = vp; inter_edge[0] = -1; }
                    return -2;
                }
            }
        }
    }

    if (entry_tri < 0) return -1;

    /* --- Walk from entry_tri toward vb, collecting intersecting edges --- */
    t = entry_tri;
    int ek = entry_edge;

    for (int iter = 0; iter < T->num_tris * 2; iter++) {
        /* Record this intersecting edge */
        if (num_inter >= max_inter) return -1;  /* overflow */
        inter_tri[num_inter]  = t;
        inter_edge[num_inter] = ek;
        num_inter++;

        /* Cross to neighbor */
        int adj = T->tri_adj[t * 3 + ek];
        if (adj < 0) return -1;  /* shouldn't happen in a valid tri */

        /* Check if adj contains vb */
        int kb = find_vert_index(T, adj, vb);
        if (kb >= 0) {
            /* Reached vb -- done */
            break;
        }

        /* Check for vertex on segment in adj */
        {
            int adj_v0 = T->tri_verts[adj * 3 + 0];
            int adj_v1 = T->tri_verts[adj * 3 + 1];
            int adj_v2 = T->tri_verts[adj * 3 + 2];
            int adj_verts[3] = { adj_v0, adj_v1, adj_v2 };
            for (int q = 0; q < 3; q++) {
                int vq = adj_verts[q];
                if (vq == va || vq == vb) continue;
                double pq[2] = { T->vx[vq], T->vy[vq] };
                double oq = orient2d(pa, pb, pq);
                if (oq == 0.0) {
                    double d_ab2 = (pb[0]-pa[0])*(pb[0]-pa[0]) +
                                   (pb[1]-pa[1])*(pb[1]-pa[1]);
                    double d_aq2 = (pq[0]-pa[0])*(pq[0]-pa[0]) +
                                   (pq[1]-pa[1])*(pq[1]-pa[1]);
                    double d_bq2 = (pq[0]-pb[0])*(pq[0]-pb[0]) +
                                   (pq[1]-pb[1])*(pq[1]-pb[1]);
                    if (d_aq2 < d_ab2 && d_bq2 < d_ab2) {
                        if (max_inter > 0) {
                            inter_tri[0] = vq;
                            inter_edge[0] = -1;
                        }
                        return -2;  /* vertex on segment */
                    }
                }
            }
        }

        /* Determine which edge of adj the segment crosses next.
         * The segment enters adj through the shared edge with t.
         * It must exit through one of the other two edges. */
        int back_k = dt_find_adj_index(T, adj, t);
        if (back_k < 0) return -1;

        /* The two candidate exit edges */
        int e1 = (back_k + 1) % 3;
        int e2 = (back_k + 2) % 3;

        /* Edge e1 connects tri[(e1+1)%3] to tri[(e1+2)%3] */
        int e1_v0 = T->tri_verts[adj * 3 + (e1 + 1) % 3];
        int e1_v1 = T->tri_verts[adj * 3 + (e1 + 2) % 3];

        if (dt_segments_intersect(T, va, vb, e1_v0, e1_v1)) {
            t = adj;
            ek = e1;
        } else {
            t = adj;
            ek = e2;
        }
    }

    return num_inter;
}

/*  Test if quadrilateral (A, B, C, D) is strictly convex, where
 *  t1=(A,B,C) and t2 shares edge BC with D opposite.
 *
 *  The quad vertices in order are A, B, D, C.  For strict convexity,
 *  orient2d(A,B,D) > 0 and orient2d(C,D,A) > 0 ... but simpler:
 *  just check that D is strictly left of line A->C and A is strictly
 *  left of line D->B.
 *
 *  Actually the correct test: quad ABDC is convex if the diagonals
 *  AD and BC cross.  Which means A and D are on opposite sides of BC,
 *  AND B and C are on opposite sides of AD.  But since we know ABC
 *  is CCW and BCD (in t2) is CCW, we just need D to be strictly left
 *  of line A-B-... hmm.
 *
 *  Simplest correct test: flip is valid if orient2d(A,B,D)>0 AND
 *  orient2d(A,D,C)>0.  This ensures both resulting triangles ABD and
 *  ADC are CCW (non-degenerate).                                     */
static int quad_is_convex(const Triangulation *T,
                          int A, int B, int C, int D)
{
    double pa[2] = { T->vx[A], T->vy[A] };
    double pb[2] = { T->vx[B], T->vy[B] };
    double pc[2] = { T->vx[C], T->vy[C] };
    double pd[2] = { T->vx[D], T->vy[D] };

    return (orient2d(pa, pb, pd) > 0.0) && (orient2d(pa, pd, pc) > 0.0);
}

int dt_recover_constraint(Triangulation *T, int va, int vb)
{
    /* Guard: zero-length segment (e.g., from coincident boundary vertices) */
    if (va == vb) return DT_OK;

    /* If edge already exists, just mark constrained */
    {
        int et, ee;
        if (dt_find_edge(T, va, vb, &et, &ee)) {
            dt_mark_constrained(T, et, ee);
            return DT_OK;
        }
    }

    /* Collect intersecting edges */
    int max_inter = T->num_tris;
    int *inter_tri  = (int *)malloc((size_t)max_inter * sizeof(int));
    int *inter_edge = (int *)malloc((size_t)max_inter * sizeof(int));
    if (!inter_tri || !inter_edge) {
        free(inter_tri);
        free(inter_edge);
        return DT_ERR_ALLOC;
    }

    int num_inter = collect_intersecting_edges(T, va, vb,
                                               inter_tri, inter_edge,
                                               max_inter);

    /* Handle vertex-on-segment: split constraint */
    if (num_inter == -2) {
        int vk = inter_tri[0];
        free(inter_tri);
        free(inter_edge);
        int rc = dt_recover_constraint(T, va, vk);
        if (rc != DT_OK) return rc;
        return dt_recover_constraint(T, vk, vb);
    }

    if (num_inter < 0) {
        free(inter_tri);
        free(inter_edge);
        return DT_ERR_TOPOLOGY;
    }

    if (num_inter == 0) {
        /* Edge already exists (found during walk) */
        int et, ee;
        if (dt_find_edge(T, va, vb, &et, &ee))
            dt_mark_constrained(T, et, ee);
        free(inter_tri);
        free(inter_edge);
        return DT_OK;
    }

    /* --- Iteratively flip intersecting edges (Sloan's algorithm) --- */

    /* Build a work list of edge descriptors: (vertex_a, vertex_b) pairs
     * that still intersect segment (va,vb). */
    int work_cap = num_inter * 2 + 16;
    int *work_v0 = (int *)malloc((size_t)work_cap * sizeof(int));
    int *work_v1 = (int *)malloc((size_t)work_cap * sizeof(int));
    if (!work_v0 || !work_v1) {
        free(inter_tri); free(inter_edge);
        free(work_v0); free(work_v1);
        return DT_ERR_ALLOC;
    }

    int num_work = 0;
    for (int i = 0; i < num_inter; i++) {
        int t = inter_tri[i];
        int k = inter_edge[i];
        int ev0 = T->tri_verts[t * 3 + (k + 1) % 3];
        int ev1 = T->tri_verts[t * 3 + (k + 2) % 3];
        work_v0[num_work] = ev0;
        work_v1[num_work] = ev1;
        num_work++;
    }

    free(inter_tri);
    free(inter_edge);

    /* Track newly created edges for Delaunay restoration */
    int new_cap = work_cap;
    int *new_v0 = (int *)malloc((size_t)new_cap * sizeof(int));
    int *new_v1 = (int *)malloc((size_t)new_cap * sizeof(int));
    int num_new = 0;
    if (!new_v0 || !new_v1) {
        free(work_v0); free(work_v1);
        free(new_v0); free(new_v1);
        return DT_ERR_ALLOC;
    }

    int max_iterations = num_work * num_work + num_work * 10 + 100;
    int iteration = 0;

    while (num_work > 0 && iteration < max_iterations) {
        iteration++;

        /* Pop first edge from work list */
        int ev0 = work_v0[0];
        int ev1 = work_v1[0];
        /* Shift list down */
        num_work--;
        memmove(work_v0, work_v0 + 1, (size_t)num_work * sizeof(int));
        memmove(work_v1, work_v1 + 1, (size_t)num_work * sizeof(int));

        /* Find this edge in the triangulation */
        int et, ee;
        if (!dt_find_edge(T, ev0, ev1, &et, &ee)) {
            /* Edge no longer exists (already flipped away) -- skip */
            continue;
        }

        /* Don't flip constrained edges */
        if (T->tri_constrained[et * 3 + ee])
            continue;

        int t2 = T->tri_adj[et * 3 + ee];
        if (t2 < 0) continue;

        int k2 = dt_find_adj_index(T, t2, et);
        if (k2 < 0) continue;

        /* Vertices of the quadrilateral */
        int A = T->tri_verts[et * 3 + ee];   /* opposite in t1 */
        int B = T->tri_verts[et * 3 + (ee + 1) % 3];
        int C = T->tri_verts[et * 3 + (ee + 2) % 3];
        int D = T->tri_verts[t2 * 3 + k2];   /* opposite in t2 */

        /* Check convexity */
        if (!quad_is_convex(T, A, B, C, D)) {
            /* Non-convex: defer by pushing back to end of work list */
            if (num_work >= work_cap) {
                int nc = grow_cap(work_cap);
                int *nw0 = (int *)realloc(work_v0, (size_t)nc * sizeof(int));
                int *nw1 = (int *)realloc(work_v1, (size_t)nc * sizeof(int));
                if (!nw0 || !nw1) {
                    free(nw0 ? nw0 : work_v0);
                    free(nw1 ? nw1 : work_v1);
                    free(new_v0); free(new_v1);
                    return DT_ERR_ALLOC;
                }
                work_v0 = nw0; work_v1 = nw1; work_cap = nc;
            }
            work_v0[num_work] = ev0;
            work_v1[num_work] = ev1;
            num_work++;
            continue;
        }

        /* Flip edge (B,C) -> (A,D) */
        dt_flip_edge(T, et, ee);

        /* Check if the new edge (A,D) intersects segment (va,vb) */
        if (dt_segments_intersect(T, va, vb, A, D)) {
            /* Still intersecting -- put new edge in work list */
            if (num_work >= work_cap) {
                int nc = grow_cap(work_cap);
                int *nw0 = (int *)realloc(work_v0, (size_t)nc * sizeof(int));
                int *nw1 = (int *)realloc(work_v1, (size_t)nc * sizeof(int));
                if (!nw0 || !nw1) {
                    free(nw0 ? nw0 : work_v0);
                    free(nw1 ? nw1 : work_v1);
                    free(new_v0); free(new_v1);
                    return DT_ERR_ALLOC;
                }
                work_v0 = nw0; work_v1 = nw1; work_cap = nc;
            }
            work_v0[num_work] = A;
            work_v1[num_work] = D;
            num_work++;
        } else {
            /* Not intersecting -- record for Delaunay restoration */
            if (num_new >= new_cap) {
                new_cap = grow_cap(new_cap);
                new_v0 = (int *)realloc(new_v0, (size_t)new_cap * sizeof(int));
                new_v1 = (int *)realloc(new_v1, (size_t)new_cap * sizeof(int));
                if (!new_v0 || !new_v1) {
                    free(work_v0); free(work_v1);
                    free(new_v0);  free(new_v1);
                    return DT_ERR_ALLOC;
                }
            }
            new_v0[num_new] = A;
            new_v1[num_new] = D;
            num_new++;
        }
    }

    free(work_v0);
    free(work_v1);

    /* Mark the recovered edge as constrained */
    {
        int et, ee;
        if (dt_find_edge(T, va, vb, &et, &ee)) {
            dt_mark_constrained(T, et, ee);
        } else {
            /* Segment not recovered -- topology error */
            free(new_v0);
            free(new_v1);
            return DT_ERR_TOPOLOGY;
        }
    }

    /* --- Restore Delaunay property on non-constrained new edges --- */
    /* Use a simple iterative pass: flip any non-Delaunay, non-constrained
     * edge until no more flips are needed (Lawson's legalization).     */
    int changed = 1;
    int restore_iters = 0;
    int max_restore = num_new * num_new + num_new * 10 + 100;

    while (changed && restore_iters < max_restore) {
        changed = 0;
        restore_iters++;

        for (int i = 0; i < num_new; i++) {
            int ev0 = new_v0[i];
            int ev1 = new_v1[i];
            if (ev0 < 0) continue;  /* already removed */

            int et, ee;
            if (!dt_find_edge(T, ev0, ev1, &et, &ee)) continue;
            if (T->tri_constrained[et * 3 + ee]) continue;

            int adj = T->tri_adj[et * 3 + ee];
            if (adj < 0) continue;

            /* Delaunay test: check if opposite vertex in adj is inside
             * circumcircle of et */
            int ak = dt_find_adj_index(T, adj, et);
            if (ak < 0) continue;

            int v0 = T->tri_verts[et * 3 + 0];
            int v1 = T->tri_verts[et * 3 + 1];
            int v2 = T->tri_verts[et * 3 + 2];
            int vd = T->tri_verts[adj * 3 + ak];

            double pa[2] = { T->vx[v0], T->vy[v0] };
            double pb[2] = { T->vx[v1], T->vy[v1] };
            double pc[2] = { T->vx[v2], T->vy[v2] };
            double pd[2] = { T->vx[vd], T->vy[vd] };

            double ic = incircle(pa, pb, pc, pd);
            if (ic > 0.0) {
                /* Non-Delaunay -- check convexity before flipping */
                int A = T->tri_verts[et * 3 + ee];
                int B = T->tri_verts[et * 3 + (ee + 1) % 3];
                int C = T->tri_verts[et * 3 + (ee + 2) % 3];
                int D = vd;

                if (quad_is_convex(T, A, B, C, D)) {
                    dt_flip_edge(T, et, ee);
                    /* Update the edge record to the new edge */
                    new_v0[i] = A;
                    new_v1[i] = D;
                    changed = 1;
                }
            }
        }
    }

    free(new_v0);
    free(new_v1);

    return DT_OK;
}

/* ================================================================== */
/*  Domain classification -- flood fill for exterior + hole removal   */
/* ================================================================== */

int dt_remove_exterior(Triangulation *T,
                       const double *hole_seed_x,
                       const double *hole_seed_y,
                       int num_holes)
{
    /* Allocate classification array: 0=unvisited, 1=exterior, 2=hole */
    char *mark = (char *)calloc((size_t)T->num_tris, 1);
    if (!mark) return DT_ERR_ALLOC;

    /* BFS queue (static with dynamic fallback) */
    int queue_static[DT_STACK_STATIC];
    int *queue = queue_static;
    int q_head = 0, q_tail = 0;
    int q_cap = DT_STACK_STATIC;

    /* Macro-like function for queue push */
    #define QUEUE_PUSH(val) do { \
        if (q_tail >= q_cap) { \
            int nc = grow_cap(q_cap); \
            if (queue == queue_static) { \
                int *nq = (int *)malloc((size_t)nc * sizeof(int)); \
                if (!nq) { free(mark); return DT_ERR_ALLOC; } \
                memcpy(nq, queue, (size_t)q_tail * sizeof(int)); \
                queue = nq; \
            } else { \
                int *nq = (int *)realloc(queue, (size_t)nc * sizeof(int)); \
                if (!nq) { free(mark); free(queue); return DT_ERR_ALLOC; } \
                queue = nq; \
            } \
            q_cap = nc; \
        } \
        queue[q_tail++] = (val); \
    } while (0)

    /* --- Step 1: Flood fill exterior from super-triangle vertices --- */

    /* Find any live triangle containing a super-triangle vertex */
    for (int t = 0; t < T->num_tris; t++) {
        if (!T->tri_alive[t]) continue;
        int v0 = T->tri_verts[t * 3 + 0];
        int v1 = T->tri_verts[t * 3 + 1];
        int v2 = T->tri_verts[t * 3 + 2];
        if (dt_is_super(v0) || dt_is_super(v1) || dt_is_super(v2)) {
            if (mark[t] == 0) {
                mark[t] = 1;
                QUEUE_PUSH(t);
            }
        }
    }

    /* BFS: expand through non-constrained edges */
    while (q_head < q_tail) {
        int t = queue[q_head++];
        for (int k = 0; k < 3; k++) {
            if (T->tri_constrained[t * 3 + k]) continue;  /* stop at constraints */
            int adj = T->tri_adj[t * 3 + k];
            if (adj < 0) continue;
            if (!T->tri_alive[adj]) continue;
            if (mark[adj] != 0) continue;
            mark[adj] = 1;  /* exterior */
            QUEUE_PUSH(adj);
        }
    }

    /* --- Step 2: Flood fill holes --- */
    for (int h = 0; h < num_holes; h++) {
        /* Locate the triangle containing the hole seed point
         * (in shifted coordinates) */
        /* Seeds are already in shifted coordinates (caller shifts them) */
        double sx = hole_seed_x[h];
        double sy = hole_seed_y[h];

        int seed_tri = dt_locate_triangle(T, sx, sy, T->last_tri, NULL);
        if (seed_tri < 0) {
            /* Try brute force */
            seed_tri = locate_brute_force(T, sx, sy, NULL);
        }
        if (seed_tri < 0 || !T->tri_alive[seed_tri]) {
            if (queue != queue_static) free(queue);
            free(mark);
            return DT_ERR_LOCATE;
        }

        /* If already marked exterior, the seed is outside -- error */
        if (mark[seed_tri] == 1) {
            /* Seed point lands in exterior -- skip this hole with warning */
            fprintf(stderr, "[meshgen] Warning: hole seed %d (%.2f, %.2f) "
                    "lands in exterior region, skipping.\n",
                    h, hole_seed_x[h], hole_seed_y[h]);
            continue;
        }

        /* BFS from seed, marking as hole */
        q_head = q_tail = 0;
        mark[seed_tri] = 2;
        QUEUE_PUSH(seed_tri);

        while (q_head < q_tail) {
            int t = queue[q_head++];
            for (int k = 0; k < 3; k++) {
                if (T->tri_constrained[t * 3 + k]) continue;
                int adj = T->tri_adj[t * 3 + k];
                if (adj < 0) continue;
                if (!T->tri_alive[adj]) continue;
                if (mark[adj] != 0) continue;
                mark[adj] = 2;  /* hole */
                QUEUE_PUSH(adj);
            }
        }
    }

    /* --- Step 2b: Topology second pass for concave polygons ---
     *
     * The BFS from super-triangle vertices stops at constrained edges,
     * which is correct.  However, in concave polygons the BFS may fail
     * to reach some exterior triangles that are topologically isolated
     * from the super-triangle region (e.g., triangles that sit in a
     * concave "bay" and share no unconstrained edge with any super-
     * triangle-touching triangle).
     *
     * Fix: any surviving triangle (mark==0) that has at least one
     * non-constrained edge on the convex hull (adj==-1) cannot be
     * interior, because interior boundary edges only arise at constrained
     * polygon segments.  Mark all such triangles exterior and add them
     * to the BFS queue so their non-constrained neighbours can also be
     * removed transitively.
     */
    {
        /* Reset queue head/tail for a second BFS pass */
        q_head = q_tail = 0;

        for (int t = 0; t < T->num_tris; t++) {
            if (!T->tri_alive[t]) continue;
            if (mark[t] != 0) continue; /* already classified */

            for (int k = 0; k < 3; k++) {
                /* Unconstrained convex-hull edge: exterior triangle */
                if (T->tri_adj[t * 3 + k] == DT_ADJ_BOUNDARY &&
                    !T->tri_constrained[t * 3 + k]) {
                    mark[t] = 1; /* exterior */
                    QUEUE_PUSH(t);
                    break;
                }
            }
        }

        /* Propagate through non-constrained edges */
        while (q_head < q_tail) {
            int t = queue[q_head++];
            for (int k = 0; k < 3; k++) {
                if (T->tri_constrained[t * 3 + k]) continue;
                int adj = T->tri_adj[t * 3 + k];
                if (adj < 0) continue;
                if (!T->tri_alive[adj]) continue;
                if (mark[adj] != 0) continue;
                mark[adj] = 1; /* exterior */
                QUEUE_PUSH(adj);
            }
        }
    }

    #undef QUEUE_PUSH

    /* --- Step 3: Delete exterior and hole triangles --- */

    /* First, update adjacency of surviving triangles: any edge that
     * borders a deleted triangle becomes a boundary edge (-1). */
    for (int t = 0; t < T->num_tris; t++) {
        if (!T->tri_alive[t]) continue;
        if (mark[t] == 1 || mark[t] == 2) {
            /* This triangle will be deleted.  Update its surviving
             * neighbors to point to -1 for the shared edge. */
            for (int k = 0; k < 3; k++) {
                int adj = T->tri_adj[t * 3 + k];
                if (adj >= 0 && T->tri_alive[adj] && mark[adj] == 0) {
                    int ak = dt_find_adj_index(T, adj, t);
                    if (ak >= 0)
                        T->tri_adj[adj * 3 + ak] = DT_ADJ_BOUNDARY;
                }
            }
            dt_delete_tri(T, t);
        }
    }

    /* Update vert_tri for surviving vertices -- point to a live triangle */
    for (int t = 0; t < T->num_tris; t++) {
        if (!T->tri_alive[t]) continue;
        for (int k = 0; k < 3; k++) {
            int v = T->tri_verts[t * 3 + k];
            if (v >= 0) T->vert_tri[v] = t;
        }
    }

    if (queue != queue_static) free(queue);
    free(mark);

    return DT_OK;
}

/* ================================================================== */
/*  Topology validation (debug builds)                                */
/* ================================================================== */

int dt_validate(const Triangulation *T)
{
    if (!T) return DT_ERR_TOPOLOGY;

    for (int t = 0; t < T->num_tris; t++) {
        if (!T->tri_alive[t]) continue;

        int v0 = T->tri_verts[t * 3 + 0];
        int v1 = T->tri_verts[t * 3 + 1];
        int v2 = T->tri_verts[t * 3 + 2];

        /* Check 1: valid vertex indices */
        if (v0 < 0 || v0 >= T->num_verts ||
            v1 < 0 || v1 >= T->num_verts ||
            v2 < 0 || v2 >= T->num_verts)
        {
            fprintf(stderr, "[dt_validate] Triangle %d has invalid vertex "
                    "indices: %d %d %d\n", t, v0, v1, v2);
            return DT_ERR_TOPOLOGY;
        }

        /* Check 2: CCW orientation */
        {
            double pa[2] = { T->vx[v0], T->vy[v0] };
            double pb[2] = { T->vx[v1], T->vy[v1] };
            double pc[2] = { T->vx[v2], T->vy[v2] };
            double o = orient2d(pa, pb, pc);
            if (o <= 0.0) {
                fprintf(stderr, "[dt_validate] Triangle %d (%d,%d,%d) is "
                        "not CCW (orient2d = %e)\n", t, v0, v1, v2, o);
                return DT_ERR_TOPOLOGY;
            }
        }

        /* Check 3: neighbour symmetry and shared-edge consistency */
        for (int k = 0; k < 3; k++) {
            int adj = T->tri_adj[t * 3 + k];
            if (adj == DT_ADJ_BOUNDARY) continue;
            if (adj < 0 || adj >= T->num_tris) {
                fprintf(stderr, "[dt_validate] Triangle %d edge %d has "
                        "out-of-range neighbor %d\n", t, k, adj);
                return DT_ERR_TOPOLOGY;
            }
            if (!T->tri_alive[adj]) {
                fprintf(stderr, "[dt_validate] Triangle %d edge %d points "
                        "to dead triangle %d\n", t, k, adj);
                return DT_ERR_TOPOLOGY;
            }

            /* Symmetry: adj must point back to t */
            int ak = dt_find_adj_index(T, adj, t);
            if (ak < 0) {
                fprintf(stderr, "[dt_validate] Triangle %d edge %d -> "
                        "neighbor %d does not point back\n", t, k, adj);
                return DT_ERR_TOPOLOGY;
            }

            /* Shared edge vertices must match (reversed order) */
            int e_v0 = T->tri_verts[t * 3 + (k + 1) % 3];
            int e_v1 = T->tri_verts[t * 3 + (k + 2) % 3];
            int a_v0 = T->tri_verts[adj * 3 + (ak + 1) % 3];
            int a_v1 = T->tri_verts[adj * 3 + (ak + 2) % 3];
            if (!((e_v0 == a_v0 && e_v1 == a_v1) ||
                  (e_v0 == a_v1 && e_v1 == a_v0)))
            {
                fprintf(stderr, "[dt_validate] Triangle %d edge %d shares "
                        "vertices (%d,%d) but neighbor %d edge %d has "
                        "(%d,%d)\n", t, k, e_v0, e_v1, adj, ak, a_v0, a_v1);
                return DT_ERR_TOPOLOGY;
            }

            /* Constraint flag symmetry */
            if (T->tri_constrained[t * 3 + k] !=
                T->tri_constrained[adj * 3 + ak])
            {
                fprintf(stderr, "[dt_validate] Constraint flag mismatch: "
                        "tri %d edge %d = %d, tri %d edge %d = %d\n",
                        t, k, T->tri_constrained[t * 3 + k],
                        adj, ak, T->tri_constrained[adj * 3 + ak]);
                return DT_ERR_TOPOLOGY;
            }
        }

        /* Check 4: Delaunay property on non-constrained edges */
        for (int k = 0; k < 3; k++) {
            if (T->tri_constrained[t * 3 + k]) continue;
            int adj = T->tri_adj[t * 3 + k];
            if (adj < 0) continue;
            if (!T->tri_alive[adj]) continue;

            int ak = dt_find_adj_index(T, adj, t);
            if (ak < 0) continue;

            /* Opposite vertex in the neighbor */
            int vd = T->tri_verts[adj * 3 + ak];

            /* Skip if any vertex is a super-triangle vertex (these
             * violate Delaunay trivially near the boundary) */
            if (dt_is_super(v0) || dt_is_super(v1) || dt_is_super(v2) ||
                dt_is_super(vd))
                continue;

            double pa[2] = { T->vx[v0], T->vy[v0] };
            double pb[2] = { T->vx[v1], T->vy[v1] };
            double pc[2] = { T->vx[v2], T->vy[v2] };
            double pd[2] = { T->vx[vd], T->vy[vd] };

            double ic = incircle(pa, pb, pc, pd);
            if (ic > 0.0) {
                fprintf(stderr, "[dt_validate] Delaunay violation: vertex "
                        "%d is inside circumcircle of triangle %d "
                        "(%d,%d,%d), incircle = %e\n",
                        vd, t, v0, v1, v2, ic);
                return DT_ERR_TOPOLOGY;
            }
        }
    }

    /* Check 5: vert_tri consistency -- each vertex's vert_tri
     * should point to a live triangle containing that vertex */
    for (int v = 0; v < T->num_verts; v++) {
        int vt = T->vert_tri[v];
        if (vt < 0) continue;  /* vertex may be unused after removal */
        if (vt >= T->num_tris || !T->tri_alive[vt]) {
            /* vert_tri points to a dead triangle -- try to find a live one */
            /* This is a soft warning, not necessarily a fatal error */
            continue;
        }
        if (find_vert_index(T, vt, v) < 0) {
            fprintf(stderr, "[dt_validate] vert_tri[%d] = %d but triangle "
                    "%d does not contain vertex %d\n", v, vt, vt, v);
            return DT_ERR_TOPOLOGY;
        }
    }

    return DT_OK;
}

#endif /* SWMM2D_MESH_GENERATION */
