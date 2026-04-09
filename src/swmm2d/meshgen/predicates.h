/*  predicates.h — Robust geometric predicates for 2D triangulation
 *
 *  Provides exact orient2d() and incircle() predicates using adaptive-precision
 *  floating-point arithmetic.  This is Jonathan Richard Shewchuk's original
 *  public-domain implementation (predicates.c, May 18, 1996).
 *
 *  Reference:
 *      Jonathan Richard Shewchuk, "Adaptive Precision Floating-Point Arithmetic
 *      and Fast Robust Geometric Predicates", Discrete & Computational Geometry
 *      18(3):305-363, October 1997.
 *
 *  SPDX-License-Identifier: Public-domain
 *
 *  IMPORTANT: predicates.c MUST be compiled with FP contraction disabled:
 *    - MSVC:      /fp:strict
 *    - GCC/Clang: -ffp-contract=off
 *  FMA instructions break the error-free TwoProduct transformation.
 */

#ifndef SWMM2D_PREDICATES_H
#define SWMM2D_PREDICATES_H

/*  exactinit() — Initialize error bound constants.
 *  Must be called exactly once before any predicate use. */
void exactinit();

/*  orient2d(pa, pb, pc) — Orientation test.
 *
 *  Returns a positive value if the points pa, pb, and pc occur in
 *  counterclockwise order; a negative value if they occur in clockwise
 *  order; and zero if they are collinear.
 *
 *  Each point is a double[2]: point[0] = x, point[1] = y.
 */
double orient2d(double *pa, double *pb, double *pc);

/*  incircle(pa, pb, pc, pd) — In-circle test.
 *
 *  Returns a positive value if the point pd lies inside the circle
 *  passing through pa, pb, and pc (which must be in counterclockwise
 *  order); a negative value if pd lies outside; and zero if all four
 *  points are cocircular.
 *
 *  Each point is a double[2]: point[0] = x, point[1] = y.
 */
double incircle(double *pa, double *pb, double *pc, double *pd);

#endif /* SWMM2D_PREDICATES_H */
