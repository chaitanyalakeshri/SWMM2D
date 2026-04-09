/**
 * @file solver.h
 * @brief 2D shallow water equations solver for SWMM2D.
 *
 * Cell-centered finite volume method on unstructured triangular meshes.
 * HLLC approximate Riemann solver with hydrostatic reconstruction.
 * Forward Euler time integration with CFL-adaptive time stepping.
 * Semi-implicit Manning friction.
 *
 * All GPU data is FP32. Simulation time is tracked in FP64 on the host.
 *
 * Typical usage:
 *   Solver2D_Params params = solver2d_default_params();
 *   solver2d_init(mesh, gpu, &params, &solver);
 *   solver2d_set_state(solver, h0, hu0, hv0);
 *   solver2d_set_bc_values(solver, bc_vals);
 *   while (solver2d_get_time(solver) < t_end) {
 *       solver2d_advance(solver, t_end, &steps);
 *       solver2d_read_state(solver);
 *       // use solver2d_get_depth(solver) etc.
 *   }
 *   solver2d_destroy(&solver);
 */

#ifndef SWMM2D_SOLVER_H
#define SWMM2D_SOLVER_H

#include "../mesh/mesh.h"
#include "../gpu/gpu.h"

/* ---- Error codes -------------------------------------------------------- */

#define SOLVER_OK              0
#define SOLVER_ERR_NULL_PTR   -1
#define SOLVER_ERR_ALLOC      -2
#define SOLVER_ERR_GPU        -3
#define SOLVER_ERR_BUILD      -4
#define SOLVER_ERR_STATE      -5
#define SOLVER_ERR_INVALID    -6

/* ---- Computed variable IDs ---------------------------------------------- */

#define SOLVER_VAR_VELOCITY_X    0   /**< u = hu / h  (0 if dry)           */
#define SOLVER_VAR_VELOCITY_Y    1   /**< v = hv / h  (0 if dry)           */
#define SOLVER_VAR_SPEED         2   /**< sqrt(u^2 + v^2)                  */
#define SOLVER_VAR_FROUDE        3   /**< speed / sqrt(g*h) (0 if dry)     */
#define SOLVER_VAR_WSE           4   /**< Water surface elevation: h + z   */

/* ---- Solver parameters -------------------------------------------------- */

/**
 * Solver configuration parameters.
 * Use solver2d_default_params() to get defaults, then modify as needed.
 */
typedef struct {
    float  cfl;             /**< CFL number for adaptive time stepping      */
    float  h_dry;           /**< Wet/dry threshold depth (m)                */
    float  max_dt;          /**< Maximum allowed time step (s)              */
    float  min_dt;          /**< Minimum allowed time step (s)              */
    float  gravity;         /**< Gravitational acceleration (m/s^2)         */
} Solver2D_Params;

/* ---- Opaque solver handle ----------------------------------------------- */

/** Forward declaration. Full definition is in solver.c. */
typedef struct Solver2D_S Solver2D;

/* ---- Lifecycle ---------------------------------------------------------- */

/**
 * Return default solver parameters.
 * CFL=0.5, h_dry=1e-4, max_dt=10.0, min_dt=1e-8, gravity=9.81.
 */
Solver2D_Params solver2d_default_params(void);

/**
 * Initialise the 2D solver.
 *
 * Compiles GPU kernels, allocates all device and host buffers, and uploads
 * mesh geometry to the GPU. The mesh must be fully constructed (connectivity,
 * geometry, ghost cells) before calling this.
 *
 * @param mesh   Fully constructed Mesh2D (not modified; solver holds a const reference).
 * @param gpu    Initialised GPU context (solver enqueues work on it).
 * @param params Solver parameters. If NULL, defaults are used.
 * @param out    Receives the solver handle on success.
 * @return SOLVER_OK on success, or a negative error code.
 */
int solver2d_init(const Mesh2D *mesh, GPU_Context *gpu,
                  const Solver2D_Params *params, Solver2D **out);

/**
 * Free all solver resources. Sets *solver to NULL.
 */
void solver2d_destroy(Solver2D **solver);

/* ---- State management --------------------------------------------------- */

/**
 * Upload initial condition to the GPU.
 *
 * @param h   Initial water depth per cell [num_cells].
 * @param hu  Initial x-momentum per cell [num_cells] (can be NULL for zero).
 * @param hv  Initial y-momentum per cell [num_cells] (can be NULL for zero).
 * @return SOLVER_OK on success.
 */
int solver2d_set_state(Solver2D *solver,
                       const float *h, const float *hu, const float *hv);

/**
 * Set boundary condition values for ghost cells.
 *
 * @param values  Interleaved [num_ghost_cells * 2]: (h_prescribed, q_prescribed)
 *                per ghost cell. For WALL/NORMAL BCs these are ignored.
 * @return SOLVER_OK on success.
 */
int solver2d_set_bc_values(Solver2D *solver, const float *values);

/* ---- Time stepping ------------------------------------------------------ */

/**
 * Perform a single time step.
 *
 * Computes the CFL-limited dt, runs ghost/flux/update kernels,
 * and advances simulation time.
 *
 * @param out_dt  If non-NULL, receives the time step size used.
 * @return SOLVER_OK on success.
 */
int solver2d_step(Solver2D *solver, float *out_dt);

/**
 * Advance the simulation to a target time, taking as many steps as needed.
 *
 * The last step is clamped so that sim_time == target_time exactly.
 *
 * @param target_time  Target simulation time (seconds, FP64).
 * @param out_steps    If non-NULL, receives the number of steps taken.
 * @return SOLVER_OK on success.
 */
int solver2d_advance(Solver2D *solver, double target_time, int *out_steps);

/* ---- Result readback ---------------------------------------------------- */

/**
 * Read h, hu, hv from GPU to host staging buffers.
 *
 * After this call, solver2d_get_depth/hu/hv return valid pointers.
 * The staging buffers remain valid until the next solver2d_step or
 * solver2d_destroy call.
 *
 * @return SOLVER_OK on success.
 */
int solver2d_read_state(Solver2D *solver);

/**
 * Get pointer to host-side water depth array [num_cells].
 * Only valid after solver2d_read_state().
 */
const float *solver2d_get_depth(const Solver2D *solver);

/**
 * Get pointer to host-side x-momentum array [num_cells].
 * Only valid after solver2d_read_state().
 */
const float *solver2d_get_hu(const Solver2D *solver);

/**
 * Get pointer to host-side y-momentum array [num_cells].
 * Only valid after solver2d_read_state().
 */
const float *solver2d_get_hv(const Solver2D *solver);

/**
 * Compute a derived variable from the current host-side state.
 *
 * Must be called after solver2d_read_state(). Uses SOLVER_VAR_* constants.
 *
 * @param var_id  Variable identifier (SOLVER_VAR_VELOCITY_X, etc.).
 * @param out     Output array [num_cells], caller-allocated.
 * @return SOLVER_OK on success, SOLVER_ERR_INVALID for unknown var_id.
 */
int solver2d_compute_variable(const Solver2D *solver, int var_id, float *out);

/**
 * Get current simulation time (FP64).
 */
double solver2d_get_time(const Solver2D *solver);

#endif /* SWMM2D_SOLVER_H */
