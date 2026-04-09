/**
 * @file coupling.h
 * @brief 1D-2D coupled flood simulation orchestrator.
 *
 * Drives both the 1D SWMM drainage engine and the 2D SWE surface solver,
 * computing head-dependent exchange flow at manhole coupling points.
 *
 * The orchestrator:
 *   1. Parses config, initializes both engines and spatial mapping
 *   2. Runs a time-stepping loop: 1D step → 2D subcycle with exchange
 *   3. Tracks volume conservation in FP64
 *   4. Writes 2D results at report intervals
 *
 * Exchange is computed per 2D substep using weir/orifice equations
 * (see exchange.h) with under-relaxation and flow capping for stability.
 */

#ifndef SWMM2D_COUPLING_H
#define SWMM2D_COUPLING_H

#include "config_parser.h"
#include "exchange.h"
#include "spatial_map.h"
#include "../unit_convert.h"

/* ---- Error codes -------------------------------------------------------- */

#define COUPLING_OK              0
#define COUPLING_ERR_NULL       -40
#define COUPLING_ERR_CONFIG     -41
#define COUPLING_ERR_SWMM       -42
#define COUPLING_ERR_MESH       -43
#define COUPLING_ERR_SOLVER     -44
#define COUPLING_ERR_SPATIAL    -45
#define COUPLING_ERR_ALLOC      -46
#define COUPLING_ERR_IO         -47

/* ---- Coupled node (runtime data per coupling point) --------------------- */

typedef struct {
    int    node_1d_index;    /**< SWMM node index                          */
    int    cell_2d_index;    /**< 2D mesh cell index (-1 if not in mesh)   */
    double node_x, node_y;  /**< Coordinates from .inp                    */
    double invert_elev;      /**< Node invert elevation (m, converted)     */
    double rim_elev;         /**< Manhole rim = invert + full_depth (m)    */
    double manhole_diam;     /**< Manhole diameter (m)                     */
    double area;             /**< π/4 * D²                                 */
    double weir_length;      /**< π * D                                    */
    double prev_Q;           /**< Previous exchange flow for relaxation    */
    double vol_exchanged;    /**< Cumulative exchange volume (FP64, m³)    */
} CoupledNode;

/* ---- Volume balance tracking -------------------------------------------- */

typedef struct {
    double vol_1d_to_2d;     /**< Total volume transferred 1D→2D (m³)     */
    double vol_2d_to_1d;     /**< Total volume transferred 2D→1D (m³)     */
    double vol_2d_surface;   /**< Current 2D surface volume (m³)           */
} VolumeBalance;

/* ---- Opaque coupling handle --------------------------------------------- */

typedef struct Coupling_S Coupling;

/* ---- Public API --------------------------------------------------------- */

/**
 * Initialize the coupled simulation.
 *
 * Parses config, opens SWMM, reads mesh, initializes 2D solver,
 * builds spatial map, sets up coupled nodes, disables SWMM ponding
 * at coupled nodes.
 *
 * @param config  Parsed configuration.
 * @param out     Receives the coupling handle on success.
 * @return COUPLING_OK on success, or a negative error code.
 */
int coupling_init(const CoupledConfig *config, Coupling **out);

/**
 * Run the coupled simulation to completion.
 *
 * Loops until SWMM signals end of simulation:
 *   1. Inject net drainage as lateral inflow
 *   2. Advance 1D one routing step
 *   3. Read 1D heads at coupled nodes
 *   4. Subcycle 2D with per-substep exchange recomputation
 *   5. Write results at report intervals
 *
 * @param coupling  The coupling handle.
 * @return COUPLING_OK on success, or a negative error code.
 */
int coupling_run(Coupling *coupling);

/**
 * Get the volume balance summary.
 *
 * @param coupling  The coupling handle.
 * @param balance   Receives the volume balance data.
 */
void coupling_get_balance(const Coupling *coupling, VolumeBalance *balance);

/**
 * Destroy the coupling handle and clean up all resources.
 *
 * Calls swmm_end, swmm_close, destroys 2D solver, mesh, GPU, spatial map,
 * and result writer.
 *
 * @param coupling  Pointer to coupling handle. Set to NULL after destroy.
 */
void coupling_destroy(Coupling **coupling);

#endif /* SWMM2D_COUPLING_H */
