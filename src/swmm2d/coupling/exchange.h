/**
 * @file exchange.h
 * @brief Head-dependent weir/orifice exchange equations for 1D-2D coupling.
 *
 * Computes exchange flow between a 1D sewer node and a 2D surface cell
 * based on hydraulic head difference, using calibrated weir and orifice
 * equations with four flow regimes and smooth cosine transition.
 *
 * Default coefficients from Rubinato et al. (2017) experimental calibration:
 *   C_w = 0.40 (weir discharge coefficient)
 *   C_d_surcharge = 0.60 (orifice, sewer→surface)
 *   C_d_drainage  = 0.15 (orifice, surface→sewer — much lower than surcharge)
 *
 * References:
 *   Russo, Gomez, Djordjevic (2017) — J. Hydrology
 *   Rubinato et al. (2017) — J. Hydrology
 */

#ifndef SWMM2D_EXCHANGE_H
#define SWMM2D_EXCHANGE_H

/* ---- Exchange parameters ------------------------------------------------ */

typedef struct {
    double C_w;              /**< Weir discharge coefficient (default 0.40)    */
    double C_d_surcharge;    /**< Orifice coeff, sewer→surface (default 0.60)  */
    double C_d_drainage;     /**< Orifice coeff, surface→sewer (default 0.15)  */
    double relaxation;       /**< Under-relaxation factor α (default 0.6)      */
    double transition_depth; /**< Guard value: if <= 0, defaults to 0.01. The
                                  actual weir/orifice transition uses submergence
                                  ratio directly, not this depth range. */
} ExchangeParams;

/**
 * Return default exchange parameters.
 * C_w=0.40, C_d_surcharge=0.60, C_d_drainage=0.15, relaxation=0.6,
 * transition_depth=0.01.
 */
ExchangeParams exchange_default_params(void);

/* ---- Exchange flow computation ------------------------------------------ */

/**
 * Compute exchange flow between a 1D node and a 2D surface cell.
 *
 * Four flow regimes with smooth cosine transition between weir and orifice:
 *
 * 1. Free weir surcharge (H_1d > Z_crest, H_2d < Z_crest):
 *    Q = +C_w * L * sqrt(2g) * (H_1d - Z_crest)^1.5
 *
 * 2. Submerged orifice surcharge (both > Z_crest, H_1d > H_2d):
 *    Q = +C_d_s * A * sqrt(2g * (H_1d - H_2d))
 *
 * 3. Free weir drainage (H_2d > Z_crest, H_1d < Z_crest):
 *    Q = -C_w * L * sqrt(2g) * (H_2d - Z_crest)^1.5
 *
 * 4. Submerged orifice drainage (both > Z_crest, H_2d > H_1d):
 *    Q = -C_d_d * A * sqrt(2g * (H_2d - H_1d))
 *
 * Positive Q = 1D→2D (surcharge). Negative Q = 2D→1D (drainage).
 *
 * @param H_1d          1D hydraulic head (m): invert + depth.
 * @param H_2d          2D water surface elevation (m): bed_z + depth.
 * @param Z_crest       Manhole rim elevation (m): invert + full_depth.
 * @param weir_length   Effective weir perimeter = π * D_manhole (m).
 * @param orifice_area  Manhole opening area = π/4 * D² (m²).
 * @param params        Exchange parameters (coefficients).
 * @return Exchange flow in m³/s.
 */
double exchange_compute_flow(
    double H_1d,
    double H_2d,
    double Z_crest,
    double weir_length,
    double orifice_area,
    const ExchangeParams *params
);

/**
 * Apply under-relaxation to exchange flow.
 *
 * Q_relaxed = α * Q_new + (1 - α) * Q_prev
 *
 * @param Q_new   Current computed exchange flow (m³/s).
 * @param Q_prev  Previous time step exchange flow (m³/s).
 * @param alpha   Relaxation factor (0 < α ≤ 1). α=1 means no relaxation.
 * @return Relaxed exchange flow (m³/s).
 */
double exchange_relax(double Q_new, double Q_prev, double alpha);

#endif /* SWMM2D_EXCHANGE_H */
