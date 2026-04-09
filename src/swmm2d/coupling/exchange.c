/**
 * @file exchange.c
 * @brief Head-dependent weir/orifice exchange equations for 1D-2D coupling.
 */

#include "exchange.h"
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

static const double GRAVITY = 9.81;
static const double SQRT_2G = 4.4294469180700204;  /* sqrt(2 * 9.81) */

/* ---- Defaults ----------------------------------------------------------- */

ExchangeParams exchange_default_params(void)
{
    ExchangeParams p;
    p.C_w              = 0.40;
    p.C_d_surcharge    = 0.60;
    p.C_d_drainage     = 0.15;
    p.relaxation       = 0.6;
    p.transition_depth = 0.01;
    return p;
}

/* ---- Exchange flow computation ------------------------------------------ */

double exchange_compute_flow(
    double H_1d,
    double H_2d,
    double Z_crest,
    double weir_length,
    double orifice_area,
    const ExchangeParams *params)
{
    double h_up, h_down, C_d;
    double Q_weir, Q_orifice, Q;
    double submergence, d_trans;
    double w;
    int surcharging;  /* 1 = 1D→2D, 0 = 2D→1D */

    /* No exchange if both below crest */
    if (H_1d <= Z_crest && H_2d <= Z_crest)
        return 0.0;

    /* Determine flow direction: higher head drives the flow */
    if (H_1d >= H_2d) {
        surcharging = 1;
        h_up   = H_1d;
        h_down = H_2d;
        C_d    = params->C_d_surcharge;
    } else {
        surcharging = 0;
        h_up   = H_2d;
        h_down = H_1d;
        C_d    = params->C_d_drainage;
    }

    /* Free weir flow: upstream above crest, downstream below crest */
    if (h_down <= Z_crest) {
        Q = params->C_w * weir_length * SQRT_2G
            * pow(h_up - Z_crest, 1.5);
        return surcharging ? Q : -Q;
    }

    /* Both above crest: blend between weir and orifice based on submergence */
    /* submergence = (h_down - Z_crest) / (h_up - Z_crest) in [0, 1] */
    /* When submergence is low → weir-like, when high → orifice */

    /* Weir flow (as if downstream were at crest) */
    Q_weir = params->C_w * weir_length * SQRT_2G
             * pow(h_up - Z_crest, 1.5);

    /* Orifice flow (head difference) */
    Q_orifice = C_d * orifice_area * sqrt(2.0 * GRAVITY * (h_up - h_down));

    /* Guard against division by zero when h_up is at crest */
    if (h_up - Z_crest < 1e-12)
        return surcharging ? Q_weir : -Q_weir;

    /* Submergence ratio for transition */
    submergence = (h_down - Z_crest) / (h_up - Z_crest);

    /* Transition zone: smooth cosine blend */
    d_trans = params->transition_depth;
    if (d_trans <= 0.0) d_trans = 0.01;

    /* Normalize submergence to [0,1] range over transition depth fraction */
    /* Use submergence ratio directly: 0 = free weir, 1 = fully submerged */
    if (submergence <= 0.0) {
        Q = Q_weir;
    } else if (submergence >= 1.0) {
        Q = Q_orifice;
    } else {
        /* Cosine blend: w=0 at submergence=0, w=1 at submergence=1 */
        w = 0.5 * (1.0 - cos(M_PI * submergence));
        Q = (1.0 - w) * Q_weir + w * Q_orifice;
    }

    return surcharging ? Q : -Q;
}

/* ---- Under-relaxation --------------------------------------------------- */

double exchange_relax(double Q_new, double Q_prev, double alpha)
{
    return alpha * Q_new + (1.0 - alpha) * Q_prev;
}
