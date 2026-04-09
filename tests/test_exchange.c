/**
 * @file test_exchange.c
 * @brief Unit tests for coupling/exchange module.
 *
 * Tests the weir/orifice exchange equations, regime transitions,
 * bidirectional flow, and under-relaxation.
 */

#include <stdio.h>
#include <math.h>
#include "exchange.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

static int tests_run = 0;
static int tests_passed = 0;

#define ASSERT_NEAR(a, b, tol, msg) do { \
    tests_run++; \
    if (fabs((a) - (b)) < (tol)) { tests_passed++; } \
    else { printf("  FAIL: %s: expected %.10g, got %.10g\n", msg, (double)(b), (double)(a)); } \
} while(0)

#define ASSERT_GT(a, b, msg) do { \
    tests_run++; \
    if ((a) > (b)) { tests_passed++; } \
    else { printf("  FAIL: %s: expected > %.10g, got %.10g\n", msg, (double)(b), (double)(a)); } \
} while(0)

#define ASSERT_LT(a, b, msg) do { \
    tests_run++; \
    if ((a) < (b)) { tests_passed++; } \
    else { printf("  FAIL: %s: expected < %.10g, got %.10g\n", msg, (double)(b), (double)(a)); } \
} while(0)

/* Manhole geometry for a 1m diameter manhole */
static const double D = 1.0;  /* diameter in meters */

static double weir_len(void) { return M_PI * D; }
static double orif_area(void) { return M_PI / 4.0 * D * D; }

/* ---- Test: no exchange when both below crest ---------------------------- */

static void test_no_exchange_below_crest(void)
{
    ExchangeParams p = exchange_default_params();
    double Q;

    printf("test_no_exchange_below_crest...\n");

    /* Both H_1d and H_2d below Z_crest */
    Q = exchange_compute_flow(9.0, 9.5, 10.0, weir_len(), orif_area(), &p);
    ASSERT_NEAR(Q, 0.0, 1e-15, "both below crest");

    /* Exactly at crest */
    Q = exchange_compute_flow(10.0, 10.0, 10.0, weir_len(), orif_area(), &p);
    ASSERT_NEAR(Q, 0.0, 1e-10, "both at crest");
}

/* ---- Test: free weir surcharge (1D→2D) ---------------------------------- */

static void test_free_weir_surcharge(void)
{
    ExchangeParams p = exchange_default_params();
    double Q;

    printf("test_free_weir_surcharge...\n");

    /* H_1d above crest, H_2d below crest */
    Q = exchange_compute_flow(11.0, 9.0, 10.0, weir_len(), orif_area(), &p);
    ASSERT_GT(Q, 0.0, "surcharge Q > 0 (1D->2D)");

    /* Verify formula: Q = C_w * L * sqrt(2g) * (H_1d - Z_crest)^1.5 */
    {
        double expected = 0.40 * weir_len() * sqrt(2.0 * 9.81) * pow(1.0, 1.5);
        ASSERT_NEAR(Q, expected, 1e-6, "free weir surcharge formula");
    }
}

/* ---- Test: free weir drainage (2D→1D) ----------------------------------- */

static void test_free_weir_drainage(void)
{
    ExchangeParams p = exchange_default_params();
    double Q;

    printf("test_free_weir_drainage...\n");

    /* H_2d above crest, H_1d below crest */
    Q = exchange_compute_flow(9.0, 11.0, 10.0, weir_len(), orif_area(), &p);
    ASSERT_LT(Q, 0.0, "drainage Q < 0 (2D->1D)");

    /* Magnitude should match weir formula */
    {
        double expected = -0.40 * weir_len() * sqrt(2.0 * 9.81) * pow(1.0, 1.5);
        ASSERT_NEAR(Q, expected, 1e-6, "free weir drainage formula");
    }
}

/* ---- Test: submerged orifice -------------------------------------------- */

static void test_submerged_orifice(void)
{
    ExchangeParams p = exchange_default_params();
    double Q_surcharge, Q_drainage;

    printf("test_submerged_orifice...\n");

    /* Both above crest, with H_1d > H_2d: submerged surcharge */
    /* Set large submergence so we're fully in orifice regime */
    Q_surcharge = exchange_compute_flow(12.0, 11.99, 10.0,
                                         weir_len(), orif_area(), &p);
    ASSERT_GT(Q_surcharge, 0.0, "submerged surcharge Q > 0");

    /* Both above crest, with H_2d > H_1d: submerged drainage */
    Q_drainage = exchange_compute_flow(11.99, 12.0, 10.0,
                                        weir_len(), orif_area(), &p);
    ASSERT_LT(Q_drainage, 0.0, "submerged drainage Q < 0");

    /* Asymmetric coefficients: surcharge should have higher magnitude
     * for the same head difference (C_d_surcharge=0.60 > C_d_drainage=0.15) */
    ASSERT_GT(fabs(Q_surcharge), fabs(Q_drainage),
              "surcharge magnitude > drainage magnitude");

    /* Verify exact orifice formula for surcharge case.
     * H_1d=12.0, H_2d=11.99, Z_crest=10.0 → submergence=1.99/2.0=0.995
     * Nearly fully submerged, so compute the blended expected value. */
    {
        double dH = 12.0 - 11.99;  /* 0.01 */
        double h_up_above = 12.0 - 10.0;  /* 2.0 */
        double sub = (11.99 - 10.0) / h_up_above;  /* 0.995 */
        double w_blend = 0.5 * (1.0 - cos(M_PI * sub));
        double Q_w = 0.40 * weir_len() * sqrt(2.0 * 9.81) * pow(h_up_above, 1.5);
        double Q_o = 0.60 * orif_area() * sqrt(2.0 * 9.81 * dH);
        double expected = (1.0 - w_blend) * Q_w + w_blend * Q_o;
        ASSERT_NEAR(Q_surcharge, expected, 1e-6,
                    "submerged surcharge exact formula");
    }
}

/* ---- Test: explicit orifice asymmetry ----------------------------------- */

static void test_orifice_asymmetry(void)
{
    ExchangeParams p = exchange_default_params();
    double Q_surcharge, Q_drainage;
    double ratio_expected, ratio_actual;

    printf("test_orifice_asymmetry...\n");

    /* Same head difference in both directions, fully submerged regime.
     * H high=12.0, H low=11.5, Z_crest=10.0
     * submergence = (11.5-10)/(12-10) = 0.75 → blended, but C_d differs */
    Q_surcharge = exchange_compute_flow(12.0, 11.5, 10.0,
                                         weir_len(), orif_area(), &p);
    Q_drainage  = exchange_compute_flow(11.5, 12.0, 10.0,
                                         weir_len(), orif_area(), &p);

    /* Both should be nonzero with opposite signs */
    ASSERT_GT(Q_surcharge, 0.0, "asymmetry surcharge > 0");
    ASSERT_LT(Q_drainage, 0.0, "asymmetry drainage < 0");

    /* The orifice component scales with C_d. In the blended formula, the weir
     * component is identical in both directions (same C_w), so the magnitude
     * difference comes from the orifice term: C_d_surcharge/C_d_drainage.
     * Surcharge magnitude should exceed drainage magnitude. */
    ASSERT_GT(fabs(Q_surcharge), fabs(Q_drainage),
              "asymmetry: surcharge magnitude > drainage magnitude");

    /* Verify the ratio is consistent with C_d ratio.
     * For pure orifice (submergence=1), ratio would be exactly C_d_s/C_d_d = 4.0.
     * For blended flow at submergence=0.75, the ratio should be between 1.0 and 4.0. */
    ratio_expected = p.C_d_surcharge / p.C_d_drainage;  /* 4.0 */
    ratio_actual = fabs(Q_surcharge) / fabs(Q_drainage);
    ASSERT_GT(ratio_actual, 1.0, "asymmetry ratio > 1");
    ASSERT_LT(ratio_actual, ratio_expected + 0.01,
              "asymmetry ratio <= C_d_s/C_d_d");
}

/* ---- Test: smooth transition -------------------------------------------- */

static void test_smooth_transition(void)
{
    ExchangeParams p = exchange_default_params();
    double Q_prev, Q_curr;
    int i;
    int monotonic = 1;

    printf("test_smooth_transition...\n");

    /* Sweep H_2d from below crest to above crest while H_1d is fixed above.
     * The exchange flow should transition smoothly (no jumps). */
    Q_prev = exchange_compute_flow(11.0, 9.0, 10.0, weir_len(), orif_area(), &p);

    for (i = 1; i <= 20; i++) {
        double H_2d = 9.0 + (double)i * 0.15;  /* sweep from 9.15 to 12.0 */
        Q_curr = exchange_compute_flow(11.0, H_2d, 10.0,
                                        weir_len(), orif_area(), &p);

        /* Q should generally decrease as H_2d approaches H_1d */
        /* (It won't be strictly monotonic due to regime changes,
         *  but there should be no large discontinuities) */
        if (H_2d < 11.0) {
            /* Before crossing, Q should remain positive or decrease smoothly */
            double jump = fabs(Q_curr - Q_prev);
            double mag = fabs(Q_prev) > 0.01 ? fabs(Q_prev) : 0.01;
            if (jump / mag > 5.0) {  /* allow up to 5x change, not a cliff */
                monotonic = 0;
                printf("  WARNING: large jump at H_2d=%.2f: %.4f -> %.4f\n",
                       H_2d, Q_prev, Q_curr);
            }
        }
        Q_prev = Q_curr;
    }

    tests_run++;
    if (monotonic) { tests_passed++; }
    else { printf("  FAIL: transition has large discontinuities\n"); }
}

/* ---- Test: bidirectional symmetry --------------------------------------- */

static void test_bidirectional(void)
{
    ExchangeParams p = exchange_default_params();
    double Q_forward, Q_reverse;

    printf("test_bidirectional...\n");

    /* Free weir: swapping H_1d and H_2d should flip the sign */
    Q_forward = exchange_compute_flow(11.0, 9.0, 10.0,
                                       weir_len(), orif_area(), &p);
    Q_reverse = exchange_compute_flow(9.0, 11.0, 10.0,
                                       weir_len(), orif_area(), &p);
    ASSERT_NEAR(Q_forward, -Q_reverse, 1e-8,
                "free weir: swap -> negate");
}

/* ---- Test: under-relaxation --------------------------------------------- */

static void test_relaxation(void)
{
    double Q;

    printf("test_relaxation...\n");

    /* α=1: no relaxation */
    Q = exchange_relax(10.0, 5.0, 1.0);
    ASSERT_NEAR(Q, 10.0, 1e-10, "alpha=1 -> Q_new");

    /* α=0: full previous */
    Q = exchange_relax(10.0, 5.0, 0.0);
    ASSERT_NEAR(Q, 5.0, 1e-10, "alpha=0 -> Q_prev");

    /* α=0.6: blend */
    Q = exchange_relax(10.0, 5.0, 0.6);
    ASSERT_NEAR(Q, 0.6 * 10.0 + 0.4 * 5.0, 1e-10, "alpha=0.6 blend");
}

/* ---- Test: zero diameter ------------------------------------------------ */

static void test_zero_geometry(void)
{
    ExchangeParams p = exchange_default_params();
    double Q;

    printf("test_zero_geometry...\n");

    /* Zero weir length and area should produce zero flow */
    Q = exchange_compute_flow(11.0, 9.0, 10.0, 0.0, 0.0, &p);
    ASSERT_NEAR(Q, 0.0, 1e-15, "zero geometry -> zero flow");
}

/* ---- Test: default parameters ------------------------------------------- */

static void test_default_params(void)
{
    ExchangeParams p = exchange_default_params();

    printf("test_default_params...\n");

    ASSERT_NEAR(p.C_w, 0.40, 1e-10, "default C_w");
    ASSERT_NEAR(p.C_d_surcharge, 0.60, 1e-10, "default C_d_surcharge");
    ASSERT_NEAR(p.C_d_drainage, 0.15, 1e-10, "default C_d_drainage");
    ASSERT_NEAR(p.relaxation, 0.6, 1e-10, "default relaxation");
}

/* ---- Main --------------------------------------------------------------- */

int main(void)
{
    printf("\n=== test_exchange ===\n\n");

    test_no_exchange_below_crest();
    test_free_weir_surcharge();
    test_free_weir_drainage();
    test_submerged_orifice();
    test_orifice_asymmetry();
    test_smooth_transition();
    test_bidirectional();
    test_relaxation();
    test_zero_geometry();
    test_default_params();

    printf("\n%d / %d tests passed.\n\n", tests_passed, tests_run);
    return (tests_passed == tests_run) ? 0 : 1;
}
