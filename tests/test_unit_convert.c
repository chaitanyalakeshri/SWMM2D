/**
 * @file test_unit_convert.c
 * @brief Unit tests for coupling/unit_convert module.
 */

#include <stdio.h>
#include <math.h>
#include "unit_convert.h"

static int tests_run = 0;
static int tests_passed = 0;

#define ASSERT_NEAR(a, b, tol, msg) do { \
    tests_run++; \
    if (fabs((a) - (b)) < (tol)) { tests_passed++; } \
    else { printf("  FAIL: %s: expected %.10g, got %.10g\n", msg, (double)(b), (double)(a)); } \
} while(0)

#define ASSERT_EQ(a, b, msg) do { \
    tests_run++; \
    if ((a) == (b)) { tests_passed++; } \
    else { printf("  FAIL: %s: expected %d, got %d\n", msg, (int)(b), (int)(a)); } \
} while(0)

/* ---- Test: unit system detection ---------------------------------------- */

static void test_detect_system(void)
{
    printf("test_detect_system...\n");
    ASSERT_EQ(unit_detect_system(0), UNIT_SYS_US, "CFS -> US");
    ASSERT_EQ(unit_detect_system(1), UNIT_SYS_US, "GPM -> US");
    ASSERT_EQ(unit_detect_system(2), UNIT_SYS_US, "MGD -> US");
    ASSERT_EQ(unit_detect_system(3), UNIT_SYS_SI, "CMS -> SI");
    ASSERT_EQ(unit_detect_system(4), UNIT_SYS_SI, "LPS -> SI");
    ASSERT_EQ(unit_detect_system(5), UNIT_SYS_SI, "MLD -> SI");
}

/* ---- Test: length conversion -------------------------------------------- */

static void test_length_conversion(void)
{
    printf("test_length_conversion...\n");

    /* ft -> m */
    ASSERT_NEAR(unit_length_to_m(1.0, UNIT_SYS_US), 0.3048, 1e-8,
                "1 ft = 0.3048 m");
    ASSERT_NEAR(unit_length_to_m(10.0, UNIT_SYS_US), 3.048, 1e-8,
                "10 ft = 3.048 m");

    /* SI passthrough */
    ASSERT_NEAR(unit_length_to_m(5.0, UNIT_SYS_SI), 5.0, 1e-10,
                "SI passthrough");

    /* Round-trip */
    {
        double orig = 42.5;
        double m = unit_length_to_m(orig, UNIT_SYS_US);
        double back = unit_m_to_length(m, UNIT_SYS_US);
        ASSERT_NEAR(back, orig, 1e-8, "ft round-trip");
    }
    {
        double orig = 42.5;
        double m = unit_length_to_m(orig, UNIT_SYS_SI);
        double back = unit_m_to_length(m, UNIT_SYS_SI);
        ASSERT_NEAR(back, orig, 1e-10, "SI round-trip");
    }
}

/* ---- Test: area conversion ---------------------------------------------- */

static void test_area_conversion(void)
{
    printf("test_area_conversion...\n");

    ASSERT_NEAR(unit_area_to_m2(1.0, UNIT_SYS_US), 0.09290304, 1e-8,
                "1 ft² = 0.09290304 m²");

    /* Round-trip */
    {
        double orig = 100.0;
        double m2 = unit_area_to_m2(orig, UNIT_SYS_US);
        double back = unit_m2_to_area(m2, UNIT_SYS_US);
        ASSERT_NEAR(back, orig, 1e-6, "ft² round-trip");
    }
}

/* ---- Test: flow conversion ---------------------------------------------- */

static void test_flow_conversion(void)
{
    printf("test_flow_conversion...\n");

    /* CFS to CMS */
    ASSERT_NEAR(unit_flow_to_cms(1.0, 0), 0.028316846592, 1e-10,
                "1 CFS = 0.0283 CMS");

    /* CMS identity */
    ASSERT_NEAR(unit_flow_to_cms(1.0, 3), 1.0, 1e-10, "CMS identity");

    /* LPS to CMS */
    ASSERT_NEAR(unit_flow_to_cms(1000.0, 4), 1.0, 1e-10,
                "1000 LPS = 1 CMS");

    /* Round-trip for all 6 unit types */
    {
        int u;
        for (u = 0; u <= 5; u++) {
            double orig = 123.456;
            double cms = unit_flow_to_cms(orig, u);
            double back = unit_cms_to_flow(cms, u);
            char msg[64];
            snprintf(msg, sizeof(msg), "flow round-trip unit=%d", u);
            ASSERT_NEAR(back, orig, 1e-6, msg);
        }
    }
}

/* ---- Test: known reference values --------------------------------------- */

static void test_reference_values(void)
{
    printf("test_reference_values...\n");

    /* 1 GPM = 6.30901964e-5 m³/s */
    ASSERT_NEAR(unit_flow_to_cms(1.0, 1), 6.30901964e-5, 1e-12,
                "1 GPM to CMS");

    /* 1 MGD = 0.0438126364 m³/s */
    ASSERT_NEAR(unit_flow_to_cms(1.0, 2), 0.0438126364, 1e-8,
                "1 MGD to CMS");

    /* 1 MLD = 1/86.4 m³/s */
    ASSERT_NEAR(unit_flow_to_cms(1.0, 5), 1.0 / 86.4, 1e-10,
                "1 MLD to CMS");
}

/* ---- Test: invalid flow unit codes -------------------------------------- */

static void test_invalid_unit_codes(void)
{
    printf("test_invalid_unit_codes...\n");

    /* Invalid unit codes should pass through the value unchanged */
    ASSERT_NEAR(unit_flow_to_cms(100.0, -1), 100.0, 1e-10,
                "invalid unit -1 passthrough");
    ASSERT_NEAR(unit_flow_to_cms(100.0, 99), 100.0, 1e-10,
                "invalid unit 99 passthrough");
    ASSERT_NEAR(unit_cms_to_flow(50.0, -1), 50.0, 1e-10,
                "invalid unit -1 reverse passthrough");
    ASSERT_NEAR(unit_cms_to_flow(50.0, 99), 50.0, 1e-10,
                "invalid unit 99 reverse passthrough");
}

/* ---- Main --------------------------------------------------------------- */

int main(void)
{
    printf("\n=== test_unit_convert ===\n\n");

    test_detect_system();
    test_length_conversion();
    test_area_conversion();
    test_flow_conversion();
    test_reference_values();
    test_invalid_unit_codes();

    printf("\n%d / %d tests passed.\n\n", tests_passed, tests_run);
    return (tests_passed == tests_run) ? 0 : 1;
}
