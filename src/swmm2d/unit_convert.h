/**
 * @file unit_convert.h
 * @brief Unit conversion between SWMM internal units and SI (metric).
 *
 * SWMM uses US customary units internally (ft, cfs, ft²) when flow units
 * are CFS/GPM/MGD, and SI units (m, cms) when flow units are CMS/LPS/MLD.
 * The 2D solver always works in SI (m, m³/s, m²).
 *
 * This module provides bidirectional conversion functions and auto-detection
 * of the unit system from SWMM's FlowUnits setting.
 */

#ifndef SWMM2D_UNIT_CONVERT_H
#define SWMM2D_UNIT_CONVERT_H

/* ---- Unit system -------------------------------------------------------- */

typedef enum {
    UNIT_SYS_US = 0,    /**< US customary (ft, cfs) */
    UNIT_SYS_SI = 1     /**< SI / metric (m, m³/s)  */
} UnitSystem;

/* ---- Auto-detection ----------------------------------------------------- */

/**
 * Detect the unit system from SWMM's FlowUnits property.
 *
 * CFS (0), GPM (1), MGD (2) -> US customary
 * CMS (3), LPS (4), MLD (5) -> SI / metric
 *
 * @param swmm_flow_units  Value from swmm_getValue(swmm_FLOWUNITS, 0).
 * @return UNIT_SYS_US or UNIT_SYS_SI.
 */
UnitSystem unit_detect_system(int swmm_flow_units);

/* ---- Length conversion -------------------------------------------------- */

/** Convert SWMM length to meters. */
double unit_length_to_m(double value, UnitSystem sys);

/** Convert meters to SWMM length units. */
double unit_m_to_length(double value_m, UnitSystem sys);

/* ---- Area conversion ---------------------------------------------------- */

/** Convert SWMM area to m². */
double unit_area_to_m2(double value, UnitSystem sys);

/** Convert m² to SWMM area units. */
double unit_m2_to_area(double value_m2, UnitSystem sys);

/* ---- Flow conversion ---------------------------------------------------- */

/**
 * Convert SWMM flow to m³/s.
 *
 * Handles all six SWMM flow unit types:
 *   CFS -> m³/s,  GPM -> m³/s,  MGD -> m³/s
 *   CMS -> m³/s (identity), LPS -> m³/s, MLD -> m³/s
 *
 * @param value           Flow value in SWMM units.
 * @param swmm_flow_units SWMM flow unit code (0-5).
 * @return Flow in m³/s.
 */
double unit_flow_to_cms(double value, int swmm_flow_units);

/**
 * Convert m³/s to SWMM flow units.
 *
 * @param value_cms       Flow in m³/s.
 * @param swmm_flow_units SWMM flow unit code (0-5).
 * @return Flow in SWMM units.
 */
double unit_cms_to_flow(double value_cms, int swmm_flow_units);

#endif /* SWMM2D_UNIT_CONVERT_H */
