/**
 * @file unit_convert.c
 * @brief Unit conversion between SWMM internal units and SI (metric).
 */

#include "unit_convert.h"

/* ---- Conversion constants ----------------------------------------------- */

static const double FT_TO_M     = 0.3048;
static const double M_TO_FT     = 1.0 / 0.3048;
static const double FT2_TO_M2   = 0.3048 * 0.3048;
static const double M2_TO_FT2   = 1.0 / (0.3048 * 0.3048);
static const double CFS_TO_CMS  = 0.028316846592;
static const double CMS_TO_CFS  = 1.0 / 0.028316846592;
static const double GPM_TO_CMS  = 6.30901964e-5;
static const double CMS_TO_GPM  = 1.0 / 6.30901964e-5;
static const double MGD_TO_CMS  = 0.0438126364;
static const double CMS_TO_MGD  = 1.0 / 0.0438126364;
static const double LPS_TO_CMS  = 0.001;
static const double CMS_TO_LPS  = 1000.0;
static const double MLD_TO_CMS  = 1.0 / 86.4;
static const double CMS_TO_MLD  = 86.4;

/* ---- Auto-detection ----------------------------------------------------- */

UnitSystem unit_detect_system(int swmm_flow_units)
{
    /* CFS=0, GPM=1, MGD=2 are US; CMS=3, LPS=4, MLD=5 are SI */
    return (swmm_flow_units <= 2) ? UNIT_SYS_US : UNIT_SYS_SI;
}

/* ---- Length -------------------------------------------------------------- */

double unit_length_to_m(double value, UnitSystem sys)
{
    return (sys == UNIT_SYS_US) ? value * FT_TO_M : value;
}

double unit_m_to_length(double value_m, UnitSystem sys)
{
    return (sys == UNIT_SYS_US) ? value_m * M_TO_FT : value_m;
}

/* ---- Area --------------------------------------------------------------- */

double unit_area_to_m2(double value, UnitSystem sys)
{
    return (sys == UNIT_SYS_US) ? value * FT2_TO_M2 : value;
}

double unit_m2_to_area(double value_m2, UnitSystem sys)
{
    return (sys == UNIT_SYS_US) ? value_m2 * M2_TO_FT2 : value_m2;
}

/* ---- Flow --------------------------------------------------------------- */

double unit_flow_to_cms(double value, int swmm_flow_units)
{
    switch (swmm_flow_units) {
    case 0: return value * CFS_TO_CMS;  /* CFS */
    case 1: return value * GPM_TO_CMS;  /* GPM */
    case 2: return value * MGD_TO_CMS;  /* MGD */
    case 3: return value;               /* CMS */
    case 4: return value * LPS_TO_CMS;  /* LPS */
    case 5: return value * MLD_TO_CMS;  /* MLD */
    default: return value;
    }
}

double unit_cms_to_flow(double value_cms, int swmm_flow_units)
{
    switch (swmm_flow_units) {
    case 0: return value_cms * CMS_TO_CFS;  /* CFS */
    case 1: return value_cms * CMS_TO_GPM;  /* GPM */
    case 2: return value_cms * CMS_TO_MGD;  /* MGD */
    case 3: return value_cms;               /* CMS */
    case 4: return value_cms * CMS_TO_LPS;  /* LPS */
    case 5: return value_cms * CMS_TO_MLD;  /* MLD */
    default: return value_cms;
    }
}
