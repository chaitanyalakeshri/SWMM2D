/**
 * @file config_parser.h
 * @brief INI-style configuration parser and SWMM .inp coordinate extractor.
 *
 * Parses a coupled simulation config file with sections:
 *   [files]     - paths to .inp, .rpt, .out, mesh, results
 *   [coupling]  - exchange coefficients, manhole diameter
 *   [solver2d]  - 2D solver parameters (CFL, h_dry, etc.)
 *   [output]    - report interval, output variables
 *
 * Also extracts node coordinates from SWMM .inp [COORDINATES] section
 * and junction data from [JUNCTIONS] section.
 */

#ifndef SWMM2D_CONFIG_PARSER_H
#define SWMM2D_CONFIG_PARSER_H

#include "exchange.h"

/* Solver2D_Params is defined in solver/solver.h, but we duplicate the struct
 * here to avoid pulling in solver.h (which depends on mesh.h and gpu.h).
 * These must stay in sync with the Solver2D_Params in solver.h. */
typedef struct {
    float  cfl;             /**< CFL number for adaptive time stepping      */
    float  h_dry;           /**< Wet/dry threshold depth (m)                */
    float  max_dt;          /**< Maximum allowed time step (s)              */
    float  min_dt;          /**< Minimum allowed time step (s)              */
    float  gravity;         /**< Gravitational acceleration (m/s^2)         */
} CoupledSolver2D_Params;

/* ---- Error codes -------------------------------------------------------- */

#define CONFIG_OK              0
#define CONFIG_ERR_FILE       -30
#define CONFIG_ERR_SYNTAX     -31
#define CONFIG_ERR_MISSING    -32
#define CONFIG_ERR_ALLOC      -33

/* ---- Node coordinate entry ---------------------------------------------- */

typedef struct {
    char   name[64];    /**< Node ID from SWMM .inp file             */
    double x, y;        /**< Node coordinates (from [COORDINATES])   */
} NodeCoord;

/* ---- Junction data entry ------------------------------------------------ */

typedef struct {
    char   name[64];    /**< Junction ID from SWMM .inp file         */
    double invert_elev; /**< Invert elevation (in SWMM units)        */
    double max_depth;   /**< Maximum depth (in SWMM units)           */
} JunctionData;

/* ---- Coupled simulation configuration ---------------------------------- */

typedef struct {
    /* [files] */
    char inp_file[512];        /**< SWMM input file (.inp)                */
    char rpt_file[512];        /**< SWMM report file (.rpt)               */
    char out_file[512];        /**< SWMM binary output (.out)             */
    char mesh_file[512];       /**< 2D mesh file (.msh)                   */
    char result_file[512];     /**< 2D results output (.s2d)              */

    /* [coupling] */
    ExchangeParams exchange;   /**< Exchange equation parameters           */
    double manhole_diam;       /**< Default manhole diameter (m)           */
    double flow_cap_frac;      /**< Max frac of available vol/substep      */

    /* [solver2d] */
    CoupledSolver2D_Params solver2d;  /**< 2D solver parameters            */

    /* [output] */
    double report_interval;    /**< Result output interval (seconds)       */

    /* Parsed node coordinates from .inp */
    NodeCoord    *node_coords;  /**< Array of node coordinates             */
    int           num_coords;   /**< Number of coordinate entries          */

    /* Parsed junction data from .inp */
    JunctionData *junctions;    /**< Array of junction data                */
    int           num_junctions;/**< Number of junction entries            */
} CoupledConfig;

/* ---- Public API --------------------------------------------------------- */

/**
 * Initialize a CoupledConfig with default values.
 */
void config_init_defaults(CoupledConfig *config);

/**
 * Parse a coupled simulation config file.
 *
 * Reads sections [files], [coupling], [solver2d], [output].
 * Then parses node coordinates from the SWMM .inp file specified
 * in [files].inp.
 *
 * @param filepath  Path to the config .ini file.
 * @param config    Receives the parsed configuration.
 * @param err_msg   Buffer for error message (may be NULL).
 * @param err_len   Size of err_msg buffer.
 * @return CONFIG_OK on success, or a negative error code.
 */
int config_parse(const char *filepath, CoupledConfig *config,
                 char *err_msg, int err_len);

/**
 * Parse [COORDINATES] section from a SWMM .inp file.
 *
 * Extracts node name, x, y for each entry. Allocates the coords array
 * in config->node_coords.
 *
 * @param inp_path  Path to the SWMM .inp file.
 * @param config    Receives coordinates in node_coords/num_coords.
 * @return CONFIG_OK on success, or a negative error code.
 */
int config_parse_inp_coordinates(const char *inp_path, CoupledConfig *config);

/**
 * Parse [JUNCTIONS] section from a SWMM .inp file.
 *
 * Extracts junction name, invert elevation, and max depth.
 *
 * @param inp_path  Path to the SWMM .inp file.
 * @param config    Receives data in junctions/num_junctions.
 * @return CONFIG_OK on success, or a negative error code.
 */
int config_parse_inp_junctions(const char *inp_path, CoupledConfig *config);

/**
 * Free dynamically allocated fields in a CoupledConfig.
 */
void config_free(CoupledConfig *config);

#endif /* SWMM2D_CONFIG_PARSER_H */
