/**
 * @file coupling_cli.c
 * @brief CLI entry point for 1D-2D coupled simulation.
 */

#include "coupling_cli.h"
#include "coupling/coupling.h"
#include "coupling/config_parser.h"

#include <stdio.h>
#include <string.h>
#include <time.h>

int coupling_cli(int argc, char *argv[])
{
    CoupledConfig config;
    Coupling *coupling = NULL;
    char err_msg[256] = "";
    int rc;
    time_t start;
    double run_time;

    /* Parse arguments */
    if (argc < 1 || !argv[0]) {
        printf("\nUsage: runswmm --coupled <config.ini>\n\n");
        printf("  Runs a coupled 1D-2D flood simulation.\n");
        printf("  The config file specifies paths to SWMM .inp, 2D mesh,\n");
        printf("  exchange parameters, and output settings.\n\n");
        return 1;
    }

    /* Handle --help */
    if (strcmp(argv[0], "--help") == 0 || strcmp(argv[0], "-h") == 0) {
        printf("\nCOUPLED 1D-2D SIMULATION\n\n");
        printf("Usage: runswmm --coupled <config.ini>\n\n");
        printf("Config file format (INI-style):\n\n");
        printf("  [files]\n");
        printf("  inp = model.inp          ; SWMM input file\n");
        printf("  rpt = model.rpt          ; SWMM report file\n");
        printf("  out = model.out          ; SWMM binary output (optional)\n");
        printf("  mesh = surface.msh       ; 2D mesh file (Gmsh MSH 2.2)\n");
        printf("  results = results.s2d    ; 2D results output\n\n");
        printf("  [coupling]\n");
        printf("  C_w = 0.40               ; Weir discharge coefficient\n");
        printf("  C_d_surcharge = 0.60     ; Orifice coeff (sewer->surface)\n");
        printf("  C_d_drainage = 0.15      ; Orifice coeff (surface->sewer)\n");
        printf("  relaxation = 0.6         ; Under-relaxation factor\n");
        printf("  manhole_diam = 1.0       ; Default manhole diameter (m)\n");
        printf("  flow_cap_frac = 0.9      ; Max fraction of available vol\n\n");
        printf("  [solver2d]\n");
        printf("  cfl = 0.5                ; CFL number\n");
        printf("  h_dry = 0.0001           ; Wet/dry threshold (m)\n");
        printf("  max_dt = 10.0            ; Maximum time step (s)\n\n");
        printf("  [output]\n");
        printf("  report_interval = 60.0   ; Output interval (seconds)\n\n");
        return 0;
    }

    printf("\n=== SWMM2D Coupled 1D-2D Simulation ===\n\n");
    printf("Config file: %s\n\n", argv[0]);

    start = time(0);

    /* Parse config */
    printf("Parsing configuration...\n");
    rc = config_parse(argv[0], &config, err_msg, sizeof(err_msg));
    if (rc != CONFIG_OK) {
        fprintf(stderr, "Error: %s\n", err_msg);
        config_free(&config);
        return 1;
    }

    /* Initialize and run */
    printf("Initializing coupled simulation...\n");
    rc = coupling_init(&config, &coupling);
    if (rc != COUPLING_OK) {
        fprintf(stderr, "Error: coupling_init failed (code %d)\n", rc);
        config_free(&config);
        return 1;
    }

    rc = coupling_run(coupling);
    if (rc != COUPLING_OK) {
        fprintf(stderr, "Error: coupling_run failed (code %d)\n", rc);
    }

    /* Print volume balance (only on success) */
    if (rc == COUPLING_OK) {
        VolumeBalance bal;
        coupling_get_balance(coupling, &bal);
        printf("\nVolume Balance:\n");
        printf("  1D -> 2D:  %12.4f m³\n", bal.vol_1d_to_2d);
        printf("  2D -> 1D:  %12.4f m³\n", bal.vol_2d_to_1d);
        printf("  Net:       %12.4f m³\n", bal.vol_1d_to_2d - bal.vol_2d_to_1d);
        printf("  2D surface: %11.4f m³\n", bal.vol_2d_surface);
    }

    /* Cleanup */
    coupling_destroy(&coupling);
    config_free(&config);

    run_time = difftime(time(0), start);
    printf("\nCoupled simulation completed in %.1f seconds.\n", run_time);

    return (rc == COUPLING_OK) ? 0 : 1;
}
