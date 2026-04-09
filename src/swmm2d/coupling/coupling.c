/**
 * @file coupling.c
 * @brief 1D-2D coupled flood simulation orchestrator.
 *
 * Drives the 1D SWMM engine and 2D SWE solver with head-dependent
 * exchange flow at manhole coupling points.
 */

#include "coupling.h"
#include "../solver/solver.h"
#include "../mesh/mesh.h"
#include "../gpu/gpu.h"
#include "../io/mesh_reader.h"
#include "../io/result_writer.h"
#include "../../swmm5/swmm5.h"

/*
 * To disable SWMM internal ponding at coupled nodes, we need direct access
 * to the Node array (TNode *Node from globals.h). Rather than including
 * the full SWMM internal headers (objects.h + globals.h) which have complex
 * dependencies, we use a small helper in swmm5/ that exposes just the
 * pondedArea setter we need.
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ---- Internal coupling state -------------------------------------------- */

struct Coupling_S {
    /* Configuration */
    CoupledConfig config;

    /* 1D engine state */
    int swmm_opened;
    int swmm_started;
    int flow_units;          /* SWMM flow unit code (0-5) */
    UnitSystem unit_sys;

    /* 2D engine state */
    Mesh2D      *mesh;
    GPU_Context *gpu;
    Solver2D    *solver;

    /* Spatial mapping */
    SpatialMap *spatial_map;

    /* Coupled nodes */
    CoupledNode *nodes;
    int          num_nodes;

    /* Working arrays (per coupled node) */
    double *net_drainage;    /* net 2D→1D flow for lateral inflow (m³/s) */

    /* Modified depth array for 2D state injection */
    float *depth_buf;        /* working copy of depth [num_cells] */
    float *hu_buf;           /* working copy of hu [num_cells] */
    float *hv_buf;           /* working copy of hv [num_cells] */

    /* Result writer */
    ResultWriter *writer;

    /* Volume balance */
    VolumeBalance balance;

    /* Timing */
    double report_interval;
    double next_report_time;
};

/* ---- Helpers ------------------------------------------------------------ */

/** Find coordinate entry by node name. Returns NULL if not found. */
static const NodeCoord *find_coord(const CoupledConfig *config, const char *name)
{
    int i;
    for (i = 0; i < config->num_coords; i++) {
        if (strcmp(config->node_coords[i].name, name) == 0)
            return &config->node_coords[i];
    }
    return NULL;
}

/** Compute total 2D surface volume from depth array. */
static double compute_2d_volume(const Mesh2D *mesh, const float *depth)
{
    double vol = 0.0;
    int i;
    for (i = 0; i < mesh->num_cells; i++) {
        if (depth[i] > 0.0f)
            vol += (double)depth[i] * (double)mesh->cell_area[i];
    }
    return vol;
}

/* ---- Initialization ----------------------------------------------------- */

int coupling_init(const CoupledConfig *config, Coupling **out)
{
    Coupling *c;
    int rc, i;
    int num_1d_nodes;
    char err_msg[256];

    if (!config || !out) return COUPLING_ERR_NULL;

    c = (Coupling *)calloc(1, sizeof(Coupling));
    if (!c) return COUPLING_ERR_ALLOC;

    /* Copy config (deep-copy dynamically allocated arrays) */
    c->config = *config;
    if (config->node_coords && config->num_coords > 0) {
        c->config.node_coords = (NodeCoord *)malloc(
            config->num_coords * sizeof(NodeCoord));
        if (!c->config.node_coords) { free(c); return COUPLING_ERR_ALLOC; }
        memcpy(c->config.node_coords, config->node_coords,
               config->num_coords * sizeof(NodeCoord));
    }
    if (config->junctions && config->num_junctions > 0) {
        c->config.junctions = (JunctionData *)malloc(
            config->num_junctions * sizeof(JunctionData));
        if (!c->config.junctions) {
            free(c->config.node_coords);
            free(c);
            return COUPLING_ERR_ALLOC;
        }
        memcpy(c->config.junctions, config->junctions,
               config->num_junctions * sizeof(JunctionData));
    }

    /* ---- Initialize 1D engine ---- */
    printf("  Initializing 1D SWMM engine...\n");
    rc = swmm_open(config->inp_file, config->rpt_file, config->out_file);
    if (rc != 0) {
        fprintf(stderr, "Error: swmm_open failed (code %d)\n", rc);
        free(c->config.node_coords);
        free(c->config.junctions);
        free(c);
        return COUPLING_ERR_SWMM;
    }
    c->swmm_opened = 1;

    rc = swmm_start(1);  /* saveFlag=1: save results */
    if (rc != 0) {
        fprintf(stderr, "Error: swmm_start failed (code %d)\n", rc);
        swmm_close();
        free(c->config.node_coords);
        free(c->config.junctions);
        free(c);
        return COUPLING_ERR_SWMM;
    }
    c->swmm_started = 1;

    /* Detect unit system */
    c->flow_units = (int)swmm_getValue(swmm_FLOWUNITS, 0);
    c->unit_sys   = unit_detect_system(c->flow_units);
    printf("  SWMM flow units: %d (%s)\n", c->flow_units,
           c->unit_sys == UNIT_SYS_US ? "US" : "SI");

    /* ---- Read 2D mesh ---- */
    printf("  Reading 2D mesh: %s\n", config->mesh_file);
    rc = mesh_read_gmsh2(config->mesh_file, &c->mesh, c->unit_sys,
                         err_msg, sizeof(err_msg));
    if (rc != MESH_READ_OK) {
        fprintf(stderr, "Error: mesh read failed: %s\n", err_msg);
        coupling_destroy(&c);
        return COUPLING_ERR_MESH;
    }
    printf("  Mesh: %d cells, %d edges, %d vertices\n",
           c->mesh->num_cells, c->mesh->num_edges, c->mesh->num_verts);

    /* ---- Initialize GPU + 2D solver ---- */
    printf("  Initializing GPU...\n");
    {
        GPU_Error gerr = gpu_init(&c->gpu);
        if (gerr != GPU_OK) {
            fprintf(stderr, "Error: GPU init failed (code %d)\n", gerr);
            coupling_destroy(&c);
            return COUPLING_ERR_SOLVER;
        }
        printf("  GPU device: %s\n", gpu_device_name(c->gpu));
    }

    printf("  Initializing 2D solver...\n");
    {
        /* Convert CoupledSolver2D_Params to Solver2D_Params (identical layout) */
        Solver2D_Params sp;
        sp.cfl     = config->solver2d.cfl;
        sp.h_dry   = config->solver2d.h_dry;
        sp.max_dt  = config->solver2d.max_dt;
        sp.min_dt  = config->solver2d.min_dt;
        sp.gravity = config->solver2d.gravity;
        rc = solver2d_init(c->mesh, c->gpu, &sp, &c->solver);
    }
    if (rc != SOLVER_OK) {
        fprintf(stderr, "Error: solver2d_init failed (code %d)\n", rc);
        coupling_destroy(&c);
        return COUPLING_ERR_SOLVER;
    }

    /* Set initial state: dry everywhere */
    {
        int nc = c->mesh->num_cells;
        float *zeros = (float *)calloc(nc, sizeof(float));
        if (!zeros) { coupling_destroy(&c); return COUPLING_ERR_ALLOC; }
        solver2d_set_state(c->solver, zeros, NULL, NULL);
        free(zeros);
    }

    /* ---- Build spatial map ---- */
    printf("  Building spatial index...\n");
    rc = spatial_map_build(c->mesh, &c->spatial_map);
    if (rc != SPATIAL_MAP_OK) {
        fprintf(stderr, "Error: spatial map build failed (code %d)\n", rc);
        coupling_destroy(&c);
        return COUPLING_ERR_SPATIAL;
    }

    /* ---- Build coupled node array ---- */
    num_1d_nodes = swmm_getCount(swmm_NODE);
    printf("  1D nodes: %d\n", num_1d_nodes);

    c->nodes = (CoupledNode *)calloc(num_1d_nodes, sizeof(CoupledNode));
    if (!c->nodes) { coupling_destroy(&c); return COUPLING_ERR_ALLOC; }

    c->num_nodes = 0;
    for (i = 0; i < num_1d_nodes; i++) {
        char name[64];
        const NodeCoord *coord;
        double node_type;
        CoupledNode *cn;

        swmm_getName(swmm_NODE, i, name, sizeof(name));

        /* Only couple junction nodes (not outfalls, storage, dividers) */
        node_type = swmm_getValue(swmm_NODE_TYPE, i);
        if ((int)node_type != swmm_JUNCTION) continue;

        /* Find coordinates */
        coord = find_coord(config, name);
        if (!coord) continue;  /* No coordinates → skip */

        cn = &c->nodes[c->num_nodes];
        cn->node_1d_index = i;
        cn->node_x = coord->x;
        cn->node_y = coord->y;

        /* Find 2D cell containing this node */
        cn->cell_2d_index = spatial_map_find_cell(c->spatial_map,
                                                   coord->x, coord->y);
        if (cn->cell_2d_index < 0) {
            printf("  Warning: node '%s' (%.1f, %.1f) not in 2D mesh — skipping\n",
                   name, coord->x, coord->y);
            continue;
        }

        /* Get node properties (convert to metric) */
        cn->invert_elev = unit_length_to_m(
            swmm_getValue(swmm_NODE_ELEV, i), c->unit_sys);
        cn->rim_elev = cn->invert_elev + unit_length_to_m(
            swmm_getValue(swmm_NODE_MAXDEPTH, i), c->unit_sys);

        cn->manhole_diam = config->manhole_diam;
        cn->area         = M_PI / 4.0 * cn->manhole_diam * cn->manhole_diam;
        cn->weir_length  = M_PI * cn->manhole_diam;
        cn->prev_Q       = 0.0;
        cn->vol_exchanged = 0.0;

        /* Disable SWMM internal ponding at this node */
        swmm_disableNodePonding(i);

        printf("  Coupled: '%s' → cell %d (inv=%.2f m, rim=%.2f m)\n",
               name, cn->cell_2d_index, cn->invert_elev, cn->rim_elev);
        c->num_nodes++;
    }

    printf("  Total coupled nodes: %d\n", c->num_nodes);

    /* Allocate working arrays */
    c->net_drainage = (double *)calloc(c->num_nodes, sizeof(double));
    c->depth_buf    = (float *)calloc(c->mesh->num_cells, sizeof(float));
    c->hu_buf       = (float *)calloc(c->mesh->num_cells, sizeof(float));
    c->hv_buf       = (float *)calloc(c->mesh->num_cells, sizeof(float));
    if (!c->net_drainage || !c->depth_buf || !c->hu_buf || !c->hv_buf) {
        coupling_destroy(&c);
        return COUPLING_ERR_ALLOC;
    }

    /* ---- Initialize result writer ---- */
    if (config->result_file[0] != '\0') {
        uint32_t var_ids[] = { RESULT_VAR_DEPTH, RESULT_VAR_WSE };
        rc = result_writer_open(config->result_file,
                                (uint32_t)c->mesh->num_cells,
                                2, var_ids, config->mesh_file,
                                c->unit_sys, c->flow_units,
                                &c->writer);
        if (rc != RESULT_WRITE_OK) {
            fprintf(stderr, "Warning: could not open result file: %s\n",
                    config->result_file);
            c->writer = NULL;  /* non-fatal */
        }
    }

    /* Timing */
    c->report_interval  = config->report_interval;
    c->next_report_time = c->report_interval;

    /* Volume balance */
    memset(&c->balance, 0, sizeof(VolumeBalance));

    *out = c;
    printf("  Coupling initialized successfully.\n\n");
    return COUPLING_OK;
}

/* ---- Write a result frame ----------------------------------------------- */

static void write_result_frame(Coupling *c, double time)
{
    if (!c->writer) return;

    /* Compute WSE = depth + bed_z */
    float *wse = (float *)malloc(c->mesh->num_cells * sizeof(float));
    if (!wse) return;

    {
        int i;
        const float *depth = solver2d_get_depth(c->solver);
        for (i = 0; i < c->mesh->num_cells; i++)
            wse[i] = depth[i] + c->mesh->cell_z[i];
    }

    {
        const float *data[2];
        data[0] = solver2d_get_depth(c->solver);
        data[1] = wse;
        result_writer_write_frame(c->writer, time, data);
    }

    free(wse);
}

/* ---- Main simulation loop ----------------------------------------------- */

int coupling_run(Coupling *c)
{
    double elapsed_time = 0.0;
    double prev_elapsed = 0.0;
    int step_count = 0;
    int rc;

    if (!c) return COUPLING_ERR_NULL;

    printf("Starting coupled simulation...\n");

    /* Write initial state */
    solver2d_read_state(c->solver);
    write_result_frame(c, 0.0);

    /* Allocate H_1d once outside the loop (num_nodes doesn't change) */
    double *H_1d = (double *)malloc(c->num_nodes * sizeof(double));
    if (!H_1d) return COUPLING_ERR_ALLOC;

    while (1) {
        double dt_1d;
        int n;

        /* 1. Inject net drainage from PREVIOUS step as lateral inflow */
        for (n = 0; n < c->num_nodes; n++) {
            CoupledNode *cn = &c->nodes[n];
            if (cn->cell_2d_index < 0) continue;

            /* net_drainage is in m³/s, convert to SWMM flow units */
            double lat_flow = unit_cms_to_flow(c->net_drainage[n],
                                               c->flow_units);
            swmm_setValue(swmm_NODE_LATFLOW, cn->node_1d_index, lat_flow);
        }

        /* 2. Advance 1D one routing step */
        rc = swmm_step(&elapsed_time);
        if (rc != 0) {
            fprintf(stderr, "Error: swmm_step failed (code %d)\n", rc);
            free(H_1d);
            return COUPLING_ERR_SWMM;
        }

        /* Check if simulation is complete */
        if (elapsed_time <= 0.0) break;

        dt_1d = (elapsed_time - prev_elapsed) * 86400.0;  /* days → seconds */
        if (dt_1d <= 0.0) break;

        step_count++;

        /* 3. Read updated 1D heads (fixed for entire 2D subcycle) */
        for (n = 0; n < c->num_nodes; n++) {
            CoupledNode *cn = &c->nodes[n];
            if (cn->cell_2d_index < 0) { H_1d[n] = 0.0; continue; }

            double depth_1d = swmm_getValue(swmm_NODE_DEPTH, cn->node_1d_index);
            H_1d[n] = cn->invert_elev + unit_length_to_m(depth_1d, c->unit_sys);
        }

        /* 4. Subcycle 2D with per-substep exchange recomputation */
        {
            double target_time = solver2d_get_time(c->solver) + dt_1d;
            /* dt_est: conservative substep estimate for exchange volume.
             * First substep uses max_dt; subsequent substeps use the
             * previous CFL-limited dt_sub from solver2d_step(). */
            double dt_est = (double)c->config.solver2d.max_dt;

            /* Reset per-step accumulators */
            for (n = 0; n < c->num_nodes; n++)
                c->nodes[n].vol_exchanged = 0.0;

            while (solver2d_get_time(c->solver) < target_time - 1e-10) {
                float dt_sub = 0.0f;

                /* Read current 2D state */
                solver2d_read_state(c->solver);
                {
                    const float *depth = solver2d_get_depth(c->solver);
                    const float *hu = solver2d_get_hu(c->solver);
                    const float *hv = solver2d_get_hv(c->solver);
                    memcpy(c->depth_buf, depth,
                           c->mesh->num_cells * sizeof(float));
                    memcpy(c->hu_buf, hu,
                           c->mesh->num_cells * sizeof(float));
                    memcpy(c->hv_buf, hv,
                           c->mesh->num_cells * sizeof(float));
                }

                /* Compute and apply exchange for each coupled node */
                for (n = 0; n < c->num_nodes; n++) {
                    CoupledNode *cn = &c->nodes[n];
                    int ci = cn->cell_2d_index;
                    double H_2d, Q, max_Q, delta_h;
                    float old_depth;

                    if (ci < 0) continue;

                    /* 2D water surface elevation */
                    H_2d = (double)c->mesh->cell_z[ci]
                         + (double)c->depth_buf[ci];

                    /* Compute exchange flow */
                    Q = exchange_compute_flow(
                        H_1d[n], H_2d, cn->rim_elev,
                        cn->weir_length, cn->area,
                        &c->config.exchange);

                    /* Under-relaxation */
                    Q = exchange_relax(Q, cn->prev_Q,
                                       c->config.exchange.relaxation);

                    {
                        double cell_area = (double)c->mesh->cell_area[ci];

                        /* Flow capping: limit drainage to available water */
                        if (Q < 0.0) {
                            /* 2D→1D: cap to flow_cap_frac of available water */
                            double avail = (double)c->depth_buf[ci] * cell_area;
                            if (avail > 0.0) {
                                max_Q = c->config.flow_cap_frac * avail / dt_est;
                                if (-Q > max_Q) Q = -max_Q;
                            } else {
                                Q = 0.0;
                            }
                        }

                        /* Apply as depth change */
                        old_depth = c->depth_buf[ci];
                        delta_h = Q * dt_est / cell_area;
                        c->depth_buf[ci] += (float)delta_h;
                        if (c->depth_buf[ci] < 0.0f)
                            c->depth_buf[ci] = 0.0f;

                        /* Adjust momentum to match depth change */
                        if (c->depth_buf[ci] <= 0.0f) {
                            /* Dry cell: zero out momentum */
                            c->hu_buf[ci] = 0.0f;
                            c->hv_buf[ci] = 0.0f;
                        } else if (c->depth_buf[ci] < old_depth && old_depth > 0.0f) {
                            /* Drainage: scale momentum proportionally */
                            float ratio = c->depth_buf[ci] / old_depth;
                            c->hu_buf[ci] *= ratio;
                            c->hv_buf[ci] *= ratio;
                        }
                        /* Surcharge (depth increased): leave hu/hv unchanged.
                         * New water enters at zero velocity, so h*v stays
                         * constant while h increases — velocity decreases. */

                        /* Track in FP64 */
                        cn->vol_exchanged += Q * dt_est;
                        cn->prev_Q = Q;

                        /* Track directional volumes */
                        if (Q > 0.0)
                            c->balance.vol_1d_to_2d += Q * dt_est;
                        else
                            c->balance.vol_2d_to_1d += (-Q) * dt_est;
                    }
                }

                /* Upload modified state and take a 2D step */
                solver2d_set_state(c->solver, c->depth_buf,
                                   c->hu_buf, c->hv_buf);
                rc = solver2d_step(c->solver, &dt_sub);
                if (rc != SOLVER_OK) {
                    fprintf(stderr, "Error: solver2d_step failed (code %d)\n", rc);
                    goto cleanup_h1d;
                }

                /* Update dt_est from actual CFL-limited substep */
                dt_est = (double)dt_sub;
            }
        }

        /* 5. Compute net drainage for next 1D step */
        for (n = 0; n < c->num_nodes; n++) {
            CoupledNode *cn = &c->nodes[n];
            if (cn->cell_2d_index < 0) {
                c->net_drainage[n] = 0.0;
                continue;
            }
            /* If vol_exchanged < 0, that means net flow was 2D→1D (drainage) */
            /* We inject the average rate as positive lateral inflow to 1D */
            if (cn->vol_exchanged < 0.0)
                c->net_drainage[n] = -cn->vol_exchanged / dt_1d;
            else
                c->net_drainage[n] = 0.0;
        }

        /* 6. Write results at report intervals */
        {
            double sim_time = solver2d_get_time(c->solver);
            if (sim_time >= c->next_report_time) {
                solver2d_read_state(c->solver);
                write_result_frame(c, sim_time);
                c->next_report_time += c->report_interval;

                /* Progress */
                if (step_count % 10 == 0 || sim_time >= c->next_report_time) {
                    printf("  t = %.1f s, 2D vol = %.3f m³, "
                           "1D→2D = %.3f m³, 2D→1D = %.3f m³\n",
                           sim_time, compute_2d_volume(c->mesh,
                               solver2d_get_depth(c->solver)),
                           c->balance.vol_1d_to_2d,
                           c->balance.vol_2d_to_1d);
                }
            }
        }

        prev_elapsed = elapsed_time;
    }

    free(H_1d);

    /* Final state */
    solver2d_read_state(c->solver);
    c->balance.vol_2d_surface = compute_2d_volume(c->mesh,
                                    solver2d_get_depth(c->solver));
    write_result_frame(c, solver2d_get_time(c->solver));

    /* Print summary */
    printf("\nCoupled simulation complete.\n");
    printf("  Steps: %d\n", step_count);
    printf("  Volume 1D→2D: %.6f m³\n", c->balance.vol_1d_to_2d);
    printf("  Volume 2D→1D: %.6f m³\n", c->balance.vol_2d_to_1d);
    printf("  Net exchange: %.6f m³\n",
           c->balance.vol_1d_to_2d - c->balance.vol_2d_to_1d);
    printf("  Final 2D surface volume: %.6f m³\n", c->balance.vol_2d_surface);

    return COUPLING_OK;

cleanup_h1d:
    free(H_1d);
    return COUPLING_ERR_SOLVER;
}

/* ---- Volume balance ----------------------------------------------------- */

void coupling_get_balance(const Coupling *c, VolumeBalance *balance)
{
    if (!c || !balance) return;
    *balance = c->balance;
}

/* ---- Cleanup ------------------------------------------------------------ */

void coupling_destroy(Coupling **coupling)
{
    Coupling *c;
    if (!coupling || !*coupling) return;
    c = *coupling;

    if (c->writer)
        result_writer_close(&c->writer);

    if (c->swmm_started) {
        swmm_end();
        swmm_report();
    }
    if (c->swmm_opened)
        swmm_close();

    if (c->solver)
        solver2d_destroy(&c->solver);
    if (c->gpu)
        gpu_shutdown(c->gpu);
    if (c->mesh)
        mesh2d_destroy(&c->mesh);
    if (c->spatial_map)
        spatial_map_destroy(&c->spatial_map);

    free(c->nodes);
    free(c->net_drainage);
    free(c->depth_buf);
    free(c->hu_buf);
    free(c->hv_buf);
    free(c->config.node_coords);
    free(c->config.junctions);

    free(c);
    *coupling = NULL;
}
