/**
 * @file config_parser.c
 * @brief INI-style configuration parser and SWMM .inp coordinate extractor.
 */

#include "config_parser.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <ctype.h>

/* ---- Helpers ------------------------------------------------------------ */

/** Strip leading/trailing whitespace in-place and return pointer. */
static char *strip(char *s)
{
    char *end;
    while (*s && isspace((unsigned char)*s)) s++;
    if (*s == '\0') return s;
    end = s + strlen(s) - 1;
    while (end > s && isspace((unsigned char)*end)) *end-- = '\0';
    return s;
}

/** Copy src to dst with size limit, ensuring null termination. */
static void safe_copy(char *dst, const char *src, int dst_size)
{
    int len = (int)strlen(src);
    if (len >= dst_size) len = dst_size - 1;
    memcpy(dst, src, len);
    dst[len] = '\0';
}

/** Parse a double from string; returns fallback if parsing fails. */
static double parse_double(const char *s, double fallback)
{
    char *endptr;
    double val = strtod(s, &endptr);
    if (endptr == s) return fallback;
    return val;
}

/* ---- Defaults ----------------------------------------------------------- */

void config_init_defaults(CoupledConfig *config)
{
    memset(config, 0, sizeof(CoupledConfig));

    config->exchange      = exchange_default_params();
    config->manhole_diam  = 1.0;
    config->flow_cap_frac = 0.9;

    /* Solver2D defaults (must match solver2d_default_params in solver.h) */
    config->solver2d.cfl     = 0.5f;
    config->solver2d.h_dry   = 1e-4f;
    config->solver2d.max_dt  = 10.0f;
    config->solver2d.min_dt  = 1e-8f;
    config->solver2d.gravity = 9.81f;

    config->report_interval = 60.0;  /* 1 minute default */

    /* Default file names */
    safe_copy(config->rpt_file, "coupled.rpt", sizeof(config->rpt_file));
    safe_copy(config->out_file, "", sizeof(config->out_file));
    safe_copy(config->result_file, "results.s2d", sizeof(config->result_file));
}

/* ---- INI parser --------------------------------------------------------- */

int config_parse(const char *filepath, CoupledConfig *config,
                 char *err_msg, int err_len)
{
    FILE *fp;
    char line[1024];
    char section[64] = "";
    char *eq, *key, *val;

    if (!filepath || !config) return CONFIG_ERR_MISSING;

    config_init_defaults(config);

    fp = fopen(filepath, "r");
    if (!fp) {
        if (err_msg)
            snprintf(err_msg, err_len, "Cannot open config file: %s", filepath);
        return CONFIG_ERR_FILE;
    }

    while (fgets(line, sizeof(line), fp)) {
        char *s = strip(line);

        /* Skip empty lines and comments */
        if (*s == '\0' || *s == '#' || *s == ';') continue;

        /* Section header */
        if (*s == '[') {
            char *end = strchr(s, ']');
            if (!end) continue;
            *end = '\0';
            safe_copy(section, s + 1, sizeof(section));
            continue;
        }

        /* Key = Value */
        eq = strchr(s, '=');
        if (!eq) continue;
        *eq = '\0';
        key = strip(s);
        val = strip(eq + 1);

        /* [files] section */
        if (strcmp(section, "files") == 0) {
            if (strcmp(key, "inp") == 0)
                safe_copy(config->inp_file, val, sizeof(config->inp_file));
            else if (strcmp(key, "rpt") == 0)
                safe_copy(config->rpt_file, val, sizeof(config->rpt_file));
            else if (strcmp(key, "out") == 0)
                safe_copy(config->out_file, val, sizeof(config->out_file));
            else if (strcmp(key, "mesh") == 0)
                safe_copy(config->mesh_file, val, sizeof(config->mesh_file));
            else if (strcmp(key, "results") == 0)
                safe_copy(config->result_file, val, sizeof(config->result_file));
        }
        /* [coupling] section */
        else if (strcmp(section, "coupling") == 0) {
            if (strcmp(key, "C_w") == 0)
                config->exchange.C_w = parse_double(val, config->exchange.C_w);
            else if (strcmp(key, "C_d_surcharge") == 0)
                config->exchange.C_d_surcharge = parse_double(val, config->exchange.C_d_surcharge);
            else if (strcmp(key, "C_d_drainage") == 0)
                config->exchange.C_d_drainage = parse_double(val, config->exchange.C_d_drainage);
            else if (strcmp(key, "relaxation") == 0)
                config->exchange.relaxation = parse_double(val, config->exchange.relaxation);
            else if (strcmp(key, "transition_depth") == 0)
                config->exchange.transition_depth = parse_double(val, config->exchange.transition_depth);
            else if (strcmp(key, "manhole_diam") == 0)
                config->manhole_diam = parse_double(val, config->manhole_diam);
            else if (strcmp(key, "flow_cap_frac") == 0)
                config->flow_cap_frac = parse_double(val, config->flow_cap_frac);
        }
        /* [solver2d] section */
        else if (strcmp(section, "solver2d") == 0) {
            if (strcmp(key, "cfl") == 0)
                config->solver2d.cfl = (float)parse_double(val, config->solver2d.cfl);
            else if (strcmp(key, "h_dry") == 0)
                config->solver2d.h_dry = (float)parse_double(val, config->solver2d.h_dry);
            else if (strcmp(key, "max_dt") == 0)
                config->solver2d.max_dt = (float)parse_double(val, config->solver2d.max_dt);
            else if (strcmp(key, "min_dt") == 0)
                config->solver2d.min_dt = (float)parse_double(val, config->solver2d.min_dt);
            else if (strcmp(key, "gravity") == 0)
                config->solver2d.gravity = (float)parse_double(val, config->solver2d.gravity);
        }
        /* [output] section */
        else if (strcmp(section, "output") == 0) {
            if (strcmp(key, "report_interval") == 0)
                config->report_interval = parse_double(val, config->report_interval);
        }
    }

    fclose(fp);

    /* Validate required fields */
    if (config->inp_file[0] == '\0') {
        if (err_msg)
            snprintf(err_msg, err_len, "Missing required field: [files] inp");
        return CONFIG_ERR_MISSING;
    }
    if (config->mesh_file[0] == '\0') {
        if (err_msg)
            snprintf(err_msg, err_len, "Missing required field: [files] mesh");
        return CONFIG_ERR_MISSING;
    }

    /* Parse coordinates and junctions from .inp */
    {
        int rc = config_parse_inp_coordinates(config->inp_file, config);
        if (rc != CONFIG_OK) {
            if (err_msg)
                snprintf(err_msg, err_len,
                         "Failed to parse [COORDINATES] from %s", config->inp_file);
            return rc;
        }
    }
    {
        int rc = config_parse_inp_junctions(config->inp_file, config);
        if (rc != CONFIG_OK) {
            if (err_msg)
                snprintf(err_msg, err_len,
                         "Failed to parse [JUNCTIONS] from %s", config->inp_file);
            return rc;
        }
    }

    return CONFIG_OK;
}

/* ---- .inp [COORDINATES] parser ------------------------------------------ */

int config_parse_inp_coordinates(const char *inp_path, CoupledConfig *config)
{
    FILE *fp;
    char line[1024];
    int in_section = 0;
    int capacity = 64;
    int count = 0;
    NodeCoord *coords;

    if (!inp_path || !config) return CONFIG_ERR_MISSING;

    fp = fopen(inp_path, "r");
    if (!fp) return CONFIG_ERR_FILE;

    coords = (NodeCoord *)malloc(capacity * sizeof(NodeCoord));
    if (!coords) { fclose(fp); return CONFIG_ERR_ALLOC; }

    while (fgets(line, sizeof(line), fp)) {
        char *s = strip(line);

        /* Section detection */
        if (*s == '[') {
            if (strncmp(s, "[COORDINATES]", 13) == 0)
                in_section = 1;
            else
                in_section = 0;
            continue;
        }

        if (!in_section) continue;

        /* Skip comments and header lines */
        if (*s == ';' || *s == '\0') continue;

        /* Parse: NodeName  X  Y */
        {
            char name[64];
            double x, y;
            if (sscanf(s, "%63s %lf %lf", name, &x, &y) == 3) {
                if (count >= capacity) {
                    capacity *= 2;
                    coords = (NodeCoord *)realloc(coords,
                                capacity * sizeof(NodeCoord));
                    if (!coords) { fclose(fp); return CONFIG_ERR_ALLOC; }
                }
                safe_copy(coords[count].name, name, sizeof(coords[count].name));
                coords[count].x = x;
                coords[count].y = y;
                count++;
            }
        }
    }

    fclose(fp);

    config->node_coords = coords;
    config->num_coords  = count;
    return CONFIG_OK;
}

/* ---- .inp [JUNCTIONS] parser -------------------------------------------- */

int config_parse_inp_junctions(const char *inp_path, CoupledConfig *config)
{
    FILE *fp;
    char line[1024];
    int in_section = 0;
    int capacity = 64;
    int count = 0;
    JunctionData *junctions;

    if (!inp_path || !config) return CONFIG_ERR_MISSING;

    fp = fopen(inp_path, "r");
    if (!fp) return CONFIG_ERR_FILE;

    junctions = (JunctionData *)malloc(capacity * sizeof(JunctionData));
    if (!junctions) { fclose(fp); return CONFIG_ERR_ALLOC; }

    while (fgets(line, sizeof(line), fp)) {
        char *s = strip(line);

        if (*s == '[') {
            if (strncmp(s, "[JUNCTIONS]", 11) == 0)
                in_section = 1;
            else
                in_section = 0;
            continue;
        }

        if (!in_section) continue;
        if (*s == ';' || *s == '\0') continue;

        /* Parse: JunctionName  InvertElev  MaxDepth  InitDepth  SurDepth  Aponded */
        {
            char name[64];
            double invert, max_depth = 0.0;
            int nf = sscanf(s, "%63s %lf %lf", name, &invert, &max_depth);
            if (nf >= 2) {
                if (count >= capacity) {
                    capacity *= 2;
                    junctions = (JunctionData *)realloc(junctions,
                                    capacity * sizeof(JunctionData));
                    if (!junctions) { fclose(fp); return CONFIG_ERR_ALLOC; }
                }
                safe_copy(junctions[count].name, name,
                          sizeof(junctions[count].name));
                junctions[count].invert_elev = invert;
                /* MaxDepth defaults to 0 if absent (SWMM computes from links) */
                junctions[count].max_depth = (nf >= 3) ? max_depth : 0.0;
                count++;
            }
        }
    }

    fclose(fp);

    config->junctions     = junctions;
    config->num_junctions = count;
    return CONFIG_OK;
}

/* ---- Cleanup ------------------------------------------------------------ */

void config_free(CoupledConfig *config)
{
    if (!config) return;
    if (config->node_coords) {
        free(config->node_coords);
        config->node_coords = NULL;
    }
    if (config->junctions) {
        free(config->junctions);
        config->junctions = NULL;
    }
    config->num_coords    = 0;
    config->num_junctions = 0;
}
