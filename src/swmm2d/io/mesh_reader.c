/**
 * @file mesh_reader.c
 * @brief Gmsh MSH 2.2 (ASCII) parser implementation.
 *
 * Single-pass parser that reads $MeshFormat, $PhysicalNames (optional),
 * $Nodes, and $Elements sections.  Triangles (type 2) become mesh cells;
 * line elements (type 1) are used to tag boundary edges with BC types
 * derived from physical group names.
 */

#include "mesh_reader.h"
#include "../unit_convert.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <ctype.h>
#include <stdarg.h>

/* ---- Internal constants ------------------------------------------------- */

#define LINE_BUF_SIZE   512
#define MAX_PHYS_GROUPS 256
#define MAX_PHYS_NAME    64

/* Gmsh element types */
#define GMSH_TYPE_LINE     1
#define GMSH_TYPE_TRIANGLE 2

/* ---- Internal: physical group entry ------------------------------------- */

typedef struct {
    int  id;                      /* Physical group ID (from Gmsh)          */
    int  dimension;               /* 1 for line, 2 for surface              */
    char name[MAX_PHYS_NAME];     /* Physical group name                    */
    Mesh2D_BCType bc_type;        /* Mapped BC type                         */
} PhysGroup;

/* ---- Internal: line element (boundary edge) ----------------------------- */

typedef struct {
    int v0;                       /* First vertex (0-based)                 */
    int v1;                       /* Second vertex (0-based)                */
    Mesh2D_BCType bc_type;        /* BC type from physical group            */
} LineElement;

/* ---- Internal helpers --------------------------------------------------- */

/**
 * Write a formatted error message into the caller's buffer.
 */
static void set_error(char *err_msg, int err_msg_len, const char *fmt, ...)
{
    if (err_msg && err_msg_len > 0) {
        va_list ap;
        va_start(ap, fmt);
        vsnprintf(err_msg, (size_t)err_msg_len, fmt, ap);
        va_end(ap);
    }
}

/**
 * Map a physical group name to a Mesh2D_BCType.
 * Case-insensitive comparison.
 */
static Mesh2D_BCType name_to_bc(const char *name)
{
    /* Local lower-case copy for comparison */
    char lower[MAX_PHYS_NAME];
    int i;

    for (i = 0; name[i] && i < MAX_PHYS_NAME - 1; i++)
        lower[i] = (char)tolower((unsigned char)name[i]);
    lower[i] = '\0';

    if (strcmp(lower, "wall") == 0)
        return MESH_BC_WALL;
    if (strcmp(lower, "normal") == 0)
        return MESH_BC_NORMAL;
    if (strcmp(lower, "inflow") == 0)
        return MESH_BC_INFLOW;
    if (strcmp(lower, "wlevel") == 0)
        return MESH_BC_WLEVEL;

    /* Unrecognized -> default to NORMAL (free outflow) */
    return MESH_BC_NORMAL;
}

/**
 * Read a line from file. Returns NULL on EOF.
 * Strips trailing newline/carriage return.
 */
static char *read_line(FILE *fp, char *buf, int buf_size, int *line_num)
{
    char *result = fgets(buf, buf_size, fp);
    if (result) {
        size_t len = strlen(buf);
        while (len > 0 && (buf[len - 1] == '\n' || buf[len - 1] == '\r'))
            buf[--len] = '\0';
        (*line_num)++;
    }
    return result;
}

/**
 * Skip to a section header line that starts with the given tag.
 * Returns 1 if found, 0 if EOF reached.
 */
static int skip_to_section(FILE *fp, char *buf, int buf_size,
                           int *line_num, const char *tag)
{
    while (read_line(fp, buf, buf_size, line_num)) {
        if (strncmp(buf, tag, strlen(tag)) == 0)
            return 1;
    }
    return 0;
}

/* ---- Main parser -------------------------------------------------------- */

int mesh_read_gmsh2(const char *filepath, Mesh2D **out_mesh,
                    UnitSystem unit_sys, char *err_msg, int err_msg_len)
{
    FILE *fp = NULL;
    char buf[LINE_BUF_SIZE];
    int line_num = 0;
    int rc;

    /* Physical groups */
    PhysGroup phys_groups[MAX_PHYS_GROUPS];
    int num_phys_groups = 0;

    /* Parsed data */
    int num_nodes = 0;
    int *node_ids = NULL;         /* Gmsh node IDs (1-based, possibly non-contiguous) */
    double *node_x = NULL;        /* FP64 for parsing precision */
    double *node_y = NULL;
    double *node_z = NULL;
    int *id_to_index = NULL;      /* Maps Gmsh node ID -> 0-based index */
    int max_node_id = 0;

    int num_triangles = 0;
    int tri_capacity = 0;
    int *tri_verts = NULL;        /* [num_triangles * 3], 0-based vertex indices */

    int num_lines = 0;
    int line_capacity = 0;
    LineElement *line_elems = NULL;

    Mesh2D *mesh = NULL;

    int i;

    /* Validate arguments */
    if (!filepath || !out_mesh) {
        set_error(err_msg, err_msg_len, "NULL argument to mesh_read_gmsh2");
        return MESH_READ_ERR_FILE;
    }
    *out_mesh = NULL;

    /* Open file */
    fp = fopen(filepath, "r");
    if (!fp) {
        set_error(err_msg, err_msg_len, "Cannot open mesh file: %s", filepath);
        return MESH_READ_ERR_FILE;
    }

    /* ================================================================
     * Parse $MeshFormat
     * ================================================================ */
    if (!skip_to_section(fp, buf, LINE_BUF_SIZE, &line_num, "$MeshFormat")) {
        set_error(err_msg, err_msg_len,
                  "Missing $MeshFormat section in %s", filepath);
        fclose(fp);
        return MESH_READ_ERR_FORMAT;
    }

    {
        float version;
        int file_type, data_size;

        if (!read_line(fp, buf, LINE_BUF_SIZE, &line_num)) {
            set_error(err_msg, err_msg_len,
                      "Line %d: unexpected EOF reading format", line_num);
            fclose(fp);
            return MESH_READ_ERR_FORMAT;
        }

        if (sscanf(buf, "%f %d %d", &version, &file_type, &data_size) != 3) {
            set_error(err_msg, err_msg_len,
                      "Line %d: malformed $MeshFormat line", line_num);
            fclose(fp);
            return MESH_READ_ERR_FORMAT;
        }

        /* Require version 2.2, ASCII (type 0), data-size 8 */
        if (version < 2.1f || version > 2.2999f) {
            set_error(err_msg, err_msg_len,
                      "Line %d: unsupported MSH version %.1f (need 2.2)",
                      line_num, (double)version);
            fclose(fp);
            return MESH_READ_ERR_FORMAT;
        }
        if (file_type != 0) {
            set_error(err_msg, err_msg_len,
                      "Line %d: binary MSH files not supported (type=%d)",
                      line_num, file_type);
            fclose(fp);
            return MESH_READ_ERR_FORMAT;
        }
        if (data_size != 8) {
            set_error(err_msg, err_msg_len,
                      "Line %d: unexpected data-size %d (expected 8)",
                      line_num, data_size);
            fclose(fp);
            return MESH_READ_ERR_FORMAT;
        }
    }

    /* Read $EndMeshFormat */
    if (!read_line(fp, buf, LINE_BUF_SIZE, &line_num) ||
        strncmp(buf, "$EndMeshFormat", 14) != 0) {
        set_error(err_msg, err_msg_len,
                  "Line %d: expected $EndMeshFormat", line_num);
        fclose(fp);
        return MESH_READ_ERR_FORMAT;
    }

    /* ================================================================
     * Scan remaining sections (order may vary)
     * ================================================================ */
    while (read_line(fp, buf, LINE_BUF_SIZE, &line_num)) {

        /* ---- $PhysicalNames ---------------------------------------- */
        if (strncmp(buf, "$PhysicalNames", 14) == 0) {
            int num_names;

            if (!read_line(fp, buf, LINE_BUF_SIZE, &line_num) ||
                sscanf(buf, "%d", &num_names) != 1) {
                set_error(err_msg, err_msg_len,
                          "Line %d: cannot read physical names count",
                          line_num);
                rc = MESH_READ_ERR_SYNTAX;
                goto cleanup;
            }

            for (i = 0; i < num_names && i < MAX_PHYS_GROUPS; i++) {
                int dim, id;
                char name_buf[MAX_PHYS_NAME];

                if (!read_line(fp, buf, LINE_BUF_SIZE, &line_num)) {
                    set_error(err_msg, err_msg_len,
                              "Line %d: unexpected EOF in $PhysicalNames",
                              line_num);
                    rc = MESH_READ_ERR_SYNTAX;
                    goto cleanup;
                }

                /* Format: dimension id "name" */
                if (sscanf(buf, "%d %d", &dim, &id) != 2) {
                    set_error(err_msg, err_msg_len,
                              "Line %d: malformed physical name entry",
                              line_num);
                    rc = MESH_READ_ERR_SYNTAX;
                    goto cleanup;
                }

                /* Extract quoted name */
                {
                    char *q1 = strchr(buf, '"');
                    char *q2 = q1 ? strchr(q1 + 1, '"') : NULL;
                    if (q1 && q2 && q2 > q1 + 1) {
                        size_t nlen = (size_t)(q2 - q1 - 1);
                        if (nlen >= MAX_PHYS_NAME)
                            nlen = MAX_PHYS_NAME - 1;
                        memcpy(name_buf, q1 + 1, nlen);
                        name_buf[nlen] = '\0';
                    } else {
                        /* No quotes -- use a default name */
                        snprintf(name_buf, MAX_PHYS_NAME, "group_%d", id);
                    }
                }

                phys_groups[num_phys_groups].id = id;
                phys_groups[num_phys_groups].dimension = dim;
                strncpy(phys_groups[num_phys_groups].name, name_buf,
                        MAX_PHYS_NAME - 1);
                phys_groups[num_phys_groups].name[MAX_PHYS_NAME - 1] = '\0';
                phys_groups[num_phys_groups].bc_type = name_to_bc(name_buf);
                num_phys_groups++;
            }

            /* Skip to $EndPhysicalNames */
            while (read_line(fp, buf, LINE_BUF_SIZE, &line_num)) {
                if (strncmp(buf, "$EndPhysicalNames", 17) == 0)
                    break;
            }
            continue;
        }

        /* ---- $Nodes ------------------------------------------------ */
        if (strncmp(buf, "$Nodes", 6) == 0) {

            if (!read_line(fp, buf, LINE_BUF_SIZE, &line_num) ||
                sscanf(buf, "%d", &num_nodes) != 1 || num_nodes < 1) {
                set_error(err_msg, err_msg_len,
                          "Line %d: cannot read node count", line_num);
                rc = MESH_READ_ERR_SYNTAX;
                goto cleanup;
            }

            node_ids = (int *)malloc((size_t)num_nodes * sizeof(int));
            node_x   = (double *)malloc((size_t)num_nodes * sizeof(double));
            node_y   = (double *)malloc((size_t)num_nodes * sizeof(double));
            node_z   = (double *)malloc((size_t)num_nodes * sizeof(double));
            if (!node_ids || !node_x || !node_y || !node_z) {
                set_error(err_msg, err_msg_len,
                          "Failed to allocate memory for %d nodes", num_nodes);
                rc = MESH_READ_ERR_ALLOC;
                goto cleanup;
            }

            for (i = 0; i < num_nodes; i++) {
                int nid;
                double x, y, z;

                if (!read_line(fp, buf, LINE_BUF_SIZE, &line_num)) {
                    set_error(err_msg, err_msg_len,
                              "Line %d: unexpected EOF reading nodes",
                              line_num);
                    rc = MESH_READ_ERR_SYNTAX;
                    goto cleanup;
                }

                if (sscanf(buf, "%d %lf %lf %lf", &nid, &x, &y, &z) != 4) {
                    set_error(err_msg, err_msg_len,
                              "Line %d: malformed node entry", line_num);
                    rc = MESH_READ_ERR_SYNTAX;
                    goto cleanup;
                }

                node_ids[i] = nid;
                node_x[i] = x;
                node_y[i] = y;
                node_z[i] = z;

                if (nid > max_node_id)
                    max_node_id = nid;
            }

            /* Build ID-to-index map for non-contiguous IDs */
            id_to_index = (int *)malloc((size_t)(max_node_id + 1) * sizeof(int));
            if (!id_to_index) {
                set_error(err_msg, err_msg_len,
                          "Failed to allocate node ID map (max_id=%d)",
                          max_node_id);
                rc = MESH_READ_ERR_ALLOC;
                goto cleanup;
            }
            /* Initialize all entries to -1 (unmapped) */
            for (i = 0; i <= max_node_id; i++)
                id_to_index[i] = -1;
            for (i = 0; i < num_nodes; i++)
                id_to_index[node_ids[i]] = i;

            /* Skip to $EndNodes */
            while (read_line(fp, buf, LINE_BUF_SIZE, &line_num)) {
                if (strncmp(buf, "$EndNodes", 9) == 0)
                    break;
            }
            continue;
        }

        /* ---- $Elements --------------------------------------------- */
        if (strncmp(buf, "$Elements", 9) == 0) {
            int num_elements;

            /* $Nodes must have been parsed before $Elements */
            if (!id_to_index || num_nodes < 1) {
                set_error(err_msg, err_msg_len,
                          "Line %d: $Elements section found before $Nodes",
                          line_num);
                rc = MESH_READ_ERR_SYNTAX;
                goto cleanup;
            }

            if (!read_line(fp, buf, LINE_BUF_SIZE, &line_num) ||
                sscanf(buf, "%d", &num_elements) != 1) {
                set_error(err_msg, err_msg_len,
                          "Line %d: cannot read element count", line_num);
                rc = MESH_READ_ERR_SYNTAX;
                goto cleanup;
            }

            /* Pre-allocate (upper bound = all elements) */
            tri_capacity = num_elements;
            tri_verts = (int *)malloc((size_t)tri_capacity * 3 * sizeof(int));
            line_capacity = num_elements;
            line_elems = (LineElement *)malloc(
                (size_t)line_capacity * sizeof(LineElement));

            if (!tri_verts || !line_elems) {
                set_error(err_msg, err_msg_len,
                          "Failed to allocate memory for %d elements",
                          num_elements);
                rc = MESH_READ_ERR_ALLOC;
                goto cleanup;
            }

            for (i = 0; i < num_elements; i++) {
                int eid, etype, num_tags;
                int tags[8];
                int j;

                if (!read_line(fp, buf, LINE_BUF_SIZE, &line_num)) {
                    set_error(err_msg, err_msg_len,
                              "Line %d: unexpected EOF reading elements",
                              line_num);
                    rc = MESH_READ_ERR_SYNTAX;
                    goto cleanup;
                }

                /* Parse: elem-id elem-type num-tags [tags...] node-ids... */
                {
                    char *p = buf;
                    char *end;

                    eid = (int)strtol(p, &end, 10);
                    if (end == p) goto elem_parse_error;
                    p = end;
                    (void)eid; /* element ID not used */

                    etype = (int)strtol(p, &end, 10);
                    if (end == p) goto elem_parse_error;
                    p = end;

                    num_tags = (int)strtol(p, &end, 10);
                    if (end == p) goto elem_parse_error;
                    p = end;

                    for (j = 0; j < num_tags && j < 8; j++) {
                        tags[j] = (int)strtol(p, &end, 10);
                        if (end == p) goto elem_parse_error;
                        p = end;
                    }

                    if (etype == GMSH_TYPE_TRIANGLE) {
                        int n0, n1, n2;

                        n0 = (int)strtol(p, &end, 10);
                        if (end == p) goto elem_parse_error;
                        p = end;
                        n1 = (int)strtol(p, &end, 10);
                        if (end == p) goto elem_parse_error;
                        p = end;
                        n2 = (int)strtol(p, &end, 10);
                        if (end == p) goto elem_parse_error;

                        /* Validate node IDs */
                        if (n0 < 1 || n0 > max_node_id ||
                            n1 < 1 || n1 > max_node_id ||
                            n2 < 1 || n2 > max_node_id ||
                            id_to_index[n0] < 0 ||
                            id_to_index[n1] < 0 ||
                            id_to_index[n2] < 0) {
                            set_error(err_msg, err_msg_len,
                                      "Line %d: triangle references invalid "
                                      "node ID (%d, %d, %d)",
                                      line_num, n0, n1, n2);
                            rc = MESH_READ_ERR_SYNTAX;
                            goto cleanup;
                        }

                        /* Store 0-based vertex indices */
                        tri_verts[num_triangles * 3 + 0] = id_to_index[n0];
                        tri_verts[num_triangles * 3 + 1] = id_to_index[n1];
                        tri_verts[num_triangles * 3 + 2] = id_to_index[n2];
                        num_triangles++;

                    } else if (etype == GMSH_TYPE_LINE) {
                        int n0, n1;
                        Mesh2D_BCType bc = MESH_BC_NORMAL;

                        n0 = (int)strtol(p, &end, 10);
                        if (end == p) goto elem_parse_error;
                        p = end;
                        n1 = (int)strtol(p, &end, 10);
                        if (end == p) goto elem_parse_error;

                        /* Look up physical group tag (first tag) for BC */
                        if (num_tags >= 1) {
                            int phys_id = tags[0];
                            int k;
                            for (k = 0; k < num_phys_groups; k++) {
                                if (phys_groups[k].id == phys_id) {
                                    bc = phys_groups[k].bc_type;
                                    break;
                                }
                            }
                        }

                        /* Validate node IDs */
                        if (n0 < 1 || n0 > max_node_id ||
                            n1 < 1 || n1 > max_node_id ||
                            id_to_index[n0] < 0 ||
                            id_to_index[n1] < 0) {
                            set_error(err_msg, err_msg_len,
                                      "Line %d: line element references "
                                      "invalid node ID (%d, %d)",
                                      line_num, n0, n1);
                            rc = MESH_READ_ERR_SYNTAX;
                            goto cleanup;
                        }

                        line_elems[num_lines].v0 = id_to_index[n0];
                        line_elems[num_lines].v1 = id_to_index[n1];
                        line_elems[num_lines].bc_type = bc;
                        num_lines++;
                    }
                    /* Other element types are silently skipped */
                    continue;

                elem_parse_error:
                    set_error(err_msg, err_msg_len,
                              "Line %d: malformed element entry", line_num);
                    rc = MESH_READ_ERR_SYNTAX;
                    goto cleanup;
                }
            }

            /* Skip to $EndElements */
            while (read_line(fp, buf, LINE_BUF_SIZE, &line_num)) {
                if (strncmp(buf, "$EndElements", 12) == 0)
                    break;
            }
            continue;
        }

        /* Unknown sections are skipped (we just keep reading lines) */
    }

    fclose(fp);
    fp = NULL;

    /* ================================================================
     * Validate parsed data
     * ================================================================ */
    if (num_nodes < 3) {
        set_error(err_msg, err_msg_len,
                  "Mesh has only %d nodes (need at least 3)", num_nodes);
        rc = MESH_READ_ERR_NO_NODES;
        goto cleanup;
    }

    if (num_triangles < 1) {
        set_error(err_msg, err_msg_len,
                  "No triangular elements found in %s", filepath);
        rc = MESH_READ_ERR_NO_TRIS;
        goto cleanup;
    }

    /* ================================================================
     * Convert vertex coordinates to meters if US customary units
     * ================================================================ */
    if (unit_sys == UNIT_SYS_US) {
        for (i = 0; i < num_nodes; i++) {
            node_x[i] = unit_length_to_m(node_x[i], unit_sys);
            node_y[i] = unit_length_to_m(node_y[i], unit_sys);
            node_z[i] = unit_length_to_m(node_z[i], unit_sys);
        }
    }

    /* ================================================================
     * Build Mesh2D via the mesh API
     * ================================================================ */

    /* 1. Create mesh */
    rc = mesh2d_create(num_nodes, num_triangles, &mesh);
    if (rc != MESH_OK) {
        set_error(err_msg, err_msg_len,
                  "mesh2d_create failed (error %d)", rc);
        rc = MESH_READ_ERR_MESH;
        goto cleanup;
    }

    /* 2. Fill vertex data (FP64 -> FP32) */
    for (i = 0; i < num_nodes; i++) {
        mesh->vert_x[i] = (float)node_x[i];
        mesh->vert_y[i] = (float)node_y[i];
        mesh->vert_z[i] = (float)node_z[i];
    }

    /* 3. Fill cell_verts */
    memcpy(mesh->cell_verts, tri_verts,
           (size_t)num_triangles * 3 * sizeof(int));

    /* 4. Orient cells (CCW) */
    rc = mesh2d_orient_cells(mesh);
    if (rc != MESH_OK) {
        set_error(err_msg, err_msg_len,
                  "mesh2d_orient_cells failed (error %d)", rc);
        rc = MESH_READ_ERR_MESH;
        goto cleanup;
    }

    /* 5. Build connectivity (creates edges, neighbors) */
    rc = mesh2d_build_connectivity(mesh);
    if (rc != MESH_OK) {
        set_error(err_msg, err_msg_len,
                  "mesh2d_build_connectivity failed (error %d)", rc);
        rc = MESH_READ_ERR_MESH;
        goto cleanup;
    }

    /* 6. Compute geometry (areas, centroids, normals, lengths) */
    rc = mesh2d_compute_geometry(mesh);
    if (rc != MESH_OK) {
        set_error(err_msg, err_msg_len,
                  "mesh2d_compute_geometry failed (error %d)", rc);
        rc = MESH_READ_ERR_MESH;
        goto cleanup;
    }

    /* 7. Set edge_bc from line elements (physical group tags).
     *
     * For each line element, find the matching mesh edge by vertex pair
     * and set its BC type.  Edge matching uses (min_vert, max_vert) since
     * edge_verts stores vertices in CCW order of the left cell, which may
     * differ from the line element's vertex order.
     */
    if (num_lines > 0) {
        int e;
        for (i = 0; i < num_lines; i++) {
            int lv0 = line_elems[i].v0;
            int lv1 = line_elems[i].v1;
            int lmin = (lv0 < lv1) ? lv0 : lv1;
            int lmax = (lv0 < lv1) ? lv1 : lv0;

            for (e = 0; e < mesh->num_edges; e++) {
                int ev0 = mesh->edge_verts[e * 2 + 0];
                int ev1 = mesh->edge_verts[e * 2 + 1];
                int emin = (ev0 < ev1) ? ev0 : ev1;
                int emax = (ev0 < ev1) ? ev1 : ev0;

                if (emin == lmin && emax == lmax) {
                    /* Only tag boundary edges (right_cell == -1) */
                    if (mesh->edge_cells[e * 2 + 1] == -1) {
                        mesh->edge_bc[e] = (int)line_elems[i].bc_type;
                    }
                    break;
                }
            }
        }
    }

    /* For boundary edges that have no matching line element, default to
     * MESH_BC_NORMAL (free outflow). */
    {
        int e;
        for (e = 0; e < mesh->num_edges; e++) {
            if (mesh->edge_cells[e * 2 + 1] == -1 &&
                mesh->edge_bc[e] == MESH_BC_INTERIOR) {
                mesh->edge_bc[e] = MESH_BC_NORMAL;
            }
        }
    }

    /* 8. Build ghost cells */
    rc = mesh2d_build_ghost_cells(mesh);
    if (rc != MESH_OK) {
        set_error(err_msg, err_msg_len,
                  "mesh2d_build_ghost_cells failed (error %d)", rc);
        rc = MESH_READ_ERR_MESH;
        goto cleanup;
    }

    /* 9. Validate */
    rc = mesh2d_validate(mesh);
    if (rc != MESH_OK) {
        set_error(err_msg, err_msg_len,
                  "mesh2d_validate failed (error %d)", rc);
        rc = MESH_READ_ERR_MESH;
        goto cleanup;
    }

    /* Success */
    *out_mesh = mesh;
    mesh = NULL;
    rc = MESH_READ_OK;

cleanup:
    if (fp) fclose(fp);
    free(node_ids);
    free(node_x);
    free(node_y);
    free(node_z);
    free(id_to_index);
    free(tri_verts);
    free(line_elems);
    if (mesh) mesh2d_destroy(&mesh);

    return rc;
}

/* ---- Raw MSH parser ----------------------------------------------------- */

void msh_free_raw(MshRawData *raw)
{
    if (!raw) return;
    free(raw->node_ids);
    free(raw->x);
    free(raw->y);
    free(raw->z);
    free(raw->id_to_index);
    free(raw->tri_nodes);
    memset(raw, 0, sizeof(*raw));
}

int msh_read_raw(const char *filepath, MshRawData *raw)
{
    if (!filepath || !raw) return -1;

    FILE *fp = fopen(filepath, "r");
    if (!fp) {
        fprintf(stderr, "msh_read_raw: cannot open: %s\n", filepath);
        return -1;
    }

    memset(raw, 0, sizeof(*raw));

    char buf[LINE_BUF_SIZE];
    while (fgets(buf, sizeof(buf), fp)) {

        /* ---- $Nodes ---- */
        if (strncmp(buf, "$Nodes", 6) == 0) {
            if (!fgets(buf, sizeof(buf), fp)) goto err;
            raw->num_nodes = atoi(buf);
            if (raw->num_nodes < 1) goto err;

            raw->node_ids = (int *)malloc((size_t)raw->num_nodes * sizeof(int));
            raw->x = (double *)malloc((size_t)raw->num_nodes * sizeof(double));
            raw->y = (double *)malloc((size_t)raw->num_nodes * sizeof(double));
            raw->z = (double *)malloc((size_t)raw->num_nodes * sizeof(double));
            if (!raw->node_ids || !raw->x || !raw->y || !raw->z) goto err;

            for (int i = 0; i < raw->num_nodes; i++) {
                if (!fgets(buf, sizeof(buf), fp)) goto err;
                if (sscanf(buf, "%d %lf %lf %lf",
                           &raw->node_ids[i], &raw->x[i],
                           &raw->y[i], &raw->z[i]) != 4)
                    goto err;
                if (raw->node_ids[i] > raw->max_node_id)
                    raw->max_node_id = raw->node_ids[i];
            }

            /* Build ID-to-index map */
            raw->id_to_index = (int *)malloc(
                (size_t)(raw->max_node_id + 1) * sizeof(int));
            if (!raw->id_to_index) goto err;
            for (int i = 0; i <= raw->max_node_id; i++)
                raw->id_to_index[i] = -1;
            for (int i = 0; i < raw->num_nodes; i++)
                raw->id_to_index[raw->node_ids[i]] = i;

            continue;
        }

        /* ---- $Elements ---- */
        if (strncmp(buf, "$Elements", 9) == 0) {
            if (!fgets(buf, sizeof(buf), fp)) goto err;
            int num_elems = atoi(buf);

            /* Upper-bound allocation */
            raw->tri_nodes = (int *)malloc((size_t)num_elems * 3 * sizeof(int));
            if (!raw->tri_nodes) goto err;

            for (int i = 0; i < num_elems; i++) {
                if (!fgets(buf, sizeof(buf), fp)) goto err;

                char *p = buf, *end;
                /* skip elem-id */
                strtol(p, &end, 10); p = end;
                int etype = (int)strtol(p, &end, 10); p = end;
                int ntags = (int)strtol(p, &end, 10); p = end;

                /* skip tags */
                for (int t = 0; t < ntags; t++) {
                    strtol(p, &end, 10); p = end;
                }

                if (etype == GMSH_TYPE_TRIANGLE) {
                    int n0 = (int)strtol(p, &end, 10); p = end;
                    int n1 = (int)strtol(p, &end, 10); p = end;
                    int n2 = (int)strtol(p, &end, 10);

                    if (n0 < 1 || n0 > raw->max_node_id ||
                        n1 < 1 || n1 > raw->max_node_id ||
                        n2 < 1 || n2 > raw->max_node_id)
                        continue;

                    raw->tri_nodes[raw->num_tris * 3 + 0] =
                        raw->id_to_index[n0];
                    raw->tri_nodes[raw->num_tris * 3 + 1] =
                        raw->id_to_index[n1];
                    raw->tri_nodes[raw->num_tris * 3 + 2] =
                        raw->id_to_index[n2];
                    raw->num_tris++;
                }
            }
            continue;
        }
    }

    fclose(fp);

    if (raw->num_nodes < 3 || raw->num_tris < 1) {
        fprintf(stderr, "msh_read_raw: no triangles found in %s\n", filepath);
        msh_free_raw(raw);
        return -1;
    }
    return 0;

err:
    fclose(fp);
    msh_free_raw(raw);
    return -1;
}
