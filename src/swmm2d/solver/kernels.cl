/**
 * @file kernels.cl
 * @brief OpenCL kernels for the 2D shallow water equations solver.
 *
 * Cell-centered FVM on unstructured triangular meshes.
 * HLLC approximate Riemann solver with hydrostatic reconstruction.
 * Forward Euler explicit time integration with semi-implicit Manning friction.
 *
 * Kernel launch order per time step:
 *   1. ghost_cells   (num_ghost_cells work items)
 *   2. edge_flux     (num_edges work items)
 *   3. cell_update   (num_cells work items)
 */

/* ---- Constants ---------------------------------------------------------- */

/* GRAVITY and H_DRY are injected via build options as -DGRAVITY=... -DH_DRY=...
   so they match the host-side Solver2D_Params values. */
#ifndef GRAVITY
#define GRAVITY   9.81f
#endif
#ifndef H_DRY
#define H_DRY     1.0e-4f
#endif
#define DENOM_EPS 1.0e-12f

/* ---- Ghost cell kernel -------------------------------------------------- */

/**
 * Synthesise ghost cell states from boundary condition type and interior cell.
 *
 * @param h, hu, hv       Extended state buffers [num_cells + num_ghost_cells].
 * @param cell_z          Extended bed elevation [num_cells + num_ghost_cells].
 * @param ghost_edge      [num_ghost_cells] boundary edge index for each ghost.
 * @param edge_cells      [num_edges * 2] left/right cell per edge.
 * @param edge_bc         [num_edges] boundary condition type.
 * @param edge_nx, edge_ny [num_edges] outward unit normal of edge.
 * @param bc_values       [num_ghost_cells * 2] interleaved (h_prescribed, q_prescribed).
 * @param num_cells       Number of real cells.
 * @param num_ghost_cells Number of ghost cells.
 */
__kernel void ghost_cells(
    __global float       *h,
    __global float       *hu,
    __global float       *hv,
    __global const float *cell_z,
    __global const int   *ghost_edge,
    __global const int   *edge_cells,
    __global const int   *edge_bc,
    __global const float *edge_nx,
    __global const float *edge_ny,
    __global const float *bc_values,
    const int             num_cells,
    const int             num_ghost_cells)
{
    int k = get_global_id(0);
    if (k >= num_ghost_cells) return;

    int ghost_idx = num_cells + k;
    int eid       = ghost_edge[k];
    int bc_type   = edge_bc[eid];

    /* Find interior cell: one side of the boundary edge is a real cell */
    int cL = edge_cells[eid * 2 + 0];
    int cR = edge_cells[eid * 2 + 1];
    int interior = (cL >= 0 && cL < num_cells) ? cL : cR;

    float h_int  = h[interior];
    float hu_int = hu[interior];
    float hv_int = hv[interior];

    float nx = edge_nx[eid];
    float ny = edge_ny[eid];

    /* Ensure normal points from interior toward ghost.
       Edge normal points left->right. If ghost is on left side, the normal
       points from ghost toward interior, so flip to get interior->ghost. */
    if (cL == ghost_idx) {
        nx = -nx;
        ny = -ny;
    }

    float h_g, hu_g, hv_g;

    if (bc_type == 1) {
        /* WALL: reflect normal velocity, keep tangential */
        float un = hu_int * nx + hv_int * ny;
        h_g  = h_int;
        hu_g = hu_int - 2.0f * un * nx;
        hv_g = hv_int - 2.0f * un * ny;
    }
    else if (bc_type == 2) {
        /* NORMAL (free outflow): zero-gradient, copy interior */
        h_g  = h_int;
        hu_g = hu_int;
        hv_g = hv_int;
    }
    else if (bc_type == 3) {
        /* INFLOW: prescribed depth and unit discharge */
        float h_prescribed = bc_values[k * 2 + 0];
        float q_prescribed = bc_values[k * 2 + 1];
        h_g  = h_prescribed;
        hu_g = q_prescribed * nx;
        hv_g = q_prescribed * ny;
    }
    else if (bc_type == 4) {
        /* WLEVEL: prescribed water surface elevation */
        float eta_prescribed = bc_values[k * 2 + 0];
        float z_ghost = cell_z[ghost_idx];
        h_g = fmax(0.0f, eta_prescribed - z_ghost);
        /* Extrapolate velocity from interior */
        hu_g = hu_int;
        hv_g = hv_int;
    }
    else {
        /* Unknown BC -- treat as wall */
        float un = hu_int * nx + hv_int * ny;
        h_g  = h_int;
        hu_g = hu_int - 2.0f * un * nx;
        hv_g = hv_int - 2.0f * un * ny;
    }

    h[ghost_idx]  = h_g;
    hu[ghost_idx] = hu_g;
    hv[ghost_idx] = hv_g;
}

/* ---- Edge flux kernel (HLLC with hydrostatic reconstruction) ------------ */

/**
 * Compute HLLC numerical flux at each edge with hydrostatic reconstruction.
 *
 * @param h, hu, hv          Extended state buffers.
 * @param cell_z             Extended bed elevation.
 * @param edge_cells         [num_edges * 2] left/right cell indices.
 * @param edge_nx, edge_ny   [num_edges] outward unit normal.
 * @param edge_len           [num_edges] edge length.
 * @param edge_flux          [num_edges * 3] output: (F_h, F_hu, F_hv) * len.
 * @param num_edges          Number of edges.
 */
__kernel void edge_flux(
    __global const float *h,
    __global const float *hu,
    __global const float *hv,
    __global const float *cell_z,
    __global const int   *edge_cells,
    __global const float *edge_nx,
    __global const float *edge_ny,
    __global const float *edge_len,
    __global float       *edge_flux,
    const int             num_edges)
{
    int eid = get_global_id(0);
    if (eid >= num_edges) return;

    int cL = edge_cells[eid * 2 + 0];
    int cR = edge_cells[eid * 2 + 1];

    float nx = edge_nx[eid];
    float ny = edge_ny[eid];
    float len = edge_len[eid];

    /* Raw left/right states */
    float h_L  = h[cL];
    float hu_L = hu[cL];
    float hv_L = hv[cL];
    float z_L  = cell_z[cL];

    float h_R  = h[cR];
    float hu_R = hu[cR];
    float hv_R = hv[cR];
    float z_R  = cell_z[cR];

    /* ---- Hydrostatic reconstruction ---- */
    float eta_L = z_L + h_L;
    float eta_R = z_R + h_R;
    float z_edge = fmax(z_L, z_R);

    float hL_star = fmax(0.0f, eta_L - z_edge);
    float hR_star = fmax(0.0f, eta_R - z_edge);

    /* Reconstruct velocities: preserve if wet, zero if dry */
    float uL, vL, uR, vR;
    if (hL_star > H_DRY && h_L > H_DRY) {
        uL = hu_L / h_L;
        vL = hv_L / h_L;
    } else {
        uL = 0.0f;
        vL = 0.0f;
        hL_star = 0.0f;
    }

    if (hR_star > H_DRY && h_R > H_DRY) {
        uR = hu_R / h_R;
        vR = hv_R / h_R;
    } else {
        uR = 0.0f;
        vR = 0.0f;
        hR_star = 0.0f;
    }

    /* Both sides dry -- zero flux */
    if (hL_star < H_DRY && hR_star < H_DRY) {
        edge_flux[eid * 3 + 0] = 0.0f;
        edge_flux[eid * 3 + 1] = 0.0f;
        edge_flux[eid * 3 + 2] = 0.0f;
        return;
    }

    /* ---- Rotate to edge-normal frame ---- */
    float unL = uL * nx + vL * ny;
    float utL = -uL * ny + vL * nx;
    float unR = uR * nx + vR * ny;
    float utR = -uR * ny + vR * nx;

    /* ---- Wave speed estimates (Davis bounds) ---- */
    float aL = sqrt(GRAVITY * hL_star);
    float aR = sqrt(GRAVITY * hR_star);
    float SL = fmin(unL - aL, unR - aR);
    float SR = fmax(unL + aL, unR + aR);

    /* ---- Contact wave speed ---- */
    float denom = hR_star * (unR - SR) - hL_star * (unL - SL);
    float SM;
    if (fabs(denom) < DENOM_EPS) {
        SM = 0.5f * (SL + SR);
    } else {
        SM = (SL * hR_star * (unR - SR) - SR * hL_star * (unL - SL)) / denom;
    }

    /* ---- Physical fluxes in normal frame ---- */
    float fhL   = hL_star * unL;
    float fhunL = hL_star * unL * unL + 0.5f * GRAVITY * hL_star * hL_star;
    float fhutL = hL_star * unL * utL;

    float fhR   = hR_star * unR;
    float fhunR = hR_star * unR * unR + 0.5f * GRAVITY * hR_star * hR_star;
    float fhutR = hR_star * unR * utR;

    /* Conserved vectors in normal frame */
    float UhL   = hL_star;
    float UhunL = hL_star * unL;
    float UhutL = hL_star * utL;

    float UhR   = hR_star;
    float UhunR = hR_star * unR;
    float UhutR = hR_star * utR;

    /* Star-region states (guarded against division by zero) */
    float dSL = SL - SM;
    float dSR = SR - SM;
    float hstarL = (fabs(dSL) > DENOM_EPS) ? hL_star * (SL - unL) / dSL : hL_star;
    float hstarR = (fabs(dSR) > DENOM_EPS) ? hR_star * (SR - unR) / dSR : hR_star;

    float UstarL_h   = hstarL;
    float UstarL_hun = hstarL * SM;
    float UstarL_hut = hstarL * utL;

    float UstarR_h   = hstarR;
    float UstarR_hun = hstarR * SM;
    float UstarR_hut = hstarR * utR;

    /* ---- HLLC flux selection ---- */
    float Fh, Fhun, Fhut;

    if (SL >= 0.0f) {
        Fh   = fhL;
        Fhun = fhunL;
        Fhut = fhutL;
    } else if (SM >= 0.0f) {
        Fh   = fhL   + SL * (UstarL_h   - UhL);
        Fhun = fhunL + SL * (UstarL_hun - UhunL);
        Fhut = fhutL + SL * (UstarL_hut - UhutL);
    } else if (SR > 0.0f) {
        Fh   = fhR   + SR * (UstarR_h   - UhR);
        Fhun = fhunR + SR * (UstarR_hun - UhunR);
        Fhut = fhutR + SR * (UstarR_hut - UhutR);
    } else {
        Fh   = fhR;
        Fhun = fhunR;
        Fhut = fhutR;
    }

    /* ---- Rotate flux back to Cartesian frame ---- */
    float Fhu = Fhun * nx - Fhut * ny;
    float Fhv = Fhun * ny + Fhut * nx;

    /* Multiply by edge length to get total flux across edge */
    edge_flux[eid * 3 + 0] = Fh  * len;
    edge_flux[eid * 3 + 1] = Fhu * len;
    edge_flux[eid * 3 + 2] = Fhv * len;
}

/* ---- Cell update kernel ------------------------------------------------- */

/**
 * Accumulate edge fluxes, apply hydrostatic bed-slope correction,
 * forward Euler update, and semi-implicit Manning friction.
 *
 * @param h, hu, hv         Extended state buffers (read/write for [0..num_cells)).
 * @param cell_z            Extended bed elevation.
 * @param cell_area         [num_cells] cell area.
 * @param cell_edges        [num_cells * 3] edge indices per cell.
 * @param cell_manning      [num_cells] Manning's n.
 * @param cell_dx           [num_cells] inscribed circle diameter for CFL.
 * @param edge_cells        [num_edges * 2] left/right cell indices.
 * @param edge_nx, edge_ny  [num_edges] edge unit normal.
 * @param edge_len          [num_edges] edge length.
 * @param edge_flux         [num_edges * 3] fluxes from edge_flux kernel.
 * @param dt                Time step size.
 * @param num_cells         Number of real cells.
 */
__kernel void cell_update(
    __global float       *h,
    __global float       *hu,
    __global float       *hv,
    __global const float *cell_z,
    __global const float *cell_area,
    __global const int   *cell_edges,
    __global const float *cell_manning,
    __global const float *cell_dx,
    __global const int   *edge_cells,
    __global const float *edge_nx,
    __global const float *edge_ny,
    __global const float *edge_len,
    __global const float *edge_flux,
    const float           dt,
    const int             num_cells)
{
    int cid = get_global_id(0);
    if (cid >= num_cells) return;

    float h_old  = h[cid];
    float hu_old = hu[cid];
    float hv_old = hv[cid];
    float z_c    = cell_z[cid];
    float area   = cell_area[cid];
    float inv_area = 1.0f / area;

    float sum_fh  = 0.0f;
    float sum_fhu = 0.0f;
    float sum_fhv = 0.0f;

    /* Accumulate fluxes and bed-slope corrections from the 3 edges */
    for (int j = 0; j < 3; j++) {
        int eid = cell_edges[cid * 3 + j];

        float fh  = edge_flux[eid * 3 + 0];
        float fhu = edge_flux[eid * 3 + 1];
        float fhv = edge_flux[eid * 3 + 2];

        /* Determine sign: flux is defined left->right.
           If this cell is the left cell, flux leaves (subtract).
           If this cell is the right cell, flux enters (add). */
        int cL = edge_cells[eid * 2 + 0];
        float sign = (cL == cid) ? -1.0f : 1.0f;

        sum_fh  += sign * fh;
        sum_fhu += sign * fhu;
        sum_fhv += sign * fhv;

        /* ---- Hydrostatic bed-slope correction ---- */
        /* S_pressure = 0.5 * g * (h_cell^2 - h_star_cell^2) * edge_len
           Applied in the outward normal direction from this cell. */
        int cOther = (cL == cid) ? edge_cells[eid * 2 + 1] : cL;
        float z_other = cell_z[cOther];
        float z_e = fmax(z_c, z_other);
        float eta_c = z_c + h_old;
        float h_star_c = fmax(0.0f, eta_c - z_e);

        float Sp = 0.5f * GRAVITY * (h_old * h_old - h_star_c * h_star_c);
        float elen = edge_len[eid];

        /* Outward normal from this cell at this edge */
        float nx = edge_nx[eid];
        float ny = edge_ny[eid];
        float out_nx = (cL == cid) ? nx : -nx;
        float out_ny = (cL == cid) ? ny : -ny;

        /* The bed-slope correction acts as a source in the momentum equation.
           It compensates the pressure difference between the original and
           reconstructed states, ensuring the well-balanced property. */
        sum_fhu += Sp * elen * out_nx;
        sum_fhv += Sp * elen * out_ny;
    }

    /* ---- Forward Euler update ---- */
    float h_new  = h_old  + dt * inv_area * sum_fh;
    float hu_new = hu_old + dt * inv_area * sum_fhu;
    float hv_new = hv_old + dt * inv_area * sum_fhv;

    /* Enforce non-negative depth */
    if (h_new < 0.0f) h_new = 0.0f;

    /* Zero momentum if dry */
    if (h_new < H_DRY) {
        hu_new = 0.0f;
        hv_new = 0.0f;
    } else {
        /* ---- Semi-implicit Manning friction ---- */
        float manning_n = cell_manning[cid];
        if (manning_n > 0.0f && h_old > H_DRY) {
            float u_old = hu_old / h_old;
            float v_old = hv_old / h_old;
            float speed = sqrt(u_old * u_old + v_old * v_old);
            float h43 = pow(h_new, 4.0f / 3.0f);
            if (h43 > DENOM_EPS) {
                float Cf = dt * GRAVITY * manning_n * manning_n * speed / h43;
                float denom = 1.0f + Cf;
                hu_new = hu_new / denom;
                hv_new = hv_new / denom;
            }
        }
    }

    /* Write updated state */
    h[cid]  = h_new;
    hu[cid] = hu_new;
    hv[cid] = hv_new;
}
