/*
 * VOF_DIFFUSE_regions.c
 *
 * Wet-aggregate study, item C1-B: per-region volume constraint for the
 * diffuse (Cahn-Hilliard) phase field in planar 2D.
 *
 * Every closed liquid body and every enclosed gas pocket is incompressible and
 * no evaporation or dissolution is modelled, so the area of each is a physical
 * invariant.  The CH scheme does not keep it: the per-stage clip removes the
 * phase at higher pressure, the bulk shift dissolves small pockets, and the MCL
 * projection exchanges liquid with the diffuse solid rim.  Once per step this
 * routine
 *
 *   1. gathers C_L and C_S on rank 0 (physical cells of the first z layer);
 *   2. labels liquid bodies (C_L share >= 0.5) and gas regions (C_G share
 *      >= 0.5) on fluid cells, C_S < DIFFUSE_SOLID_MASS_CUTOFF, 4-connected;
 *      cutting at the solid cutoff also splits regions at the diffuse channel
 *      between touching grains, as in the sharp 2D topology;
 *   3. treats gas regions touching the top boundary row as the open
 *      atmosphere (unconstrained); every other region is constrained;
 *   4. tracks regions from the previous step by overlap: overlapping old and
 *      new regions form families, a family keeps the sum of its old targets
 *      and shares it among its new regions in proportion to their areas;
 *      a region without ancestors is born with its current area as target;
 *   5. measures each region's sharp area, A = sum over its cells and a band of
 *      region_band cells of H(s), where s is the signed distance obtained by
 *      inverting the equilibrium profile, phi = (1 + tanh(s/(2 sqrt2 Cn)))/2,
 *      and H(s) = (1 + tanh(2 s/h))/2.  Bulk shifts of the phase field (C_L =
 *      1 + delta, |delta| ~ 0.01-0.05) change H by < 1e-5 per bulk cell, so
 *      dissolution into the bulk is not mistaken for a volume change, even
 *      summed over a large liquid body;
 *      regions smaller than region_min_cells are free (target = area);
 *   6. corrects each constrained region with at least region_min_cells cells
 *      by adding alpha * phi (1 - phi) to its liquid share on its band cells,
 *      alpha found by bisection so that A = target; liquid bodies and pockets
 *      share interfaces, so the pass is repeated (Gauss-Seidel);
 *   7. scatters the corrected C_L back.
 *
 * Moving grains (region_conserve, S5): when a column deforms, liquid leaves
 * the MCL-filled diffuse rim of moving grains as droplets in the pore gas;
 * they were free while below region_min_cells, and step 4 then adopted them
 * at their area, so the water of a deforming column grew without bound.  With
 * region_conserve = 1, a liquid body below region_min_cells that touches no
 * rim cell (C_S >= cutoff) is a droplet and a liquid region born without
 * ancestors is new water: both take no target and are erased (liquid share 0
 * on the region and its band).  The gas they leave is added to the target of
 * the gas region owning those cells.  Families keep step 4 otherwise: the
 * strong-wetting MCL churn keeps one-cell liquid specks on the rims, which
 * split from and merge into the wedges every few steps.  Gas regions keep
 * step 4 unchanged.
 *
 * Inputs: [vof] region_constraint (0 off / 1 on), region_every (1: steps
 * between corrections), region_band (3), region_min_cells (20), region_log
 * (steps between lines of regions.dat; logged at correction steps only),
 * region_conserve (0), region_gas (1: gas regions are corrected too).
 * Assumes a uniform grid (as LAG_PARTICLE_RESOLVED does).
 */

#include "VOF_DIFFUSE.h"

#include "Boundary.h"
#include "definitions.h"
#include "Display.h"
#include "Memory.h"
#include "TwodOps.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#if defined(VOF_DIFFUSE) && defined(TWOD_CARTESIAN)

#define REG_SOLID_CUTOFF 0.05   /* same as DIFFUSE_SOLID_MASS_CUTOFF */
#define REG_SWEEPS       3
#define REG_BISECT       40

typedef struct {
    int    phase;      /* 1 liquid, 0 gas */
    int    open;       /* gas region touching the top row: unconstrained */
    int    ncells;
    double area;       /* sharp area */
    double target;
} Region;

/* State kept between steps (rank 0 only). */
static int    *reg_prev_label = NULL;   /* signed: +id liquid, -id gas, 0 none */
static Region *reg_prev = NULL;         /* indexed by id, 1..reg_prev_n */
static int     reg_prev_n = 0;
static int     reg_nx = 0, reg_ny = 0;

/* Running totals for the log. */
static int    reg_ncalls = 0;
static double reg_applied_cum = 0.0;   /* sum over steps of |alpha corrections| as liquid area */
static double reg_lost_cum    = 0.0;   /* targets of regions that vanished */
static double reg_erased_cum  = 0.0;   /* C_L area removed from new liquid and detached droplets (region_conserve) */

static inline double reg_clamp(double v, double lo, double hi)
{
    return v < lo ? lo : (v > hi ? hi : v);
}

/* Liquid share of the fluid in a cell. */
static inline double reg_phi(double cl, double cs)
{
    const double fluid = 1.0 - cs;
    return (fluid > 1.0e-12) ? reg_clamp(cl / fluid, 0.0, 1.0) : 0.0;
}

/*
 * Sharp indicator of phase share c (liquid share for liquid, 1 - share for
 * gas): invert the equilibrium profile for the signed distance s, then smooth
 * over half a cell.  At a bulk shift of 0.05 (s ~ 4 h) H differs from 1 by
 * ~1e-5 only.
 */
static inline double reg_sharp(double c, double cn, double h)
{
    const double e = 1.0e-12;
    c = reg_clamp(c, e, 1.0 - e);
    const double s = 2.0 * sqrt(2.0) * cn * atanh(2.0 * c - 1.0);
    return 0.5 * (1.0 + tanh(2.0 * s / h));
}

/* ------------------------------------------------------------------------ */
/*                      gather / scatter of 2D planes                        */
/* ------------------------------------------------------------------------ */

static void reg_local_box(const MAC_grid *grid, int *i0, int *i1, int *j0, int *j1)
{
    *i0 = grid->G_Is;
    *i1 = min(grid->G_Ie, grid->NX - 1);
    *j0 = grid->G_Js;
    *j1 = min(grid->G_Je, grid->NY - 1);
}

/* Gathers field[k0] over the physical cells to rank 0 as a [ny][nx] array. */
static double *reg_gather(Cart3d_bag *db, double ***field)
{
    MAC_grid   *grid   = db->grid;
    Parameters *params = db->params;
    const int nproc = params->size;
    const int k0 = grid->G_Ks;
    int i0, i1, j0, j1;
    reg_local_box(grid, &i0, &i1, &j0, &j1);

    const int ni = i1 - i0, nj = j1 - j0;
    const int nloc = ni * nj;
    double *loc = (double *)malloc((size_t)(nloc > 0 ? nloc : 1) * (4 + 1) * sizeof(double));
    Memory_check_allocation(loc);
    loc[0] = i0; loc[1] = j0; loc[2] = ni; loc[3] = nj;
    for (int j = 0; j < nj; ++j)
        for (int i = 0; i < ni; ++i)
            loc[4 + j * ni + i] = field[k0][j0 + j][i0 + i];

    int nsend = 4 + nloc;
    int *counts = NULL, *displs = NULL;
    double *buf = NULL;
    if (params->rank == 0) {
        counts = (int *)malloc(nproc * sizeof(int));
        displs = (int *)malloc(nproc * sizeof(int));
    }
    MPI_Gather(&nsend, 1, MPI_INT, counts, 1, MPI_INT, 0, PCW);
    int total = 0;
    if (params->rank == 0) {
        for (int r = 0; r < nproc; ++r) { displs[r] = total; total += counts[r]; }
        buf = (double *)malloc((size_t)total * sizeof(double));
        Memory_check_allocation(buf);
    }
    MPI_Gatherv(loc, nsend, MPI_DOUBLE, buf, counts, displs, MPI_DOUBLE, 0, PCW);
    free(loc);

    double *out = NULL;
    if (params->rank == 0) {
        const int nx = params->NXM, ny = params->NYM;
        out = (double *)malloc((size_t)nx * ny * sizeof(double));
        Memory_check_allocation(out);
        for (int r = 0; r < nproc; ++r) {
            const double *b = buf + displs[r];
            const int ri0 = (int)b[0], rj0 = (int)b[1], rni = (int)b[2], rnj = (int)b[3];
            for (int j = 0; j < rnj; ++j)
                for (int i = 0; i < rni; ++i)
                    out[(rj0 + j) * nx + (ri0 + i)] = b[4 + j * rni + i];
        }
        free(buf);
        free(counts);
        free(displs);
    }
    return out;
}

/* Scatters a [ny][nx] array on rank 0 back into field (every z layer). */
static void reg_scatter(Cart3d_bag *db, const double *glob, double ***field)
{
    MAC_grid   *grid   = db->grid;
    Parameters *params = db->params;
    const int nproc = params->size;
    int i0, i1, j0, j1;
    reg_local_box(grid, &i0, &i1, &j0, &j1);
    const int ni = i1 - i0, nj = j1 - j0;

    int box[4] = {i0, j0, ni, nj};
    int *boxes = NULL;
    if (params->rank == 0)
        boxes = (int *)malloc(4 * nproc * sizeof(int));
    MPI_Gather(box, 4, MPI_INT, boxes, 4, MPI_INT, 0, PCW);

    int *counts = NULL, *displs = NULL;
    double *buf = NULL;
    if (params->rank == 0) {
        counts = (int *)malloc(nproc * sizeof(int));
        displs = (int *)malloc(nproc * sizeof(int));
        int total = 0;
        for (int r = 0; r < nproc; ++r) {
            counts[r] = boxes[4 * r + 2] * boxes[4 * r + 3];
            displs[r] = total;
            total += counts[r];
        }
        buf = (double *)malloc((size_t)(total > 0 ? total : 1) * sizeof(double));
        Memory_check_allocation(buf);
        const int nx = params->NXM;
        for (int r = 0; r < nproc; ++r) {
            const int ri0 = boxes[4 * r], rj0 = boxes[4 * r + 1];
            const int rni = boxes[4 * r + 2], rnj = boxes[4 * r + 3];
            for (int j = 0; j < rnj; ++j)
                for (int i = 0; i < rni; ++i)
                    buf[displs[r] + j * rni + i] = glob[(rj0 + j) * nx + (ri0 + i)];
        }
    }
    double *loc = (double *)malloc((size_t)(ni * nj > 0 ? ni * nj : 1) * sizeof(double));
    Memory_check_allocation(loc);
    MPI_Scatterv(buf, counts, displs, MPI_DOUBLE, loc, ni * nj, MPI_DOUBLE, 0, PCW);

    for (int k = grid->G_Ks; k < grid->G_Ke; ++k)
        for (int j = 0; j < nj; ++j)
            for (int i = 0; i < ni; ++i)
                field[k][j0 + j][i0 + i] = loc[j * ni + i];

    free(loc);
    if (params->rank == 0) {
        free(buf);
        free(counts);
        free(displs);
        free(boxes);
    }
}

/* ------------------------------------------------------------------------ */
/*                        labelling (rank 0, serial)                         */
/* ------------------------------------------------------------------------ */

/* 4-connected labels of mask (1..n, 0 outside), BFS with an explicit queue. */
static int reg_label(const unsigned char *mask, int nx, int ny, int *lab, int *queue)
{
    const int n = nx * ny;
    for (int c = 0; c < n; ++c)
        lab[c] = 0;
    int nlab = 0;
    for (int c0 = 0; c0 < n; ++c0) {
        if (!mask[c0] || lab[c0])
            continue;
        ++nlab;
        int head = 0, tail = 0;
        queue[tail++] = c0;
        lab[c0] = nlab;
        while (head < tail) {
            const int c = queue[head++];
            const int i = c % nx, j = c / nx;
            const int nb[4] = {i > 0 ? c - 1 : -1, i < nx - 1 ? c + 1 : -1,
                               j > 0 ? c - nx : -1, j < ny - 1 ? c + nx : -1};
            for (int s = 0; s < 4; ++s) {
                const int d = nb[s];
                if (d >= 0 && mask[d] && !lab[d]) {
                    lab[d] = nlab;
                    queue[tail++] = d;
                }
            }
        }
    }
    return nlab;
}

/*
 * owner[c] = signed id of the region whose cells or band (<= band steps, fluid
 * cells only) reach c first, for regions of one phase (sign > 0 liquid).
 * Multi-source BFS from all region cells at once.
 */
static void reg_band_owner(const int *lab, int sign, const unsigned char *fluid,
                           int nx, int ny, int band, int *owner, int *dist,
                           int *queue)
{
    const int n = nx * ny;
    int tail = 0;
    for (int c = 0; c < n; ++c) {
        owner[c] = 0;
        dist[c] = -1;
        if (lab[c]) {
            owner[c] = sign * lab[c];
            dist[c] = 0;
            queue[tail++] = c;
        }
    }
    int head = 0;
    while (head < tail) {
        const int c = queue[head++];
        if (dist[c] >= band)
            continue;
        const int i = c % nx, j = c / nx;
        const int nb[4] = {i > 0 ? c - 1 : -1, i < nx - 1 ? c + 1 : -1,
                           j > 0 ? c - nx : -1, j < ny - 1 ? c + nx : -1};
        for (int s = 0; s < 4; ++s) {
            const int d = nb[s];
            if (d >= 0 && fluid[d] && dist[d] < 0) {
                dist[d] = dist[c] + 1;
                owner[d] = owner[c];
                queue[tail++] = d;
            }
        }
    }
}

/* ------------------------------------------------------------------------ */
/*                                  driver                                   */
/* ------------------------------------------------------------------------ */

typedef struct {
    int  n;        /* cells in the band (region cells included) */
    int *cells;
} RegBand;

static int reg_find(int *par, int u)
{
    while (par[u] != u) {
        par[u] = par[par[u]];
        u = par[u];
    }
    return u;
}

static double reg_area(const RegBand *b, const double *cl, const double *cs,
                       int phase, double alpha, double cn, double h)
{
    double a = 0.0;
    for (int m = 0; m < b->n; ++m) {
        const int c = b->cells[m];
        double phi = reg_phi(cl[c], cs[c]);
        phi = reg_clamp(phi + alpha * phi * (1.0 - phi), 0.0, 1.0);
        a += reg_sharp(phase ? phi : 1.0 - phi, cn, h);
    }
    return a * h * h;
}

void VOF_DIFFUSE_region_constraint(Cart3d_bag *db, double *applied_out)
{
    Parameters     *params = db->params;
    MAC_grid       *grid   = db->grid;
    VolumeFraction *vof    = db->vof;

    double *cl = reg_gather(db, vof->C_L);
    double *cs = reg_gather(db, vof->C_S);

    double applied = 0.0;

    if (params->rank == 0) {
        const int nx = params->NXM, ny = params->NYM, n = nx * ny;
        const double h = grid->dx_c[0];
        const double cn = params->Cn;
        const int band = (params->region_band > 0) ? params->region_band : 3;
        const int min_cells = params->region_min_cells;
        const int conserve = params->region_conserve;

        unsigned char *fluid = (unsigned char *)malloc(n);
        unsigned char *mask  = (unsigned char *)malloc(n);
        int *labL = (int *)malloc(n * sizeof(int));
        int *labG = (int *)malloc(n * sizeof(int));
        int *queue = (int *)malloc(n * sizeof(int));
        int *ownL = (int *)malloc(n * sizeof(int));
        int *ownG = (int *)malloc(n * sizeof(int));
        int *dist = (int *)malloc(n * sizeof(int));
        Memory_check_allocation(fluid); Memory_check_allocation(mask);
        Memory_check_allocation(labL);  Memory_check_allocation(labG);
        Memory_check_allocation(queue); Memory_check_allocation(ownL);
        Memory_check_allocation(ownG);  Memory_check_allocation(dist);

        for (int c = 0; c < n; ++c)
            fluid[c] = (cs[c] < REG_SOLID_CUTOFF);

        for (int c = 0; c < n; ++c)
            mask[c] = fluid[c] && reg_phi(cl[c], cs[c]) >= 0.5;
        const int nL = reg_label(mask, nx, ny, labL, queue);
        for (int c = 0; c < n; ++c)
            mask[c] = fluid[c] && reg_phi(cl[c], cs[c]) < 0.5;
        const int nG = reg_label(mask, nx, ny, labG, queue);

        /* Regions: ids 1..nL liquid, nL+1..nL+nG gas. */
        const int nR = nL + nG;
        Region *R = (Region *)calloc(nR + 1, sizeof(Region));
        Memory_check_allocation(R);
        for (int r = 1; r <= nL; ++r) R[r].phase = 1;
        for (int r = nL + 1; r <= nR; ++r) R[r].phase = 0;
        int *lab = (int *)malloc(n * sizeof(int));  /* combined id per cell */
        Memory_check_allocation(lab);
        for (int c = 0; c < n; ++c) {
            lab[c] = labL[c] ? labL[c] : (labG[c] ? nL + labG[c] : 0);
            if (lab[c]) R[lab[c]].ncells++;
        }
        for (int i = 0; i < nx; ++i) {
            const int c = (ny - 1) * nx + i;
            if (labG[c]) R[nL + labG[c]].open = 1;
        }

        /* Bands: nearest region of each phase within `band` fluid steps. */
        reg_band_owner(labL, 1, fluid, nx, ny, band, ownL, dist, queue);
        reg_band_owner(labG, 1, fluid, nx, ny, band, ownG, dist, queue);
        int *bn = (int *)calloc(nR + 1, sizeof(int));
        Memory_check_allocation(bn);
        for (int c = 0; c < n; ++c) {
            if (ownL[c]) bn[ownL[c]]++;
            if (ownG[c]) bn[nL + ownG[c]]++;
        }
        RegBand *B = (RegBand *)calloc(nR + 1, sizeof(RegBand));
        Memory_check_allocation(B);
        for (int r = 1; r <= nR; ++r) {
            B[r].cells = (int *)malloc((bn[r] > 0 ? bn[r] : 1) * sizeof(int));
            Memory_check_allocation(B[r].cells);
        }
        for (int c = 0; c < n; ++c) {
            if (ownL[c]) { const int r = ownL[c];      B[r].cells[B[r].n++] = c; }
            if (ownG[c]) { const int r = nL + ownG[c]; B[r].cells[B[r].n++] = c; }
        }
        for (int r = 1; r <= nR; ++r)
            R[r].area = reg_area(&B[r], cl, cs, R[r].phase, 0.0, cn, h);

        /*
         * region_conserve: a liquid body below min_cells that touches no rim
         * cell (C_S >= cutoff) is a droplet.  Droplets take no share of a
         * family target and are erased below.
         */
        unsigned char *drop = (unsigned char *)calloc(nR + 1, 1);
        unsigned char *skip = (unsigned char *)calloc(nR + 1, 1);
        Memory_check_allocation(drop);
        Memory_check_allocation(skip);
        if (conserve) {
            for (int r = 1; r <= nL; ++r) {
                if (R[r].ncells >= min_cells)
                    continue;
                int rim = 0;
                for (int m = 0; m < B[r].n && !rim; ++m) {
                    const int c = B[r].cells[m];
                    if (lab[c] != r)
                        continue;
                    const int i = c % nx, j = c / nx;
                    rim = (i > 0 && !fluid[c - 1]) || (i < nx - 1 && !fluid[c + 1]) ||
                          (j > 0 && !fluid[c - nx]) || (j < ny - 1 && !fluid[c + nx]);
                }
                drop[r] = !rim;
            }
        }

        /* Targets from the previous step's regions (overlap families). */
        if (reg_prev_label != NULL && reg_nx == nx && reg_ny == ny) {
            /* union-find over old ids (1..reg_prev_n) and new ids (offset). */
            const int nO = reg_prev_n, nT = nO + nR;
            const size_t nTs = (size_t)(nT > 0 ? nT : 0) + 1;
            int *par = (int *)malloc(nTs * sizeof(int));
            Memory_check_allocation(par);
            for (int u = 0; u <= nT; ++u) par[u] = u;
            int *hasnew = (int *)calloc((size_t)(nO > 0 ? nO : 0) + 1, sizeof(int));
            int *hasold = (int *)calloc((size_t)(nR > 0 ? nR : 0) + 1, sizeof(int));
            for (int c = 0; c < n; ++c) {
                const int o = reg_prev_label[c], r = lab[c];
                if (o == 0 || r == 0)
                    continue;
                if (reg_prev[o].phase != R[r].phase)
                    continue;
                hasnew[o] = 1;
                hasold[r] = 1;
                const int a = reg_find(par, o), b = reg_find(par, nO + r);
                if (a != b) par[a] = b;
            }
            double *famT = (double *)calloc(nTs, sizeof(double));
            double *famA = (double *)calloc(nTs, sizeof(double));
            int *famOpen = (int *)calloc(nTs, sizeof(int));
            for (int o = 1; o <= nO; ++o) {
                if (!hasnew[o]) {
                    /* Only constrained regions count: one-cell fragments flicker every step. */
                    if (!reg_prev[o].open && reg_prev[o].ncells >= min_cells)
                        reg_lost_cum += reg_prev[o].target;
                    continue;
                }
                const int f = reg_find(par, o);
                famT[f] += reg_prev[o].target;
                famOpen[f] |= reg_prev[o].open;
            }
            for (int r = 1; r <= nR; ++r) {
                if (!hasold[r]) continue;
                const int f = reg_find(par, nO + r);
                if (!drop[r])
                    famA[f] += R[r].area;
                famOpen[f] |= R[r].open;
            }
            for (int r = 1; r <= nR; ++r) {
                if (!hasold[r] || R[r].open) {
                    /* region_conserve: liquid born without ancestors is new water. */
                    R[r].target = (conserve && R[r].phase) ? 0.0 : R[r].area;
                    continue;
                }
                const int f = reg_find(par, nO + r);
                /* A family that was or becomes open to the atmosphere is free. */
                R[r].target = (famOpen[f] || famA[f] <= 0.0) ? R[r].area
                            : famT[f] * R[r].area / famA[f];
            }
            free(par); free(hasnew); free(hasold); free(famT); free(famA); free(famOpen);
        } else {
            for (int r = 1; r <= nR; ++r)
                R[r].target = R[r].area;
        }
        /* Regions too small to correct are free, so no stale target is carried into a merge. */
        for (int r = 1; r <= nR; ++r)
            if (R[r].ncells < min_cells)
                R[r].target = R[r].area;

        /*
         * region_conserve: erase droplets and new liquid (target 0) by setting
         * the liquid share to 0 on the region's cells and band; the bisection
         * below could not empty a saturated core.  The gas left behind is
         * added to the target of the gas region owning those cells, which
         * skips this step's correction (its band may not hold every erased
         * cell yet), so the pocket pass does not turn it back into liquid.
         */
        double erased = 0.0;
        if (conserve) {
            const double h2 = h * h;
            for (int r = 1; r <= nL; ++r) {
                if (!drop[r] && !(R[r].ncells >= min_cells && R[r].target == 0.0))
                    continue;
                double gained = 0.0;
                int g = 0;
                for (int m = 0; m < B[r].n; ++m) {
                    const int c = B[r].cells[m];
                    const double phi = reg_phi(cl[c], cs[c]);
                    gained += (reg_sharp(1.0, cn, h) - reg_sharp(1.0 - phi, cn, h)) * h2;
                    if (!g && ownG[c])
                        g = nL + ownG[c];
                    erased += cl[c] * h2;
                    cl[c] = 0.0;
                }
                R[r].target = 0.0;
                if (g && !R[g].open && R[g].ncells >= min_cells) {
                    R[g].target += gained;
                    skip[g] = 1;
                }
            }
            applied -= erased;
            reg_erased_cum += erased;
        }

        /*
         * Correction: Gauss-Seidel sweeps, pockets then liquid bodies.  Cells
         * whose share is saturated (phi (1 - phi) < 1e-10) do not move with
         * alpha; they are summed once and the bisection runs on the others.
         */
        int bn_max = 1;
        for (int r = 1; r <= nR; ++r)
            if (B[r].n > bn_max) bn_max = B[r].n;
        int *active = (int *)malloc((size_t)bn_max * sizeof(int));
        Memory_check_allocation(active);
        for (int sweep = 0; sweep < REG_SWEEPS; ++sweep) {
            for (int pass = 0; pass < 2; ++pass) {
                const int want_phase = (pass == 0) ? 0 : 1;
                for (int r = 1; r <= nR; ++r) {
                    if (R[r].phase != want_phase || R[r].open || R[r].ncells < min_cells || skip[r])
                        continue;
                    /*
                     * region_gas = 0: gas regions are tracked but not corrected.
                     * A sealed pore whose enclosed area grows as grains separate
                     * cannot keep its gas area; the bisection then saturates and
                     * raises the liquid share of the whole pocket interior
                     * (haze), which breaks up into droplets (S5 report §7).
                     */
                    if (!R[r].phase && !params->region_gas)
                        continue;
                    const double a0 = reg_area(&B[r], cl, cs, R[r].phase, 0.0, cn, h);
                    const double d0 = R[r].target - a0;
                    if (fabs(d0) < 1.0e-6 * h * h)
                        continue;
                    RegBand Ba = {0, active};
                    double a_fix = 0.0;
                    for (int m = 0; m < B[r].n; ++m) {
                        const int c = B[r].cells[m];
                        const double phi = reg_phi(cl[c], cs[c]);
                        if (phi * (1.0 - phi) < 1.0e-10)
                            a_fix += reg_sharp(R[r].phase ? phi : 1.0 - phi, cn, h) * h * h;
                        else
                            active[Ba.n++] = c;
                    }
                    /* liquid share correction: +alpha grows liquid (shrinks gas) */
                    const double sgn = R[r].phase ? 1.0 : -1.0;
                    double lo = -1.0, hi = 1.0;
                    for (int it = 0; it < REG_BISECT; ++it) {
                        const double mid = 0.5 * (lo + hi);
                        const double d = R[r].target - a_fix
                                       - reg_area(&Ba, cl, cs, R[r].phase, sgn * mid, cn, h);
                        if (d > 0.0) lo = mid; else hi = mid;
                    }
                    const double alpha = sgn * 0.5 * (lo + hi);
                    for (int m = 0; m < Ba.n; ++m) {
                        const int c = Ba.cells[m];
                        const double fl = 1.0 - cs[c];
                        const double phi = reg_phi(cl[c], cs[c]);
                        const double nphi = reg_clamp(phi + alpha * phi * (1.0 - phi), 0.0, 1.0);
                        const double ncl = nphi * fl;
                        applied += (ncl - cl[c]) * h * h;
                        cl[c] = ncl;
                    }
                }
            }
        }
        free(active);
        for (int r = 1; r <= nR; ++r)
            R[r].area = reg_area(&B[r], cl, cs, R[r].phase, 0.0, cn, h);
        reg_applied_cum += applied;

        /* Log (not from the call at initialization, where time and ntime are unset). */
        if (reg_ncalls > 0 && params->region_log > 0 && params->ntime % params->region_log == 0) {
            const int first = (params->ntime <= params->region_log);
            FILE *f = fopen("regions.dat", (first && !params->resume) ? "w" : "a");
            if (f != NULL) {
                if (first && !params->resume)
                    fprintf(f, "# time ntime id phase open ncells area target  "
                               "(one line per region; id 0 line: n_regions applied_cum lost_cum erased_cum)\n");
                fprintf(f, "%.8e %d 0 -1 -1 %d %.10e %.10e %.10e\n", params->time, params->ntime,
                        nR, reg_applied_cum, reg_lost_cum, reg_erased_cum);
                for (int r = 1; r <= nR; ++r)
                    if (R[r].ncells >= min_cells || !R[r].open)
                        fprintf(f, "%.8e %d %d %d %d %d %.10e %.10e\n", params->time,
                                params->ntime, r, R[r].phase, R[r].open, R[r].ncells,
                                R[r].area, R[r].target);
                fclose(f);
            }
        }

        /* Keep this step's labelling for the next step. */
        free(reg_prev_label);
        free(reg_prev);
        reg_prev_label = lab;
        reg_prev = R;
        reg_prev_n = nR;
        reg_nx = nx;
        reg_ny = ny;

        for (int r = 1; r <= nR; ++r) free(B[r].cells);
        free(B); free(bn); free(drop); free(skip);
        free(fluid); free(mask); free(labL); free(labG); free(queue);
        free(ownL); free(ownG); free(dist);
    }

    reg_scatter(db, cl, vof->C_L);
    free(cl);
    free(cs);
    reg_ncalls++;

    MPI_Bcast(&applied, 1, MPI_DOUBLE, 0, PCW);
    if (applied_out != NULL)
        *applied_out = applied;

    VOF_DIFFUSE_set_boundary_values(vof->C_L, db);
    VOF_DIFFUSE_update_phase_cache(db);
    VOF_DIFFUSE_set_boundary_values(vof->C_G, db);
}

#else

void VOF_DIFFUSE_region_constraint(Cart3d_bag *db, double *applied_out)
{
    (void)db;
    if (applied_out != NULL)
        *applied_out = 0.0;
}

#endif
