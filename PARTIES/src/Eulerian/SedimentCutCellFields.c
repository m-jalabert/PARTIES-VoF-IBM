/*
 * Exact cut-cell content form of the meltwater tracer around resolved grains
 * (VOF_DIFFUSE_SEDIMENT_SCALAR_SUPPORT, key sediment_cut_cell = 1); with
 * sediment_cut_cell = 2 the Yang salt uses the same geometry, openings, face
 * velocity and merging, with its capacity F + delta as the operator weight
 * (1 next to a grain, so there it is the tracer scheme).
 *
 * Scheme S6 of the offline prototype
 * (testcases/ECCO_TESTS/StageB3_scenarios/P1b_shelf/scripts/proto_capacity_transport.py,
 * report RESULTS_DIAG_20261025.md section 6), adapted to the coupled solver
 * (build_v5b).  The conserved quantity is the content q = theta c, theta the
 * exact fluid fraction outside the grains:
 *   - every face covered by a grain for the whole step is closed: it carries no
 *     convective flux, no diffusive flux (opening A = 0) and no blocking term,
 *     so the closed interior holds no content;
 *   - open faces carry the tracer face velocity, and the covered part of each
 *     open face is removed as the exact volume the grain sweeps through it
 *     during the RK stage, B = int (1-A) U.n dt;
 *   - the IBM velocity inside a grain is not rigid (about 1 % of the grain
 *     speed on the first covered faces), so closing those faces would break the
 *     volume balance of the cut cells next to them.  SCC_project adds a
 *     gradient correction, confined to a shell around each grain, that makes
 *     the tracer face velocity satisfy the cut-cell volume balance exactly at
 *     every stage (a uniform tracer stays uniform);
 *   - diffusion faces are weighted by the face opening A times the non-ice
 *     fraction (1 next to the grain; C_L would count the grain twice);
 *   - after every stage, cut cells with theta < 0.5 share one value with their
 *     most fluid neighbour, reached in at most two hops (conservative cell
 *     merging), which keeps the explicit convection stable.
 *
 * Timing.  At stage k the scalars advance over the RK interval
 * [t_k, t_k + 2 beta_k dt] while the particle is still at X(t_k) (the particles
 * move after the flow solve).  The grain the tracer sees therefore follows the
 * predicted path S -> E with
 *     S = X_old + 2 beta_(k-1) dt_(k-1) U_old,   E = X + 2 beta_k dt U,
 * which spans the same interval as the transport.  S at stage k is
 * bit-identical to E at stage k-1 (X_old and U_old are copies of the previous
 * X and U), so successive capacities chain exactly.  The open-face mask is
 * fixed for the whole step (computed at stage 0 from the path S -> X + U dt),
 * because the low-storage RK3 reuses the previous stage's convective term.
 */
#include "definitions.h"
#include "Boundary.h"

#ifdef VOF_DIFFUSE_SEDIMENT_SCALAR_SUPPORT

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include "DataTypes.h"
#include "Array.h"
#include "MyMath.h"
#include "Communication.h"
#include "Conc.h"
#include "Particle.h"
#include "SedimentCutCell.h"
#include "SedimentCutCellFields.h"
#include "VOF_DIFFUSE.h"   /* DIFFUSE_SOLID_MASS_CUTOFF for the Yang salt merge weight */

#if !defined(LAG_PARTICLE_RESOLVED) || !defined(CONC_SOLVE_CG) || !defined(CONC_VOF_PHASEWEIGHTED) \
    || !defined(CONC_CENTRAL) || !defined(GRID_UNIFORM)
#error "sediment_cut_cell needs LAG_PARTICLE_RESOLVED, CONC_SOLVE_CG, CONC_VOF_PHASEWEIGHTED, CONC_CENTRAL and GRID_UNIFORM"
#endif

#define SCC_NSUB 16           /* path sub-intervals of 8 Gauss points (test_scc.c) */
#define SCC_THETA_MERGE 0.5   /* cut cells below this fluid fraction are merged    */
#define SCC_OPEN_EPS 1.0e-9
#define SCC_MASK_MARGIN 0.05  /* closed faces stay this far (cells) inside the grain */
#define SCC_PROJ_PAD 4.0      /* projection shell thickness outside R (cells)      */
#define SCC_PROJ_TOL 1.0e-10  /* relative residual of the projection solve         */
#define SCC_PROJ_MAXIT 2000

/* Minimum-image offset along a periodic axis. */
static inline double scc_wrap(double d, double L, int periodic)
{
	return periodic ? d - L * nearbyint(d / L) : d;
}

static void scc_periodicity(int per[3])
{
#ifdef XPERIODIC
	per[0] = 1;
#else
	per[0] = 0;
#endif
#ifdef YPERIODIC
	per[1] = 1;
#else
	per[1] = 0;
#endif
#ifdef ZPERIODIC
	per[2] = 1;
#else
	per[2] = 0;
#endif
}

/* Distance from point P to the segment A -> B. */
static double scc_seg_dist(const double P[3], const double A[3], const double B[3])
{
	double ab[3], ap[3], t = 0.0, l2 = 0.0;
	for (int d = 0; d < 3; ++d) { ab[d] = B[d] - A[d]; ap[d] = P[d] - A[d]; l2 += ab[d] * ab[d]; }
	if (l2 > 0.0) {
		for (int d = 0; d < 3; ++d) t += ap[d] * ab[d];
		t /= l2;
		if (t < 0.0) t = 0.0;
		if (t > 1.0) t = 1.0;
	}
	double s = 0.0;
	for (int d = 0; d < 3; ++d) { const double e = A[d] + t * ab[d] - P[d]; s += e * e; }
	return sqrt(s);
}

/* Inside volume of the cell centred at rel (relative to the sphere centre). */
static double scc_cell_inside(const double rel[3], double h, double R)
{
	const double dist = sqrt(rel[0] * rel[0] + rel[1] * rel[1] + rel[2] * rel[2]);
	const double half_diag = 0.8660254037844387 * h;
	if (dist >= R + half_diag) return 0.0;
	if (dist <= R - half_diag) return h * h * h;
	return scc_box_sphere_volume(rel[0] - .5 * h, rel[0] + .5 * h, rel[1] - .5 * h, rel[1] + .5 * h,
	                             rel[2] - .5 * h, rel[2] + .5 * h, R);
}

/* Covered fraction of the face on `axis` centred at rel. */
static double scc_face_covered(int axis, const double rel[3], double h, double R)
{
	const double dist = sqrt(rel[0] * rel[0] + rel[1] * rel[1] + rel[2] * rel[2]);
	const double half_diag = 0.7071067811865476 * h;
	if (dist >= R + half_diag) return 0.0;
	if (dist <= R - half_diag) return 1.0;
	const int i1 = (axis + 1) % 3, i2 = (axis + 2) % 3;
	return 1.0 - scc_face_open(rel[axis], rel[i1] - .5 * h, rel[i1] + .5 * h,
	                           rel[i2] - .5 * h, rel[i2] + .5 * h, R);
}

/* Largest corner distance of the face on `axis` centred at rel. */
static double scc_face_far(int axis, const double rel[3], double h)
{
	const int i1 = (axis + 1) % 3, i2 = (axis + 2) % 3;
	const double a = fabs(rel[i1]) + 0.5 * h, b = fabs(rel[i2]) + 0.5 * h;
	return sqrt(rel[axis] * rel[axis] + a * a + b * b);
}

/* Swept blocking volume per unit area of the face on `axis` centred at rel,
 * for a centre moving from -dX to 0 (frame of the end position). */
static double scc_face_swept(int axis, const double rel[3], const double dX[3], double h, double R)
{
	const double zero[3] = {0.0, 0.0, 0.0};
	const double X0[3] = {-dX[0], -dX[1], -dX[2]};
	const double half_diag = 0.7071067811865476 * h;
	const double dmin = scc_seg_dist(rel, X0, zero);
	if (dmin >= R + half_diag) return 0.0;
	double d0 = 0.0, d1 = 0.0;
	for (int d = 0; d < 3; ++d) { d0 += (rel[d] - X0[d]) * (rel[d] - X0[d]); d1 += rel[d] * rel[d]; }
	if (sqrt(fmax(d0, d1)) <= R - half_diag)
		return dX[axis];                              /* covered all along the path */
	const int i1 = (axis + 1) % 3, i2 = (axis + 2) % 3;
	return scc_swept_blocking(axis, rel[axis], rel[i1] - .5 * h, rel[i1] + .5 * h,
	                          rel[i2] - .5 * h, rel[i2] + .5 * h, R, X0, zero, SCC_NSUB);
}

/* Predicted path S -> E of a particle for the current stage (header comment). */
static void scc_stage_path(const Particle *p, const Parameters *params, double S[3], double E[3])
{
	const double BET[] = {BETA};
	int k = params->which_stage;
	if (k < 0 || k > 2) k = 0;                        /* initialisation call */
	const int kp = (k + 2) % 3;
	double dtp = (k == 0) ? params->dt_old : params->dt;
	double dt = params->dt;
	if (!isfinite(dtp) || dtp < 0.0) dtp = 0.0;
	if (!isfinite(dt) || dt < 0.0) dt = 0.0;
	for (int d = 0; d < 3; ++d) {
		S[d] = p->X_old[d] + 2.0 * BET[kp] * dtp * p->U_old[d];
		E[d] = p->X[d] + 2.0 * BET[k] * dt * p->U[d];
	}
}

static double scc_spacing(MAC_grid *grid)
{
	return grid->xc[grid->G_Is + 1] - grid->xc[grid->G_Is];
}

/* Particles whose geometry can reach the local array, projection shell included. */
static Particle *scc_particles(Cart3d_bag *db, int l, int *np)
{
	Particle_list *lists[2] = {db->lag->p_mobile_list, db->lag->p_fixed_list};
	const double extra = (db->params->ghost_nodes + SCC_PROJ_PAD + 3.0) * scc_spacing(db->grid);
	return Particle_collect_owned_centers(lists[l], db, extra, np);
}

void SCC_update_geometry(Cart3d_bag *db)
{
	Parameters *params = db->params;
	MAC_grid *grid = db->grid;
	VolumeFraction *vof = db->vof;
	if (!params->sediment_cut_cell || db->lag == NULL)
		return;
	if (params->ghost_nodes < 3 || params->V_s0[2] != 0.0 || !params->yang_support_capacity ||
	    params->sediment_cut_cell > 2 || (params->sediment_cut_cell == 2 && !params->yang_salt_transport)) {
		if (params->rank == 0)
			printf("sediment_cut_cell = 1 or 2 needs ghost_nodes >= 3, V_s0 = 0 and yang_support_capacity = 1 "
			       "(the face diffusivity uses the non-ice fraction); 2 also needs yang_salt_transport = 1\n");
		MPI_Abort(PCW, 97);
	}

	const double h = scc_spacing(grid);
	const int stage0 = (params->which_stage == 0);
	const double L[3] = {params->Lx, params->Ly, params->Lz};
	int per[3];
	scc_periodicity(per);
	double dt = params->dt;
	if (!isfinite(dt) || dt < 0.0) dt = 0.0;

	Array_set_withghost(vof->scc_theta, 1.0, grid, params);
	Array_set_withghost(vof->scc_theta_old, 1.0, grid, params);
	Array_set_withghost(vof->scc_Ax, 1.0, grid, params);
	Array_set_withghost(vof->scc_Ay, 1.0, grid, params);
	Array_set_withghost(vof->scc_Az, 1.0, grid, params);
	Array_set_withghost(vof->scc_Bx, 0.0, grid, params);
	Array_set_withghost(vof->scc_By, 0.0, grid, params);
	Array_set_withghost(vof->scc_Bz, 0.0, grid, params);
	if (stage0) {
		Array_set_withghost(vof->scc_ox, 1.0, grid, params);
		Array_set_withghost(vof->scc_oy, 1.0, grid, params);
		Array_set_withghost(vof->scc_oz, 1.0, grid, params);
	}

	double ***A[3] = {vof->scc_Ax, vof->scc_Ay, vof->scc_Az};
	double ***B[3] = {vof->scc_Bx, vof->scc_By, vof->scc_Bz};
	double ***O[3] = {vof->scc_ox, vof->scc_oy, vof->scc_oz};
	const double *cg[3] = {grid->xc, grid->yc, grid->zc};
	const double margin = SCC_MASK_MARGIN * h;

	for (int l = 0; l < 2; ++l) {
		int np = 0;
		Particle *ps = scc_particles(db, l, &np);
		for (int n = 0; n < np; ++n) {
			const Particle *p = &ps[n];
			const double R = p->R;
			double S[3], E[3], dX[3], eP[3];
			scc_stage_path(p, params, S, E);
			for (int d = 0; d < 3; ++d) {
				dX[d] = scc_wrap(E[d] - S[d], L[d], per[d]);
				eP[d] = E[d] - (p->X[d] + dt * p->U[d]);   /* E - end of the step */
			}
			const double reach = R + sqrt(dX[0] * dX[0] + dX[1] * dX[1] + dX[2] * dX[2])
			                   + (stage0 ? sqrt(eP[0] * eP[0] + eP[1] * eP[1] + eP[2] * eP[2]) : 0.0)
			                   + 2.0 * h;
			for (int k = grid->L_Ks; k < grid->L_Ke; ++k) {
				const double rz = scc_wrap(cg[2][k] - E[2], L[2], per[2]);
				if (fabs(rz) > reach) continue;
				for (int j = grid->L_Js; j < grid->L_Je; ++j) {
					const double ry = scc_wrap(cg[1][j] - E[1], L[1], per[1]);
					if (fabs(ry) > reach) continue;
					for (int i = grid->L_Is; i < grid->L_Ie; ++i) {
						const double rx = scc_wrap(cg[0][i] - E[0], L[0], per[0]);
						if (fabs(rx) > reach) continue;
						const double rc[3] = {rx, ry, rz};
						/* relative to S directly, so theta_old repeats the previous
						 * stage's theta bit for bit */
						const double rs[3] = {scc_wrap(cg[0][i] - S[0], L[0], per[0]),
						                      scc_wrap(cg[1][j] - S[1], L[1], per[1]),
						                      scc_wrap(cg[2][k] - S[2], L[2], per[2])};
						vof->scc_theta[k][j][i] -= scc_cell_inside(rc, h, R) / (h * h * h);
						vof->scc_theta_old[k][j][i] -= scc_cell_inside(rs, h, R) / (h * h * h);
						for (int ax = 0; ax < 3; ++ax) {
							double rf[3] = {rx, ry, rz}, rfs[3] = {rs[0], rs[1], rs[2]};
							rf[ax] -= 0.5 * h;                      /* low face of the cell */
							rfs[ax] -= 0.5 * h;
							A[ax][k][j][i] -= scc_face_covered(ax, rf, h, R);
							B[ax][k][j][i] += scc_face_swept(ax, rf, dX, h, R);
							if (stage0) {
								/* closed for the step: covered, with a margin, at the
								 * path start and at the predicted end of the step;
								 * the sphere is convex, so also in between */
								const double rfp[3] = {rf[0] + eP[0], rf[1] + eP[1], rf[2] + eP[2]};
								if (scc_face_far(ax, rfs, h) <= R - margin &&
								    scc_face_far(ax, rfp, h) <= R - margin)
									O[ax][k][j][i] = 0.0;
							}
						}
					}
				}
			}
		}
		free(ps);
	}

	for (int k = grid->L_Ks; k < grid->L_Ke; ++k)
		for (int j = grid->L_Js; j < grid->L_Je; ++j)
			for (int i = grid->L_Is; i < grid->L_Ie; ++i) {
				vof->scc_theta[k][j][i] = fmin(1.0, fmax(0.0, vof->scc_theta[k][j][i]));
				vof->scc_theta_old[k][j][i] = fmin(1.0, fmax(0.0, vof->scc_theta_old[k][j][i]));
				for (int ax = 0; ax < 3; ++ax)
					A[ax][k][j][i] = fmin(1.0, fmax(0.0, A[ax][k][j][i]));
			}

	/* Closed faces the grain uncovered anyway (path prediction error larger than
	 * the margin).  They stay closed for the step; SCC_project keeps the volume
	 * balance exact.  Counted on owned low faces for the log. */
	long opened = 0, total = 0;
	for (int k = grid->G_Ks; k < grid->G_Ke; ++k)
		for (int j = grid->G_Js; j < grid->G_Je; ++j)
			for (int i = grid->G_Is; i < grid->G_Ie; ++i)
				for (int ax = 0; ax < 3; ++ax)
					if (O[ax][k][j][i] < 0.5 && A[ax][k][j][i] > SCC_OPEN_EPS)
						opened++;
	MPI_Allreduce(&opened, &total, 1, MPI_LONG, MPI_SUM, PCW);
	if (total > 0 && params->rank == 0)
		printf("SCC_MASK %ld closed faces opened during the step (stage %d)\n", total, params->which_stage);
}

/*
 * Tracer velocity projection.  For every cell with an open face, the stage
 * update of a uniform tracer must change the content by exactly
 * theta(E) - theta(S) = sum_all B n / h.  With closed faces carrying nothing,
 * that requires (outward normals n, closed faces O = 0)
 *     sum_open ut^k n = -( sum_closed B n + Z_k dt D_i^(k-1) ) / (G_k dt),
 * D_i^(k-1) = sum_open ut^(k-1) n from the previous stage (low-storage RK3).
 * Writing ut = u + grad(phi) on the faces of a shell around each grain gives
 * the Neumann graph Laplacian  L phi = h s  with
 *     s_i = sum_closed u n - ( sum_closed B n + Z_k dt D_i^(k-1) ) / (G_k dt),
 * which vanishes for a rigid interior.  The sources sum to zero over the shell
 * (u and B balance on every closed cell), and the correction is of the size of
 * the interior IBM slip.
 */
static int scc_has_open_face(VolumeFraction *vof, int k, int j, int i)
{
	return vof->scc_ox[k][j][i] > 0.5 || vof->scc_ox[k][j][i + 1] > 0.5 ||
	       vof->scc_oy[k][j][i] > 0.5 || vof->scc_oy[k][j + 1][i] > 0.5 ||
	       vof->scc_oz[k][j][i] > 0.5 || vof->scc_oz[k + 1][j][i] > 0.5;
}

/* Face (low face of cell (k,j,i) on axis ax) active in the projection. */
static inline int scc_active_face(VolumeFraction *vof, int ax, int k, int j, int i)
{
	double ***O = ax == 0 ? vof->scc_ox : ax == 1 ? vof->scc_oy : vof->scc_oz;
	double ***dm = vof->scc_dm;
	const int km = k - (ax == 2), jm = j - (ax == 1), im = i - (ax == 0);
	return O[k][j][i] > 0.5 && dm[k][j][i] > 0.5 && dm[km][jm][im] > 0.5;
}

/* (M x)_i = sum over active faces of (x_i - x_nb): minus the graph Laplacian. */
static void scc_proj_apply(VolumeFraction *vof, double ***x, double ***Mx, MAC_grid *grid,
                           int Ie, int Je, int Ke)
{
	for (int k = grid->G_Ks; k < Ke; ++k)
		for (int j = grid->G_Js; j < Je; ++j)
			for (int i = grid->G_Is; i < Ie; ++i) {
				if (vof->scc_dm[k][j][i] < 0.5) { Mx[k][j][i] = 0.0; continue; }
				const double x0 = x[k][j][i];
				double s = 0.0;
				if (scc_active_face(vof, 0, k, j, i + 1)) s += x0 - x[k][j][i + 1];
				if (scc_active_face(vof, 0, k, j, i))     s += x0 - x[k][j][i - 1];
				if (scc_active_face(vof, 1, k, j + 1, i)) s += x0 - x[k][j + 1][i];
				if (scc_active_face(vof, 1, k, j, i))     s += x0 - x[k][j - 1][i];
				if (scc_active_face(vof, 2, k + 1, j, i)) s += x0 - x[k + 1][j][i];
				if (scc_active_face(vof, 2, k, j, i))     s += x0 - x[k - 1][j][i];
				Mx[k][j][i] = s;
			}
}

static int scc_proj_degree(VolumeFraction *vof, int k, int j, int i)
{
	return scc_active_face(vof, 0, k, j, i + 1) + scc_active_face(vof, 0, k, j, i) +
	       scc_active_face(vof, 1, k, j + 1, i) + scc_active_face(vof, 1, k, j, i) +
	       scc_active_face(vof, 2, k + 1, j, i) + scc_active_face(vof, 2, k, j, i);
}

void SCC_project(Cart3d_bag *db)
{
	Parameters *params = db->params;
	MAC_grid *grid = db->grid;
	VolumeFraction *vof = db->vof;
	if (!params->sediment_cut_cell || db->lag == NULL)
		return;

	const double GAM[] = {GAMMA}, ZET[] = {ZETA};
	const int stage = params->which_stage;
	const double dt = params->dt;
	const double h = scc_spacing(grid), ih = 1.0 / h;
	const double L[3] = {params->Lx, params->Ly, params->Lz};
	int per[3];
	scc_periodicity(per);
	const double *cg[3] = {grid->xc, grid->yc, grid->zc};
	double ***u = db->u->data, ***v = db->v->data, ***w = db->w->data;
	double ***dm = vof->scc_dm, ***phi = vof->scc_phi, ***s = vof->scc_s;
	double ***r = vof->scc_pr, ***pp = vof->scc_pp, ***ap = vof->scc_pap, ***z = vof->scc_pz;
	double ***Bx = vof->scc_Bx, ***By = vof->scc_By, ***Bz = vof->scc_Bz;
	double ***ox = vof->scc_ox, ***oy = vof->scc_oy, ***oz = vof->scc_oz;
	const int Ie = min(grid->G_Ie, grid->NX - 1);
	const int Je = min(grid->G_Je, grid->NY - 1);
	const int Ke = min(grid->G_Ke, grid->NZ - 1);

	/* Domain, fixed for the step: cells with an open face within R + pad of a
	 * grain.  Computed redundantly over the local array (ghosts included). */
	if (stage == 0) {
		Array_set_withghost(dm, 0.0, grid, params);
		for (int l = 0; l < 2; ++l) {
			int np = 0;
			Particle *ps = scc_particles(db, l, &np);
			for (int n = 0; n < np; ++n) {
				double S[3], E[3];
				scc_stage_path(&ps[n], params, S, E);
				const double rad = ps[n].R + SCC_PROJ_PAD * h;
				for (int k = grid->L_Ks; k < grid->L_Ke - 1; ++k) {
					const double rz = scc_wrap(cg[2][k] - E[2], L[2], per[2]);
					if (fabs(rz) > rad) continue;
					for (int j = grid->L_Js; j < grid->L_Je - 1; ++j) {
						const double ry = scc_wrap(cg[1][j] - E[1], L[1], per[1]);
						if (fabs(ry) > rad || j < 0 || j > grid->NY - 2) continue;
						for (int i = grid->L_Is; i < grid->L_Ie - 1; ++i) {
							const double rx = scc_wrap(cg[0][i] - E[0], L[0], per[0]);
							if (rx * rx + ry * ry + rz * rz <= rad * rad && scc_has_open_face(vof, k, j, i))
								dm[k][j][i] = 1.0;
						}
					}
				}
			}
			free(ps);
		}
	}

	/* Source on owned domain cells, rhs = -h s (M = -L is positive semi-definite). */
	const double gdt = GAM[stage] * dt, zdt = ZET[stage] * dt;
	double loc[3] = {0.0, 0.0, 0.0}, glob[3];          /* sum s, count, max |s| */
	for (int k = grid->G_Ks; k < Ke; ++k)
		for (int j = grid->G_Js; j < Je; ++j)
			for (int i = grid->G_Is; i < Ie; ++i) {
				s[k][j][i] = 0.0;
				if (dm[k][j][i] < 0.5) continue;
				const double cu = (1.0 - ox[k][j][i + 1]) * u[k][j][i + 1] - (1.0 - ox[k][j][i]) * u[k][j][i]
				                + (1.0 - oy[k][j + 1][i]) * v[k][j + 1][i] - (1.0 - oy[k][j][i]) * v[k][j][i]
				                + (1.0 - oz[k + 1][j][i]) * w[k + 1][j][i] - (1.0 - oz[k][j][i]) * w[k][j][i];
				const double cb = (1.0 - ox[k][j][i + 1]) * Bx[k][j][i + 1] - (1.0 - ox[k][j][i]) * Bx[k][j][i]
				                + (1.0 - oy[k][j + 1][i]) * By[k][j + 1][i] - (1.0 - oy[k][j][i]) * By[k][j][i]
				                + (1.0 - oz[k + 1][j][i]) * Bz[k + 1][j][i] - (1.0 - oz[k][j][i]) * Bz[k][j][i];
				const double si = gdt > 0.0 ? cu - (cb + zdt * vof->scc_dprev[k][j][i]) / gdt : 0.0;
				s[k][j][i] = si;
				loc[0] += si; loc[1] += 1.0; loc[2] = fmax(loc[2], fabs(si));
			}
	MPI_Allreduce(loc, glob, 2, MPI_DOUBLE, MPI_SUM, PCW);
	MPI_Allreduce(&loc[2], &glob[2], 1, MPI_DOUBLE, MPI_MAX, PCW);
	const double mean = glob[1] > 0.0 ? glob[0] / glob[1] : 0.0;

	/* Jacobi-preconditioned CG on M phi = -h (s - mean), warm start from the
	 * previous stage's potential (restricted to the domain). */
	double bb_loc = 0.0, bb;
	for (int k = grid->G_Ks; k < Ke; ++k)
		for (int j = grid->G_Js; j < Je; ++j)
			for (int i = grid->G_Is; i < Ie; ++i) {
				if (dm[k][j][i] < 0.5) { phi[k][j][i] = 0.0; continue; }
				s[k][j][i] = -h * (s[k][j][i] - mean);
				bb_loc += s[k][j][i] * s[k][j][i];
			}
	MPI_Allreduce(&bb_loc, &bb, 1, MPI_DOUBLE, MPI_SUM, PCW);
	int it = 0;
	double rel = 0.0;
	if (bb > 0.0) {
		Communication_update_ghost_nodes_flow_variable(phi, 'c', 1, db);
		scc_proj_apply(vof, phi, ap, grid, Ie, Je, Ke);
		double rz_loc = 0.0, rz;
		for (int k = grid->G_Ks; k < Ke; ++k)
			for (int j = grid->G_Js; j < Je; ++j)
				for (int i = grid->G_Is; i < Ie; ++i) {
					if (dm[k][j][i] < 0.5) { r[k][j][i] = z[k][j][i] = pp[k][j][i] = 0.0; continue; }
					const int deg = scc_proj_degree(vof, k, j, i);
					r[k][j][i] = s[k][j][i] - ap[k][j][i];
					z[k][j][i] = deg > 0 ? r[k][j][i] / deg : 0.0;
					pp[k][j][i] = z[k][j][i];
					rz_loc += r[k][j][i] * z[k][j][i];
				}
		MPI_Allreduce(&rz_loc, &rz, 1, MPI_DOUBLE, MPI_SUM, PCW);
		const double tol2 = SCC_PROJ_TOL * SCC_PROJ_TOL * bb;
		double rr = 2.0 * tol2 + 1.0;
		while (it < SCC_PROJ_MAXIT) {
			it++;
			Communication_update_ghost_nodes_flow_variable(pp, 'c', 1, db);
			scc_proj_apply(vof, pp, ap, grid, Ie, Je, Ke);
			double pap_loc = 0.0, pap;
			for (int k = grid->G_Ks; k < Ke; ++k)
				for (int j = grid->G_Js; j < Je; ++j)
					for (int i = grid->G_Is; i < Ie; ++i)
						pap_loc += pp[k][j][i] * ap[k][j][i];
			MPI_Allreduce(&pap_loc, &pap, 1, MPI_DOUBLE, MPI_SUM, PCW);
			if (!(pap > 0.0)) break;
			const double alpha = rz / pap;
			double two_loc[2] = {0.0, 0.0}, two[2];
			for (int k = grid->G_Ks; k < Ke; ++k)
				for (int j = grid->G_Js; j < Je; ++j)
					for (int i = grid->G_Is; i < Ie; ++i) {
						if (dm[k][j][i] < 0.5) continue;
						phi[k][j][i] += alpha * pp[k][j][i];
						r[k][j][i] -= alpha * ap[k][j][i];
						const int deg = scc_proj_degree(vof, k, j, i);
						z[k][j][i] = deg > 0 ? r[k][j][i] / deg : 0.0;
						two_loc[0] += r[k][j][i] * r[k][j][i];
						two_loc[1] += r[k][j][i] * z[k][j][i];
					}
			MPI_Allreduce(two_loc, two, 2, MPI_DOUBLE, MPI_SUM, PCW);
			rr = two[0];
			if (rr <= tol2) break;
			const double beta = two[1] / rz;
			rz = two[1];
			for (int k = grid->G_Ks; k < Ke; ++k)
				for (int j = grid->G_Js; j < Je; ++j)
					for (int i = grid->G_Is; i < Ie; ++i)
						pp[k][j][i] = dm[k][j][i] > 0.5 ? z[k][j][i] + beta * pp[k][j][i] : 0.0;
		}
		rel = sqrt(rr / bb);
	}

	/* Face corrections over the local array, and the next stage's open outflow. */
	Communication_update_ghost_nodes_flow_variable(phi, 'c', params->ghost_nodes, db);
	Array_set_withghost(vof->scc_dux, 0.0, grid, params);
	Array_set_withghost(vof->scc_duy, 0.0, grid, params);
	Array_set_withghost(vof->scc_duz, 0.0, grid, params);
	if (bb > 0.0)
		for (int k = grid->L_Ks + 1; k < grid->L_Ke; ++k)
			for (int j = grid->L_Js + 1; j < grid->L_Je; ++j)
				for (int i = grid->L_Is + 1; i < grid->L_Ie; ++i) {
					if (scc_active_face(vof, 0, k, j, i)) vof->scc_dux[k][j][i] = (phi[k][j][i] - phi[k][j][i - 1]) * ih;
					if (scc_active_face(vof, 1, k, j, i)) vof->scc_duy[k][j][i] = (phi[k][j][i] - phi[k][j - 1][i]) * ih;
					if (scc_active_face(vof, 2, k, j, i)) vof->scc_duz[k][j][i] = (phi[k][j][i] - phi[k - 1][j][i]) * ih;
				}
	double ***dux = vof->scc_dux, ***duy = vof->scc_duy, ***duz = vof->scc_duz;
	for (int k = grid->G_Ks; k < Ke; ++k)
		for (int j = grid->G_Js; j < Je; ++j)
			for (int i = grid->G_Is; i < Ie; ++i)
				vof->scc_dprev[k][j][i] =
				      ox[k][j][i + 1] * (u[k][j][i + 1] + dux[k][j][i + 1]) - ox[k][j][i] * (u[k][j][i] + dux[k][j][i])
				    + oy[k][j + 1][i] * (v[k][j + 1][i] + duy[k][j + 1][i]) - oy[k][j][i] * (v[k][j][i] + duy[k][j][i])
				    + oz[k + 1][j][i] * (w[k + 1][j][i] + duz[k + 1][j][i]) - oz[k][j][i] * (w[k][j][i] + duz[k][j][i]);

	if (params->rank == 0 && (stage == 0 || rel > SCC_PROJ_TOL))
		printf("SCC_PROJ stage %d it %d rel %.3e smax %.3e cells %.0f\n", stage, it, rel, glob[2], glob[1]);
}

void SCC_add_rhs(Cart3d_bag *db, int iconc)
{
	Parameters *params = db->params;
	if (!SCC_active(params, iconc))
		return;
	MAC_grid *grid = db->grid;
	VolumeFraction *vof = db->vof;
	double ***c = db->c[iconc]->data;
	double ***rhs = db->c[iconc]->ng_rhs;
	const double BET[] = {BETA};
	const double a_dt = 1.0 / (params->dt * BET[params->which_stage]);
	const double ih = 1.0 / scc_spacing(grid);
	double ***Bx = vof->scc_Bx, ***By = vof->scc_By, ***Bz = vof->scc_Bz;
	double ***ox = vof->scc_ox, ***oy = vof->scc_oy, ***oz = vof->scc_oz;

	const int Ie = min(grid->G_Ie, grid->NX - 1);
	const int Je = min(grid->G_Je, grid->NY - 1);
	const int Ke = min(grid->G_Ke, grid->NZ - 1);
	for (int k = grid->G_Ks; k < Ke; ++k)
		for (int j = grid->G_Js; j < Je; ++j)
			for (int i = grid->G_Is; i < Ie; ++i) {
				const double c0 = c[k][j][i];
				/* content form: Conc_set_RHS added c a_dt, the content is theta_old c */
				double r = (SCC_capacity(vof->scc_theta_old[k][j][i]) - 1.0) * c0;
				/* swept blocking on open faces, + div(B c_f) */
				r += ih * (ox[k][j][i + 1] * Bx[k][j][i + 1] * .5 * (c0 + c[k][j][i + 1])
				         - ox[k][j][i] * Bx[k][j][i] * .5 * (c0 + c[k][j][i - 1])
				         + oy[k][j + 1][i] * By[k][j + 1][i] * .5 * (c0 + c[k][j + 1][i])
				         - oy[k][j][i] * By[k][j][i] * .5 * (c0 + c[k][j - 1][i])
				         + oz[k + 1][j][i] * Bz[k + 1][j][i] * .5 * (c0 + c[k + 1][j][i])
				         - oz[k][j][i] * Bz[k][j][i] * .5 * (c0 + c[k - 1][j][i]));
				rhs[k][j][i] += a_dt * r;
			}
}

/* Small cell: a cut cell below the merge threshold, or a closed cell with an open
 * face (it can receive content during the step).  Closed cells whose faces are
 * all closed are inert. */
static int scc_is_small(VolumeFraction *vof, int k, int j, int i)
{
	const double th = vof->scc_theta[k][j][i];
	if (th >= SCC_THETA_MERGE) return 0;
	return th > SCC_OPEN_EPS || scc_has_open_face(vof, k, j, i);
}

/* Most fluid 26-neighbour; face neighbours win ties over edge and corner
 * neighbours.  Returns 0 if the neighbourhood leaves the local array. */
static int scc_best_neighbour(VolumeFraction *vof, MAC_grid *grid, int k, int j, int i,
                              int *tk, int *tj, int *ti)
{
	if (k - 1 < grid->L_Ks || k + 1 >= grid->L_Ke || j - 1 < grid->L_Js || j + 1 >= grid->L_Je ||
	    i - 1 < grid->L_Is || i + 1 >= grid->L_Ie)
		return 0;
	double best = -1.0;
	for (int dk = -1; dk <= 1; ++dk)
		for (int dj = -1; dj <= 1; ++dj)
			for (int di = -1; di <= 1; ++di) {
				const int nz = (dk != 0) + (dj != 0) + (di != 0);
				if (nz == 0) continue;
				if (j + dj < 0 || j + dj > grid->NY - 2) continue;   /* physical cells only in y */
				const double val = vof->scc_theta[k + dk][j + dj][i + di] * (nz == 1 ? 1.0 : nz == 2 ? 0.999 : 0.998);
				if (val > best) { best = val; *tk = k + dk; *tj = j + dj; *ti = i + di; }
			}
	return best >= 0.0;
}

/* Merge target: the most fluid neighbour, or its most fluid neighbour, whichever
 * first reaches SCC_THETA_MERGE.  Deterministic, so every rank that sees a cell
 * finds the same target. */
static int scc_target(VolumeFraction *vof, MAC_grid *grid, int k, int j, int i, int *tk, int *tj, int *ti)
{
	int ak, aj, ai, bk, bj, bi;
	if (!scc_best_neighbour(vof, grid, k, j, i, &ak, &aj, &ai)) return 0;
	if (vof->scc_theta[ak][aj][ai] >= SCC_THETA_MERGE) { *tk = ak; *tj = aj; *ti = ai; return 1; }
	if (!scc_best_neighbour(vof, grid, ak, aj, ai, &bk, &bj, &bi)) return 0;
	if (vof->scc_theta[bk][bj][bi] >= SCC_THETA_MERGE) { *tk = bk; *tj = bj; *ti = bi; return 1; }
	return 0;
}

/* Content per unit value of a merged cell: theta, times F + delta for the Yang
 * salt (its capacity and inner-product weight; the non-ice fraction, 1 inside
 * the support as in Conc_yang_capacity_field). */
static double scc_merge_weight(Parameters *params, VolumeFraction *vof, int yang, int k, int j, int i)
{
	double w = SCC_capacity(vof->scc_theta[k][j][i]);
	if (yang) {
		const double cs = vof->C_S[k][j][i];
		double f = vof->C_L[k][j][i] + cs;
		if (params->yang_support_capacity && cs >= DIFFUSE_SOLID_MASS_CUTOFF)
			f = 1.0;
		f = f < 0.0 ? 0.0 : (f > 1.0 ? 1.0 : f);
		w *= f + params->yang_salt_delta;
	}
	return w;
}

/*
 * Conservative merging after the stage solve.  Each owned target gathers the
 * content of the small cells (owned or within two cells) that chose it; after
 * a halo exchange every owned small cell takes its target's value.
 */
void SCC_merge(Cart3d_bag *db, int iconc)
{
	Parameters *params = db->params;
	if (!SCC_active(params, iconc))
		return;
	MAC_grid *grid = db->grid;
	VolumeFraction *vof = db->vof;
	double ***c = db->c[iconc]->data;
	double ***Q = vof->scc_q, ***W = vof->scc_w;
	const int yang = (iconc == 1 && params->yang_salt_transport);

	Communication_update_ghost_nodes_flow_variable(c, 'c', params->ghost_nodes, db);
	Conc_set_boundary_values(c, iconc, CENTRAL_FULL, grid, params);

	const int Is = grid->G_Is, Js = grid->G_Js, Ks = grid->G_Ks;
	const int Ie = min(grid->G_Ie, grid->NX - 1);
	const int Je = min(grid->G_Je, grid->NY - 1);
	const int Ke = min(grid->G_Ke, grid->NZ - 1);

	for (int k = Ks; k < Ke; ++k)
		for (int j = Js; j < Je; ++j)
			for (int i = Is; i < Ie; ++i)
				Q[k][j][i] = W[k][j][i] = 0.0;

	/* contributions of small cells within two cells of the owned block */
	const int k0 = max(Ks - 2, grid->L_Ks + 1), k1 = min(Ke + 2, grid->L_Ke - 1);
	const int j0 = max(max(Js - 2, grid->L_Js + 1), 0), j1 = min(min(Je + 2, grid->L_Je - 1), grid->NY - 1);
	const int i0 = max(Is - 2, grid->L_Is + 1), i1 = min(Ie + 2, grid->L_Ie - 1);
	for (int k = k0; k < k1; ++k)
		for (int j = j0; j < j1; ++j)
			for (int i = i0; i < i1; ++i) {
				if (!scc_is_small(vof, k, j, i)) continue;
				int tk, tj, ti;
				if (!scc_target(vof, grid, k, j, i, &tk, &tj, &ti)) continue;
				if (tk < Ks || tk >= Ke || tj < Js || tj >= Je || ti < Is || ti >= Ie) continue;
				const double w = scc_merge_weight(params, vof, yang, k, j, i);
				Q[tk][tj][ti] += w * c[k][j][i];
				W[tk][tj][ti] += w;
			}
	for (int k = Ks; k < Ke; ++k)
		for (int j = Js; j < Je; ++j)
			for (int i = Is; i < Ie; ++i)
				if (W[k][j][i] > 0.0) {
					const double w = scc_merge_weight(params, vof, yang, k, j, i);
					c[k][j][i] = (w * c[k][j][i] + Q[k][j][i]) / (w + W[k][j][i]);
				}

	Communication_update_ghost_nodes_flow_variable(c, 'c', params->ghost_nodes, db);
	Conc_set_boundary_values(c, iconc, CENTRAL_FULL, grid, params);

	long unmerged = 0;
	for (int k = Ks; k < Ke; ++k)
		for (int j = Js; j < Je; ++j)
			for (int i = Is; i < Ie; ++i) {
				if (!scc_is_small(vof, k, j, i)) continue;
				int tk, tj, ti;
				if (scc_target(vof, grid, k, j, i, &tk, &tj, &ti))
					c[k][j][i] = c[tk][tj][ti];
				else
					unmerged++;
			}

	Communication_update_ghost_nodes_flow_variable(c, 'c', params->ghost_nodes, db);
	Conc_set_boundary_values(c, iconc, CENTRAL_FULL, grid, params);

	long total = 0;
	MPI_Allreduce(&unmerged, &total, 1, MPI_LONG, MPI_SUM, PCW);
	if (total > 0 && params->rank == 0)
		printf("SCC_MERGE %ld small cut cells had no target with theta >= %.2f\n", total, SCC_THETA_MERGE);
}

#endif /* VOF_DIFFUSE_SEDIMENT_SCALAR_SUPPORT */
