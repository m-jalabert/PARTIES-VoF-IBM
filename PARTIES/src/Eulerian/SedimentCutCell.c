/*
 * Exact cut-cell geometry of a resolved spherical grain on the Cartesian grid
 * (VOF_DIFFUSE_SEDIMENT_SCALAR_SUPPORT, key sediment_cut_cell).
 *
 * The scalar interior treatment chosen by the offline prototype
 * (testcases/ECCO_TESTS/StageB3_scenarios/P1b_shelf/scripts/proto_capacity_transport.py,
 * scheme S6) needs, for every cell and face near the grain:
 *   theta  cell fluid fraction       1 - |cell inside sphere| / |cell|
 *   A      face opening              1 - |face inside sphere| / |face|
 *   B      swept blocking volume     int (1 - A(t)) U.n dt over an RK stage
 * Cell fractions and face openings must be exact averages of the same body:
 * the rigid-motion identity d(theta)/dt + div(A U) = 0 then holds exactly, and a
 * 32-point quadrature already broke it by 16% in the prototype.  Areas are
 * therefore closed form; volumes integrate the closed-form area along one axis,
 * split at every kink so Gauss-Legendre converges exponentially on each piece.
 *
 * All functions take coordinates relative to the sphere centre.  The file has no
 * PARTIES dependencies so it can be unit-tested on its own
 * (testcases/ECCO_TESTS/StageB3_scenarios/P1b_shelf/scripts/test_scc.c).
 */
#ifndef SCC_STANDALONE
#include "definitions.h"
#include "Boundary.h"
#endif

/* Compiled only with the flag (the Makefile builds every .c), or standalone for
 * the unit test (-DSCC_STANDALONE). */
#if defined(SCC_STANDALONE) || defined(VOF_DIFFUSE_SEDIMENT_SCALAR_SUPPORT)

#include <math.h>
#include <stdlib.h>
#include "SedimentCutCell.h"

/* 8-point Gauss-Legendre nodes and weights on [-1, 1]. */
static const double GL8_X[8] = {
	-0.9602898564975363, -0.7966664774136267, -0.5255324099163290, -0.1834346424956498,
	 0.1834346424956498,  0.5255324099163290,  0.7966664774136267,  0.9602898564975363};
static const double GL8_W[8] = {
	0.1012285362903763, 0.2223810344533745, 0.3137066458778873, 0.3626837833783620,
	0.3626837833783620, 0.3137066458778873, 0.2223810344533745, 0.1012285362903763};

static int scc_cmp(const void *a, const void *b)
{
	const double x = *(const double *)a, y = *(const double *)b;
	return (x > y) - (x < y);
}

/* Antiderivative of sqrt(r^2 - t^2) on [-r, r]. */
static double scc_G(double t, double r)
{
	if (t <= -r) t = -r;
	if (t >= r) t = r;
	const double s = r * r - t * t;
	return 0.5 * (t * sqrt(s > 0.0 ? s : 0.0) + r * r * asin(t / r));
}

double scc_rect_disk_area(double x1, double x2, double y1, double y2, double r)
{
	if (r <= 0.0 || x2 <= -r || x1 >= r || y2 <= -r || y1 >= r)
		return 0.0;
	double cand[8];
	const double h1 = (fabs(y1) < r) ? sqrt(r * r - y1 * y1) : 0.0;
	const double h2 = (fabs(y2) < r) ? sqrt(r * r - y2 * y2) : 0.0;
	cand[0] = x1; cand[1] = x2; cand[2] = -r; cand[3] = r;
	cand[4] = -h1; cand[5] = h1; cand[6] = -h2; cand[7] = h2;
	for (int n = 0; n < 8; ++n) {
		if (cand[n] < x1) cand[n] = x1;
		if (cand[n] > x2) cand[n] = x2;
	}
	qsort(cand, 8, sizeof(double), scc_cmp);
	double area = 0.0;
	for (int n = 0; n < 7; ++n) {
		const double a = cand[n], b = cand[n + 1];
		if (b <= a) continue;
		const double m = 0.5 * (a + b);
		if (fabs(m) >= r) continue;
		const double hm = sqrt(r * r - m * m);
		if (fmin(y2, hm) <= fmax(y1, -hm)) continue;   /* chord misses [y1, y2] */
		const double width = b - a;
		const double dg = scc_G(b, r) - scc_G(a, r);
		const double up = (hm < y2) ? dg : y2 * width;      /* upper edge: circle or y2 */
		const double lo = (-hm > y1) ? -dg : y1 * width;    /* lower edge: circle or y1 */
		area += up - lo;
	}
	return area;
}

double scc_box_sphere_volume(double x1, double x2, double y1, double y2,
                             double z1, double z2, double R)
{
	if (x2 <= -R || x1 >= R || y2 <= -R || y1 >= R || z2 <= -R || z1 >= R)
		return 0.0;
	/* Kinks of the slice area in x: rho(x) = R reaches 0, an edge line or a corner. */
	double d[8], cand[20];
	int nd = 0, nc = 0;
	d[nd++] = fabs(y1); d[nd++] = fabs(y2); d[nd++] = fabs(z1); d[nd++] = fabs(z2);
	d[nd++] = hypot(y1, z1); d[nd++] = hypot(y1, z2); d[nd++] = hypot(y2, z1); d[nd++] = hypot(y2, z2);
	cand[nc++] = x1; cand[nc++] = x2; cand[nc++] = -R; cand[nc++] = R; cand[nc++] = 0.0;
	for (int n = 0; n < nd; ++n) {
		if (d[n] < R) {
			const double s = sqrt(R * R - d[n] * d[n]);
			cand[nc++] = -s; cand[nc++] = s;
		}
	}
	for (int n = 0; n < nc; ++n) {
		if (cand[n] < x1) cand[n] = x1;
		if (cand[n] > x2) cand[n] = x2;
	}
	qsort(cand, nc, sizeof(double), scc_cmp);
	double vol = 0.0;
	for (int n = 0; n < nc - 1; ++n) {
		const double a = cand[n], b = cand[n + 1];
		if (b <= a) continue;
		const double half = 0.5 * (b - a), mid = 0.5 * (a + b);
		double s = 0.0;
		for (int q = 0; q < 8; ++q) {
			const double x = mid + half * GL8_X[q];
			const double r2 = R * R - x * x;
			if (r2 > 0.0)
				s += GL8_W[q] * scc_rect_disk_area(y1, y2, z1, z2, sqrt(r2));
		}
		vol += half * s;
	}
	return vol;
}

double scc_face_open(double f, double a1, double a2, double b1, double b2, double R)
{
	const double area = (a2 - a1) * (b2 - b1);
	if (fabs(f) >= R)
		return 1.0;
	return 1.0 - scc_rect_disk_area(a1, a2, b1, b2, sqrt(R * R - f * f)) / area;
}

double scc_swept_blocking(int axis, double f, double a1, double a2, double b1, double b2,
                          double R, const double X0[3], const double X1[3], int nsub)
{
	/* Face: plane coordinate f along `axis`, extent [a1,a2] x [b1,b2] along the two
	 * other axes in cyclic order (x: y,z; y: z,x; z: x,y), all absolute.  The centre
	 * moves on the straight line X0 -> X1 during the stage.  Returns
	 * int_0^1 (1 - A(X(s))) ds * (X1 - X0).n, a volume per unit face area.
	 * The opening has kinks along the path, so the path is split into nsub equal
	 * pieces with 8 Gauss points each: the per-cell rigid-motion identity then holds
	 * to 2e-5 of a cell volume for nsub = 16 (1e-4 for 8, 2e-3 for 1; test_scc.c). */
	const int i1 = (axis + 1) % 3, i2 = (axis + 2) % 3;
	const double dn = X1[axis] - X0[axis];
	if (dn == 0.0)
		return 0.0;
	double s_int = 0.0;
	for (int p = 0; p < nsub; ++p)
	for (int q = 0; q < 8; ++q) {
		const double s = (p + 0.5 * (1.0 + GL8_X[q])) / nsub;
		const double c0 = X0[axis] + s * dn;
		const double c1 = X0[i1] + s * (X1[i1] - X0[i1]);
		const double c2 = X0[i2] + s * (X1[i2] - X0[i2]);
		const double A = scc_face_open(f - c0, a1 - c1, a2 - c1, b1 - c2, b2 - c2, R);
		s_int += 0.5 * GL8_W[q] * (1.0 - A) / nsub;
	}
	return s_int * dn;
}

#endif /* SCC_STANDALONE || VOF_DIFFUSE_SEDIMENT_SCALAR_SUPPORT */
