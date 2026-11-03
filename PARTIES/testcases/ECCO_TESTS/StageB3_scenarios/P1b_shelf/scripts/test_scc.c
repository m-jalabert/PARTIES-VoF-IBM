/*
 * Unit test of src/Eulerian/SedimentCutCell.c (exact cut-cell sphere geometry).
 *
 *   gcc -O2 -DSCC_STANDALONE -I../../../../../src/Eulerian/Include test_scc.c \
 *       ../../../../../src/Eulerian/SedimentCutCell.c -lm -o test_scc && ./test_scc
 *
 * Checks, for random centres and stage displacements on a uniform grid:
 *   1. the cell volumes sum to 4/3 pi R^3;
 *   2. the rigid-motion identity per cell: the change of the inside volume equals
 *      the swept volume through its faces, sum over axes of
 *      (B_low - B_high) h^2, with B from scc_swept_blocking with nsub = 1 and
 *      nsub = 16 (the value the solver uses).
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include "SedimentCutCell.h"

static double urand(void) { return rand() / (RAND_MAX + 1.0); }

/* B through the face of cell (i,j,k) on `axis` at its low side (index offset 0)
 * or high side (offset 1); subdiv > 1 splits the path into equal pieces. */
static double face_B(int axis, int i, int j, int k, int high, double h, double R,
                     const double X0[3], const double X1[3], int subdiv)
{
	const int idx[3] = {i, j, k};
	const int i1 = (axis + 1) % 3, i2 = (axis + 2) % 3;
	const double f = (idx[axis] + high) * h;
	const double a1 = idx[i1] * h, a2 = a1 + h, b1 = idx[i2] * h, b2 = b1 + h;
	return scc_swept_blocking(axis, f, a1, a2, b1, b2, R, X0, X1, subdiv);
}

static double cell_vol(int i, int j, int k, double h, double R, const double X[3])
{
	return scc_box_sphere_volume(i * h - X[0], (i + 1) * h - X[0], j * h - X[1], (j + 1) * h - X[1],
	                             k * h - X[2], (k + 1) * h - X[2], R);
}

int main(void)
{
	const double R = 0.5;
	srand(12345);
	for (int n = 16; n <= 32; n += 8) {
		const double h = 1.0 / n;
		const int N = (int)(2.0 / h);                       /* 2 x 2 x 2 box around the sphere */
		double worst_vol = 0.0, worst8 = 0.0, worstref = 0.0, scale = 0.0;
		for (int trial = 0; trial < 6; ++trial) {
			const double X0[3] = {1.0 + .3 * (urand() - .5), 1.0 + .3 * (urand() - .5), 1.0 + .3 * (urand() - .5)};
			const double cfl = 0.25 * (trial % 3 + 1) / 3.0;   /* displacement up to 0.25 h per axis */
			const double X1[3] = {X0[0] + cfl * h * (urand() - .5), X0[1] - cfl * h, X0[2] + cfl * h * (urand() - .5)};
			double vsum = 0.0;
			for (int k = 0; k < N; ++k)
				for (int j = 0; j < N; ++j)
					for (int i = 0; i < N; ++i) {
						const double v0 = cell_vol(i, j, k, h, R, X0);
						vsum += v0;
						if (v0 <= 0.0 && cell_vol(i, j, k, h, R, X1) <= 0.0 && i > 0 && i < N - 1) {
							/* skip far cells quickly: no face touched either */
						}
						const double v1 = cell_vol(i, j, k, h, R, X1);
						if (v0 == 0.0 && v1 == 0.0) continue;
						if (v0 == h * h * h && v1 == h * h * h) continue;
						double flux8 = 0.0, fluxref = 0.0;
						for (int ax = 0; ax < 3; ++ax) {
							flux8 += (face_B(ax, i, j, k, 0, h, R, X0, X1, 1) - face_B(ax, i, j, k, 1, h, R, X0, X1, 1)) * h * h;
							fluxref += (face_B(ax, i, j, k, 0, h, R, X0, X1, 16) - face_B(ax, i, j, k, 1, h, R, X0, X1, 16)) * h * h;
						}
						const double dv = v1 - v0;
						if (fabs(dv) > scale) scale = fabs(dv);
						if (fabs(dv - flux8) > worst8) worst8 = fabs(dv - flux8);
						if (fabs(dv - fluxref) > worstref) worstref = fabs(dv - fluxref);
					}
			const double err = fabs(vsum - 4.0 / 3.0 * M_PI * R * R * R) / (4.0 / 3.0 * M_PI * R * R * R);
			if (err > worst_vol) worst_vol = err;
		}
		printf("n=%2d: volume sum rel err %.2e | GCL per cell / h^3: 8-pt %.2e, 16x8-pt %.2e (max |dV|/h^3 %.2e)\n",
		       n, worst_vol, worst8 / (h * h * h), worstref / (h * h * h), scale / (h * h * h));
	}
	return 0;
}
