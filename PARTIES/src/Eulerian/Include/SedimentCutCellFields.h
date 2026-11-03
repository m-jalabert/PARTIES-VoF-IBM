#ifndef SEDIMENT_CUT_CELL_FIELDS_H
#define SEDIMENT_CUT_CELL_FIELDS_H

#ifdef VOF_DIFFUSE_SEDIMENT_SCALAR_SUPPORT

/* Cut-cell floor on the capacity of closed cells (fully inside the grain). */
#define SCC_THETA_FLOOR 1.0e-10

/* The exact cut-cell content form applies to the meltwater tracer (conc 2,
 * sediment_cut_cell >= 1) and to the Yang salt (conc 1, sediment_cut_cell = 2). */
static inline int SCC_active(Parameters *params, int iconc)
{
	return (params->sediment_cut_cell >= 1 && iconc == 2) ||
	       (params->sediment_cut_cell >= 2 && iconc == 1);
}

static inline double SCC_capacity(double theta)
{
	return theta > SCC_THETA_FLOOR ? theta : SCC_THETA_FLOOR;
}

void SCC_update_geometry(Cart3d_bag *db);
void SCC_project(Cart3d_bag *db);
void SCC_add_rhs(Cart3d_bag *db, int iconc);
void SCC_merge(Cart3d_bag *db, int iconc);

#endif
#endif
