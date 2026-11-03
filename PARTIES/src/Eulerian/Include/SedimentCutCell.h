#ifndef SEDIMENT_CUT_CELL_H
#define SEDIMENT_CUT_CELL_H

/* Exact cut-cell geometry of a sphere of radius R centred at the origin
 * (coordinates relative to the centre).  See SedimentCutCell.c. */
double scc_rect_disk_area(double x1, double x2, double y1, double y2, double r);
double scc_box_sphere_volume(double x1, double x2, double y1, double y2,
                             double z1, double z2, double R);
double scc_face_open(double f, double a1, double a2, double b1, double b2, double R);
double scc_swept_blocking(int axis, double f, double a1, double a2, double b1, double b2,
                          double R, const double X0[3], const double X1[3], int nsub);

#endif
