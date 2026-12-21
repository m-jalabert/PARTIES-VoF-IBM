#ifndef COLLISION_H
#define COLLISION_H

// Length in simulation units. A positive input supersedes the legacy roughness offset.
static inline double Collision_contact_offset(const Parameters *params, double mean_radius) {
#ifdef ROUGH_COLLISION
	if (params->contact_gap == 0.0)
		return params->roughness * mean_radius;
#else
	(void)mean_radius;
#endif
	return params->contact_gap;
}

// One line of contacts.dat.  n points from ID to ID2, t = (-n_y, n_x); forces act on ID.
typedef struct {
	int kind;            // ID2 is 0: a mobile particle, 1: a fixed particle, 2: a wall (WALL_ID_*)
	int ID, ID2;
	int in_contact;      // 0: near contact, only F_sub_* is set
	int sliding;         // friction at the Coulomb limit, or not yet below it since the contact opened
	int rolling_limit;   // rolling couple at mu_r * F_n
	double gap;          // distance between the surfaces (contact starts at contact_gap)
	double n[2];
	double v_n, v_t;     // relative velocity at the contact point; v_n > 0: approaching
	double F_n;          // contact force, > 0: repulsion
	double F_t;          // friction force along t
	double F_r;          // rolling couple / rolling radius
	double St, age;      // Stokes number when the contact opened, time since then
	double F_sub_n, F_sub_t; // lubrication model, F_sub_n > 0: repulsion
} Contact_record;

const Contact_record *Collision_contact_records(int *n);

int Collision_fluid_is_off(Particle *p, Parameters *params);
Particle_list *Collision_evaluate(Cart3d_bag *data_bag, Debug_trace *dtrace);
void Collision_particle(Particle *p, Particle *p_start, int stage,
		Cart3d_bag *data_bag);
void Collision_wall(Particle *p, Cart3d_bag *data_bag);

#endif
