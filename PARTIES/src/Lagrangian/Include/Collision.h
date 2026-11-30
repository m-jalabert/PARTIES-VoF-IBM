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

int Collision_above_critical(Particle *p);
Particle_list *Collision_evaluate(Cart3d_bag *data_bag, Debug_trace *dtrace);
void Collision_particle(Particle *p, Particle *p_start, int stage,
		Cart3d_bag *data_bag);
void Collision_wall(Particle *p, Cart3d_bag *data_bag);

#endif
