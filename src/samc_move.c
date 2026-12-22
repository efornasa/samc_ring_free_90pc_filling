/////////////////////////////
// efornasa, November 2026 //
/////////////////////////////

// samc_move.c

#include "samc_move.h"
#include "geometry.h"
#include "connectivity.h"
#include "ran2.h"


static inline void pick_samc_sites(Configuration *config, Geometry *geom, long *idum, int64_t *ie, int64_t *e, int64_t *x) {
	int dim = geom->dim;
	int64_t r;
	int dir_forbidden, dir;

	r = rand_int(2 * (2 * dim - 1), idum);
	*ie = r % 2;
	*e = config->end[*ie];

	dir_forbidden = __builtin_ctz((unsigned int)config->connectivity[*e]);
	dir = (int)(r / 2);
	if (dir >= dir_forbidden) dir += 1;
	*x = get_neighbor_in_direction(geom, *e, dir);
}


void samc_move(Configuration *config, Geometry *geom, long *idum) {
	// 1. Pick the endpoint 'e' and its non-bonded neighbor 'x'
	int64_t ie, e, x;
	int connx;
	pick_samc_sites(config, geom, idum, &ie, &e, &x);
	if (x == -1) return; // rejected: 'x' out of boundary
	connx = config->connectivity[x];

	// 2.1. 'x' is empty
	if (connx == 0) {
		int64_t icut = ie ^ 1;
		int64_t ecut = config->end[icut];
		int64_t enew = get_neighbor_in_direction(geom, ecut, __builtin_ctz((unsigned int)config->connectivity[ecut]));
		if ((config->connectivity[enew] & (config->connectivity[enew] - 1)) == 0) return; // rejected: 'enew' is already endpoint
		connect(geom, e, x, &config->connectivity[e], &config->connectivity[x]);
		detach(geom, ecut, enew, &config->connectivity[ecut], &config->connectivity[enew]);
		config->end[ie] = x;
		config->end[icut] = enew;
	}

	// 2.2. 'x' is end-point
	else if ((connx & (connx - 1)) == 0) {
		int64_t ix = 0;
		while (config->end[ix] != x) ix++;
		int64_t enew = get_neighbor_in_direction(geom, x, __builtin_ctz((unsigned int)config->connectivity[x]));
		if ((config->connectivity[enew] & (config->connectivity[enew] - 1)) == 0) return; // rejected: 'enew' is already endpoint
		connect(geom, e, x, &config->connectivity[e], &config->connectivity[x]);
		detach(geom, x, enew, &config->connectivity[x], &config->connectivity[enew]);
		config->end[ie] = x;
		config->end[ix] = enew;
	}

	// 2.3. 'x' is mid-point
	else {
		int64_t prev, next, enew;
		get_bonded_sites(geom, x, connx, &prev, &next);

		if (config->no_rings) { // check to avoid ring formation
			int64_t aux1, aux2;
			get_bonded_sites(geom, e, config->connectivity[e], &aux2, &aux1);
			aux1 = e;
			while (aux2 != x && aux2 != -1) {
				int64_t tmp = aux2;
				aux2 = get_next_site(geom, config->connectivity[aux2], aux2, aux1);
				aux1 = tmp;
			}
			if (aux2 == x) enew = aux1;
			else enew = ran2(idum) >= 0.5 ? prev : next;
		}	else enew = ran2(idum) >= 0.5 ? prev : next;

		if ((config->connectivity[enew] & (config->connectivity[enew] - 1)) == 0) return; // rejected: 'enew' is already endpoint
		connect(geom, e, x, &config->connectivity[e], &config->connectivity[x]);
		detach(geom, x, enew, &config->connectivity[x], &config->connectivity[enew]);
		config->end[ie] = enew;
	}
}
