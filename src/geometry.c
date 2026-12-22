/////////////////////////////
// efornasa, November 2026 //
/////////////////////////////

// geometry.c

#include "geometry.h"


void get_coordinates_from_site_index(Geometry *geom, int64_t x, int *coord) {
	int dim = geom->dim;
	int *L = geom->L;

	int i;
	int64_t aux = x;
	for (i = 0; i < dim; i++) {
		coord[i] = aux % L[i];
		aux /= L[i];
	}
}


int64_t get_site_index_from_coordinates(Geometry *geom, int *coord) {
	int dim = geom->dim;
	int *L = geom->L;

	int i;
	int64_t x = 0;
	int64_t aux = 1;
	for (i = 0; i < dim; i++) {
		x += aux * coord[i];
		aux *= L[i];
	}
	return x;
}


int64_t get_neighbor_in_direction(Geometry *geom, int64_t x, int dir) {
	int *L = geom->L;
	bool *pbc = geom->pbc;
	int d = dir / 2;
	int64_t stride = geom->stride[d];
	int step = (dir % 2 == 0) ? 1 : -1;
	int current_coord, new_coord;

	current_coord = (int)((x / stride) % L[d]);
	new_coord = current_coord + step;

	if (pbc[d]) {
		if (new_coord == -1) return x + (int64_t)(L[d] - 1) * stride;
		if (new_coord == L[d]) return x - (int64_t)(L[d] - 1) * stride;
	} else if (new_coord < 0 || new_coord >= L[d]) return -1;

	return x + step * stride;
}
