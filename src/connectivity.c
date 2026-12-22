/////////////////////////////
// efornasa, November 2026 //
/////////////////////////////

// connectivity.c

#include "connectivity.h"
#include "geometry.h"


static inline int get_direction(Geometry *geom, int64_t x1, int64_t x2) {
	int k;
	int64_t L_k, wrap_diff, c_k;
	int64_t diff = x2 - x1;

	if (x1 < 0 || x2 < 0) return -1;

	for (k = 0; k < geom->dim; k++) {
		L_k = (int64_t)geom->L[k];
		if (diff == geom->stride[k]) {
			c_k = (x1 / geom->stride[k]) % L_k;
			if (c_k < L_k - 1) return 2 * k;
		} else if (diff == -geom->stride[k]) {
			c_k = (x1 / geom->stride[k]) % L_k;
			if (c_k > 0) return 2 * k + 1;
		} else if (geom->pbc[k]) {
			wrap_diff = (L_k - 1) * geom->stride[k];
			if (diff == -wrap_diff) {
				c_k = (x1 / geom->stride[k]) % L_k;
				if (c_k == L_k - 1) return 2 * k;
			} else if (diff == wrap_diff) {
				c_k = (x1 / geom->stride[k]) % L_k;
				if (c_k == 0) return 2 * k + 1;
			}
		}
	}
	return -1;
}


void get_bonded_sites(Geometry *geom, int64_t x, int connx, int64_t *prev, int64_t *next) {
	int d1, d2, rem;

	if (connx == 0) {
		*prev = -1;
		*next = -1;
		return;
	}

	d1 = __builtin_ctz((unsigned int)connx);
	*prev = get_neighbor_in_direction(geom, x, d1);
	rem = connx & (connx - 1);
	if (rem == 0) *next = -1;
	else {
		d2 = __builtin_ctz((unsigned int)rem);
		*next = get_neighbor_in_direction(geom, x, d2);
	}
}


int64_t get_next_site(Geometry *geom, int curr_conn, int64_t curr, int64_t prev) {
	int d1, d2, rem_conn;
	int64_t next1;

	if (curr_conn == 0) return -1;

	d1 = __builtin_ctz((unsigned int)curr_conn); 
	next1 = get_neighbor_in_direction(geom, curr, d1);
	rem_conn = curr_conn & (curr_conn - 1);
	if (rem_conn == 0) return (next1 == prev) ? -1 : next1; // curr is an endpoint (degree 1)
	if (next1 == prev) { // curr has degree 2: if next1 was the previous site, follow the second bit */
		d2 = __builtin_ctz((unsigned int)rem_conn);
		return get_neighbor_in_direction(geom, curr, d2);
	}

	return next1;
}


void connect(Geometry *geom, int64_t x1, int64_t x2, int *conn1, int *conn2) {
	int	dir = get_direction(geom, x1, x2);
	if (dir >= 0) {
		*conn1 |= (int)(1U << dir);
		*conn2 |= (int)(1U << (dir ^ 1));
	}
}


void detach(Geometry *geom, int64_t x1, int64_t x2, int *conn1, int *conn2) {
	int dir = get_direction(geom, x1, x2);
	if (dir >= 0) {
		*conn1 &= ~(int)(1U << dir);
		*conn2 &= ~(int)(1U << (dir ^ 1));
	}
}
