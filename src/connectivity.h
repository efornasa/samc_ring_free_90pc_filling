/////////////////////////////
// efornasa, November 2026 //
/////////////////////////////

// connectivity.h

#ifndef CONNECTIVITY_H
#define CONNECTIVITY_H

#include "structs.h"


void get_bonded_sites(Geometry *geom, int64_t x, int connx, int64_t *prev, int64_t *next);
int64_t get_next_site(Geometry *geom, int curr_conn, int64_t curr, int64_t prev);
void connect(Geometry *geom, int64_t x1, int64_t x2, int *conn1, int *conn2);
void detach(Geometry *geom, int64_t x1, int64_t x2, int *conn1, int *conn2);


#endif
