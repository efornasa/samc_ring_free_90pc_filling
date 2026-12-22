/////////////////////////////
// efornasa, November 2026 //
/////////////////////////////

// geometry.h

#ifndef GEOMETRY_H
#define GEOMETRY_H

#include "structs.h"


void get_coordinates_from_site_index(Geometry *geom, int64_t x, int *coord);
int64_t get_site_index_from_coordinates(Geometry *geom, int *coord);
int64_t get_neighbor_in_direction(Geometry *geom, int64_t x, int dir);


#endif
