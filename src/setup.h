/////////////////////////////
// efornasa, November 2026 //
/////////////////////////////

// setup.h

#ifndef SETUP_H
#define SETUP_H

#include "structs.h"


void set_geometry_and_parameters(const char *input_filename, Geometry *geom, Run_Parameters *params, bool *no_rings);
void free_geometry(Geometry *geom);
void initialize_configuration(Configuration *config, Geometry *geom, bool no_rings);
void free_configuration(Configuration *config);


#endif
