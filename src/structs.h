//////////////////////////////
// efornasa, November 2026  //
//////////////////////////////

// structs.h

#ifndef STRUCTS_H
#define STRUCTS_H

#include <stdint.h>
#include <stdbool.h>


typedef struct {
	int dim, *L;
	bool *pbc;
	int64_t *stride;
} Geometry;

typedef struct {
	int64_t n_configs, n_decorr_steps;
	bool output;
} Run_Parameters;

typedef struct {
	int64_t n_sites, n_monomers, *end;
	bool no_rings;
	int *connectivity;
} Configuration;


#endif
