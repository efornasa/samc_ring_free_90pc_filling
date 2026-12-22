/////////////////////////////
// efornasa, November 2026 //
/////////////////////////////

// setup.c

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <inttypes.h>

#include "setup.h"
#include "geometry.h"
#include "connectivity.h"


void set_geometry_and_parameters(const char *input_filename, Geometry *geom, Run_Parameters *params, bool *no_rings) {
	FILE *input_file;
	char key[64], bc_str[16];
	int i, l_val, tmp_bool, l_count;
	bool has_dim, has_configs, has_decorr, has_output, has_no_rings;
	int64_t n_sites, n_monomers;

	input_file = fopen(input_filename, "r");
	if (!input_file) {
		fprintf(stderr, "ERROR set_geometry_and_parameters: cannot open input file '%s'\n", input_filename);
		exit(EXIT_FAILURE);
	}

	geom->dim = 0;
	geom->L = NULL;
	geom->stride = NULL;
	geom->pbc = NULL;
	l_count = 0;
	has_dim = has_configs = has_decorr = has_output = has_no_rings = false;

	while (fscanf(input_file, "%63s", key) == 1) {
		if (strcmp(key, "dim") == 0) {
			if (fscanf(input_file, "%d", &geom->dim) != 1 || geom->dim < 1) {
				fprintf(stderr, "ERROR set_geometry_and_parameters: invalid 'dim' value (must be >= 1)\n");
				exit(EXIT_FAILURE);
			}
			geom->L = (int *)malloc(geom->dim * sizeof(int));
			geom->stride = (int64_t *)malloc(geom->dim * sizeof(int64_t));
			geom->pbc = (bool *)malloc(geom->dim * sizeof(bool));
			if (!geom->L || !geom->stride || !geom->pbc) {
				fprintf(stderr, "ERROR set_geometry_and_parameters: memory allocation failed for geometry arrays\n");
				exit(EXIT_FAILURE);
			}
			has_dim = true;
		} else if (strcmp(key, "L") == 0) {
			if (!has_dim) {
				fprintf(stderr, "ERROR set_geometry_and_parameters: 'dim' must appear before 'L' in '%s'\n", input_filename);
				exit(EXIT_FAILURE);
			}
			if (l_count >= geom->dim) {
				fprintf(stderr, "ERROR set_geometry_and_parameters: More 'L' entries than dim=%d\n", geom->dim);
				exit(EXIT_FAILURE);
			}
			if (fscanf(input_file, "%d %15s", &l_val, bc_str) != 2) {
				fprintf(stderr, "ERROR set_geometry_and_parameters: Malformed 'L' line at dimension %d\n", l_count);
				exit(EXIT_FAILURE);
			}
			// Warning: L[i] >= 3
			if (l_val < 3) {
				fprintf(stderr, "ERROR set_geometry_and_parameters: L[%d] = %d is invalid (must be >= 3)\n", l_count, l_val);
				exit(EXIT_FAILURE);
			}
			// Warning: boundary conditions must be "pbc" or "cbc"
			if (strcmp(bc_str, "pbc") == 0) geom->pbc[l_count] = true;
			else if (strcmp(bc_str, "cbc") == 0) geom->pbc[l_count] = false;
			else {
				fprintf(stderr, "ERROR set_geometry_and_parameters: invalid boundary condition '%s' (must be 'pbc' or 'cbc')\n", bc_str);
				exit(EXIT_FAILURE);
			}
			geom->L[l_count] = l_val;
			l_count++;
		} else if (strcmp(key, "n_configs") == 0) {
			if (fscanf(input_file, "%" SCNd64, &params->n_configs) != 1 || params->n_configs < 1) {
				fprintf(stderr, "ERROR set_geometry_and_parameters: invalid 'n_configs' value\n");
				exit(EXIT_FAILURE);
			}
			has_configs = true;
		} else if (strcmp(key, "n_decorr_steps") == 0) {
			if (fscanf(input_file, "%" SCNd64, &params->n_decorr_steps) != 1 || params->n_decorr_steps < 0) {
				fprintf(stderr, "ERROR set_geometry_and_parameters: invalid 'n_decorr_steps' value\n");
				exit(EXIT_FAILURE);
			}
			has_decorr = true;
		} else if (strcmp(key, "output") == 0) {
			if (fscanf(input_file, "%d", &tmp_bool) != 1 || (tmp_bool != 0 && tmp_bool != 1)) {
				fprintf(stderr, "ERROR set_geometry_and_parameters: invalid 'output' value (must be 0 or 1)\n");
				exit(EXIT_FAILURE);
			}
			params->output = (tmp_bool == 1);
			has_output = true;
		} else if (strcmp(key, "no_rings") == 0) {
			if (fscanf(input_file, "%d", &tmp_bool) != 1 || (tmp_bool != 0 && tmp_bool != 1)) {
				fprintf(stderr, "ERROR set_geometry_and_parameters: invalid 'no_rings' value (must be 0 or 1)\n");
				exit(EXIT_FAILURE);
			}
			*no_rings = (tmp_bool == 1);
			has_no_rings = true;
		} else {
			fprintf(stderr, "ERROR set_geometry_and_parameters: unknown parameter '%s' in '%s'\n", key, input_filename);
			exit(EXIT_FAILURE);
		}
	}
	fclose(input_file);

	// Ensure all required parameters were present
	if (!has_dim || l_count != geom->dim || !has_configs || !has_decorr || !has_output || !has_no_rings) {
		fprintf(stderr, "ERROR set_geometry_and_parameters: Missing required parameters or incomplete 'L' entries in '%s'\n", input_filename);
		exit(EXIT_FAILURE);
	}

	// Compute total lattice sites
	n_sites = 1;
	for (i = 0; i < geom->dim; i++) {
		geom->stride[i] = n_sites;
		n_sites *= (int64_t)geom->L[i];
	}
	// Warning: 1.5/n_sites < filling <= 1 and rounded monomer count >= 2
	double filling = 0.905 + 1e-12;
	n_monomers = (int64_t)llround(filling * (double)n_sites);
}


void free_geometry(Geometry *geom) {
	if (geom) {
		if (geom->L) free(geom->L);
		if (geom->stride) free(geom->stride);
		if (geom->pbc) free(geom->pbc);
	}
}


static void set_snake(Geometry *geom, int depth, int *coord, int64_t *path, int64_t *x, int forward) {
	int i, curr_side;
	int dim = geom->dim;
	int *L = geom->L;

	if (depth == dim) {
		path[(*x)++] = get_site_index_from_coordinates(geom, coord);
		return;
	}

	curr_side = L[depth];
	if (forward) {
		for (i = 0; i < curr_side; i++) {
			coord[depth] = i;
			set_snake(geom, depth + 1, coord, path, x, (i % 2 == 0) ? 1 : 0);
		}
	} else {
		for (i = curr_side; i-- > 0;) {
			coord[depth] = i;
			set_snake(geom, depth + 1, coord, path, x, (i % 2 == 0) ? 0 : 1);
		}
	}
}


void initialize_configuration(Configuration *config, Geometry *geom, bool no_rings) {
	config->no_rings = no_rings;
	config->n_sites = geom->stride[geom->dim - 1] * (int64_t)geom->L[geom->dim - 1];
	double filling = 0.905 + 1e-12;
	config->n_monomers = (int64_t)llround(filling * (double)config->n_sites);

	// Build Hamiltonian snake path
	int64_t *path = (int64_t *)malloc(config->n_sites * sizeof(int64_t));
	int *coord = (int *)calloc(geom->dim, sizeof(int));
	int64_t i = 0;
	set_snake(geom, 0, coord, path, &i, 1);
	free(coord);

	// Set connectivity and end-points
	config->connectivity = (int *)calloc(config->n_sites, sizeof(int));
	config->end = (int64_t *)malloc(2 * sizeof(int64_t));
	if (!config->connectivity || !config->end) {
		printf("ERROR initialize_config: memory allocation failed for connectivity and/or end arrays\n");
		free_configuration(config);
		return;
	}
	for (i = 0; i < config->n_monomers - 1; i++) {
		int64_t x1 = path[i];
		int64_t x2 = path[i + 1];
		connect(geom, x1, x2, &config->connectivity[x1], &config->connectivity[x2]);
	}
	config->end[0] = path[0];
	config->end[1] = path[config->n_monomers - 1];
	free(path);
}


void free_configuration(Configuration *config) {
	if (config) {
		if (config->connectivity) free(config->connectivity);
		if (config->end) free(config->end);
	}
}
