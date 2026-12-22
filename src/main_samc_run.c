/////////////////////////////
// efornasa, November 2026 //
/////////////////////////////

// main_samc_run.c

#include <stdio.h>
#include <stdlib.h>
#include <inttypes.h>
#include <stdbool.h>

#include "setup.h"
#include "markov_chain.h"

// Set random generator seed
long seed = -1;



int main(int argc, char **argv) {
	if (argc != 3) {
		fprintf(stderr, "Usage: %s <input_file> <ends_on_walls>\n", argv[0]);
		return EXIT_FAILURE;
	}

	const char *input_filename = argv[1];
	bool ends_on_walls = atoi(argv[2]) % 2 != 0;

	// Upload parameters
	Geometry geom;
	Run_Parameters params;
	Configuration config;
	bool no_rings;

	set_geometry_and_parameters(input_filename, &geom, &params, &no_rings);
	printf("dim = %d\n", geom.dim);
	int64_t i;
	for (i = 0; i < geom.dim; i++) printf("L = %d %s\n", geom.L[i], geom.pbc[i] ? "pbc" : "cbc");

	if (ends_on_walls) {
    bool has_walls = false;
    for (i = 0; i < geom.dim; i++) if (!geom.pbc[i]) { has_walls = true; break; }
    if (!has_walls) {
        fprintf(stderr, "Error: ends_on_walls=1 requires at least one non-periodic (cbc) dimension.\n");
        free_geometry(&geom);
        return EXIT_FAILURE;
    }
	}

	initialize_configuration(&config, &geom, no_rings);
	printf("n_sites = %" PRId64 "\nn_monomers = %" PRId64 "\n", config.n_sites, config.n_monomers);
	printf("End-points: %" PRId64 " %" PRId64 "\n", config.end[0], config.end[1]);
	printf("\nn_configs = %" PRId64 "\nn_decorr_steps = %" PRId64 "\noutput = %d\nno_rings = %d\n\n", params.n_configs, params.n_decorr_steps, params.output, config.no_rings);

	// Initialize rand state
	long *idum = &seed;

	// MARKOV_CHAIN
	markov_chain(&config, &geom, &params, ends_on_walls, idum);

	// Free memory
	free_geometry(&geom);
	free_configuration(&config);


	return EXIT_SUCCESS;
}
