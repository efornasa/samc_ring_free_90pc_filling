/////////////////////////////
// efornasa, November 2026 //
/////////////////////////////

// markov_chain.c

#include <stdio.h>
#include <time.h>
#include <math.h>
#include <inttypes.h>

#include "markov_chain.h"
#include "samc_move.h"

// Hard-coded ends-on-walls occurrence rate: Rew = prefactor * n_sites^exponent
#define PREFACTOR_ENDS_ON_WALLS_RATE 16.0
#define EXPONENT_ENDS_ON_WALLS_RATE -0.58


static inline bool both_ends_on_walls(const Configuration *config, const Geometry *geom) {
	int e, d;
	for (e = 0; e < 2; e++) {
		bool on_wall = false;
		for (d = 0; d < geom->dim; d++) {
			if (!geom->pbc[d]) {
				int64_t coord = (config->end[e] / geom->stride[d]) % geom->L[d];
				if (coord == 0 || coord == geom->L[d] - 1) {
					on_wall = true;
					break;
				}
			}
		}
		if (!on_wall) return false;
	}
	return true;
}


void markov_chain(Configuration *config, Geometry *geom, Run_Parameters *params, bool ends_on_walls, long *idum) {
	char system[256];
	int64_t i, j, n_hits;
	j = 0;
	for (i = 0; i < geom->dim; i++) {
		j += snprintf(system + j, 256 - j, "%d%s", geom->L[i], geom->pbc[i] ? "P" : "");
		if ((i < geom->dim - 1) && (j < 256))	j += snprintf(system + j, 256 - j, "x");
	}
	char rings_flag[16];
	if (config->no_rings) snprintf(rings_flag, 16, "no_rings");
	else snprintf(rings_flag, 16, "with_rings");

	clock_t start, now;
	double cpu_time;
	start = clock();

	if (ends_on_walls) {
		n_hits = params->n_decorr_steps * PREFACTOR_ENDS_ON_WALLS_RATE * pow(config->n_sites, EXPONENT_ENDS_ON_WALLS_RATE);
		if (n_hits < 1) n_hits = 1;
	}

	for (i = 0; i < params->n_configs; i++) {
		if (!ends_on_walls) for (j = 0; j < params->n_decorr_steps; j++) samc_move(config, geom, idum);
		else {
			j = 0;
			while (j < n_hits) {
				samc_move(config, geom, idum);
				if (both_ends_on_walls(config, geom)) j++;
			}
		}

		// Print configuration
		if (params->output) {
			char config_filename[256];
			if (!ends_on_walls) snprintf(config_filename, 256, "configurations/config_%s_%s_%09" PRId64 ".dat", system, rings_flag, i);
			else snprintf(config_filename, 256, "configurations_ends_on_walls/config_%s_%s_%09" PRId64 ".dat", system, rings_flag, i);
			FILE *config_file = fopen(config_filename, "w");
			if (!config_file) {
				printf("markov_chain: could not open config_file %s for writing.\n", config_filename);
				return;
			}
			for (j = 0; j < config->n_sites; j++) fprintf(config_file, "%d\n", config->connectivity[j]);
			fclose(config_file);
		}

		// Print on terminal
		now = clock();
		cpu_time = ((double)(now - start)) / CLOCKS_PER_SEC;
		printf("config %" PRId64 ": %g sec\n", i, cpu_time);
		start = now;
	}
	printf("End of Markov chain. %" PRId64 " configurations generated\n", params->n_configs);
}
