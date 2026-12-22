/////////////////////////////
// efornasa, November 2026 //
/////////////////////////////

// main_coordinates.c

#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <stdbool.h>
#include <string.h>
#include <math.h>
#include <inttypes.h>


// Input
typedef struct {
	int dim;
	int *L;
	bool *pbc;
	int64_t *stride;
	int64_t n_sites;
	bool no_rings;
} InputInfo;


// Read input
static void parse_input_file(const char *filename, InputInfo *info) {
	FILE *fp;
	char key[64], bc_str[16];
	int i, l_val, tmp_bool, l_count;
	bool has_dim, has_no_rings;
	int64_t s;

	fp = fopen(filename, "r");
	if (!fp) {
		fprintf(stderr, "ERROR: cannot open input file '%s'\n", filename);
		exit(EXIT_FAILURE);
	}

	info->dim = 0;
	info->L = NULL;
	info->pbc = NULL;
	info->stride = NULL;
	l_count = 0;
	has_dim = has_no_rings = false;

	while (fscanf(fp, "%63s", key) == 1) {
		if (strcmp(key, "dim") == 0) {
			if (fscanf(fp, "%d", &info->dim) != 1 || info->dim < 1) {
				fprintf(stderr, "ERROR: invalid 'dim' in '%s'\n", filename);
				exit(EXIT_FAILURE);
			}
			info->L = (int *)malloc((size_t)info->dim * sizeof(int));
			info->pbc = (bool *)malloc((size_t)info->dim * sizeof(bool));
			info->stride = (int64_t *)malloc((size_t)info->dim * sizeof(int64_t));
			if (!info->L || !info->pbc || !info->stride) {
				fprintf(stderr, "ERROR: memory allocation failed\n");
				exit(EXIT_FAILURE);
			}
			has_dim = true;
		} else if (strcmp(key, "L") == 0) {
			if (!has_dim || l_count >= info->dim || fscanf(fp, "%d %15s", &l_val, bc_str) != 2) {
				fprintf(stderr, "ERROR: malformed 'L' entry in '%s'\n", filename);
				exit(EXIT_FAILURE);
			}
			if (strcmp(bc_str, "pbc") == 0) info->pbc[l_count] = true;
			else if (strcmp(bc_str, "cbc") == 0) info->pbc[l_count] = false;
			else {
				fprintf(stderr, "ERROR: invalid boundary condition '%s'\n", bc_str);
				exit(EXIT_FAILURE);
			}
			info->L[l_count++] = l_val;
	} else if (strcmp(key, "no_rings") == 0) {
			if (fscanf(fp, "%d", &tmp_bool) != 1) {
				fprintf(stderr, "ERROR: invalid 'no_rings' in '%s'\n", filename);
				exit(EXIT_FAILURE);
			}
			info->no_rings = (tmp_bool == 1);
			has_no_rings = true;
		} else {
			// Skip unused parameters (n_configs, n_decorr_steps, output)
			if (fscanf(fp, "%63s", key) != 1) break;
		}
	}
	fclose(fp);

	if (!has_dim || l_count != info->dim || !has_no_rings) {
		fprintf(stderr, "ERROR: missing required parameters in '%s'\n", filename);
		exit(EXIT_FAILURE);
	}

	s = 1;
	for (i = 0; i < info->dim; i++) {
		info->stride[i] = s;
		s *= (int64_t)info->L[i];
	}
	info->n_sites = s;
}


// Find neighbor
static int64_t step_neighbor(const InputInfo *info, int64_t x, int dir) {
	int d = dir / 2;
	int step = (dir % 2 == 0) ? 1 : -1;
	int64_t stride = info->stride[d];
	int L_d = info->L[d];
	int curr_c = (int)((x / stride) % L_d);
	int next_c = curr_c + step;

	if (info->pbc[d]) {
		if (next_c == -1) return x + (int64_t)(L_d - 1) * stride;
		if (next_c == L_d) return x - (int64_t)(L_d - 1) * stride;
	} else if (next_c < 0 || next_c >= L_d) {
		return -1;
	}
	return x + (int64_t)step * stride;
}


// Get coordinates
static void index_to_coords(const InputInfo *info, int64_t x, int64_t *coord) {
	int d;
	int64_t aux = x;
	for (d = 0; d < info->dim; d++) {
		coord[d] = aux % (int64_t)info->L[d];
		aux /= (int64_t)info->L[d];
	}
}


////////////////////////////////////////
// MAIN
int main(int argc, char **argv) {
	InputInfo info;
	FILE *cfg_fp;
	int *conn;
	bool *visited;
	int64_t *coords, *cur_pos, *shift, *chain_offset, *chain_len;
	bool *chain_is_ring;
	double *com_sum;
	int64_t s, occupied_sites, total_monomers, chain_count, chain_cap;
	int64_t curr, m_start, m_len, c, m;
	int d, dir;
	unsigned int rem;

	if (argc != 3) {
		fprintf(stderr, "Usage: %s <config_file> <input_file>\n", argv[0]);
		return EXIT_FAILURE;
	}

	parse_input_file(argv[2], &info);

	conn = (int *)malloc((size_t)info.n_sites * sizeof(int));
	visited = (bool *)calloc((size_t)info.n_sites, sizeof(bool));
	if (!conn || !visited) {
		fprintf(stderr, "ERROR: memory allocation failed\n");
		return EXIT_FAILURE;
	}

	cfg_fp = fopen(argv[1], "r");
	if (!cfg_fp) {
		fprintf(stderr, "ERROR: cannot open config file '%s'\n", argv[1]);
		return EXIT_FAILURE;
	}

	occupied_sites = 0;
	for (s = 0; s < info.n_sites; s++) {
		if (fscanf(cfg_fp, "%d", &conn[s]) != 1) {
			fprintf(stderr, "ERROR: unexpected EOF in '%s' at site %" PRId64 "\n", argv[1], s);
			fclose(cfg_fp);
			return EXIT_FAILURE;
		}
		if (conn[s] != 0) occupied_sites++;
	}
	fclose(cfg_fp);

	// Allocate storage for all occupied monomers and component metadata
	chain_cap = (occupied_sites > 0) ? occupied_sites : 1;
	coords = (int64_t *)malloc((size_t)(chain_cap * info.dim) * sizeof(int64_t));
	chain_offset = (int64_t *)malloc((size_t)chain_cap * sizeof(int64_t));
	chain_len = (int64_t *)malloc((size_t)chain_cap * sizeof(int64_t));
	chain_is_ring = (bool *)malloc((size_t)chain_cap * sizeof(bool));
	cur_pos = (int64_t *)malloc((size_t)info.dim * sizeof(int64_t));
	shift = (int64_t *)calloc((size_t)info.dim, sizeof(int64_t));
	com_sum = (double *)calloc((size_t)info.dim, sizeof(double));
	if (!coords || !chain_offset || !chain_len || !chain_is_ring || !cur_pos || !shift || !com_sum) {
		fprintf(stderr, "ERROR: memory allocation failed\n");
		return EXIT_FAILURE;
	}

	total_monomers = 0;
	chain_count = 0;

	// Pass 1: Trace all linear chains starting from unvisited degree-1 endpoints
	for (s = 0; s < info.n_sites; s++) {
		if (conn[s] != 0 && !visited[s] && ((unsigned int)conn[s] & ((unsigned int)conn[s] - 1U)) == 0U) {
			m_start = total_monomers;
			curr = s;
			index_to_coords(&info, curr, cur_pos);
			dir = __builtin_ctz((unsigned int)conn[curr]);

			while (1) {
				visited[curr] = true;
				for (d = 0; d < info.dim; d++) {
					coords[total_monomers * info.dim + d] = cur_pos[d];
					com_sum[d] += (double)cur_pos[d];
				}
				total_monomers++;

				if (curr != s) {
					rem = (unsigned int)conn[curr] & ~(1U << (dir ^ 1));
					if (rem == 0U) break; // Reached far endpoint
					dir = __builtin_ctz(rem);
				}

				cur_pos[dir / 2] += (dir % 2 == 0) ? 1 : -1;
				curr = step_neighbor(&info, curr, dir);
				if (curr < 0) {
					fprintf(stderr, "ERROR: broken bond out of bounds from site %" PRId64 "\n", s);
					return EXIT_FAILURE;
				}
			}

			chain_is_ring[chain_count] = false;
			chain_offset[chain_count] = m_start;
			chain_len[chain_count] = (total_monomers - m_start) - 1; // bonds = monomers - 1
			chain_count++;
		}
	}

	// Trace all remaining unvisited components (closed rings)
	for (s = 0; s < info.n_sites; s++) {
		if (conn[s] != 0 && !visited[s]) {
			m_start = total_monomers;
			curr = s;
			index_to_coords(&info, curr, cur_pos);
			dir = __builtin_ctz((unsigned int)conn[curr]);

			do {
				visited[curr] = true;
				for (d = 0; d < info.dim; d++) {
					coords[total_monomers * info.dim + d] = cur_pos[d];
					com_sum[d] += (double)cur_pos[d];
				}
				total_monomers++;

				if (curr != s) {
					rem = (unsigned int)conn[curr] & ~(1U << (dir ^ 1));
					dir = __builtin_ctz(rem);
				}

				cur_pos[dir / 2] += (dir % 2 == 0) ? 1 : -1;
				curr = step_neighbor(&info, curr, dir);
				if (curr < 0) {
					fprintf(stderr, "ERROR: broken ring bond out of bounds at site %" PRId64 "\n", s);
					return EXIT_FAILURE;
				}
			} while (curr != s);

			chain_is_ring[chain_count] = true;
			chain_offset[chain_count] = m_start;
			chain_len[chain_count] = total_monomers - m_start; // bonds = monomers
			chain_count++;
		}
	}

	// Compute periodic cell shift so global center of mass lies in [0, L[d])
	if (total_monomers > 0) {
		for (d = 0; d < info.dim; d++) {
			if (info.pbc[d]) {
				double com_d = com_sum[d] / (double)total_monomers;
				shift[d] = (int64_t)floor(com_d / (double)info.L[d]) * (int64_t)info.L[d];
			}
		}
	}

	// Print linear chains first, then rings
	for (c = 0; c < chain_count; c++) {
		m_start = chain_offset[c];
		m_len = chain_is_ring[c] ? chain_len[c] : (chain_len[c] + 1);
		printf("%s %" PRId64 "\n", chain_is_ring[c] ? "ring" : "linear", chain_len[c]);
		for (m = 0; m < m_len; m++) for (d = 0; d < info.dim; d++) printf("%" PRId64 "%s", coords[(m_start + m) * info.dim + d] - shift[d], (d == info.dim - 1) ? "\n" : " ");
	}

	free(info.L);
	free(info.pbc);
	free(info.stride);
	free(conn);
	free(visited);
	free(coords);
	free(chain_offset);
	free(chain_len);
	free(chain_is_ring);
	free(cur_pos);
	free(shift);
	free(com_sum);

	return EXIT_SUCCESS;
}
