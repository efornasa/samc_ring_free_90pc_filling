# SAMC and ring-free sampling of one linear chain at 90% filling

> **This is an AI work.** This README was written by an AI model (Claude, by Anthropic).

> **You must provide your own `ran2`.** The random number generator is not included: `ran2.c` contains only an empty placeholder. The code compiles without it, but the results are meaningless. See [Provide `ran2`](#provide-ran2).

C code for Monte Carlo sampling of one linear chain on a hypercubic lattice box in which about 90% of the sites are occupied. Each side of the box can be periodic (`pbc`) or closed by hard walls (`cbc`). There are two modes:

- **with rings** (`no_rings = 0`): self-assembly Monte Carlo (SAMC). The occupied sites are shared between the linear chain and closed rings, so the chain length fluctuates.
- **ring-free** (`no_rings = 1`): moves that would create a ring are replaced by moves that keep a single chain. The chain contains all the occupied sites and has a fixed length.

Both modes can also be restricted to configurations in which both chain ends lie on a hard wall.

## Contents

All the code is in `src/`:

| File | Purpose |
|---|---|
| `main_samc_run.c` | Sampler |
| `main_coordinates.c` | Converts configurations to chain coordinates |
| `samc_move.c`, `markov_chain.c` | Monte Carlo move and sampling loop |
| `setup.c`, `geometry.c`, `connectivity.c`, `structs.h` | Input, initial configuration and lattice functions |
| `ran2.c` | Placeholder for the random number generator |
| `launch_samc_run.sh`, `launch_coordinates.sh` | Compile and run |
| `input_example.dat` | Example input |

## Requirements

- `gcc` (or `clang` available as `gcc`), `bash` and `awk`
- your own implementation of `ran2`

## Provide `ran2`

Replace the empty body of `ran2` in `src/ran2.c`, keeping this interface. Keep the function `rand_int`, which is in the same file.

```c
float ran2(long *idum);
```

- It returns a uniform random number in `[0, 1)`. The returned `float` must never equal `1.0`.
- `idum` points to the generator state. The first call receives a negative value (the seed, `-1` by default), which must initialize the generator.

The name refers to the generator in *Numerical Recipes*. Check the licence of any implementation you use before redistributing it.

The seed is set in `main_samc_run.c` (`long seed = -1;`). Repeated runs give the same configurations unless you change it.

## Run

```bash
bash src/launch_samc_run.sh 16Px8x4 10 2560 1 0 0
bash src/launch_coordinates.sh 16Px8x4 0 0
```

The arguments of `launch_samc_run.sh` are, in order:

| Argument | Meaning |
|---|---|
| `system` | Side lengths separated by `x`, each at least 3; `P` marks a periodic side |
| `n_configs` | Number of configurations |
| `n_decorr_steps` | Monte Carlo steps between configurations; a value below 1 selects 5 times the number of sites |
| `output` | `1` writes the configurations, `0` does not |
| `no_rings` | `0` with rings, `1` ring-free |
| `ends_on_walls` | `1` requires both ends on hard walls; at least one side must be non-periodic |

The arguments of `launch_coordinates.sh` are `<system> <no_rings> <ends_on_walls>`.

The first script creates the run directory `<system>/` next to `src/`, writes `input.dat` there, compiles the code and runs it.

**Old configurations are not deleted.** A shorter run leaves the extra files of a previous longer run in place, and `launch_coordinates.sh` converts every file it finds, for both ring modes. Empty the configuration and coordinate directories before a new run.

## Sampling

The number of occupied sites is 0.905 times the number of sites, rounded to the nearest integer. This value is fixed in `setup.c`, in two places, and in `launch_samc_run.sh`.

At each step a random chain end tries to bond to a random neighbouring site that it is not already bonded to:

- if the site is empty, the chain advances and loses the monomer at its other end;
- if the site is occupied, one of its bonds is removed. With rings, the bond is chosen at random; in ring-free mode it is the one that prevents a ring.

Moves that cross a hard wall or would leave an isolated monomer are rejected.

The chain starts from an ordered, snake-like configuration, and there is no separate equilibration stage. Discard the initial configurations as needed.

With `ends_on_walls = 1`, one configuration is written after a fixed number of steps spent with both ends on walls. That number is `n_decorr_steps * 16 * n_sites^(-0.58)`, at least 1. The two constants are fixed in `markov_chain.c`; for other box shapes, check that the configurations are sufficiently decorrelated.

## Output

Files are written in the run directory. The directory names end in `_ends_on_walls` when that option is used.

- `configurations/config_*.dat`: one integer per site. Bit `2d` is set if the site is bonded to its neighbour in the positive direction `d`, and bit `2d+1` in the negative direction. `0` is an empty site. The index of site `(x0, x1, x2, ...)` is `x0 + L0*(x1 + L1*(x2 + ...))`.
- `coordinates/coords_*.dat`: a line `linear <bonds>` followed by `bonds + 1` coordinate lines, then, for each ring, `ring <bonds>` followed by `bonds` coordinate lines. Coordinates are unwrapped across periodic sides.
- `log/`: program output and timing.
