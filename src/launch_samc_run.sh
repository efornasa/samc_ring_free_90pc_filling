#!/usr/bin/env bash
set -euo pipefail

# Ensure relative paths (../<run_dir> and ../src/...) resolve from the script's directory
cd "$(dirname "${BASH_SOURCE[0]}")"

if [ "$#" -ne 6 ]; then
	echo "Usage: $0 <system> <n_configs> <n_decorr_steps> <output> <no_rings> <ends_on_walls>" >&2
	echo "Example: $0 16Px8x4 10 2560 1 0 0" >&2
	exit 1
fi

system="$1"
n_configs="$2"
n_decorr_steps="$3"
output="$4"
no_rings="$5"
ends_on_walls=$(($6%2))



INT32_MAX=2147483647
INT64_MAX=9223372036854775807

# Returns 0 if non-negative integer string $1 <= $2 (prevents Bash 64-bit wraparound)
within_limit() {
	local val="${1#"${1%%[!0]*}"}"
	local max="$2"
	[ -z "$val" ] && val="0"
	[ "${#val}" -lt "${#max}" ] && return 0
	[ "${#val}" -gt "${#max}" ] && return 1
	[[ "$val" < "$max" || "$val" == "$max" ]]
}

# Validate and parse <system> (e.g. 16Px32x64)
if [[ ! "$system" =~ ^[0-9]+P?(x[0-9]+P?)*$ ]]; then
	echo "ERROR: Invalid system format '$system' (expected e.g. 16Px32x64)" >&2
	exit 1
fi

IFS='x' read -ra parts <<< "$system"
dim=${#parts[@]}
n_sites=1
L_list=()
bc_list=()

for part in "${parts[@]}"; do
	[[ "$part" =~ ^([0-9]+)(P?)$ ]]
	l_val="${BASH_REMATCH[1]}"
	p_flag="${BASH_REMATCH[2]}"

	if ! within_limit "$l_val" "$INT32_MAX" || [ "$l_val" -lt 3 ]; then
		echo "ERROR: Side length L=$l_val in '$system' must satisfy 3 <= L <= $INT32_MAX" >&2
		exit 1
	fi

	if [ "$l_val" -lt 3 ]; then
		echo "ERROR: Side length L=$l_val in '$system' must be >= 3" >&2
		exit 1
	fi

	L_list+=("$l_val")
	if [ "$p_flag" = "P" ]; then
		bc_list+=("pbc")
	else
		bc_list+=("cbc")
	fi
	n_sites=$((n_sites * l_val))
	if [ "$n_sites" -gt $((INT64_MAX / l_val)) ]; then
		echo "ERROR: Total n_sites for '$system' exceeds INT64_MAX ($INT64_MAX)" >&2
		exit 1
	fi
done

# Compute monomer count M
filling=0.905
M=$(awk -v f="$filling" -v n="$n_sites" 'BEGIN { printf "%d", int(f * n + 0.5) }')
if [ "$M" -lt 2 ]; then
	echo "ERROR: Rounded monomer count M=$M must be >= 2" >&2
	exit 1
fi

# Validate <n_configs>, <n_decorr_steps>, <output>, <no_rings>
if [[ ! "$n_configs" =~ ^[0-9]+$ ]] || ! within_limit "$n_configs" "$INT64_MAX" || [ "$n_configs" -lt 1 ]; then
	echo "ERROR: n_configs must satisfy 1 <= n_configs <= $INT64_MAX (got '$n_configs')" >&2
	exit 1
fi

if [[ ! "$n_decorr_steps" =~ ^-?[0-9]+$ ]] || ! within_limit "${n_decorr_steps#-}" "$INT64_MAX"; then
	echo "ERROR: n_decorr_steps must be a valid int64_t integer (got '$n_decorr_steps')" >&2
	exit 1
fi
if [ "$n_decorr_steps" -lt 1 ]; then
	if [ "$n_sites" -gt $((INT64_MAX / 5)) ]; then
		echo "ERROR: Default n_decorr_steps (5 * n_sites) exceeds INT64_MAX ($INT64_MAX)" >&2
		exit 1
	fi
	n_decorr_steps=$((5 * n_sites))
fi

if [[ ! "$output" =~ ^[01]$ ]]; then
	echo "ERROR: output must be 0 or 1 (got '$output')" >&2
	exit 1
fi

if [[ ! "$no_rings" =~ ^[01]$ ]]; then
	echo "ERROR: no_rings must be 0 or 1 (got '$no_rings')" >&2
	exit 1
fi

# Create run directory and enter it
run_dir="../${system}"
mkdir -p "$run_dir"
cd "$run_dir"

# Write tab-aligned input.dat (overwrite if present)
input="input.dat"
{
	printf "dim\t\t%d\n" "$dim"
	for ((i = 0; i < dim; i++)); do
		printf "L\t\t%d %s\n" "${L_list[$i]}" "${bc_list[$i]}"
	done
	printf "n_configs\t%d\n" "$n_configs"
	printf "n_decorr_steps\t%d\n" "$n_decorr_steps"
	printf "output\t\t%d\n" "$output"
	printf "no_rings\t%d\n" "$no_rings"
} > "$input"

# Prepare subdirectories (clear configurations/ contents only)
if [[ ${ends_on_walls} -eq 1 ]] ; then mkdir -p configurations_ends_on_walls exe log
else mkdir -p configurations exe log
fi

# Compile (assumes setting.c was renamed to setup.c)
exe="exe/main_samc_run"

if [[ ${no_rings} -eq 1 ]] ; then log="log/log_samc_run_no_rings"
else log="log/log_samc_run_with_rings"
fi

if [[ ${ends_on_walls} -eq 1 ]] ; then
	exe="${exe}_ends_on_walls"
	log="${log}_ends_on_walls"
fi
log="${log}.txt"

gcc -O3 -o "${exe}" \
	../src/main_samc_run.c \
	../src/setup.c \
	../src/geometry.c \
	../src/connectivity.c \
	../src/samc_move.c \
	../src/markov_chain.c \
	../src/ran2.c \
	-lm

# Launch run
{ time ./${exe} ${input} ${ends_on_walls} ; } > ${log} 2>&1
