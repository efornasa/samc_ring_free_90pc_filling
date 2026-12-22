#!/usr/bin/env bash
set -euo pipefail

# Ensure relative paths (../<run_dir> and ../src/...) resolve from the script's directory
cd "$(dirname "${BASH_SOURCE[0]}")"

if [ "$#" -ne 3 ]; then
	echo "Usage: $0 <system> <no_rings> <ends_on_walls>" >&2
	exit 1
fi

system="$1"
no_rings="$2"

if [[ ! "$no_rings" =~ ^[01]$ ]]; then
	echo "ERROR: no_rings must be 0 or 1 (got '$no_rings')" >&2
	exit 1
fi

if [[ ! "$3" =~ ^[0-9]+$ ]]; then
	echo "ERROR: ends_on_walls must be an integer (got '$3')" >&2
	exit 1
fi

ends_on_walls=$(($3 % 2))

# 1. Enter run directory and create coordinates/ (plus exe/ and log/ if missing)
run_dir="../${system}"
if [ ! -d "$run_dir" ]; then
	echo "ERROR: Run directory '$run_dir' does not exist" >&2
	exit 1
fi

cd "$run_dir"
if [[ ${ends_on_walls} -eq 1 ]]; then
	configs_dir="configurations_ends_on_walls"
	coords_dir="coordinates_ends_on_walls"
else
	configs_dir="configurations"
	coords_dir="coordinates"
fi
mkdir -p "${coords_dir}" exe log

input="input.dat"
if [ ! -f "$input" ]; then
	echo "ERROR: '$input' not found in '$run_dir'" >&2
	exit 1
fi

# 2. Compile main_coordinates.c
exe="exe/main_coordinates"
gcc -O3 -o "${exe}" ../src/main_coordinates.c -lm

# 3. Select log file and convert all config_*.dat -> coords_*.dat
if [ "$no_rings" -eq 1 ]; then
	log="log/log_coordinates_no_rings"
else
	log="log/log_coordinates_with_rings"
fi
if [[ ${ends_on_walls} -eq 1 ]]; then
	log="${log}_ends_on_walls"
fi
log="${log}.txt"

shopt -s nullglob
config_files=("${configs_dir}"/config_*.dat)
shopt -u nullglob

if [ "${#config_files[@]}" -eq 0 ]; then
	echo "ERROR: No configuration files found in '${configs_dir}/'" >&2
	exit 1
fi

{
	time {
		for cfg_file in "${config_files[@]}"; do
			fname="$(basename "$cfg_file")"
			out_file="${coords_dir}/${fname/#config/coords}"
			./"${exe}" "${cfg_file}" "${input}" > "${out_file}"
		done
		echo "Processed ${#config_files[@]} configuration files."
	}
} > "${log}" 2>&1
