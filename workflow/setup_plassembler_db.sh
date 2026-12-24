#!/usr/bin/env bash
set -euo pipefail

db=${PLASSEMBLER_DB:?PLASSEMBLER_DB must be set by Pixi}
files=(plsdb_2023_11_03_v2.msh plsdb_2023_11_03_v2.tsv)

if [[ -s "$db/${files[0]}" && -s "$db/${files[1]}" ]]; then
    printf 'Plassembler database is ready at %s\n' "$db"
    exit 0
fi

mkdir -p -- "$db"
staging=$(mktemp -d -- "$db/.download.XXXXXX")
plassembler download -d "$staging/database"
for file in "${files[@]}"; do
    if [[ ! -s "$staging/database/$file" ]]; then
        printf 'Plassembler database download did not produce %s\n' "$file" >&2
        exit 1
    fi
done
for file in "${files[@]}"; do
    if [[ ! -s "$db/$file" ]]; then
        mv -- "$staging/database/$file" "$db/$file"
    fi
done
printf 'Plassembler database is ready at %s\n' "$db"
