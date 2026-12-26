#!/bin/bash
# Fragment the example MOFs, IRMOF-10 and MgMOF-74.
# Usage:  ./run_example_mof.sh
#         PYTHON=/path/to/python ./run_example_mof.sh     # use a specific Python
#
# Results go to example_output/<name>/; compare them with
# example/<name>/expected_output/.
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PYTHON="${PYTHON:-python}"

for name in IRMOF-10 MgMOF-74; do
    out="$ROOT/example_output/$name"
    mkdir -p "$out"
    cp "$ROOT/example/$name/$name.cif" "$out/"

    echo "=== $name ==="
    # Run inside the output folder: UniFrag writes its results next to the CIF
    # and the raw building blocks into the current directory. IRMOF-10 takes a
    # few minutes, so allow more than the default 300 s on a slow or busy machine.
    (cd "$out" && "$PYTHON" "$ROOT/unifrag.py" "$name.cif" --kind mof --timeout 1200)

    if [ ! -s "$out/fragments_collection.extxyz" ]; then
        echo "ERROR: no fragments were written for $name" >&2
        exit 1
    fi
    echo "Fragments of $name:"
    grep -o 'label=[^ ]* charge=[^ ]*' "$out/fragments_collection.extxyz" | sed 's/^/  /'
    echo
done
