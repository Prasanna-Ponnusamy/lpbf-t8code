#!/usr/bin/env bash

set -euo pipefail

REPO="$HOME/lpbf-t8code"
MAIN="$REPO/src/main.cxx"
BACKUP="$REPO/src/main.cxx.mesh-study-backup"
RESULTS="$REPO/mesh-study-results"

cd "$REPO"

if [[ ! -f "$MAIN" ]]; then
    echo "Error: $MAIN was not found."
    exit 1
fi

if [[ -e "$BACKUP" ]]; then
    echo "Error: backup file already exists:"
    echo "       $BACKUP"
    echo "Remove or inspect it before running this script."
    exit 1
fi

cp "$MAIN" "$BACKUP"

restore_main()
{
    if [[ -f "$BACKUP" ]]; then
        mv "$BACKUP" "$MAIN"
        echo
        echo "Original main.cxx restored."
    fi
}

trap restore_main EXIT

rm -rf "$RESULTS"
mkdir -p "$RESULTS"

CSV="$RESULTS/uniform_mesh_summary.csv"

echo \
"level,nominal_cells,final_leaves,Tmin_K,Tmax_K,final_energy_J,source_energy_J,balance_error_J,relative_balance_percent,runtime_seconds" \
> "$CSV"

for LEVEL in 3 4 5
do
    echo
    echo "=================================================="
    echo "Running uniform mesh level $LEVEL"
    echo "=================================================="

    CASE_DIR="$RESULTS/uniform_L${LEVEL}"
    mkdir -p "$CASE_DIR"

    cp "$BACKUP" "$MAIN"

    python3 - "$MAIN" "$LEVEL" <<'PY'
import pathlib
import re
import sys

filename = pathlib.Path(sys.argv[1])
level = int(sys.argv[2])

text = filename.read_text()

replacements = [
    (
        r"constexpr int initial_level\s*=\s*\d+\s*;",
        f"constexpr int initial_level =\n      {level};"
    ),
    (
        r"constexpr int maximum_level\s*=\s*\d+\s*;",
        f"constexpr int maximum_level =\n      {level};"
    ),
    (
        r"constexpr int output_interval\s*=\s*\d+\s*;",
        "constexpr int output_interval =\n      120;"
    ),
]

for pattern, replacement in replacements:
    updated, count = re.subn(
        pattern,
        replacement,
        text,
        count=1
    )

    if count != 1:
        raise RuntimeError(
            f"Expected one match for pattern: {pattern}; found {count}"
        )

    text = updated

filename.write_text(text)
PY

    cmake --build build -j2

    START_TIME=$(date +%s.%N)

    (
        cd "$CASE_DIR"

        mpirun -np 1 "$REPO/build/lpbf_mesh" \
            2>&1 | tee run.log
    )

    END_TIME=$(date +%s.%N)

    RUNTIME=$(python3 - "$START_TIME" "$END_TIME" <<'PY'
import sys
print(float(sys.argv[2]) - float(sys.argv[1]))
PY
)

    FINAL_OUTPUT=$(
        grep "\[LPBF-AMR-B\] Output" \
            "$CASE_DIR/run.log" |
        tail -n 1
    )

    FINAL_LEAVES=$(
        printf '%s\n' "$FINAL_OUTPUT" |
        sed -n 's/.*leaves=\([0-9][0-9]*\).*/\1/p'
    )

    TMIN=$(
        printf '%s\n' "$FINAL_OUTPUT" |
        sed -n 's/.*T=\[\([^,]*\),.*/\1/p'
    )

    TMAX=$(
        printf '%s\n' "$FINAL_OUTPUT" |
        sed -n 's/.*T=\[[^,]*, \([^]]*\)\].*/\1/p'
    )

    FINAL_ENERGY=$(
        grep "Final thermal energy" \
            "$CASE_DIR/run.log" |
        tail -n 1 |
        awk '{print $(NF-1)}'
    )

    SOURCE_ENERGY=$(
        grep "Integrated source" \
            "$CASE_DIR/run.log" |
        tail -n 1 |
        awk '{print $(NF-1)}'
    )

    BALANCE_ERROR=$(
        grep "Final balance error" \
            "$CASE_DIR/run.log" |
        tail -n 1 |
        awk '{print $(NF-1)}'
    )

    RELATIVE_BALANCE=$(
        grep "Relative balance error" \
            "$CASE_DIR/run.log" |
        tail -n 1 |
        awk '{print $(NF-1)}'
    )

    NOMINAL_CELLS=$(
        python3 - "$LEVEL" <<'PY'
import sys
level = int(sys.argv[1])
print((2 ** level) ** 3)
PY
    )

    echo \
"$LEVEL,$NOMINAL_CELLS,$FINAL_LEAVES,$TMIN,$TMAX,$FINAL_ENERGY,$SOURCE_ENERGY,$BALANCE_ERROR,$RELATIVE_BALANCE,$RUNTIME" \
    >> "$CSV"

    {
        echo "Uniform mesh level: $LEVEL"
        echo "Nominal cells: $NOMINAL_CELLS"
        echo "Final leaves: $FINAL_LEAVES"
        echo "Minimum temperature: $TMIN K"
        echo "Maximum temperature: $TMAX K"
        echo "Final thermal energy: $FINAL_ENERGY J"
        echo "Integrated source: $SOURCE_ENERGY J"
        echo "Final balance error: $BALANCE_ERROR J"
        echo "Relative balance error: $RELATIVE_BALANCE %"
        echo "Runtime: $RUNTIME s"
    } > "$CASE_DIR/summary.txt"

done

echo
echo "=================================================="
echo "Uniform mesh study completed"
echo "=================================================="
echo
column -s, -t "$CSV" || cat "$CSV"

echo
echo "Results:"
echo "$RESULTS"
