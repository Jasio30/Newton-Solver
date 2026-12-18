#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "${SCRIPT_DIR}"

CXX_FLAGS=(-std=c++17 -O2 -frounding-math -Wall -Wextra -DMPFR_USE_NO_MACRO -DMPFR_USE_INTMAX_T)

echo "Kompilacja newton_ean..."
g++ "${CXX_FLAGS[@]}" main.cpp -lfltk -lmpfr -lgmp -ldl -o newton_ean
echo "Kompilacja newton_ean zakończona sukcesem!"

run_tests=false
run_app=false
for arg in "$@"; do
    case "${arg}" in
        --test) run_tests=true ;;
        --run)  run_app=true ;;
        *)
            echo "Nieznana opcja: ${arg}" >&2
            echo "Użycie: $0 [--test] [--run]" >&2
            exit 1
            ;;
    esac
done

if [[ "${run_tests}" == true ]]; then
    echo "Kompilacja i uruchamianie testów legacy..."
    g++ "${CXX_FLAGS[@]}" -I"${SCRIPT_DIR}" tests/test_legacy.cpp -lmpfr -lgmp -ldl -o test_legacy
    ./test_legacy
fi

if [[ "${run_app}" == true ]]; then
    ./newton_ean
fi
