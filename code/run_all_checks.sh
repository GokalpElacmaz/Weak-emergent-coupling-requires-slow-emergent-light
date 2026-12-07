#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"

echo "=== 1. Symbolic & Exact Analytic Verifications ==="
for script in \
    verify_analytic.py \
    verify_gaussian.py \
    verify_five.py \
    verify_local_graph.py \
    verify_ir.py \
    verify_finite_twist.py \
    verify_flux_ceiling.py; do
    echo ""
    echo "--- Running $script ---"
    python3 "$script"
done

echo ""
echo "=== 2. GFMC Flux-Sector Fits (432, 1024, 2000 sites) ==="
(
    cd qmc
    python3 fluxfit.py 3 e432
    python3 fluxfit.py 4 e1024
    python3 fluxfit.py 5 e2000
    echo ""
    echo "=== 3. Finite-k Extrapolation of alpha_S and c ==="
    python3 kfit.py
)

echo ""
echo "ALL VERIFICATION CHECKS COMPLETED SUCCESSFULLY."
