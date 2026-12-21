#!/usr/bin/env bash
set -e

PY=".venv/bin/python"
if [ ! -f "$PY" ]; then
    PY="python3"
fi

echo "=========================================================="
echo " CCG 2.0 Paper III (v1.2.0): Full Numerical Reproduction"
echo "=========================================================="

$PY run_first_principles_audit.py
$PY run_600_audit_zero_bias.py
$PY compute_exact_global_bic.py
$PY verify_kids_exact_cov.py
$PY verify_ccg_cosmological_growth.py
$PY verify_halo_free_strict_audit.py
$PY fix_fp_fig.py

echo "All v1.2.0 benchmarks and figures reproduced!"
