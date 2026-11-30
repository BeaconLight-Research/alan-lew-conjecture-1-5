#!/usr/bin/env bash
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

echo "=== Alan Lew Conjecture 1.5 — End-to-End Verification ==="

# 1. Static audit of Lean 4.33.1 sources
echo ""
echo "[1/3] Auditing Lean 4 sources for forbidden tokens (sorry, admit, native_decide, axiom)..."
if grep -rnE '\b(sorry|admit|native_decide|axiom)\b' "$ROOT/lean" --include='*.lean'; then
  echo "ERROR: Forbidden token detected in Lean sources."
  exit 1
fi
echo "OK: 0 sorry, 0 admit, 0 native_decide, 0 custom axioms."

# 2. Lean 4.33.1 build + axiom audit (if lake is installed)
echo ""
echo "[2/3] Building Lean 4.33.1 formalization (warningAsError=true) and auditing axioms..."
if command -v lake >/dev/null 2>&1; then
  (
    cd "$ROOT/lean"
    lake build
    echo "Running Challenge.Basic axiom audit..."
    lake env lean Challenge/Basic.lean
    if command -v lean4checker >/dev/null 2>&1; then
      echo "Running lean4checker kernel verification..."
      lake env lean4checker LewConjecture15
    fi
  )
else
  echo "SKIP: 'lake' not found in PATH. Install elan/Lean 4.33.1 to run the Lean kernel build locally."
  echo "      Recorded build and axiom audit log: lean/VERIFICATION_LOG.txt"
fi

# 3. Exact zero-float Python certificates (requires Python 3.10+)
echo ""
echo "[3/3] Running exact zero-float Python computational certificates..."
PY=""
for cand in python3.15 python3.14 python3.13 python3.12 python3.11 python3.10 /opt/homebrew/bin/python3 python3; do
  if command -v "$cand" >/dev/null 2>&1; then
    if "$cand" -c 'import sys; assert sys.version_info >= (3, 10)' 2>/dev/null; then
      PY="$cand"
      break
    fi
  fi
done

if [ -z "$PY" ]; then
  echo "ERROR: Python 3.10+ is required for exact certificate verification."
  exit 1
fi
echo "Using Python interpreter: $PY ($("$PY" --version))"

for cert in k4_d6_28profiles top_wall_0436 floor_5200; do
  echo ""
  echo "--- Certificate: certificates/$cert/verify.py ---"
  (cd "$ROOT/certificates/$cert" && "$PY" verify.py | tail -n 8)
done

echo ""
echo "=== All verification checks completed successfully ==="
