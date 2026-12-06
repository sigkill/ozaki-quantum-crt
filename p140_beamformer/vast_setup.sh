#!/bin/bash
# vast_setup.sh — Bootstrap a Vast.ai Ubuntu instance for smooth curve scanning
# Usage: bash vast_setup.sh
#
# sigkill — December 2026

set -e

echo "============================================"
echo "  Smooth Curve Scanner — Vast.ai Setup"
echo "============================================"

# Update and install PARI/GP + build tools
echo "[1/4] Installing PARI/GP and dependencies..."
apt-get update -qq
apt-get install -y -qq pari-gp python3 python3-pip screen htop > /dev/null 2>&1

# Verify gp works
echo "[2/4] Verifying PARI/GP..."
GP_VERSION=$(gp --version 2>/dev/null | head -1 || echo "NOT FOUND")
echo "  gp: $GP_VERSION"

# Quick smoke test: compute one curve order
echo "[3/4] Smoke test (one Schoof/SEA call)..."
P="0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEFFFFFC2F"
P_DEC=$(python3 -c "print(int('$P', 16))")
RESULT=$(echo "print(ellcard(ellinit([1,1],$P_DEC)))" | timeout 120 gp -q --default parisizemax=512M 2>/dev/null)
if [ -z "$RESULT" ]; then
    echo "  FAILED — gp could not compute curve order"
    exit 1
fi
echo "  OK — #E(F_p) for [1,1] = ${RESULT:0:40}..."

# Show system info
echo "[4/4] System info:"
echo "  CPUs: $(nproc)"
echo "  RAM:  $(free -h | awk '/^Mem:/{print $2}')"
echo "  Disk: $(df -h / | awk 'NR==2{print $4}') free"

NCPU=$(nproc)
RECOMMENDED_WORKERS=$((NCPU - 2))
if [ $RECOMMENDED_WORKERS -lt 1 ]; then
    RECOMMENDED_WORKERS=1
fi

echo ""
echo "============================================"
echo "  Setup complete!"
echo "============================================"
echo ""
echo "  Recommended workers: $RECOMMENDED_WORKERS (of $NCPU CPUs)"
echo ""
echo "  Quick start:"
echo "    screen -S scan"
echo "    python3 -I vast_smooth_scan.py --workers $RECOMMENDED_WORKERS --curves 1000000000"
echo ""
echo "  Monitor from another terminal:"
echo "    tail -f scan_status.txt"
echo "    cat smooth_curves_results.json | python3 -m json.tool | head -50"
echo ""
echo "  Resume after restart:"
echo "    python3 -I vast_smooth_scan.py --resume"
echo ""
