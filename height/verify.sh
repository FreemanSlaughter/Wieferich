#!/bin/sh
set -eu
cd "$(dirname "$0")"
for script in check_three.py check_five.py verify_polar.py check_fold.py check_amplification.py ../verify_reflection5.py ../certificate5.py
do
    printf '\n%s\n' "$script"
    python3 -B "$script"
done
