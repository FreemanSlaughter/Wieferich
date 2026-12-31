#!/bin/sh
set -eu
cd "$(dirname "$0")"
for script in check_large.py check_exact.py check_middle.py test_middle.py check_progressions.py check_determinants.py
do
    printf '\n%s\n' "$script"
    python3 -B "$script"
done
