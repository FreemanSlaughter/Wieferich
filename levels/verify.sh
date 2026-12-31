#!/bin/sh
set -eu
cd "$(dirname "$0")"
for check in check_obstruction check_balance check_samples check_seven check_mesh check_lift check_sparse check_class ../compensation/check_exact ../compensation/check_middle ../compensation/check_large ../compensation/check_progressions
do
    printf '\n%s\n' "$check.py"
    python3 "$check.py"
done
