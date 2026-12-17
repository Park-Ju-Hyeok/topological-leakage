#!/usr/bin/env bash
# Rerun all experiments and example checks (requires NumPy, SciPy). Logs go to logs/.
# About 2 minutes on 1 core (exp3 takes longest).
set -u
cd "$(dirname "$0")/code"; mkdir -p ../logs
{ date -u +%FT%TZ; python3 --version; python3 -c "import numpy,scipy;print('numpy',numpy.__version__,'scipy',scipy.__version__)"; } | tee ../logs/environment.txt
rc=0
run() { n=$(echo "$*" | tr ' .' '__'); echo "== $*"; ( time python3 "$@" ) > "../logs/$n.log" 2>&1; e=$?; echo "   exit=$e"; [ $e -ne 0 ] && rc=1; }
run check_examples.py          # Sec. 2.3, 2.4 examples (eta*>0 although beta=0; eta*=0 on an intermediate subspace)
run exp1_dense_correction.py   # Sec. 4.1 dense correction tables
run exp2_local_stencil.py      # Sec. 4.2 local stencil tables, circumferential refinement
run exp3_accuracy.py           # Sec. 4.3 accuracy tables (Cases 1, 2)
[ $rc -eq 0 ] && echo "ALL RUNS FINISHED" || echo "SOME RUN FAILED"
exit $rc
