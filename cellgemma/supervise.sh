#!/bin/bash
# Keep the replicate screen going until cell 2 is done, restarting if the python dies.
cd /home/user/cellgemma
for i in $(seq 1 20); do
  grep -q "=== cell 2 COMPLETE ===" results/rep_screen.log && break
  echo "--- supervisor attempt $i $(date -u +%H:%M) ---" >> results/rep_screen.log
  CG_BATCH=6 CG_CELLS=1,2 ./venv/bin/python rep_screen.py >> results/rep_screen.log 2>&1
  sleep 5
done
echo "--- supervisor exit $(date -u +%H:%M) ---" >> results/rep_screen.log
