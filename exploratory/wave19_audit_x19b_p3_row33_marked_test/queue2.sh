#!/bin/bash
# Audit X19B: second sequential queue (starts only after queue.sh has finished).
# usage: ./queue2.sh CLONE_DIR   (a clean clone detached at 89ed222)
cd "$(dirname "$0")"
until grep -q QUEUE_DONE runlogs/queue.txt 2>/dev/null; do sleep 60; done
./guard.sh run_smooth.py 3,1,5,1 inputs/row43_reference_19b.json 32003 certs/row43_reference_smooth_p32003.json > runlogs/row43_reference_p32003.txt 2>&1
./guard.sh analysis33.py > runlogs/analysis33.txt 2>&1
./guard.sh scope_rows.py > runlogs/scope_rows.txt 2>&1
./guard.sh controls33.py > runlogs/controls33.txt 2>&1
./guard.sh replay19b.py "$1" > runlogs/replay19b.txt 2>&1
echo QUEUE2_DONE
# then, detached: nohup ./guard.sh replay19b.py "$1" --full > runlogs/replay19b_full.txt 2>&1 &
