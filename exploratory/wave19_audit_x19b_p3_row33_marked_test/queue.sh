#!/bin/bash
# Audit X19B: sequential smoothness certificates (one heavy process at a time).
cd "$(dirname "$0")"
# run first, separately: ./guard.sh run_smooth.py 1,3,7,3 inputs/witness33_19b.json 32003 certs/witness33_smooth_p32003.json > runlogs/witness33_p32003.txt 2>&1
# (logs were written as .log and renamed to .txt, which the repository does not ignore)
./guard.sh run_smooth.py 1,3,7,3 second_witness33.json 32003 certs/second_witness33_smooth_p32003.json > runlogs/second_witness33_p32003.txt 2>&1
./guard.sh run_smooth.py 3,1,5,1 inputs/row43_tuned_19b.json 32003 certs/row43_tuned_smooth_p32003.json > runlogs/row43_tuned_p32003.txt 2>&1
./guard.sh run_smooth.py 1,2,5,3 row38_tuned.json 32003 certs/row38_tuned_smooth_p32003.json > runlogs/row38_tuned_p32003.txt 2>&1
./guard.sh run_smooth.py 1,3,7,3 inputs/reference33_x18b_trial33.json 32003 certs/reference33_smooth_p32003.json > runlogs/reference33_p32003.txt 2>&1
echo QUEUE_DONE
