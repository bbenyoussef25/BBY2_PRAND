#!/bin/bash
# run_bg.sh BATCH [options]: run a batch in the background, keep running after the terminal is closed,
# keep the computer awake (where systemd-inhibit is available), and log to results/BATCH.log
#   ./run_bg.sh wounds          then follow it with:   tail -f results/wounds.log
cd "$(dirname "$0")"; mkdir -p results
b=$1; shift
if command -v systemd-inhibit >/dev/null 2>&1 && systemd-inhibit --what=idle:sleep true >/dev/null 2>&1; then
  nohup systemd-inhibit --what=idle:sleep --why="Paper 4 runs" ./p4kit.py "$b" "$@" > results/$b.log 2>&1 &
else
  nohup ./p4kit.py "$b" "$@" > results/$b.log 2>&1 &
fi
echo "started '$b' in the background (process $!). Follow it with:  tail -f results/$b.log"
echo "You can close this terminal; check later with:  ./p4kit.py status"
