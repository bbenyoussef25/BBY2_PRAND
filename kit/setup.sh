#!/bin/bash
# setup.sh: install the compilers and MPI (Ubuntu), make the scripts executable, report the machine.
set -e
cd "$(dirname "$0")"
echo "== installing gfortran, gcc, Open MPI and numpy (asks for your password once)"
sudo apt-get update -q
sudo apt-get install -y -q build-essential gfortran openmpi-bin libopenmpi-dev python3 python3-numpy
chmod +x p4kit.py run_bg.sh build.sh build_wound.sh
echo
echo "== this machine"
lscpu | grep -E "Model name|^CPU\(s\)|Thread|Core\(s\)" || true
free -g | head -2
if grep -qi microsoft /proc/version; then
  echo
  echo "NOTE: this is Ubuntu inside Windows (WSL). By default WSL may use only half of the computer's memory."
  echo "      The wound and equivalence batches fit in that; the 'large' run at 800^3 needs about 13 GB free."
  echo "      Keep Windows from sleeping while batches run (Settings > System > Power & battery)."
fi
echo
echo "Setup finished. Next:  ./p4kit.py check"
