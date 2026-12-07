#!/bin/sh
# electric-flux-sector energies, L = 3, one at a time (RAM rule)
for n in 000 100 110 111 200; do
  ./gfmc c432_f$n.txt 4000 0.01 10 1 1 0.3 600 3$n e432_f$n.out && echo "done $n" >> flux3.log
done
