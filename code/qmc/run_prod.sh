#!/bin/sh
# production GFMC runs, one at a time (RAM rule)
for L in 2 3 4; do
  N=$((16*L*L*L))
  /usr/bin/time -l ./gfmc c$N.txt 2000 0.01 15 8 10 0.3 40 $L g$N.out 2> g$N.time
  echo "done L=$L N=$N" >> prod.log
done
