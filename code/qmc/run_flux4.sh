#!/bin/sh
for n in 000 100 110 200; do
  ./gfmc c1024_f$n.txt 4000 0.01 10 1 1 0.3 600 4$n e1024_f$n.out && echo "done $n" >> flux4.log
done
