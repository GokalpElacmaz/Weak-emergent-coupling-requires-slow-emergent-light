#!/bin/sh
# second production batch, strictly sequential (RAM rule); args: input nwalk dtau tproj tfw nlag dlag ncycles seed out
./gfmc c1024.txt 2000 0.01 15 8 10 0.3 150 11 g1024L.out   && echo "done 1024 long" >> prod2.log
./gfmc c1024.txt 2000 0.01 15 12 10 0.3 100 12 g1024F.out  && echo "done 1024 tfw12" >> prod2.log
/usr/bin/time -l ./gfmc c2000.txt 2000 0.01 15 10 10 0.3 120 13 g2000.out 2> g2000.time && echo "done 2000" >> prod2.log
/usr/bin/time -l ./gfmc c3456.txt 2000 0.01 15 10 10 0.3 100 14 g3456.out 2> g3456.time && echo "done 3456" >> prod2.log
