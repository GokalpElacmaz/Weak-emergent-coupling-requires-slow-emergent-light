#!/bin/sh
# referee-revision batch, strictly sequential
for n in 000 200; do ./gfmc c432_f$n.txt 1000 0.01 10 1 1 0.3 600 5$n w432_f$n.out && echo "done W1000 $n" >> rev.log; done
for n in 000 100 110 200; do ./gfmc c2000_f$n.txt 4000 0.01 10 1 1 0.3 600 6$n e2000_f$n.out && echo "done L5 $n" >> rev.log; done
