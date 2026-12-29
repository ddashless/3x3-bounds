mkdir -p l0 l1 l2 l3
for i in 0 1 2 3 4 5 6 7; do [ -s ../leftovers/f$i.bin ] && cp ../leftovers/f$i.bin l0/c00$i.bin; done
RLO=9 RHI=11 ./solv5 l0 0 1 l1 6000; for f in l1/*.end; do cp $f ${f%.end}.bin; done
RLO=12 RHI=13 ./solv5 l1 0 1 l2 6000; for f in l2/*.end; do cp $f ${f%.end}.bin; done
RLO=14 RHI=15 ./solv5 l2 0 1 l3 6000
