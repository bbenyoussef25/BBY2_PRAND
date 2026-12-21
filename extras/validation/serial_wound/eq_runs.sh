#!/bin/bash
# CA-level equivalence: 100 replicates per generator, small cylinder wound
cd "$(dirname "$0")"; N=$PWD/../../../serial/product   # build first: (cd serial && make product)
for k in $(seq 1 100); do
  for g in mlcg mrg philox; do
    f=eq/$g/$k; [ -s $f/res.txt ] && continue
    ./one.sh $N $f CA_RNG=$g CA_STREAM=$k CA_SEED=$((1 + k*20000003)) > /tmp/eq_${g}_$k.txt && mkdir -p $f && mv /tmp/eq_${g}_$k.txt $f/res.txt
  done
done
echo done > eq/done.flag
