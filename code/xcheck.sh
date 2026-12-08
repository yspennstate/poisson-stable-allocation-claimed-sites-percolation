#!/bin/sh
# Compare tiles.c (dump mode) with tiles_ref.py on small rectangles.
# usage: sh xcheck.sh L B SIGMA KMAX ANUM ADEN NTRIALS [KEY [T0]]
# Trials T0, ..., T0+NTRIALS-1 of the SHA-256 key KEY (default: key xcheck, T0 = 0).
# The first output line records the parameters, so that every run can be regenerated.
L=$1; B=$2; S=$3; K=$4; AN=$5; AD=$6; N=$7; KEY=${8:-xcheck}; T0=${9:-0}
cd "$(dirname "$0")"; mkdir -p ../scratch
echo "# key=$KEY L=$L B=$B sigma=$S kmax=$K alpha=$AN/$AD trials $T0..$((T0+N-1)); R line = good long crossS crossT"
fail=0
t=$T0
while [ $t -lt $((T0+N)) ]; do
  python3 -c "import sys; from bits import trial_bytes; sys.stdout.buffer.write(trial_bytes(b'$KEY', $t, $L))" \
    | ./tiles $L $B $S $K $AN $AD 1 dump | sed "s/^H 0 /H $t /" > ../scratch/c_out.txt
  python3 tiles_ref.py $KEY $t $L $B $S $K $AN $AD > ../scratch/p_out.txt
  # C prints the result line as "good long cS cT ...": convert to the reference format
  grep '^H' ../scratch/c_out.txt > ../scratch/c_h.txt
  grep -v '^H' ../scratch/c_out.txt | awk '{print "R",$1,$2,$3,$4}' >> ../scratch/c_h.txt
  if cmp -s ../scratch/c_h.txt ../scratch/p_out.txt; then echo "trial $t: identical ($(grep -c '^H' ../scratch/p_out.txt) centers; $(tail -1 ../scratch/p_out.txt))"; else echo "trial $t: DIFFERENT"; fail=1; fi
  t=$((t+1))
done
exit $fail
