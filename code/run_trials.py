"""Run the tile predicate on SHA-256 generated inputs.

python3 run_trials.py KEY T0 T1 L B SIGMA KMAX ANUM ADEN OUT.csv
Trials t = T0, ..., T1-1 are fed to ./tiles; one CSV row per trial.
"""
import os
import subprocess
import sys
import time

from bits import trial_bytes

key = sys.argv[1].encode()
t0, t1 = int(sys.argv[2]), int(sys.argv[3])
L, B, SIG, KMAX, AN, AD = (int(x) for x in sys.argv[4:10])
outp = sys.argv[10]
exe = os.path.join(os.path.dirname(os.path.abspath(__file__)), "tiles")
proc = subprocess.Popen([exe, str(L), str(B), str(SIG), str(KMAX), str(AN), str(AD), str(t1 - t0)],
                        stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=False)
new = not os.path.exists(outp)
with open(outp, "a") as fh:
    if new:
        fh.write("key,trial,L,B,sigma,kmax,alpha,good,long,crossS,crossT,ncenters,sum_h,min_h,ncapped,seconds\n")
    for t in range(t0, t1):
        st = time.time()
        proc.stdin.write(trial_bytes(key, t, L))
        proc.stdin.flush()
        line = proc.stdout.readline().decode().split()
        fh.write("%s,%d,%d,%d,%d,%d,%d/%d,%s,%.2f\n" % (key.decode(), t, L, B, SIG, KMAX, AN, AD,
                                                       ",".join(line), time.time() - st))
        fh.flush()
proc.stdin.close()
proc.wait()
