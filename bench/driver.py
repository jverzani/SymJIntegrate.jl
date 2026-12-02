# python3 -I bench/driver.py PICKS SHARD NSHARDS OUT: runs bench/worker.jl over its shard
# of PICKS (file<TAB>id lines), restarting the worker if a backend overruns its limit by
# more than a grace period. Resumable: problems already in OUT are skipped.
import subprocess, sys, select, time, os
picks, shard, nsh, out = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
here = os.path.dirname(os.path.abspath(__file__))
limit = float(os.environ.get('BENCH_LIMIT', '30'))
grace = 2 * limit + 60          # one call, a possible rerun, and the answer check
todo = [l.rstrip('\n') for i, l in enumerate(open(picks)) if i % nsh == shard]
done = set()
if os.path.exists(out):
    for l in open(out):
        a = l.split('\t')
        if a[0] == 'RISCH': done.add(a[1] + '\t' + a[2])
todo = [p for p in todo if p not in done]
out_file = open(out, 'a')
def start():
    p = subprocess.Popen(['julia', '--heap-size-hint=4G', '--project=' + os.path.dirname(here),
                          os.path.join(here, 'worker.jl')],
                         stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True, bufsize=1)
    while True:
        l = p.stdout.readline()
        if not l: raise SystemExit('worker died at start')
        if l.startswith('READY'): return p
def readline(p, timeout):
    r, _, _ = select.select([p.stdout], [], [], timeout)
    return p.stdout.readline() if r else None
p = start()
for item in todo:
    p.stdin.write(item + '\n'); p.stdin.flush()
    got_osr = False; t0 = time.time()
    while True:
        l = readline(p, grace)
        if l is None or l == '':
            f, i = item.split('\t')
            if not got_osr: out_file.write(f'OSR\t{f}\t{i}\ttimeout\t{time.time()-t0:.3f}\t0\t-1\tkilled\n')
            out_file.write(f'RISCH\t{f}\t{i}\ttimeout\t{limit}\t0\t-1\tkilled\n'); out_file.flush()
            p.kill(); p.wait(); p = start(); break
        if l.startswith('OSR'): got_osr = True; out_file.write(l); out_file.flush()
        elif l.startswith('RISCH'): out_file.write(l); out_file.flush(); break
p.stdin.close(); p.wait()
