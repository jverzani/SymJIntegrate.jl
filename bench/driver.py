# python3 -I bench/driver.py PICKS SHARD NSHARDS OUT: runs bench/worker.jl over its shard
# of PICKS (file<TAB>id lines), restarting the worker if a call overruns its limit by more
# than a grace period. Resumable: problems already in OUT are skipped. The configurations
# are the worker's (ENV BENCH_CONFIGS, default "OSR,RISCH"); a problem is done when each
# has its line.
import subprocess, sys, select, time, os
picks, shard, nsh, out = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
here = os.path.dirname(os.path.abspath(__file__))
limit = float(os.environ.get('BENCH_LIMIT', '30'))
configs = os.environ.get('BENCH_CONFIGS', 'OSR,RISCH').split(',')
grace = 2 * limit + 60          # one call, a possible rerun, and the answer check
todo = [l.rstrip('\n') for i, l in enumerate(open(picks)) if i % nsh == shard]
seen = {}
if os.path.exists(out):
    for l in open(out):
        a = l.split('\t')
        if len(a) > 2 and a[0] in configs: seen.setdefault(a[1] + '\t' + a[2], set()).add(a[0])
todo = [p for p in todo if seen.get(p, set()) != set(configs)]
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
    got = set(); t0 = time.time()
    while got != set(configs):
        l = readline(p, grace)
        if l is None or l == '':
            f, i = item.split('\t')
            for c in configs:
                if c not in got:
                    out_file.write(f'{c}\t{f}\t{i}\ttimeout\t{time.time()-t0:.3f}\t0\t-1\tkilled\tnone\n')
            out_file.flush()
            p.kill(); p.wait(); p = start(); break
        tag = l.split('\t', 1)[0]
        if tag in configs:
            got.add(tag); out_file.write(l); out_file.flush()
p.stdin.close(); p.wait()
