#!/usr/bin/env python3
"""Paper 4 laptop kit: runs the remaining experiments of Paper 4 on one workstation.

  ./p4kit.py check            # 5-10 min: the build reproduces the Paper 1 / Paper 4 reference runs
  ./p4kit.py wounds           # Section 7.2: 1-3 mm wounds, 1 cm x 1 cm x 1 mm block, 30 runs (longest batch)
  ./p4kit.py equiv            # Section 5: equivalence across process counts at 512^3 and 200x200x100
  ./p4kit.py perf             # Section 6: timings (run with nothing else running)
  ./p4kit.py large [--size N] # Section 6: one growth run far beyond the MLCG period (default 800^3)
  ./p4kit.py status           # how far each batch has got
  ./p4kit.py collect          # summary tables + one zip file to send back

Options for the batches: --slots N (processes at a time, default 6 = performance cores),
--mem GB (memory budget, default 80 % of the available memory), --smoke (tiny sizes, to test the kit).
Finished runs are skipped, so an interrupted batch is resumed by running the same command again.
"""
import argparse, os, sys, subprocess, time, shutil, glob, gzip, re, json, platform, datetime, zipfile
K = os.path.dirname(os.path.abspath(__file__))

# ----------------------------------------------------------------------------------------------
def mem_available_gb():
    try:
        for l in open('/proc/meminfo'):
            if l.startswith('MemAvailable:'): return int(l.split()[1]) / 1048576
    except OSError: pass
    return 8.0

def is_wsl():
    try: return 'microsoft' in open('/proc/version').read().lower()
    except OSError: return False

def sweep_env():
    env = {}
    for l in open(f'{K}/inputs/sweep.env'):
        l = l.split('#')[0].strip()
        if '=' in l:
            k, v = l.split('=', 1); env[k.strip()] = v.strip()
    return env

def wound_cell3d(radius, template=None):
    s = open(template or f'{K}/inputs/cell3d_wound_template.data').read()
    s = re.sub(r'^40\t\t! cir', f'{radius}\t\t! cir', s, flags=re.M)
    s = re.sub(r'^25\t\t! end_height', '999\t\t! end_height', s, flags=re.M)
    s = re.sub(r'^0\.99999\t\t! conf', '2.0\t\t! conf', s, flags=re.M)
    return s

def growth_cell3d(ncells):
    s = open(f'{K}/inputs/cell3d.data').read()
    s2 = re.sub(r'^210\t', f'{ncells}\t', s, flags=re.M)
    assert s2 != s, 'ncells line not found'
    return s2

def build(kind, nx, ny, nz, dti=6):
    if kind == 'growth':
        b = f'{K}/bin/ca_{nx}x{ny}x{nz}'
        cmd = [f'{K}/build.sh', str(nx), str(ny), str(nz)]
    else:
        b = f'{K}/bin/wca_{nx}x{ny}x{nz}_dt{dti}'
        cmd = [f'{K}/build_wound.sh', str(nx), str(ny), str(nz), str(dti)]
    if not os.path.exists(f'{b}/product'):
        print('building', os.path.basename(b), flush=True)
        subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL)
    return f'{b}/product'

# ----------------------------------------------------------------------------------------------
class Job:
    def __init__(self, name, d, P, exe, env=None, files=None, mem=0.5, prio=0, bind='none', kind='wound'):
        self.name, self.d, self.P, self.exe = name, d, P, exe
        self.env, self.files, self.mem, self.prio, self.bind, self.kind = env or {}, files or {}, mem, prio, bind, kind
    def done(self): return os.path.exists(f'{self.d}/DONE')
    def ok(self):
        out = open(f'{self.d}/stdout.txt', errors='replace').read() if os.path.exists(f'{self.d}/stdout.txt') else ''
        if self.kind == 'wound': return 'Time steps' in out and os.path.exists(f'{self.d}/front.dat') and os.path.getsize(f'{self.d}/front.dat') > 0
        return os.path.exists(f'{self.d}/run_summary.dat')
    def start(self):
        if os.path.exists(self.d): shutil.rmtree(self.d)
        os.makedirs(self.d)
        for f, c in self.files.items(): open(f'{self.d}/{f}', 'w').write(c)
        env = dict(os.environ); env.update({k: str(v) for k, v in self.env.items()})
        env.setdefault('OMPI_MCA_btl_vader_single_copy_mechanism', 'none')
        cmd = ['mpirun', '--oversubscribe', '--bind-to', self.bind, '-np', str(self.P), self.exe]
        if os.geteuid() == 0: cmd[1:1] = ['--allow-run-as-root']
        json.dump({'P': self.P, 'exe': self.exe, 'env': self.env, 'start': time.time()}, open(f'{self.d}/job.json', 'w'))
        self.t0 = time.time()
        self.proc = subprocess.Popen(cmd, cwd=self.d, env=env, stdout=open(f'{self.d}/stdout.txt', 'w'), stderr=subprocess.STDOUT)

def run_queue(jobs, slots, mem, log, exclusive=False):
    """Run jobs, keeping the total ranks <= slots and the total memory <= mem GB. exclusive: one at a time."""
    todo = sorted([j for j in jobs if not j.done()], key=lambda j: -j.prio)
    ndone0 = len(jobs) - len(todo); running = []; failed = []
    L = open(log, 'a')
    def say(s):
        line = f'{datetime.datetime.now():%Y-%m-%d %H:%M:%S}  {s}'
        print(line, flush=True); L.write(line + '\n'); L.flush()
    say(f'{len(jobs)} runs, {ndone0} already done, {len(todo)} to go (slots {slots}, memory {mem:.0f} GB)')
    t_start = time.time()
    while todo or running:
        for j in running[:]:
            if j.proc.poll() is not None:
                running.remove(j); dt = time.time() - j.t0
                if j.proc.returncode == 0 and j.ok():
                    open(f'{j.d}/DONE', 'w').write(f'{dt:.1f}\n')
                    say(f'done   {j.name}  ({dt / 60:.1f} min)')
                else:
                    failed.append(j); say(f'FAILED {j.name}  (see {j.d}/stdout.txt)')
        used_slots = sum(j.P for j in running); used_mem = sum(j.mem for j in running)
        for j in todo[:]:
            if exclusive and running: break
            if (used_slots + j.P <= slots or not running) and (used_mem + j.mem <= mem or not running):
                if j.mem > mem: say(f'note: {j.name} needs {j.mem:.1f} GB, more than the budget; running it alone')
                j.start(); running.append(j); todo.remove(j)
                used_slots += j.P; used_mem += j.mem
                say(f'start  {j.name}  (P = {j.P})')
                if exclusive: break
        time.sleep(2)
    n_ok = sum(j.done() for j in jobs)
    say(f'finished: {n_ok}/{len(jobs)} runs complete, {len(failed)} failed, {(time.time() - t_start) / 3600:.2f} h')
    return failed

# ----------------------------------------------------------------------------------------------
def jobs_check(R, smoke):
    jobs = []
    ref_data = f'{K}/reference/cell3d_check_A_R50.data'
    for P in (1, 4, 10):
        exe = build('wound', 200, 200, 100 // P)
        env = sweep_env(); env.update(CA_OUT=0, CA_MAXDAYS=15, CA_STREAM=1, CA_SPEED=60, CA_TP_H=2)
        jobs.append(Job(f'wound_check_P{P}', f'{R}/wound_P{P}', P, exe, env, {'cell3d.data': open(ref_data).read()}, mem=0.2))
    exe = build('growth', 64, 64, 64)
    for k in (0, 1, 2):
        jobs.append(Job(f'growth64_mrg_rep{k}', f'{R}/growth64_rep{k}', 1, exe, {},
                        {'cell3d.data': growth_cell3d(262), 'rng.data': f'mrg\n123\n{k}\n6500000\n'}, mem=0.1, kind='growth'))
    return jobs

def report_check(R):
    import numpy as np
    ref = np.loadtxt(gzip.open(f'{K}/reference/front_check_A_R50_200x200x100_s1.dat.gz'))[:, :11]
    def tq(a):
        t, f = a[:, 1], a[:, 4]
        return [t[np.argmax(f >= l)] if f.max() >= l else float('nan') for l in (.5, .9, .99, .999)]
    lines = []
    for P in (1, 4, 10):
        a = np.loadtxt(f'{R}/wound_P{P}/front.dat')[:, :11]
        out = open(f'{R}/wound_P{P}/stdout.txt').read()
        cons = 'conserved' if '(conserved)' in out else 'NOT conserved'
        tag = ('IDENTICAL to the Paper 1 reference' if a.shape == ref.shape and (a == ref).all() else 'DIFFERS from the reference') if P == 1 else ''
        lines.append(f'wound P = {P:2d}: t50 t90 t99 t99.9 = ' + ' '.join(f'{v:.3f}' for v in tq(a)) + f'  cells {cons}  {tag}')
    lines.append('wound reference: t50 t90 t99 t99.9 = ' + ' '.join(f'{v:.3f}' for v in tq(ref)))
    expect = {0: 8.7417, 1: 8.6917, 2: 8.7667}
    for k, e in expect.items():
        d = float(open(f'{R}/growth64_rep{k}/run_summary.dat').read().split()[7])
        lines.append(f'growth 64^3 MRG32k3a rep {k}: confluence {d:.4f} days (reference {e:.4f}) {"IDENTICAL" if abs(d - e) < 1e-4 else "DIFFERS"}')
    txt = '\n'.join(lines); print(txt); open(f'{R}/check_report.txt', 'w').write(txt + '\n')

def jobs_wounds(R, smoke):
    if smoke: nx, ny, nz, radii, maxdays = 10, 100, 100, (20, 30), 5
    else:     nx, ny, nz, radii, maxdays = 100, 1000, 1000, (100, 150, 200, 250, 300), 120
    exe = build('wound', nx, ny, nz)
    mem = 21e-9 * nx * ny * nz + 0.1
    jobs = []
    for c, (S, tp, w) in {'A': (60, 2, 1.0), 'B': (20, 1, 3.2)}.items():
        for Rr in radii:
            for k in (1, 2, 3):
                env = sweep_env(); env.update(CA_OUT=0, CA_SPEED=S, CA_TP_H=tp, CA_RNG='philox', CA_STREAM=k,
                                              CA_STOPFILL=0.9999, CA_MAXDAYS=maxdays, CA_WAXIS='x')
                jobs.append(Job(f'{c}_R{Rr}_s{k}', f'{R}/{c}_R{Rr}/s{k}', 1, exe, env, {'cell3d.data': wound_cell3d(Rr)},
                                mem=mem, prio=w * Rr))
    return jobs

EQ_CFG = {'cylz': {'CA_WAXIS': 'z'}, 'slabx': {'CA_WAXIS': 'x', 'CA_WOUND': 'slab'},
          'move06': {'CA_WAXIS': 'z', 'CA_ADH': 'move', 'CA_ADHQ': 0.6}}

def jobs_equiv(R, smoke, wound_only=False):
    jobs = []
    # growth code: 0.1 % seeding to confluence, Philox, P = 1, 2, 4, 8, 10 replicates
    N, reps = (64, 3) if smoke else (512, 10)
    ncells = round(0.001 * N ** 3)
    for P in (() if wound_only else (1, 2, 4, 8)):
        exe = build('growth', N, N, N // P)
        for k in range(reps):
            jobs.append(Job(f'growth{N}_P{P}_rep{k}', f'{R}/growth{N}/P{P}/rep{k}', P, exe, {},
                            {'cell3d.data': growth_cell3d(ncells), 'rng.data': f'philox\n123\n{k}\n6500000\n'},
                            mem=24.2e-9 * N ** 3 + 0.1 * P, prio=P, kind='growth'))
    # wound code: 200 x 200 x 100, cylinder radius 50 (case A of the Paper 1 check run), split update, P = 1, 2, 4, 10
    nx, ny, nz, rad, reps, Ps = (40, 40, 40, 10, 3, (1, 2, 4, 8)) if smoke else (200, 200, 100, 50, 20, (1, 2, 4, 10))
    for c, extra in EQ_CFG.items():
        for P in Ps:
            exe = build('wound', nx, ny, nz // P)
            for k in range(1, reps + 1):
                env = sweep_env(); env.update(CA_OUT=0, CA_SPEED=60, CA_TP_H=2, CA_RNG='philox', CA_STREAM=k,
                                              CA_STOPFILL=0.9999, CA_MAXDAYS=15); env.update(extra)
                jobs.append(Job(f'wound{nx}_{c}_P{P}_s{k}', f'{R}/wound{nx}/{c}/P{P}/s{k}', P, exe, env,
                                {'cell3d.data': wound_cell3d(rad)}, mem=0.2, prio=P))
    return jobs

def jobs_perf(R, smoke):
    jobs = []
    nx, ny, nz, rad, steps = (10, 100, 100, 30, 50) if smoke else (100, 1000, 1000, 300, 600)
    base = sweep_env(); base.update(CA_OUT=0, CA_SPEED=60, CA_TP_H=2, CA_RNG='philox', CA_STREAM=1, CA_WAXIS='x', CA_MAXSTEPS=steps)
    for P in (1, 2, 4, 5, 8):
        exe = build('wound', nx, ny, nz // P)
        for mode in (('alt', 'split') if P > 1 else ('split',)):
            env = dict(base); env['CA_XMODE'] = mode
            jobs.append(Job(f'wound_{mode}_P{P}', f'{R}/wound_scaling/{mode}_P{P}', P, exe, env, {'cell3d.data': wound_cell3d(rad)},
                            mem=21e-9 * nx * ny * nz + 0.1, prio=-P, bind='core:overload-allowed'))
    N, gsteps = (64, 50) if smoke else (512, 300)
    for P in (1, 2, 4, 8):
        exe = build('growth', N, N, N // P)
        jobs.append(Job(f'growth{N}_P{P}', f'{R}/growth_scaling/P{P}', P, exe, {'CA_MAXSTEPS': gsteps},
                        {'cell3d.data': growth_cell3d(round(0.001 * N ** 3)), 'rng.data': 'philox\n123\n0\n6500000\n'},
                        mem=24.2e-9 * N ** 3 + 0.1 * P, prio=-10 - P, bind='core:overload-allowed', kind='growth'))
    return jobs

def jobs_farm(R, smoke):
    """Ensemble throughput: five serial wound runs at the same time (compare with one P = 5 MPI run)."""
    nx, ny, nz, rad, steps = (10, 100, 100, 30, 50) if smoke else (100, 1000, 1000, 300, 600)
    exe = build('wound', nx, ny, nz)
    jobs = []
    for k in range(1, 6):
        env = sweep_env(); env.update(CA_OUT=0, CA_SPEED=60, CA_TP_H=2, CA_RNG='philox', CA_STREAM=k, CA_WAXIS='x', CA_MAXSTEPS=steps)
        jobs.append(Job(f'farm_s{k}', f'{R}/task_farm/s{k}', 1, exe, env, {'cell3d.data': wound_cell3d(rad)}, mem=21e-9 * nx * ny * nz + 0.1))
    return jobs

def jobs_large(R, smoke, size):
    N = 96 if smoke else size
    need = 24.2e-9 * N ** 3 + 0.3
    avail = mem_available_gb()
    if need > 0.92 * avail:
        sys.exit(f'{N}^3 needs about {need:.1f} GB of memory but only {avail:.1f} GB is available. '
                 f'Close other programs or use a smaller --size (800 needs about 12.5 GB).')
    exe = build('growth', N, N, N)
    return [Job(f'growth{N}_P1', f'{R}/growth{N}', 1, exe, {},
                {'cell3d.data': growth_cell3d(round(0.001 * N ** 3)), 'rng.data': 'philox\n123\n0\n6500000\n'},
                mem=need, kind='growth', bind='core:overload-allowed')]

# ----------------------------------------------------------------------------------------------
def machine_info(R):
    os.makedirs(R, exist_ok=True)
    f = f'{R}/machine.txt'
    if os.path.exists(f): return
    out = [f'date: {datetime.datetime.now()}', f'host: {platform.node()}', f'WSL: {is_wsl()}',
           f'MemAvailable GB: {mem_available_gb():.1f}']
    for c in (['lscpu'], ['free', '-g'], ['gfortran', '--version'], ['mpirun', '--version'], ['uname', '-a']):
        try: out.append('$ ' + ' '.join(c) + '\n' + subprocess.run(c, capture_output=True, text=True).stdout)
        except OSError: pass
    open(f, 'w').write('\n'.join(out))

def status(root):
    for b in ('check', 'wounds', 'equiv', 'perf', 'farm', 'large'):
        d = f'{root}/{b}'
        if not os.path.isdir(d): continue
        n_done = len(glob.glob(f'{d}/**/DONE', recursive=True))
        n_all = len(glob.glob(f'{d}/**/job.json', recursive=True))
        print(f'{b:7s}: {n_done} runs finished, {n_all - n_done} started but not finished')

def collect(root, smoke):
    import numpy as np
    S = f'{root}/summary'; os.makedirs(S, exist_ok=True)
    def front_times(f, levels=(.5, .9, .99, .999, .9999)):
        a = np.loadtxt(f); t, fr = a[:, 1], a[:, 4]
        return [t[np.argmax(fr >= l)] if fr.max() >= l else float('nan') for l in levels]
    def wall(d):
        m = re.search(r'Wall, exchange, barrier wait \(s, max over ranks\):\s+([\d.]+)\s+([\d.]+)\s+([\d.]+)', open(f'{d}/stdout.txt').read())
        return [float(x) for x in m.groups()] if m else [float('nan')] * 3
    rows = []
    for f in sorted(glob.glob(f'{root}/wounds/*/s*/front.dat')):
        d = os.path.dirname(f)
        if not os.path.exists(f'{d}/DONE'): continue
        case, rr = os.path.basename(os.path.dirname(d)).split('_R')
        steps = re.search(r'Time steps:\s+(\d+)', open(f'{d}/stdout.txt').read())
        rows.append([case, int(rr), os.path.basename(d)[1:]] + front_times(f) + [int(steps.group(1)) if steps else -1] + wall(d)[:1])
    if rows:
        with open(f'{S}/wounds_mm.csv', 'w') as w:
            w.write('case,radius_sites,stream,t50_d,t90_d,t99_d,t99.9_d,t99.99_d,steps,wall_s\n')
            for r in rows: w.write(','.join(str(x) for x in r) + '\n')
    rows = []
    for f in sorted(glob.glob(f'{root}/equiv/growth*/P*/rep*/run_summary.dat')):
        s = open(f).read().split(); d = os.path.dirname(f)
        P = int(d.split('/P')[-1].split('/')[0])
        rows.append([P, s[1], s[7], s[6], s[8], s[13]])
    if rows:
        with open(f'{S}/equiv_growth.csv', 'w') as w:
            w.write('P,rep,T_conf_days,steps,final_coverage,R\n')
            for r in rows: w.write(','.join(str(x) for x in r) + '\n')
    rows = []
    for f in sorted(glob.glob(f'{root}/equiv/wound*/*/P*/s*/front.dat')):
        d = os.path.dirname(f)
        if not os.path.exists(f'{d}/DONE'): continue
        parts = d.split('/')
        out = open(f'{d}/stdout.txt').read()
        rows.append([parts[-3], parts[-2][1:], parts[-1][1:]] + front_times(f)[:4] + ['(conserved)' in out])
    if rows:
        with open(f'{S}/equiv_wound.csv', 'w') as w:
            w.write('config,P,stream,t50_d,t90_d,t99_d,t99.9_d,conserved\n')
            for r in rows: w.write(','.join(str(x) for x in r) + '\n')
    rows = []
    for d in sorted(glob.glob(f'{root}/perf/wound_scaling/*')) + sorted(glob.glob(f'{root}/farm/task_farm/*')):
        if os.path.exists(f'{d}/DONE'): rows.append([d.replace(root + '/', '')] + wall(d) + [open(f'{d}/DONE').read().strip()])
    if rows:
        with open(f'{S}/perf_wound.csv', 'w') as w:
            w.write('run,wall_s,exchange_s,barrier_wait_s,elapsed_s\n')
            for r in rows: w.write(','.join(str(x) for x in r) + '\n')
    rows = []
    for d in sorted(glob.glob(f'{root}/perf/growth_scaling/P*')) + sorted(glob.glob(f'{root}/large/growth*')):
        if os.path.exists(f'{d}/timing.dat'):
            rows.append([d.replace(root + '/', '')] + open(f'{d}/timing.dat').read().split() + [open(f'{d}/DONE').read().strip() if os.path.exists(f'{d}/DONE') else ''])
    if rows:
        with open(f'{S}/perf_growth.csv', 'w') as w:
            w.write('run,arm,rep,P,nx,ny,nz,steps,wall_max,exch_max,wait_max,wall_mean,exch_mean,wait_mean,elapsed_s\n')
            for r in rows: w.write(','.join(str(x) for x in r) + '\n')
    for f in glob.glob(f'{root}/large/growth*/run_summary.dat'): shutil.copy(f, f'{S}/large_run_summary.dat')
    if os.path.exists(f'{root}/check/check_report.txt'): shutil.copy(f'{root}/check/check_report.txt', S)
    # zip: everything except the large per-step growth files
    z = f'{K}/P4_results_{"smoke_" if smoke else ""}{platform.node()}_{datetime.datetime.now():%Y%m%d_%H%M}.zip'
    with zipfile.ZipFile(z, 'w', zipfile.ZIP_DEFLATED) as Z:
        for f in glob.glob(f'{root}/**', recursive=True):
            if os.path.isfile(f) and os.path.getsize(f) < 50e6:
                Z.write(f, os.path.relpath(f, K))
    print(f'summary tables in {S}\nsend this file: {z}  ({os.path.getsize(z) / 1e6:.1f} MB)')

# ----------------------------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('batch', choices=['check', 'wounds', 'equiv', 'perf', 'large', 'status', 'collect'])
    ap.add_argument('--slots', type=int, default=6)
    ap.add_argument('--mem', type=float, default=None)
    ap.add_argument('--size', type=int, default=800)
    ap.add_argument('--smoke', action='store_true')
    ap.add_argument('--wound-only', action='store_true', help='equiv: skip the 512^3 growth runs')
    a = ap.parse_args()
    root = f'{K}/results_smoke' if a.smoke else f'{K}/results'
    if a.batch == 'status': return status(root)
    if a.batch == 'collect': return collect(root, a.smoke)
    if shutil.which('mpirun') is None or shutil.which('mpif90') is None:
        sys.exit('mpirun/mpif90 not found: run ./setup.sh first')
    machine_info(root)
    mem = a.mem or 0.8 * mem_available_gb()
    R = f'{root}/{a.batch}'; os.makedirs(R, exist_ok=True); log = f'{R}/queue.log'
    lock = f'{R}/RUNNING.pid'                  # refuse to start the same batch twice
    if os.path.exists(lock):
        try:
            pid = int(open(lock).read()); os.kill(pid, 0)
            sys.exit(f"'{a.batch}' is already running (process {pid}). Check it with ./p4kit.py status; "
                     f"to stop it: pkill -f p4kit.py; pkill -f product")
        except (ValueError, ProcessLookupError, PermissionError):
            pass                               # stale lock from a run that ended or was stopped
    open(lock, 'w').write(str(os.getpid()))
    import atexit; atexit.register(lambda: os.path.exists(lock) and os.remove(lock))
    if a.batch == 'check':
        run_queue(jobs_check(R, a.smoke), a.slots, mem, log); report_check(R)
    elif a.batch == 'wounds':
        run_queue(jobs_wounds(R, a.smoke), a.slots, mem, log)
    elif a.batch == 'equiv':
        run_queue(jobs_equiv(R, a.smoke, a.wound_only), a.slots, mem, log)
    elif a.batch == 'perf':
        print('Timing runs: one at a time, please leave the computer otherwise idle.')
        run_queue(jobs_perf(R, a.smoke), a.slots, mem, log, exclusive=True)
        RF = f'{root}/farm'; os.makedirs(RF, exist_ok=True)
        run_queue(jobs_farm(RF, a.smoke), 5, mem, f'{RF}/queue.log')
    elif a.batch == 'large':
        run_queue(jobs_large(R, a.smoke, a.size), a.slots, 1e9, log)
    print(f'\nNext: ./p4kit.py status   or   ./p4kit.py collect')

if __name__ == '__main__':
    main()
