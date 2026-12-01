"""Finite-difference check of the wannierisation gradient, including the
energy-spread term of dually localised WFs (dlwf_gamma).

Usage:
    W90X=/path/to/wannier90.x [MPIEXEC=mpirun NP=2] [STEPS="1e-4 5e-5 2.5e-5"] \
        [FD_TOL=1e-6] python3 dlwf_fd_check.py <srcdir> <seedname> <workdir> <gamma> [seed]

Exit status: 0 if the extrapolated relative error is below FD_TOL, 1 if not,
77 (skipped) if numpy is not available. Run by ctest as testw90_dlwf_gradient.

<srcdir> holds <seedname>.{win,amn,eig,mmn} (uncompressed). The projections
are rotated by a random unitary matrix at each k-point (random initial
gauge); wannier90 is then run for one iteration with iprint = 3 and several
small trial steps a. The one-sided differences (Omega(a) - Omega(0))/a,
Richardson-extrapolated to a -> 0, are compared with the analytic slope along
the search direction printed by wannier90 ("Slope along search direction").
With a correct gradient the extrapolated relative error falls as a^2 (about
1e-8 for testw90_dlwf_gradient, GaAs at gamma = 0.9, and 2e-8 for silicon
(testw90_example03) at gamma = 0.47714, with the default steps).
"""
import sys, os, re, subprocess
try:
    import numpy as np
except ImportError:
    print('numpy not available: skipping')
    sys.exit(77)

src, seedname, work, gam = sys.argv[1], sys.argv[2], sys.argv[3], float(sys.argv[4])
seed = int(sys.argv[5]) if len(sys.argv) > 5 else 1
exe = os.environ.get('W90X')
np_ = os.environ.get('NP', '1')
mpiexec = os.environ.get('MPIEXEC', '')
tol = float(os.environ.get('FD_TOL', '1e-6'))
rng = np.random.default_rng(seed)
os.makedirs(work, exist_ok=True)

# random-gauge amn
with open(os.path.join(src, seedname + '.amn')) as f:
    head = [f.readline(), f.readline()]
    nb, nk, nw = map(int, head[1].split())
    data = np.loadtxt(f)
A = np.zeros((nk, nb, nw), complex)
for row in data:
    m, n, k = int(row[0]) - 1, int(row[1]) - 1, int(row[2]) - 1
    A[k, m, n] = row[3] + 1j * row[4]
for k in range(nk):
    z = rng.normal(size=(nw, nw)) + 1j * rng.normal(size=(nw, nw))
    q, r = np.linalg.qr(z)
    A[k] = A[k] @ (q * (np.diag(r) / abs(np.diag(r))))
with open(os.path.join(work, seedname + '.amn'), 'w') as f:
    f.write(head[0]); f.write(head[1])
    for k in range(nk):
        for n in range(nw):
            for m in range(nb):
                f.write('%5d%5d%5d %22.14e %22.14e\n' % (m + 1, n + 1, k + 1, A[k, m, n].real, A[k, m, n].imag))
for ext in ('eig', 'mmn'):
    dst = os.path.join(work, seedname + '.' + ext)
    if not os.path.exists(dst):
        os.symlink(os.path.abspath(os.path.join(src, seedname + '.' + ext)), dst)

win0 = open(os.path.join(src, seedname + '.win')).read()
win0 = re.sub(r'(?im)^\s*(num_iter|num_print_cycles|iprint|trial_step|dlwf_gamma|conv_window)\b.*$', '', win0)

def run(step):
    win = win0 + '\nnum_iter = 1\niprint = 3\ntrial_step = %.3e\ndlwf_gamma = %.16g\n' % (step, gam)
    open(os.path.join(work, seedname + '.win'), 'w').write(win)
    cmd = ([mpiexec, '-np', np_] if mpiexec else []) + [exe, seedname]
    subprocess.run(cmd, cwd=work, check=True,
                   stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    out = open(os.path.join(work, seedname + '.wout')).read()
    g = lambda key: float(re.search(r'LINE --> ' + key + r'\s*:\s*(\S+)', out).group(1))
    return g('Spread at initial point'), g('Spread at trial step'), g(r'Slope along search direction')

steps = [float(x) for x in os.environ.get("STEPS", "1e-4 5e-5 2.5e-5").split()]
res = [run(a) for a in steps]
om0, slope = res[0][0], res[0][2]
fd = [(t - o) / a for a, (o, t, _) in zip(steps, res)]
# Richardson: fd(a) = s + c a + O(a^2)  ->  s ~ 2 fd(a/2) - fd(a)
rich = [2 * fd[i + 1] - fd[i] for i in range(len(fd) - 1)]
print('gamma=%g seed=%d F0=%.10f analytic slope=%.10e' % (gam, seed, om0, slope))
for a, f in zip(steps, fd):
    print('  a=%.1e  FD=%.10e  rel.err=%.2e' % (a, f, abs(f - slope) / abs(slope)))
for i, r in enumerate(rich):
    print('  Richardson(%.0e,%.0e) = %.10e  rel.err=%.2e' % (steps[i], steps[i + 1], r, abs(r - slope) / abs(slope)))
err = abs(rich[-1] - slope) / abs(slope)
print('relative error %.2e, tolerance %.1e: %s' % (err, tol, 'PASS' if err < tol else 'FAIL'))
sys.exit(0 if err < tol else 1)
