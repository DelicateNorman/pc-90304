"""Small independent diagnostics, PC-90304. Assertions must be enabled."""
from itertools import product
from math import ceil, log, pi, sqrt, exp
import numpy as np

if not __debug__:
    raise RuntimeError("Run without -O")

rng = np.random.default_rng(304)


def close(a, b):
    np.testing.assert_allclose(a, b, atol=5e-11, rtol=5e-11)


def norm(x):
    return np.linalg.norm(x, 2) if x.size else 0.


def ramp(x):
    x = np.asarray(x, float)
    g = lambda a: np.exp(-1/np.maximum(a, 1e-100))
    return g(x)/(g(x)+g(1-x))


def h(x, b, eps):
    return b+(x-b)*ramp(8*np.abs(x-b)/eps-1)


def autocorr(x):
    # Correlation of two unit L2 compact cosine windows; x is
    # the spectral difference divided by the support radius.
    u = np.minimum(abs(x)/2, 1)
    return (1-u)*np.cos(pi*u)+np.sin(pi*u)/pi


def kernel():
    # Direct quadrature on the overlap of the two supports.
    t, w = np.polynomial.legendre.leggauss(32)
    for x in np.linspace(0, 2.5, 81):
        a = max(0, 1-x/2)
        y = a*t+x/2
        close(autocorr(x), a*w @ (np.cos(pi*y/2)*np.cos(pi*(x-y)/2)))
    print("Cosine instrument: 81 overlap integrals, including disjoint supports")


def comm(x, y):
    return x @ y-y @ x


def kron(xs):
    p = np.ones((1, 1))
    for x in xs:
        p = np.kron(p, x)
    return p


def lift(x, n):
    return sum(kron([np.eye(len(x))]*j+[x]+[np.eye(len(x))]*(n-1-j))
               for j in range(n))


def full_space():
    # Unrestricted qubit tensor products, complex effects, and
    # a qubit with a purifying reference (local dimension four).
    tests = 0
    for d, n in [(2, 5), (4, 3)]:
        psi = np.zeros(d, complex)
        psi[0], psi[-1] = (1, 0) if d == 2 else (sqrt(.3), 1j*sqrt(.7))
        p = np.outer(psi, psi.conj())
        q = np.eye(d)-p
        k = lift(q, n)
        eig, basis = np.linalg.eigh(k)
        levels = [basis[:, abs(eig-j) < 1e-6] for j in range(n+1)]
        for trial in range(8):
            u = np.linalg.qr(rng.normal(size=(2, 2))+1j*rng.normal(size=(2, 2)))[0]
            a = (u*rng.random(2)) @ u.conj().T if trial else .4*np.eye(2)
            a = np.kron(a, np.eye(d//2))
            a -= np.vdot(psi, a @ psi).real*np.eye(d)
            v = np.linalg.norm(a @ psi)**2
            x = lift(a, n)/n
            r = lift(q @ a @ p, n)/n
            diag = lift(q @ a @ q, n)/n
            close(x, r+r.conj().T+diag)
            close(comm(diag, r), lift(q @ a @ q @ a @ p, n)/n**2)
            assert norm(comm(r.conj().T, r)) <= 2*v/n+1e-11
            for j, block in enumerate(levels):
                assert norm(r @ block) <= sqrt(v*(j+1)*(n-j))/n+1e-11
                assert norm(diag @ block) <= j/n+1e-11
                close(k @ r @ block, (j+1)*r @ block)
                tests += 1
    print("Full tensor checks:", tests, "level blocks including purification")


def spin(n, ell, e, eps, b):
    # Symmetric sector in the basis of excitation counts. The one-copy
    # reference vector is |0>. Use a free cutoff to see nontrivial drift
    # at small n, not the tiny asymptotic kappa in Lemma 3.
    mu, off, diag = e
    k = np.arange(n+1)
    r = np.diag(off*np.sqrt((k[:-1]+1)*(n-k[:-1]))/n, -1)
    x = r+r.T+np.diag(mu+(diag-mu)*k/n)
    v = np.diag(ramp(k/ell))
    values, u = np.linalg.eigh(x)
    assert min(values) > -1e-10 and max(values) < 1+1e-10

    y = h(values, b, eps)
    assert max(abs(y-values)) <= eps/4+1e-14
    omega = eps/8
    def drift(observed):
        g = autocorr((observed[:, None]-observed[None, :])/omega)
        diff = (g-1)*(u.T @ v @ u)
        delta = norm(diff)
        t = (u*observed) @ u.T
        assert delta <= pi**2*norm(comm(t, comm(t, v)))/(8*omega**2)+1e-10
        return delta
    capped, plain = drift(y), drift(values)
    if abs(b-mu) <= eps/16:
        leak = norm(u[:ell+1, abs(values-mu) >= eps/16])
        assert capped <= 4*leak+1e-10
    if off == 0:
        close(capped, 0)
    return capped, plain


def variants():
    eps = 0.24
    for n, ell in [(24, 1), (48, 2), (96, 4)]:
        for b in [0.0, 0.4, 0.4+eps/16, 1.]:
            for off in [0., .01, .085, .3]:
                spin(n, ell, (.4, off, .55), eps, b)
    small, raw = spin(96, 4, (.4, .01, .41), eps, .4)
    assert raw > 1e-6 and small < 1e-10
    # Jump potential vs a smooth cap: the second difference of a
    # step is order one, not order 1/ell^2.
    for ell in [5, 10, 20]:
        step = np.arange(2*ell) >= ell
        close(max(abs(np.diff(step.astype(float), n=2))), 1)
    print("Capped potential: 48 spin tests. Flat interval drift %.2g vs raw %.6g"
          % (small, raw))


def screening():
    # Check the integer budgeting, including powers of eight and
    # the cutoff above which residual screening is used.
    count = 0
    for m in [2, 3, 10, 128, 8192, 10**6, 10**15]:
        l = log(2*m)
        u = ceil(l*l)
        for s in [0, 1, min(m, u), min(m, u+1), m]:
            t = ceil(128*log(80*m))
            runs = max(1, ceil(log(40*(1+s/u), 8)))
            assert 2*m*exp(-t/128) <= 1/40+1e-12
            assert 40*s <= u*8**runs
            count += 1
    assert 40*8192 > ceil(log(2*8192)**2)*8
    print("Screening: %d integer budgets; a single run need not meet the bound" % count)


if __name__ == "__main__":
    kernel()
    full_space()
    variants()
    screening()
