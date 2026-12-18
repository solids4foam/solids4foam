"""Fixed-step 3-stage Radau IIA (order 5, stiffly accurate, L-stable) in a working dtype F.
Stage equations Z = h (A x I) f(t + c h, y + Z) solved by simplified Newton with mixed-precision
iterative refinement: the residual is evaluated entirely in F (np.longdouble = x87 80-bit, or float64),
the correction is solved with a float64 LU of I - h (A x J) (J: float64 finite-difference Jacobian).
The iteration converges to the solution of the collocation equations in F (contraction factor = Newton
matrix error), so the float64 linear algebra does not limit the attained precision; it is iterated
until the scaled correction is below 4 eps_F or stagnates."""
import time, numpy as np, mpmath as mpm
from scipy.linalg import lu_factor, lu_solve
import rtgen

def tableau(F):
    mpm.mp.dps = 40; s6 = mpm.sqrt(6)
    A = [[(88 - 7 * s6) / 360, (296 - 169 * s6) / 1800, (-2 + 3 * s6) / 225],
         [(296 + 169 * s6) / 1800, (88 + 7 * s6) / 360, (-2 - 3 * s6) / 225],
         [(16 - s6) / 36, (16 + s6) / 36, mpm.mpf(1) / 9]]
    c = [(4 - s6) / 10, (4 + s6) / 10, mpm.mpf(1)]
    return np.array([[rtgen._toF(v, F) for v in r] for r in A], dtype=F), np.array([rtgen._toF(v, F) for v in c], dtype=F)

def fdjac(f, t, y):
    y = y.astype(np.float64); f0 = f(np.float64(t), y); n = y.size; J = np.empty((n, n))
    for j in range(n):
        dy = 1e-7 * max(abs(y[j]), 1e-6); yp = y.copy(); yp[j] += dy
        J[:, j] = (f(np.float64(t), yp) - f0) / dy
    return J

def integrate(model64, modelF, h, nsteps, out_every, scale, jac_every=25, verbose=False):
    """modelF.rhs in dtype F drives the residual; model64.rhs (float64) for the Jacobian only.
    h is given as an mpmath-exact rational string -> t_n = n*h in F.  Returns (t_out, Y_out, stats)."""
    F = modelF.F; eps = np.finfo(F).eps
    A, c = tableau(F); A64 = A.astype(np.float64)
    hF = rtgen._toF(mpm.mpf(h), F); n = modelF.n
    y = np.zeros(n, F); t_out = [F(0)]; Y = [y.copy()]
    sc = np.asarray(scale, dtype=F)
    lu = None; itsum = 0; itmax = 0; Zprev = None; t0 = time.time()
    # Lagrange extrapolation of previous step's collocation polynomial
    nodes = np.concatenate(([F(0)], c))
    def lag(th):
        Lm = np.ones((th.size, 4), F)
        for i in range(4):
            for j in range(4):
                if i != j: Lm[:, i] *= (th - nodes[j]) / (nodes[i] - nodes[j])
        return Lm
    Lex = lag(1 + c)            # values at 1+c_i from nodes (0,c1,c2,c3)
    for k in range(nsteps):
        tn = hF * k
        if lu is None or k % jac_every == 0:
            J = fdjac(model64.rhs, tn, y)
            Mx = np.eye(3 * n) - float(hF) * np.kron(A64, J); lu = lu_factor(Mx)
        if Zprev is None:
            Z = np.zeros((3, n), F)
        else:
            P = np.vstack((np.zeros((1, n), F), Zprev))        # poly values (relative to y_{n-1}) at nodes
            Z = Lex @ P - Zprev[2]                               # relative to y_n = y_{n-1} + Zprev[2]
        prev = np.inf
        for it in range(60):
            Fz = np.array([modelF.rhs(tn + c[i] * hF, y + Z[i]) for i in range(3)])
            Rres = -(Z - hF * (A @ Fz))
            dZ = lu_solve(lu, Rres.astype(np.float64).ravel()).reshape(3, n).astype(F)
            Z = Z + dZ
            dn = float(np.max(np.abs(dZ) / sc)); zn = float(np.max(np.abs(Z) / sc)) + 1e-300
            if dn <= 4 * eps * zn or (it > 4 and dn > 0.5 * prev):
                break
            prev = dn
        itsum += it + 1; itmax = max(itmax, it + 1)
        if it > 12: lu = None
        y = y + Z[2]; Zprev = Z
        if (k + 1) % out_every == 0:
            t_out.append(hF * (k + 1)); Y.append(y.copy())
    return np.array(t_out, dtype=F), np.array(Y, dtype=F), dict(wall=time.time() - t0, mean_it=itsum / nsteps, max_it=itmax)
