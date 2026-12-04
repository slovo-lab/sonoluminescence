"""Equation-of-state table with dissociation and ionisation in the dynamics (v0.15, issue #17).

Per original heavy particle (argon atom or water molecule), as functions of temperature T,
number density n of original particles and vapour fraction x:
    e(T, n, x)  internal energy, J (translation, H2O internal, dissociation H2O -> 2H + O,
                ionisation with lowering) - the same physics profile.analyse applies post hoc;
    z(T, n, x)  particles per original particle (dissociation products + free electrons),
                which enters the pressure p = n z k T / (1 - n B).
Below 2500 K chemistry and ionisation are negligible and e, z are analytic.
"""
import os
import numpy as np
from vapor import (kB, qe, B_AR, D_ATOM, E_I, e_w, dissociation, ion_state)

LT = np.linspace(np.log(2500.0), np.log(4.0e5), 160)
LN = np.linspace(np.log(1e24), np.log(3e29), 40)
XS = np.array([0.0, 0.01, 0.02, 0.04, 0.07, 0.10, 0.15, 0.20, 0.30, 0.45])
FILE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "eos_table.npz")


def build():
    T, n, x = np.meshgrid(np.exp(LT), np.exp(LN), XS, indexing="ij")
    T, n, x = T.ravel(), n.ravel(), x.ravel()
    free = np.maximum(1 - n * B_AR, 0.05)
    xd = dissociation(T, n * x / free)
    n_ar, n_h, n_o, n_m = n * (1 - x), 2 * xd * n * x, xd * n * x, (1 - xd) * n * x
    ne, dE, ions = ion_state(T, n_ar, n_h, n_o, n_ar + n_h + n_o + n_m, lowering=True)
    e = (1.5 * kB * T * ((1 - x) + ne / n) + x * ((1 - xd) * e_w(T) + xd * (4.5 * kB * T + D_ATOM))
         + sum(ions[s] * (E_I[s] - dE) for s in ions) / n)
    z = (1 - x) + x * ((1 - xd) + 3 * xd) + ne / n
    shape = (len(LT), len(LN), len(XS))
    np.savez(FILE, e=e.reshape(shape), z=z.reshape(shape))


_tab = None


def _load():
    global _tab
    if _tab is None:
        if not os.path.exists(FILE):
            build()
        d = np.load(FILE); _tab = (d["e"], d["z"])
    return _tab


def _weights(n, x):
    ln = np.clip(np.log(n), LN[0], LN[-1]); xx = np.clip(x, XS[0], XS[-1])
    i = np.clip(np.searchsorted(LN, ln) - 1, 0, len(LN) - 2); a = (ln - LN[i]) / (LN[i + 1] - LN[i])
    j = np.clip(np.searchsorted(XS, xx) - 1, 0, len(XS) - 2); b = (xx - XS[j]) / (XS[j + 1] - XS[j])
    return i, a, j, b


def _slice(tab, i, a, j, b):
    """Table columns e(T) for each cell, bilinear in (ln n, x): shape (cells, nT)."""
    t = tab
    return ((1 - a) * (1 - b))[:, None] * t[:, i, j].T + (a * (1 - b))[:, None] * t[:, i + 1, j].T \
        + ((1 - a) * b)[:, None] * t[:, i, j + 1].T + (a * b)[:, None] * t[:, i + 1, j + 1].T


def e_cold(T, x):
    return (1 - x) * 1.5 * kB * T + x * e_w(T)


def temperature(e, n, x):
    """Invert e(T, n, x) for T; below the table range the analytic cold formula is used."""
    et, zt = _load()
    i, a, j, b = _weights(n, x)
    col = _slice(et, i, a, j, b)                       # (cells, nT)
    hot = e > col[:, 0]
    T = np.empty_like(e)
    for k in np.where(hot)[0]:
        T[k] = np.exp(np.interp(e[k], col[k], LT, right=LT[-1]))
    cold = ~hot
    if cold.any():
        lo = np.full(cold.sum(), 1.0); hi = np.full(cold.sum(), 2600.0)
        ec, xc = e[cold], x[cold]
        for _ in range(50):
            mid = 0.5 * (lo + hi)
            over = e_cold(mid, xc) > ec
            hi = np.where(over, mid, hi); lo = np.where(over, lo, mid)
        T[cold] = 0.5 * (lo + hi)
    return T


def zfac(T, n, x):
    et, zt = _load()
    i, a, j, b = _weights(n, x)
    col = _slice(zt, i, a, j, b)
    lt = np.log(np.maximum(T, 1.0))
    z = np.array([np.interp(lt[k], LT, col[k]) for k in range(len(T))])
    return np.where(T < np.exp(LT[0]), 1.0, z)


def energy(T, n, x):
    """e(T, n, x) for given T (cold formula below the table)."""
    et, zt = _load()
    i, a, j, b = _weights(n, x)
    col = _slice(et, i, a, j, b)
    lt = np.log(np.maximum(T, 1.0))
    eh = np.array([np.interp(lt[k], LT, col[k]) for k in range(len(T))])
    return np.where(T < np.exp(LT[0]), e_cold(T, x), eh)


if __name__ == "__main__":
    import time
    t = time.time(); build(); print("built in %.0f s" % (time.time() - t))
    et, zt = _load()
    # continuity at the 2500 K seam and a few values
    for n in (1e26, 1e28):
        for x in (0.0, 0.07):
            T = np.array([2499.0, 2501.0, 1e4, 3e4])
            print(n, x, energy(T, np.full(4, n), np.full(4, x)) / qe, zfac(T, np.full(4, n), np.full(4, x)))
