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
from vapor import (kB, qe, B_AR, D_ATOM, E_I, THETA_V, e_w, dissociation, ion_state)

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
    np.savez(FILE, e=e.reshape(shape), z=z.reshape(shape), y=(ne / n).reshape(shape))


_tab = None


def _load():
    global _tab
    if _tab is None:
        if not os.path.exists(FILE):
            build()
        d = np.load(FILE)
        if "y" not in d:
            build(); d = np.load(FILE)
        _tab = (d["e"], d["z"], d["y"])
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


def _at_T(tab, lt, n, x):
    """Trilinear interpolation of a table at (ln T, ln n, x), vectorised over cells."""
    i, a, j, b = _weights(n, x)
    dl = LT[1] - LT[0]
    kf = np.clip((lt - LT[0]) / dl, 0, len(LT) - 1 - 1e-9)
    k = kf.astype(int); c = kf - k
    out = 0.0
    for dk, wk in ((0, 1 - c), (1, c)):
        for di, wi in ((0, 1 - a), (1, a)):
            for dj, wj in ((0, 1 - b), (1, b)):
                out = out + wk * wi * wj * tab[k + dk, i + di, j + dj]
    return out


def temperature(e, n, x):
    """Invert e(T, n, x) for T; below the table range the analytic cold formula is used."""
    et, zt, yt = _load()
    i, a, j, b = _weights(n, x)
    col = _slice(et, i, a, j, b)                       # (cells, nT), increasing in T
    k = np.clip((col < e[:, None]).sum(1) - 1, 0, len(LT) - 2)
    r = np.arange(len(e))
    e0, e1 = col[r, k], col[r, k + 1]
    lt = LT[k] + (LT[k + 1] - LT[k]) * np.clip((e - e0) / (e1 - e0), 0, None)
    T = np.exp(lt)
    cold = e <= col[:, 0]
    if cold.any():
        ec, xc = e[cold], x[cold]
        Tc = ec / ((1 - xc) * 1.5 * kB + xc * 3 * kB)          # start: no vibration
        for _ in range(30):
            th = THETA_V / Tc[:, None]
            cw = kB * (3 + np.sum(th**2 * np.exp(-th) / (-np.expm1(-th)) ** 2, axis=1))
            dT = (e_cold(Tc, xc) - ec) / ((1 - xc) * 1.5 * kB + xc * cw)
            Tc = np.maximum(Tc - dT, 1.0)
            if np.max(np.abs(dT) / Tc) < 1e-12:
                break
        T[cold] = Tc
    return T


def zfac(T, n, x):
    et, zt, yt = _load()
    z = _at_T(zt, np.log(np.maximum(T, 1.0)), n, x)
    return np.where(T < np.exp(LT[0]), 1.0, z)


def efrac(T, n, x):
    """Free electrons per original particle."""
    et, zt, yt = _load()
    y = _at_T(yt, np.log(np.maximum(T, 1.0)), n, x)
    return np.where(T < np.exp(LT[0]), 0.0, np.maximum(y, 0.0))


def kappa_e(T, n, x):
    """Electron heat conductivity, W/(m K): kappa = 3.2 n_e k^2 T / (m_e nu), with
    nu = electron-neutral (sigma 1e-19 m^2) + electron-ion collisions (NRL, ln Lambda >= 2)."""
    from vapor import me
    y = efrac(T, n, x); ne = y * n
    z = zfac(T, n, x)
    n_neu = np.maximum(n * (z - 2 * y), 0.0)
    vth = np.sqrt(8 * kB * T / (np.pi * me))
    TeV = kB * T / qe
    lnL = np.maximum(2.0, 23.0 - np.log(np.sqrt(np.maximum(ne, 1.0) * 1e-6) * TeV ** -1.5))
    nu = n_neu * 1e-19 * vth + 2.91e-12 * ne * lnL * TeV ** -1.5
    return np.where(ne > 0, 3.2 * ne * kB**2 * T / (me * np.maximum(nu, 1e-30)), 0.0)


def energy(T, n, x):
    """e(T, n, x) for given T (cold formula below the table)."""
    et, zt, yt = _load()
    eh = _at_T(et, np.log(np.maximum(T, 1.0)), n, x)
    return np.where(T < np.exp(LT[0]), e_cold(T, x), eh)


if __name__ == "__main__":
    import time
    t = time.time(); build(); print("built in %.0f s" % (time.time() - t))
    et, zt, yt = _load()
    # continuity at the 2500 K seam and a few values
    for n in (1e26, 1e28):
        for x in (0.0, 0.07):
            T = np.array([2499.0, 2501.0, 1e4, 3e4])
            print(n, x, energy(T, np.full(4, n), np.full(4, x)) / qe, zfac(T, np.full(4, n), np.full(4, x)))
