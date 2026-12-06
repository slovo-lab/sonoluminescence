"""Fully compressible bubble interior (v0.14, issue #17).

One-dimensional spherical Lagrangian hydrodynamics (staggered von Neumann-Richtmyer scheme with
artificial viscosity) for the argon-vapour mixture, coupled to the Keller-Miksis wall equation.
Heat conduction and vapour diffusion are implicit (tridiagonal).  Same equation of state,
transport and wall conditions as profile.py, so the only difference is that the pressure is no
longer assumed uniform: shocks and pressure waves inside the bubble are resolved.

Use: start from a profile.py run at a time when the interior Mach number is small, integrate
through the collapse, and compare vapour content, temperatures and light.

    python lagrange.py noh            # verification: Noh converging-shock problem
    python lagrange.py compare 20     # water at 20 C, against profile.py
"""
import sys
import json
import numpy as np
from scipy.linalg import solve_banded

import profile as P
import eos_table as ET
from profile import kB, B_AR, KAPPA_G, D0_DIFF, N_REF, T_REF, e_w, c_w_vec, grid, P0

FOUR_PI = 4 * np.pi


def tridiag(lo, di, up, rhs):
    """Solve with lo[i] on x[i-1], di[i] on x[i], up[i] on x[i+1]."""
    ab = np.zeros((3, len(di)))
    ab[0, 1:] = up[:-1]; ab[1] = di; ab[2, :-1] = lo[1:]
    return solve_banded((1, 1), ab, rhs)


def temperature(E, Nar, Nw, Tg):
    """Invert E = 1.5 k T Nar + Nw e_w(T) by Newton, starting from Tg."""
    T = Tg.copy()
    for _ in range(30):
        f = 1.5 * kB * T * Nar + Nw * e_w(T) - E
        cv = 1.5 * kB * Nar + Nw * c_w_vec(T)
        dT = f / cv
        T = np.maximum(T - dT, 1.0)
        if np.max(np.abs(dT / T)) < 1e-11:
            break
    return T


class Bubble:
    def __init__(self, res, t0, N=100, stretch=1.0, cq=1.5, cl=0.25, cfl=0.3,
                 d_scale=1.0, k_scale=1.0, d_exp=0.7, mu_w=1.0e-3, sigma_w=0.0725,
                 rho_l=None, c_l=None, wall_q=True, table=False, visc=False, econd=False):
        self.res = res
        self.f = res["f"]; self.w = 2 * np.pi * self.f
        self.Pa = res["Pa_atm"] * 101325.0; self.pv = res["pv"]; self.Tw = res["Tw"]
        self.mu_w, self.sigma_w = mu_w, sigma_w
        self.rho_l = rho_l if rho_l is not None else P.rho
        self.c_l = c_l if c_l is not None else res.get("c_l", P.cw)
        self.cq, self.cl, self.cfl = cq, cl, cfl
        self.wall_q = wall_q                      # include artificial viscosity in the wall pressure
        self.table = table                        # dissociation + ionisation in the dynamical EOS (v0.15)
        self.visc = visc                          # Navier-Stokes viscosity of the gas (v0.16)
        self.econd = econd                        # electron heat conduction (v0.16, needs table)
        self.d_scale, self.k_scale, self.d_exp = d_scale, k_scale, d_exp
        R, U, p, T, x, n = P.unpack(res, np.array([t0]))
        R, U = float(R[0]), float(U[0])
        yp = res["y"]
        s = grid(N, stretch)                      # node positions / R
        self.s = s; self.rezones = 0
        self.r = R * s
        self.u = U * s                            # homologous velocity field
        rc = self.centres(self.r)
        Tc = np.interp(rc / R, yp, T[0]); xc = np.interp(rc / R, yp, x[0]); nc = np.interp(rc / R, yp, n[0])
        V = self.volumes(self.r)
        self.Nar = nc * (1 - xc) * V
        self.Nw = nc * xc * V
        self.T = Tc
        self.E = 1.5 * kB * Tc * self.Nar + self.Nw * e_w(Tc)        # cold: identical with the table
        self.t = t0
        self.R, self.U = R, U
        self.W = None; self.Udot_prev = 0.0
        self.fast = False; self.alpha = 1.0       # v0.22: kinetic wall flux and viscosity cap
        self.pwx = False                          # extrapolate the wall pressure to the interface (v0.19)
        self.acc = dict(work=0.0, heat=0.0, enth=0.0, visc_wall=0.0)   # energy audit (v0.19)

    @staticmethod
    def volumes(r):
        return FOUR_PI / 3 * np.diff(r**3)

    @staticmethod
    def centres(r):
        return (0.5 * (r[1:]**3 + r[:-1]**3)) ** (1 / 3)

    def temp(self, V=None):
        if not self.table:
            return temperature(self.E, self.Nar, self.Nw, self.T)
        V = self.volumes(self.r) if V is None else V
        Nt = self.Nar + self.Nw
        return ET.temperature(self.E / Nt, Nt / V, self.Nw / Nt)

    def heat_capacity(self, V):
        if not self.table:
            return 1.5 * kB * self.Nar + self.Nw * c_w_vec(self.T)
        Nt = self.Nar + self.Nw; n = Nt / V; x = self.Nw / Nt
        d = 1e-3 * self.T
        return Nt * (ET.energy(self.T + d, n, x) - ET.energy(self.T - d, n, x)) / (2 * d)

    def T_equiv(self, V):
        """Temperature that the cold (no chemistry, no ionisation) EOS would assign to the same
        energy: what profile.analyse expects as input before applying chemistry post hoc."""
        if not self.table:
            return self.T
        Nt = self.Nar + self.Nw; x = self.Nw / Nt; e = self.E / Nt
        lo = np.full_like(e, 1.0); hi = np.full_like(e, 5e6)
        for _ in range(60):
            mid = 0.5 * (lo + hi); over = ET.e_cold(mid, x) > e
            hi = np.where(over, mid, hi); lo = np.where(over, lo, mid)
        return 0.5 * (lo + hi)

    def eos(self, V):
        Nt = self.Nar + self.Nw
        z = ET.zfac(self.T, Nt / V, self.Nw / Nt) if self.table else 1.0
        p = Nt * z * kB * self.T / (V - Nt * B_AR)
        m = self.Nar * P.M_AR + self.Nw * P.M_W
        rho = m / V
        # hard-core gas: c^2 = gamma p / (rho (1 - n b)).  (Until v0.17 this was divided by (1 - n b)
        # instead of its square root, which inflated c - and the linear artificial viscosity - by
        # up to x2 in the densest state.)  OLDC=1 restores the old expression for comparison.
        import os
        f = 1 - Nt * B_AR / V
        c = np.sqrt(5 / 3 * p / rho) / (f if os.environ.get("OLDC") == "1" else np.sqrt(f))
        return p, rho, c, m

    def km_wdot(self, pw):
        """Keller-Miksis without differentiating the gas pressure: with W = U - p_w/(rho_l c_l),
        (1-M) R dU/dt - R dp_w/dt/(rho_l c_l) = rest  becomes  dW/dt = rest/R + M dU/dt,
        the last term taken from the previous step (Prosperetti & Lezzi form)."""
        Pac = -self.Pa * np.sin(self.w * self.t)
        M = self.U / self.c_l
        R, U = self.R, self.U
        rest = ((1 + M) * (pw - P0 - Pac) / self.rho_l
                - 4 * self.mu_w * U / (self.rho_l * R) - 2 * self.sigma_w / (self.rho_l * R) - 1.5 * U**2 * (1 - M / 3))
        return rest / R + M * self.Udot_prev

    def step(self, dt_max=np.inf):
        r, u = self.r, self.u
        V = self.volumes(r)
        p, rho, c, m = self.eos(V)
        du = np.diff(u)
        # wall cell: the gas at the interface moves with U plus the condensation (Stefan) velocity,
        # not with the liquid; using U there puts the phase-change velocity jump into q and tau
        nlast = (self.Nar[-1] + self.Nw[-1]) / V[-1]
        u_gw = self.U + getattr(self, "G_wall", 0.0) / (FOUR_PI * self.R**2 * nlast)
        du[-1] = u_gw - u[-2]
        q = np.where(du < 0, rho * (self.cq**2 * du**2 + self.cl * c * np.abs(du)), 0.0)
        Ptot = p + q
        dr = np.diff(r)
        dt = min(self.cfl * np.min(dr / (c + np.abs(du) + 1e-30)), dt_max, getattr(self, "dt_wall", np.inf),
                 0.02 * self.R / (abs(self.U) + 1e-30))
        # stiff hard-core EOS: limit the change of the free volume V - N b per step (cold dense
        # layer at the wall approaches close packing late in the collapse)
        free = 1 - (self.Nar + self.Nw) * B_AR / V
        dt = min(dt, 0.05 * np.min(free * dr / (np.abs(du) + 1e-30)))
        rc = self.centres(r)
        if self.visc:
            # tau_rr = 4/3 mu (du/dr - u/r); argon mu = 2.27e-5 Pa s at 300 K, ~T^0.7 (consistent with KAPPA_G)
            mu = 2.27e-5 * (self.T / T_REF) ** 0.7
            if self.fast:
                # cells thinner than the mean free path (cell Reynolds number rho c dr / mu < 1) would
                # make the explicit viscous step the smallest one; the continuum stress is not valid
                # there anyway, so the viscosity is capped at the value that keeps the step (v0.22)
                mu = np.minimum(mu, 0.2 * rho * dr**2 / (4 / 3 * dt))
            ub = 0.5 * (u[1:] + u[:-1]); ub[-1] = 0.5 * (u[-2] + u_gw)
            Dj = du / dr - ub / rc
            tau = 4 / 3 * mu * Dj
            dt = min(dt, 0.2 * np.min(rho * dr**2 / (4 / 3 * mu)))
        else:
            tau = np.zeros_like(p)
        # wall pressure seen by the liquid: last cell
        pw = (Ptot[-1] if self.wall_q else p[-1]) - tau[-1]
        if self.pwx:      # dp/dr = -rho du/dt, gas at the wall accelerates with the wall
            pw = pw - rho[-1] * self.Udot_prev * (self.R - rc[-1])
        if self.W is None:
            self.W = self.U - pw / (self.rho_l * self.c_l)
        # node accelerations
        mn = 0.5 * (m[1:] + m[:-1])
        a = np.zeros_like(r)
        a[1:-1] = -FOUR_PI * r[1:-1]**2 * np.diff(Ptot) / mn
        if self.visc:
            a[1:-1] += FOUR_PI / r[1:-1] * np.diff(rc**3 * tau) / mn
        Wdot = self.km_wdot(pw)
        u_new = u + dt * a
        u_new[0] = 0.0
        self.W = self.W + dt * Wdot
        U_old = self.U
        self.U = self.W + pw / (self.rho_l * self.c_l)
        self.Udot_prev = (self.U - U_old) / dt
        u_new[-1] = self.U
        r_new = r + dt * u_new
        r_new[0] = 0.0
        self.R = r_new[-1]
        V_new = self.volumes(r_new)
        # energy audit: work done on the gas through the wall surface (pressure of the wall cell)
        self.acc["work"] -= (Ptot[-1] - tau[-1]) * FOUR_PI / 3 * (r_new[-1]**3 - r[-1]**3)
        # compression work (explicit pressure) and viscous dissipation
        self.E = self.E - Ptot * (V_new - V)
        if self.visc:
            self.E = self.E + tau * Dj * V * dt
        self.r, self.u = r_new, u_new
        self.T = self.temp(V_new)
        self.t += dt
        self.diffuse(dt)
        # condensation drains the wall cell and its inner node drifts to the wall: rezone
        if (self.r[-1] - self.r[-2] < 0.5 * self.R * (self.s[-1] - self.s[-2])
                and self.t < getattr(self, "no_rezone_after", np.inf)):
            self.rezone()
        return dt

    def rezone(self):
        """Outer-region conservative rezone (v0.17): the smallest outer group of cells (at least 3)
        that is not compressed overall is remapped onto the reference spacing between its fixed inner node and the wall; particles
        and energy piecewise constant in volume, velocities interpolated.  The inner gas, where a
        converging shock may travel, is not touched.  (The earlier global remap changed the
        kinetic energy of the collapsing gas and, late in the collapse, the minimum radius;
        issue #17, step 6.)"""
        N = len(self.T)
        r = self.r
        s = self.s
        # smallest outer region (at least 3 cells) whose average spacing is >= 0.75 of the reference
        k0 = N - 3
        while k0 > 0 and (self.R - r[k0]) < 0.75 * self.R * (s[-1] - s[k0]):
            k0 -= 1
        new = r[k0] + (self.R - r[k0]) * (s[k0:] - s[k0]) / (s[-1] - s[k0])
        xi_old = r[k0:]**3; xi_new = new**3
        for name in ("Nar", "Nw", "E"):
            q = getattr(self, name)
            Q = np.concatenate([[0.0], np.cumsum(q[k0:])])
            q[k0:] = np.diff(np.interp(xi_new, xi_old, Q))
        self.u[k0:] = np.interp(new, r[k0:], self.u[k0:])
        self.r[k0:] = new
        self.T = self.temp()
        self.rezones += 1

    def diffuse(self, dt):
        r = self.r; R = self.R
        V = self.volumes(r); rc = self.centres(r)
        Nt = self.Nar + self.Nw
        p, _, _, _ = self.eos(V)
        # face transport coefficients (faces = interior nodes 1..N-1, plus wall)
        Tf = np.concatenate([[self.T[0]], 0.5 * (self.T[1:] + self.T[:-1]), [0.5 * (self.T[-1] + self.Tw)]])
        kap = self.k_scale * KAPPA_G * (Tf / T_REF) ** 0.7
        if self.econd:
            ke = ET.kappa_e(self.T, Nt / V, self.Nw / Nt)
            kef = np.concatenate([[ke[0]], 0.5 * (ke[1:] + ke[:-1]), [0.5 * ke[-1]]])
            kap = kap + kef
        nD = self.d_scale * D0_DIFF * N_REF * (Tf / self.Tw) ** self.d_exp
        dist = np.concatenate([[1.0], np.diff(rc), [R - rc[-1]]])
        area = FOUR_PI * r**2
        kf = area * kap / dist; kf[0] = 0.0
        gf = area * nD / dist; gf[0] = 0.0
        N = len(self.T)
        # wall: total vapour flux = diffusive flux / (1 - x) (Stefan flow; argon does not cross)
        xw = min(self.pv / p[-1], 0.999)
        gf[N] = gf[N] / (1 - xw)
        if self.fast:
            # kinetic (Hertz-Knudsen) limit of the wall flux, accommodation coefficient alpha, in
            # series with diffusion across the half cell: the diffusive conductance of a cell thinner
            # than the mean free path exceeds what molecules can carry (v0.22)
            vbar = np.sqrt(8 * kB * self.T[-1] / (np.pi * P.M_W))
            g_kin = self.alpha * area[N] * (Nt[-1] / V[-1]) * vbar / 4
            gf[N] = 1 / (1 / gf[N] + 1 / g_kin)
        # the wall cell must not exchange more than a fraction of its content per step
        self.dt_wall = getattr(self, "wall_dt_frac", 0.3) * Nt[-1] / gf[N]
        # --- heat, implicit; wall at Tw
        C = self.heat_capacity(V)
        lo = -dt * kf[:N]; up = -dt * kf[1:N + 1]
        di = C + dt * (kf[:N] + kf[1:N + 1])
        rhs = C * self.T; rhs[-1] += dt * kf[N] * self.Tw
        up[-1] = 0.0
        Tn = tridiag(lo, di, up, rhs)
        self.E = self.E + C * (Tn - self.T)
        self.acc["heat"] -= kf[N] * (Tn[-1] - self.Tw) * dt
        self.T = Tn
        # --- vapour, implicit in x; wall at saturation
        x = self.Nw / Nt
        lo = -dt * gf[:N]; up = -dt * gf[1:N + 1]
        di = Nt + dt * (gf[:N] + gf[1:N + 1])
        rhs = Nt * x; rhs[-1] += dt * gf[N] * xw
        up[-1] = 0.0
        xn = tridiag(lo, di, up, rhs)
        G = np.zeros(N + 1)                       # outward vapour flux through faces, molecules/s
        G[1:N] = -gf[1:N] * np.diff(xn)
        G[N] = -gf[N] * (xw - xn[-1])
        self.G_wall = G[N]
        dNw = (G[:N] - G[1:]) * dt
        A = -G.copy(); A[N] = 0.0                 # argon: equimolar counter-flux, none at the wall
        dNar = (A[:N] - A[1:]) * dt
        # enthalpy carried, upwind
        hw = e_w(self.T) + kB * self.T; har = 2.5 * kB * self.T
        Hf = np.zeros(N + 1)
        Hf[1:N] = np.where(G[1:N] > 0, G[1:N] * hw[:-1] - G[1:N] * har[1:], G[1:N] * hw[1:] - G[1:N] * har[:-1])
        hw_wall = e_w(np.array([self.Tw]))[0] + kB * self.Tw
        Hf[N] = G[N] * (hw[-1] if G[N] > 0 else hw_wall)
        self.E = self.E + (Hf[:N] - Hf[1:]) * dt
        self.acc["enth"] -= Hf[N] * dt
        self.Nw = np.maximum(self.Nw + dNw, 0.0)
        self.Nar = self.Nar + dNar
        self.T = self.temp(V)

    def energy(self):
        """Internal energy plus kinetic energy of the interior nodes (the wall node is driven)."""
        m = self.Nar * P.M_AR + self.Nw * P.M_W
        mn = 0.5 * (m[1:] + m[:-1])
        return float(self.E.sum()), float(0.5 * np.sum(mn * self.u[1:-1]**2))

    def summary(self):
        V = self.volumes(self.r)
        p, rho, c, m = self.eos(V)
        Nt = self.Nar + self.Nw
        return dict(t=self.t, R=self.R, U=self.U, Tc=float(self.T[0]), Tmax=float(self.T.max()),
                    vap=float(self.Nw.sum() / Nt.sum()), pmax=float(p.max()), pmin=float(p.min()),
                    Nar=float(self.Nar.sum()), rezones=self.rezones, Eint=self.energy()[0], Ekin=self.energy()[1],
                    **{"acc_" + k: v for k, v in self.acc.items()})


def run_collapse(res, lead=0.2e-6, window=0.6e-9, N=100, snaps=401, **kw):
    """Integrate from tm - lead through the collapse.  Fields are stored on the profile y-grid
    at `snaps` equally spaced times in [tm - window, tm + window], where tm is the profile
    collapse time (the compressible minimum is found afterwards and the window re-centred)."""
    tm_p, _ = P.collapse_time(res)
    b = Bubble(res, tm_p - lead, N=N, **kw)
    hist = []
    store_t = np.linspace(tm_p - 3 * window, tm_p + 3 * window, 3 * (snaps - 1) + 1)
    k = 0
    frames = []
    yp = res["y"]
    while b.t < store_t[-1]:
        b.step()                       # frames are taken at the first step past each store time
        if len(hist) == 0 or b.t - hist[-1]["t"] > 2e-10 or b.t > tm_p - 3 * window:
            if len(hist) == 0 or b.t - hist[-1]["t"] > 1e-12:
                hist.append(b.summary())
        while k < len(store_t) and b.t >= store_t[k] - 1e-18:
            V = b.volumes(b.r); rc = b.centres(b.r)
            Nt = b.Nar + b.Nw
            n = Nt / V; x = b.Nw / Nt
            yc = rc / b.R
            p, _, _, _ = b.eos(V)
            frames.append(dict(t=b.t, R=b.R, U=b.U,
                               T=np.append(np.interp(yp[:-1], yc, b.T_equiv(V)), b.Tw),
                               x=np.append(np.interp(yp[:-1], yc, x), min(b.pv / p[-1], 0.999)),
                               n=np.append(np.interp(yp[:-1], yc, n), n[-1]),
                               p=float(np.sum(p * V) / V.sum())))
            k += 1
    return b, hist, frames


def analyse_frames(res, frames, **kw):
    """Feed the compressible fields to profile.analyse (light, chemistry, ionisation)."""
    tf_all = np.array([f["t"] for f in frames])
    Rs = np.array([f["R"] for f in frames])
    i = Rs.argmin()
    half = 0.6e-9
    sel = (tf_all >= tf_all[i] - half - 1e-15) & (tf_all <= tf_all[i] + half + 1e-15)
    fr = [f for f, s in zip(frames, sel) if s]
    tf = np.array([f["t"] for f in fr])

    def fields(t):
        j = np.clip(np.searchsorted(tf, t), 0, len(tf) - 1)
        R = np.array([fr[k]["R"] for k in j]); U = np.array([fr[k]["U"] for k in j])
        p = np.array([fr[k]["p"] for k in j])
        T = np.array([fr[k]["T"] for k in j]); x = np.array([fr[k]["x"] for k in j])
        n = np.array([fr[k]["n"] for k in j])
        return R, U, p, T, x, n

    r2 = dict(res); r2["fields"] = fields; r2["tm"] = float(tf_all[i]); r2["npts_fixed"] = len(tf)
    return P.analyse(r2, npts=len(tf), half=(tf[-1] - tf[0]) / 2, **kw)


# ---------------------------------------------------------------- verification: Noh problem
def noh(N=200, t_end=0.6, gamma=5 / 3, cq=1.5, cl=0.25, cfl=0.3):
    """Spherical Noh problem: cold ideal gas (rho = 1, p ~ 0) moving inward at unit speed.
    Exact: shock at r = t/3, density 64 behind it, (1 + t/r)^2 ahead of it."""
    r = np.linspace(0, 1, N + 1)
    u = -np.ones(N + 1); u[0] = 0.0
    V = FOUR_PI / 3 * np.diff(r**3)
    m = 1.0 * V
    e = np.full(N, 1e-10) * m                      # internal energy per cell
    t = 0.0
    while t < t_end:
        V = FOUR_PI / 3 * np.diff(r**3)
        rho = m / V
        p = (gamma - 1) * e / V
        c = np.sqrt(gamma * p / rho)
        du = np.diff(u)
        # wall cell: the gas at the interface moves with U plus the condensation (Stefan) velocity,
        # not with the liquid; using U there puts the phase-change velocity jump into q and tau
        nlast = (self.Nar[-1] + self.Nw[-1]) / V[-1]
        u_gw = self.U + getattr(self, "G_wall", 0.0) / (FOUR_PI * self.R**2 * nlast)
        du[-1] = u_gw - u[-2]
        q = np.where(du < 0, rho * (cq**2 * du**2 + cl * c * np.abs(du)), 0.0)
        Ptot = p + q
        dt = min(cfl * np.min(np.diff(r) / (c + np.abs(du) + 1e-30)), t_end - t)
        mn = 0.5 * (m[1:] + m[:-1])
        a = np.zeros_like(r)
        a[1:-1] = -FOUR_PI * r[1:-1]**2 * np.diff(Ptot) / mn
        u = u + dt * a; u[0] = 0.0; u[-1] = -1.0
        r_new = r + dt * u; r_new[0] = 0.0
        e = e - Ptot * (FOUR_PI / 3 * np.diff(r_new**3) - V)
        r = r_new; t += dt
    V = FOUR_PI / 3 * np.diff(r**3)
    rho = m / V
    rc = (0.5 * (r[1:]**3 + r[:-1]**3)) ** (1 / 3)
    exact = np.where(rc < t / 3, 64.0, (1 + t / rc) ** 2)
    return rc, rho, exact, t


if __name__ == "__main__":
    if sys.argv[1] == "noh":
        for N in (100, 200, 400):
            rc, rho, ex, t = noh(N)
            post = (rc > 0.05) & (rc < t / 3 * 0.85)
            pre = rc > t / 3 * 1.3
            # shock position: where density first falls below half way between 64 and pre-shock
            shock = rc[np.where(rho > 32)[0].max()]          # outermost cell above half the plateau
            print(json.dumps(dict(N=N, plateau_mean=float(rho[post].mean()), plateau_rel_err=float(rho[post].mean() / 64 - 1),
                                  centre_cell_rho=float(rho[0]), pre_shock_L1=float(np.mean(np.abs(rho[pre] / ex[pre] - 1))),
                                  shock_r=float(shock), exact_shock_r=t / 3)))
    elif sys.argv[1] == "compare":
        from water_temperature_cases import W
        T = sys.argv[2]
        ds = float(sys.argv[3]) if len(sys.argv) > 3 else 1.0
        N = int(sys.argv[4]) if len(sys.argv) > 4 else 100
        c = W[T]
        res = P.run(f=26.5e3, cycles=2, d_scale=ds, **c)
        a_p = P.analyse(res)
        import os
        b, hist, frames = run_collapse(res, N=N, d_scale=ds, mu_w=c["mu_w"], sigma_w=c["sigma_w"],
                                       rho_l=c.get("rho_l"), c_l=c["c_l"], wall_q=os.environ.get("WALLQ", "1") == "1",
                                       cfl=float(os.environ.get("CFL", "0.3")), table=os.environ.get("TABLE", "0") == "1",
                                       visc=os.environ.get("VISC", "0") == "1", econd=os.environ.get("ECOND", "0") == "1")
        a_c = analyse_frames(res, frames)
        H = {k: np.array([h[k] for h in hist]) for k in hist[0]}
        im = H["R"].argmin()
        print(json.dumps(dict(T=T, d=ds, N=N, wall_q=os.environ.get("WALLQ", "1"), table=os.environ.get("TABLE", "0"), visc=os.environ.get("VISC", "0"), econd=os.environ.get("ECOND", "0"), cfl=os.environ.get("CFL", "0.3"),
                              homobaric=dict(photons=float(a_p["photons"]), vap=float(a_p["vapour_frac"]), Tc=float(a_p["Tc"]),
                                             Tc_dyn=float(a_p["Tc_dyn"]), Rmin=float(a_p["Rmin"])),
                              compressible=dict(photons=float(a_c["photons"]), vap=float(a_c["vapour_frac"]), Tc=float(a_c["Tc"]),
                                                Tc_dyn=float(a_c["Tc_dyn"]), Rmin=float(H["R"][im]), Tmax=float(H["Tmax"].max()),
                                                pmax_over_pmin_at_collapse=float(H["pmax"][im] / H["pmin"][im]),
                                                argon_drift=float(H["Nar"].max() / H["Nar"].min() - 1)))))
