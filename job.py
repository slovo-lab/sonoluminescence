"""Resumable compressible run (for machines that limit the wall time of one command).

    python job.py <name> <T: 2.5|20|33> <N> [flags: table econd visc wall_q] [budget_s]

Environment: STRETCH (wall clustering of the grid, default 1.0), PWX=1 (wall pressure extrapolated
to the interface), CFL, CL, CQ, LEAD_NS (start before the profile collapse, default 30),
FAST=0 (no kinetic wall-flux limit and viscosity cap, as before v0.22), ALPHA (accommodation
coefficient), IP_FRAC (extra fractional lowering of the ionisation potentials),
R0_UM / PA_ATM (override the case), D_SCALE (vapour diffusivity factor), NATIVE=0 (light on the 40-shell profile grid, as before v0.19).

Each call integrates for at most budget_s seconds, then saves a checkpoint jobs/<name>.pkl.
When the collapse window has been passed, the light is computed on the solver's own grid
(conservative remap of every frame onto the reference grid) and jobs/<name>.json is written.
"""
import sys, os, time, json, pickle
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import profile as P
import lagrange as L
import eos_table as ET
from water_temperature_cases import W

import vapor
IP_FRAC = float(os.environ.get("IP_FRAC", "0"))       # extra fractional lowering of all ionisation potentials (step 13)
if IP_FRAC:
    for _s in list(vapor.E_I):
        vapor.E_I[_s] *= 1 - IP_FRAC
    ET.FILE = ET.FILE.replace(".npz", "_ip%g.npz" % IP_FRAC)
IP_MODEL = os.environ.get("IP_MODEL", "sp")          # "dh": Debye-Hueckel lowering with transition (step 14)
if IP_MODEL != "sp":
    vapor.IP_MODEL = IP_MODEL
    ET.FILE = ET.FILE.replace(".npz", "_%s.npz" % IP_MODEL)
name, T, N = sys.argv[1], sys.argv[2], int(sys.argv[3])
flags = sys.argv[4] if len(sys.argv) > 4 else "1111"          # table econd visc wall_q
budget = float(sys.argv[5]) if len(sys.argv) > 5 else 160.0
env = os.environ.get
lead = float(env("LEAD_NS", "30")) * 1e-9
table, econd, visc, wall_q = (f == "1" for f in flags.ljust(4, "1")[:4])
os.makedirs("jobs", exist_ok=True)
ck, out = f"jobs/{name}.pkl", f"jobs/{name}.json"
t_start = time.time()
if os.path.exists(out):
    print(name, "done"); sys.exit()

c = dict(W[T])
if env("R0_UM"):
    c["R0"] = float(env("R0_UM")) * 1e-6
if env("PA_ATM"):
    c["Pa_atm"] = float(env("PA_ATM"))
window, dt_frame = 0.6e-9, 1.5e-12


def profile_run():
    return P.run(f=26.5e3, cycles=2, d_scale=float(env("D_SCALE", "1")), **c)


if os.path.exists(ck):
    with open(ck, "rb") as fh:
        st = pickle.load(fh)
    b, hist, frames, k, store_t, tm_p = st["b"], st["hist"], st["frames"], st["k"], st["store_t"], st["tm_p"]
else:
    res = profile_run()
    tm_p, _ = P.collapse_time(res)
    b = L.Bubble(res, tm_p - lead, N=N, d_scale=float(env("D_SCALE", "1")), stretch=float(env("STRETCH", "1.0")), mu_w=c["mu_w"], sigma_w=c["sigma_w"],
                 rho_l=c.get("rho_l"), c_l=c["c_l"], wall_q=wall_q, table=table, visc=visc, econd=econd,
                 cfl=float(env("CFL", "0.3")), cl=float(env("CL", "0.25")), cq=float(env("CQ", "1.5")))
    b.pwx = env("PWX") == "1"
    b.fast = env("FAST", "1") == "1"; b.alpha = float(env("ALPHA", "1.0"))
    b.wall_dt_frac = float(env("WALLDT", "0.3"))
    hist, frames, k = [], [], 0
    store_t = np.arange(tm_p - 3 * window, tm_p + 3 * window, dt_frame)
b.res = None                                   # the profile solution is not pickled

while b.t < store_t[-1] and time.time() - t_start < budget:
    for _ in range(200):
        b.step()
        if not hist or b.t - hist[-1]["t"] > 2e-10 or (b.t > tm_p - 3 * window and b.t - hist[-1]["t"] > 1e-12):
            hist.append(b.summary())
        if k < len(store_t) and b.t >= store_t[k]:
            V = b.volumes(b.r)
            p, _, _, _ = b.eos(V)
            frames.append(dict(t=b.t, R=b.R, U=b.U, edges=b.r / b.R, Nar=b.Nar.copy(), Nw=b.Nw.copy(), E=b.E.copy(),
                               xw=min(b.pv / p[-1], 0.999), p=float(np.sum(p * V) / V.sum())))
            k = int(np.searchsorted(store_t, b.t, side="right"))
        if b.t >= store_t[-1]:
            break

if b.t < store_t[-1] or (time.time() - t_start > 5 and env("SPLIT", "1") == "1"):      # the light is computed in a call of its own
    with open(ck, "wb") as fh:
        pickle.dump(dict(b=b, hist=hist, frames=frames, k=k, store_t=store_t, tm_p=tm_p), fh)
    print(name, "checkpoint at t - tm = %.3g ns, R = %.3g um, %d frames, %.0f s" % ((b.t - tm_p) * 1e9, b.R * 1e6, len(frames), time.time() - t_start))
    sys.exit()

# ---------------------------------------------------------------- finished: light
res = profile_run()
light_h = N < 300 and env("HOMO", "1") == "1"       # homobaric light (skipped for the largest grids: time)
a_p = P.analyse(res, emission=light_h)
if not light_h:
    a_p.update(photons=float("nan"), Tc=float("nan"))
Rs = np.array([f["R"] for f in frames]); ts = np.array([f["t"] for f in frames])
i0 = Rs.argmin()
sel = np.where(np.abs(ts - ts[i0]) <= 0.3e-9 + 1e-15)[0]
if N >= 300:
    sel = sel[::2]                                  # 3 ps sampling      # the flash lasts ~30 ps
fr = [frames[i] for i in sel]
tf = ts[sel]
s = b.s
native = env("NATIVE", "1") == "1"


def cold_T(e, x):
    lo = np.full_like(e, 1.0); hi = np.full_like(e, 5e6)      # cold-equivalent temperature
    for _ in range(60):
        mid = 0.5 * (lo + hi); over = ET.e_cold(mid.ravel(), x.ravel()).reshape(e.shape) > e
        hi = np.where(over, mid, hi); lo = np.where(over, lo, mid)
    return 0.5 * (lo + hi)


Rf = np.array([f["R"] for f in fr])
if native:
    # conservative remap of each frame onto the reference grid R*s
    xi_new = s**3
    Nar = np.empty((len(fr), N)); Nw = np.empty_like(Nar); E = np.empty_like(Nar)
    for j, f in enumerate(fr):
        xi_old = f["edges"]**3
        for arr, key in ((Nar, "Nar"), (Nw, "Nw"), (E, "E")):
            arr[j] = np.diff(np.interp(xi_new, xi_old, np.concatenate([[0.0], np.cumsum(f[key])])))
    Vref = 4 * np.pi / 3 * Rf[:, None]**3 * np.diff(s**3)[None, :]
    Nt = Nar + Nw
    n = Nt / Vref; x = Nw / Nt
    Teq = cold_T(E / Nt, x)
    col = lambda a, last: np.concatenate([a, np.asarray(last, float).reshape(-1, 1)], axis=1)
    Tn = col(Teq, np.full(len(fr), c["Tw"])); xn = col(x, [f["xw"] for f in fr]); nn = col(n, n[:, -1])
    yc = (0.5 * (s[1:]**3 + s[:-1]**3)) ** (1 / 3)
    r2 = dict(res); r2.update(N=N, y=np.append(yc, 1.0), yf=s[1:], vol_y=np.append(np.diff(s**3) / 3, 0.0))
    nray = min(max(32, N), int(env("NRAY", "200")))
else:
    yp = res["y"]
    Tn = np.empty((len(fr), len(yp))); xn = np.empty_like(Tn); nn = np.empty_like(Tn)
    for j, f in enumerate(fr):
        V = 4 * np.pi / 3 * f["R"]**3 * np.diff(f["edges"]**3); Nt = f["Nar"] + f["Nw"]
        xx = f["Nw"] / Nt
        yc = (0.5 * (f["edges"][1:]**3 + f["edges"][:-1]**3)) ** (1 / 3)
        Tn[j] = np.append(np.interp(yp[:-1], yc, cold_T(f["E"] / Nt, xx)), c["Tw"])
        xn[j] = np.append(np.interp(yp[:-1], yc, xx), f["xw"])
        nn[j] = np.append(np.interp(yp[:-1], yc, Nt / V), (Nt / V)[-1])
    r2 = dict(res); nray = 32
Uf = np.array([f["U"] for f in fr]); pf = np.array([f["p"] for f in fr])


def fields(t):
    j = np.clip(np.searchsorted(tf, t), 0, len(tf) - 1)
    return Rf[j], Uf[j], pf[j], Tn[j], xn[j], nn[j]


r2["fields"] = fields; r2["tm"] = float(0.5 * (tf[0] + tf[-1])); r2["Rmax"] = float(a_p["Rmax"])
la = dict(npts=len(tf), half=(tf[-1] - tf[0]) / 2, nray=nray, fast_T=True)
a = P.analyse(r2, **la)
a_att = P.analyse(r2, attachment=True, **la)
vapor.KRAMERS_STAT = vapor.EN_SPECIES = False           # light as computed before v0.25, for comparison
a_old = P.analyse(r2, **la)
vapor.KRAMERS_STAT = True
a_G = P.analyse(r2, **la)
vapor.EN_SPECIES = True

H = {kk: np.array([h[kk] for h in hist]) for kk in hist[0]}
im = H["R"].argmin()
# energy audit over the last nanosecond before the minimum radius
ia = int(np.searchsorted(H["t"], H["t"][im] - 1e-9))
dE = (H["Eint"][im] + H["Ekin"][im]) - (H["Eint"][ia] + H["Ekin"][ia])
dacc = {q: float(H["acc_" + q][im] - H["acc_" + q][ia]) for q in ("work", "heat", "enth")}
result = dict(name=name, T=T, N=N, flags=flags, ip_frac=IP_FRAC, ip_model=IP_MODEL, lead_ns=lead * 1e9, cfl=b.cfl, cl=b.cl, cq=b.cq, native=native,
              stretch=env("STRETCH", "1.0"), pwx=b.pwx, fast=getattr(b, "fast", False), alpha=getattr(b, "alpha", 1.0), d_scale=b.d_scale, wall_dt_frac=getattr(b, "wall_dt_frac", 0.3), R0=c["R0"], Pa_atm=c["Pa_atm"],
              homobaric=dict(photons=float(a_p["photons"]), vap=float(a_p["vapour_frac"]), Tc=float(a_p["Tc"]),
                             Rmin=float(a_p["Rmin"]), ratio=float(a_p["Rmax"] / c["R0"])),
              compressible=dict(photons=float(a["photons"]), vap=float(a["vapour_frac"]), Tc=float(a["Tc"]),
                                Tc_dyn=float(a["Tc_dyn"]), Rmin=float(H["R"][im]), Tmax=float(H["Tmax"].max()),
                                fwhm_uv_ps=float(a["fwhm_uv"] * 1e12), fwhm_red_ps=float(a["fwhm_red"] * 1e12),
                                T_colour=float(a["T_colour"]), rezones=int(H["rezones"][-1])),
              energy=dict(dE=float(dE), defect_rel=float((dE - sum(dacc.values())) / abs(dE)), **dacc,
                          Ekin_start=float(H["Ekin"][ia]), Eint_start=float(H["Eint"][ia])))
result["photons_before_v025"] = float(a_old["photons"]); result["photons_stat_factor_only"] = float(a_G["photons"])
result["tau"] = float(a["tau"])
if a_att is not None:
    result["attachment"] = dict(photons=float(a_att["photons"]), fwhm_uv_ps=float(a_att["fwhm_uv"] * 1e12),
                                fwhm_red_ps=float(a_att["fwhm_red"] * 1e12), T_colour=float(a_att["T_colour"]))
json.dump(result, open(out, "w"))
if os.path.exists(ck):
    os.remove(ck)
print(json.dumps(result))
