"""Resumable compressible run (for machines that limit the wall time of one command).

    python job.py <name> <T: 2.5|20|33> <N> [table econd visc wall_q] [budget_s]

Each call integrates for at most budget_s seconds, then saves a checkpoint jobs/<name>.pkl.
When the collapse window has been passed, the light is computed and jobs/<name>.json written.
"""
import sys, os, time, json, pickle
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import profile as P
import lagrange as L
from water_temperature_cases import W

name, T, N = sys.argv[1], sys.argv[2], int(sys.argv[3])
flags = sys.argv[4] if len(sys.argv) > 4 else "1100"          # table econd visc wall_q
budget = float(sys.argv[5]) if len(sys.argv) > 5 else 160.0
lead = float(os.environ.get("LEAD_NS", "30")) * 1e-9     # start this long before the profile collapse
table, econd, visc, wall_q = (f == "1" for f in flags.ljust(4, "1")[:4])
os.makedirs("jobs", exist_ok=True)
ck, out = f"jobs/{name}.pkl", f"jobs/{name}.json"
t_start = time.time()
if os.path.exists(out):
    print(name, "done"); sys.exit()

c = W[T]
window, snaps = 0.6e-9, 401


def profile_run():
    return P.run(f=26.5e3, cycles=2, **c)


if os.path.exists(ck):
    with open(ck, "rb") as fh:
        st = pickle.load(fh)
    b, hist, frames, k, store_t, tm_p = st["b"], st["hist"], st["frames"], st["k"], st["store_t"], st["tm_p"]
    res = None
else:
    res = profile_run()
    tm_p, _ = P.collapse_time(res)
    b = L.Bubble(res, tm_p - lead, N=N, mu_w=c["mu_w"], sigma_w=c["sigma_w"], rho_l=c.get("rho_l"),
                 c_l=c["c_l"], wall_q=wall_q, table=table, visc=visc, econd=econd,
                 cfl=float(os.environ.get("CFL", "0.3")))
    b.cl = float(os.environ.get("CL", "0.25")); b.cq = float(os.environ.get("CQ", "1.5"))
    b.no_rezone_after = tm_p - float(os.environ["NOREZONE_NS"]) * 1e-9 if "NOREZONE_NS" in os.environ else np.inf
    hist, frames, k = [], [], 0
    store_t = np.linspace(tm_p - 3 * window, tm_p + 3 * window, 3 * (snaps - 1) + 1)
b.res = None                                   # the profile solution is not pickled

while b.t < store_t[-1] and time.time() - t_start < budget:
    for _ in range(200):
        b.step()
        if not hist or b.t - hist[-1]["t"] > 2e-10 or (b.t > tm_p - 3 * window and b.t - hist[-1]["t"] > 1e-12):
            hist.append(b.summary())
        while k < len(store_t) and b.t >= store_t[k]:
            V = b.volumes(b.r); rc = b.centres(b.r)
            Nt = b.Nar + b.Nw
            p, _, _, _ = b.eos(V)
            frames.append(dict(t=b.t, R=b.R, U=b.U, rc_over_R=rc / b.R, T=b.T_equiv(V), x=b.Nw / Nt,
                               n=Nt / V, xw=min(b.pv / p[-1], 0.999), Tw=b.Tw,
                               p=float(np.sum(p * V) / V.sum())))
            k += 1
        if b.t >= store_t[-1]:
            break

if b.t < store_t[-1]:
    with open(ck, "wb") as fh:
        pickle.dump(dict(b=b, hist=hist, frames=frames, k=k, store_t=store_t, tm_p=tm_p), fh)
    print(name, "checkpoint at t - tm = %.3g ns, R = %.3g um, %d frames, %.0f s" % ((b.t - tm_p) * 1e9, b.R * 1e6, len(frames), time.time() - t_start))
    sys.exit()

# finished: light from the frames on the profile grid
res = profile_run()
yp = res["y"]
fr = [dict(t=f["t"], R=f["R"], U=f["U"], p=f["p"],
           T=np.append(np.interp(yp[:-1], f["rc_over_R"], f["T"]), f["Tw"]),
           x=np.append(np.interp(yp[:-1], f["rc_over_R"], f["x"]), f["xw"]),
           n=np.append(np.interp(yp[:-1], f["rc_over_R"], f["n"]), f["n"][-1])) for f in frames]
a = L.analyse_frames(res, fr)
a_p = P.analyse(res)
H = {kk: np.array([h[kk] for h in hist]) for kk in hist[0]}
im = H["R"].argmin()
result = dict(name=name, T=T, N=N, flags=flags, lead_ns=lead * 1e9, cfl=b.cfl, cl=b.cl, cq=b.cq, norezone_ns=os.environ.get("NOREZONE_NS"),
              homobaric=dict(photons=float(a_p["photons"]), vap=float(a_p["vapour_frac"]), Tc=float(a_p["Tc"]), Rmin=float(a_p["Rmin"])),
              compressible=dict(photons=float(a["photons"]), vap=float(a["vapour_frac"]), Tc=float(a["Tc"]),
                                Tc_dyn=float(a["Tc_dyn"]), Rmin=float(H["R"][im]), Tmax=float(H["Tmax"].max()),
                                rezones=int(H["rezones"][-1])),
              Rt=[[float((t - tm_p) * 1e9), float(R * 1e6), float(Tc), float(Tm)] for t, R, Tc, Tm in
                  zip(H["t"], H["R"], H["Tc"], H["Tmax"]) if abs(t - tm_p) < 3e-9][::5])
snap = []
for off in (-0.5e-9, -0.3e-9, -0.2e-9, -0.1e-9):
    f = min(frames, key=lambda f: abs(f["t"] - (tm_p + off)))
    yy = np.linspace(0.05, 0.95, 10)
    snap.append(dict(t_ns=float((f["t"] - tm_p) * 1e9), R=float(f["R"] * 1e6), p_mean=float(f["p"]),
                     T=[float(v) for v in np.interp(yy, f["rc_over_R"], f["T"])],
                     n=[float(v) for v in np.interp(yy, f["rc_over_R"], f["n"])]))
result["snap"] = snap
json.dump(result, open(out, "w"))
if os.path.exists(ck):
    os.remove(ck)
print(json.dumps(result))
