"""Issue #17, step 13: three cheap probes with the uniform-pressure model (profile.py).
  python probes.py bench      vapour at collapse for the Storey-Szeri / Yuan case (Ar, 4.5 um, 1.2 bar, 26.5 kHz, 298 K)
  python probes.py bounce     afterbounces against vapour diffusivity (20 C case)
  python probes.py ipd        light against an extra fractional lowering of all ionisation potentials
  python probes.py dh         Stewart-Pyatt against Debye-Hueckel (transition) lowering
"""
import sys, json
import numpy as np
sys.path.insert(0, '.')
import profile as P
import vapor
from water_temperature_cases import W

what = sys.argv[1]
if what == "bench":
    for N in (40, 80):
        r = P.run(R0=4.5e-6, Pa_atm=1.2e5 / 101325, f=26.5e3, cycles=2, pv=3169.0, Tw=298.15, mu_w=0.89e-3,
                  sigma_w=0.072, c_l=1497.0, rho_l=997.0, N=N)
        a = P.analyse(r, emission=False)
        print(json.dumps(dict(N=N, vapour_at_collapse=float(a["vapour_frac"]), Rmin_um=a["Rmin"] * 1e6,
                              Rmax_um=a["Rmax"] * 1e6, Tc_dyn=float(a["Tc_dyn"]))), flush=True)
elif what == "bounce":
    for ds in (0.5, 1.0, 2.0, 4.0):
        r = P.run(f=26.5e3, cycles=2, d_scale=ds, **W["20"])
        tm, Rmax = P.collapse_time(r)
        t = np.linspace(tm, tm + 6e-6, 60001)
        R = P.unpack(r, t)[0]
        # local extrema after the collapse
        d = np.diff(R); idx = np.where(d[:-1] * d[1:] < 0)[0] + 1
        ext = [(float((t[i] - tm) * 1e6), float(R[i] * 1e6)) for i in idx[:6]]
        a = P.analyse(r, emission=False)
        print(json.dumps(dict(d_scale=ds, vap=float(a["vapour_frac"]), Rmax_um=Rmax * 1e6, Rmin_um=a["Rmin"] * 1e6,
                              extrema_t_us_R_um=[(round(x, 4), round(y, 3)) for x, y in ext])), flush=True)
elif what == "ipd":
    E0 = dict(vapor.E_I)
    runs = {T: P.run(f=26.5e3, cycles=2, d_scale=float(sys.argv[2]) if len(sys.argv) > 2 else 1.0, **W[T]) for T in ("2.5", "20", "33")}
    for frac in (0.0, 0.25, 0.5, 0.75):
        for s in E0:
            vapor.E_I[s] = E0[s] * (1 - frac)
        out = {}
        for T, r in runs.items():
            a = P.analyse(r)
            out[T] = dict(photons=float(a["photons"]), Tc=float(a["Tc"]), T_colour=float(a["T_colour"]),
                          fwhm_uv_ps=float(a["fwhm_uv"] * 1e12), fwhm_red_ps=float(a["fwhm_red"] * 1e12),
                          tau=float(np.max(a["tau"])) if "tau" in a else None, ne=float(a.get("ne_centre", 0)))
        print(json.dumps(dict(ip_lowered_by=frac, **out)), flush=True)
if what == "dh":
    runs = {T: P.run(f=26.5e3, cycles=2, **W[T]) for T in ("2.5", "20", "33")}
    for model in ("sp", "dh"):
        vapor.IP_MODEL = model
        out = {}
        for T, r in runs.items():
            a = P.analyse(r)
            out[T] = dict(photons=float(a["photons"]), Tc=float(a["Tc"]), T_colour=float(a["T_colour"]),
                          fwhm_uv_ps=float(a["fwhm_uv"] * 1e12), fwhm_red_ps=float(a["fwhm_red"] * 1e12),
                          ne=float(a.get("ne_centre", 0)))
        print(json.dumps(dict(model=model, **out)), flush=True)
