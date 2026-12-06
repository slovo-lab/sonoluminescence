"""Water-temperature test (issue #17): photons at 2.5, 20 and 33 C for a given vapour-diffusivity factor.
Usage: python water_temperature.py <T: 2.5|20|33> <d_scale> [Pa factor] [pdiff 0|1] [alpha_T] [diffusivity exponent n in nD ~ T^n, default 0.7]
Environment KIN=<rate scale> switches on finite-rate dissociation (v0.13).
P_a, R0: stability limits as in Hilgenfeldt, Lohse & Moss, PRL 80, 1332 (1998) and cond-mat/0606359 Table I.
Water properties: Table I of Hilgenfeldt et al. (1998)."""
import sys, json, time
sys.path.insert(0, '.')
import profile as P
from water_temperature_cases import W
T, ds = sys.argv[1], float(sys.argv[2]); pa = float(sys.argv[3]) if len(sys.argv)>3 else 1.0
pdiff = len(sys.argv)>4 and sys.argv[4]=='1'; aT = float(sys.argv[5]) if len(sys.argv)>5 else 0.0
dx = float(sys.argv[6]) if len(sys.argv)>6 else 0.7
c = dict(W[T]); c['Pa_atm'] *= pa
r = P.run(f=26.5e3, cycles=2, d_scale=ds, pdiff=pdiff, alpha_T=aT, d_exp=dx, **c); import os
kin = float(os.environ.get('KIN', '0'))   # 0: equilibrium chemistry; >0: finite rate, value = rate scale
a = P.analyse(r, kinetics=kin > 0, rate_scale=kin or 1.0)
print(json.dumps(dict(T=T, d=ds, pa=pa, pdiff=pdiff, alpha_T=aT, d_exp=dx, kinetics=kin, photons=float(a['photons']), Tc=float(a['Tc']), Mach=float(a['Mach']), vap=float(a['vapour_frac']), Tcol=float(a['T_colour']))))
