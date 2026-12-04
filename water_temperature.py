"""Water-temperature test (issue #17): photons at 2.5, 20 and 33 C for a given vapour-diffusivity factor.
Usage: python water_temperature.py <T: 2.5|20|33> <d_scale> [Pa factor]
P_a, R0: stability limits as in Hilgenfeldt, Lohse & Moss, PRL 80, 1332 (1998) and cond-mat/0606359 Table I.
Water properties: Table I of Hilgenfeldt et al. (1998)."""
import sys, json, time
sys.path.insert(0, '.')
import profile as P
W = {'2.5': dict(R0=4.5e-6, Pa_atm=1.400, pv=734.0, Tw=275.65, mu_w=1.66e-3, sigma_w=0.0753, c_l=1414.0, rho_l=1000.0),
     '20':  dict(R0=3.9e-6, Pa_atm=1.300, pv=2339.0, Tw=293.15, mu_w=1.01e-3*0.998, sigma_w=0.0728, c_l=1483.0, rho_l=998.0),
     '33':  dict(R0=3.5e-6, Pa_atm=1.240, pv=5034.0, Tw=306.15, mu_w=0.75e-3*0.995, sigma_w=0.0707, c_l=1516.0, rho_l=995.0)}
T, ds = sys.argv[1], float(sys.argv[2]); pa = float(sys.argv[3]) if len(sys.argv)>3 else 1.0
c = dict(W[T]); c['Pa_atm'] *= pa
r = P.run(f=26.5e3, cycles=2, d_scale=ds, **c); a = P.analyse(r)
print(json.dumps(dict(T=T, d=ds, pa=pa, photons=float(a['photons']), Tc=float(a['Tc']), Mach=float(a['Mach']), vap=float(a['vapour_frac']), Tcol=float(a['T_colour']))))
