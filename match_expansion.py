"""Issue #17: find the drive P_a (R0 fixed) or the ambient radius R0 (P_a fixed) that reproduces
a measured expansion ratio Rmax/R0, then compute the light.
Usage: python match_expansion.py <T: 2.5|20|33> <target Rmax/R0> <pa|r0> [d_scale]"""
import sys, json
sys.path.insert(0, '.')
import profile as P
from water_temperature_cases import W

T, target, mode = sys.argv[1], float(sys.argv[2]), sys.argv[3]
ds = float(sys.argv[4]) if len(sys.argv) > 4 else 1.0
c = dict(W[T])


def ratio(c):
    r = P.run(f=26.5e3, cycles=2, d_scale=ds, **c)
    return P.analyse(r, emission=False)['Rmax'] / c['R0'], r


key = 'Pa_atm' if mode == 'pa' else 'R0'
lo, hi = (c[key], c[key] * 1.25) if mode == 'pa' else (c[key] * 0.5, c[key])
for _ in range(9):
    mid = 0.5 * (lo + hi); c[key] = mid
    q, r = ratio(c)
    if (q < target) == (mode == 'pa'):
        lo = mid
    else:
        hi = mid
c[key] = 0.5 * (lo + hi)
q, r = ratio(c)
a = P.analyse(r)
print(json.dumps(dict(T=T, mode=mode, target=target, d=ds, Pa=c['Pa_atm'], R0=c['R0'], ratio=q,
                      photons=float(a['photons']), Tc=float(a['Tc']), vap=float(a['vapour_frac']))))
