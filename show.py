import json, glob, sys
for f in sorted(glob.glob('jobs/%s*.json' % (sys.argv[1] if len(sys.argv) > 1 else ''))):
    d = json.load(open(f)); c = d['compressible']; e = d.get('energy', {})
    print('%-12s T%-4s N%-4d %s st%s Pa%.3f D%.1f IP-%.0f%% %s | photons %.3g Rmin %.3f Tmax %.0f fwhm %.0f/%.0f ps Tcol %.0f | vap %.4f | Edefect %.2g%% heat/work %.3f' % (
        d['name'], d['T'], d['N'], d['flags'], d.get('stretch'), d.get('Pa_atm', 0), d.get('d_scale', 1), 100*d.get('ip_frac', 0), d.get('ip_model', 'sp'), c['photons'], c['Rmin'] * 1e6, c['Tmax'],
        c.get('fwhm_uv_ps', 0), c.get('fwhm_red_ps', 0), c.get('T_colour', 0), c['vap']*1, 100 * e.get('defect_rel', 0), e.get('heat', 0) / e.get('work', 1)), ('| attach %.3g fwhm %.0f/%.0f Tcol %.0f' % tuple(d['attachment'][k] for k in ('photons','fwhm_uv_ps','fwhm_red_ps','T_colour'))) if 'attachment' in d else '')
