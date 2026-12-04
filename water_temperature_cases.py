"""Cases for the water-temperature test (issue #17): P_a, R0 at the stability limit and water constants
(Table I of Hilgenfeldt, Lohse & Moss, PRL 80, 1332, 1998)."""
W = {'2.5': dict(R0=4.5e-6, Pa_atm=1.400, pv=734.0, Tw=275.65, mu_w=1.66e-3, sigma_w=0.0753, c_l=1414.0, rho_l=1000.0),
     '20':  dict(R0=3.9e-6, Pa_atm=1.300, pv=2339.0, Tw=293.15, mu_w=1.01e-3*0.998, sigma_w=0.0728, c_l=1483.0, rho_l=998.0),
     '33':  dict(R0=3.5e-6, Pa_atm=1.240, pv=5034.0, Tw=306.15, mu_w=0.75e-3*0.995, sigma_w=0.0707, c_l=1516.0, rho_l=995.0)}
