# Water-temperature dependence of sonoluminescence in an open compressible model: sensitivity to trapped vapour and a quantified shortfall of thermal emission

**DRAFT, not reviewed.**
Anton Krugovov (slovo-lab); analysis, code and text prepared with Claude, an AI model by Anthropic (see *AI disclosure*).

> **Correction, 26 December 2026 (v0.25). The light in this text is wrong.** The ionic continuum was missing the statistical factor 2g₊/g₀ (12 for argon), which the Saha equation in the same code did contain. All photon numbers below are superseded; bubble dynamics, temperatures and vapour content are not affected. For the compressible model the shortfalls of 70, 440 and 170 are withdrawn; the corrected nominal values are about 5–8, 115–220 and 80–86 at 2.5, 20 and 33 °C. Details and what has not been recomputed: `results_audit.txt`.

## Abstract

We test whether an equilibrium (thermal) model of single-bubble sonoluminescence, given the published drive pressure and bubble radius, reproduces the measured dependence of the light on water temperature: 4.4·10⁶, 5.3·10⁵ and 1.2·10⁴ photons per flash at 2.5, 20 and 33 °C. Two open models are compared: one with uniform pressure inside the bubble, and a fully compressible one (Lagrangian hydrodynamics, dissociation and ionisation in the equation of state, electron heat conduction, viscosity, kinetic limit of condensation at the wall), verified on the Noh problem, with an energy balance closed to 0.1–0.5 % and grid-converged to 30 % at 20 and 33 °C. The compressible model gives about 6·10⁴, 1.2·10³ and 72 photons: 70, 440 and 170 times fewer than measured. The uniform-pressure model is closer at 2.5 °C only because it omits processes that reduce the light. The brightness is controlled by the amount of water vapour trapped at collapse: doubling the vapour diffusivity raises the light 19-fold at 20 °C and 7-fold at 33 °C, while electron conduction and viscosity change it by 10–30 %. No correction of the inputs that we tried (drive pressure or ambient radius matched to the measured expansion ratio) closes the gap; a stronger drive makes the bubble dimmer at 20 °C because it carries in more vapour. We also find that two published sets of the expansion ratio for the same experiments differ by up to 50 %. The conclusion is negative and specific: with published inputs, equilibrium emission is two to three orders of magnitude too dim in warm water, and no emission mechanism can be tested until the vapour content at collapse is known to about 30 %. The qualitative conclusions agree with earlier work; the contribution here is the quantification, the error control and the open code.

## 1. Introduction

Cooling the water from 33 to 2.5 °C raises the light of a sonoluminescing air bubble several hundred-fold [1, 2]. Hilgenfeldt, Lohse and Moss [3] explained the trend by the higher drive pressure that a stable bubble tolerates in cold water; their model was within a factor of about 7 at 20 °C. Vazquez and Putterman [15] measured the dependence on temperature and ambient pressure and concluded that water vapour trapped in the collapsing bubble is a key parameter; Yasui [16] reproduced the trend in simulations and attributed it to the smaller amount of vapour trapped in colder water. Compressible Navier–Stokes simulations with vapour, non-equilibrium condensation and chemistry showed that vapour limits the temperature at collapse [4, 5], and a full hydrochemical model with an optically thin emission model gave spectra that were too weak and pulses that were too short unless the drive was raised to 1.55–2.0 atm [17]. Whether the gas inside is compressed uniformly or by converging shocks has been disputed [6, 7].

In a previous note [8] we showed, for a uniform-pressure model, that the uncertainty of the inputs makes the absolute brightness a weak test. Here we ask a narrower question and try to answer it with a model whose own numerical error is controlled: *with the published inputs, does equilibrium emission reproduce the three measured points?* **What is and is not new.** A literature check (December 2026; web search, abstracts and open preprints, not a systematic review) shows that the three qualitative conclusions are already published: vapour controls the temperature dependence [15, 16]; thermal emission in a full hydrodynamic model with vapour is too weak [17]; and the two expansion-ratio data sets differ, which the authors of [3] themselves called puzzling. This note therefore claims no new mechanism. Its contribution is quantitative and methodological: (i) the three measured temperature points computed with one open code, with a stated grid-convergence and energy-balance error, which [17] does not report; (ii) the shortfall expressed as factors (70, 440, 170) and the sensitivity of the light to each process, in particular to vapour transport; (iii) the observation that a uniform-pressure model gives the wrong sign for the response to drive pressure; (iv) open code and data. We did not find a water-temperature sweep in a compressible model, but cannot exclude one.

## 2. Models

**Common.** Argon bubble (air at 20 % saturation, argon rectification assumed), drive 26.5 kHz. Keller–Miksis wall equation [9]. Hard-core argon equation of state. Heat conduction and vapour diffusion in the gas; water at the wall at fixed temperature and saturation pressure. Light: continuum emission (bremsstrahlung, recombination, optionally radiative attachment to H and O), ray-traced through the shells, 200–800 nm. All coefficients are fixed in advance; nothing is fitted to the light.

**Uniform-pressure model** (`profile.py`). Pressure uniform in the gas, radial profiles of temperature and vapour. Dissociation and ionisation are applied after the dynamics at fixed energy.

**Compressible model** (`lagrange.py`). One-dimensional spherical Lagrangian hydrodynamics with artificial viscosity [10], started from the uniform-pressure solution 30 ns before collapse (gas Mach number about 0.2). Dissociation of water and ionisation with continuum lowering enter the equation of state during the dynamics. Electron heat conduction and Navier–Stokes viscosity are included. The wall is coupled through the Keller–Miksis equation in the form that avoids differentiating the gas pressure [11]. Two points proved essential:

- *Wall layer.* A cold, dense, liquid-like layer of gas forms at the wall late in the collapse. The grid must be clustered at the wall to resolve it; on a uniform grid the minimum radius drifted with resolution.
- *Kinetic limit.* The condensation flux is limited by the rate at which molecules reach the wall (Hertz–Knudsen, accommodation coefficient 1), in series with diffusion. Without it, cells thinner than a mean free path absorb vapour faster than is physically possible.

**Verification.** Noh's converging-shock problem [12]: post-shock density 51.6, 58.8, 63.1 for 100, 200, 400 cells (exact 64). Energy balance over the last nanosecond before the minimum radius: residual 0.1–0.5 % of the energy change. Ten nanoseconds before collapse the two models agree within 5 %.

## 3. Inputs and data

Drive pressure and ambient radius at the stability limit: 1.40 atm and 4.5 µm (2.5 °C), 1.30 atm and 3.9 µm (20 °C), 1.24 atm and 3.5 µm (33 °C) [3, 13]; water properties from Table I of [3]. Stated experimental accuracy: ±0.05 atm and ±0.25 µm [2]. Measured photon numbers were digitised from Fig. 1 of [3] (open symbols, data of Barber et al.); the reading error is about 10 %.

## 4. Results

### 4.1 Convergence

Photons per flash, vapour diffusivity ×2, full physics:

| Cells | 50 | 100 | 200 | 400 |
|---|---|---|---|---|
| 20 °C | 8.2·10⁴ | 3.8·10⁴ | 2.7·10⁴ | 2.3·10⁴ |
| 33 °C | – | 1.3·10³ | 4.8·10² | 5.0·10² |

At 20 and 33 °C the light at 400 cells is within 30 % of that at 200. At 2.5 °C it is not converged: with the same vapour content the minimum radius lies between 0.74 and 0.85 µm and the light between 2.4·10⁵ and 1.05·10⁶, depending on the grid and on the viscous term. We report that point as a range.

At 200 cells and more, a spike about 3 ps long appears at the moment a converging shock reaches the centre (peak temperature above 10⁵ K in a vanishing volume). Its peak grows with resolution; its photon content is small at 2.5 and 20 °C and visible at 33 °C. Cells there are a few nanometres thick, comparable to the mean free path, so the continuum description is at its limit. No such spike has been reported experimentally.

### 4.2 Comparison with experiment

| Photons per flash | 2.5 °C | 20 °C | 33 °C |
|---|---|---|---|
| Experiment [1, 3] | 4.4·10⁶ | 5.3·10⁵ | 1.2·10⁴ |
| Uniform-pressure model | 1.9·10⁶ | 1.1·10⁴ | 45 |
| Compressible model (400 cells) | ~6·10⁴ | 1.2·10³ | 72 |
| Compressible, vapour diffusivity ×2 | 2.4·10⁵ – 1.05·10⁶ | 2.3·10⁴ | 5.1·10² |
| Vapour at collapse, compressible (×1 / ×2) | 3.4 / 1.4 % | 7.6 / 3.5 % | 13.3 / 6.5 % |

![Photons per flash against water temperature](fig2_en.png)

The compressible model is 70, 440 and 170 times below experiment. The ratio of the light at 2.5 and 20 °C is about 50 (measured 8.3); at 20 and 33 °C it is 17 (measured 44).

### 4.3 What changes the light

At 20 °C, 100 cells (before the kinetic limit was introduced; factors relative to the previous line):

| Step | Photons | Factor |
|---|---|---|
| Uniform pressure | 1.1·10⁴ | |
| Compressible gas, same equation of state | 3.5·10³ | ×0.32 |
| + dissociation and ionisation during the dynamics | 1.3·10³ | ×0.4 |
| + electron heat conduction | 1.5·10³ | ×1.1 |
| without viscosity | 1.2·10³ | ×0.8 |

Compressibility dims the light because the pressure at the wall rises ahead of the mean pressure and stops the collapse earlier (minimum radius 0.59 → 0.65 µm). Vapour transport dominates everything else: doubling the diffusivity gives ×19 at 20 °C and ×7 at 33 °C (400 cells). Radiative attachment adds ×1.4 at 20 °C and ×2.5 at 33 °C.

Even with four times the diffusivity the light at 2.5 °C saturates near 1.3·10⁶ (100 cells), a factor 3 below experiment: the cold-water gap is not only vapour.

### 4.4 Can the inputs be wrong?

The measured expansion ratio R_max/R_0 is the most direct check of the inputs. The models give 11.0, 9.9, 9.6 at the three temperatures. One published set gives 15.0, 13.5, 10.5 and another 14.0, 9.0, 7.0 for the same experiments (both reproduced in Fig. 3 of [3]): they differ from each other by up to 50 %. The authors of [3] already noted this as puzzling; we add only that neither set is reproduced with the nominal inputs.

- Matching the larger set by the drive pressure requires 1.42 atm at 20 °C (2.4 standard uncertainties above the stated value). In the compressible model the light then *falls* from 1.5·10³ to 6.8·10² (100 cells), because the larger bubble carries in more vapour (6.8 → 10.6 %). The uniform-pressure model predicts a six-fold rise for the same change, the wrong sign.
- Matching by a smaller ambient radius cannot reach 13.5 at 20 °C and reduces the light.

### 4.5 Can a lowered ionisation potential close the gap?

Experiments on xenon bubbles in sulfuric acid indicate an opaque, strongly ionised plasma and an ionisation potential lowered by at least 75 % [19]. We made three tests (compressible model, 200 cells, nominal transport).

- *A fixed fractional lowering* of all ionisation potentials. At 40 % the model gives 1.9·10⁶, 8.7·10⁴ and 1.2·10⁴ photons (0.42, 0.16 and 1.0 of experiment) with flash widths of about 300, 62 and 34 ps, equal in the ultraviolet and the red. This is a fit, and independent data exclude it as a density-driven effect: the threshold of liquid argon at a higher density is lowered by only 12 %, and the electron density measured in a dim argon bubble in sulfuric acid [20] is reproduced by the Saha equation with no lowering at all (effective ionisation energy 16.5 eV, 14.7–18.3 eV over the temperature uncertainty), whereas a 40 % lowering would give 38 times more electrons.
- *Stewart–Pyatt lowering* (the model default) has a single, weakly ionised solution at all states reached here.
- *Debye–Hückel lowering capped at the ion-sphere value*, without free parameters, has a transition: at the collapse density in water the weakly ionised state disappears near 14,500 K, while at the density of the acid bubble nothing changes, in agreement with [20]. In the hydrodynamics this gives 4.4·10⁵, 4.1·10³ and 174 photons: seven times more at 2.5 °C, two to three times more at 20 and 33 °C, where the gain comes from the unconverged focus spike. A first-principles study has questioned such a transition for pure argon [21].

In warm water most of the gas is at 8,000–10,000 K, below any ionisation transition. Lowering the ionisation potential within the limits set by independent data does not close the gap there.

## 5. Discussion

1. *Negative result.* With published inputs, an equilibrium argon–vapour bubble emitting thermal continuum is two to three orders of magnitude too dim at 20 and 33 °C. Adding physics to the hydrodynamics made the gap larger, not smaller. This agrees with [17], where an optically thin model in a full hydrochemical simulation could approach measured spectra only with drive pressures of 1.55–2.0 atm, and suggested an optically thick core as a way out; we have not tested that.
2. *Vapour first.* Light changes by an order of magnitude per factor 2 in vapour transport, and by tens of per cent for electron conduction or viscosity. A model must predict the vapour content at collapse to about 30 % before any statement on the emission mechanism can be tested. The accommodation coefficient, taken here as 1, can only increase the trapped vapour; non-equilibrium condensation was already identified as a cause of vapour trapping in [4], and [17] reports higher temperatures for a coefficient of 0.4 than for a temperature-dependent one.
3. *Uniform pressure misleads.* It is closer to the data at 2.5 °C by omission, and it gives the wrong sign for the response to drive pressure at 20 °C.
4. *Data.* The two expansion-ratio sets disagree by more than their use as model input allows; the photon numbers used here come from a figure in a theory paper. A new measurement of light, flash width, R_max and R_0 on the same bubble at several water temperatures would be decisive. The flash width is a candidate probe of vapour: in the model it grows from tens of picoseconds in warm water to hundreds in cold water, within the measured range of about 40–350 ps [14, 18], but our widths are not yet converged.

## 6. Limitations

- 2.5 °C is not grid-converged; the shock-focus spike is not converged anywhere.
- The viscous term behaves irregularly at 2.5 °C on the finest grids; the artificial-viscosity coefficient does not matter (±20 %).
- Hard-core equation of state for the liquid-like wall layer; fixed wall temperature; equilibrium chemistry and ionisation; pure argon.
- Several tables mix runs made before and after the kinetic limit was introduced (marked in the text); the trends are the same, the absolute values differ by up to a factor 2.
- Published inputs are stability limits from a model [3, 13], not per-point measurements.
- The first results of this study were reported before convergence was established and had to be withdrawn; the record is in issue #17 of the repository.

## Code and data

https://github.com/slovo-lab/sonoluminescence, branch `water-temperature`: `profile.py`, `lagrange.py`, `eos_table.py`, `job.py`; all numbers in `results_compressible.txt`, `results_h1_candidates.txt`, `results_water_temperature.txt`.

## AI disclosure

The models, the numerical experiments and this text were produced by Claude (Anthropic) under the direction of the author, who set the goals, required the critical reviews after each step and takes responsibility for the content. No part of the work has been peer reviewed.

## References

*Checked on 6 December 2026 against publisher pages, abstract databases or arXiv: 1–7, 12–21 (journal, volume, first page, year). Not checked in this pass: 9, 10 and the first page of 11.*

1. B. P. Barber, C. C. Wu, R. Löfstedt, P. H. Roberts, S. J. Putterman, Phys. Rev. Lett. 72, 1380 (1994).
2. B. P. Barber, R. A. Hiller, R. Löfstedt, S. J. Putterman, K. R. Weninger, Phys. Rep. 281, 65 (1997).
3. S. Hilgenfeldt, D. Lohse, W. C. Moss, Phys. Rev. Lett. 80, 1332 (1998); arXiv:chao-dyn/9801012.
4. B. D. Storey, A. J. Szeri, Proc. R. Soc. Lond. A 456, 1685 (2000).
5. R. Toegel, B. Gompf, R. Pecha, D. Lohse, Phys. Rev. Lett. 85, 3165 (2000).
6. W. C. Moss, D. B. Clarke, D. A. Young, Science 276, 1398 (1997).
7. V. Q. Vuong, A. J. Szeri, Phys. Fluids 8, 2354 (1996).
8. A. Krugovov, "Can the brightness of single-bubble sonoluminescence test a model?", draft, same repository (`paper/preprint.en.md`).
9. J. B. Keller, M. Miksis, J. Acoust. Soc. Am. 68, 628 (1980).
10. J. von Neumann, R. D. Richtmyer, J. Appl. Phys. 21, 232 (1950).
11. A. Prosperetti, A. Lezzi, J. Fluid Mech. 168, 457 (1986).
12. W. F. Noh, J. Comput. Phys. 72, 78 (1987).
13. W.-K. Tse, P. T. Leung, Phys. Rev. E 73, 056302 (2006); arXiv:cond-mat/0606359.
14. B. Gompf, R. Günther, G. Nick, R. Pecha, W. Eisenmenger, Phys. Rev. Lett. 79, 1405 (1997).
15. G. E. Vazquez, S. J. Putterman, Phys. Rev. Lett. 85, 3037 (2000).
16. K. Yasui, Phys. Rev. E 64, 016310 (2001).
17. L. Yuan, Phys. Rev. E 72, 046309 (2005); arXiv:physics/0501041.
18. R. A. Hiller, S. J. Putterman, K. R. Weninger, Phys. Rev. Lett. 80, 1090 (1998).
19. B. Kappus, S. Khalid, S. Putterman, Phys. Rev. Lett. 111, 234301 (2013).
20. D. J. Flannigan, S. D. Hopkins, C. G. Camara, S. J. Putterman, K. S. Suslick, Phys. Rev. Lett. 96, 204301 (2006).
21. "First-principles investigation to ionization of argon under conditions close to typical sonoluminescence experiments", Sci. Rep. 6, 20623 (2016) (authors to be added).
