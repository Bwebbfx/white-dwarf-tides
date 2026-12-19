# Verification plan: rotating dynamical tides in white dwarfs

Dec 19, 2026 · Brandon Webb

## Purpose

Eight checks below decide whether the version 2 results on rotating white-dwarf tides are ready to submit. The plan is for an astrophysicist who works on stellar tides and has not seen the work.

Every number here came from code Claude wrote in one session. No person and no independent code has checked any of it yet.

Run checks 1–4 first, because every later result rests on them. Each check names the case to rerun, the reference value from this work, and the agreement that counts as a pass.

## Claims to verify

Claim 1 is what a paper would lead with; the others support or qualify it. Numbers are for the baseline model unless stated: 0.6 M☉ carbon–oxygen white dwarf, Tc = 10⁷ K, composition transitions 0.02 dex wide.

| # | Claim | Reference value | Checks |
| --- | --- | --- | --- |
| 1 | With the full Coriolis force, the retrograde torque at q = 2–5 is far larger than the traditional approximation (TAR) gives | Full: 1.5–4.5% of the non-rotating torque. TAR: 10⁻² to 10⁻⁶ of it. ω̂ = 0.01–0.05 | 3, 4, 5 |
| 2 | Spin-down at P\_s/P\_orb = 0.6–0.8 is much faster than the TAR predicts | 20 to 5×10⁵ times faster for P\_orb = 10–40 min | 4, 6 |
| 3 | With the full Coriolis force, the r-wave torque needs no choice of inner boundary and stays large | 1.3–1.5×10³ times the non-rotating torque at q = 10–20, ω̂ < 0.025; 1.8–2.9 times the TAR value | 4, 7 |
| 4 | How sharp the composition steps are sets the low-frequency torque more than rotation does | Hot diffusive-equilibrium model: about 10⁻⁶ of the baseline at ω̂ = 0.005–0.02 | 2, 5 |
| 5 | Under the TAR, the retrograde g-wave torque falls as q^−p at large q | p = 1.4 ± 0.1 with all forcing terms; 3.5 ± 0.2 without the new terms | 3 |
| 6 | The new forcing terms of Fuller & Lai 2014 (eqs 20–21) change the torque by more than ×2 beyond a threshold q | q ≈ 1.1 retrograde; q ≈ 8.6 prograde. Keeping only one of the two terms overestimates the retrograde torque by up to 10⁵ | 3 |
| 7 | The overlap g is zero without rotation, not l(l+1) as the original brief stated | g = 0 at q = 0 | 1 |

Claim 1 has a mechanism behind it. At large q the TAR torque is launched at the inner turning point in the degenerate core, where N = ω < 2Ω\_s, so the approximation fails exactly where that torque is made.

## Materials and conventions

This repository holds the code, models, results and figures. The README at its root explains how to build and run it.

- wdmodel/ builds the white-dwarf models (MESA was not available). The equation of state includes relativistic Fermi–Dirac electrons, ions, a liquid Coulomb term and radiation.
- models/ holds the models as .npz files in cgs units, plus the diffusive-equilibrium builder (diffeq.py, build\_de.py).
- code/ holds the Hough solver (hough.py), the TAR radial solver (tidesolve.c, tides.py) and the full-Coriolis solver (tidecore.c, corehyb.py).
- out/ holds every scan and table behind the report; figs/ holds the report figures; docs/report/ holds the report itself.

Run `./build.sh` to compile both C libraries, then `python3 check_install.py` from code/ to confirm the reference values in checks 1, 2 and 4.

| Model | Core | Tc (K) | Composition steps | R (10⁸ cm) | ω\_dyn (s⁻¹) |
| --- | --- | --- | --- | --- | --- |
| co06\_hot\_w002 (baseline) | 0.6 M☉ C/O | 1×10⁷ | tanh, 0.02 dex, at log(1−m/M) = −2 (C/O→He) and −4 (He→H) | 9.17 | 0.321 |
| co06\_hot\_de | 0.6 M☉ C/O | 1×10⁷ | diffusive equilibrium: C/He centred at −2.40, equivalent width 0.28 dex; He/H at −4.14, 0.13 dex | 9.13 | 0.323 |
| co06\_warm\_w002 | 0.6 M☉ C/O | 4×10⁶ | as baseline | 8.85 | 0.339 |
| co06\_warm\_de | 0.6 M☉ C/O | 4×10⁶ | diffusive equilibrium: C/He at −2.13, 0.15 dex; He/H at −4.06, 0.09 dex | — | — |
| he03\_w002 | 0.3 M☉ He | 1×10⁷ | He→H at log(1−m/M) = −3, 0.02 dex | 15.5 | 0.103 |

Conventions used throughout:

- Perturbations go as exp(imφ − iωt) with ω > 0 in the rotating frame. The spin parameter is q = 2Ω\_s/ω. m = +2 is prograde; m = −2 is retrograde, which applies when the white dwarf spins faster than the orbit.
- Frequencies are ω̂ = ω/√(GM/R³). The torque is T = T₀ F(ω̂) with T₀ = G M′² R⁵/a⁶, as in Fuller & Lai 2012 eqs 42–43.
- The physical field is the complex amplitude plus its conjugate (2 Re), as in Fuller & Lai 2012. The angular-momentum flux is J̇ = 2m r² Im(δP\* ξ\_r), and F includes W₂₂² = 3π/10.
- The outer boundary is an outgoing-wave condition at 0.99R. The Cowling approximation and rigid rotation are assumed; centrifugal distortion is ignored.
- F varies by several decades within narrow frequency windows. Compare geometric means over a window, or the upper envelope of refined peaks, never single frequencies.

## Check 1: Hough eigenvalues and overlaps

Pass if λ agrees to 5 significant digits, and h and g to 4, with an independent solver of Laplace’s tidal equation. Internally this already passes: a spectral solver and a shooting solver agree to 6–7 digits. Nobody outside this work has checked it.

Compute λ, h and g for the four branches at the values of q below. GYRE’s main executable solves Laplace’s tidal equation under the TAR ([GYRE rotation docs](https://gyre.readthedocs.io/en/v9.0/ref-guide/osc-equations/rot-effects.html)), so its λ can be compared directly. The overlaps need the reviewer’s own quadrature.

Normalisation: the Hough function H satisfies ∫|H|² dΩ = 1, and h is its projection on Y₂ᵐ, taken ≥ 0. g uses the adjoint form g = q m s₂ − 4q Q₃ τ₃, which equals Fuller & Lai 2014 eq. A18. Branch labels follow Lee & Saio.

| Branch | m | q | λ | h | g |
| --- | --- | --- | --- | --- | --- |
| Prograde k = 0 (Kelvin) | +2 | 0 | 6 | 1 | 0 |
| Prograde k = 0 | +2 | 1 | 4.88011 | 0.99751 | 1.87543 |
| Prograde k = 0 | +2 | 10 | 4.10164 | 0.80960 | 15.83492 |
| Retrograde k = 0 | −2 | 1 | 11.1290 | 0.96961 | −2.90884 |
| Retrograde k = 0 | −2 | 10 | 865.81 | 0.03858 | −150.41202 |
| Retrograde k = 2 | −2 | 0 | 20 | 0 | 0 |
| Retrograde k = 2 | −2 | 1 | 41.3329 | 0.21501 | −0.64502 |
| Retrograde k = 2 | −2 | 10 | 4856.03 | 0.01035 | −226.26752 |
| r-wave k = −2 | −2 | 10 | 0.269943 | 0.90339 | −3.80755 |

Limits the solver should also reach:

- Prograde k = 0: λ → 4 as q → ∞.
- Retrograde k = 0: λ/q² → 9.
- r-wave k = −2: λ = 0 exactly at q = 6, and λ → 4/9 as q → ∞. A second r-branch (k = −4) has λ > 0 for q > 15.
- All branches should match the large-q expansions of [Townsend 2020](https://arxiv.org/abs/2006.12596).

Truncation: 200 Legendre terms converge up to q = 50; q = 100 needs at least 300.

## Check 2: Non-rotating baseline against Fuller & Lai 2012

This check is open, and a referee will look at it first. The baseline matches Fuller & Lai 2012’s fit F ≈ 20 ω̂⁵ within a factor of 3 only for 0.01 ≲ ω̂ ≲ 0.045. Its envelope rises as ω̂^(6.6 ± 0.2), not ω̂⁵.

Reference envelope (maxima of refined resonance peaks, outgoing boundary at 0.99R):

| ω̂ | F envelope, baseline | Ratio to 20 ω̂⁵ |
| --- | --- | --- |
| 0.0039 | 6.9×10⁻¹³ | 0.04 |
| 0.0113 | 1.4×10⁻⁹ | 0.38 |
| 0.0256 | 3.3×10⁻⁷ | 1.5 |
| 0.0428 | 3.2×10⁻⁶ | 1.1 |

The level depends strongly on step width. Steps 0.15 dex wide give 10⁻⁷ to 0.05 of the fit (slope 10.4); steps 0.005 dex wide give 0.8–190 times it (slope 7.7). Moving the outer boundary from 0.99R to 0.97R changes log F by only 0.01–0.03 (median).

What to run:

1. Confirm conventions against Fuller & Lai 2012: the 2 Re field, T₀, W₂₂² and F = 3k₂/(2Q). A slip of ×2–4 would move the agreement window.
2. Recompute the non-rotating F(ω̂) for the baseline over ω̂ = 0.003–0.15 with an independent forced-response code. gyre\_tides handles non-rotating forcing but was built for stars where radiative damping dominates ([Sun, Townsend & Guo 2023](https://arxiv.org/abs/2301.06599)). Confirm it can impose an outgoing-wave condition at 0.99R before relying on it.
3. Build a MESA white dwarf with element diffusion, as close to Fuller & Lai’s as possible, and rerun.

Pass: in a matched model, the envelope agrees with Fuller & Lai within ×2 over ω̂ = 0.005–0.05. If the slope stays near 6.6, the paper must report and explain the disagreement.

## Check 3: Rotating torque under the traditional approximation

This needs an independently written TAR forced-response code, because GYRE cannot do it. As of its 7.0 documentation, gyre\_tides includes only the Doppler shift from rotation ([GYRE tidal rotation docs](https://gyre.readthedocs.io/en/v7.0/ref-guide/tidal-equations/rot-effects.html)). The fastest route is a fresh implementation of Fuller & Lai 2014 eqs 20–21 by someone who has not read code/tidesolve.c, or Fuller’s own code if he will share it.

Reference values: geometric mean of F over ω̂ = 0.01–0.05, baseline model, all forcing terms. The non-rotating value over the same window is 7.97×10⁻¹⁰.

| Case | F under TAR |
| --- | --- |
| Prograde, q = 0.5 | 1.18×10⁻⁹ |
| Prograde, q = 2 | 1.69×10⁻⁹ |
| Prograde, q = 5 | 2.72×10⁻⁹ |
| Retrograde, q = 2 | 8.15×10⁻¹² |
| Retrograde, q = 3.4 | 6.0×10⁻¹⁶ |
| Retrograde, q = 5 | 4.2×10⁻¹⁴ (5.29×10⁻¹² without the new terms) |

Also reproduce:

- **New forcing terms.** The ratio of F with the new terms to F without them is 1.85 at q = 1, 0.14 at q = 2, 3×10⁻⁵ at q ≈ 3.4 and 0.004–0.012 for q = 5–20 (retrograde k = 0). For prograde k = 0 it passes 2 at q ≈ 8.6 and reaches 5.1 at q = 20. For r-waves it is 0.18–0.25 throughout.
- **Large-q exponent.** Fit F ∝ q^−p to the envelope of refined peak maxima over 0.02 < ω̂ < 0.06, using q ≥ 6. Expected p: 1.4 ± 0.1 with all terms over the full star; 3.5 ± 0.2 without the new terms; 6.8 ± 0.3 with forcing switched off below 0.6R and no new terms. The analytic h²λ^(−5/2) law gives 8.2.
- **Where the large-q torque comes from.** At fixed ω̂, the torque per unit forcing stops depending on λ above λ ≈ 60. The wave is then launched where N rises through ω in the core (r ≈ 0.2R at ω̂ = 0.05), not at the C/He step.
- **r-wave inner condition.** Moving the inner radius from 10⁻⁴R to 10⁻³R changes F by at most 12%. Changing the inner condition itself (positive Frobenius root, rigid or free) changes it by ×0.02 to ×400.

Pass: geometric means within ×2, exponents within ±0.3, and thresholds within 20%.

## Check 4: Full-Coriolis solver

This is the novel part and the one most likely to hide an error. Claims 1–3 rest on it.

How it works: inside r\_m = 0.97R, the response is expanded in L = 24 even-parity spherical harmonics with every Coriolis term kept, including the sinθ terms the TAR drops. At r\_m it is matched through the Hough basis to a TAR solution out to 0.99R, where the outgoing-wave condition applies. Rayleigh friction (γ = 0.003ω) below 0.78R absorbs waves trapped in the core. The torque is the outgoing flux at 0.99R; frictional losses in the core are excluded because they scale with γ.

Internal tests that already pass:

- With the sinθ terms switched off, the solver reproduces the Hough-by-Hough TAR solver to 4–5 digits.
- At q = 0.5 (slow rotation) full and TAR agree to 1%.
- Changing the starting radius (10⁻⁴ to 10⁻³R) or the starting vectors changes F by less than 0.1%.
- Core dissipation scales with γ in all three cases tested, so no wave attractor is being resolved.

Convergence, retrograde q = 5, geometric mean over ω̂ = 0.02–0.04 (final settings give 1.37×10⁻¹⁰):

| Change from final settings | F |
| --- | --- |
| L = 32 instead of 24 | unchanged |
| γ = 0.001ω | 1.72×10⁻¹⁰ |
| No friction | 2.20×10⁻¹⁰ |
| Friction below 0.6R instead of 0.78R | 1.48×10⁻¹⁰ |
| Matching at 0.985R instead of 0.97R | 1.37×10⁻¹⁰ |

Known weak point: the matching radius. Matching at 0.75–0.93R inflated the torque by up to ×30, because the interface itself launches waves. Only pushing it to 0.97R gave converged results. A reviewer should confirm that the TAR is valid above 0.97R (2Ω\_s ≪ N there) for every case used.

Reference cases (baseline, geometric means; non-rotating F is 7.97×10⁻¹⁰ over ω̂ = 0.01–0.05 and 1.45×10⁻¹¹ over 0.004–0.025):

| Case | ω̂ window | F full Coriolis | F TAR |
| --- | --- | --- | --- |
| Retrograde, q = 2 | 0.01–0.05 | 1.20×10⁻¹¹ | 8.15×10⁻¹² |
| Retrograde, q = 3.4 | 0.01–0.05 | 2.37×10⁻¹¹ | 6.0×10⁻¹⁶ |
| Retrograde, q = 5 | 0.01–0.05 | 3.54×10⁻¹¹ | 4.2×10⁻¹⁴ |
| Prograde, q = 5 | 0.01–0.05 | 1.03×10⁻⁹ | 2.72×10⁻⁹ |
| r-waves, q = 10 | 0.004–0.025 | 2.19×10⁻⁸ | 7.51×10⁻⁹ |
| r-waves, q = 20 | 0.004–0.025 | 1.89×10⁻⁸ | 1.06×10⁻⁸ |

![From q = 3, the TAR sits 400–6,000× below the full-Coriolis torque](verification_plan_figs/torque_vs_q.png)

*Data: out/largeq\_full\_w002.pkl · retrograde forcing, q = 1–10, same solver in full and TAR modes.*

The two methods agree within ×3 up to q = 2. The gap opens at q = 3, where the TAR torque comes from the core turning point that the TAR cannot describe.

Independent method: a global two-dimensional solve with no shooting, orthogonalisation or matching, keeping the full Coriolis force out to 0.99R. Examples are Chebyshev collocation in radius with spherical harmonics in latitude, or the 2D implicit finite differences of [Savonije & Papaloizou 1997](https://arxiv.org/abs/astro-ph/9706186).

Pass: the six reference cases agree within ×3, and the retrograde values at q = 2–5 stay at least 100 times above the TAR values.

## Check 5: Composition sensitivity

The composition steps change the torque more than any rotation effect, so the absolute numbers in this work are only as good as the step profiles. The diffusive-equilibrium models balance gravity, the electron electric field, ion partial pressure and an ionic Coulomb term. They treat C and O as one species and neglect thermal diffusion.

Non-rotating torque, geometric means:

| Model | ω̂ = 0.005–0.02 | ω̂ = 0.02–0.08 |
| --- | --- | --- |
| Baseline, 0.02 dex steps | 1.9×10⁻¹¹ | 1.0×10⁻⁸ |
| Smooth, 0.15 dex steps | 4.4×10⁻¹³ | 7.7×10⁻⁸ |
| Hot diffusive equilibrium | 1.9×10⁻¹⁷ | 1.8×10⁻⁸ |
| Warm diffusive equilibrium | 2.3×10⁻¹² | 2.0×10⁻⁶ |

In the 0.3 M☉ helium white dwarf, diffusive equilibrium gives about 4×10⁻⁵ of the sharp model’s torque at ω̂ ≈ 0.01.

Full Coriolis in the hot diffusive-equilibrium model (ω̂ = 0.01–0.05; non-rotating value 2.73×10⁻¹²):

| Case | F full Coriolis | F TAR |
| --- | --- | --- |
| Retrograde, q = 3.4 | 4.3×10⁻¹³ | 6.0×10⁻¹⁷ |
| Retrograde, q = 5 | 2.0×10⁻¹⁴ | 1.7×10⁻¹⁵ |
| Retrograde, q = 10 | 1.33×10⁻⁸ | 1.33×10⁻⁹ |
| Prograde, q = 2 | 1.03×10⁻¹⁰ | 5.0×10⁻¹¹ |

What to run:

1. Compare the step profiles with MESA white-dwarf models that include time-dependent element diffusion, at the same mass and temperature. The hot model’s C/He step is centred at log(1−m/M) = −2.40 with an equivalent width of 0.28 dex.
2. Check whether diffusion has time to reach equilibrium at these cooling ages. If not, the real steps lie between the baseline and the diffusive-equilibrium profiles.
3. Rerun checks 2 and 4 in the MESA models.
4. Build the cool (Tc = 2×10⁶ K) diffusive-equilibrium model, which failed here because the H/He step became too sharp for the solver.

Pass: in every composition model, the full-Coriolis retrograde torque at q = 2–5 stays at least 10 times above the TAR value. The paper should then quote spin-down times as a range across composition models.

## Check 6: Spin-down timescales

Once checks 3 and 4 pass, this is arithmetic, but two cells behave oddly and need an explanation.

The timescale is t\_sd = I(Ω\_s − Ω)/(T₀F) for the baseline model, with I = 1.62×10⁵⁰ g cm² and a 0.6 M☉ companion. For orbital frequency Ω and spin Ω\_s = Ω/x, where x = P\_s/P\_orb, the forcing frequency is ω = 2(Ω\_s − Ω) and q = Ω\_s/(Ω\_s − Ω). F is the geometric mean over 11 frequencies spanning ±5% of ω.

![Full Coriolis speeds up spin-down 400–530,000× at P_s/P_orb = 0.7–0.8](verification_plan_figs/spindown_speedup.png)

*Data: out/spindown\_full\_w002.pkl · 20 cells: orbital periods 5–40 min, P\_s/P\_orb = 0.5–0.9.*

The gain is concentrated in the weak band (q = 3.3–5). At x = 0.5 and 0.9 the two methods mostly agree within ×4.

Cells that need an explanation:

- **P\_orb = 5 min, x = 0.5 (q = 2, ω̂ = 0.13).** Here the TAR torque is 770 times the full-Coriolis one (t\_sd = 99 yr against 7.6×10⁴ yr), the opposite of the trend. It may be a TAR resonance falling inside the narrow window; this has not been checked.
- **P\_orb = 5 min, x = 0.9.** Full Coriolis is 20 times faster here, against 1.5–1.9 at the longer periods.

At 5 min the spin reaches 0.07–0.13 Ω\_dyn, so the centrifugal distortion this work ignores starts to matter. The P\_orb = 5 min row should be quoted with that caveat or dropped.

What to run:

1. Recompute every cell from the F values of checks 3 and 4.
2. Widen the window to ±10% and ±20% to test whether the ratios hold; F swings by decades within a few per cent of ω.
3. Repeat with the diffusive-equilibrium models from check 5, which lengthen the low-frequency entries by up to 10⁶.

Pass: each timescale within ×3 of the reference for the same F, and the ratio stays above 20 for x = 0.6–0.8 at P\_orb = 10–40 min in the wider windows.

## Check 7: r-wave damping and reflection

The outgoing-wave condition is not justified for r-waves at longer orbital periods, so claim 3 is a frequency-averaged estimate until this check is done. Waves that neither break nor damp before the surface reflect and form standing modes, and the torque becomes resonant.

Radiative damping was estimated from the optical depth τ = ∫ K λ^(3/2) N³/(ω⁴ r³) dr out to 0.999R, with K = 16σT³/(3κρ²c\_P). The opacity was inferred from the temperature gradient and the luminosity at T\_eff ≈ 10,800 K (hot model).

| Wave | λ | Damped (τ > 1) when |
| --- | --- | --- |
| r-wave | 0.3 | never; τ stays below 0.5 |
| Low-order g-wave | 6 | ω̂ ≲ 0.005 |
| Retrograde g-wave | 100 | ω̂ ≲ 0.02 |
| Retrograde g-wave | 1000 | ω̂ ≲ 0.04 |

Wave breaking was estimated from k\_r|ξ\_r| at 0.99R, continued outward to 0.999R. r-waves at q = 10 reach 10–20 at P\_orb = 5–10 min, about 2 at 20 min and 0.1 at 40 min. Retrograde g-waves in the weak band stay at 10⁻⁵–10⁻¹ for P\_orb ≥ 10 min, but their large λ damps them at low frequency. Both estimates use a crude envelope with no convection zone.

What to run:

1. Recompute τ and k\_r|ξ\_r| in a model with a real envelope, convection zone and tabulated opacities.
2. Solve the r-wave response at q = 10–20 with a reflecting surface and physical radiative damping. Average the torque over frequency and compare with the outgoing-wave values in check 4.
3. Estimate the parametric-instability threshold, which [Yu, Weinberg & Fuller 2020](https://arxiv.org/abs/2005.03058) found far below the wave-breaking threshold for white-dwarf g-modes.
4. Consider resonance locking with standing modes ([Burkart et al. 2013](https://arxiv.org/abs/1211.1393)).

Pass: the frequency-averaged standing-mode torque lies within ×3 of the outgoing-wave value. Otherwise claim 3 must be restated in terms of resonances rather than a smooth torque.

## Check 8: Literature and novelty

A quick web search on 19 December 2026 found no white-dwarf tidal calculation that goes beyond the TAR. That is not proof of novelty; a proper citation search is needed.

Work to position the paper against:

- [Fuller & Lai 2014](https://arxiv.org/abs/1406.2717) uses the TAR and says it breaks down near synchronous and super-synchronous rotation. They also note it does not describe r-waves accurately for 1 ≲ q ≲ 6.
- [Savonije & Papaloizou 1997](https://arxiv.org/abs/astro-ph/9706186) solved full-Coriolis tidal forcing of a 20 M☉ star in 2D, including super-synchronous retrograde r-modes and g-modes. This is the closest methodological precedent.
- [Ogilvie & Lin 2004](https://arxiv.org/abs/astro-ph/0310218) treat tidal inertial waves in rotating giant planets with the full Coriolis force.
- [Mathis 2026](https://www.aanda.org/10.1051/0004-6361/202556549) finds the TAR strongly underestimates gravito-inertial wave damping when ω < 2Ω, the same regime as claim 1.

What to run:

1. On NASA ADS, list every paper citing Fuller & Lai 2012 and 2014 and read those that treat rotation.
2. Search for full-Coriolis or non-traditional tides in white dwarfs, hot subdwarfs and neutron-star oceans.
3. Check whether the r-wave cut-off reported in the main report (r-waves meet their Lamb frequency below 0.99R once ω̂ ≳ 0.02–0.03) is already known.

Pass: no earlier full-Coriolis tidal torque for white dwarfs. If one exists, the paper becomes a comparison with it.

## Outcomes

A paper is ready once checks 1, 3 and 4 pass, check 2’s disagreement is explained, and check 8 finds no prior work. Checks 5–7 can then become stated ranges and caveats rather than blockers.

| Claim | Holds if | Fails if |
| --- | --- | --- |
| 1. Full Coriolis ≫ TAR at q = 2–5 | Checks 3 and 4 pass in at least two composition models | An independent 2D solve gives full within ×10 of TAR, or the gain traces to the matching interface |
| 2. Faster spin-down | Ratios stay above 20 for x = 0.6–0.8 in ±10–20% windows | Ratios collapse in wider windows, which would point to resonance artefacts |
| 3. Large r-wave torque | Averaged standing-mode torque within ×3 of the outgoing value | Reflection makes the torque resonant; restate the claim |
| 4. Composition dominates | MESA diffusion steps fall between the baseline and diffusive-equilibrium profiles | Real steps are sharper than the baseline; the torque range shifts up |
| 5. TAR large-q exponent | p within ±0.3 of 1.4 | An independent TAR code gives p near 3.5; look for missing forcing terms |
| 6. New-term thresholds | Thresholds within 20% | Thresholds differ by more; check the forcing-term derivation |
| 7. g = 0 at q = 0 | Follows directly from Fuller & Lai 2014 eq. A18 | Not expected to fail |
