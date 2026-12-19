# wdmodel — static white-dwarf models for tidal-oscillation work

This is a self-made replacement for MESA white-dwarf profiles, written in Python with numpy and scipy. Everything is in cgs units. The input mass `M` is given in Msun for convenience.

```python
import wd
mod = wd.build_model(M=0.6, Tc=1e7, core='CO', MHe_frac=1e-2, MH_frac=1e-4,
                     widths=(0.15, 0.15), XC_core=0.5, T_surf=3e4, n_join=4,
                     n_env=4.25, coulomb=True, rtol=1e-11)
wd.save_model(mod, 'x.npz'); wd.report(mod)
```
- `core='He'` gives a He core with an H layer; `MHe_frac` is then ignored.
- `MH_frac=None` gives no H layer.
- Grid sizes can be set with `Ncore`, `Nenv` and `Ntrans`.

`make_models.py` builds the four requested models, and `plots.py` makes the figures. Each model takes 13–40 s on this machine. The time depends on whether the other core is busy.

## Files
| file | content |
|---|---|
| `eos.py` | EOS: Fermi–Dirac quadrature; electrons, ions, Coulomb, radiation; ρ(P,T,X) inversion; analytic derivatives |
| `wd.py` | composition, T(P) law, hydrostatic integration and shooting, grid, N², diagnostics, `save_model` |
| `co06_hot.npz`, `co06_warm.npz`, `co06_cool.npz`, `he03.npz` | models A–D |
| `model_overview.png` | model A: log ρ, log T, X_i and N²/(GM/R³) against r/R and against log q |
| `n2_comparison.png` | model A: N²_a and N²_thermo; pointwise \|N²_a/N²_thermo − 1\| for all four models |
| `models_N2_all.png` | N² for all four models |
| `diagnostics.json`, `make_models.log` | the numbers below, as produced by the code |
| `test_fd.py`, `test_eos.py`, `test_convergence.py`, `test_chandra.py`, `diag_eos_profile.py` (+ `.log`) | checks |

## Physics and method
- **Electrons.** An ideal Fermi–Dirac gas with arbitrary degeneracy and special relativity; pairs are ignored.
  - n_e, P_e and E_e are built from F_k(η,β) for k = 1/2, 3/2, 5/2 (Cox & Giuli / Timmes–Arnett forms).
  - The quadrature uses the substitution t = √x, which removes the x^½ branch point. It applies Gauss–Legendre on [0, √(η−40)] (48 nodes), then 12×28 nodes across the Fermi window [√max(η−40,0), √(max(η,0)+40)], then 32-node Gauss–Laguerre on the tail.
  - Accuracy against mpmath (30 digits) for −30 ≤ η ≤ 3·10⁴: F_k is good to better than 1e-12. ∂F/∂η and ∂F/∂β are good to ≤1.3e-12, and that worst case, at η = 3·10⁴, comes from round-off in x−η (`test_fd.log`).
- **Ions.** Ideal Maxwell–Boltzmann gas.
- **Coulomb term.** The Potekhin & Chabrier (2000) one-component-plasma liquid fit, with exactly the requested A1, A2 and A3.
  - Γ_j = Z_j^{5/3} e²/(a_e kT), with linear mixing.
  - Internal energy is E_c = kT Σ n_j u(Γ_j), with u = Γ f′, and pressure is P_c = E_c/3V.
  - There is no crystallisation. The flag `coulomb=False` switches the term off.
- **Radiation.** P = aT⁴/3.
- **Thermodynamic consistency.** Each part comes from one free energy or one distribution function. All derivatives are analytic in (η, T): χ_ρ, χ_T, c_V, Γ₁ = χ_ρ + χ_T² P/(ρTc_V), ∇_ad and (∂P/∂X_j)_{ρ,T}. The η- and β-derivatives of F_k use the same nodes.
- **Composition.** Tanh steps in log₁₀ q, with q = 1 − m/M:
  - f(x₀,w) = ½[1 − tanh((log q − x₀)/w)]
  - X_H = f_H, X_He = (1−f_H) f_He, X_C = X_O = ½(1−f_H)(1−f_He)
  - All fractions stay non-negative and sum to 1 exactly.
- **Temperature law.**
  - Envelope: T_env = Tc (P/P_b)^{1/4.25}, with P_b = ρ_* k Tc/(μ m_u) and ρ_* = 2.4e-8 μ_e Tc^{1.5}, using local μ_e and μ.
  - Join: T = (T_env^{−n} + Tc^{−n})^{−1/n} with n = 4.
  - Surface: R is where T = T_surf = 3e4 K.
- **Hydrostatic structure.**
  - The state vector is y = (m, ln(P/Pc), I), integrated with DOP853 at rtol = 1e-11, starting from a 2nd-order central series at r₀ = 1e-5 √(Pc/Gρc²).
  - ρ comes from a Newton inversion of P(η, T, X), warm-started from the previous η.
  - Shooting uses the secant method on ln Pc: first with rtol 1e-8, then with 1e-11. It converges to \|M/M_target − 1\| < 1e-11; the final models achieve 1e-13 to 1e-15.
- **Grid.** The grid is uniform in s = 9000 r/R + 9000 log(Pc/P)/log(Pc/P_s) + Σ_t 3500·½[1+tanh((x_t − log q)/w_t)], with an exact centre point added.
  - This gives 25001 points for the CO models and 21501 for the He model.
  - Each transition has about 3000 points within ±1 width and about 4700 within ±3 widths.
  - Values are taken from the DOP853 dense output (m, P), then T, X and ρ are computed from the EOS.
- **Brunt–Väisälä frequency.**
  - (a) N²_a = −g(d ln ρ/dr + g/c_s²), using a quintic interpolating spline of ln ρ(r) on the final grid.
  - (b) N²_thermo = (g²ρ/P)(χ_T/χ_ρ)(∇_ad − ∇ + B). Here ∇ is the analytic profile gradient, including the composition dependence of P_b. B = −(1/χ_T) Σ_j (∂ln P/∂X_j)_{ρ,T} dX_j/d ln P, with dX/d ln P obtained analytically from dm/d ln P = −4πr⁴P/(Gm).
  - **The saved `N2` is N²_a for r ≥ 0.02 R and N²_thermo for r < 0.02 R.** Close to the centre, N²_a has relative errors of 3.5e-2 at r < 1e-3 R and 1e-5 at r < 5e-3 R. N²_a without this replacement is saved as `N2a_raw`.
  - With the replacement, N²/r² is constant over the first 40 points to 3e-5.
- **Exterior mass.** `q` is the exterior mass fraction, integrated inward from the surface (6-point Gauss–Legendre per interval), so it stays accurate down to 1e-17.
  - `q_struct` = 1 − m/M is the value used for composition in the structure. The two agree to 1e-15 in absolute terms.
  - log q flattens at q ≲ 1e-15 because the model is cut off at T = 3e4 K.

npz keys: r, m, rho, P, T, g, cs2, Gamma1, N2, N2_thermo, chiT, chirho, nabla, nabla_ad, XH, XHe, XC, XO, eta, Gamma_coul (for C), plus q, q_struct, N2a_raw, B_ledoux, cV, Gamma_e. Scalars: M, R, Tc, I = ∫(8π/3)ρr⁴dr (integrated in the ODE; it agrees with grid quadrature to 4e-12), Pc, rhoc, omega_dyn = √(GM/R³), M_target, P_surf, T_surf, MHe_frac, MH_frac, w_He, w_H, n_join, n_env, rtol, core, coulomb.

## EOS tests (`test_eos.log`)
- **Γ₁ limits:**
  - Non-degenerate H at η = −12, with the Coulomb term and radiation off: 1.666653. The 1e-5 offset is the relativistic β correction.
  - NR-degenerate electrons (x_F = 0.017): 1.666596.
  - Ultra-relativistic electrons (x_F = 80 and 370): 1.33344 and 1.333338.
  - T→0 electron pressure against Chandrasekhar's analytic P(x): 4e-13.
- **Maxwell relation.** ρ²(∂e/∂ρ)_T = P − T(∂P/∂T)_ρ, using 4th-order finite differences of the full EOS (Coulomb term included) at 8 points from 1e-4 to 1e8 g/cm³: worst residual is 1.8e-11 P.
- **Analytic against finite-difference derivatives.** χ_ρ, χ_T and c_V agree to 1e-8 to 1e-12. The 1e-8 case is the finite-difference error in very degenerate gas. (∂P/∂X)_{ρ,T} agrees to 1e-9.
- **Inversion.** ρ(P,T,X) round-trips to 8e-12.

## Structure checks
- **Independent zero-T Chandrasekhar integration** (`test_chandra.log`), with μ_e = 1.99968, no Coulomb term, 0.6 Msun: R = 8.8440e8 cm (0.012712 Rsun) and ρc = 3.2028e6. `build_model` at Tc = 1e5 K, no Coulomb term and no layers gives R larger by 2.0e-4 and ρc smaller by 9e-5, which is the expected finite-T effect.
- **Convergence for model A** (`test_convergence.log`):
  - Changing rtol from 1e-11 to 1e-12 or to 1e-10 changes R by 2e-11 or 5e-11, and N² by ≤1.2e-6 or ≤9e-6.
  - Doubling the grid to 50001 points changes N² by ≤1.6e-6.
  - Lowering T_surf from 3e4 to 1e4 K changes R by +1.6e-4.
  - Changing n_join from 4 to 8 or to 2 changes R by +0.23% or −0.68%.
  - Removing the H layer (`MH_frac=None`, He surface) gives R = 8.725e8 cm, 4.8% smaller.
  - Using widths (0.3, 0.08) leaves 3512 and 2807 points within ±w of the two transitions and keeps N² > 0.

## Results
Values marked † are N/√(GM/R³). The core values are at r/R = 0.1, 0.25, 0.5 and 0.75. Spike values are the maximum within ±3 widths of the transition.

| | A co06_hot | B co06_warm | C co06_cool | D he03 |
|---|---|---|---|---|
| M, Tc | 0.6, 1e7 | 0.6, 4e6 | 0.6, 2e6 | 0.3 (He core), 1e7 |
| R [cm] (Rsun) | 9.1691e8 (0.013180) | 8.8480e8 (0.012718) | 8.7172e8 (0.012530) | 1.5498e9 (0.022277) |
| ρc [g/cm³], Pc | 3.6247e6, 1.8524e23 | 3.6556e6, 1.8742e23 | 3.6670e6, 1.8822e23 | 4.7854e5, 8.1769e21 |
| η_c, Γ_C at centre | 347, 55 | 872, 138 | 1746, 276 | 107, (28 if it were C) |
| I [g cm²], I/(MR²) | 1.6214e50, 0.1617 | 1.6109e50, 0.1725 | 1.6072e50, 0.1773 | 1.8767e50, 0.1310 |
| ω_dyn [rad/s] | 0.32139 | 0.33905 | 0.34671 | 0.10342 |
| N_core† | 0.025, 0.062, 0.121, 0.27 | 0.015, 0.037, 0.070, 0.14 | 0.011, 0.026, 0.049, 0.091 | 0.089, 0.22, 0.50, 2.1 |
| C/He: centre at log q = −2: r/R; N spike† (location) | 0.8370; 1.81 (r/R 0.8389, log q −2.02) | 0.8637; 1.41 (0.8652) | 0.8753; 1.26 (0.8767) | — |
| He/H: centre at log q = −4 (D: −3): r/R; N spike† | 0.9221; 11.5 (r/R 0.9204, log q −3.94) | 0.9452; 11.7 | 0.9562; 11.5 | 0.8084; 8.7 (r/R 0.8040) |
| N in the H envelope / outer 2 dex in P† (max) | 31 / 54 | 32 / 55 | 33 / 56 | 17 / 29 |
| min N² (r>0) | 1.6e-12 ω²_dyn at the first point (∝r²); 2.6e-5 at r = 0.02R | 6.3e-13; 9.4e-6 | 3.3e-13; 4.7e-6 | 1.8e-11; 3.2e-4 |

- **N² > 0 everywhere** for r > 0 in all four models.
- **max \|N²_a − N²_thermo\| / max(N²_thermo) by region**, model A:

  | centre r < 0.02R (only N²_thermo is saved there) | CO core | C/He | He layer | He/H | H envelope | outer 2 dex |
  |---|---|---|---|---|---|---|
  | 5.7e-7 | 5.8e-7 | 5.2e-8 | 1.9e-7 | 2.2e-8 | 1.7e-8 | 2.1e-8 |

  - Models B–D are all at or below 3e-6 in every region (`diagnostics.json`).
  - Pointwise, \|N²_a/N²_thermo − 1\| ≤ 5e-6 for r > 0.02R in all models (`n2_comparison.png`).
- **Where the transitions sit.** In model A the He/H transition lies near the degeneracy boundary: T = 8.6e6 K, ρ = 1.1e3 and η = 2.7. The C/He transition is in the isothermal, degenerate region (η = 24).

## Assumptions, caveats and problems
1. **The radius of model A is slightly above the expected range.** R = 9.17e8 cm (0.01318 Rsun), against the expected 8.7–9.1e8 cm.
   - The excess comes from the thick, fully ionised H layer (1e-4 M) at Tc = 1e7, which follows the crude Kramers T(P) law. During shooting, trial models without the H layer had R = 8.73e8 cm, so the layer adds about 4.4e7 cm.
   - Models B and C (0.01272 and 0.01253 Rsun) fall in the expected range.
   - For model D, R = 0.0223 Rsun, which is 0.02 Rsun plus the expected extra for a thick H layer.
2. **The Coulomb term matters at the few-percent level.** P_c/P lies between −0.061 and −0.065 in the C/He layer and is −0.024 at the centre.
   - Switching it off increases R by 4.8% (A and C) and lowers ρc by about 13% (A: 3.17e6 instead of 3.62e6).
   - At the surface Γ_e is 0.13 for A and D, 0.22 for B and 0.33 for C, and P_c/P is ≤2% there. Along all profiles χ_ρ ≥ 0.99, χ_T > 0, c_V > 0 and Γ₁ lies in [1.504, 1.681]. **Nothing is pathological inside the models.**
   - **A pathology exists outside the models.** The fully ionised liquid-OCP EOS gives a *negative or non-monotonic* total P at low T and moderate ρ for heavy ions, for example C/O at T ≲ 1e5–1e6 K and ρ ≳ 1. The outer layers here are H at low ρ, so the models never reach that region.
   - However, two configurations are not usable with `coulomb=True`: a bare C/O surface with Tc ≲ 1e6 K, and T_surf well below 1e4 K. Runge–Kutta trial stages beyond the surface can land in that region, so the right-hand side clamps T ≥ T_surf/2 and P ≥ 1e-2 P_surf there. This affects only stages beyond the surface event.
3. **The temperature law is the specified classical proxy, not a model atmosphere.** There is no convection, no partial ionisation and no crystallisation, and Tc is a free proxy for Teff. ∇ ≈ 0.235 in the envelope, which is below ∇_ad ≈ 0.4.
4. **The composition profile is set by hand.** The shape of the spikes depends on the widths. With 0.15 dex, the C/He bump is modest: N² rises by about 2–5× over the surrounding values. Narrower widths give stronger spikes.
5. **Masses and units.** Atomic masses are used for A_j: H 1.007825, He 4.002603, C 12, O 15.994915. As a result, μ_e of the C/O core is 1.99968.
