<!--
Research brief from the ScienceAudit physics map. Subfield: Dynamical tides in compact binaries.
Written by a language model (Claude Opus) on 2026-11-11 from the papers listed inside. No person has checked it.
The question was judged "answerable now" by a model; nobody has attempted the work. Treat every equation, number and
resource named here as a lead to verify, starting with the calibration step in the work plan.
-->

# How does stellar rotation modify tidal angular-momentum transport in white dwarfs in compact binaries?

## What is being asked

The setting is a white dwarf (WD) in a circular, spin-aligned compact binary. The companion's tidal potential launches gravity waves at composition gradients inside the WD. The waves travel outward and are assumed to break and deposit their angular momentum near the surface. Without rotation, the tidal torque depends only on the forcing frequency $\omega = 2(\Omega-\Omega_s)$. With rotation, the Coriolis force adds a second parameter, $q = 2\Omega_s/\omega$, and changes the torque. This matters most for retrograde forcing ($\Omega_s > \Omega$), which applies to WDs spun beyond synchronism by accretion. The question is how large that change is, and whether the one published calculation, Fuller 2014 (arXiv:1406.2717), is quantitatively correct and robust.

Sub-questions, each with a definite answer:

1. **Retrograde torque map.** For a specified CO WD model, what is the dimensionless torque $F(\omega,q)$ in the super-synchronous half-plane, split by wave branch (retrograde g-waves, retrograde r-waves)? How does the envelope of $F$ at fixed $\omega$ scale with $q$ at large $q$? The answer is a computed map plus a fitted power law $F_{\max}\propto q^{-p}$ for retrograde g-waves, with $p$ derived analytically and confirmed numerically.
2. **Prograde–retrograde asymmetry.** At equal $|\omega|$, what is the ratio $F_{\rm retro}(|\omega|, q)/F_{\rm pro}(|\omega|,q)$? Where in the $(\Omega,\Omega_s)$ plane does the torque fall below a stated fraction (for example $10^{-2}$) of the non-rotating value? The answer is a ratio map and the boundaries of the "weak-dissipation" region that Fuller 2014 describes above the r-wave sliver.
3. **New forcing terms.** What fraction of the torque comes from the Coriolis-on-equilibrium-tide forcing terms (the $g_{klm}$ and $m q\,h_{klm}$ terms) as a function of $q$? Does leaving them out change $F$ by more than a factor of 2 for $q\gtrsim 1$? The answer is a curve of $F_{\rm full}/F_{\rm no\,new\,terms}$ against $q$.
4. **Robustness of the r-wave result.** Do the r-wave torques depend on the ad hoc inner boundary condition that the paper needs because no regular solution exists when $\lambda_k<2$? Do they survive the WD model choice (temperature; a He-core model as in Fuller 2013, arXiv:1211.0624)? The answer is the spread in $F$ across $r_{\rm in}$, root choice, and model.
5. **Spin-down consequence.** For a super-synchronous accreting WD, what tidal spin-down timescale $t_{\rm sd} = I(\Omega_s-\Omega)/|T_{\rm tide}|$ follows from the rotating $F(\omega,q)$? How much does it differ from the timescale obtained by mirroring the non-rotating $F(|\omega|)$? The answer is a table at representative orbital periods.

Out of scope here: mass-transfer stability, nonlinear damping physics, and observable heating signatures. Those are separate open questions in the subfield.

## What a finished answer looks like

- **Sub-question 1.**
  - A 2D map of $\log_{10}F$ over $\hat\omega\equiv\omega/\sqrt{GM/R^3}$ and $q$ for each branch, built so it can be compared figure-for-figure with the corresponding figures in Fuller 2014.
  - The resonant "ridges" must bend at $q\sim 1$ as the paper describes.
  - A fitted exponent $p$ for the retrograde g-wave envelope with a bootstrap or fit uncertainty, compared with an analytic prediction. The prediction comes from combining $\lambda_k\propto q^2$ (large $q$) with the $\lambda$- or $l(l+1)$-dependence of the Fuller 2012 (arXiv:1108.4910) analytic $F_{\max}$, which the paper calls "equation 69 of Paper II".
  - Settled if numerics and analytics agree on $p$ to within about 20 percent.
- **Sub-question 2.**
  - A ratio map, plus a curve of $F$ along a line of constant $|\hat\omega|$ that crosses synchronization.
  - Settled if the r-wave region shows $F$ larger than the prograde g-wave $F$ at the same $|\omega|$ (the paper's claim), and the retrograde g-wave region at $q\gg1$ shows $F$ suppressed by the derived scaling.
- **Sub-question 3.** A curve showing, for the dominant branch, $F$ with and without the new terms for $q\in[0,10]$, and the $q$ where the two differ by a factor of 2. Settled if the result is stable to grid refinement.
- **Sub-question 4.**
  - The variation of $F$ when $r_{\rm in}$ is changed by factors of 10 and when the Frobenius root is switched.
  - Results for at least two CO models of different $T_{\rm eff}$ and one He WD.
  - Settled if the r-wave $F$ varies by less than 10 percent with $r_{\rm in}$. If it varies by more, the traditional-approximation r-wave result is not robust, and that is a reportable finding.
- **Sub-question 5.** A table of $t_{\rm sd}$ at $P_{\rm orb} = 5, 10, 20, 40$ min for spin periods 0.5 to 0.9 of $P_{\rm orb}$, computed with the rotating and the mirrored non-rotating $F$.
- **"Not answerable this way" outcomes.** Any of the following counts as a negative result to report, not a failure to hide:
  - The torque in the weak-dissipation region (retrograde, large $q$, where only g-waves with large $\lambda_k$ exist) is dominated by physics the traditional approximation omits, namely inertial waves and wave attractors for $|\omega|<2\Omega_s$.
  - The outgoing-wave boundary condition cannot be justified for the retrograde waves, because the waves stay linear (amplitude criterion $k_r\xi_r<1$ throughout the envelope).
  - The r-wave torque depends on the inner boundary treatment at the factor-of-2 level.

  In these cases, the answer at this level of theory is "not settled". State the minimum extra physics needed, for example a 2D non-traditional calculation.

## Background the assistant needs

**Geometry and frequencies.**
- WD mass $M$, radius $R$; companion mass $M'$; orbital separation $a$; orbital angular frequency $\Omega$; WD spin $\Omega_s$, rigid and aligned with the orbit.
- The dominant tidal potential is quadrupolar: $U(r) = -\frac{GM'W_{22}}{a^3}r^2$, multiplying $Y_{2,\pm2}$ (Fuller 2012; Fuller 2014). $W_{22}=\sqrt{3\pi/10}$ (standard result, check against a textbook).
- In the WD rotating frame, the forcing frequency is $\omega = m(\Omega-\Omega_s)$. Fuller 2014 uses $|m|=2$ and chooses the sign of $m$ so that $\omega>0$. The orbit is then prograde in the rotating frame when $\Omega>\Omega_s$ and retrograde when $\Omega<\Omega_s$.
- Fuller 2012 writes $\omega=2(\Omega-\Omega_s)$ with $Y_{22}e^{-i\omega t}$.
- The spin parameter is $q = 2\Omega_s/\omega$. Rotation matters for $q\gtrsim1$.

**Conventions differ between papers.**
- Fuller 2014 perturbations go as $e^{im\phi-i\omega t}$.
- Fuller 2014 notes a sign difference from Bildsten et al. 1996 and Lee & Saio 1997 in the definitions of $m$ and one other quantity. The second symbol was lost in the supplied text.
- Its Kelvin/Rossby identification with Pantillon et al. 2007 and Mathis et al. 2008 uses the opposite sign of $m$.
- The supplied text lost which sign of $m$ is called prograde. Re-derive it from $e^{im\phi-i\omega t}$ with $\omega>0$: the pattern speed is $\omega/m$, so the wave is prograde when $m>0$. Confirm this against the paper's statement that retrograde waves are the super-synchronous case.

**Linear equations.**
- Rotating-frame momentum equation, Cowling approximation, no centrifugal force, no oblateness:
  $-\rho\omega^2\boldsymbol\xi = -\nabla\delta P - \rho\nabla U - g\,\delta\rho\,\hat r + 2i\rho\omega\,\boldsymbol\Omega_s\times\boldsymbol\xi$.
  Here $\boldsymbol\xi$ is the Lagrangian displacement, $\delta P$ and $\delta\rho$ are Eulerian perturbations, and $g$ is gravity.
- Adiabatic relation: $\delta\rho = \delta P/c_s^2 + \rho N^2\xi_r/g$. Here $c_s$ is the adiabatic sound speed and $N$ is the Brunt–Väisälä frequency.
- The traditional approximation drops the Coriolis terms that involve $\Omega_s\sin\theta$, which couple radial and horizontal motion. It is valid where $\omega\ll N$ and $2\Omega_s\ll N$, so that $|\xi_r|\ll|\xi_\perp|$.
- It does not apply to the equilibrium tide, which is dominated by f-modes. Fuller 2014 therefore splits $\boldsymbol\xi=\boldsymbol\xi^{\rm eq}+\boldsymbol\xi^{\rm dyn}$, with
  $\xi_r^{\rm eq}=-U/g$, $\xi_\perp^{\rm eq}=-\frac{1}{l(l+1)r}\frac{d}{dr}\!\left(\frac{Ur^2}{g}\right)$, $\delta P^{\rm eq}=-\rho U$,
  and applies the traditional approximation only to $\boldsymbol\xi^{\rm dyn}$.

**Laplace tidal equation.**
- With $\mu=\cos\theta$, the angular dependence of each wave solves $\mathcal L(H_k)=-\lambda_k H_k$, where
  $\mathcal L=\frac{d}{d\mu}\!\left(\frac{1-\mu^2}{1-q^2\mu^2}\frac{d}{d\mu}\right)-\frac{m^2}{(1-\mu^2)(1-q^2\mu^2)}+\frac{qm(1+q^2\mu^2)}{(1-q^2\mu^2)^2}$.
  The derivative structure was lost in the supplied text and is reconstructed here as the standard form (standard result, check against a textbook and against Fuller 2014).
- $\lambda_k$ is the angular eigenvalue and $H_k$ the Hough function. Normalization: $\oint dA\,|H_k|^2=1$.
- As $q\to0$, $H_k\to$ associated Legendre functions and $\lambda_k\to l(l+1)$.
- Indexing follows Lee & Saio 1997: $k\ge0$ counts angular nodes in the $q=0$ limit (so $k=0$ is the $l=|m|$ function). Negative $k$ labels r-modes and inertial modes, which exist only for $q>1$ ($\omega<2\Omega_s$). For $k<0$ the problem is not Sturm–Liouville.
- Horizontal displacements carry the factors $\frac{1}{(1-\mu^2q^2)\sqrt{1-\mu^2}}$ times combinations of $dH/d\theta$ and $mH$, with $\xi_\phi$ carrying an extra $i$.
- Large-$q$ behaviour reported by Fuller 2014:
  - The prograde $k=0$ eigenvalue asymptotes to a constant, $m^2$ (standard result, check).
  - The retrograde g-wave eigenvalue grows as $\lambda\propto q^2$ (Bildsten et al. 1996 as cited).
  - The relevant r-wave branch has $\lambda<0$ just above $q=1$ and turns positive at a threshold $q$ lost from the text, so it propagates as gravity-like "r-waves" only beyond that threshold.
  - The paper identifies the prograde $k=0$ waves as Kelvin waves, the retrograde $k\ge0$ waves as gravito-inertial waves, and the retrograde r-waves as Rossby waves.
- Only equatorially symmetric Hough functions couple to the $l=2$ tide. Antisymmetric (Yanai) waves are irrelevant for aligned spins.

**WKB dispersion.** $k_r^2 = \frac{(L_k^2-\omega^2)(N^2-\omega^2)}{\omega^2c_s^2}$ with $L_k^2=\lambda_kc_s^2/r^2$. For $\omega\ll N, L_k$ this gives $k_r\approx\sqrt{\lambda_k}N/(\omega r)$. Larger $\lambda_k$ means a shorter wavelength and weaker overlap with the smooth tidal potential. Waves with $\lambda_k<0$ are evanescent where $N^2>\omega^2$.

**Forced dynamical-tide equations** (Fuller 2014, Appendix A). For Hough branch $k$ driven by tidal component $(l,m)$:
- $\frac{d\delta P^{\rm dyn}}{dr} = -\frac{g}{c_s^2}\delta P^{\rm dyn}+\rho(\omega^2-N^2)\xi_r^{\rm dyn}+h_{klm}\rho\omega^2\xi_r^{\rm eq}+h_{klm}\,mq\,\rho\omega^2\xi_\perp^{\rm eq}$
- $\frac{d\xi_r^{\rm dyn}}{dr} = \left(\frac{g}{c_s^2}-\frac{2}{r}\right)\xi_r^{\rm dyn}+\left(\frac{\lambda_k}{r^2\omega^2}-\frac{1}{c_s^2}\right)\frac{\delta P^{\rm dyn}}{\rho}-h_{klm}\frac{l(l+1)}{r}\xi_\perp^{\rm eq}-\frac{g_{klm}}{r}\xi_r^{\rm eq}$

The overlap integrals are $h_{klm}=\oint dA\,Y_{lm}H_k^*e^{-im\phi}$ and a second integral $g_{klm}$ built from the horizontal-divergence operator acting on the Coriolis-modified equilibrium displacement. Its explicit form was lost from the supplied text; re-derive it.

The $mq\,h_{klm}\xi_\perp^{\rm eq}$ term and the part of $g_{klm}$ beyond $l(l+1)h_{klm}$ are the new forcing terms, and they vanish at $q=0$. Fuller 2014 reports two things:
- For $q\gg1$, $|g_{klm}|\gg|h_{klm}|$ on the prograde $k=0$ branch and on one retrograde branch.
- On the $k=0$ branch $h_{klm}$ falls slowly with $q$; on the retrograde g-wave branch it falls rapidly. On the r-wave branch $h$ approaches unity above the onset of propagation.

**Boundary conditions.**
- Outer: outgoing (radiative) wave, as in Fuller 2012. In the wave zone the relation $\xi_\perp^{\rm dyn}\approx -i k_r r\,\xi_r^{\rm dyn}/l(l+1)$ holds; for Hough waves, replace $l(l+1)\to\lambda_k$.
- Inner: a Frobenius expansion near $r=0$ gives $\alpha^2+3\alpha+(2-\lambda_k)=0$, so $\alpha=-\tfrac32\pm\tfrac12\sqrt{1+4\lambda_k}$. A regular solution requires $\lambda_k\ge2$. For $\lambda_k<2$ (all of the r-wave branch), Fuller 2014 takes the positive root and imposes $r_{\rm in}\omega^2\xi_r^{\rm dyn}=(\alpha+1)\delta P^{\rm dyn}/\rho$ at small $r_{\rm in}$. The paper reports that the result is insensitive to $r_{\rm in}$.

**Fluxes and torque.**
- Wave angular-momentum luminosity through radius $r$: $\dot J_z(r)$, from the second-order Lagrangian flux $-r^2\oint dA\,\langle\xi_\phi\,\cdot\,\partial_\phi(\delta P+\rho U)\rangle$-type expressions. The time-averaged form uses only the dynamical tide. Its non-rotating limit is equation 39 of Fuller 2012:
  $\dot J_z = m\,\omega\,\rho r^2\,{\rm Im}[\ldots]$
  The exact prefactors were lost; re-derive them.
- Rotating-frame relation: $\dot J_z = (m/\omega)\dot E$, holding for any rotation rate and latitude structure (Kumar et al. 1999 as cited).
- Inertial-frame energy transfer (Fuller 2012): $\dot E_{\rm tide}=\Omega T_{\rm tide}$.
- Torque normalization: $T_{\rm tide}=T_0F(\omega,q)$, with $T_0=\frac{GM'^2}{a}\left(\frac{R}{a}\right)^5$. This is identical to Fuller 2012's $T_0=G(M'/a^3)^2R^5$.
- Weak-friction mapping (Fuller 2012): $T=3k_2T_0\delta_{\rm lag}$, with $k_2$ the Love number. The relation to $Q$ was lost; the standard mapping is $F=3k_2/(2Q)$ (standard result, check against a textbook and Fuller 2012). $F>0$ for $\omega>0$ in the prograde case and $F<0$ for retrograde forcing.
- Stokes drift: an Eulerian mass flux $\oint\rho\,\delta v_r$ through a sphere is nonzero at second order and is entirely Stokes drift. The extra flux term of Lee & Saio 1993, $\propto\Omega_s r^4\oint\rho\sin^2\theta\,\xi_r v_r$, cancels once Stokes drift is removed. In WDs it is small anyway because $|\xi_r|\ll|\xi_\perp|$.

**Non-rotating calibration facts** (Fuller 2012).
- Gravity waves are launched just below the He–C transition, where $N$ dips and then spikes.
- $F(\omega)$ is erratic, varying by 2 to 3 orders of magnitude over small frequency intervals, because of quasi-resonance with the C/O core cavity. Its local maxima scale as $\hat\omega^5$.
- Spin evolution: $\dot\Omega_s=T_0F/I$. Orbit evolution: $\dot\Omega/\Omega = 3T_0F/(\mu a^2\Omega)+3/(2t_{\rm GW})$, with $\mu$ the reduced mass.
- Synchronization becomes efficient below $P_{\rm orb}\sim1$ hr. $\Omega-\Omega_s$ then stays nearly constant.
- Heating rate: $\dot E_{\rm heat}=\dot E_{\rm tide}(1-\Omega_s/\Omega)$.
- Minimum period: $P_{\rm min}\approx(1.1\,{\rm min})\,M_1^{-1/2}R_4^{3/2}$, with $M_1=M/M_\odot$ and $R_4=R/10^4$ km.
- The models are 0.6 $M_\odot$ CO WDs (Fontaine models) at $T_{\rm eff}=10800$, 6000 and 3300 K. Values of $R$, $I$, $f$ in $F=f\hat\omega^5$, and the layer masses were lost from the supplied text.

## What the literature has established

**Fuller 2011 (arXiv:1009.3316), Paper I.**
- Linear excitation of discrete g-modes in WD binaries with reflective surface boundary conditions.
- Resonantly excited modes become very nonlinear in the outer layers even before resonance. The authors concluded that waves damp continuously, which motivates the outgoing-wave boundary condition used afterwards.
- Left open: rotation, and whether discrete modes matter when waves stay linear (for example in CVs with wider orbits).

**Fuller 2012 (arXiv:1108.4910), Paper II.**
- Method: outgoing-wave boundary condition, a relaxation solver, three 0.6 $M_\odot$ CO models, and a non-rotating $F(\omega)$.
- Headline results: erratic $F$ with an $\hat\omega^5$ envelope; a critical orbital period of order 1 hr; near-constant asynchrony at short periods; a gravitational-wave phase shift relevant to LISA; envelope heating far above the intrinsic luminosity at about 10 min periods.
- Key methodological warning: a thermodynamically inconsistent $N^2$ creates a spurious forcing term $V_f\propto\Delta N^2\,U/g$, which badly corrupts $F$.
- Assumptions: rotation ignored, so $F(\omega)$ with $\omega=2(\Omega-\Omega_s)$ is used for spinning WDs; solid-body rotation. The outgoing boundary condition is justified for the hot model but questionable for the 6000 and 3300 K models, whose waves may not become nonlinear.
- Left open: the effects of the Coriolis force, which the paper explicitly flags.

**Fuller 2014 (arXiv:1406.2717), the central paper.**
- Method: traditional approximation, Hough functions solved by relaxation for $m=2$, an equilibrium/dynamical split producing new forcing terms, and the same CO model as Paper II. The $q=0$ results are reported as identical to Paper II.
- Results:
  - Prograde g-wave $F$ depends only weakly on $q$, so the spin-up and heating conclusions of Papers II to IV stand.
  - Retrograde g-wave torque is strongly suppressed at large $q$, because $\lambda\propto q^2$ shortens the wavelength.
  - Retrograde r-waves take over just above synchronization ($q$ above the positivity threshold) and give $F$ larger than prograde g-waves at the same $\omega$.
  - A region of weak dissipation exists between them.
  - Effective $Q$ spans many orders of magnitude.
  - An equal-mass binary evolved from zero spin locks onto nearly constant $\omega$ and $Q$.
  - Stokes drift is analysed, and the Lee & Saio 1993 extra flux term is removed.
  - $\dot J=(m/\omega)\dot E$ is derived generally.
- Assumptions: traditional approximation (admitted to misrepresent the spectrum when $\omega<2\Omega_s$); no centrifugal force; rigid rotation; Cowling approximation; outgoing waves; an ad hoc inner boundary condition for $\lambda_k<2$.
- Left open:
  - Quantitative accuracy in the weak region.
  - Inertial waves and attractors (Dintrans et al. as cited).
  - Stokes-current redistribution of angular momentum.
  - Super-synchronous spin evolution of accreting WDs.
  - Rotationally modified discrete g-modes in CVs.
  - Mass-transfer stability.

  Only one WD model was used for the rotating maps.

**Fuller 2013 (arXiv:1211.0624), Paper IV.** Extends the non-rotating theory to He-core WDs and heating signatures. It supplies the He model class needed for sub-question 4. Its conclusions are stated by Fuller 2014 to survive rotation for prograde forcing.

**Fuller 2012 (arXiv:1206.0470), Paper III.** Tidal novae from envelope heating. Relevant only as a downstream use of prograde torques.

**Yu 2020 (arXiv:2005.03058).** Nonlinear dynamical tides in WD binaries. Use it to judge whether the outgoing-wave assumption holds; do not use it as a source of rotating torques. Its specific numbers are not in the supplied text, so read the paper before relying on it.

**Burdge 2020 (arXiv:2009.02567), Coughlin 2020 (arXiv:2004.00456), Burdge 2022 (arXiv:2210.01809).** ZTF ultracompact systems with periods of tens of minutes. Use them only to choose realistic $P_{\rm orb}$ and mass grids.

**Disagreements.**
- No supplied paper contradicts Fuller 2014 directly.
- Fuller 2014 disagrees with Pantillon 2007 and Mathis 2009 (as cited) on the form of the angular-momentum flux. It argues that their effective $m$ and kinetic-energy-flux expression differ by a factor of 2, and that a numerical effective $m$ is unnecessary.
- It also disagrees with Lee & Saio 1993 (as cited) about the extra flux term.

## The gap

Only one group, with one WD model, has computed retrograde torques in the traditional approximation, and nobody has reproduced them independently. No one has done any of the following:
- Published a branch-resolved retrograde $F(\omega,q)$ with a quantified large-$q$ scaling and an analytic check.
- Measured how much of the torque comes from the new forcing terms.
- Tested the r-wave torques against the inner-boundary ambiguity that arises because $\lambda_k<2$ everywhere on that branch.
- Repeated the calculation for other $T_{\rm eff}$ or for He WDs.
- Turned the retrograde map into spin-down timescales for accreting WDs.

The pieces now exist:
- Public stellar-evolution codes can produce thermodynamically consistent WD models with composition transitions.
- Public oscillation codes include traditional-approximation machinery.
- The Laplace tidal equation is a well-posed 1D eigenproblem that can be solved independently in an hour.
- The forced radial problem is a two-point boundary-value problem of the kind already solved in Fuller 2012.

## Data, catalogues and codes

- **MESA** (Modules for Experiments in Stellar Astrophysics). Use it to build CO and He WD models with C/O to He to H transitions, written out as profiles with $\rho, P, g, c_s, N^2$.
  - Watch for: $N^2$ must be recomputed as $N^2=-g(\rho'/\rho+g/c_s^2)$ from the same interpolated profile, or the false excitation term of Fuller 2012 appears.
  - Watch for: the composition-gradient (Ledoux) term must be included.
  - Watch for: the outer H/He layer masses control where waves are launched and how nonlinear they become.
  - Locate the current release and its test suite for WD cooling.
- **MIST** (Choi 2016, arXiv:1604.08592). Optional context for progenitor masses; not needed for the torque calculation.
- **GYRE** (oscillation code by R. Townsend). Recent versions include the traditional approximation of rotation and tidal forcing. Locate the current release and confirm in its documentation that both features exist before relying on them. Use it as an independent cross-check of Hough eigenvalues ($\lambda_k$ against $q$) and possibly of the forced response. It does not, by default, include the Fuller 2014 equilibrium-subtraction forcing terms, so a direct comparison isolates their effect.
- **Fontaine WD models** used by Fuller 2012. Not known to be public; do not depend on them.
- **ZTF systems** in Burdge 2020, Coughlin 2020, Burdge 2022. Take $P_{\rm orb}$ and component masses for the grid in sub-question 5. Do not fit data.
- **Python stack**: NumPy, SciPy (`solve_bvp`, `eig`, `solve_ivp`), Astropy (Robitaille 2013, arXiv:1307.6212) for constants and units.

## Work plan

1. **Calibration A: Hough eigenvalues.**
   - Method: solve the Laplace tidal equation for $m=2$, symmetric parity, over $0\le q\le 20$ for $k=0, 2$ and the lowest symmetric negative-$k$ branch. Use a Legendre-basis spectral method (stable through the $\mu=1/q$ singular points) and, separately, relaxation.
   - Checks:
     - $\lambda\to6$ for $k=0$ and $\lambda\to20$ for $k=2$ at $q=0$ ($l(l+1)$ with $l=2,4$).
     - Prograde $k=0$ $\lambda$ asymptotes to a constant.
     - Retrograde $k=0$ $\lambda\propto q^2$.
     - The r-wave branch starts at $q=1$ from $-\infty$ and crosses zero.
   - Record the zero-crossing $q$ and the index $k$ that reproduces the "no angular nodes" property described in Fuller 2014. The supplied text lost both.
   - Size: under an hour of compute.
   - If the r-branch never turns positive, re-check the sign convention of $m$, which the papers flip.
2. **Calibration B: reproduce Fuller 2012 non-rotating $F(\omega)$.**
   - Build a 0.6 $M_\odot$ CO model near $T_{\rm eff}=10800$ K. Solve the $q=0$ forced equations with the outgoing outer boundary condition and the regular inner boundary condition.
   - Checks:
     - Waves are launched just below the He–C transition: $\dot J_z(r)$ rises to a plateau there.
     - $F$ varies by 2 to 3 decades over small $\Delta\omega$.
     - Local maxima scale as $\hat\omega^5$.
   - Compare the envelope level with Fuller 2012's figure for the 10800 K model (digitize the figure; its $f$ value is not in the supplied text).
   - Size: a few hundred $\omega$ values, a few CPU-hours.
   - If small oscillations in $\dot J_z(r)$ dominate, or the envelope is off by more than a factor of 3, recheck $N^2$ consistency and grid resolution before going further.
3. **Overlap integrals.**
   - Compute $h_{klm}(q)$ and re-derive $g_{klm}(q)$ from Appendix A of Fuller 2014. Start from the momentum equations with the traditional approximation applied only to $\boldsymbol\xi^{\rm dyn}$, write $\nabla_\perp\cdot\boldsymbol\xi_\perp^{\rm dyn}$, and project onto $H_k$.
   - Checks:
     - $h\to1$ and $g\to l(l+1)=6$ at $q=0$ for $k=0$.
     - $h$ on the r-branch approaches 1 above the positivity threshold.
     - $|g|\gg|h|$ at large $q$ for the branches the paper names.
   - If $g$ does not reduce to $l(l+1)h$ at $q=0$, the derivation has an error.
4. **Rotating forced response.**
   - Solve the two forced ODEs for each branch on a grid with $\hat\omega$ spanning the Fuller 2012 range and $q\in[0,20]$ (r-branch only where $\lambda>0$). Use the outgoing boundary condition with $\lambda_k$ replacing $l(l+1)$. Use the regular inner boundary condition when $\lambda\ge2$ and the Fuller 2014 Frobenius condition otherwise. Compute $\dot J_z$ at the outer boundary.
   - Checks:
     - $q=0$ reproduces step 2 exactly.
     - $\dot J_z(r)$ is flat outside the excitation region.
     - $\dot E=(\omega/m)\dot J_z$ holds numerically.
   - Size: about $10^4$ BVP solves, tens of CPU-hours; parallelize over $q$.
5. **Sub-question 1.** Fit the large-$q$ envelope of the retrograde g-wave $F$. Derive the analytic exponent by inserting $\lambda(q)$ and $h(q)$ into the Fuller 2012 analytic $F_{\max}$, generalized from $l(l+1)$ to $\lambda_k$; re-derive that formula, since its $l$-dependence is lost in the supplied text.
6. **Sub-question 2.** Build the ratio maps and convert to the $(\Omega,\Omega_s)$ and $(P_{\rm orb},P_s)$ planes for $M=M'=0.6M_\odot$. Compare qualitatively with the corresponding Fuller 2014 figures: the asymmetry across synchronization, the r-wave sliver, and the weak region.
7. **Sub-question 3.** Repeat step 4 for the dominant branches with the new terms switched off.
8. **Sub-question 4.**
   - Vary $r_{\rm in}$ over $10^{-4}R$ to $10^{-1}R$ and swap the Frobenius root.
   - Repeat the main map for a cooler CO model and a He WD (Fuller 2013 class).
   - Run the GYRE cross-check of $\lambda_k$, and of $F$ if tidal forcing is available.
   - Check wave nonlinearity, $k_r|\xi_r|$, in the envelope for retrograde waves at representative orbital periods.
9. **Sub-question 5.** Compute $t_{\rm sd}$ using $I$ from the model (computed as $\int\frac{8\pi}{3}\rho r^4dr$; standard result, check against a textbook), comparing the rotating $F$ with the mirrored non-rotating $F$.
10. **Optional, if time allows.** Rerun the Fuller 2014 evolution track (equal mass, $\Omega_s=0$ initially; the initial period was lost, so choose several hours) with the 2D $F$. Confirm near-constant $\omega$ at $P_{\rm orb}\lesssim1$ hr.

## Checks and pitfalls

- **Limiting cases.**
  - $q\to0$ must recover the non-rotating results bit for bit.
  - Prograde $F$ should change only modestly (the paper says it does).
  - $\dot J_z$ must be independent of $r$ in non-dissipative regions (Goldreich & Nicholson 1989 as cited by Fuller 2014).
- **Sign traps.**
  - The sign convention for $m$ is flipped between Fuller 2014, Lee & Saio 1997, Bildsten 1996 and Pantillon/Mathis.
  - Fuller 2012 uses $\omega=2(\Omega-\Omega_s)$ with fixed $m=2$, while Fuller 2014 keeps $\omega>0$ by flipping $m$. Plot $F$ against signed $\Omega-\Omega_s$ to avoid double-counting.
- **Thermodynamic consistency.** Recompute $N^2$ from the interpolated $\rho,g,c_s$ (Fuller 2012). The spikes in $N^2$ at composition transitions need dense gridding. At the lowest $\omega$, very fine resolution is required; do a convergence test by doubling the grid until $F$ changes by less than 1 percent away from sharp ridges.
- **Resonance ridges.** $F$ is erratic. Compare envelopes or ridge locations, not values at individual $\omega$. Sample $\omega$ finely enough to resolve the ridges, or the envelope will be underestimated.
- **Hough singularities.** At $\mu=\pm1/q$ the operator is singular. A spectral method or a careful relaxation is needed; a naive shooting method fails (the paper notes the singularity problems discussed by Bildsten 1996 and Lee & Saio 1997). Check orthonormality.
- **Validity domain.** The traditional approximation needs $2\Omega_s\ll N$ in the propagation zone. Map where this fails, especially in the degenerate core where $N$ is small. For $\omega<2\Omega_s$, inertial waves and wave attractors outside the approximation may add dissipation. Flag any conclusion about the weak region as a lower bound.
- **Centrifugal distortion.** It is ignored and becomes important near break-up. Report $\Omega_s/\sqrt{GM/R^3}$ for every point used.
- **Flux formula.** Use the dynamical-tide-only Lagrangian flux. Cross terms between equilibrium and dynamical tide are cancelled by tidal-potential torques. Do not add the Lee & Saio 1993 term.
- **Outer boundary condition.** For cooler models and retrograde waves the waves may remain linear and reflect, which invalidates the boundary condition. Report the nonlinearity check alongside the torques.

## Known problems in the nearby literature

None were found by the audit in this subfield.

## What to report

- Hough eigenvalue and overlap curves.
- The calibration comparison with Fuller 2012.
- Branch-resolved $F(\omega,q)$ maps.
- The fitted and derived large-$q$ exponent.
- The asymmetry maps.
- The new-term fraction against $q$.
- The robustness table across inner boundary choice and models.
- The spin-down timescale table.
- Code and model files.

The report must state:
- What was not done.
- Every assumption: traditional approximation, Cowling approximation, rigid rotation, outgoing boundary condition, model parameters.
- Every quantity re-derived because it was lost from the supplied text: the sign convention of $m$, $g_{klm}$, the r-branch index and threshold, and the flux prefactor.
- Every result that disagrees with Fuller 2014 or Fuller 2012, with the size of the disagreement.

## Reading list

1. Fuller 2014 (arXiv:1406.2717): the only rotating calculation; its equations, appendices and figures are the targets.
2. Fuller 2012 (arXiv:1108.4910): the non-rotating method, boundary conditions, consistency warning, and analytic $F_{\max}$ needed for the scaling derivation.
3. Fuller 2011 (arXiv:1009.3316): why the outgoing-wave assumption replaced discrete modes.
4. Fuller 2013 (arXiv:1211.0624): He WD models and heating, for the model-dependence test.
5. Yu 2020 (arXiv:2005.03058): nonlinear damping, for judging the outer boundary condition.
6. Burdge 2020 (arXiv:2009.02567): realistic ultracompact parameters for the timescale table.

## First message to your assistant

```
Read the attached brief in full. Then do Work plan steps 1 and 2 only:
(1) solve Laplace's tidal equation for m=2 symmetric Hough functions over
0<=q<=20 and verify the limiting cases listed; (2) build a thermodynamically
consistent 0.6 Msun CO white-dwarf model and reproduce the non-rotating
F(omega) of Fuller 2012 (arXiv:1108.4910) with the outgoing-wave boundary
condition. Report plots, the checks passed or failed, the sign convention
you adopted for m, and anything in the brief you found to be wrong or
underspecified. Do not proceed to the rotating torque maps until I reply.
```
