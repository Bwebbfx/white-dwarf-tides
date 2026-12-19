# Rotating dynamical tides in white dwarfs

A re-analysis of Fuller & Lai (2014), *Dynamical tides in compact white dwarf binaries: influence of rotation*
([arXiv:1406.2717](https://arxiv.org/abs/1406.2717)), with a new solver that keeps the full Coriolis force.

> **Status: not yet verified.** All code, models, results and documents here were produced with Claude
> (Anthropic) in one session in December 2026. No person and no independent code has checked them.
> Treat every number as provisional until the checks in `docs/verification_plan.md` are done.

## Main results (provisional)

- **The traditional approximation fails for super-synchronous white dwarfs.** For retrograde forcing at
  q = 2Ω_s/ω ≈ 2–5, keeping the full Coriolis force gives a tidal torque of 1.5–4.5% of the non-rotating
  value. The traditional approximation (TAR) gives 10⁻² to 10⁻⁶ of it.
- **Spin-down is correspondingly faster.** For spin periods 0.6–0.8 of the orbital period and orbits of
  10–40 min, spin-down is 20 to 5×10⁵ times faster than the TAR predicts.
- **The r-wave torque needs no inner boundary choice** once the full Coriolis force is kept. It comes out at
  about 10³ times the non-rotating torque, within a factor of 3 of the TAR value.
- **Composition matters even more.** Composition steps from diffusive equilibrium, rather than sharp steps,
  change the low-frequency torque by up to 10⁶.

Open issues: one spin-down cell (5-min orbit, spin period half the orbital period) goes the opposite way and is
unexplained; the non-rotating baseline matches Fuller & Lai (2012) only over ω̂ ≈ 0.01–0.045; r-waves may reflect
and form standing modes rather than leave the star. See the verification plan.

## Quick start

Needs Python 3.10 or later, a C compiler, Linux or macOS (on Windows use WSL).
Tested with Python 3.13, numpy 2.5.3, scipy 1.18.1, matplotlib 3.11.2 and gcc.

```bash
pip install -r requirements.txt
./build.sh                      # compiles code/libtide.so and code/libcore.so
cd code
python3 check_install.py        # about 15 s; recomputes reference values, every line should say "ok"
```

`build.sh` links the full-Coriolis solver against the OpenBLAS that ships inside numpy. If it can't find it,
it falls back to a system OpenBLAS (`-lopenblas`). If your compiler rejects `-march=native`, run
`ARCH="" ./build.sh`.

## Layout

| Folder | Contents |
| --- | --- |
| `code/` | Solvers and every analysis and figure script. Run scripts from here; they read and write `../models`, `../out` and `../figs`. |
| `wdmodel/` | White-dwarf structure code (equation of state, model builder, tests) and the smooth-step models `co06_hot.npz` etc. |
| `models/` | All models used, as `.npz` in cgs units, plus the builders for step-width variants and diffusive-equilibrium models (`diffeq.py`, `build_de.py`). |
| `out/` | Every scan and table behind the report (`.pkl`, `.npz`); `out/logs/` has the console output of each run. |
| `figs/` | Report figures. |
| `docs/report/` | The full report. Open `index.html` in a browser. |
| `docs/verification_plan.md` | Eight checks for a reviewer, with reference values and pass criteria. |
| `docs/original_brief.md` | The research brief that started the work. |

### Key code

- `code/hough.py`: Laplace tidal equation (Hough eigenvalues λ and overlaps h, g), spectral and shooting solvers.
- `code/tidesolve.c`, `code/tides.py`: forced radial problem under the TAR (Fuller & Lai 2014 eqs 20–21),
  outgoing-wave outer boundary, choice of inner boundary.
- `code/tidecore.c`, `code/corehyb.py`: full-Coriolis solver. Spherical-harmonic expansion (L = 24) inside
  0.97R, matched to the TAR outside. Main entry point:
  `solve_hybrid(model, omega, q, m, L=24, mode='full'|'tar', gamma=0.003*omega, r_m=0.97, r_fric=0.78)`.

## Reproducing the results

All commands run from `code/`. Runtimes are for two CPU cores.

| Result | Command | Time |
| --- | --- | --- |
| Non-rotating torque scan | `python3 scan_nonrot.py ../models/co06_hot_w002.npz` | under a minute |
| TAR torque maps | `python3 run_maps.py ../models/co06_hot_w002.npz w002` | about 10 min |
| Full Coriolis vs TAR | `python3 fullscan2.py ../models/co06_hot_w002.npz w002a 5:-2,3.4:-2 9 0.003 24 0.97 0.78 tar` | about 6 min per case |
| Large-q scan, full Coriolis | `python3 largeq_full.py ../models/co06_hot_w002.npz w002` | about 11 min |
| Convergence tests | `python3 fullconv2.py ../models/co06_hot_w002.npz 5 -2 0.02 0.04` | about 13 min |
| Spin-down table | `python3 spindown_full.py ../models/co06_hot_w002.npz w002` | about 4 hours (resumable) |
| Figures | `python3 fig_full.py`, `python3 fig_de.py`, and the other `fig_*.py` | seconds each |

`fullscan2.py` arguments: model, output tag, cases as `q:m` pairs, number of frequencies, friction γ/ω, L,
matching radius, friction radius, and `tar` to also run the TAR. Rebuilding the models:
`python3 make_models.py` in `wdmodel/`, then `python3 build_de.py` and `python3 build_variants.py` in `models/`.

## Conventions

Perturbations go as exp(imφ − iωt), ω > 0 in the rotating frame, q = 2Ω_s/ω. m = +2 is prograde; m = −2 is
retrograde (white dwarf spinning faster than the orbit). Solver units are G = M = R = 1, ω̂ = ω/√(GM/R³).
Torque T = T₀F with T₀ = G M′² R⁵/a⁶, the physical field is 2 Re of the complex amplitude, and
F includes W₂₂² = 3π/10, all as in Fuller & Lai (2012). Cowling approximation, rigid rotation, no
centrifugal distortion, outgoing-wave outer boundary at 0.99R.

## Putting it on GitHub

1. Create an empty repository on github.com (no README or licence, so the first push doesn't conflict).
   Keeping it private until the checks are done is sensible.
2. From this folder:

   ```bash
   git init
   git add .
   git commit -m "Rotating dynamical tides in white dwarfs: code, models, results"
   git branch -M main
   git remote add origin https://github.com/YOUR-NAME/YOUR-REPO.git
   git push -u origin main
   ```

The whole folder is about 100 MB and the largest file is 12 MB, within GitHub's limits. No licence is
included. Without one, others may view the code but have no right to reuse it, so add a `LICENSE` file
(MIT and BSD-3-Clause are common for research code) before making the repository public.

## References

- Fuller & Lai 2012, *Dynamical tides in compact white dwarf binaries: tidal synchronization and dissipation*,
  [arXiv:1108.4910](https://arxiv.org/abs/1108.4910)
- Fuller & Lai 2014, *Dynamical tides in compact white dwarf binaries: influence of rotation*,
  [arXiv:1406.2717](https://arxiv.org/abs/1406.2717)
- Townsend 2020, *Improved asymptotic expressions for the eigenvalues of Laplace's tidal equations*,
  [arXiv:2006.12596](https://arxiv.org/abs/2006.12596)
