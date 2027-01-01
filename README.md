<img src="arts/cover.webp" alt="Cover of The Knudsen-Kantrowitz Boundary" width="280">

# The Knudsen-Kantrowitz Boundary
> Continuum-to-rarefied limits of hypersonic inlet flows: when can an inlet still swallow its shock as the air thins?

A supersonic inlet starts only if its throat can pass the air that has crossed a strong shock. The Kantrowitz limit gives the smallest throat ratio that does this. It depends on Mach number alone, because it assumes a gas without a mean free path. Small models, high-altitude vehicles and micro-devices work where that assumption fails.

This repository asks how the limit moves as the Knudsen number rises. It holds a particle solver, all 389 runs with their inputs, a closed formula with a blind test, every figure script, and a 70-page research proposal.

![First map of the boundary at Mach 6, cold and hot wall.](figures/map.png)
*First map of the boundary at Mach 6. Each symbol combines two runs, one started from free-stream flow and one from a blocked duct. Dotted: classical limit, 0.634.*

**Status:** pilot study. One code, two dimensions, no experiment. Read [Known limitations](#known-limitations) before using a number.

## Main findings

1. **Wall temperature decides the direction.** At Kn = 0.1 and Mach 6 the starting limit moves from 0.634 to 0.58 on a cold wall (easier) and to 0.84 on a hot wall (harder).
2. **A wall at about a quarter of the total temperature is neutral.** There the classical limit holds, from Kn = 0.03 to 0.3.
3. **One measurement predicts the limit.** The limit computed from the discharge factor at a single throat ratio agrees with the directly observed one within 2.7%.
4. **On ordinary walls thinner air does not rescue an unstarted inlet.** The flow rate recovers above Kn = 0.3 to 1, but never to the full stream.
5. **On very smooth hot walls it does.** With accommodation 0.3, one fixed inlet starts at Kn = 0.01, fails from 0.03 to 0.3, and starts again at 0.4. This is a prediction of one code and still needs independent confirmation.
6. **A formula with five constants reproduces it.** Its rms error is 3.6% on sixteen random cases drawn after the constants were fixed. Using the classical limit unchanged gives 28%.

## Contents
- [Definitions](#definitions)
- [The formula](#the-formula)
- [Quick start](#quick-start)
- [Repository layout](#repository-layout)
- [Results](#results)
- [The restart window](#the-restart-window)
- [Testing the formula](#testing-the-formula)
- [The solver](#the-solver)
- [Verification](#verification)
- [Reproducing the results](#reproducing-the-results)
- [Known limitations](#known-limitations)
- [Corrections and dead ends](#corrections-and-dead-ends)
- [Next steps](#next-steps)
- [Citation and licence](#citation-and-licence)

## Definitions

| Symbol | Meaning |
|---|---|
| η = H_t / H | throat ratio |
| Kn = λ / H | Knudsen number, with λ = (μ/ρ) √(π / 2RT) in the free stream |
| τ = T_w / T_0 | wall temperature over free-stream total temperature. "Cold" is 0.15, "hot" is 0.875 |
| σ | accommodation: 1 for a fully diffuse wall, 0 for a mirror |
| α, L_t | lengths of the contraction and of the throat section. Λ = (α + L_t) / H |
| C | capture: mass flow through the inlet over the mass flow the stream supplies |
| η_K | Kantrowitz limit, 0.634 at Mach 6 for γ = 1.4 |
| 𝒟 = C η_K / η | discharge factor of the unstarted inlet: actual over inviscid choked flow |
| **η_K∘** | **Knudsen-Kantrowitz boundary**: the smallest η that starts from the blocked state |

The boundary is the throat ratio at which the unstarted inlet can just pass the whole stream:

```math
\eta\,\mathcal{D}(M,\mathrm{Kn},\eta,\Lambda,\tau,\sigma)=\eta_K(M)
```

If 𝒟 > 1 the inlet starts more easily than the classical limit says. If 𝒟 < 1 it is harder.

## The formula

```math
\mathcal{D}=\frac{\mathcal{D}_v+z\,\mathcal{D}_m}{1+z},\qquad z=\left(\frac{\mathrm{Kn}}{0.80}\right)^2
```

```math
\mathcal{D}_v=\exp\left\{\frac{\sqrt{\Lambda\,\mathrm{Kn}}}{\eta}\left[0.23\,(1-\tau)-\frac{0.85\,\tau}{1+0.70\,\frac{2-\sigma}{\sigma}\sqrt{\mathrm{Kn}/\eta}}\right]\right\}
```

```math
\mathcal{D}_m=\eta_K\,\eta^{\,0.85\,\sigma-1}
```

- **𝒟_v** is the viscous part. The first term in the bracket is the gain from cooling, the second is friction, which slip relieves.
- **𝒟_m** is the molecular part, transmission without collisions.
- The two are bridged around Kn = 0.80. Above Kn = 100, 𝒟 = 𝒟_m.

| Constant | Value | Bootstrap sd | Meaning |
|---|---|---|---|
| A | 0.23 | 0.01 | gain from cooling by the wall |
| B | 0.85 | 0.03 | loss from friction on a warm wall |
| C_s | 0.70 | 0.07 | relief of friction by slip |
| Kn_c | 0.80 | 0.06 | where molecular transmission takes over |
| E | 0.85 | 0.02 | loss per diffuse reflection |

```console
$ python3 python/kk_boundary.py 6 0.05 1 0.6 1      # M  Kn  alpha  tau_w  sigma
Kantrowitz limit            0.634
Knudsen-Kantrowitz boundary 0.716
```

![Anatomy of the formula.](figures/anatomy.png)
*The parts of the formula at Mach 6, η = 0.5, α = 1. Friction and cooling multiply to give the viscous part, which is then bridged to the molecular value.*

![The boundary as a surface.](figures/surface.png)
*The boundary from the formula at Mach 6, α = 1: (a) diffuse wall, against Kn and wall temperature; (b) hot wall, against Kn and accommodation. On the heavy line the classical limit is exact.*

Starting limit from the formula at Mach 6, σ = 1, α = 1 (a dash means that no contracting inlet starts from the blocked state):

| τ | Kn = 0.001 | 0.003 | 0.01 | 0.03 | 0.1 | 0.3 | 1 |
|---|---|---|---|---|---|---|---|
| 0.1 | 0.63 | 0.63 | 0.62 | 0.61 | 0.58 | 0.57 | 0.69 |
| 0.3 | 0.64 | 0.64 | 0.64 | 0.65 | 0.65 | 0.67 | 0.79 |
| 0.5 | 0.65 | 0.65 | 0.67 | 0.68 | 0.71 | 0.76 | 0.88 |
| 0.7 | 0.65 | 0.67 | 0.69 | 0.72 | 0.77 | 0.84 | 0.95 |
| 0.9 | 0.66 | 0.68 | 0.71 | 0.75 | 0.82 | 0.92 | - |

For another Mach number multiply by η_K(M) / 0.634: 1.06 at Mach 4, 0.98 at Mach 8, 0.97 at Mach 10. Columns below Kn = 0.01 are extrapolated.

## Quick start

Needs a C compiler and Python 3 with the packages in `requirements.txt`. The proposal also needs a TeX distribution.

```bash
git clone https://github.com/pardhuvarmax/knudsen-kantrowitz
cd knudsen-kantrowitz
pip install -r requirements.txt
make            # build bin/dsmc
make test       # formula, theory and data checks (seconds)
make check      # rerun two cases and compare them byte for byte with the stored runs (minutes)
make figures    # regenerate every figure from the stored data
make proposal   # build the PDF
```

One case by hand, a blocked inlet with a hot wall at Kn = 0.3:

```bash
#        mode M  Kn  eta alpha Lt  tau_w sigma dx     ppc T  seed out
bin/dsmc 1    6  0.3 0.5 1     0.3 0.875 1     0.0333 18  9  51   my_run
```

## Repository layout

| Path | Contents |
|---|---|
| `src/dsmc.c` | The particle solver, one file, no dependencies beyond the C library. Usage is in its header. |
| `python/kk_boundary.py` | The formula as a command-line tool, standard library only. |
| `python/formula.py` | Fit, bootstrap, frozen constants and blind test (`fit`, `blind`, `holdout-list`). |
| `python/boundary_layer.py` | Compressible laminar boundary layer with velocity slip and temperature jump. |
| `python/duct_layer.py`, `continuum_model.py` | Two estimates of the discharge factor from boundary-layer theory. |
| `python/free_molecular.py`, `free_molecular_scan.py` | Ray tracing of the collisionless limit, independent of the solver. |
| `python/runs.py` | Loads histories and fields; shared plot style. |
| `python/figures_main.py`, `figures_extended.py`, `cover.py` | All figures. `figures_extended.py NAME` draws one of its own. |
| `python/tables.py`, `results_csv.py` | Run tables of the proposal; `data/results.csv`. |
| `cases/cases.csv` | Inputs of all 389 runs. `cases/domain_study.csv`: the seven very-large-domain runs. |
| `scripts/run_cases.py` | Runs any case, group or everything, and can compare with the stored runs. |
| `scripts/run_verification.sh` | Verification cases, domain study and the title-page field. |
| `data/results.csv` | One line per run: inputs, capture, standard error, drift, discharge factor. |
| `data/runs/` | History and solver summary of every run. |
| `data/fields/` | The 28 flow fields used by the figures, xz-compressed. |
| `data/verification/`, `data/domain_study/` | Reflected shock, equilibrium box, domain-size runs. |
| `data/superseded_small_domain/` | 130 replaced runs, kept as a record. **Do not use them for results** (see [below](#corrections-and-dead-ends)). |
| `figures/` | PNG versions of the figures. The PDFs are in `proposal/fig/`. |
| `proposal/` | LaTeX source and the built PDF. |
| `docs/` | `data_format.md`: case names, columns, binary fields. `reproducibility.md`: which runs were repeated. |
| `tests/` | Automated checks. |

## Results

Unless stated otherwise: Mach 6, α = 1, L_t = 0.3 H, σ = 1, γ = 1.4.

### Two states survive far from the continuum

Every geometry is computed twice. The *flowing* start fills the domain with free stream. The *blocked* start fills the duct with hot stagnant gas. If the two end in different flows, both states exist.

![Mach number from both initial states.](figures/fields.png)
*Mach number at η = 0.5. Each panel joins two runs: flowing start above the axis, blocked start below. White line: M = 1. Cold wall, left: two states. Hot wall, right: one.*

With a cold wall two states still exist at Kn = 0.1. At Kn = 0.3 none was found for either diffuse wall, so "started" and "unstarted" no longer name different flows.

![Unstarted inlet with a hot wall at six Knudsen numbers.](figures/seqhot.png)
*Unstarted inlet with a hot wall from Kn = 0.01 to 3. The shock thickens until it disappears, but the exit stays sonic.*

### The starting limit

"Predicted" uses the discharge factor measured at η = 0.5 only. "Observed" is found from runs at several throat ratios. The classical value is 0.634.

| Kn | cold: predicted | cold: observed | diff. | hot: predicted | hot: observed | diff. |
|---|---|---|---|---|---|---|
| 0.01 | 0.644 | 0.648 | -0.6% | 0.744 | 0.724 | +2.7% |
| 0.03 | 0.622 | 0.619 | +0.5% | 0.775 | 0.773 | +0.2% |
| 0.1 | 0.585 | 0.580 | +0.8% | 0.856 | 0.844 | +1.3% |
| 0.3 | 0.566 | 0.577 | -1.9% | 0.971 | 0.957 | +1.5% |

The scaling used for the prediction was introduced after the first runs had been seen, so this is encouraging but not an independent test.

### The discharge factor

![Discharge factor against Knudsen number for five walls.](figures/discharge.png)
*Discharge factor of the unstarted inlet at η = 0.5. Bars at right: collisionless flow. Dotted: boundary-layer theory.*

| Wall | Kn = 0.01 | 0.03 | 0.1 | 0.3 | 1 | 3 | no collisions |
|---|---|---|---|---|---|---|---|
| cold, σ = 1 | 0.984 | 1.028 | 1.092 | 1.125 | 0.979 | 0.823 | 0.733 |
| cold, σ = 0.5 | - | 1.046 | 1.087 | 1.113 | 1.089 | 1.026 | 0.979 |
| hot, σ = 0.1 | 0.939 | 0.958 | 0.946 | 0.972 | 1.182 | 1.184 | 1.202 |
| hot, σ = 0.5 | 0.879 | 0.863 | 0.798 | 0.741 | 0.837 | 0.930 | 0.984 |
| hot, σ = 1 | 0.853 | 0.796 | 0.697 | 0.586 | 0.603 | 0.679 | 0.743 |

- **The hot diffuse wall has a minimum between Kn = 0.3 and 1**, in the transitional regime. It is the behaviour of a Knudsen minimum.
- **Accommodation matters at every Knudsen number tested.**
- **Boundary-layer theory gives the right sign and order, not the size.** For the hot diffuse wall at Kn = 0.01 it overestimates the loss 1.8 times.

### The neutral wall

![Discharge factor against wall temperature and Knudsen number.](figures/wallt.png)
*Discharge factor at η = 0.5 against (a) wall temperature and (b) Knudsen number. Symbols: runs. Lines: formula.*

| τ | Kn = 0.01 | 0.03 | 0.1 | 0.3 | 1 | 3 |
|---|---|---|---|---|---|---|
| 0.3 | 0.955 | 0.971 | 0.989 | 0.948 | 0.822 | 0.751 |
| 0.5 | 0.919 | 0.902 | 0.864 | 0.774 | 0.704 | 0.713 |
| 0.7 | 0.883 | 0.841 | 0.768 | 0.659 | 0.637 | 0.690 |

The discharge factor crosses one at τ = 0.22, 0.28 and 0.26 for Kn = 0.03, 0.1 and 0.3. Boundary-layer theory gives 0.145 as Kn → 0.

![Density and temperature with a cold and a hot wall.](figures/rhot.png)
*Why the wall matters. Density (top) and temperature (bottom) at Kn = 0.1. Dense gas on the cold wall carries nearly its share of the flow, and the core is cooled. Next to the hot wall the slow layer is lost area.*

### Fixed geometry

A real inlet keeps its throat ratio while the air thins.

![Capture at fixed geometry.](figures/valley.png)
*Capture of inlets of fixed geometry with diffuse walls. Solid: flowing start. Dotted: blocked start.*

With a hot wall and η = 0.5 the capture falls to 0.46 and climbs to 0.58 in collisionless flow. This is a valley in *flow rate*. It is not a valley in *starting*, because the capture never returns to one.

### History, length and Mach number

![Effect of history, length and Mach number.](figures/direct.png)
*(a) Difference in capture between the two initial states. (b) Discharge factor for three duct lengths. (c) The same for three Mach numbers.*

- **Length:** at Kn = 0.1, from α = 0.5 to 2, 𝒟 falls from 0.74 to 0.59 on the hot wall and rises from 1.04 to 1.16 on the cold one.
- **Mach number:** from Mach 4 to 8, 𝒟 changes by at most 3%. Nearly all of the Mach dependence is already in η_K.

## The restart window

Can an inlet that starts in dense air fail higher up, and start again higher still? With diffuse walls, no. With very smooth hot walls (σ = 0.3, τ = 0.875, α = 2), yes in these runs.

![Capture of two inlets with smooth hot walls.](figures/restart.png)
*Where the filled symbols lie below the open ones, the blocked inlet does not start although the flowing one runs.*

Final capture from the blocked start, η = 0.72:

| Kn | 0.01 | 0.03 | 0.1 | 0.2 | 0.3 | 0.4 | 0.5 | 1 | 3 |
|---|---|---|---|---|---|---|---|---|---|
| capture | starts | 0.960 | 0.907 | 0.897 | 0.916 | 0.998 | 0.982 | 0.951 | 0.922 |
| state | started | **fails** | **fails** | **fails** | **fails** | started | one state | one state | one state |

Above Kn = 0.5 the loss is molecular and has nothing to do with starting: both initial states give the same flow.

**Why it closes.** At σ = 0.3 the slip length is 5.7 mean free paths. By Kn = 0.3 it exceeds the throat height, and the gas moves almost as a plug: 81% of the axis velocity at the wall, against 48% on a diffuse wall.

![Slip and the closing of the window.](figures/mech.png)
*(a) Velocity across the throat for smooth and diffuse walls. (b) Discharge factor of the same inlets while the blocked state exists.*

Checks made:

| Check | Result |
|---|---|
| Duration | run to t = 45, up to nine times longer. Kn = 0.3 is steady at 0.916; Kn = 0.4 clears slowly and settles at 0.99 |
| Random seed | η = 0.75, Kn = 0.3 with three seeds: all start |
| Cell size | 0.02 H instead of 0.033 H: 0.919 at Kn = 0.3, 0.996 at Kn = 0.4 |
| Domain | the window survived the change to the larger box |
| Second geometry | η = 0.75: fails at Kn = 0.1 and 0.2 (0.949), starts at 0.3. α = 1, η = 0.66: 0.908 at 0.1, 1.00 at 0.3 |
| Rougher wall | σ = 0.5, η = 0.8: no window (0.86, 0.87, 0.89 at Kn = 0.3, 0.5, 1) |

![Long histories on both sides of the restart.](figures/long.png)
*Capture against time at η = 0.72 on both sides of the restart. A run of ordinary length would have misread the Kn = 0.4 case.*

The condition is severe. Air on ordinary metal has σ between 0.8 and 1, so a window would have to be sought with helium or with atomically smooth, clean walls.

## Testing the formula

![Formula against the particle method.](figures/parity.png)
*Discharge factor from the formula against the runs: (a) the runs used in the fit, (b) the blind cases. Band: ±5%.*

The constants were fitted to 137 runs, rounded and frozen. Sixteen new cases were then drawn at random with a recorded seed (20270101), varying all six parameters at once, and computed.

| Data | Cases | rms error | largest | rms without the formula (𝒟 = 1) |
|---|---|---|---|---|
| fit, all | 143 (137 + 6 later) | 3.2% | 12% | 33% |
| fit, η ≥ 0.5 | 123 | 2.8% | 7.7% | |
| **blind** | **16** | **3.6%** | **6.7%** | **28%** |

Thirteen of the sixteen blind cases lie within 5%, and the mean error is +1.1%.

| M | Kn | η | α | τ | σ | C | 𝒟, run | 𝒟, formula | error |
|---|---|---|---|---|---|---|---|---|---|
| 4.5 | 0.045 | 0.58 | 1.1 | 0.38 | 0.80 | 0.837 | 0.950 | 0.954 | +0.4% |
| 4.6 | 0.19 | 0.66 | 1.5 | 0.64 | 0.81 | 0.748 | 0.744 | 0.787 | +5.7% |
| 4.8 | 0.31 | 0.51 | 1.3 | 0.83 | 0.34 | 0.635 | 0.812 | 0.841 | +3.6% |
| 5.0 | 0.047 | 0.61 | 1.3 | 0.47 | 0.79 | 0.860 | 0.913 | 0.919 | +0.7% |
| 5.5 | 0.19 | 0.60 | 1.8 | 0.43 | 0.39 | 0.866 | 0.925 | 0.987 | +6.7% |
| 7.3 | 0.42 | 0.78 | 0.9 | 0.82 | 0.71 | 0.924 | 0.739 | 0.735 | -0.5% |
| 7.4 | 0.075 | 0.52 | 1.4 | 0.77 | 0.35 | 0.702 | 0.841 | 0.851 | +1.1% |
| 7.4 | 1.4 | 0.77 | 1.5 | 0.62 | 0.92 | 0.795 | 0.643 | 0.673 | +4.7% |
| 7.5 | 0.32 | 0.62 | 1.8 | 0.73 | 0.22 | 0.973 | 0.977 | 0.923 | -5.5% |
| 8.2 | 0.13 | 0.57 | 1.8 | 0.84 | 0.71 | 0.615 | 0.668 | 0.691 | +3.4% |
| 8.2 | 0.17 | 0.65 | 1.1 | 0.87 | 0.92 | 0.704 | 0.670 | 0.691 | +3.2% |
| 8.7 | 0.75 | 0.65 | 1.7 | 0.75 | 0.32 | 0.953 | 0.904 | 0.860 | -4.9% |
| 8.8 | 0.14 | 0.72 | 0.6 | 0.81 | 0.77 | 0.976 | 0.835 | 0.810 | -3.0% |
| 9.7 | 0.56 | 0.55 | 1.2 | 0.43 | 0.52 | 0.836 | 0.933 | 0.964 | +3.3% |
| 9.8 | 0.038 | 0.54 | 1.2 | 0.28 | 0.97 | 0.873 | 0.991 | 0.985 | -0.6% |
| 9.8 | 0.32 | 0.64 | 0.7 | 0.67 | 0.64 | 0.862 | 0.826 | 0.825 | -0.1% |

Against the observed starting limit the formula is within 5.2% (cold 0.625 / 0.617 / 0.602 / 0.593 and hot 0.706 / 0.748 / 0.817 / 0.907 at Kn = 0.01 / 0.03 / 0.1 / 0.3). It always underestimates the shift on the hot wall.

**Where it fails**

- **It does not contain the restart.** For the inlet above it predicts the loss of starting but no recovery. Do not use it to look for a window.
- **Narrow throats**, η < 0.4: errors reach 12%.
- **Below Kn = 0.01** it is an extrapolation. Its neutral wall tends to 0.21, theory gives 0.145.
- **Very high Kn** is closed by hand. On a cold wall the viscous exponential would in the end outgrow the bridge, so the formula switches to 𝒟_m above Kn = 100. From Kn = 10 to 100 it stays within 4% of 𝒟_m for Λ up to 2.3.

## The solver

`src/dsmc.c` is a direct simulation Monte Carlo code for one planar inlet.

| Item | Choice |
|---|---|
| Molecules | variable hard spheres, ω = 0.74, two rotational degrees of freedom (γ = 1.4) |
| Rotation | Borgnakke-Larsen exchange in one collision of five |
| Collision pairs | no-time-counter method, nearest of up to six candidates in the cell |
| Walls | Maxwell: diffuse at T_w with probability σ, specular otherwise; zero thickness |
| Cut cells | split, so that gas inside and outside never collides |
| Domain | upper half of the inlet, symmetry at y = 0, vacuum behind the exit |
| Boundaries | 0.8 H upstream and 1.25 H above for Kn ≤ 0.1; 2.4 H and 3 H for collisional runs above that |
| Time step | the smaller of 0.45 Δx / (u + 2√RT) and 0.3 mean collision times |
| Capture | mean over the last quarter of the run; *drift* is the difference from the quarter before |

The Knudsen number is based on viscosity. The mean free path of the collision model is 0.825 of that value. Runs take from one to eight minutes on one core, and longer for the restart cases. The cost grows as Kn⁻³.

## Verification

![Verification of the solver.](figures/verif.png)
*(a) Density behind a shock reflected from a wall; dashed: exact. (b) Relaxation of a box of gas; dotted: equilibrium. (c) Collisionless capture; symbols: solver, lines: ray tracing.*

| Test | Computed | Reference |
|---|---|---|
| Reflected shock, Mach 3: density | 4.48 | 4.492 (exact) |
| Reflected shock, Mach 3: temperature | 3.84 | 3.831 (exact) |
| Collisionless capture, hot, σ = 1 / 0.5 / 0.1 | 0.586 / 0.773 / 0.948 | 0.586 / 0.768 / 0.945 (ray tracing) |
| Boundary layer, Blasius | 1.7208 | 1.7208 (exact) |
| Boundary layer, Mach 6, C = Pr = 1 | 11.837 | 11.837 (exact) |

**Grid.** Hot wall, Kn = 0.03, η = 0.5: capture 0.6276, 0.6279 and 0.6279 for cells of 0.015, 0.010 and 0.0075 H.

**Domain.** Capture at η = 0.5 for three box sizes (upstream, upper boundary):

| Box | hot, Kn = 0.1 | 0.3 | 1 | 3 | cold, 0.1 | 0.3 |
|---|---|---|---|---|---|---|
| 0.8 H, 1.25 H | 0.549 | 0.494 | 0.514 | 0.558 | 0.861 | 0.898 |
| 2.4 H, 3 H | 0.543 | 0.462 | 0.473 | 0.537 | 0.860 | 0.890 |
| 5 H, 6 H | - | 0.461 | 0.466 | - | - | - |

**Error of one discharge factor:** 1 to 3%, from sampling (0.2 to 0.4%), remaining drift (below 1%), cells (below 1% for Kn ≥ 0.03, unknown at 0.01) and domain (up to 1%). The collision model was not varied.

## Reproducing the results

```bash
python3 scripts/run_cases.py --list                            # groups of cases
python3 scripts/run_cases.py --group blind_test --jobs 4 --check
python3 scripts/run_cases.py --all --jobs 8 --check            # everything: roughly ten core-hours
scripts/run_verification.sh                                    # verification, domain study, title page
python3 python/formula.py fit                                  # refit and bootstrap
python3 python/formula.py blind                                # score the frozen formula
python3 python/figures_extended.py restart                     # one figure
```

| Group | Runs | Purpose |
|---|---|---|
| `base` | 110 | first map, walls, length, Mach number, grids |
| `long_runs` | 48 | cases near the boundary, two to three times longer |
| `rarefied_end` | 22 | wide throats, and collisionless flow |
| `large_domain` | 122 | the cases at Kn ≥ 0.2 in the larger box |
| `restart_search` | 35 | smooth walls and long ducts; wall temperatures |
| `restart_confirm` | 36 | longer runs, seeds, finer cells, second geometry |
| `blind_test` | 16 | the test of the formula |

- New output goes to `data/rerun/`. The stored runs are never overwritten.
- `--check` compares histories **byte for byte**. 41 of the 389 cases, from all seven groups, were rerun with the released source, and every one was identical ([list](docs/reproducibility.md)). The rest were not rerun.
- The comparison depends on compiler flags. `make` uses `-ffast-math`, as the stored runs did. Without it one initial particle count rounds to 167999 instead of 168000, and some cases follow a different random sequence. Their capture then differs by the sampling error (0.859 and 0.862 in one case).
- `make figures` gives the figures of the proposal, pixel for pixel, on the machine where this was tested. Fonts may differ elsewhere.

## Known limitations

- **One code.** Nothing here has been repeated with an independent solver. The restart window is a prediction until it has.
- **No experiment.** There is no comparison with measured inlet data.
- **Two dimensions**, internal compression only, vacuum behind the exit. No back-pressure, side walls or external ramp.
- **Simple gas.** No vibration, dissociation or turbulence. At Mach 6 and above the first is not negligible in flight.
- **Simple wall.** Maxwell's model is crudest at low accommodation, exactly where the restart appears.
- **Kn = 0.01 is under-resolved.** The cells are larger than the local mean free path behind the shock.
- **Shorter runs.** The length, Mach-number and partial-accommodation series at Kn ≤ 0.1 were not repeated with longer runs and may shift by 2 to 3%.
- **One literature source, Jin et al. (2024), was read in abstract only.** It is the closest precedent for the rise and fall of captured flow with Knudsen number.

## Corrections and dead ends

Kept because they changed the results.

1. **Box too small.** The first series placed the boundaries at 0.8 H and 1.25 H for all Knudsen numbers. Molecules reflected from the inlet left the box before meeting the stream, so too much gas arrived. The effect is about 1% up to Kn = 0.1 but 4 to 8% for hot walls at Kn ≥ 0.3. All collisional cases above Kn = 0.1 were recomputed. The old runs are in `data/superseded_small_domain/`.
2. **Runs too short.** A flowing start can hold a capture of 0.9 for two time units and then collapse. Several inlets first read as started had unstarted later. Cases near the boundary were repeated two to three times longer, and the drift is now reported with every capture.
3. **"No restart exists" was wrong.** After the runs with diffuse walls the restart was withdrawn. The later search on smooth walls and longer ducts found it.
4. **Short ducts were the wrong place to look.** Friction, which causes the failure, needs length. The transmission of a smooth duct hardly depends on it. The window appeared in the longer duct.
5. **The slip regime was the wrong place too.** Slip relief was expected for Kn < 0.1. The recovery comes in transitional flow, above Kn = 0.3.
6. **A figure depended on file order.** The script for `long.png` took the first matching run, which could be the wrong inlet on another file system. The case is now named explicitly, and all figures were checked with the file order reversed.

![History of capture from two initial states.](figures/hist.png)
*Why duration matters: histories at Kn = 0.03, η = 0.5. The hot inlet (b) looks started at first and then collapses.*

## Next steps

1. Repeat six cases with SPARTA: Kn = 0.03 and 0.3 with cold and hot walls, and both sides of the restart. Required agreement: 2% in capture.
2. Resolve Kn = 0.01 properly and join it to a Navier-Stokes solution with slip walls.
3. Repeat the restart with another wall model (Cercignani-Lampis-Lord) and with back-pressure.
4. Extend the map to Mach 4 to 10 and add a three-dimensional case with side walls.

The full plan, with hypotheses and the test of each, is in the [proposal](proposal/Knudsen_Kantrowitz_Research_Proposal.pdf).

## Citation and licence

See [`CITATION.cff`](CITATION.cff); GitHub shows it under "Cite this repository". The code and data are under the [MIT licence](LICENSE).

Related repository: [hypersonic-shock-geometry](https://github.com/pardhuvarmax/hypersonic-shock-geometry), the geometry of a captured bow shock.

Main sources:

- A. Kantrowitz and C. duP. Donaldson, *Preliminary investigation of supersonic diffusers*, NACA, 1945.
- G. A. Bird, *Molecular Gas Dynamics and the Direct Simulation of Gas Flows*, Oxford, 1994.
- C. Borgnakke and P. S. Larsen, *Statistical collision model for Monte Carlo simulation of polyatomic gas mixture*, J. Comput. Phys., 1975.

The full reference list is in the proposal.
