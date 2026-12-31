# Data formats

## Case names

Every run is named by its physical parameters:

```
X_m1_M6_K0.3_e0.5_a1_t0.875_s1
│  │  │  │    │    │  │      └ sigma   accommodation coefficient
│  │  │  │    │    │  └ tau_w  wall temperature / total temperature
│  │  │  │    │    └ alpha     length of the contraction / inlet height
│  │  │  │    └ eta            throat ratio H_t / H
│  │  │  └ Kn                  mean free path / inlet height (0 = no collisions)
│  │  └ Mach number
│  └ initial state             0 flowing, 1 blocked
└ tag                          series (see below)
```

The throat section is 0.3 H long in every inlet run. Numerical parameters and the seed are in `cases/cases.csv`.

| Tag | Series |
|---|---|
| `W` | discharge factor at eta = 0.5 for several walls |
| `S` | starting map: throat ratios from 0.3 to 0.9 |
| `L`, `M` | duct length, Mach number |
| `R` | rarefied end and collisionless flow |
| `G2`, `G3`, `G4`, `Y2`, `Y3` | grid and particle-number checks |
| `X` | long runs, large-domain runs and confirmation runs |
| `T`, `V`, `Z`, `Y`, `YF`, `RS62`, `RS63` | wall temperature series, restart search, long runs, fine cells, repeated seeds |
| `H` | the sixteen blind cases |

## `cases/cases.csv`

One line per run. Lengths are in inlet heights H, times in H / sqrt(R T_inf).

| Column | Meaning |
|---|---|
| `group` | series used by `scripts/run_cases.py --group` |
| `name`, `tag` | see above |
| `start`, `mach`, `kn`, `eta`, `alpha`, `lt`, `tau_w`, `sigma` | physical parameters |
| `dx`, `ppc`, `t_end`, `seed` | cell size, particles per cell at free-stream density, end time, random seed |
| `x_up`, `y_top` | distance from the entrance to the upstream boundary, height of the upper boundary |

`data/results.csv` repeats these columns and adds `capture` (mean over the last quarter of the run), `std_error`, `drift` (last quarter minus the quarter before) and `discharge_factor` (blocked starts with capture below 0.97 only).

## `*.hist`

Text, about 80 lines, one per output interval:

| Column | Meaning |
|---|---|
| 1 | time |
| 2 | capture: mass flow through the exit / free-stream mass flow through the entrance area |
| 3 | number of simulated particles |
| 4 | collision count per unit time, in physical units |
| 5-7 | axial, transverse and rotational temperature (equilibrium box only, zero otherwise) |

## `*.txt`

The summary line printed by the solver. Its `capture` averages the second *half* of the run and is a quick look only. Every result in this repository uses the last quarter, from the history.

## `*.fld` and `data/fields/*.fld.xz`

Little-endian binary, time-averaged over the second half of the run:

| Bytes | Type | Contents |
|---|---|---|
| 12 | 3 x int32 | nx, ny, 2 |
| 32 | 4 x float64 | x of the first cell edge, cell size, duct length, eta |
| rest | float32 `[2][ny][nx][5]` | density, u, v, translational temperature, rotational temperature |

The first index is the side of the wall: 0 outside the duct, 1 inside. A cell cut by the wall has an entry on both sides. Density is in units of the free stream, velocity in sqrt(R T_inf), temperature in T_inf. Read a file with `runs.read_field(path)`, which also opens the `.xz` files.
