# Population Dynamics Simulations

Two two-species models solved numerically with the Euler, second-order Runge-Kutta (RK2) and fourth-order Runge-Kutta (RK4) methods, with plots and timing comparisons.

## Models
**Predator-prey** (12 time units, step 0.001)

- prey′ = 2·prey − 0.02·predator·prey
- predator′ = 0.01·prey·predator − 1.06·predator
- Start: 100 prey, 15 predators

**Shark competition** between white tip (WTS) and black tip (BTS) sharks (5 time units, step 0.001)

- WTS′ = WTS − 0.27·BTS·WTS
- BTS′ = BTS − 0.20·WTS·BTS
- Start: 20 WTS, 15 BTS

## Files
| File | Contents |
|---|---|
| `PredatorPrey.py` | `PredatorPrey()` (Euler), `RK2()`, `RK4()` |
| `PredatorPrey.ipynb` | Runs, plots and times the three predator-prey solvers |
| `sharkCompetition.py` | `sharkCompetition()` (Euler), `RK2()`, `RK4()` |
| `sharkCompetition.ipynb` | Runs, plots and times the three competition solvers |
| `jjj.py` | Earlier draft of the shark model; not used by the notebooks |

Every solver accepts `DT` and `simLength` and returns three lists: time and the two populations.

## Run
```bash
pip install matplotlib jupyter
jupyter notebook
```

## Note
In `PredatorPrey.RK4()`, the intermediate predator slopes reuse the starting prey population, so it is not a strict fourth-order scheme for the coupled system.
