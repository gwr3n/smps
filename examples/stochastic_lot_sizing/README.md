# Stochastic lot sizing in SMPS

This is the five-period, four-scenario integer model from the supplied
`stochastic_lot_sizing.mod` and `stochastic_lot_sizing.dat`. The original files
are unchanged. No parser/library changes are required.

## Files and execution

- [lot_sizing.cor](lot_sizing.cor): nominal linear integer model (high/high path).
- [lot_sizing.tim](lot_sizing.tim): six information stages for five operating periods.
- [lot_sizing.sto](lot_sizing.sto): demand branches.
- [solve.py](solve.py): solve using this repository's FORTRAN reader and Gurobi.
- [test_model.py](test_model.py): scenario-indexed OPL translation, data checks,
  nonanticipativity regressions, independent dynamic programming, and policy feasibility.

With the repository's documented environment installed, run from the repository
root:

```bash
conda activate smps-fortran
python -m examples.stochastic_lot_sizing.solve
python -m pytest examples/stochastic_lot_sizing/test_model.py -q
```

The example requires GNU FORTRAN and a working Gurobi license, just like the
library. It neither downloads data nor writes solver artifacts.

## Formulation

At period `t`, `Xt` is nonnegative integer production, `It` is nonnegative
integer closing inventory and `Yt` is a binary setup decision. Rows encode:

- `BALt`: production + previous inventory - closing inventory = demand
  (initial inventory is zero).
- `CAPt`: production - maximum-remaining-demand bound * setup <= 0.
- `MINt`: setup - production <= 0.

The objective is expected setup + production + holding cost, including period-5
holding cost. The core stores **unweighted** costs; the library applies node
reach probabilities. There is no added terminal-inventory equality or capacity
restriction beyond the original setup/production bounds.

Setup and production in period `t` use only demands through `t-1`; closing
inventory also reflects demand `t`. All scenarios share production and setup
in periods 1 and 2. Period-3 production can depend on period-2 demand, and
period-4 production can depend on both uncertain demands. Inventories first
separate in period 2. The OPL model uses one pre-period history relation to link
setup, production and **opening** inventory `I[t-1]`, rather than closing `I[t]`.

The SMPS time partition implements this distinction:

| Information stage | Variables | Rows |
| --- | --- | --- |
| P1 | X1, Y1 | CAP1, MIN1 |
| P2 | I1, X2, Y2 | BAL1, CAP2, MIN2 |
| P3 | I2, X3, Y3 | BAL2, CAP3, MIN3 |
| P4 | I3, X4, Y4 | BAL3, CAP4, MIN4 |
| P5 | I4, X5, Y5 | BAL4, CAP5, MIN5 |
| P6 | I5 | BAL5 |

There are 16 information nodes, 39 variables and 39 constraints in the
deterministic equivalent. The final stage has only terminal inventory.

| Scenario | Probability | Demands, periods 1-5 | Parent | First different information stage |
| --- | --- | --- | --- | --- |
| hh | 0.25 | 20, 15, 25, 10, 20 | ROOT | P1 |
| hl | 0.25 | 20, 15, 20, 10, 20 | hh | P4 |
| lh | 0.25 | 20, 10, 25, 10, 20 | hh | P3 |
| ll | 0.25 | 20, 10, 20, 10, 20 | lh | P4 |

SMPS `SC` probabilities here are unconditional leaf probabilities, not the 0.5
conditional branch probabilities. Child scenarios inherit unchanged parent
data.

### Setup bounds and terminal inventory

The deterministic linking bounds are **maximum** total remaining demands:
`[90, 70, 55, 30, 20]`. They are not physical production capacities. Using each
scenario's realised remaining demand would restrict shared production to the
minimum over its descendants, excluding useful hedging policies. For example,
producing 85 initially is optimal although scenario `ll` has total demand 80.
Its five units of terminal stock incur holding cost; no terminal-zero constraint
or salvage credit is present. Only balance right-hand sides change by scenario.

## Verified solution

The SMPS model and independent OPL translation both solve to an expected total
cost of **556.625**, also verified by independent dynamic programming and an
actual OPL/CPLEX solve. One optimal policy is below; vectors list periods 1-5.

| Scenario | Production | Closing inventory | Setup |
| --- | --- | --- | --- |
| hh | 85, 0, 0, 5, 0 | 65, 50, 25, 20, 0 | 1, 0, 0, 1, 0 |
| hl | 85, 0, 0, 0, 0 | 65, 50, 30, 20, 0 | 1, 0, 0, 0, 0 |
| lh | 85, 0, 0, 0, 0 | 65, 55, 30, 20, 0 | 1, 0, 0, 0, 0 |
| ll | 85, 0, 0, 0, 0 | 65, 55, 35, 25, 5 | 1, 0, 0, 0, 0 |

The test fixes the corrected scenario-indexed formulation to the SMPS solution
and resolves it, checking every balance, setup bound and nonanticipativity
equality. Separate regressions reject production choices based on current demand.
