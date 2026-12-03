"""Compare SMPS with a direct translation of the supplied OPL formulation."""

from functools import cache
from pathlib import Path

import gurobipy as gb
import numpy as np
import pytest

from smps.read import StochasticModel


SCENARIOS = ('hh', 'hl', 'lh', 'll')
DEMAND = ((20, 20, 20, 20), (15, 15, 10, 10), (25, 20, 25, 20),
          (10, 10, 10, 10), (20, 20, 20, 20))
SETUP = (100, 90, 110, 80, 95)
UNIT = (4, 4.2, 3.8, 4.1, 3.9)
HOLDING = (0.5, 0.6, 0.4, 0.7, 0.5)
CAPACITY = (90, 70, 55, 30, 20)


def reference_model() -> gb.Model:
    model = gb.Model('OPL_reference')
    production = model.addVars(5, 4, vtype=gb.GRB.INTEGER, name='production')
    inventory = model.addVars(5, 4, vtype=gb.GRB.INTEGER, name='inventory')
    setup = model.addVars(5, 4, vtype=gb.GRB.BINARY, name='setup')
    model.setObjective(gb.quicksum(
        0.25 * (SETUP[t] * setup[t, s] + UNIT[t] * production[t, s]
                + HOLDING[t] * inventory[t, s])
        for t in range(5) for s in range(4)
    ))
    for t in range(5):
        for s in range(4):
            previous = inventory[t - 1, s] if t else 0
            model.addConstr(inventory[t, s] == previous + production[t, s] - DEMAND[t][s])
            model.addConstr(production[t, s] <= CAPACITY[t] * setup[t, s])
            model.addConstr(setup[t, s] <= production[t, s])
            for other in range(s):
                if all(DEMAND[k][other] == DEMAND[k][s] for k in range(t)):
                    model.addConstr(production[t, s] == production[t, other])
                    model.addConstr(setup[t, s] == setup[t, other])
                if all(DEMAND[k][other] == DEMAND[k][s] for k in range(t + 1)):
                    model.addConstr(inventory[t, s] == inventory[t, other])
    return model


def optimize(model: gb.Model) -> None:
    model.Params.OutputFlag = 0
    model.Params.Threads = 1
    model.Params.MIPGap = 0
    model.Params.TimeLimit = 30
    model.optimize()
    assert model.Status == gb.GRB.OPTIMAL


@pytest.mark.parametrize(('period', 'first', 'second'), [(1, 0, 2), (2, 0, 1)])
def test_no_current_demand_lookahead(period: int, first: int, second: int) -> None:
    with reference_model() as model:
        model.Params.OutputFlag = 0
        model.Params.DualReductions = 0
        model.update()
        model.addConstr(model.getVarByName(f'production[{period},{first}]') == 0)
        model.addConstr(model.getVarByName(f'production[{period},{second}]') == 1)
        model.optimize()
        assert model.Status == gb.GRB.INFEASIBLE


def test_reference_matches_dynamic_program() -> None:
    distributions = (((20, 1.0),), ((15, 0.5), (10, 0.5)),
                     ((25, 0.5), (20, 0.5)), ((10, 1.0),), ((20, 1.0),))

    @cache
    def cost(period: int, stock: int) -> float:
        if period == 5:
            return 0.0
        bound = sum(max(demand for demand, _ in distribution)
                    for distribution in distributions[period:])
        return min(
            SETUP[period] * (quantity > 0) + UNIT[period] * quantity
            + sum(probability * (HOLDING[period] * (stock + quantity - demand)
                                 + cost(period + 1, stock + quantity - demand))
                  for demand, probability in distributions[period])
            for quantity in range(max(0, max(d for d, _ in distributions[period]) - stock),
                                  bound + 1)
        )

    with reference_model() as model:
        optimize(model)
        assert cost(0, 0) == pytest.approx(556.625, abs=1e-6)
        assert model.ObjVal == pytest.approx(cost(0, 0), abs=1e-6)


def test_smps_matches_opl() -> None:
    stochastic = StochasticModel(str(Path(__file__).with_name('lot_sizing')))
    try:
        assert stochastic.periods == ['P1', 'P2', 'P3', 'P4', 'P5', 'P6']
        assert set(stochastic.scenarios) == set(SCENARIOS)
        for s, name in enumerate(SCENARIOS):
            scenario = stochastic.scenarios[name]
            assert scenario.probability == pytest.approx(0.25)
            np.testing.assert_array_equal(scenario.b[1], [0, 0])
            np.testing.assert_allclose(scenario.c[1], [UNIT[0], SETUP[0]])
            np.testing.assert_array_equal(scenario.A[1, 1].toarray(), [[1, -90], [-1, 1]])
            for t in range(1, 5):
                stage = t + 1
                np.testing.assert_array_equal(scenario.b[stage], [DEMAND[t - 1][s], 0, 0])
                np.testing.assert_allclose(scenario.c[stage], [HOLDING[t - 1], UNIT[t], SETUP[t]])
                np.testing.assert_array_equal(scenario.vtype[stage], ['I', 'I', 'B'])
                np.testing.assert_array_equal(scenario.A[stage, stage].toarray(),
                                              [[-1, 0, 0], [0, 1, -CAPACITY[t]], [0, -1, 1]])
            np.testing.assert_array_equal(scenario.b[6], [DEMAND[4][s]])
            np.testing.assert_allclose(scenario.c[6], [HOLDING[4]])
            np.testing.assert_array_equal(scenario.A[6, 6].toarray(), [[-1]])

        with stochastic.generate_deterministic_equivalent() as model, reference_model() as reference:
            assert model.NumVars == 39
            assert model.NumConstrs == 39
            optimize(model)
            optimize(reference)
            assert model.ObjVal == pytest.approx(556.625, abs=1e-6)
            assert model.ObjVal == pytest.approx(reference.ObjVal, abs=1e-6)

            # Fix the OPL variables to the SMPS policy to check every original constraint.
            for s, name in enumerate(SCENARIOS):
                scenario = stochastic.scenarios[name]
                nodes = ['1'] + scenario.genealogy[1:]
                for t in range(5):
                    for prefix, label in (('X', 'production'), ('I', 'inventory'), ('Y', 'setup')):
                        node = nodes[t + (prefix == 'I')]
                        variable = model.getVarByName(f'{prefix}{t + 1}@{node}')
                        original = reference.getVarByName(f'{label}[{t},{s}]')
                        assert variable is not None and original is not None
                        original.LB = original.UB = round(variable.X)
            optimize(reference)
            assert model.ObjVal == pytest.approx(reference.ObjVal, abs=1e-6)
    finally:
        stochastic.nominal_model.dispose()
