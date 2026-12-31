# -*- coding: utf-8 -*-
import json
import logging

import cobra
import pytest
from cobra.util.solver import solvers

from modelseedpy import MSFBA, MSMedia, MSModelUtil

SOLVERS = [
    "glpk",
    pytest.param(
        "gurobi",
        marks=pytest.mark.skipif("gurobi" not in solvers, reason="needs Gurobi"),
    ),
]


@pytest.fixture(autouse=True)
def one_process():
    configuration = cobra.Configuration()
    processes, configuration.processes = configuration.processes, 1
    yield
    configuration.processes = processes


@pytest.fixture(params=SOLVERS)
def model(request):
    """A is taken up and made into B by R1 (gene g1) or by R2 (g2), which is written backwards.

    bio1 consumes B. WASTE turns A into C, which is excreted.
    """
    model = cobra.Model("toy")
    model.solver = request.param
    a_e, a, b, c, c_e = (
        cobra.Metabolite(id, compartment=id[-2:])
        for id in (
            "cpd00001_e0",
            "cpd00001_c0",
            "cpd00002_c0",
            "cpd00003_c0",
            "cpd00003_e0",
        )
    )
    for id, stoichiometry, bounds, gene in (
        ("EX_cpd00001_e0", {a_e: -1}, (-1000, 1000), ""),
        ("EX_cpd00003_e0", {c_e: -1}, (-1000, 1000), ""),
        ("T1_c0", {a_e: -1, a: 1}, (0, 1000), ""),
        ("T2_c0", {c: -1, c_e: 1}, (0, 1000), ""),
        ("R1_c0", {a: -1, b: 1}, (0, 1000), "g1"),
        ("R2_c0", {b: -1, a: 1}, (-1000, 0), "g2"),
        ("WASTE_c0", {a: -1, c: 1}, (0, 1000), ""),
        ("bio1", {b: -1}, (0, 1000), ""),
    ):
        reaction = cobra.Reaction(id, lower_bound=bounds[0], upper_bound=bounds[1])
        reaction.add_metabolites(stoichiometry)
        reaction.gene_reaction_rule = gene
        model.add_reactions([reaction])
    model.objective = "bio1"
    return model


@pytest.fixture
def media():
    media = MSMedia.from_dict({"cpd00001": 10})
    media.id = "A"
    return media


def _saved(fba):
    """Returns the saved data, and the saved variables by reaction ID"""
    data = fba.generate_kbase_data("1/2/3", "1/4/5")
    json.dumps(data, allow_nan=False)
    variables = {}
    for kind, ref, prefix in (
        ("FBAReactionVariables", "modelreaction_ref", ""),
        ("FBACompoundVariables", "modelcompound_ref", "EX_"),
        ("FBABiomassVariables", "biomass_ref", ""),
    ):
        for variable in data[kind]:
            variables[prefix + variable[ref].split("/")[-1]] = variable
    return data, variables


@pytest.mark.parametrize("pfba", [True, False])
def test_fba_uses_the_objective_of_the_model(model, media, pfba):
    fba = MSFBA(model, media, pfba=pfba)
    solution = fba.run()
    assert solution is fba.primary_solution
    assert solution.fluxes["bio1"] == pytest.approx(10)
    assert fba.objective_value() == pytest.approx(10)
    # The objective value of a pFBA solution is its total flux: uptake, T1, R1 or R2, and bio1
    assert solution.objective_value == pytest.approx(40 if pfba else 10)
    assert fba.id == "toy.fba"


def test_objective_reactions_replace_the_objective(model, media):
    fba = MSFBA(model, media, {"WASTE_c0": 2, "bio1": 1}, fva=False)
    fluxes = fba.run().fluxes
    assert fluxes["WASTE_c0"] == pytest.approx(10)
    assert fluxes["bio1"] == pytest.approx(0)
    assert fba.objective_value() == pytest.approx(20)


@pytest.mark.parametrize("pfba", [True, False])
def test_minimize(model, media, pfba):
    model.reactions.bio1.lower_bound = 3
    fba = MSFBA(model, media, {"bio1": 1}, maximize=False, pfba=pfba)
    assert fba.run().fluxes["bio1"] == pytest.approx(3)
    assert fba.fva_results.at["bio1", "maximum"] == pytest.approx(3)
    assert _saved(fba)[0]["maximizeObjective"] == 0


def test_unknown_objective_reaction_raises(model, media):
    with pytest.raises(ValueError, match="bio2"):
        MSFBA(model, media, {"bio1": 1, "bio2": 1})


@pytest.mark.parametrize(
    "knockouts, r1, r2, growth",
    [
        ({"gene_ko": ["g1"]}, 0, -10, 10),
        ({"reaction_ko": ["R2_c0"]}, 10, 0, 10),
        ({"gene_ko": ["g1"], "reaction_ko": ["R2_c0"]}, 0, 0, 0),
    ],
)
def test_knockouts(model, media, knockouts, r1, r2, growth):
    fluxes = MSFBA(model, media, fva=False, **knockouts).run().fluxes
    found = fluxes[["R1_c0", "R2_c0", "bio1"]].tolist()
    assert found == pytest.approx([r1, r2, growth])


def test_unknown_knockouts_are_skipped_with_a_warning(model, media, caplog):
    with caplog.at_level(logging.WARNING):
        fba = MSFBA(model, media, gene_ko=["g9"], reaction_ko=["R9_c0"], fva=False)
    assert "gene g9" in caplog.text and "reaction R9_c0" in caplog.text
    assert fba.run().fluxes["bio1"] == pytest.approx(10)


def test_clone_leaves_the_model_alone(model, media):
    options = {"gene_ko": ["g1"], "objective_reactions": {"WASTE_c0": 1}}
    fba = MSFBA(MSModelUtil.get(model), media, **options)
    assert fba.model is not model
    assert model.reactions.R1_c0.upper_bound == 1000
    assert model.reactions.EX_cpd00001_e0.lower_bound == -1000
    assert model.reactions.bio1.objective_coefficient == 1

    fba = MSFBA(MSModelUtil.get(model), media, clone=False, **options)
    assert fba.model is model
    assert model.reactions.R1_c0.upper_bound == 0
    assert model.reactions.EX_cpd00001_e0.lower_bound == -10
    assert model.reactions.bio1.objective_coefficient == 0


def test_saved_settings(model, media):
    fba = MSFBA(model, media, {"bio1": 1, "WASTE_c0": 0.5, "EX_cpd00003_e0": 0.25})
    fba.run()
    data, _ = _saved(fba)
    assert data["id"] == "toy.fba"
    assert (data["fbamodel_ref"], data["media_ref"]) == ("1/2/3", "1/4/5")
    assert data["biomassflux_objterms"] == {"bio1": 1}
    assert data["reactionflux_objterms"] == {"WASTE_c0": 0.5}
    # Excretion is negative in KBase
    assert data["compoundflux_objterms"] == {"cpd00003_e0": -0.25}
    assert data["objectiveValue"] == pytest.approx(10)
    assert data["maximizeObjective"] == 1
    assert (data["fva"], data["fluxMinimization"]) == (1, 1)
    assert data["numberOfSolutions"] == 1

    fba = MSFBA(model, media, pfba=False, fva=False, id="my.fba")
    fba.run()
    data, _ = _saved(fba)
    assert (data["fva"], data["fluxMinimization"], data["id"]) == (0, 0, "my.fba")


def test_saved_variables(model, media):
    fba = MSFBA(model, media, gene_ko=["g1"])
    fba.run()
    data, variables = _saved(fba)
    assert set(variables) == {reaction.id for reaction in model.reactions}
    keys = ("class", "value", "min", "max", "lowerBound", "upperBound", "variableType")
    for id, expected in {
        "bio1": ("Positive", 10, 10, 10, 0, 1000, "biomassflux"),
        "R2_c0": ("Negative", -10, -10, -10, -1000, 0, "flux"),
        "WASTE_c0": ("Blocked", 0, 0, 0, 0, 1000, "flux"),
        # Uptake is positive in KBase
        "EX_cpd00001_e0": ("Positive", 10, 10, 10, None, 10, "drainflux"),
    }.items():
        for key, value in zip(keys, expected):
            if isinstance(value, (int, float)):
                value = pytest.approx(value, abs=1e-6)
            if value is not None:
                assert variables[id][key] == value, (id, key)
    bounds = fba.model.reactions.EX_cpd00001_e0.bounds
    assert variables["EX_cpd00001_e0"]["lowerBound"] == -bounds[1]


def test_saved_ranges(model, media):
    fba = MSFBA(model, media)
    fba.run()
    _, variables = _saved(fba)
    for id, low, high, kind in (
        ("R1_c0", 0, 10, "Positive variable"),
        ("R2_c0", -10, 0, "Negative variable"),
    ):
        variable = variables[id]
        assert (variable["min"], variable["max"]) == pytest.approx((low, high))
        assert variable["class"] == kind


def test_without_fva_the_ranges_are_the_bounds(model, media):
    fba = MSFBA(model, media, fva=False)
    fba.run()
    variable = _saved(fba)[1]["R2_c0"]
    assert (variable["min"], variable["max"], variable["class"]) == (
        -1000,
        0,
        "unknown",
    )


def test_secondary_solutions(model, media):
    fba = MSFBA(model, media, gene_ko=["g1"])
    fba.run()
    other = MSFBA(model, media, gene_ko=["g2"])
    other.run()
    small = model.copy()
    small.remove_reactions(["R2_c0"])
    third = MSFBA(small, media)
    third.run()
    fba.add_secondary_solution(other.primary_solution, other.fva_results)
    fba.add_secondary_solution(third.primary_solution, third.fva_results)
    fba.add_secondary_solution(third.primary_solution)

    data, variables = _saved(fba)
    assert data["numberOfSolutions"] == 4
    r2 = variables["R2_c0"]
    assert r2["value"] == pytest.approx(-10)
    assert r2["other_values"] == pytest.approx([0, 0, 0])
    # Without a computed range, the bounds are used
    assert r2["other_min"] == pytest.approx([0, -1000, -1000])
    uptake = variables["EX_cpd00001_e0"]
    assert uptake["other_values"] == pytest.approx([10, 10, 10])
    assert uptake["other_max"] == pytest.approx([10, 10, 10])
    assert uptake["other_min"][:2] == pytest.approx([10, 10])


def test_secondary_solutions_without_ranges(model, media):
    fba = MSFBA(model, media)
    fba.add_secondary_solution(fba.run())
    r1 = _saved(fba)[1]["R1_c0"]
    assert len(r1["other_values"]) == 1
    assert r1["other_min"] == r1["other_max"] == []


def test_existing_solution(model, media):
    """KBUtilLib saves the solutions of gap-filling like this"""
    solution = cobra.flux_analysis.pfba(MSFBA(model, media).model)
    assert solution.objective_value > 10
    data, variables = _saved(MSFBA(model, media, primary_solution=solution))
    assert data["objectiveValue"] == pytest.approx(10)
    assert variables["bio1"]["value"] == pytest.approx(10)


def test_objective_that_is_not_a_sum_of_fluxes(model, media):
    fba = MSFBA(model, media, clone=False, pfba=False, fva=False)
    limit = model.problem.Variable("limit", lb=0, ub=4)
    model.add_cons_vars(limit)
    model.objective = limit
    fba.run()
    assert fba.objective_value() == pytest.approx(4)


def test_saving_without_a_solution_raises(model, media):
    with pytest.raises(ValueError, match="run"):
        MSFBA(model, media).generate_kbase_data("1/2/3", "1/4/5")


@pytest.mark.parametrize(
    "low, high, expected",
    [
        (None, 1, "unknown"),
        (0, None, "unknown"),
        (0, 0, "Blocked"),
        (-1e-9, 1e-9, "Blocked"),
        (1, 2, "Positive"),
        (0, 2, "Positive variable"),
        (-1e-9, 2, "Positive variable"),
        (-2, -1, "Negative"),
        (-2, 0, "Negative variable"),
        (-2, 1e-9, "Negative variable"),
        (-2, 2, "Variable"),
    ],
)
def test_variable_class(low, high, expected):
    assert MSFBA.get_variable_class(low, high) == expected


def test_nothing_is_taken_up_without_media(model):
    assert model.slim_optimize() > 0
    fba = MSFBA(model, None, fva=False)
    assert fba.run().fluxes["bio1"] == pytest.approx(0)
    assert fba.model.reactions.EX_cpd00001_e0.bounds == (0, 100)
