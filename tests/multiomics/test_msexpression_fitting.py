# -*- coding: utf-8 -*-
import cobra
import numpy as np
import pandas as pd
import pytest

from modelseedpy.core.msgenome import MSFeature, MSGenome
from modelseedpy.core.msmodelutl import MSModelUtil
from modelseedpy.fbapkg.mspackagemanager import MSPackageManager
from modelseedpy.multiomics.msexpression import MSExpression


def _gurobi():
    try:
        import gurobipy
        import optlang.gurobi_interface

        gurobipy.Model()
        return True
    except Exception:
        return False


SOLVERS = [
    "glpk",
    pytest.param(
        "gurobi", marks=pytest.mark.skipif(not _gurobi(), reason="needs gurobi")
    ),
]


@pytest.fixture(params=SOLVERS)
def model(request):
    """A becomes B directly (short) or in two steps (long1, long2); B is needed for growth."""
    model = cobra.Model("fit")
    model.solver = request.param
    a, b, x = [cobra.Metabolite(i + "_c0", compartment="c0") for i in "ABX"]
    for rxnid, mets, lower, rule in (
        ("EX_A", {a: -1}, -10, ""),
        ("short", {a: -1, b: 1}, -10, "g1"),
        ("long1", {a: -1, x: 1}, -10, "g2"),
        ("long2", {x: -1, b: 1}, -10, "g3"),
        ("bio1", {b: -1}, 1, ""),
    ):
        reaction = cobra.Reaction(rxnid, lower_bound=lower, upper_bound=10)
        reaction.add_metabolites(mets)
        reaction.gene_reaction_rule = rule
        model.add_reactions([reaction])
    model.objective = "bio1"
    return model


def _expression(type, **columns):
    size = len(next(iter(columns.values())))
    genes = [f"g{i + 1}" for i in range(size)]
    return MSExpression.from_dataframe(
        pd.DataFrame({"gene": genes, **columns}), type=type
    )


def _state(model):
    model.solver.update()
    return (
        len(model.variables),
        len(model.constraints),
        [r.bounds for r in model.reactions],
        str(model.objective),
        round(model.slim_optimize(), 6),
    )


def _groups(result):
    names = ("on_on", "on_off", "off_on", "off_off", "none_on", "none_off")
    return {name: set(result[name]) for name in names if result[name]}


# ExpressionActivationPkg


def _activation(model, on, off, **parameters):
    package = MSPackageManager.get_pkg_mgr(model).getpkg("ExpressionActivationPkg")
    package.build_package(on, off, **parameters)
    return model.optimize()


def test_objective_weights(model):
    # 1 unit through short costs 0.5, through long1 and long2 it costs 0.2
    solution = _activation(model, {}, {"short": 0.5})
    assert solution.objective_value == pytest.approx(0.2)
    assert solution.fluxes["short"] == pytest.approx(0)
    solution = _activation(model, {}, {"short": 0.5}, off_coeff=0.15)
    assert solution.objective_value == pytest.approx(0.15)
    solution = _activation(model, {"long1": 5}, {}, other_coef=1)
    assert solution.fluxes["short"] == pytest.approx(1)
    assert solution.objective_value == pytest.approx(1)


def test_flux_in_reverse_costs_the_same(model):
    model.reactions.bio1.bounds = (-1, -1)
    model.reactions.EX_A.upper_bound = 10
    solution = _activation(model, {}, {"short": 0.5}, other_coef=1)
    assert solution.fluxes["short"] == pytest.approx(-1)
    assert solution.objective_value == pytest.approx(0.5)


def test_activation_constraints_reward_flux_up_to_a_limit(model):
    parameters = {"other_coef": 0.1, "use_activation_constraints": True}
    solution = _activation(model, {"long1": 5}, {}, max_value=0.2, **parameters)
    assert solution.fluxes["long1"] > 0.199
    # One unit through short or long2 costs 0.1; long1 is worth 5 * 0.2
    assert solution.objective_value == pytest.approx(-0.9)
    solution = _activation(
        model, {"long1": 5}, {}, on_coeff=0.01, max_value=0.2, **parameters
    )
    assert solution.objective_value == pytest.approx(0.1 - 0.01 * 0.2)


# Abundance


def test_low_expression_diverts_flux(model):
    before = _state(model)
    data = _expression("RelativeAbundance", A=[0, 0.5, 0.5], B=[0.5, 0, 0])
    result = data.fit_model_expression_to_data(model, "A")
    assert _groups(result) == {
        "off_off": {"short"},
        "none_on": {"EX_A", "long1", "long2", "bio1"},
    }
    assert result["solution"].fluxes["long1"] == pytest.approx(1)
    result = data.fit_model_expression_to_data(MSModelUtil.get(model), "B")
    assert result["solution"].fluxes["short"] == pytest.approx(1)
    assert _state(model) == before


def test_weights_are_distances_to_the_threshold(model):
    # short is off with weight (0.2 - 0.1) / 0.2 = 0.5
    data = _expression("RelativeAbundance", A=[0.1, 0.3, 0.3])
    result = data.fit_model_expression_to_data(
        model, "A", deactivation_threshold=0.2, default_coef=0.4
    )
    assert result["solution"].objective_value == pytest.approx(0.5)
    result = data.fit_model_expression_to_data(
        model, "A", deactivation_threshold=0.2, default_coef=0.4, off_coef_override=9
    )
    assert result["solution"].objective_value == pytest.approx(0.8)


def test_activation(model):
    # long1 is on with weight (0.4 - 0.1) / 0.1 = 3, worth 3 * 0.001
    data = _expression("RelativeAbundance", A=[0.05, 0.4, 0.05])
    parameters = {"activation_threshold": 0.1, "default_coef": 0.1}
    result = data.fit_model_expression_to_data(model, "A", **parameters)
    assert _groups(result)["on_off"] == {"long1"}
    before = _state(model)
    for _ in range(2):
        result = data.fit_model_expression_to_data(
            model, "A", use_activation_constraints=True, **parameters
        )
        assert _groups(result)["on_on"] == {"long1"}
        assert result["solution"].objective_value == pytest.approx(0.1 - 0.003)
        assert _state(model) == before
    result = data.fit_model_expression_to_data(
        model, "A", use_activation_constraints=True, on_coef_override=0.01, **parameters
    )
    assert result["solution"].objective_value == pytest.approx(0.1 - 0.00001)


def test_every_expressed_reaction_can_be_on(model):
    data = _expression("RelativeAbundance", A=[0, 0.5, 0.5])
    result = data.fit_model_expression_to_data(
        model, "A", activation_threshold=0, deactivation_threshold=-1
    )
    assert set(result["on_on"] + result["on_off"]) == {"long1", "long2"}


def test_ratios_are_compared_by_their_distance_from_1(model):
    data = _expression("NormalizedRatios", A=[1.05, 1.9, 0.1])
    result = data.fit_model_expression_to_data(
        model, "A", activation_threshold=0.5, deactivation_threshold=0.1
    )
    assert _groups(result)["off_off"] == {"short"}
    assert _groups(result)["on_on"] == {"long1", "long2"}
    assert result["solution"].fluxes["long1"] == pytest.approx(1)


def test_reaction_values_must_belong_to_the_model(model):
    data = _expression("RelativeAbundance", A=[0, 0.5, 0.5])
    for target in (model, MSModelUtil.get(model)):
        reactions = data.build_reaction_expression(target)
        result = reactions.fit_model_expression_to_data(model, "A")
        assert result["solution"].fluxes["long1"] == pytest.approx(1)
    other = model.copy()
    other.remove_reactions(["short"])
    with pytest.raises(ValueError, match="Models must match.*short"):
        reactions.fit_model_expression_to_data(other, "A")


def test_essentiality(model):
    before = _state(model)
    model.reactions.bio1.lower_bound = 0.5
    model.reactions.short.upper_bound = 6
    data = _expression("RelativeAbundance", A=[0, 0.5, 0.5])
    result = data.fit_model_expression_to_data(
        model, "A", analyze_solution_essentiality=True
    )
    assert result["baseline_growth"] == pytest.approx(
        10
    )  # not limited to the fitted flux
    assert result["zero_flux_count"] == 1
    assert result["active_count"] == result["essential_count"] == 4
    assert result["reduced_count"] == 0
    assert set(result["none_on_reduced"]) == {"EX_A", "long1", "long2", "bio1"}
    assert result["on_on_reduced"] == result["off_on_reduced"] == []
    assert result["reactions"]["long1"] == {
        "expression_data_status": "none",
        "original_flux": pytest.approx(0.5),
        "ko_growth": 0,
        "growth_ratio": 0,
        "impact": "essential",
    }
    model.reactions.bio1.lower_bound = 1
    model.reactions.short.upper_bound = 10
    assert _state(model) == before


def test_essentiality_of_parallel_reactions(model):
    # Both ways are needed for the flux of 10, and the short one can carry 4 of it
    model.reactions.bio1.bounds = (0, 10)
    model.reactions.short.bounds = (4, 4)
    model.reactions.long1.bounds = (5, 6)
    data = _expression("RelativeAbundance", A=[0, 0.5, 0.5])
    result = data.fit_model_expression_to_data(
        model,
        "A",
        activation_threshold=0.1,
        analyze_solution_essentiality=True,
    )
    assert result["off_on_reduced"] == ["short"]
    assert result["reactions"]["short"]["growth_ratio"] == pytest.approx(0.6)
    assert result["reactions"]["short"]["impact"] == "reduced"
    assert result["reduced_count"] == 2
    assert set(result["on_on_reduced"]) == {"long1", "long2"}


def test_essentiality_without_growth(model):
    model.reactions.bio1.lower_bound = 0
    data = _expression("RelativeAbundance", A=[0, 0.5, 0.5])
    with pytest.raises(RuntimeError, match="does not grow"):
        data.fit_model_expression_to_data(
            model, "A", analyze_solution_essentiality=True
        )


def test_invalid_input(model):
    data = _expression("RelativeAbundance", A=[0, 0.5, 0.5])
    with pytest.raises(ValueError, match="must be greater"):
        data.fit_model_expression_to_data(model, "A", activation_threshold=1e-7)
    with pytest.raises(ValueError, match=r"'Z' not found.*\['A'\]"):
        data.fit_model_expression_to_data(model, "Z")
    with pytest.raises(ValueError, match="FPKM"):
        _expression("FPKM", A=[1]).fit_model_expression_to_data(model, "A")
    model.reactions.EX_A.lower_bound = 0
    with pytest.raises(RuntimeError, match="infeasible"):
        data.fit_model_expression_to_data(model, "A")


# Mutant growth rates


def test_mutant_growth_rates(model):
    before = _state(model)
    # Losing g1 or g4 slows growth, losing g3 does not, and g2 is in between
    data = _expression("NormalizedRatios", A=[0.2, 0.92, 1, 0.5, 1.1])
    model.reactions.bio1.gene_reaction_rule = "g1 and g3"
    result = data.fit_flux_to_mutant_growth_rate_data(model, "A")
    assert _groups(result) == {
        "on_on": {"short", "bio1"},
        "none_on": {"EX_A"},
        "none_off": {"long1"},
        "off_off": {"long2"},
    }
    assert result["on_genes"] == ["g1", "g4"]
    assert result["off_genes"] == ["g3", "g5"]
    assert result["genes_on_on"] == {
        "g1": {"on_rxns": ["short", "bio1"], "off_rxns": []}
    }
    assert result["genes_off_on"] == {
        "g3": {"on_rxns": ["bio1"], "off_rxns": ["long2"]}
    }
    assert result["genes_on_off"] == result["genes_off_off"] == {}
    assert (result["genes_on_norxn"], result["genes_off_norxn"]) == (["g4"], ["g5"])
    assert _state(model) == before


def test_mutant_weights(model):
    # short is off with weight 1 + 10 * (1.05 - 0.95) = 2
    data = _expression("NormalizedRatios", A=[1.05])
    result = data.fit_flux_to_mutant_growth_rate_data(model, "A", default_coef=1.5)
    assert result["solution"].objective_value == pytest.approx(2)
    assert result["genes_off_off"] == {"g1": {"on_rxns": [], "off_rxns": ["short"]}}
    # long1 is on with weight 1 + 10 * (0.9 - 0.4) = 6, worth 6 * 0.001
    data = _expression("NormalizedRatios", A=[0.93, 0.4])
    result = data.fit_flux_to_mutant_growth_rate_data(
        model, "A", default_coef=1, use_activation_constraints=True
    )
    assert result["on_on"] == ["long1"]
    assert result["solution"].objective_value == pytest.approx(1 - 0.006)


def test_mutant_data_of_reactions_and_aliases(model):
    genome = MSGenome()
    genome.add_features(
        [MSFeature("locus1", "", aliases=["g1"]), MSFeature("long1", "")]
    )
    table = pd.DataFrame({"id": ["locus1", "long1"], "A": [1, 0.1]})
    data = MSExpression.from_dataframe(table, genome, type="NormalizedRatios")
    result = data.fit_flux_to_mutant_growth_rate_data(model, "A")
    assert result["on_on"] == ["long1"]
    assert result["off_off"] == ["short"]
    assert list(result["genes_off_off"]) == ["locus1"]


def test_invalid_mutant_input(model):
    data = _expression("NormalizedRatios", A=[1])
    with pytest.raises(ValueError, match="must be less"):
        data.fit_flux_to_mutant_growth_rate_data(model, "A", activation_threshold=0.95)
    with pytest.raises(ValueError, match="'Z' not found"):
        data.fit_flux_to_mutant_growth_rate_data(model, "Z")
    with pytest.raises(ValueError, match="TPM"):
        _expression("TPM", A=[1]).fit_flux_to_mutant_growth_rate_data(model, "A")


# Fold changes

REFERENCE = {"EX_A": -3, "short": 1, "long1": 2, "long2": 2, "bio1": 3}


def _fold_change(model, reference=REFERENCE, type="Log2", **parameters):
    values = {"A": [5, 5, 5], "B": [6, 5, 5], **parameters.pop("values", {})}
    parameters.setdefault("quadratic_formulation", False)
    return _expression(type, **values).fit_flux_to_proteomics_fold_change_data(
        model, "A", "B", reference, **parameters
    )


def _rxns(entries):
    return {entry["rxn_id"] for entry in entries}


def test_fold_change(model):
    before = _state(model)
    result = _fold_change(model)
    assert result["target_flux"] == {"short": 2, "long1": 2, "long2": 2}
    fluxes = result["solution"].fluxes
    assert [fluxes[r] for r in result["target_flux"]] == pytest.approx([2, 2, 2])
    assert result["fold_changes"]["short"] == {
        "fold_change": 2,
        "target_fold_change": 2,
        "log2_fc": 1,
        "contributing_genes": ["g1"],
    }
    assert _rxns(result["reaction_matching"]["matched"]) == set(result["target_flux"])
    assert list(result["protein_changes"]["significant_implemented"]) == ["g1"]
    assert result["statistics"]["reactions_matched"] == 3
    assert result["statistics"]["flux_deviation_mean"] == pytest.approx(0)
    assert _state(model) == before


def test_quadratic_fold_change(model):
    if "gurobi" not in model.problem.__name__:
        with pytest.raises(ValueError, match="squared errors"):
            _fold_change(model, quadratic_formulation=True)
        return
    fluxes = _fold_change(model, quadratic_formulation=True)["solution"].fluxes
    assert fluxes["short"] == pytest.approx(2, abs=1e-3)


@pytest.mark.parametrize("change,limited", [(5, 3), (-5, 0.33)])
def test_large_fold_changes_are_limited(model, change, limited):
    values = {"B": [5 + change, 5, 5]}
    model.reactions.bio1.bounds = (0, 10)
    result = _fold_change(model, values=values)
    assert result["fold_changes"]["short"]["fold_change"] == 2**change
    assert result["solution"].fluxes["short"] == pytest.approx(limited)
    # Reaching the limited change counts as a match
    assert "short" in _rxns(result["reaction_matching"]["matched"])


def test_reverse_flux_keeps_its_direction(model):
    model.reactions.bio1.bounds = (-10, 10)
    model.reactions.EX_A.upper_bound = 10
    result = _fold_change(model, {"short": -1, "long1": 2, "long2": 2})
    assert result["solution"].fluxes["short"] == pytest.approx(-2)


def test_flux_in_the_wrong_direction_is_no_match(model):
    model.reactions.short.bounds = (-2, -2)
    result = _fold_change(model)
    (entry,) = [
        e for e in result["reaction_matching"]["not_matched"] if e["rxn_id"] == "short"
    ]
    assert entry["actual_fc"] == pytest.approx(-2)
    assert entry["reason"] == "fold_change_mismatch"


def test_much_more_flux_than_expected_is_no_match(model):
    model.reactions.short.bounds = (5, 5)
    result = _fold_change(model)
    assert "short" in _rxns(result["reaction_matching"]["not_matched"])


def test_reactions_without_reference_flux_get_no_target(model):
    result = _fold_change(model, {"short": 1, "long1": 0}, values={"B": [6, 9, 9]})
    assert result["target_flux"] == {"short": 2}
    not_matched = result["reaction_matching"]["not_matched"]
    assert {(e["rxn_id"], e["reason"]) for e in not_matched} == {
        ("long1", "no_reference_flux"),
        ("long2", "no_reference_flux"),
    }


def test_proteins_whose_change_is_not_in_the_flux(model):
    model.reactions.short.bounds = (1, 1)
    values = {"A": [5, 5, 5, 5, 5], "B": [6, 5.9, 4, 7, 5]}
    model.reactions.long1.bounds = (0.5, 0.5)
    result = _fold_change(model, values=values)
    changes = result["protein_changes"]
    assert list(changes["significant_implemented"]) == ["g3"]
    reasons = {
        gene: entry["reason"]
        for gene, entry in changes["significant_not_implemented"].items()
    }
    assert reasons == {"g1": "flux_could_not_match", "g4": "no_reactions_in_model"}
    assert result["statistics"]["proteins_not_implemented"] == 2


def test_flux_changes_by_level(model):
    model.reactions.long1.bounds = (0.1, 0.1)
    model.reactions.bio1.lower_bound = 0
    changes = _fold_change(
        model, {**REFERENCE, "short": 0.8}, fold_change_thresholds=[1, 4]
    )["flux_changes"]
    assert sorted(changes) == [
        "decreased_1std",
        "decreased_2std",
        "increased_1std",
        "increased_2std",
    ]
    assert _rxns(changes["decreased_1std"]) == {"long1", "long2"}
    assert _rxns(changes["decreased_2std"]) == {"long1", "long2"}
    assert _rxns(changes["increased_1std"]) == set()
    changes = _fold_change(model, {**REFERENCE, "bio1": 0}, zero_flux=0.5)
    (entry,) = [
        e for e in changes["flux_changes"]["increased_2std"] if e["rxn_id"] == "bio1"
    ]
    assert entry["ref_flux"] == 0.5
    assert entry["log2_change"] == pytest.approx(np.log2(2.1 / 0.5))


def test_lowest_fold_change_of_several_proteins_counts(model):
    model.reactions.short.gene_reaction_rule = "g1 or g2"
    result = _fold_change(model, values={"B": [6, 4, 5]})
    assert result["target_flux"]["short"] == 0.5
    assert result["fold_changes"]["short"]["contributing_genes"] == ["g1", "g2"]


def test_proteins_absent_in_a_condition(model):
    absent = -np.inf
    values = {"A": [absent, 5, None], "B": [absent, absent, 5]}
    result = _fold_change(model, values=values)
    assert result["target_flux"] == {"long1": pytest.approx(0.66)}


def test_invalid_fold_change_input(model):
    with pytest.raises(ValueError, match="TPM, and must be Log2"):
        _fold_change(model, type="TPM")
    with pytest.raises(ValueError, match="No reaction has both"):
        _fold_change(model, {"EX_A": -3})
    data = _expression("Log2", A=[1], B=[1])
    for conditions in (("Z", "B"), ("A", "Z")):
        with pytest.raises(ValueError, match="'Z' not found"):
            data.fit_flux_to_proteomics_fold_change_data(model, *conditions, REFERENCE)
    model.reactions.EX_A.lower_bound = 0
    with pytest.raises(RuntimeError, match="infeasible"):
        _fold_change(model)
