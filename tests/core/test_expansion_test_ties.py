# -*- coding: utf-8 -*-
import cobra
import pytest

from modelseedpy import MSMedia, MSModelUtil


def _model(atp_yield=2.0):
    """One A is taken up, and PATH turns it into ``atp_yield`` ATP. HARMLESS makes no ATP."""
    model = cobra.Model("tied")
    a_e = cobra.Metabolite("A_e0", compartment="e0")
    a_c = cobra.Metabolite("A_c0", compartment="c0")
    atp = cobra.Metabolite("atp_c0", compartment="c0")

    def add(rxn_id, stoichiometry, lower_bound=0):
        rxn = cobra.Reaction(rxn_id, lower_bound=lower_bound, upper_bound=10000)
        rxn.add_metabolites(stoichiometry)
        model.add_reactions([rxn])

    add("EX_A_e0", {a_e: -1}, lower_bound=-1)
    add("TRANS_c0", {a_e: -1, a_c: 1})
    add("ATPM_c0", {atp: -1})
    add("PATH_c0", {a_c: -1, atp: atp_yield})
    for i in range(6):
        product = cobra.Metabolite(f"P{i}_c0", compartment="c0")
        add(f"HARMLESS{i}_c0", {a_c: -1, product: 1})
    return model


def _condition(threshold, is_max_threshold=True):
    media = MSMedia.from_dict({"A": 1})
    media.id = "A"
    return {
        "media": media,
        "is_max_threshold": is_max_threshold,
        "threshold": threshold,
        "objective": "ATPM_c0",
    }


def _filtered(atp_yield, threshold, binary_search):
    model = _model(atp_yield)
    candidates = [
        [rxn, ">"] for rxn in model.reactions if rxn.id.startswith(("PATH", "HARM"))
    ]
    filtered = MSModelUtil.get(model).reaction_expansion_test(
        candidates, [_condition(threshold)], binary_search=binary_search
    )
    return [item[0].id for item in filtered]


@pytest.mark.parametrize("binary_search", [True, False])
@pytest.mark.parametrize("noise", [-1e-12, 0, 1e-12])
def test_reaching_the_threshold_filters_nothing(binary_search, noise):
    """The result must not depend on which side of the threshold rounding falls."""
    assert _filtered(2, 2 + noise, binary_search) == []


@pytest.mark.parametrize("binary_search", [True, False])
@pytest.mark.parametrize(
    "atp_yield, threshold", [(2.01, 2), (2.00001, 2), (0.00002, 0.00001)]
)
def test_exceeding_the_threshold_filters_only_the_cause(
    atp_yield, threshold, binary_search
):
    assert _filtered(atp_yield, threshold, binary_search) == ["PATH_c0"]


def test_tolerance_grows_with_thresholds_above_one():
    assert _filtered(0.1, 0.1 - 5e-7, True) == []
    assert _filtered(5000, 5000 - 0.001, True) == []
    assert _filtered(5000, 5000 - 0.01, True) == ["PATH_c0"]


@pytest.mark.parametrize("threshold, passes", [(1, True), (2, False), (3, False)])
def test_minimum_thresholds_must_be_exceeded(threshold, passes):
    """Unlike a maximum, a minimum is not met by reaching it."""
    model = _model()
    model.reactions.PATH_c0.lower_bound = 1
    condition = _condition(threshold, is_max_threshold=False)
    assert MSModelUtil.get(model).test_single_condition(condition) is passes
