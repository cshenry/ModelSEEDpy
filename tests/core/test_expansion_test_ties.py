# -*- coding: utf-8 -*-
import cobra
import pytest

from modelseedpy import MSMedia, MSModelUtil


def _tied_model(n_harmless=6, yield_=2.0):
    """A model whose ATP yield, with the one productive candidate, is exactly the threshold.

    One A is taken up and PATH turns it into ``yield_`` ATP. The other candidates make no ATP.
    """
    model = cobra.Model("tied")
    a_e = cobra.Metabolite("A_e0", compartment="e0")
    a_c = cobra.Metabolite("A_c0", compartment="c0")
    atp = cobra.Metabolite("atp_c0", compartment="c0")

    def add(rxn_id, stoichiometry, bounds=(0, 1000)):
        rxn = cobra.Reaction(rxn_id, lower_bound=bounds[0], upper_bound=bounds[1])
        rxn.add_metabolites(stoichiometry)
        model.add_reactions([rxn])

    add("EX_A_e0", {a_e: -1}, (-1, 1000))
    add("TRANS_c0", {a_e: -1, a_c: 1})
    add("ATPM_c0", {atp: -1})
    add("PATH_c0", {a_c: -1, atp: yield_})
    for i in range(n_harmless):
        product = cobra.Metabolite(f"P{i}_c0", compartment="c0")
        add(f"HARMLESS{i}_c0", {a_c: -1, product: 1})
    return model


def _condition(threshold):
    media = MSMedia.from_dict({"A": 1})
    media.id = "A"
    return {
        "media": media,
        "is_max_threshold": True,
        "threshold": threshold,
        "objective": "ATPM_c0",
    }


def _filtered(model, threshold, binary_search):
    candidates = [
        [rxn, ">"] for rxn in model.reactions if rxn.id.startswith(("PATH", "HARM"))
    ]
    filtered = MSModelUtil.get(model).reaction_expansion_test(
        candidates,
        [_condition(threshold)],
        binary_search=binary_search,
        resort_by_score=False,
    )
    return [item[0].id for item in filtered]


@pytest.mark.parametrize("binary_search", [True, False])
@pytest.mark.parametrize("noise", [-1e-12, 0, 1e-12])
def test_reaching_the_threshold_filters_nothing(binary_search, noise):
    """The verdict must not depend on which side of the threshold rounding falls."""
    assert _filtered(_tied_model(), 2 + noise, binary_search) == []


@pytest.mark.parametrize("binary_search", [True, False])
def test_exceeding_the_threshold_filters_only_the_cause(binary_search):
    assert _filtered(_tied_model(yield_=2.01), 2.0, binary_search) == ["PATH_c0"]
