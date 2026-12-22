# -*- coding: utf-8 -*-
"""Directions of five reactions in the bundled gram templates. The other direction of each
is a step in an energy-generating cycle (ModelSEEDTemplates 21a8084)."""
import pytest

from modelseedpy.core.mstemplate import MSTemplateBuilder
from modelseedpy.helpers import get_template

FORWARD_ONLY = {
    "rxn00006_c": "catalase",
    "rxn10966_c": "nitrate reductase (thioredoxin)",
    "rxn00381_c": "adenylylsulfate sulfohydrolase",
    "rxn00084_c": "NADPH:H2O2 oxidoreductase",
    "rxn08167_c": "L-aspartate oxidase (menaquinone-8)",
}


@pytest.fixture(scope="module", params=["template_gram_neg", "template_gram_pos"])
def template(request):
    return MSTemplateBuilder.from_dict(get_template(request.param)).build()


@pytest.mark.parametrize("rxn_id", sorted(FORWARD_ONLY))
def test_runs_forward_only(template, rxn_id):
    rxn = template.reactions.get_by_id(rxn_id)
    # the draft model takes the bounds, gapfilling takes GapfillDirection
    assert rxn.lower_bound == 0 and rxn.upper_bound > 0
    assert rxn.GapfillDirection == ">"


def test_catalase_consumes_peroxide(template):
    """'>' is only right while the reaction is written 2 H2O2 -> 2 H2O + O2."""
    mets = {
        m.id: v
        for m, v in template.reactions.get_by_id("rxn00006_c").metabolites.items()
    }
    assert mets["cpd00025_c"] < 0 < mets["cpd00007_c"]
