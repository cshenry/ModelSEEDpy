# -*- coding: utf-8 -*-
"""MSPredict and the genome class enum. The tests that pinned the fork's own MSPredict API
(static auto_select_template, the knn classifier) were retired on Chris's decision of
2026-12-12: upstream dev's MSPredict and its .npz classifier are the API."""
import os

import pytest

import modelseedpy
from modelseedpy.core import msbuilder, mspredict
from modelseedpy.core.msbuilder import MSGenomeClass
from modelseedpy.core.mspredict import MSPredict
from tests.test_data.mock_data import mock_genome_ecoli_rast

DATA = os.path.join(os.path.dirname(modelseedpy.__file__), "data")


@pytest.fixture(scope="module")
def ecoli_genome():
    return mock_genome_ecoli_rast()


@pytest.fixture(scope="module")
def predictor():
    return MSPredict()


def test_core_template_ships_in_the_package():
    assert os.path.isfile(os.path.join(DATA, "templates", "template_core.json"))


def test_genome_class_enum_is_the_msbuilder_one():
    assert mspredict.MSGenomeClass is msbuilder.MSGenomeClass


def test_predict_ecoli_is_gram_negative(predictor, ecoli_genome):
    assert predictor.predict(ecoli_genome) is MSGenomeClass.N


def test_predict_rejects_an_unknown_class(predictor, ecoli_genome, monkeypatch):
    monkeypatch.setattr(predictor.genome_classifier, "classify", lambda genome: "X")
    with pytest.raises(ValueError):
        predictor.predict(ecoli_genome)
