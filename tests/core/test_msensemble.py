# -*- coding: utf-8 -*-
import json
import logging
import random

import cobra
import pytest
from cobra.util.solver import solvers

from modelseedpy import MSEnsemble, MSFBA, MSMedia, MSModelUtil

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


def _model(rules, solver="glpk"):
    """A is taken up and made into B, which bio1 consumes, by each of the reactions in rules.

    A reaction makes as much B from one A as its position in rules, from 1.
    """
    model = cobra.Model("toy")
    model.solver = solver
    a_e = cobra.Metabolite("cpd00001_e0", compartment="e0")
    a = cobra.Metabolite("cpd00001_c0", compartment="c0")
    b = cobra.Metabolite("cpd00002_c0", compartment="c0")
    for id, stoichiometry, lower, rule in [
        ("EX_cpd00001_e0", {a_e: -1}, -1000, ""),
        ("T_c0", {a_e: -1, a: 1}, 0, ""),
        ("bio1", {b: -1}, 0, ""),
        *((id, {a: -1, b: i + 1}, 0, rules[id]) for i, id in enumerate(rules)),
    ]:
        reaction = cobra.Reaction(id, lower_bound=lower, upper_bound=1000)
        reaction.add_metabolites(stoichiometry)
        reaction.gene_reaction_rule = rule
        model.add_reactions([reaction])
    model.objective = "bio1"
    return model


@pytest.fixture
def model():
    return _model({"R1_c0": "g1", "R2_c0": "g2 and g3", "R3_c0": "g1 or (g2 and g3)"})


@pytest.fixture
def media():
    media = MSMedia.from_dict({"cpd00001": 10})
    media.id = "A"
    return media


def _presence(ensemble, rxnid, geneid=None):
    data = ensemble.data["reactions"][rxnid]
    return data["genes"][geneid]["presence"] if geneid else data["presence"]


def _set(ensemble, size, presences):
    """Sets the members: presences has strings by reaction ID or (reaction ID, gene ID)"""
    ensemble.data["size"] = size
    for rxnid, data in ensemble.data["reactions"].items():
        data["presence"] = presences.get(rxnid, "1" * size)
        for geneid, gene in data["genes"].items():
            gene["presence"] = presences.get((rxnid, geneid), data["presence"])


def _rules(mdlutl):
    return {rxn.id: rxn.gene_reaction_rule for rxn in mdlutl.model.reactions}


def test_new_ensemble_has_no_members(model):
    ensemble = MSEnsemble(model)
    assert ensemble.data["size"] == 0
    assert ensemble.unpack_models() == []
    assert ensemble.data["reactions"]["bio1"] == {
        "presence": "",
        "genes": {},
        "probability": 1,
    }
    assert ensemble.data["reactions"]["R1_c0"] == {
        "presence": "",
        "genes": {"g1": {"presence": "", "probability": 0.2}},
    }
    assert "ensemble" not in MSModelUtil.get(model).get_attributes()


def test_members_sampled_from_reaction_probabilities_differ(model):
    ensemble = MSEnsemble(
        model,
        {
            "bio1": {"probability": 0.5},
            "R1_c0": {"probability": 0.5},
            "R2_c0": {"probability": 0},
            "R3_c0": {"probability": 0.9},
        },
    )
    for _ in range(2):
        ensemble.sample_from_probabilities(
            from_reaction_probabilities=True, sample_count=2000, seed=1
        )
        counts = {
            r: _presence(ensemble, r).count("1")
            for r in model.reactions.list_attr("id")
        }
        assert counts["bio1"] == pytest.approx(1000, abs=120)
        assert counts["R1_c0"] == pytest.approx(1000, abs=120)
        assert counts["R3_c0"] == pytest.approx(1800, abs=75)
        assert counts["R2_c0"] == 0
        assert counts["T_c0"] == 2000
        # Sampling again uses the same probabilities, not the frequencies
        assert ensemble.data["reactions"]["bio1"]["probability"] == 0.5
    assert _presence(ensemble, "bio1") != _presence(ensemble, "R1_c0")
    assert _presence(ensemble, "R3_c0", "g2") == _presence(ensemble, "R3_c0")


def test_members_sampled_from_genes_follow_the_gene_rules(model):
    genes = {"g1": 0.5, "g2": 0.6, "g3": 0.7}
    ensemble = MSEnsemble(model)
    mdlutl = ensemble.sample_from_probabilities(
        {
            "R1_c0": {"genes": {"g1": 1}},
            "R2_c0": {"genes": {"g2": 0.6, "g3": 0.7}},
            "R3_c0": {"genes": genes},
            "bio1": {"probability": 0.5},
        },
        sample_count=2000,
        seed=1,
    )
    assert mdlutl is MSModelUtil.get(model)
    assert mdlutl.get_attributes("ensemble") is ensemble.data
    assert _presence(ensemble, "R1_c0") == "1" * 2000
    assert 0 < _presence(ensemble, "bio1").count("1") < 2000
    for i, has in enumerate(_presence(ensemble, "R2_c0")):
        both = (
            _presence(ensemble, "R2_c0", "g2")[i]
            + _presence(ensemble, "R2_c0", "g3")[i]
        )
        assert (has == "1") == (both == "11")
    for i, has in enumerate(_presence(ensemble, "R3_c0")):
        g1, g2, g3 = (_presence(ensemble, "R3_c0", g)[i] == "1" for g in genes)
        assert (has == "1") == (g1 or (g2 and g3))
    for rxnid, expected in (("R2_c0", 0.42), ("R3_c0", 0.71)):
        probability = ensemble.data["reactions"][rxnid]["probability"]
        assert probability == _presence(ensemble, rxnid).count("1") / 2000
        assert probability == pytest.approx(expected, abs=0.05)


def test_gene_outside_the_rule_is_an_alternative(model):
    ensemble = MSEnsemble(model, {"R2_c0": {"genes": {"g2": 1, "g3": 0, "new": 1}}})
    ensemble.sample_from_probabilities(sample_count=2)
    assert _presence(ensemble, "R2_c0") == "11"
    assert _rules(ensemble.unpack_models([0])[0])["R2_c0"] == "new"
    ensemble.sample_from_probabilities({"R2_c0": {"genes": {"g3": 1}}}, sample_count=2)
    assert _rules(ensemble.unpack_models([0])[0])["R2_c0"] == "(g2 and g3) or new"


def test_seed_repeats_the_members(model):
    def sample(seed):
        ensemble = MSEnsemble(model.copy())
        ensemble.sample_from_probabilities(sample_count=50, seed=seed)
        return ensemble.data

    assert sample(1) == sample(1)
    assert sample(1) != sample(2)
    assert sample(None) != sample(None)


def test_genes_are_sampled_in_the_order_of_their_ids():
    # The order of a set of strings differs between Python processes
    genes = [f"g{i}" for i in range(9)]
    ensemble = MSEnsemble(_model({"R1_c0": " or ".join(genes)}))
    ensemble.sample_from_probabilities(
        {"R1_c0": {"genes": {gene: 0.5 for gene in genes}}}, sample_count=20, seed=4
    )
    rng = random.Random(4)
    for _ in ("EX_cpd00001_e0", "T_c0", "bio1"):
        [rng.random() for _ in range(20)]
    for gene in genes:
        expected = "".join("1" if rng.random() < 0.5 else "0" for _ in range(20))
        assert _presence(ensemble, "R1_c0", gene) == expected


def test_missing_probabilities_raise_an_error_and_change_nothing(model):
    ensemble = MSEnsemble(model)
    before = json.dumps(ensemble.data)
    with pytest.raises(ValueError, match="3 probabilities are missing.*R1_c0"):
        ensemble.sample_from_probabilities(from_reaction_probabilities=True)
    assert json.dumps(ensemble.data) == before
    del ensemble.data["reactions"]["R1_c0"]["genes"]["g1"]
    with pytest.raises(ValueError, match="1 probabilities are missing.*R1_c0 g1"):
        ensemble.sample_from_probabilities()


def test_sampling_a_reaction_that_is_not_in_the_model_raises_an_error(model):
    ensemble = MSEnsemble(model)
    model.remove_reactions(["R1_c0"])
    with pytest.raises(ValueError, match="R1_c0"):
        ensemble.sample_from_probabilities()


def test_reset_probabilities(model):
    ensemble = MSEnsemble(model)
    ensemble.sample_from_probabilities(sample_count=5, seed=1)
    before = _presence(ensemble, "R3_c0", "g1")
    ensemble.reset_reaction_probabilities(
        {
            "R3_c0": {"probability": 0.3, "genes": {"g1": 0.4, "new": 0.6}},
            "unknown": {"probability": 1},
        },
        clear_existing=True,
    )
    reactions = ensemble.data["reactions"]
    assert "unknown" not in reactions
    assert reactions["bio1"]["probability"] == 0
    assert reactions["R1_c0"]["genes"]["g1"]["probability"] == 0
    assert reactions["R3_c0"]["probability"] == 0.3
    assert reactions["R3_c0"]["genes"]["g1"]["probability"] == 0.4
    assert reactions["R3_c0"]["genes"]["g2"]["probability"] == 0
    # The members stay as they were
    assert _presence(ensemble, "R3_c0", "g1") == before
    assert reactions["R3_c0"]["genes"]["new"] == {
        "presence": "00000",
        "probability": 0.6,
    }
    ensemble.reset_reaction_probabilities({"R1_c0": {"probability": 0.7}})
    assert reactions["R3_c0"]["probability"] == 0.3


def test_unpack_returns_every_member(model):
    ensemble = MSEnsemble(model)
    ensemble.sample_from_probabilities(sample_count=25, seed=1)
    models = ensemble.unpack_models()
    assert len(models) == 25
    for i, mdlutl in enumerate(models):
        expected = {
            r for r in ensemble.data["reactions"] if _presence(ensemble, r)[i] == "1"
        }
        assert set(_rules(mdlutl)) == expected
    assert len({len(mdlutl.model.reactions) for mdlutl in models}) > 1
    assert len(model.reactions) == 6


def test_unpacked_members_have_their_own_genes_and_rules(model):
    ensemble = MSEnsemble(model)
    _set(
        ensemble,
        4,
        {
            "R1_c0": "1011",
            "R2_c0": "1001",
            ("R3_c0", "g1"): "1010",
            ("R3_c0", "g2"): "1100",
            ("R3_c0", "g3"): "1100",
            ("R1_c0", "g1"): "1000",
        },
    )
    full, complex_only, g1_only, none = ensemble.unpack_models()
    assert _rules(full) == _rules(ensemble.mdlutl)
    assert "R1_c0" not in _rules(complex_only) and "R2_c0" not in _rules(complex_only)
    assert _rules(complex_only)["R3_c0"] == "g2 and g3"
    assert sorted(g.id for g in complex_only.model.genes) == ["g2", "g3"]
    assert _rules(g1_only)["R3_c0"] == "g1"
    # Present without genes, as after gapfilling
    assert _rules(g1_only)["R1_c0"] == ""
    assert _rules(none)["R3_c0"] == ""
    assert sorted(g.id for g in none.model.genes) == ["g2", "g3"]
    assert full.model.slim_optimize() > 0
    assert full.model is not model


def test_unpack_selected_members(model):
    ensemble = MSEnsemble(model)
    _set(ensemble, 3, {"R1_c0": "100", "R2_c0": "010"})
    third, first = ensemble.unpack_models([2, 0])
    assert "R1_c0" not in _rules(third) and "R2_c0" not in _rules(third)
    assert "R1_c0" in _rules(first)
    assert ensemble.unpack_models([]) == []
    for index in (3, -1):
        with pytest.raises(IndexError, match=str(index)):
            ensemble.unpack_models([index])


def test_reaction_added_after_sampling_is_left_out_with_one_warning(model, caplog):
    ensemble = MSEnsemble(model)
    _set(ensemble, 2, {})
    added = cobra.Reaction("ADDED_c0", upper_bound=1000)
    added.add_metabolites({model.metabolites.cpd00001_c0: -1})
    model.add_reactions([added])
    with caplog.at_level(logging.WARNING):
        assert all("ADDED_c0" not in _rules(m) for m in ensemble.unpack_models())
    assert len([r for r in caplog.records if "ADDED_c0" in r.message]) == 1


def test_ensemble_is_loaded_from_the_model(model):
    ensemble = MSEnsemble(model)
    ensemble.sample_from_probabilities(sample_count=5, seed=1)
    loaded = MSEnsemble(MSModelUtil.get(model), {"R1_c0": {"probability": 0.9}})
    assert loaded.data is ensemble.data
    assert loaded.data["reactions"]["R1_c0"]["probability"] == 0.9
    assert len(loaded.unpack_models()) == 5
    json.dumps(loaded.data, allow_nan=False)


def test_ensemble_from_models():
    models = [
        _model({"R1_c0": "g1 and g2"}),
        _model({"R1_c0": "g3", "R2_c0": "g4"}),
        _model({"R2_c0": "g4"}),
        _model({"R1_c0": "g3"}),
    ]
    analysis = {"tests": {"A": {"threshold": 1.2}}}
    MSModelUtil.get(models[1]).save_attributes(analysis, "ATP_analysis")
    given = list(models)
    before = [_rules(MSModelUtil.get(m)) for m in models]
    ensemble = MSEnsemble.from_models(models)

    assert ensemble.data["size"] == 4
    assert _presence(ensemble, "bio1") == "1111"
    assert _presence(ensemble, "R1_c0") == "1101"
    assert _presence(ensemble, "R2_c0") == "0110"
    assert _presence(ensemble, "R1_c0", "g3") == "0101"
    assert ensemble.data["reactions"]["R1_c0"]["probability"] == 0.75
    assert ensemble.data["reactions"]["R1_c0"]["genes"]["g1"]["probability"] == 0.25
    assert ensemble.model.reactions.R1_c0.gene_reaction_rule == "(g1 and g2) or g3"
    assert ensemble.model.reactions.R2_c0.gene_reaction_rule == "g4"
    assert ensemble.mdlutl.get_attributes()["ensemble"] is ensemble.data

    unpacked = ensemble.unpack_models()
    assert [_rules(m) for m in unpacked] == before
    analyses = [m.get_attributes().get("ATP_analysis") for m in unpacked]
    assert analyses == [None, analysis, None, None]
    # Changing one copy does not change the others
    analyses[1]["tests"]["A"]["threshold"] = 0
    assert ensemble.data["ATP_analysis"][1]["tests"]["A"]["threshold"] == 1.2
    analysis["tests"]["A"]["threshold"] = 5
    assert ensemble.data["ATP_analysis"][1]["tests"]["A"]["threshold"] == 1.2

    # The models given are not changed
    assert all(a is b for a, b in zip(models, given))
    assert [_rules(MSModelUtil.get(m)) for m in models] == before
    assert models[1].reactions.R2_c0.model is models[1]

    ensemble.sample_from_probabilities(sample_count=2)
    assert "ATP_analysis" not in ensemble.data
    with pytest.raises(ValueError, match="at least one"):
        MSEnsemble.from_models([])


def test_rebuild_after_changing_the_members(model):
    ensemble = MSEnsemble(model)
    _set(ensemble, 3, {"R1_c0": "100", "R2_c0": "000"})
    models = ensemble.unpack_models()
    models[2].model.add_reactions([model.reactions.R1_c0.copy()])
    ensemble.rebuild_from_models(models)
    assert _presence(ensemble, "R1_c0") == "101"
    # No model has it, but it stays in the model of the ensemble
    assert _presence(ensemble, "R2_c0") == "000"
    assert ensemble.data["reactions"]["R2_c0"]["probability"] == 0
    assert "R2_c0" in model.reactions


@pytest.mark.parametrize("solver", SOLVERS)
@pytest.mark.parametrize("pfba", [True, False])
@pytest.mark.parametrize(
    "gene_ko, reaction_ko, primary, expected",
    [
        (None, None, 30, [30, 20, 10, 0, 30]),
        (["g1"], None, 30, [30, 20, 0, 0, 30]),
        (["g1", "g2"], None, 0, [0, 0, 0, 0, 30]),
        (None, ["R3_c0"], 20, [20, 20, 10, 0, 0]),
    ],
)
def test_fba_of_each_member(
    model, media, solver, pfba, gene_ko, reaction_ko, primary, expected
):
    model.solver = solver
    ensemble = MSEnsemble(model)
    # The last member has R3 without genes, so knocking out its genes does not remove it
    presences = {"R1_c0": "11100", "R2_c0": "11000", "R3_c0": "10001"}
    presences.update({("R3_c0", g): "10000" for g in ("g1", "g2", "g3")})
    _set(ensemble, 5, presences)
    before = {r.id: (r.bounds, r.gene_reaction_rule) for r in model.reactions}
    fba = ensemble.run_fba(media, {"bio1": 1}, True, gene_ko, reaction_ko, pfba)

    assert isinstance(fba, MSFBA)
    assert fba.primary_solution.fluxes["bio1"] == pytest.approx(primary, abs=1e-6)
    growth = [s.fluxes["bio1"] for s in fba.secondary_solutions]
    assert growth == pytest.approx(expected, abs=1e-6)
    assert fba.secondary_fva == [None] * 5
    for solution in [fba.primary_solution, *fba.secondary_solutions]:
        # As in cobra, the objective value of a pFBA is its total flux
        value = solution.fluxes.abs().sum() if pfba else solution.fluxes["bio1"]
        assert solution.objective_value == pytest.approx(value, abs=1e-6)
    assert {r.id: (r.bounds, r.gene_reaction_rule) for r in model.reactions} == before
    # The same as running the FBA on the unpacked members
    for mdlutl, value in zip(ensemble.unpack_models(), expected):
        genes = [g for g in gene_ko or [] if g in mdlutl.model.genes]
        reactions = [r for r in reaction_ko or [] if r in mdlutl.model.reactions]
        member = MSFBA(mdlutl, media, {"bio1": 1}, True, genes, reactions, pfba, False)
        assert member.run().fluxes["bio1"] == pytest.approx(value, abs=1e-6)


@pytest.mark.parametrize("solver", SOLVERS)
def test_fba_with_flux_ranges_is_saved(model, media, solver):
    model.solver = solver
    ensemble = MSEnsemble(model)
    _set(ensemble, 2, {"R3_c0": "01"})
    fba = ensemble.run_fba(media, fva=True)
    assert [f.at["R3_c0", "maximum"] for f in fba.secondary_fva] == pytest.approx(
        [0, 10]
    )
    data = fba.generate_kbase_data("1/2/3", "1/4/5")
    json.dumps(data, allow_nan=False)
    assert data["numberOfSolutions"] == 3
    assert data["FBABiomassVariables"][0]["other_values"] == pytest.approx([20, 30])


@pytest.mark.parametrize("solver", SOLVERS)
def test_member_without_a_solution(model, media, solver, caplog):
    model.solver = solver
    model.reactions.bio1.lower_bound = 15
    ensemble = MSEnsemble(model)
    _set(ensemble, 3, {"R3_c0": "001", "R2_c0": "101"})
    with caplog.at_level(logging.WARNING):
        fba = ensemble.run_fba(media, {"bio1": 1})
    assert [s.fluxes["bio1"] for s in fba.secondary_solutions] == pytest.approx(
        [20, 0, 30]
    )
    assert [s.status for s in fba.secondary_solutions] == [
        "optimal",
        "infeasible",
        "optimal",
    ]
    assert "Model 1 of the ensemble has no solution: infeasible" in caplog.text
    json.dumps(fba.generate_kbase_data("1/2/3", "1/4/5"), allow_nan=False)
