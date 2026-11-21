# -*- coding: utf-8 -*-
import os
from types import SimpleNamespace
from unittest.mock import Mock
import pytest
import json
import cobra
from modelseedpy.core.mstemplate import MSTemplateBuilder
from modelseedpy import MSATPCorrection, MSMedia
from modelseedpy.fbapkg.gapfillingpkg import GapfillingPkg


@pytest.fixture
def template():
    with open(
        os.path.join(
            os.path.dirname(__file__), "..", "test_data", "template_core_bigg.json"
        ),
        "r",
    ) as fh:
        return MSTemplateBuilder.from_dict(json.load(fh)).build()


@pytest.fixture
def template_genome_scale():
    with open(
        os.path.join(
            os.path.dirname(__file__),
            "..",
            "test_data",
            "template_genome_scale_bigg.json",
        ),
        "r",
    ) as fh:
        return MSTemplateBuilder.from_dict(json.load(fh)).build()


@pytest.fixture
def get_model():
    def _method(ko=None, added_compounds=None, added_reactions=None):
        if ko is None:
            ko = []
        with open(
            os.path.join(
                os.path.dirname(__file__), "..", "test_data", "e_coli_core.json"
            ),
            "r",
        ) as fh:
            model_json = json.load(fh)
            model_json["compartments"] = {
                k + "0": v for (k, v) in model_json["compartments"].items()
            }
            metabolites = {}
            for m in model_json["metabolites"]:
                m["id"] += "0"
                m["compartment"] += "0"
                metabolites[m["id"]] = m
            for r in model_json["reactions"]:
                r["metabolites"] = {i + "0": v for (i, v) in r["metabolites"].items()}
                compartments = set(
                    [metabolites[k]["compartment"] for k in r["metabolites"].keys()]
                )
                if r["id"].endswith("_e"):
                    r["id"] += "0"
                elif len(compartments) == 1:
                    r["id"] += "_" + list(compartments)[0]
                else:
                    r["id"] += (
                        "_" + "c0"
                    )  # hack cause there is only combo between e0 and c0

            model_json["reactions"] = [
                x for x in model_json["reactions"] if x["id"] not in ko
            ]

            if added_compounds:
                for o in added_compounds:
                    model_json["metabolites"].append(o)
            if added_reactions:
                for o in added_reactions:
                    model_json["reactions"].append(o)
            model = cobra.io.from_json(json.dumps(model_json))
            model.reactions.ATPM_c0.lower_bound = 0
            model.reactions.ATPM_c0.upper_bound = 1000
            return model

    return _method


@pytest.fixture
def media_glucose_aerobic():
    media = MSMedia.from_dict(
        {
            "glc__D": (-1, 1000),
            "o2": (-1000, 1000),
            "h": (-1000, 1000),
            "h2o": (-1000, 1000),
        }
    )
    media.id = "glc/o2"
    return media


@pytest.fixture
def media_acetate_aerobic():
    media = MSMedia.from_dict(
        {
            "ac": (-1, 1000),
            "o2": (-1000, 1000),
            "h": (-1000, 1000),
            "h2o": (-1000, 1000),
        }
    )
    media.id = "ac/o2"
    return media


@pytest.fixture
def media_genome_scale_glucose_aerobic():
    media = MSMedia.from_dict(
        {
            "glc__D": (-10, 1000),
            "o2": (-1000, 1000),
            "h": (-1000, 1000),
            "h2o": (-1000, 1000),
            "pi": (-1000, 1000),
            "co2": (-1000, 1000),
            "nh4": (-1000, 1000),
            "k": (-1000, 1000),
        }
    )
    return media


@pytest.fixture
def media_all_aerobic(media_glucose_aerobic, media_acetate_aerobic):
    return [media_glucose_aerobic, media_acetate_aerobic]


@pytest.fixture
def get_model_with_infinite_atp_loop(get_model, template_genome_scale):
    def _method(ko=None):
        added_compounds = [
            {
                "id": "k_c0",
                "name": "K [c]",
                "compartment": "c0",
                "charge": 1,
                "formula": "K",
                "notes": {},
                "annotation": {"sbo": "SBO:0000247"},
            },
            {
                "id": "k_e0",
                "name": "K [e]",
                "compartment": "e0",
                "charge": 1,
                "formula": "K",
                "notes": {},
                "annotation": {"sbo": "SBO:0000247"},
            },
        ]
        added_reactions = [
            {
                "id": "EX_k_e0",
                "name": "K exchange",
                "metabolites": {"k_e0": -1.0},
                "lower_bound": -1000,
                "upper_bound": 1000.0,
                "gene_reaction_rule": "",
                "subsystem": "Extracellular exchange",
                "notes": {},
                "annotation": {},
            }
        ]
        model = get_model(ko, added_compounds, added_reactions)
        model.reactions.get_by_id("BIOMASS_Ecoli_core_w_GAM_c0").add_metabolites(
            {model.metabolites.get_by_id("k_c0"): 0.01}
        )
        model.add_reactions([template_genome_scale.reactions.Kt2r_c.to_reaction(model)])
        model.add_reactions([template_genome_scale.reactions.Ktex_c.to_reaction(model)])
        model.medium = {
            "EX_co2_e0": 1000.0,
            "EX_glc__D_e0": 10.0,
            "EX_h_e0": 1000.0,
            "EX_h2o_e0": 1000.0,
            "EX_nh4_e0": 1000.0,
            "EX_o2_e0": 1000.0,
            "EX_pi_e0": 1000.0,
            "EX_k_e0": 1000.0,
        }

        return model

    return _method


def test_infinite_atp_model_growth_boost(
    get_model_with_infinite_atp_loop,
    template,
    template_genome_scale,
    media_glucose_aerobic,
):
    model = get_model_with_infinite_atp_loop()
    solution = model.optimize()
    assert solution.objective_value > 1.2  # should be around 1.316
    assert solution.status == "optimal"


def test_ms_atp_correction1(get_model, template, media_all_aerobic):
    atp_hydrolysis_id = "ATPM_c0"
    model = get_model(["GLCpts_c0", "NADH16_c0", "CYTBD_c0", "O2t_c0"])
    atp_correction = MSATPCorrection(
        model,
        template,
        media_all_aerobic,
        atp_hydrolysis_id=atp_hydrolysis_id,
        load_default_medias=False,
    )
    atp_correction.evaluate_growth_media()
    assert len(atp_correction.noncore_reactions) == 1  # the biomass
    assert len(atp_correction.other_compartments) == 0  # none
    assert len(atp_correction.original_bounds) == 70  # 70 reactions

    """
    glc/o2 {'reversed': {}, 'new': {'GLCpts_c0': '>'}}
    ac/o2 {'reversed': {}, 'new': {'CYTBD_c0': '>', 'NADH16_c0': '>', 'O2t_c0': '>'}}
    """
    atp_correction.determine_growth_media()

    assert len(atp_correction.selected_media) == 1  # selects glucose

    atp_correction.apply_growth_media_gapfilling()

    media_eval = atp_correction.evaluate_growth_media()

    atp_correction.expand_model_to_genome_scale()
    tests = atp_correction.build_tests()

    assert tests
    assert len(tests) == 2  # glucose and empty
    for t in tests:
        if t["media"].id == "empty":
            assert t["threshold"] <= 1e-05
        else:
            assert t["threshold"] > 1e-05
        assert t["objective"] == atp_hydrolysis_id
        assert t["is_max_threshold"] is True


def test_ms_atp_correction_and_gap_fill1(
    get_model_with_infinite_atp_loop,
    template,
    template_genome_scale,
    media_glucose_aerobic,
    media_genome_scale_glucose_aerobic,
):
    from modelseedpy import MSGapfill

    atp_hydrolysis_id = "ATPM_c0"

    model = get_model_with_infinite_atp_loop(["GLCpts_c0", "GLUSy_c0", "GLUDy_c0"])
    model.reactions.ATPM_c0.lower_bound = 0
    model.reactions.ATPM_c0.upper_bound = 1000
    model.objective = atp_hydrolysis_id
    atp_correction = MSATPCorrection(
        model,
        template,
        [media_glucose_aerobic],
        atp_hydrolysis_id=atp_hydrolysis_id,
        load_default_medias=False,
    )
    tests = atp_correction.run_atp_correction()
    # expected tests = [{'media': MSMedia object, 'is_max_threshold': True, 'threshold': 21.0, 'objective': 'ATPM_c0'}]

    assert tests
    assert len(tests) == 2
    for t in tests:
        if t["media"].id == "empty":
            assert t["threshold"] <= 1e-05
        else:
            assert t["threshold"] > 1e-05
        assert t["objective"] == atp_hydrolysis_id
        assert t["is_max_threshold"] is True

    model.objective = "BIOMASS_Ecoli_core_w_GAM_c0"
    gap_fill = MSGapfill(model, [template_genome_scale], [], tests, {}, [])
    result = gap_fill.run_gapfilling(
        media_genome_scale_glucose_aerobic,
        "BIOMASS_Ecoli_core_w_GAM_c0",
        minimum_obj=0.1,
    )
    # either GLUSy_c0 or GLUDy_c0 should be gap filled for glutamate

    assert result
    assert len(result["new"]) == 1
    assert "GLUSy_c0" in result["new"] or "GLUDy_c0" in result["new"]

    gap_fill.integrate_gapfill_solution(result)

    # TODO: add some model testing assertion


def test_infeasible_atp_medium_is_reported_failed(get_model, template, monkeypatch):
    """An ATP medium the model cannot grow on must be queued for gapfilling,
    not crash the evaluation.

    cobra reports ``objective_value is None`` for an infeasible solve.
    ``evaluate_growth_media`` used to compare that value against
    ``minimum_obj`` *before* it looked at ``solution.status``, so an
    unsatisfiable medium raised ``TypeError: '<' not supported between
    instances of 'NoneType' and 'int'`` instead of being recorded as failed.
    Observed on KBDL builds, where a medium whose compounds do not match the
    model took down the whole ATP correction.

    The guard has to test ``status`` first and ``is None`` second, so that a
    ``None`` objective takes the same branch a below-minimum objective takes.
    """
    model = get_model()
    # A non-zero ATP demand makes the solve on an unusable medium infeasible
    # rather than merely zero-valued.
    model.reactions.ATPM_c0.lower_bound = 8.39
    medium = MSMedia.from_dict({"cpd99999": (-10, 1000)})
    medium.id = "unmatched"
    correction = MSATPCorrection(
        model, template, atp_hydrolysis_id="ATPM_c0", load_default_medias=False
    )
    correction.atp_medias = [(medium, 5)]
    monkeypatch.setattr(correction, "disable_noncore_reactions", lambda: None)
    # ``evaluate_growth_media`` takes no "skip gapfilling" argument here, and
    # builds ``self.msgapfill`` in ``__init__``, so the gapfilling step is
    # stubbed rather than switched off.  Returning ``{}`` leaves the stats
    # entry at the ``None`` the prescreen wrote.
    correction.msgapfill = SimpleNamespace(
        default_gapfill_templates=[],
        lp_filename=None,
        run_multi_gapfill=lambda *args, **kwargs: {},
    )
    optimize = model.optimize

    def infeasible_with_none():
        solution = optimize()
        assert solution.status == "infeasible"
        # Some solver versions return NaN; exercise the None result reported by KBDL.
        solution.objective_value = None
        return solution

    monkeypatch.setattr(model, "optimize", infeasible_with_none)

    assert correction.evaluate_growth_media() == {"unmatched": None}
    assert correction.media_gapfill_stats[medium] is None


@pytest.mark.parametrize(
    "status,value", [("infeasible", None), ("optimal", None), ("unbounded", 100)]
)
def test_gapfill_database_rejects_unusable_solution(status, value):
    """``test_gapfill_database`` must reject any solve that is not usably optimal.

    The bare ``objective_value < minimum_obj`` comparison had two failure
    modes: an infeasible solve carrying ``None`` raised ``TypeError``, and an
    ``unbounded`` solve carrying a large value compared as "above minimum" and
    so was accepted as a usable gapfilling database.  Non-optimal, and ``None``,
    must both take the same branch the below-minimum comparison takes.

    ``GapfillingPkg`` is built with ``object.__new__`` and hand-populated
    because its real ``__init__`` needs a cobra model and a package manager,
    neither of which this guard depends on.
    """
    pkg = object.__new__(GapfillingPkg)
    pkg.model = SimpleNamespace(
        objective=None,
        optimize=Mock(
            return_value=SimpleNamespace(status=status, objective_value=value)
        ),
    )
    pkg.parameters = {"minimum_obj": 1, "origobj": "original", "gfobj": "gapfill"}
    # The minimum-objective bound is driven through ObjConstPkg's constraint
    # rather than through a helper method.
    constraint = SimpleNamespace(lb=0)
    pkg.pkgmgr = SimpleNamespace(
        getpkg=Mock(
            return_value=SimpleNamespace(constraints={"objc": {"1": constraint}})
        )
    )

    assert pkg.test_gapfill_database() is False
