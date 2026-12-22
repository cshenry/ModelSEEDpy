# -*- coding: utf-8 -*-
"""How gapfilling tests its solution: GapfillingPkg.run_test_conditions after a direction is
blocked, and the tolerance of MSModelUtil.test_single_condition
"""
import pytest

from modelseedpy.core.msmodelutl import MSModelUtil
from tests.core.test_gapfill_expansion_candidates import (  # noqa: F401
    ATPM,
    BIOMASS,
    _gapfill,
    atp_tests,
)
from tests.core.test_msatpcorreption import (  # noqa: F401
    get_model,
    media_genome_scale_glucose_aerobic,
    media_glucose_aerobic,
    template_genome_scale,
)

NEEDED = (
    "GLCpts_c0"  # glucose uptake, knocked out of the model: gapfilling has to add it
)


@pytest.fixture
def solved(
    get_model, template_genome_scale, atp_tests, media_genome_scale_glucose_aerobic
):
    """A solved gapfilling problem, its package and its solution"""
    gap_fill, gfpkg = _gapfill(
        get_model, template_genome_scale, atp_tests, media_genome_scale_glucose_aerobic
    )
    assert gap_fill.gfmodel.optimize().status == "optimal"
    solution = gfpkg.compute_gapfilled_solution()
    assert solution["new"][NEEDED] == ">"
    return gap_fill, gfpkg, solution


def _expansion_test(monkeypatch, *results):
    """reaction_expansion_test returns each of `results` in turn; what it was offered"""
    offered, queue = [], list(results)

    def fake(self, reaction_list, condition_list, *args, **kwargs):
        offered.append([(item[0].id, item[1]) for item in reaction_list])
        result = queue.pop(0)
        if result is None:
            return None
        return [item for item in reaction_list if (item[0].id, item[1]) in result]

    monkeypatch.setattr(MSModelUtil, "reaction_expansion_test", fake)
    return offered


def _biomass(gap_fill, solution):
    """Growth of the gapfilling model with only the solution's reactions open"""
    model = gap_fill.gfmodel
    pkg = gap_fill.gfpkgmgr.getpkg("GapfillingPkg")
    model.optimize()  # the knockout reads the fluxes of the current solution
    with model:
        pkg.knockout_gf_reactions_outside_solution(solution)
        pkg.reset_objective_minimum(0, False)
        model.objective = BIOMASS
        return model.slim_optimize()


# ---------------------------------------------------------------- run_test_conditions
def test_blocking_a_needed_direction_is_undone(solved, atp_tests, monkeypatch):
    """Blocking glucose uptake leaves no solution. The solver's leftover values used to be
    returned as the gapfilling solution."""
    gap_fill, gfpkg, solution = solved
    rxn = gap_fill.gfmodel.reactions.get_by_id(NEEDED)
    bounds = rxn.bounds
    offered = _expansion_test(monkeypatch, {(NEEDED, ">")}, set())
    result = gfpkg.run_test_conditions(atp_tests, solution)
    assert result["new"][NEEDED] == ">"
    assert _biomass(gap_fill, result) >= 0.1 - 1e-6
    assert rxn.bounds == bounds
    # the second round may not block it again
    assert (NEEDED, ">") in offered[0] and (NEEDED, ">") not in offered[1]
    assert gfpkg.resolve_log["retries"] == 1
    assert gfpkg.resolve_log["protected"] == [NEEDED + ">"]
    assert gfpkg.resolve_log["outcome"] == "passed"


def test_a_direction_that_is_not_needed_stays_blocked(solved, atp_tests, monkeypatch):
    gap_fill, gfpkg, solution = solved
    other = next(r for r in solution["new"] if r != NEEDED)
    direction = solution["new"][other]
    _expansion_test(monkeypatch, {(other, direction)}, set())
    result = gfpkg.run_test_conditions(atp_tests, solution)
    assert result["new"].get(other) != direction
    assert _biomass(gap_fill, result) >= 0.1 - 1e-6
    assert gfpkg.resolve_log["retries"] == 0


def test_no_choice_left_keeps_a_solution_above_a_media_limit(
    solved, atp_tests, monkeypatch
):
    """None from reaction_expansion_test used to raise TypeError (len of None)"""
    gap_fill, gfpkg, _ = solved
    # the K+ cycle of this template makes ATP on the empty medium: close it
    for rxn_id in ("Kt2r_c0", "Ktex_c0"):
        gfpkg.model.reactions.get_by_id(rxn_id).bounds = (0, 0)
    assert gap_fill.gfmodel.optimize().status == "optimal"
    solution = gfpkg.compute_gapfilled_solution()
    atp_tests[1]["threshold"] = 0.001
    _expansion_test(monkeypatch, None)
    assert gfpkg.run_test_conditions(atp_tests, solution) is solution
    assert gfpkg.resolve_log["outcome"] == "kept, soft cap exceeded"
    assert [e[0] for e in gfpkg.resolve_log["soft_exceeded"]] == [
        atp_tests[1]["media"].id
    ]


def test_no_choice_left_fails_when_the_empty_medium_makes_atp(
    solved, atp_tests, monkeypatch
):
    _, gfpkg, solution = solved
    atp_tests[0]["threshold"] = -1  # any value, 0 included, counts as ATP
    _expansion_test(monkeypatch, None)
    assert gfpkg.run_test_conditions(atp_tests, solution) is None
    assert gfpkg.resolve_log["outcome"].startswith("failed")


def test_no_choice_left_fails_when_nothing_tests_the_empty_medium(
    solved, atp_tests, monkeypatch
):
    _, gfpkg, solution = solved
    _expansion_test(monkeypatch, None)
    assert gfpkg.run_test_conditions(atp_tests[1:], solution) is None


def test_the_retry_limit_is_kept(solved, atp_tests, monkeypatch):
    _, gfpkg, solution = solved
    offered = _expansion_test(monkeypatch, {(NEEDED, ">")})
    gfpkg.run_test_conditions(atp_tests, solution, 0)
    assert len(offered) == 1
    assert gfpkg.resolve_log["outcome"].startswith(("kept", "failed"))


def test_the_log_starts_again_on_every_call(solved, atp_tests, monkeypatch):
    gap_fill, gfpkg, solution = solved
    _expansion_test(monkeypatch, {(NEEDED, ">")}, set(), set())
    result = gfpkg.run_test_conditions(atp_tests, solution)
    assert gfpkg.resolve_log["retries"] == 1
    gap_fill.gfmodel.optimize()
    gfpkg.run_test_conditions(atp_tests, result)
    assert gfpkg.resolve_log["retries"] == 0 and gfpkg.resolve_log["protected"] == []


# ---------------------------------------------------------------- the tolerance
def test_a_value_on_its_limit_passes(get_model, media_glucose_aerobic):
    model = get_model()
    util = MSModelUtil.get(model)
    condition = {
        "media": media_glucose_aerobic,
        "is_max_threshold": True,
        "threshold": 1e6,
        "objective": ATPM,
    }
    with model:
        assert util.test_single_condition(condition)
        value = util.score
        assert value > 1
        assert util.test_single_condition(dict(condition, threshold=value))
        # rounding error in the limit
        assert util.test_single_condition(dict(condition, threshold=value - 1e-9))
        assert not util.test_single_condition(dict(condition, threshold=value - 1e-3))
        # a minimum threshold has no tolerance: at the limit it fails, as before
        low = dict(condition, is_max_threshold=False, threshold=value)
        assert not util.test_single_condition(low)
