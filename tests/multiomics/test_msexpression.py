# -*- coding: utf-8 -*-
import cobra
import numpy as np
import pandas as pd
import pytest
from cobra.core.gene import GPR

from modelseedpy.core.msgenome import MSFeature, MSGenome
from modelseedpy.core.msmodelutl import MSModelUtil
from modelseedpy.fbapkg.mspackagemanager import MSPackageManager
from modelseedpy.multiomics.msexpression import (
    COLUMN_NORM,
    GENOME,
    MODEL,
    MSCondition,
    MSExpression,
    compute_gene_score,
)


def _genome(*ids):
    genome = MSGenome()
    genome.add_features([MSFeature(i, "") for i in ids or ("g1", "g2", "g3")])
    return genome


def _table(**columns):
    columns = columns or {"A": [10, 30, 60], "B": [1, 2, 7]}
    size = len(next(iter(columns.values())))
    return pd.DataFrame({"gene": [f"g{i + 1}" for i in range(size)], **columns})


def _expression(type="AbsoluteAbundance", **columns):
    return MSExpression.from_dataframe(_table(**columns), _genome(), type=type)


def _model():
    model = cobra.Model("m")
    model.solver = "glpk"
    a, b = [cobra.Metabolite(i + "_c0", compartment="c0") for i in "AB"]
    for rxnid, mets, rule in (
        ("EX_A", {a: -1}, ""),
        ("single", {a: -1, b: 1}, "g1"),
        ("complex", {a: -1, b: 1}, "g1 and g3"),
        ("isozymes", {a: -1, b: 1}, "g2 or g3"),
        ("nested", {a: -1, b: 1}, "(g1 and g2) or g3"),
        ("unmeasured", {a: -1, b: 1}, "g9"),
        ("EX_B", {b: -1}, ""),
    ):
        reaction = cobra.Reaction(rxnid, lower_bound=-10, upper_bound=10)
        reaction.add_metabolites(mets)
        reaction.gene_reaction_rule = rule
        model.add_reactions([reaction])
    return model


def _column(expression, condition="A"):
    return expression.get_dataframe()[condition].to_dict()


# Loading


def test_from_dataframe():
    expression = _expression()
    assert [f.id for f in expression.features] == ["g1", "g2", "g3"]
    assert [c.id for c in expression.conditions] == ["A", "B"]
    assert expression.get_value("g3", "A") == 60
    assert expression.type == "AbsoluteAbundance"
    assert expression.get_dataframe().index.name == "feature_id"


def test_from_dataframe_selects_the_columns():
    table = pd.DataFrame(
        {"note": ["x"], "A": [1], "gene": ["g1"], "text": ["a kinase"], "B": [2]}
    )
    expression = MSExpression.from_dataframe(
        table, id_column="gene", ignore_columns=["note"], description_column="text"
    )
    assert _column(expression) == {"g1": 1}
    assert [c.id for c in expression.conditions] == ["A", "B"]
    assert expression.object.features.g1.description == "a kinase"


def test_genes_missing_from_the_genome():
    table = _table()
    expression = MSExpression.from_dataframe(table, _genome("g1"))
    assert _column(expression) == {"g1": 10}
    genome = _genome("g1")
    expression = MSExpression.from_dataframe(table, genome, True)
    assert _column(expression) == {"g1": 10, "g2": 30, "g3": 60}
    assert [f.id for f in genome.features] == ["g1", "g2", "g3"]


def test_values_that_are_not_numbers_are_missing():
    expression = _expression(A=[1, "n/a", None])
    assert expression.get_value("g1", "A") == 1
    assert expression.get_value("g2", "A") is None
    assert expression.get_value("g3", "A") is None


def test_aliases_and_translated_ids():
    genome = _genome("g1")
    genome.add_features([MSFeature("g2", "", aliases=["old2"])])
    table = pd.DataFrame({"gene": ["x1", "old2"], "A": [5, 6]})
    expression = MSExpression.from_dataframe(table, genome, id_translation={"x1": "g1"})
    assert _column(expression) == {"g1": 5, "g2": 6}


def test_gene_listed_by_id_and_by_alias():
    genome = MSGenome()
    genome.add_features([MSFeature("g1", "", aliases=["old1"])])
    table = pd.DataFrame({"gene": ["g1", "old1"], "A": [5, 6]})
    expression = MSExpression.from_dataframe(table, genome)
    assert _column(expression) == {"g1": 6}
    assert len(expression.features) == 1


def test_repeated_and_empty_ids():
    table = pd.DataFrame({"gene": ["g1", None, "g1"], "A": [5, 6, 7]})
    expression = MSExpression.from_dataframe(table)
    assert _column(expression) == {"g1": 7}
    assert expression.conditions.A.sum_value() == 7
    assert len(expression.features) == 1


def test_loading_leaves_the_table_unchanged():
    table = _table(A=["1", "x", "3"])
    before = table.copy()
    MSExpression.from_dataframe(table)
    pd.testing.assert_frame_equal(table, before)


@pytest.mark.parametrize("end", ["", "\n", "\n\n"])
@pytest.mark.parametrize("genome", [None, _genome()])
def test_from_gene_feature_file(tmp_path, genome, end):
    path = tmp_path / "expression.tsv"
    path.write_text("gene\tA\tB\ng1\t10\t1\ng2\t30\t2" + end)
    expression = MSExpression.from_gene_feature_file(str(path), genome)
    assert _column(expression, "B") == {"g1": 1, "g2": 2}
    assert genome is None or expression.object is genome


def test_from_spreadsheet(tmp_path):
    pytest.importorskip("openpyxl")
    path = tmp_path / "expression.xlsx"
    _table().to_excel(path, index=False, startrow=2, sheet_name="data")
    expression = MSExpression.from_spreadsheet(path, "data", skiprows=2, type="TPM")
    assert _column(expression) == {"g1": 10, "g2": 30, "g3": 60}
    assert expression.type == "TPM"


def test_load_from_dict():
    data = {"A": {"g1": 1, "g2": 3}, "B": {"g1": 2}}
    expression = MSExpression.load_from_dict(data, _genome(), "Log2")
    assert _column(expression) == {"g1": 1, "g2": 3}
    assert expression.get_value("g2", "B") is None
    assert expression.type == "Log2"


def test_load_from_dict_of_a_table_with_ids():
    data = _table().rename(columns={"gene": "Feature ID"}).to_dict()
    assert _column(MSExpression.load_from_dict(data)) == {"g1": 10, "g2": 30, "g3": 60}


def test_load_from_empty_dict():
    assert len(MSExpression.load_from_dict({}).get_dataframe()) == 0


def test_unknown_type():
    with pytest.raises(ValueError, match="Unknown type"):
        MSExpression("counts")


def test_reaction_values():
    model = _model()
    table = pd.DataFrame({"reaction": ["single", "other"], "A": [5, 6]})
    for target in (model, MSModelUtil(model)):
        expression = MSExpression.from_dataframe(table, target)
        assert _column(expression) == {"single": 5}


# Values and statistics


def test_add_value():
    expression = _expression()
    feature = expression.features.g1
    feature.add_value("A", 4)
    feature.add_value(expression.conditions.B, 5.5)
    feature.add_value("new", 6)
    assert {c.id: v for c, v in feature.values.items()} == {"A": 4, "B": 5.5, "new": 6}
    assert expression.get_value("g2", "new") is None
    assert expression.conditions.A.sum_value() == 94


def test_add_value_to_an_empty_expression():
    expression = MSExpression("Log2")
    expression.object = _genome()
    feature = expression.add_feature("g1")
    assert expression.add_feature("g1") is feature
    assert expression.add_feature("g9") is None
    assert expression.get_value("g1", "A") is None
    feature.add_value("A", 1.5)
    assert expression.get_value(feature, "A") == 1.5


def test_get_value_of_unknown_feature_or_condition():
    expression = _expression()
    assert expression.get_value("g9", "A") is None
    assert expression.get_value("g1", "Z") is None


def test_column_norm():
    assert _expression().get_value("g3", "A", COLUMN_NORM) == pytest.approx(0.6)
    logs = _expression("Log2", A=[1, 1, 3])
    assert logs.get_value("g3", "A", COLUMN_NORM) == pytest.approx(2 / 3)
    assert _expression(A=[0, 0, 0]).get_value("g1", "A", COLUMN_NORM) == 0
    with pytest.raises(ValueError, match="fractions"):
        _expression("NormalizedRatios").get_value("g1", "A", COLUMN_NORM)


def test_condition_statistics():
    condition = _expression(A=[1, None, 3]).conditions.A
    assert condition.lowest_value() == condition.lowest == 1
    assert condition.highest_value() == 3
    assert condition.average_value() == 2
    assert condition.sum_value() == condition.column_sum == 4
    assert condition.feature_count == 2
    assert condition.value_at_zscore(2) == pytest.approx(2 + 2 * np.sqrt(2))


@pytest.mark.parametrize(
    "condition", [_expression(A=[None] * 3).conditions.A, MSCondition("A")]
)
def test_condition_without_data(condition):
    assert condition.lowest_value() is None
    assert condition.highest_value() is None
    assert condition.average_value() is None
    assert condition.value_at_zscore(1) is None
    assert condition.sum_value() == 0


def test_dataframe_is_a_copy():
    expression = _expression()
    expression.get_dataframe().loc["g1", "A"] = 99
    assert expression.get_value("g1", "A") == 10
    assert list(expression.get_dataframe(reset_index=True)) == ["feature_id", "A", "B"]


def test_add_row_to_data():
    expression = _expression()
    assert expression.add_row_to_data("g4", {"A": 5})
    assert expression.get_value("g4", "A") == 5
    assert expression.get_value("g4", "B") == 0
    assert "g4" in expression.object.features
    assert not expression.add_row_to_data("g4", {"A": 6})
    assert expression.get_value("g4", "A") == 5
    assert expression.add_row_to_data("g4", default_value=7, overwrite=True)
    assert expression.get_value("g4", "A") == 7
    assert not expression.add_row_to_data("g5", create_feature_if_missing=False)
    assert "g5" not in expression.features


def test_add_row_to_data_by_alias():
    expression = _expression()
    expression.object.features.g1.aliases = ["old1"]
    assert not expression.add_row_to_data("old1", default_value=5)
    assert expression.add_row_to_data("old1", default_value=5, overwrite=True)
    assert expression.get_value("g1", "A") == 5


# Reaction expression


@pytest.mark.parametrize(
    "type,expected",
    [
        ("TPM", {"single": 1, "complex": 1, "isozymes": 6, "nested": 5}),
        (
            "Log2",
            {"single": 1, "complex": 1, "isozymes": np.log2(20), "nested": np.log2(18)},
        ),
        ("NormalizedRatios", {"single": 1, "complex": 4, "isozymes": 4, "nested": 4}),
    ],
)
@pytest.mark.parametrize("wrap", [lambda m: m, MSModelUtil])
def test_build_reaction_expression(type, expected, wrap):
    reactions = _expression(type, A=[1, 2, 4]).build_reaction_expression(wrap(_model()))
    values = _column(reactions)
    assert np.isnan(values.pop("unmeasured"))
    assert values == pytest.approx(expected)
    assert reactions.type == type
    assert reactions.get_value("isozymes", "A") == pytest.approx(expected["isozymes"])
    assert reactions.conditions.A.parent is reactions


def test_default_value_of_genes_without_data():
    expression = _expression(A=[1, 2, None])
    values = _column(expression.build_reaction_expression(_model()))
    assert (values["complex"], values["isozymes"]) == (1, 2)
    values = _column(expression.build_reaction_expression(_model(), default=0.5))
    assert (values["complex"], values["isozymes"]) == (0.5, 2.5)
    assert values["unmeasured"] == 0.5


def test_reaction_expression_without_matching_genes():
    expression = MSExpression.from_dataframe(pd.DataFrame({"gene": ["x"], "A": [1]}))
    reactions = expression.build_reaction_expression(_model())
    assert reactions.get_value("single", "A") is None
    assert len(reactions.features) == 5


def test_reaction_expression_finds_genes_by_alias():
    genome = MSGenome()
    genome.add_features([MSFeature("locus1", "", aliases=["g1"])])
    table = pd.DataFrame({"gene": ["locus1"], "A": [3]})
    expression = MSExpression.from_dataframe(table, genome)
    assert expression.build_reaction_expression(_model()).get_value("single", "A") == 3


def test_reaction_expression_needs_gene_values():
    reactions = _expression().build_reaction_expression(_model())
    with pytest.raises(ValueError, match="already"):
        reactions.build_reaction_expression(_model())


def test_gene_score_with_unexpressed_genes():
    rule = GPR.from_string("g1 and g2")
    assert compute_gene_score(rule, {"g1": 0, "g2": 5}, None) == 0


def test_gene_score_of_ratios_is_the_one_furthest_from_1():
    rule = GPR.from_string("g1 or g2")
    assert (
        compute_gene_score(rule, {"g1": 0.2, "g2": 1.5}, None, "NormalizedRatios")
        == 0.2
    )


def test_gene_score_of_an_unsupported_rule():
    with pytest.raises(TypeError):
        compute_gene_score("g1", {"g1": 1}, None)
    assert compute_gene_score(GPR(), {}, 3) == 3


# Transformations


def test_translate_to_relative_abundance():
    result = _expression("TPM").translate_data("RelativeAbundance")
    assert _column(result) == pytest.approx({"g1": 0.1, "g2": 0.3, "g3": 0.6})
    assert result.type == "RelativeAbundance"
    result = _expression("Log2", A=[1, None, 2]).translate_data("RelativeAbundance")
    assert result.get_value("g3", "A") == pytest.approx(2 / 3)
    assert result.get_value("g2", "A") is None


def test_translate_to_ratios():
    result = _expression("TPM").translate_data("NormalizedRatios")
    assert _column(result) == pytest.approx({"g1": 1 / 6, "g2": 0.5, "g3": 1})


def test_translate_conditions_without_expression():
    for target in ("RelativeAbundance", "NormalizedRatios"):
        result = _expression("TPM", A=[0, 0, 0]).translate_data(target)
        assert _column(result) == {"g1": 0, "g2": 0, "g3": 0}


def test_translate_returns_an_independent_object():
    expression = _expression("TPM")
    for target in ("TPM", "RelativeAbundance"):
        result = expression.translate_data(target)
        result.features.g1.add_value("A", 99)
        assert expression.get_value("g1", "A") == 10
        assert result.features.g1.parent is result
        assert result.object is expression.object


@pytest.mark.parametrize(
    "source,target",
    [("Log2", "NormalizedRatios"), ("NormalizedRatios", "RelativeAbundance")]
    + [("RelativeAbundance", "TPM")],
)
def test_unsupported_translation(source, target):
    with pytest.raises(ValueError, match="not supported"):
        _expression(source).translate_data(target)


def test_average_replicates():
    expression = _expression(
        A_1=[1, 1, 1], A_2=[3, None, 3], A_B_1=[9, 9, 9], C=[5, 5, 5], AX_1=[7, 7, 7]
    )
    result = expression.average_expression_replicates(["A", "A_B", "C", "missing"])
    assert [c.id for c in result.conditions] == ["A", "A_B", "C"]
    assert _column(result) == {"g1": 2, "g2": 1, "g3": 2}
    assert _column(result, "A_B")["g1"] == 9
    assert _column(result, "C")["g1"] == 5
    assert len(expression.conditions) == 5
    with pytest.raises(ValueError, match="No data"):
        expression.average_expression_replicates(["missing"])


# Reports


def test_plot_expression_distributions(tmp_path):
    plt = pytest.importorskip("matplotlib.pyplot")
    plt.switch_backend("Agg")
    expression = _expression(
        dgoA=[1, 1.1, 5], flat=[2, 2, 2], none=[None] * 3, last=[1, 2, 3]
    )
    path = tmp_path / "plot.png"
    result = expression.plot_expression_distributions(
        save_path=path, return_stats=True, title_suffix="(genes)"
    )
    assert path.exists()
    assert list(result["statistics"]) == ["dgoA", "flat", "last"]
    assert result["statistics"]["dgoA"]["median"] == 1.1
    assert 1 <= result["statistics"]["dgoA"]["wildtype_estimate"] < 2
    assert result["statistics"]["flat"]["wildtype_estimate"] is None
    assert result["axes"][0].get_title() == "dgoA (genes)"
    many = _expression(**{f"c{i}": [1, 2, 3] for i in range(10)})
    assert len(many.plot_expression_distributions()["axes"]) == 10
    with pytest.raises(ValueError, match="No valid conditions"):
        expression.plot_expression_distributions(["none", "missing"])
    plt.close("all")


def test_print_distribution_statistics(capsys):
    table = _expression().print_distribution_statistics(["B", "missing"])
    assert table.to_dict("records")[0]["q75"] == 4.5
    assert list(table["condition"]) == ["B"]
    assert "B" in capsys.readouterr().out


# Names used by code written for the previous version


def test_former_types_are_accepted():
    for former in (GENOME, MODEL):
        assert MSExpression(former).type == "RelativeAbundance"


# Proteome fitting


def _proteome_fit(proteome, condition="A", **parameters):
    model = _model()
    package = MSPackageManager.get_pkg_mgr(model).getpkg("ProteomeFittingPkg")
    package.build_package(
        {
            "proteome": proteome,
            "condition": condition,
            "set_objective": 0,
            "prot_coef": 1,
            **parameters,
        }
    )
    model.solver.update()
    kapp = package.variables["kapp"]
    return {
        rxnid: -constraint.get_linear_coefficients([kapp[rxnid]])[kapp[rxnid]]
        for rxnid, constraint in package.constraints["vkapp"].items()
    }


def test_proteome_fitting_uses_the_fraction_of_each_reaction():
    # The reactions sum to 10 + 10 + 90 + 70 = 180; one has no data and gets the lowest value
    expected = {"single": 10, "complex": 10, "isozymes": 90, "nested": 70}
    expected = {rxnid: v / 180 for rxnid, v in {**expected, "unmeasured": 10}.items()}
    genes = _expression()
    assert _proteome_fit(genes) == pytest.approx(expected)
    assert _proteome_fit(genes, genes.conditions.A) == pytest.approx(expected)
    reactions = genes.build_reaction_expression(_model())
    assert _proteome_fit(reactions) == pytest.approx(expected)


def test_proteome_fitting_default_expression():
    assert "unmeasured" not in _proteome_fit(_expression(), default_expression=None)
    fractions = _proteome_fit(_expression(), default_expression=20)
    assert fractions["unmeasured"] == pytest.approx(20 / 200)


def test_proteome_fitting_of_an_unknown_condition():
    with pytest.raises(ValueError, match="Condition Z not found"):
        _proteome_fit(_expression(), "Z")
