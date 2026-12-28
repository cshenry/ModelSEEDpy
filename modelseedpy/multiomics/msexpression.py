# -*- coding: utf-8 -*-
import logging
from ast import And, BoolOp, Expression, Name, Or
from typing import Optional, Union

import numpy as np
import pandas as pd
from cobra.core.dictlist import DictList
from cobra.core.gene import GPR

from modelseedpy.core.msgenome import MSGenome, MSFeature
from modelseedpy.core.msmodelutl import MSModelUtil

logger = logging.getLogger(__name__)

# Types of expression data. They used to say whether the values belong to genes or reactions;
# that now follows from the object (genome or model) the expression refers to.
GENOME = 10
MODEL = 20

# Types of normalization
COLUMN_NORM = 10

# Values proportional to an amount: isozymes add up, and values can be divided by their sum
LINEAR_TYPES = ("RelativeAbundance", "AbsoluteAbundance", "FPKM", "TPM")
# NormalizedRatios are values relative to a baseline of 1, such as mutant growth rates
VALUE_TYPES = LINEAR_TYPES + ("Log2", "NormalizedRatios")

# Flux above which a reaction counts as active in a fitted solution
ACTIVE_FLUX = 1e-6


def compute_gene_score(expr, values, default, datatype="RelativeAbundance"):
    """Combine gene values into one value, following a gene rule.

    "and" (a complex) gives the lowest value and "or" (isozymes) the sum. For NormalizedRatios,
    both give the value furthest from 1.

    :param expr: a cobra GPR or a node of its syntax tree
    :param values: {gene ID: value}
    :param default: value of a gene that has none; None to leave such genes out
    :param datatype: one of VALUE_TYPES
    :return: the value, or None if no gene has one
    """
    if isinstance(expr, (Expression, GPR)):
        expr = expr.body
    if expr is None:
        return default
    if isinstance(expr, Name):
        return values.get(expr.id, default)
    if not isinstance(expr, BoolOp) or not isinstance(expr.op, (And, Or)):
        raise TypeError("unsupported operation  " + repr(expr))
    scores = [compute_gene_score(sub, values, default, datatype) for sub in expr.values]
    scores = [score for score in scores if score is not None]
    if not scores:
        return None
    if datatype == "NormalizedRatios":
        return max(scores, key=lambda score: abs(score - 1))
    if isinstance(expr.op, And):
        return min(scores)
    if datatype == "Log2":
        return float(np.logaddexp2.reduce(scores))
    return sum(scores)


class MSCondition:
    """A condition (column) of an expression dataset, with statistics over its features."""

    def __init__(self, id, parent=None):
        self.id = id
        self.parent = parent

    def _values(self) -> pd.Series:
        if self.parent is None or self.id not in self.parent._data.columns:
            return pd.Series(dtype=float)
        return self.parent._data[self.id].dropna()

    def _statistic(self, name) -> Optional[float]:
        values = self._values()
        return float(getattr(values, name)()) if len(values) else None

    def value_at_zscore(self, zscore: float) -> Optional[float]:
        """Mean plus zscore standard deviations; None without data."""
        values = self._values()
        if len(values) == 0:
            return None
        return float(values.mean() + zscore * values.std())

    def lowest_value(self) -> Optional[float]:
        return self._statistic("min")

    def highest_value(self) -> Optional[float]:
        return self._statistic("max")

    def average_value(self) -> Optional[float]:
        return self._statistic("mean")

    def sum_value(self) -> float:
        return float(self._values().sum())

    @property
    def lowest(self):
        return self.lowest_value()

    @property
    def column_sum(self):
        return self.sum_value()

    @property
    def feature_count(self):
        return len(self._values())


class MSExpressionFeature:
    """A gene or reaction (row) of an expression dataset."""

    def __init__(self, feature, parent):
        self.id = feature.id
        self.feature = feature
        self.parent = parent

    @property
    def values(self) -> dict:
        """The values of this feature as a new dict of {condition: value}."""
        values = {c: self.get_value(c) for c in self.parent.conditions}
        return {c: value for c, value in values.items() if value is not None}

    def add_value(self, condition: Union[str, MSCondition], value: float) -> None:
        """Set the value for a condition, which is added to the dataset if it is new."""
        condition_id = condition if isinstance(condition, str) else condition.id
        if condition_id not in self.parent.conditions:
            self.parent.conditions.append(MSCondition(condition_id, self.parent))
        self.parent._data.loc[self.id, condition_id] = value

    def get_value(
        self, condition: Union[str, MSCondition], normalization=None
    ) -> Optional[float]:
        """Return the value for a condition, or None if there is none.

        :param normalization: COLUMN_NORM to return the value as a fraction of the total of the
            condition. For Log2 data, the fraction is that of the unlogged values.
        """
        condition_id = condition if isinstance(condition, str) else condition.id
        if condition_id not in self.parent.conditions:
            logger.warning(f"Condition {condition_id} not found in expression object!")
            return None
        data = self.parent._data
        if self.id not in data.index or condition_id not in data.columns:
            return None
        value = data.at[self.id, condition_id]
        if pd.isna(value):
            return None
        if normalization == COLUMN_NORM:
            return float(self.parent._fractions(data[condition_id])[self.id])
        return float(value)


class MSExpression:
    """Values of genes or reactions (rows) in several conditions (columns).

    ``object`` is the genome or model that the features belong to, and ``type`` the kind of
    value, one of VALUE_TYPES.
    """

    def __init__(self, type):
        if type in (GENOME, MODEL):
            type = "RelativeAbundance"
        if type not in VALUE_TYPES:
            raise ValueError(f"Unknown type {type!r}; use one of {VALUE_TYPES}")
        self.type = type
        self.object = None
        self.features = DictList()
        self.conditions = DictList()
        self._data = pd.DataFrame(index=pd.Index([], name="feature_id"), dtype=float)

    @staticmethod
    def from_msexpression(msexpression: "MSExpression") -> "MSExpression":
        """Copy an expression object. The copy refers to the same genome or model."""
        return msexpression._with_data(msexpression._data.copy())

    @staticmethod
    def from_dataframe(
        df: pd.DataFrame,
        genome_or_model=None,
        create_missing_features: bool = False,
        ignore_columns: list = None,
        description_column: Optional[str] = None,
        id_column: Optional[str] = None,
        id_translation: Optional[dict] = None,
        type: str = "RelativeAbundance",
    ) -> "MSExpression":
        """Load a table with one row per feature and one column per condition.

        Values that are not numbers are treated as missing. If a feature has several rows, the
        last one is used.

        :param df: the table
        :param genome_or_model: MSGenome for gene values, or a model for reaction values. By
            default, a new genome with all genes of the table.
        :param create_missing_features: add genes to the genome that it does not have, instead of
            leaving them out
        :param ignore_columns: columns that are not conditions
        :param description_column: column with descriptions, used for genes added to the genome
        :param id_column: column with feature IDs, by default the first one. Aliases known to the
            genome work too.
        :param id_translation: {ID in the table: ID in the genome or model}
        :param type: one of VALUE_TYPES
        """
        expression = MSExpression(type)
        expression.object = genome_or_model
        if genome_or_model is None:
            expression.object = MSGenome()
            create_missing_features = True
        if id_column is None:
            id_column = df.columns[0]
        skipped = {id_column, description_column, *(ignore_columns or [])}
        conditions = [column for column in df.columns if column not in skipped]
        for condition in conditions:
            expression.conditions.append(MSCondition(condition, expression))

        descriptions = [None] * len(df)
        if description_column in df.columns:
            descriptions = df[description_column]
        feature_ids = []
        for feature_id, description in zip(df[id_column], descriptions):
            feature = None
            if not pd.isna(feature_id):
                feature = expression.add_feature(
                    (id_translation or {}).get(feature_id, feature_id),
                    create_missing_features,
                    description,
                )
            feature_ids.append(feature.id if feature else None)

        data = df[conditions].apply(pd.to_numeric, errors="coerce").astype(float)
        data.index = pd.Index(feature_ids, name="feature_id", dtype=object)
        data = data[data.index.notna()]
        repeated = data.index.duplicated(keep="last")
        if repeated.any():
            logger.warning(
                f"Using the last of several rows for {sorted(set(data.index[repeated]))}"
            )
        expression._data = data[~repeated]
        return expression

    @staticmethod
    def from_spreadsheet(
        filename: str,
        sheet_name: Union[str, int] = 0,
        skiprows: int = 0,
        genome_or_model=None,
        create_missing_features: bool = True,
        id_translation: Optional[dict] = None,
        ignore_columns: list = None,
        description_column: Optional[str] = None,
        id_column: Optional[str] = None,
        type: str = "RelativeAbundance",
    ) -> "MSExpression":
        """Load a sheet of an Excel file; see from_dataframe. Pandas needs openpyxl for this."""
        df = pd.read_excel(filename, sheet_name=sheet_name, skiprows=skiprows)
        return MSExpression.from_dataframe(
            df,
            genome_or_model=genome_or_model,
            create_missing_features=create_missing_features,
            ignore_columns=ignore_columns,
            description_column=description_column,
            id_column=id_column,
            id_translation=id_translation,
            type=type,
        )

    @staticmethod
    def from_gene_feature_file(
        filename: str,
        genome: Optional[MSGenome] = None,
        create_missing_features: bool = False,
        ignore_columns: list = None,
        description_column: Optional[str] = None,
        sep: str = "\t",
        id_column: Optional[str] = None,
        type: str = "RelativeAbundance",
    ) -> "MSExpression":
        """Load a delimited text file, tab-separated by default; see from_dataframe."""
        return MSExpression.from_dataframe(
            pd.read_csv(filename, sep=sep),
            genome_or_model=genome,
            create_missing_features=create_missing_features,
            ignore_columns=ignore_columns,
            description_column=description_column,
            id_column=id_column,
            type=type,
        )

    @staticmethod
    def load_from_dict(
        data_dict: dict,
        genome_or_model=None,
        value_type: str = "RelativeAbundance",
        create_missing_features: bool = False,
    ) -> "MSExpression":
        """Load {condition ID: {feature ID: value}}; see from_dataframe.

        If there is an entry "Feature ID", as in the to_dict() of a table with such a column, it
        gives the feature ID of each row.
        """
        df = pd.DataFrame(data_dict)
        if "Feature ID" not in df.columns:
            df.insert(0, "Feature ID", df.index)
        return MSExpression.from_dataframe(
            df,
            genome_or_model=genome_or_model,
            create_missing_features=create_missing_features,
            id_column="Feature ID",
            type=value_type,
        )

    def _with_data(self, data, type=None) -> "MSExpression":
        """A new object for the same genome or model with other values. The columns of the data
        are its conditions."""
        expression = MSExpression(type or self.type)
        expression.object = self.object
        expression.features += [
            MSExpressionFeature(f.feature, expression) for f in self.features
        ]
        expression.conditions += [MSCondition(c, expression) for c in data.columns]
        expression._data = data
        return expression

    def _fractions(self, data):
        """Express values, of one or more conditions, as fractions of the condition's total."""
        if self.type == "Log2":
            data = 2**data
        elif self.type not in LINEAR_TYPES:
            raise ValueError(f"{self.type} cannot be expressed as fractions of a total")
        total = data.sum()
        # Without any expression, every fraction is zero
        return data / (total.replace(0, 1) if data.ndim > 1 else total or 1)

    def _find(self, id):
        """Find a gene in the genome, by ID or alias, or a reaction in the model."""
        if isinstance(self.object, MSGenome):
            return self.object.search_for_gene(id)
        model = getattr(self.object, "model", self.object)  # MSModelUtil or cobra model
        if model is not None and id in model.reactions:
            return model.reactions.get_by_id(id)
        return None

    def add_feature(
        self,
        id: str,
        create_gene_if_missing: bool = False,
        description: Optional[str] = None,
    ) -> Optional[MSExpressionFeature]:
        """Add a gene or reaction, without values, unless it is there already.

        :param id: ID of the gene or reaction, or alias of the gene
        :param create_gene_if_missing: add the gene to the genome if it does not have it
        :param description: description of a gene that is added to the genome
        :return: the feature, or None if the genome or model does not have it
        """
        if id in self.features:
            return self.features.get_by_id(id)
        feature = self._find(id)
        if (
            feature is None
            and create_gene_if_missing
            and isinstance(self.object, MSGenome)
        ):
            feature = MSFeature(id, "", description=description, aliases=[])
            self.object.add_features([feature])
        if feature is None:
            logger.warning(f"Feature {id} not found in genome or model!")
            return None
        if feature.id not in self.features:
            self.features.append(MSExpressionFeature(feature, self))
        return self.features.get_by_id(feature.id)

    def get_value(
        self,
        feature: Union[str, MSExpressionFeature],
        condition: Union[str, MSCondition],
        normalization=None,
    ) -> Optional[float]:
        """Return the value of a feature; see MSExpressionFeature.get_value."""
        if isinstance(feature, str):
            if feature not in self.features:
                logger.warning(f"Feature {feature} not found in expression object!")
                return None
            feature = self.features.get_by_id(feature)
        return feature.get_value(condition, normalization)

    def build_reaction_expression(
        self, model, default: Optional[float] = None
    ) -> "MSExpression":
        """Convert gene values to reaction values with the gene rules of a model.

        :param model: cobra model or MSModelUtil
        :param default: value of genes that have none; None to leave them out of the rules
        :return: a new object with the reactions of the model that have genes
        """
        if not isinstance(self.object, MSGenome):
            raise ValueError("The expression already has values for reactions")
        cobra_model = getattr(model, "model", model)
        expression = MSExpression(self.type)
        expression.object = model
        expression.conditions += [
            MSCondition(c.id, expression) for c in self.conditions
        ]

        genes = self._match_genes(cobra_model)
        values = {
            c.id: self._data.loc[list(genes.values()), c.id].set_axis(genes).dropna()
            for c in self.conditions
        }
        values = {condition: column.to_dict() for condition, column in values.items()}

        rows = {}
        for reaction in cobra_model.reactions:
            if reaction.genes:
                expression.add_feature(reaction.id)
                rule = GPR.from_string(reaction.gene_reaction_rule)
                rows[reaction.id] = [
                    compute_gene_score(rule, values[c.id], default, self.type)
                    for c in self.conditions
                ]
        expression._data = pd.DataFrame.from_dict(
            rows, orient="index", columns=[c.id for c in self.conditions], dtype=float
        ).rename_axis("feature_id")
        return expression

    def _match_genes(self, cobra_model) -> dict:
        """Find the features with the values of the model's genes: {gene ID: feature ID}."""
        genes = {}
        for gene in cobra_model.genes:
            feature = gene if gene.id in self.features else self._find(gene.id)
            if feature is not None and feature.id in self._data.index:
                genes[gene.id] = feature.id
            else:
                logger.debug(f"No expression for model gene {gene.id}")
        return genes

    def get_dataframe(self, reset_index: bool = False) -> pd.DataFrame:
        """Return a copy of the values, with one column per condition.

        :param reset_index: put the feature IDs in a column "feature_id" instead of the index
        """
        return self._data.reset_index() if reset_index else self._data.copy()

    def add_row_to_data(
        self,
        feature_id: str,
        values: Optional[dict] = None,
        default_value: float = 0.0,
        create_feature_if_missing: bool = True,
        overwrite: bool = False,
    ) -> bool:
        """Set the values of a feature in all conditions.

        :param values: {condition ID: value}
        :param default_value: value for the conditions that are not in values
        :param create_feature_if_missing: add the gene to the genome if it does not have it
        :param overwrite: replace the values if the feature is there already
        :return: whether the values were set
        """
        feature = (
            self.features.get_by_id(feature_id) if feature_id in self.features else None
        )
        if feature is None:
            found = self._find(feature_id)  # the ID can be an alias
            if found is not None and found.id in self.features:
                feature = self.features.get_by_id(found.id)
        if feature is not None and not overwrite:
            logger.warning(f"Feature {feature_id} already exists in expression data")
            return False
        if feature is None:
            feature = self.add_feature(feature_id, create_feature_if_missing)
            if feature is None:
                return False
        for condition in self.conditions:
            feature.add_value(
                condition, (values or {}).get(condition.id, default_value)
            )
        return True

    def translate_data(self, target_type: str) -> "MSExpression":
        """Convert the values to another type.

        Abundances, FPKM, TPM and Log2 can become RelativeAbundance, the fraction of the total of
        the condition. Abundances, FPKM and TPM can also become NormalizedRatios, the ratio to
        the highest value of the condition.

        :return: a new object
        """
        if target_type == self.type:
            return MSExpression.from_msexpression(self)
        if target_type == "RelativeAbundance" and self.type != "NormalizedRatios":
            data = self._fractions(self._data)
        elif target_type == "NormalizedRatios" and self.type in LINEAR_TYPES:
            data = self._data / self._data.max().replace(0, 1)
        else:
            raise ValueError(
                f"Translation from {self.type} to {target_type} not supported"
            )
        return self._with_data(data, target_type)

    def average_expression_replicates(self, strain_list: list) -> "MSExpression":
        """Average the replicates of each strain, for example ACN2586_1 and ACN2586_2.

        The replicates of a strain are the conditions whose ID is the strain, an underscore and
        anything else. If one strain's name starts with another's (A and A_B), A_B_1 belongs to
        the longer one. A strain without replicates keeps the condition with its own name. The
        values are averaged as they are, so for Log2 data this is a mean of logarithms.

        :return: a new object with one condition per strain
        :raises ValueError: if there is no condition for any strain
        """
        replicates = {strain: [] for strain in strain_list}
        for condition in self._data.columns:
            owners = [
                s for s in replicates if condition == s or condition.startswith(s + "_")
            ]
            if owners:
                replicates[max(owners, key=len)].append(condition)
        averages = {}
        for strain, conditions in replicates.items():
            conditions = [c for c in conditions if c != strain] or conditions
            if conditions:
                averages[strain] = self._data[conditions].mean(axis=1)
            else:
                logger.warning(f"No data found for strain {strain}")
        if not averages:
            raise ValueError(f"No data found for any of the strains {strain_list}")
        return self._with_data(pd.DataFrame(averages, index=self._data.index))

    def _check_condition(self, condition):
        if condition not in self.conditions:
            raise ValueError(
                f"Condition '{condition}' not found in expression data. "
                f"Available conditions: {[c.id for c in self.conditions]}"
            )

    def _fit_activity(self, model, on_hash, off_hash, **parameters) -> dict:
        """Solve the model with the objective of ExpressionActivationPkg, and group the reactions
        by expression (on, off or none) and flux (on or off)."""
        logger.info(f"{len(on_hash)} reactions are on and {len(off_hash)} are off")
        with model.model:
            model.pkgmgr.getpkg("ExpressionActivationPkg").build_package(
                on_hash, off_hash, **parameters
            )
            solution = model.model.optimize()
        if solution.status != "optimal":
            raise RuntimeError(f"Optimization failed with status: {solution.status}")
        output = {"solution": solution}
        for expression in ("on", "off", "none"):
            for flux in ("on", "off"):
                output[f"{expression}_{flux}"] = []
        for rxnid, flux in solution.fluxes.items():
            expression = "on" if rxnid in on_hash else "none"
            if rxnid in off_hash:
                expression = "off"
            state = "on" if abs(flux) > ACTIVE_FLUX else "off"
            output[f"{expression}_{state}"].append(rxnid)
        return output

    def fit_model_expression_to_data(
        self,
        model,
        condition: str,
        default_coef: float = 0.00001,
        activation_threshold: float = None,
        deactivation_threshold: float = 0.000001,
        on_coef_override: float = None,
        off_coef_override: float = None,
        analyze_solution_essentiality: bool = False,
        use_activation_constraints: bool = False,
    ) -> dict:
        """Find fluxes that avoid the reactions with low expression.

        The weighted sum of all fluxes is minimized, as in Becker and Palsson (2008), PLoS Comput
        Biol 4:e1000082. Constrain growth first, or the solution has no flux at all. The model is
        not changed.

        A reaction is off if its value is below deactivation_threshold, and on if it is above
        activation_threshold. For NormalizedRatios, the distance of the value from 1 is compared
        instead. The weight of a reaction is the distance to the threshold, relative to it.

        :param model: cobra model or MSModelUtil. If the expression is for reactions, it must be
            for the reactions of this model.
        :param condition: ID of the condition to fit
        :param default_coef: weight of the reactions that are neither on nor off
        :param activation_threshold: None to have no reactions that are on
        :param on_coef_override: weight to use for all reactions that are on
        :param off_coef_override: weight to use for all reactions that are off
        :param analyze_solution_essentiality: also knock out each active reaction, with all
            inactive ones closed, and compare the original objective
        :param use_activation_constraints: reward flux through the reactions that are on.
            Otherwise, activation_threshold only affects the grouping of the results.
        :return: dict with
            solution: the cobra Solution
            on_on, on_off, off_on, off_off, none_on, none_off: reaction IDs, by expression and
                then by flux
            and, with analyze_solution_essentiality,
            baseline_growth, zero_flux_count, active_count, essential_count, reduced_count
            reactions: {reaction ID: dict with the result of its knockout}
            on_on_reduced, off_on_reduced, none_on_reduced: the active reactions whose knockout
                lowers the objective by more than 5%
        :raises ValueError: if the values are neither RelativeAbundance nor NormalizedRatios;
            use translate_data first
        :raises RuntimeError: if the model has no solution
        """
        if (
            activation_threshold is not None
            and activation_threshold <= deactivation_threshold
        ):
            raise ValueError(
                f"activation_threshold ({activation_threshold}) must be greater than "
                f"deactivation_threshold ({deactivation_threshold})"
            )
        self._check_condition(condition)
        if self.type not in ("RelativeAbundance", "NormalizedRatios"):
            raise ValueError(
                f"The values are {self.type}, and must be RelativeAbundance or NormalizedRatios"
            )
        model = MSModelUtil.get(model)
        if isinstance(self.object, MSGenome):
            expression = self.build_reaction_expression(model)
        else:
            expression = self
            own = getattr(self.object, "model", self.object)
            different = {r.id for r in own.reactions} ^ {
                r.id for r in model.model.reactions
            }
            if different:
                raise ValueError(
                    "Models must match when fitting flux to data. "
                    f"Only one of them has {sorted(different)[:10]}"
                )

        on_hash = {}
        off_hash = {}
        for rxnid, value in expression._data[condition].dropna().items():
            if self.type == "NormalizedRatios":
                value = abs(value - 1)
            if activation_threshold is not None and value > activation_threshold:
                on_hash[rxnid] = (value - activation_threshold) / (
                    activation_threshold or 1
                )
            elif value < deactivation_threshold:
                off_hash[rxnid] = (
                    deactivation_threshold - value
                ) / deactivation_threshold

        output = self._fit_activity(
            model,
            on_hash,
            off_hash,
            other_coef=default_coef,
            on_coeff=on_coef_override,
            off_coeff=off_coef_override,
            use_activation_constraints=use_activation_constraints,
        )
        if analyze_solution_essentiality:
            output.update(
                self._analyze_essentiality(model.model, output, on_hash, off_hash)
            )
        return output

    @staticmethod
    def _analyze_essentiality(model, output, on_hash, off_hash) -> dict:
        """Knock out each active reaction of a solution, with all inactive ones closed."""
        fluxes = output["solution"].fluxes
        active = {rxnid: flux for rxnid, flux in fluxes.items() if abs(flux) > 1e-9}
        result = {name: [] for name in ("on_on", "off_on", "none_on")}
        reactions = {}
        with model:
            for rxn in model.reactions:
                if rxn.id not in active:
                    rxn.bounds = (0, 0)
            baseline = model.slim_optimize(error_value=0)
            if baseline <= 0:
                raise RuntimeError("The fitted model does not grow without knockouts")
            for rxnid, flux in active.items():
                with model:
                    model.reactions.get_by_id(rxnid).bounds = (0, 0)
                    growth = model.slim_optimize(error_value=0)
                ratio = growth / baseline
                impact = "dispensable"
                if ratio < 0.95:
                    impact = "essential" if ratio < 0.01 else "reduced"
                status = "on" if rxnid in on_hash else "none"
                if rxnid in off_hash:
                    status = "off"
                if ratio < 0.95:
                    result[f"{status}_on"].append(rxnid)
                reactions[rxnid] = {
                    "expression_data_status": status,
                    "original_flux": flux,
                    "ko_growth": growth,
                    "growth_ratio": ratio,
                    "impact": impact,
                }
        impacts = [reaction["impact"] for reaction in reactions.values()]
        return {
            **{f"{name}_reduced": rxnids for name, rxnids in result.items()},
            "baseline_growth": baseline,
            "zero_flux_count": len(fluxes) - len(active),
            "active_count": len(active),
            "essential_count": impacts.count("essential"),
            "reduced_count": impacts.count("reduced"),
            "reactions": reactions,
        }

    def fit_flux_to_mutant_growth_rate_data(
        self,
        model,
        condition: str,
        default_coef: float = 0.00001,
        activation_threshold: float = 0.90,
        deactivation_threshold: float = 0.95,
        on_coef_override: float = None,
        off_coef_override: float = None,
        use_activation_constraints: bool = False,
    ) -> dict:
        """Find fluxes that avoid the reactions whose genes can be lost without slower growth.

        The values are the growth rates of mutants without a gene, relative to the wildtype. A
        gene is on if its mutant grows at activation_threshold or slower, and off if it grows at
        deactivation_threshold or faster. A reaction has the lowest value of its genes, or its own
        value if the data has one. The weights are 1 + 10 * the distance to the threshold.

        The weighted sum of all fluxes is minimized. Constrain growth first, or the solution has
        no flux at all. The model is not changed.

        :param model: cobra model or MSModelUtil
        :param condition: ID of the condition to fit
        :param default_coef: weight of the reactions that are neither on nor off
        :param on_coef_override: weight to use for all reactions that are on
        :param off_coef_override: weight to use for all reactions that are off
        :param use_activation_constraints: reward flux through the reactions that are on.
            Otherwise, activation_threshold only affects the grouping of the results.
        :return: dict with
            solution: the cobra Solution
            on_on, on_off, off_on, off_off, none_on, none_off: reaction IDs, by data and then by
                flux
            on_genes, off_genes: gene IDs
            genes_on_on, genes_off_on: the genes with a reaction that is on, as {gene ID:
                {"on_rxns": [...], "off_rxns": [...]}}
            genes_on_off, genes_off_off: the other genes that have reactions, in the same form
            genes_on_norxn, genes_off_norxn: the genes without reactions
        :raises ValueError: if the values are not NormalizedRatios
        :raises RuntimeError: if the model has no solution
        """
        if activation_threshold >= deactivation_threshold:
            raise ValueError(
                f"activation_threshold ({activation_threshold}) must be less than "
                f"deactivation_threshold ({deactivation_threshold})"
            )
        self._check_condition(condition)
        if self.type != "NormalizedRatios":
            raise ValueError(
                f"The values are {self.type}, and must be NormalizedRatios"
            )
        model = MSModelUtil.get(model)
        values = self._data[condition].dropna().to_dict()
        genes = self._match_genes(model.model)

        on_hash = {}
        off_hash = {}
        gene_rxns = {}
        for rxn in model.model.reactions:
            features = [genes[gene.id] for gene in rxn.genes if gene.id in genes]
            value = values.get(rxn.id)
            if value is None:
                value = min((values[f] for f in features if f in values), default=None)
            if value is None:
                continue
            if value <= activation_threshold:
                on_hash[rxn.id] = 1 + 10 * (activation_threshold - value)
            elif value >= deactivation_threshold:
                off_hash[rxn.id] = 1 + 10 * (value - deactivation_threshold)
            for feature in features:
                gene_rxns.setdefault(feature, []).append(rxn.id)

        output = self._fit_activity(
            model,
            on_hash,
            off_hash,
            other_coef=default_coef,
            on_coeff=on_coef_override,
            off_coeff=off_coef_override,
            use_activation_constraints=use_activation_constraints,
        )
        output["on_genes"] = [g for g, v in values.items() if v <= activation_threshold]
        output["off_genes"] = [
            g for g, v in values.items() if v >= deactivation_threshold
        ]
        for status in ("on", "off"):
            groups = {"on": {}, "off": {}}
            output[f"genes_{status}_norxn"] = []
            for gene in output[f"{status}_genes"]:
                if gene not in gene_rxns:
                    output[f"genes_{status}_norxn"].append(gene)
                    continue
                rxns = {
                    "on_rxns": [r for r in gene_rxns[gene] if r in on_hash],
                    "off_rxns": [r for r in gene_rxns[gene] if r in off_hash],
                }
                groups["on" if rxns["on_rxns"] else "off"][gene] = rxns
            output[f"genes_{status}_on"] = groups["on"]
            output[f"genes_{status}_off"] = groups["off"]
        return output

    def fit_flux_to_proteomics_fold_change_data(
        self,
        model,
        reference_condition: str,
        target_condition: str,
        reference_flux: dict,
        zero_flux: float = 0.001,
        fold_change_thresholds: list = (1.0, 2.0, 3.0),
        quadratic_formulation: bool = True,
    ) -> dict:
        """Fit fluxes to the change of protein levels between two conditions.

        The target flux of a reaction is its reference flux times the fold change of its protein,
        limited to the range 0.33 to 3. If a reaction has several proteins, the lowest fold change
        counts. Reactions without reference flux get no target. The model is not changed.

        :param model: cobra model or MSModelUtil
        :param reference_condition: ID of the condition that reference_flux belongs to
        :param target_condition: ID of the condition to fit
        :param reference_flux: {reaction ID: flux}, or the fluxes of a cobra Solution
        :param zero_flux: flux to compare with, in flux_changes, for a reaction whose reference
            flux is zero
        :param fold_change_thresholds: log2 fold changes that divide flux_changes into levels.
            Proteins that change by less than the first one are left out of protein_changes.
        :param quadratic_formulation: True to minimize squared errors, which needs a solver for
            quadratic problems; False to minimize absolute errors
        :return: dict with
            solution: the cobra Solution
            target_flux: {reaction ID: flux} used for fitting
            gene_fold_changes: {gene ID: dict}
            fold_changes: {reaction ID: dict}, with the measured fold_change and the limited one,
                target_fold_change
            flux_changes: reactions whose flux increased or decreased by more than each
                threshold, as "increased_1std", "decreased_1std", "increased_2std" and so on
            protein_changes: the proteins that changed, as "significant_implemented" if the flux
                of one of their reactions changed in the same direction, by at least 0.5 in log2,
                and otherwise "significant_not_implemented"
            reaction_matching: "matched" reactions, whose flux changed by between half and twice
                the target fold change, and "not_matched"
            statistics: counts, and mean and standard deviation of the relative errors
        :raises ValueError: if the values are not Log2, or no reaction gets a target
        :raises RuntimeError: if the model has no solution
        """
        self._check_condition(reference_condition)
        self._check_condition(target_condition)
        if self.type != "Log2":
            raise ValueError(f"The values are {self.type}, and must be Log2")
        model = MSModelUtil.get(model)
        reference_flux = dict(reference_flux)

        # Fold changes of genes, and of reactions. There is none if the protein is absent in both
        # conditions, that is, if both logarithms are -inf.
        reference = self._data[reference_condition]
        log2_changes = (self._data[target_condition] - reference).dropna().to_dict()
        gene_fold_changes = {
            gene: {
                "log2_fc": change,
                "fold_change": 2**change,
                "ref_value": self.get_value(gene, reference_condition),
                "target_value": self.get_value(gene, target_condition),
            }
            for gene, change in log2_changes.items()
        }
        genes = self._match_genes(model.model)
        fold_changes = {}
        gene_rxns = {}
        for rxn in model.model.reactions:
            features = [genes[gene.id] for gene in rxn.genes if gene.id in genes]
            features = sorted(f for f in features if f in log2_changes)
            for feature in features:
                gene_rxns.setdefault(feature, []).append(rxn.id)
            if features:
                change = min(log2_changes[feature] for feature in features)
                fold_changes[rxn.id] = {
                    "fold_change": 2**change,
                    "target_fold_change": min(max(2**change, 0.33), 3),
                    "log2_fc": change,
                    "contributing_genes": features,
                }
        target_flux = {
            rxnid: reference_flux[rxnid] * change["target_fold_change"]
            for rxnid, change in fold_changes.items()
            if abs(reference_flux.get(rxnid, 0)) > 1e-9
        }
        if not target_flux:
            raise ValueError("No reaction has both a reference flux and a fold change")

        with model.model:
            model.pkgmgr.getpkg("FluxFittingPkg").build_package(
                {
                    "target_flux": target_flux,
                    "set_objective": 1,
                    "totalflux": 0,
                    "quadratic_formulation": quadratic_formulation,
                }
            )
            solution = model.model.optimize()
        if solution.status != "optimal":
            raise RuntimeError(f"Optimization failed with status: {solution.status}")
        fluxes = solution.fluxes.to_dict()
        ratios = {rxnid: fluxes[rxnid] / reference_flux[rxnid] for rxnid in target_flux}

        flux_changes = {
            f"{direction}_{level + 1}std": []
            for direction in ("increased", "decreased")
            for level in range(len(fold_change_thresholds))
        }
        for rxnid, before in reference_flux.items():
            if not fluxes.get(rxnid):
                continue
            before = before if abs(before) > 1e-9 else zero_flux
            change = float(np.log2(abs(fluxes[rxnid] / before)))
            direction = "increased" if change > 0 else "decreased"
            for level, threshold in enumerate(fold_change_thresholds):
                if abs(change) > threshold:
                    flux_changes[f"{direction}_{level + 1}std"].append(
                        {
                            "rxn_id": rxnid,
                            "ref_flux": before,
                            "fitted_flux": fluxes[rxnid],
                            "log2_change": change,
                        }
                    )

        implemented = {}
        not_implemented = {}
        for gene, change in gene_fold_changes.items():
            log2_fc = change["log2_fc"]
            if abs(log2_fc) < fold_change_thresholds[0]:
                continue
            entry = {"log2_fc": log2_fc, "fold_change": change["fold_change"]}
            if gene not in gene_rxns:
                not_implemented[gene] = {**entry, "reason": "no_reactions_in_model"}
                continue
            entry["reactions"] = gene_rxns[gene]
            sizes = [abs(ratios[r]) for r in gene_rxns[gene] if r in ratios]
            if any(s > 2**0.5 if log2_fc > 0 else s < 2**-0.5 for s in sizes):
                implemented[gene] = entry
            else:
                not_implemented[gene] = {**entry, "reason": "flux_could_not_match"}

        matched = []
        not_matched = []
        for rxnid, change in fold_changes.items():
            expected = change["target_fold_change"]
            entry = {"rxn_id": rxnid, "expected_fc": expected}
            if rxnid not in ratios:
                not_matched.append({**entry, "reason": "no_reference_flux"})
                continue
            entry["actual_fc"] = ratios[rxnid]
            entry["contributing_genes"] = change["contributing_genes"]
            if 0.5 <= ratios[rxnid] / expected <= 2:
                matched.append(entry)
            else:
                not_matched.append({**entry, "reason": "fold_change_mismatch"})

        errors = [
            (fluxes[r] - target) / abs(target) for r, target in target_flux.items()
        ]
        return {
            "solution": solution,
            "target_flux": target_flux,
            "fold_changes": fold_changes,
            "gene_fold_changes": gene_fold_changes,
            "flux_changes": flux_changes,
            "protein_changes": {
                "significant_implemented": implemented,
                "significant_not_implemented": not_implemented,
            },
            "reaction_matching": {"matched": matched, "not_matched": not_matched},
            "statistics": {
                "flux_deviation_mean": float(np.mean(errors)),
                "flux_deviation_std": float(np.std(errors)),
                "flux_deviation_count": len(errors),
                "total_reactions_with_fold_change": len(fold_changes),
                "total_genes_with_fold_change": len(gene_fold_changes),
                "reactions_matched": len(matched),
                "reactions_not_matched": len(not_matched),
                "proteins_implemented": len(implemented),
                "proteins_not_implemented": len(not_implemented),
            },
        }

    def _condition_ids(self, conditions):
        """Return the given condition IDs that have data, by default all."""
        known = [c.id for c in self.conditions]
        selected = []
        for condition in known if conditions is None else conditions:
            if (
                condition in known
                and self.conditions.get_by_id(condition).feature_count
            ):
                selected.append(condition)
            else:
                logger.warning(f"No data for condition '{condition}', skipping")
        return selected

    def _distribution_statistics(self, condition) -> dict:
        data = self._data[condition].dropna()
        statistics = {"count": len(data)}
        for name in ("mean", "median", "std", "min", "max"):
            statistics[name] = float(getattr(data, name)())
        for percent in (25, 75, 95):
            statistics[f"q{percent}"] = float(data.quantile(percent / 100))
        return statistics

    def plot_expression_distributions(
        self,
        conditions: list = None,
        figsize: tuple = None,
        bins: int = 50,
        show_kde: bool = True,
        show_median: bool = True,
        show_wildtype_estimate: bool = True,
        title_suffix: str = "",
        color: str = "skyblue",
        kde_color: str = "red",
        save_path: str = None,
        return_stats: bool = False,
    ) -> dict:
        """Plot a histogram of the values of each condition, with a density estimate.

        The peak of the density is the most common value. If most genes are unaffected, as in
        most mutant screens, it estimates the wildtype value.

        :param conditions: IDs of the conditions to plot, by default all
        :param title_suffix: text to add to the title of each plot
        :param save_path: file to save the figure to
        :param return_stats: include the statistics in the result
        :return: dict with "figure", "axes" and, if requested, "statistics": per condition the
            count, mean, median, std, min, max, q25, q75, q95 and wildtype_estimate (None if all
            values are equal)
        """
        import matplotlib.pyplot as plt
        from scipy.stats import gaussian_kde

        conditions = self._condition_ids(conditions)
        if not conditions:
            raise ValueError("No valid conditions to plot")
        columns = len(conditions) if len(conditions) <= 3 else 3
        if len(conditions) > 9:
            columns = 4
        rows = -(-len(conditions) // columns)
        figure, axes = plt.subplots(
            rows,
            columns,
            figsize=figsize or (5 * columns, 4 * rows),
            squeeze=False,
        )
        axes = axes.flatten()
        statistics = {}
        for ax, condition in zip(axes, conditions):
            data = self._data[condition].dropna()
            stats = self._distribution_statistics(condition)
            stats["wildtype_estimate"] = None
            statistics[condition] = stats
            ax.hist(
                data, bins=bins, alpha=0.6, color=color, edgecolor="black", density=True
            )
            if data.nunique() > 1:  # there is no density estimate for a single value
                x = np.linspace(data.min(), data.max(), 1000)
                density = gaussian_kde(data)(x)
                stats["wildtype_estimate"] = float(x[np.argmax(density)])
                if show_kde:
                    ax.plot(x, density, color=kde_color, linewidth=2, label="KDE")
            for show, name, label, line_color in (
                (show_median, "median", "Median", "green"),
                (show_wildtype_estimate, "wildtype_estimate", "WT est", "orange"),
            ):
                if show and stats[name] is not None:
                    ax.axvline(
                        stats[name],
                        color=line_color,
                        linestyle="--",
                        linewidth=2,
                        label=f"{label}: {stats[name]:.3f}",
                    )
            ax.set_xlabel("Expression Value")
            ax.set_ylabel("Density")
            ax.set_title(f"{condition} {title_suffix}".strip(), fontweight="bold")
            if ax.get_legend_handles_labels()[0]:
                ax.legend(fontsize=8)
            ax.grid(True, alpha=0.3)
        for ax in axes[len(conditions) :]:
            ax.axis("off")
        figure.tight_layout()
        if save_path:
            figure.savefig(save_path, dpi=300, bbox_inches="tight")
        result = {"figure": figure, "axes": axes[: len(conditions)]}
        if return_stats:
            result["statistics"] = statistics
        return result

    def print_distribution_statistics(self, conditions: list = None) -> pd.DataFrame:
        """Print and return the count, mean, median, std, min, max and quantiles (q25, q75, q95)
        of each condition, by default of all."""
        statistics = pd.DataFrame(
            [
                {"condition": condition, **self._distribution_statistics(condition)}
                for condition in self._condition_ids(conditions)
            ]
        )
        print(statistics.to_string(index=False))
        return statistics
