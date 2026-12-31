# -*- coding: utf-8 -*-
import logging

import cobra
from cobra.flux_analysis import flux_variability_analysis, pfba
from cobra.util.solver import linear_reaction_coefficients

from modelseedpy.core.msmodelutl import MSModelUtil

logger = logging.getLogger(__name__)

# Fluxes this close to zero count as zero when a variable is classified
ZERO_FLUX = 1e-7


class MSFBA:
    """An FBA of a model: its settings, its solutions, and their KBase representation.

    Parameters
    ----------
    model_or_mdlutl : cobra.Model or MSModelUtil
        Model to simulate
    media : MSMedia or None
        Media to simulate growth in; with None, nothing can be taken up, as in KBaseMediaPkg
    objective_reactions : dict<string,float>, optional
        Coefficient of each reaction in the objective, by reaction ID. By default, the objective of
        the model is used.
    maximize : bool, optional
        True to maximize the objective, False to minimize it
    gene_ko : list<string>, optional
        IDs of the genes to knock out; genes that are not in the model are skipped with a warning
    reaction_ko : list<string>, optional
        IDs of the reactions to knock out; missing reactions are skipped with a warning
    pfba : bool, optional
        True to also minimize the total flux (parsimonious FBA)
    fva : bool, optional
        True to compute the range of each flux at the optimum (flux variability analysis)
    clone : bool, optional
        True to work on a copy of the model. False applies the media, objective and knockouts to the
        model itself, and leaves them there.
    primary_solution : cobra.Solution, optional
        Solution to represent, if it was computed already; run() replaces it
    id : string, optional
        ID of the FBA; by default, the model ID followed by ".fba"

    Raises
    ------
    ValueError
        If a reaction of the objective is not in the model
    """

    def __init__(
        self,
        model_or_mdlutl,
        media,
        objective_reactions=None,
        maximize=True,
        gene_ko=None,
        reaction_ko=None,
        pfba=True,
        fva=True,
        clone=True,
        primary_solution=None,
        id=None,
    ):
        model = model_or_mdlutl
        if isinstance(model, MSModelUtil):
            model = model.model
        if clone:
            model = cobra.io.json.from_json(cobra.io.json.to_json(model))
        self.model = model
        self.mdlutl = MSModelUtil.get(model)
        self.pkgmgr = self.mdlutl.pkgmgr
        self.media = media
        self.objective_reactions = objective_reactions
        self.maximize = maximize
        self.gene_ko = gene_ko or []
        self.reaction_ko = reaction_ko or []
        self.pfba = pfba
        self.fva = fva
        self.primary_solution = primary_solution
        self.fva_results = None
        self.secondary_solutions = []
        self.secondary_fva = []
        self.id = id or f"{model.id}.fba"
        self.build_objective()
        self.apply_parameters()

    def build_objective(self):
        """Sets the objective of the model from objective_reactions and maximize"""
        if self.objective_reactions is not None:
            missing = [
                r for r in self.objective_reactions if r not in self.model.reactions
            ]
            if missing:
                raise ValueError(f"Objective reactions not in model: {missing}")
            self.model.objective = {
                self.model.reactions.get_by_id(rxnid): coefficient
                for rxnid, coefficient in self.objective_reactions.items()
            }
        self.model.objective_direction = "max" if self.maximize else "min"

    def apply_parameters(self):
        """Applies the media and the knockouts to the model"""
        self.pkgmgr.getpkg("KBaseMediaPkg").build_package(self.media)
        for kind, ids, objects in (
            ("gene", self.gene_ko, self.model.genes),
            ("reaction", self.reaction_ko, self.model.reactions),
        ):
            for item in ids:
                if item in objects:
                    objects.get_by_id(item).knock_out()
                else:
                    logger.warning(f"KO {kind} {item} not found in model")

    def run(self):
        """Computes the primary solution, and the flux ranges if fva is True

        Returns
        -------
        cobra.Solution
            The primary solution. If pfba is True, its objective_value is the total flux; use
            objective_value() for the value of the objective of this FBA.
        """
        self.primary_solution = pfba(self.model) if self.pfba else self.model.optimize()
        self.fva_results = flux_variability_analysis(self.model) if self.fva else None
        return self.primary_solution

    def add_secondary_solution(self, solution, fva=None):
        """Adds an alternative solution, such as the solution of another model of an ensemble

        Parameters
        ----------
        solution : cobra.Solution
        fva : pandas.DataFrame, optional
            Flux ranges that belong to the solution, as computed by cobra
        """
        self.secondary_solutions.append(solution)
        self.secondary_fva.append(fva)

    def objective_value(self):
        """Returns the value of the objective in the primary solution

        Computed from the fluxes, because the objective value of a pFBA solution is its total flux.
        """
        terms = linear_reaction_coefficients(self.model)
        if not terms:
            return self.primary_solution.objective_value
        fluxes = self.primary_solution.fluxes
        return float(sum(c * fluxes.get(rxn.id, 0) for rxn, c in terms.items()))

    @staticmethod
    def get_variable_class(variable_min, variable_max):
        """Returns the KBase class of a flux with the specified range"""
        if variable_min is None or variable_max is None:
            return "unknown"
        if variable_min > ZERO_FLUX:
            return "Positive"
        if variable_max < -ZERO_FLUX:
            return "Negative"
        if variable_min >= -ZERO_FLUX:
            return "Positive variable" if variable_max > ZERO_FLUX else "Blocked"
        return "Variable" if variable_max > ZERO_FLUX else "Negative variable"

    @staticmethod
    def _flux_range(rxn, fva):
        """Returns the computed range of a flux, or None if there is none"""
        if fva is None or rxn.id not in fva.index:
            return None
        return float(fva.at[rxn.id, "minimum"]), float(fva.at[rxn.id, "maximum"])

    def _variable_data(self, rxn):
        """Returns the data that all types of KBase FBA variables share"""
        bounds = (rxn.lower_bound, rxn.upper_bound)
        found = self._flux_range(rxn, self.fva_results)
        ranges = [found or bounds]
        if any(fva is not None for fva in self.secondary_fva):
            ranges += [
                self._flux_range(rxn, fva) or bounds for fva in self.secondary_fva
            ]
        values = [
            float(solution.fluxes.get(rxn.id, 0))
            for solution in [self.primary_solution, *self.secondary_solutions]
        ]
        if rxn.id.startswith("EX_"):
            # In KBase, uptake is positive and excretion negative
            bounds = (0 - bounds[1], 0 - bounds[0])
            ranges = [(0 - high, 0 - low) for low, high in ranges]
            values = [0 - value for value in values]
        return {
            "class": self.get_variable_class(*(ranges[0] if found else (None, None))),
            "lowerBound": bounds[0],
            "upperBound": bounds[1],
            "min": ranges[0][0],
            "max": ranges[0][1],
            "value": values[0],
            "other_min": [low for low, high in ranges[1:]],
            "other_max": [high for low, high in ranges[1:]],
            "other_values": values[1:],
        }

    def generate_kbase_data(self, fbamodel_ref, media_ref):
        """Returns the FBA as the data of a KBaseFBA.FBA object

        Parameters
        ----------
        fbamodel_ref : string
            Workspace reference of the model
        media_ref : string
            Workspace reference of the media

        Raises
        ------
        ValueError
            If there is no solution yet
        """
        if self.primary_solution is None:
            raise ValueError("There is no solution: call run() first")
        output = {
            "FBABiomassVariables": [],
            "FBACompoundBounds": [],
            "FBACompoundVariables": [],
            "FBAConstraints": [],
            "FBADeletionResults": [],
            "FBAMetaboliteProductionResults": [],
            "FBAMinimalMediaResults": [],
            "FBAMinimalReactionsResults": [],
            "FBAPromResults": [],
            "FBAReactionBounds": [],
            "FBAReactionVariables": [],
            "FBATintleResults": [],
            "MFALog": "",
            "PROMKappa": 1,
            "QuantitativeOptimizationSolutions": [],
            "__VERSION__": 1,
            "additionalCpd_refs": [],
            "allReversible": 0,
            "biomassRemovals": {},
            "biomassflux_objterms": {},
            "calculateReactionKnockoutSensitivity": 0,
            "comboDeletions": 0,
            "compoundflux_objterms": {},
            "decomposeReversibleDrainFlux": 0,
            "decomposeReversibleFlux": 0,
            "defaultMaxDrainFlux": 0,
            "defaultMaxFlux": 1000,
            "defaultMinDrainFlux": -1000,
            "drainfluxUseVariables": 0,
            "fbamodel_ref": fbamodel_ref,
            "findMinimalMedia": 0,
            "fluxMinimization": int(self.pfba),
            "fluxUseVariables": 0,
            "fva": int(self.fva_results is not None),
            "gapfillingSolutions": [],
            "geneKO_refs": [],
            "id": self.id,
            "inputfiles": {},
            "maximizeActiveReactions": 0,
            "maximizeObjective": int(self.maximize),
            "media_list_refs": [],
            "media_ref": media_ref,
            "minimizeErrorThermodynamicConstraints": 0,
            "minimize_reaction_costs": {},
            "minimize_reactions": 0,
            "noErrorThermodynamicConstraints": 0,
            "numberOfSolutions": 1 + len(self.secondary_solutions),
            "objectiveConstraintFraction": 0.1,
            "objectiveValue": self.objective_value(),
            "other_objectives": [],
            "outputfiles": {},
            "parameters": {
                "Auxotrophy metabolite list": "",
                "Beachhead metabolite list": "",
                "minimum_target_flux": "0.01",
                "save phenotype fluxes": "0",
                "suboptimal solutions": "1",
            },
            "quantitativeOptimization": 0,
            "reactionKO_refs": [],
            "reactionflux_objterms": {},
            "simpleThermoConstraints": 0,
            "thermodynamicConstraints": 0,
            "uptakeLimits": {},
        }
        for rxn, coefficient in linear_reaction_coefficients(self.model).items():
            if rxn.id.startswith("EX_"):
                output["compoundflux_objterms"][rxn.id[3:]] = -1 * coefficient
            elif rxn.id.startswith("bio"):
                output["biomassflux_objterms"][rxn.id] = coefficient
            else:
                output["reactionflux_objterms"][rxn.id] = coefficient
        for rxn in self.model.reactions:
            data = self._variable_data(rxn)
            if rxn.id.startswith("EX_"):
                data["variableType"] = "drainflux"
                data["modelcompound_ref"] = f"~/fbamodel/modelcompounds/id/{rxn.id[3:]}"
                output["FBACompoundVariables"].append(data)
            elif rxn.id.startswith("bio"):
                data["variableType"] = "biomassflux"
                data["biomass_ref"] = f"~/fbamodel/biomasses/id/{rxn.id}"
                output["FBABiomassVariables"].append(data)
            else:
                data["variableType"] = "flux"
                data["modelreaction_ref"] = f"~/fbamodel/modelreactions/id/{rxn.id}"
                data["exp_state"] = "unknown"
                data["biomass_dependencies"] = []
                data["coupled_reactions"] = []
                data["expression"] = 0
                data["scaled_exp"] = 0
                output["FBAReactionVariables"].append(data)
        return output
