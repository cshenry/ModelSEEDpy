# -*- coding: utf-8 -*-

from __future__ import absolute_import
from modelseedpy.fbapkg.basefbapkg import BaseFBAPkg

# Reactions that are never penalized, by the start of their ID
FREE_PREFIXES = ("bio", "EX_", "SK_", "DM_")


class ExpressionActivationPkg(BaseFBAPkg):
    """Makes a model prefer fluxes that agree with expression data.

    The objective becomes the minimal weighted sum of all fluxes, with a high weight for reactions
    that should be off. Constrain growth first, or the solution has no flux at all."""

    def __init__(self, model):
        BaseFBAPkg.__init__(self, model, "ExpressionActivation", {}, {})
        self.pkgmgr.addpkgs(["ReactionActivationPkg"])

    def build_package(
        self,
        on_hash,
        off_hash,
        on_coeff=None,
        off_coeff=None,
        other_coef=0.1,
        max_value=0.001,
        use_activation_constraints=False,
    ):
        """Set the objective. Exchange, sink, demand and biomass reactions have no weight, unless
        they are in one of the dicts.

        :param on_hash: {reaction ID: weight} of the reactions that should carry flux
        :param off_hash: {reaction ID: weight} of the reactions that should not
        :param on_coeff: weight to use for all reactions in on_hash instead
        :param off_coeff: weight to use for all reactions in off_hash instead
        :param other_coef: weight of the flux of all other reactions
        :param max_value: flux from which a reaction in on_hash counts as fully active
        :param use_activation_constraints: reward flux through the reactions in on_hash, up to
            max_value. This adds a binary variable for each. Otherwise, they are treated like
            the reactions without data.
        """
        rewarded = on_hash if use_activation_constraints else {}
        activation = self.pkgmgr.getpkg("ReactionActivationPkg")
        if rewarded:
            for package in (activation, self.pkgmgr.getpkg("RevBinPkg")):
                self._restore_on_context_exit(package)
            activation.build_package(rxn_filter=rewarded, max_value=max_value)
        coefficients = {}
        for rxn in self.model.reactions:
            variables = (rxn.forward_variable, rxn.reverse_variable)
            if rxn.id in rewarded:
                weight = -1 * (on_hash[rxn.id] if on_coeff is None else on_coeff)
                variables = [activation.variables[k][rxn.id] for k in ("fra", "rra")]
            elif rxn.id in off_hash:
                weight = off_hash[rxn.id] if off_coeff is None else off_coeff
            elif rxn.id.startswith(FREE_PREFIXES):
                continue
            else:
                weight = other_coef
            for variable in variables:
                coefficients[variable] = weight
        self.model.objective = self.model.problem.Objective(0, direction="min")
        self.model.objective.set_linear_coefficients(coefficients)
