# -*- coding: utf-8 -*-
import copy
import json
import logging
import random

import cobra
import pandas as pd
import sympy
from cobra.core.gene import GPR

from modelseedpy.core.msfba import MSFBA
from modelseedpy.core.msmodelutl import MSModelUtil

logger = logging.getLogger(__name__)

# Probability of the genes that no probability was given for
DEFAULT_GENE_PROBABILITY = 0.2


class MSEnsemble:
    """An ensemble of models that are all subsets of one model.

    The model holds every reaction of the ensemble. The data attribute says which members have
    which reactions and genes, and is saved in the "ensemble" attribute of the model:

    - size: number of members
    - reactions: by reaction ID, the probability of the reaction, its presence, and the probability
      and presence of each of its genes. A presence is a string with one character for each member,
      "1" if the member has the reaction or gene and "0" if not.
    - ATP_analysis: the ATP analysis of each member, if the ensemble was made from models

    Parameters
    ----------
    model_or_mdlutl : cobra.Model or MSModelUtil
        Model with all reactions. If it was saved as an ensemble, its members are loaded.
    reaction_probabilities : dict, optional
        See reset_reaction_probabilities. By default, reactions without genes have a probability of
        1 and genes one of DEFAULT_GENE_PROBABILITY.
    """

    def __init__(self, model_or_mdlutl, reaction_probabilities=None):
        self.mdlutl = MSModelUtil.get(model_or_mdlutl)
        self.model = self.mdlutl.model
        self.data = self.mdlutl.get_attributes().get("ensemble")
        if self.data is None:
            self.data = {"size": 0, "reactions": {}}
            for rxn in self.model.reactions:
                self.data["reactions"][rxn.id] = {
                    "presence": "",
                    "genes": {
                        gene.id: {
                            "presence": "",
                            "probability": DEFAULT_GENE_PROBABILITY,
                        }
                        for gene in rxn.genes
                    },
                }
                if not rxn.genes:
                    self.data["reactions"][rxn.id]["probability"] = 1
        if reaction_probabilities:
            self.reset_reaction_probabilities(reaction_probabilities)

    @staticmethod
    def from_models(models):
        """Returns the ensemble with the specified models as its members

        Parameters
        ----------
        models : list<cobra.Model or MSModelUtil>
            Models with the same IDs for the same reactions. They are not changed.

        Raises
        ------
        ValueError
            If there are no models
        """
        if not models:
            raise ValueError("An ensemble needs at least one model")
        first = MSModelUtil.get(models[0]).model
        ensemble = MSEnsemble(cobra.io.json.from_json(cobra.io.json.to_json(first)))
        ensemble.rebuild_from_models(models)
        return ensemble

    def reset_reaction_probabilities(
        self, reaction_probability_hash, clear_existing=False
    ):
        """Sets probabilities, which the next call of sample_from_probabilities uses

        Parameters
        ----------
        reaction_probability_hash : dict
            By reaction ID, a dict with the "probability" of the reaction, the probabilities of its
            "genes" by gene ID, or both. Genes that are not in the gene rule of the reaction count
            as alternatives to it. Reactions that are not in the model are skipped.
        clear_existing : bool, optional
            True to set all other probabilities to 0
        """
        if clear_existing:
            for data in self.data["reactions"].values():
                data["probability"] = 0
                for gene in data["genes"].values():
                    gene["probability"] = 0
        absent = "0" * self.data["size"]
        for rxnid, new in reaction_probability_hash.items():
            if rxnid not in self.model.reactions:
                continue
            data = self.data["reactions"].setdefault(
                rxnid, {"presence": absent, "genes": {}}
            )
            if "probability" in new:
                data["probability"] = new["probability"]
            for geneid, probability in new.get("genes", {}).items():
                gene = data["genes"].setdefault(geneid, {"presence": absent})
                gene["probability"] = probability

    def sample_from_probabilities(
        self,
        reaction_probabilities=None,
        from_reaction_probabilities=False,
        sample_count=1000,
        seed=None,
    ):
        """Replaces the members with random samples, and saves the ensemble in the model

        Each gene of each reaction is sampled independently, and a member has a reaction if the
        sampled genes satisfy its gene rule. The probability of the reaction is then set to the
        fraction of the members that have it. Reactions without genes are sampled from their own
        probability, which does not change.

        Parameters
        ----------
        reaction_probabilities : dict, optional
            See reset_reaction_probabilities
        from_reaction_probabilities : bool, optional
            True to sample all reactions from their own probabilities. A member that has a reaction
            then has all of its genes.
        sample_count : int, optional
            Number of members
        seed : int, optional
            Seed of the random numbers, to get the same members again

        Returns
        -------
        MSModelUtil
            The model with all reactions

        Raises
        ------
        ValueError
            If a probability is missing, or a reaction is not in the model
        """
        if reaction_probabilities:
            self.reset_reaction_probabilities(reaction_probabilities)
        sampled = {}
        missing = []
        for rxnid, data in self.data["reactions"].items():
            if rxnid not in self.model.reactions:
                raise ValueError(
                    f"Reaction {rxnid} of the ensemble is not in the model"
                )
            genes = {gene.id for gene in self.model.reactions.get_by_id(rxnid).genes}
            genes.update(data["genes"])
            sampled[rxnid] = [] if from_reaction_probabilities else sorted(genes)
            missing += [
                f"{rxnid} {geneid}"
                for geneid in sampled[rxnid]
                if "probability" not in data["genes"].get(geneid, {})
            ]
            if not sampled[rxnid] and "probability" not in data:
                missing.append(rxnid)
        if missing:
            raise ValueError(
                f"{len(missing)} probabilities are missing, such as {missing[:10]}"
            )

        rng = random.Random(seed)

        def sample(probability):
            return [rng.random() < probability for i in range(sample_count)]

        def to_presence(values):
            return "".join("1" if value else "0" for value in values)

        for rxnid, data in self.data["reactions"].items():
            geneids = sampled[rxnid]
            if not geneids:
                data["presence"] = to_presence(sample(data["probability"]))
                for gene in data["genes"].values():
                    gene["presence"] = data["presence"]
                continue
            draws = [sample(data["genes"][g]["probability"]) for g in geneids]
            for geneid, draw in zip(geneids, draws):
                data["genes"][geneid]["presence"] = to_presence(draw)
            rxn = self.model.reactions.get_by_id(rxnid)
            members = list(zip(*draws))
            rules = {
                member: self._satisfied_rule(
                    rxn, [geneid for geneid, has in zip(geneids, member) if has]
                )
                for member in set(members)
            }
            data["presence"] = to_presence(rules[member] for member in members)
            data["probability"] = self._frequency(data["presence"])
        self.data["size"] = sample_count
        self.data.pop("ATP_analysis", None)
        return self.save_ensemble_model()

    def rebuild_from_models(self, models):
        """Replaces the members with the specified models, and saves the ensemble in the model

        Reactions that the model of the ensemble does not have are added to it. If models differ in
        the bounds or stoichiometry of a reaction, the ensemble has only one version: its own, or
        that of the first model with the reaction. The gene rule of a reaction becomes the
        alternatives of all models, and all probabilities become the fraction of the models that
        have the reaction or gene.

        Parameters
        ----------
        models : list<cobra.Model or MSModelUtil>
            They are not changed
        """
        models = [MSModelUtil.get(model) for model in models]
        # By reaction ID: the models that have it, their gene rules, and the models with each gene
        having = {rxn.id: set() for rxn in self.model.reactions}
        rules = {rxnid: [] for rxnid in having}
        genes = {rxnid: {} for rxnid in having}
        for i, mdlutl in enumerate(models):
            for rxn in mdlutl.model.reactions:
                if rxn.id not in having:
                    self.model.add_reactions([rxn.copy()])
                    having[rxn.id], rules[rxn.id], genes[rxn.id] = set(), [], {}
                having[rxn.id].add(i)
                rule = rxn.gene_reaction_rule
                if rule and rule not in rules[rxn.id]:
                    rules[rxn.id].append(rule)
                for gene in rxn.genes:
                    genes[rxn.id].setdefault(gene.id, set()).add(i)

        def summarize(indices):
            presence = "".join("1" if i in indices else "0" for i in range(len(models)))
            return {"presence": presence, "probability": self._frequency(presence)}

        self.data["size"] = len(models)
        self.data["reactions"] = {}
        for rxnid, indices in having.items():
            rxn = self.model.reactions.get_by_id(rxnid)
            rxn.gene_reaction_rule = " or ".join(rules[rxnid])
            self.data["reactions"][rxnid] = {
                **summarize(indices),
                "genes": {g: summarize(found) for g, found in genes[rxnid].items()},
            }
        self.data["ATP_analysis"] = [
            copy.deepcopy(mdlutl.get_attributes().get("ATP_analysis"))
            for mdlutl in models
        ]
        self.save_ensemble_model()

    def unpack_models(self, model_list=None):
        """Returns members as separate models

        A member has the reactions that are present in it, with the part of their gene rules that
        its genes satisfy. If the genes of a member do not satisfy the rule of a reaction that it
        has, such as a gapfilled one, the reaction has no genes in the member.

        Parameters
        ----------
        model_list : list<int>, optional
            Indices of the members to return, from 0; by default, all

        Returns
        -------
        list<MSModelUtil>
            The members, in the order of model_list

        Raises
        ------
        IndexError
            If the ensemble does not have a requested member
        """
        size = self.data["size"]
        indices = range(size) if model_list is None else model_list
        for i in indices:
            if not 0 <= i < size:
                raise IndexError(f"Ensemble of {size} models has no model {i}")
        full = json.loads(cobra.io.json.to_json(self.model))
        cache = {}
        output = []
        for i in indices:
            rules = self._member_rules(i, cache)
            genes = set()
            for rule in set(rules.values()):
                genes |= GPR.from_string(rule).genes
            member = {
                **full,
                "reactions": [
                    {**rxn, "gene_reaction_rule": rules[rxn["id"]]}
                    for rxn in full["reactions"]
                    if rxn["id"] in rules
                ],
                "genes": [gene for gene in full["genes"] if gene["id"] in genes],
            }
            mdlutl = MSModelUtil.get(cobra.io.json.from_json(json.dumps(member)))
            atp_analysis = self.data.get("ATP_analysis")
            if atp_analysis and atp_analysis[i]:
                mdlutl.save_attributes(copy.deepcopy(atp_analysis[i]), "ATP_analysis")
            output.append(mdlutl)
        return output

    def save_ensemble_model(self):
        """Saves the ensemble in the attributes of its model, and returns the MSModelUtil"""
        self.mdlutl.save_attributes(self.data, "ensemble")
        return self.mdlutl

    def run_fba(
        self,
        media,
        objective=None,
        maximize=True,
        gene_ko=None,
        reaction_ko=None,
        pfba=True,
        fva=False,
    ):
        """Runs the same FBA on the model with all reactions, and on each member

        Neither the model nor the ensemble is changed.

        Parameters
        ----------
        media, objective, maximize, gene_ko, reaction_ko, pfba, fva
            See MSFBA; objective is its objective_reactions. fva is off by default, because it is
            by far the slowest step and is repeated for each member.

        Returns
        -------
        MSFBA
            Its primary solution is that of the model with all reactions, and its secondary
            solutions are those of the members, in order. A member without a solution, for example
            because it cannot meet a minimum flux, has fluxes of 0 and the status of the solver.
        """
        settings = (media, objective, maximize)
        output = MSFBA(self.model, *settings, gene_ko, reaction_ko, pfba, fva)
        output.run()
        # Each member is simulated by closing the reactions that it does not have. The gene
        # knockouts are left out here, because they depend on the genes of the member.
        fba = MSFBA(self.model, *settings, None, reaction_ko, pfba, fva)
        cache = {}
        knockout_cache = {}
        for i in range(self.data["size"]):
            rules = self._member_rules(i, cache)
            left = self._member_rules(i, knockout_cache, gene_ko) if gene_ko else rules
            with fba.model:
                for rxn in fba.model.reactions:
                    if rxn.id not in rules or (rules[rxn.id] and not left[rxn.id]):
                        rxn.bounds = (0, 0)
                if pd.isna(fba.model.slim_optimize()):
                    status = fba.model.solver.status
                    logger.warning(
                        f"Model {i} of the ensemble has no solution: {status}"
                    )
                    fluxes = pd.Series(0.0, [rxn.id for rxn in fba.model.reactions])
                    output.add_secondary_solution(cobra.Solution(0.0, status, fluxes))
                else:
                    output.add_secondary_solution(fba.run(), fba.fva_results)
        return output

    @staticmethod
    def _frequency(presence):
        return presence.count("1") / len(presence) if presence else 0

    @staticmethod
    def _satisfied_rule(rxn, geneids):
        """Returns the part of a gene rule that the genes satisfy, or "" if they do not

        Genes that are not in the rule count as alternatives to it.
        """
        in_rule = {gene.id for gene in rxn.genes}
        absent = in_rule.difference(geneids)
        rule = ""
        if not absent:
            rule = rxn.gene_reaction_rule
        elif absent != in_rule:
            satisfied = rxn.gpr.as_symbolic().subs(
                {sympy.Symbol(geneid): False for geneid in absent}
            )
            if satisfied != sympy.false:
                rule = GPR.from_symbolic(satisfied).to_string()
        alternatives = sorted(set(geneids) - in_rule)
        return " or ".join(([rule] if rule else []) + alternatives)

    def _member_rules(self, index, cache, knocked_out=()):
        """Returns the gene rules of the reactions that a member has, by reaction ID

        cache is a dict that keeps the rules between calls
        """
        output = {}
        unknown = []
        for rxn in self.model.reactions:
            data = self.data["reactions"].get(rxn.id)
            if data is None:
                unknown.append(rxn.id)
            elif data["presence"][index] == "1":
                genes = frozenset(
                    geneid
                    for geneid, gene in data["genes"].items()
                    if gene["presence"][index] == "1" and geneid not in knocked_out
                )
                if (rxn.id, genes) not in cache:
                    cache[rxn.id, genes] = self._satisfied_rule(rxn, genes)
                output[rxn.id] = cache[rxn.id, genes]
        if unknown and "warned" not in cache:
            cache["warned"] = True
            logger.warning(
                f"{len(unknown)} reactions of the model are not in the data of the ensemble, and "
                f"its members do not have them, such as {unknown[:10]}"
            )
        return output
