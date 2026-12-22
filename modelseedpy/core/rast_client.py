# -*- coding: utf-8 -*-
import logging
from modelseedpy.core.rpcclient import RPCClient
from modelseedpy.core.msgenome import MSFeature  # !!! import is never used
import re
from modelseedpy.core.msgenome import (
    MSGenome,
    read_fasta,
    normalize_role,
)  # move this to this lib     # !!! read_fasta is never used

logger = logging.getLogger(__name__)

### delete this after ####
def aux_rast_result(res, g):
    search_name_to_genes = {}
    search_name_to_orginal = {}
    for f in res[0]["features"]:
        function = f["function"] if "function" in f else None
        if not function:
            function = g.features.get_by_id(f["id"]).description

        if function and len(function) > 0:
            functions = re.split("; | / | @ | => ", function)
            for f_ in functions:
                f_norm = normalize_role(f_)
                if f_norm not in search_name_to_genes:
                    search_name_to_genes[f_norm] = set()
                    search_name_to_orginal[f_norm] = set()
                search_name_to_orginal[f_norm].add(f_)
                search_name_to_genes[f_norm].add(f["id"])

    return search_name_to_genes, search_name_to_orginal


### delete this after ####
def aux_template(template):
    rxn_roles = {}
    roles = dict(map(lambda x: (x["id"], x), template.roles))
    for r in template.reactions:
        rxn_roles[r.id] = set()
        complex_roles = r.get_complex_roles()
        if len(complex_roles) > 0:
            for cpx_id in complex_roles:
                for role_id in complex_roles[cpx_id]:
                    rxn_roles[r.id].add(normalize_role(roles[role_id]["name"]))
                    # print(role_id, normalize_role(roles[role_id]['name']))
    return rxn_roles


def split_annotation(annotation) -> list:
    """Split a RAST function into its roles at "; ", " / " and " @".

    Each role is stripped of surrounding whitespace; empty roles are dropped,
    so an empty or missing function gives [].
    """
    if not annotation:
        return []
    roles = [role.strip() for role in re.split("; | / | @", annotation)]
    return [role for role in roles if role]


class RastClient:
    """Annotates proteins with RAST functions through the public SEED server.

    Pass the organism's name as ``scientific_name`` whenever it is known. RAST's
    similarity stage searches one protein database, which it picks by the first
    word of the name, normally the genus. Without a name, or when the server has no
    database for that word, the stage searches nothing and raises no error; the
    client then logs a warning, once per name. A different genus, or a word such as
    "uncultured", can open an unrelated database, so do not guess a name.
    """

    _warned = frozenset()

    def __init__(self):
        self.rpc_client = RPCClient(
            "https://tutorial.theseed.org/services/genome_annotation"
        )
        self.stages = [
            {"name": "annotate_proteins_kmer_v2", "kmer_v2_parameters": {}},
            # The next two stages see only the proteins still without a function, as
            # in the server's default workflow. With annotate_hypothetical_only they
            # would also rename proteins that kmer_v2 called hypothetical.
            {
                "name": "annotate_proteins_kmer_v1",
                "kmer_v1_parameters": {"annotate_null_only": 1},
                "failure_is_not_fatal": 1,
            },
            {
                "name": "annotate_proteins_similarity",
                "similarity_parameters": {"annotate_null_only": 1},
            },
        ]

    def annotate_genome(self, genome, split_terms=True, *, scientific_name=None):
        """Add RAST functions to the genome's features as "RAST" ontology terms.

        The organism's name is scientific_name, or genome.scientific_name if that
        is not given.
        """
        if scientific_name is None:
            scientific_name = getattr(genome, "scientific_name", None)
        p_features = []
        for f in genome.features:
            if f.seq and len(f.seq) > 0:
                p_features.append({"id": f.id, "protein_translation": f.seq})
        res = self.f(p_features, scientific_name=scientific_name)

        for o in res[0]["features"]:
            feature = genome.features.get_by_id(o["id"])
            if "function" in o:
                rast_function = o["function"]
                if split_terms:
                    functions = re.split("; | / | @", rast_function)
                    for function in functions:
                        feature.add_ontology_term("RAST", function)
                else:
                    feature.add_ontology_term("RAST", rast_function)

        return res[0]["analysis_events"]

    def annotate_genome_from_fasta(self, filepath, split="|", *, scientific_name=None):
        genome = MSGenome.from_fasta(filepath, split)
        res = self.annotate_genome(genome, scientific_name=scientific_name)

        return genome, res

    def annotate_protein_sequence(
        self, protein_id: str, protein_seq: str, *, scientific_name: str = None
    ):
        p_features = [{"id": protein_id, "protein_translation": protein_seq}]
        return self.f(p_features, scientific_name=scientific_name)

    def annotate_protein_sequences(
        self, protein_seqs: dict, *, scientific_name: str = None
    ):
        """Annotate {protein id: protein sequence} in one RAST call."""
        p_features = [
            {"id": protein_id, "protein_translation": protein_seq}
            for protein_id, protein_seq in protein_seqs.items()
        ]
        return self.f(p_features, scientific_name=scientific_name)

    def annotate_protein_batch(
        self,
        protein_seqs: dict,
        chunk_size: int = 5000,
        *,
        scientific_name: str = None,
    ):
        """Annotate {protein id: protein sequence}, sending chunk_size proteins per RAST call.

        Returns {protein id: RAST function}. A protein that RAST gives no function
        is left out, as is every protein of a call that returns an empty result.
        """
        if chunk_size < 1:
            raise ValueError(f"chunk_size must be at least 1, not {chunk_size}.")
        protein_annotations = {}
        proteins = list(protein_seqs.items())
        for start in range(0, len(proteins), chunk_size):
            chunk = dict(proteins[start : start + chunk_size])
            result = self.annotate_protein_sequences(
                chunk, scientific_name=scientific_name
            )
            if not result or "features" not in result[0]:
                logger.warning(
                    f"RAST returned no features for the {len(chunk)} proteins "
                    f"starting at {next(iter(chunk))}."
                )
                continue
            for feature in result[0]["features"]:
                if "function" in feature:
                    protein_annotations[feature["id"]] = feature["function"]
        return protein_annotations

    def f1(self, protein_id, protein_seq, *, scientific_name=None):
        p_features = [{"id": protein_id, "protein_translation": protein_seq}]
        return self.f(p_features, scientific_name=scientific_name)

    def f(self, p_features, *, scientific_name=None):
        genome = {"features": p_features}
        if scientific_name:
            # the server fails on a first word outside Latin-1
            genome["scientific_name"] = (
                str(scientific_name).encode("ascii", "replace").decode()
            )
        params = [genome, {"stages": self.stages}]
        result = self.rpc_client.call("GenomeAnnotation.run_pipeline", params)
        self._warn_about_skipped_stages(result, scientific_name)
        return result

    def _warn_about_skipped_stages(self, result, scientific_name):
        """Log the stages that the server skipped without raising an error.

        A kmer_v1 stage that starts and then fails is not reported by the server.
        """
        if not result:
            return
        events = result[0].get("analysis_events") or []
        tools = {event.get("tool_name") for event in events}
        requested = {stage["name"] for stage in self.stages}
        if (
            "annotate_proteins_kmer_v1" in requested
            and "KmerAnnotationByFigfam" not in tools
        ):
            self._warn_once(
                "kmer_v1", "RAST skipped its kmer_v1 stage; more proteins stay unnamed."
            )
        # the phage stage logs its event under the same tool_name
        if any(
            event.get("tool_name") == "annotate_proteins_similarity"
            and not event.get("parameters")
            for event in events
        ):
            self._warn_once(
                f"similarity {scientific_name}",
                "RAST's similarity stage searched nothing: "
                + (
                    f"the server has no database for {scientific_name!r}."
                    if scientific_name
                    else "no scientific_name was given (annotate_genome also reads "
                    "genome.scientific_name)."
                ),
            )

    def _warn_once(self, key, message):
        if key not in self._warned:
            self._warned = self._warned | {key}
            logger.warning(message)
