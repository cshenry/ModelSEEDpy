# -*- coding: utf-8 -*-
### test examples for the rast_client.py file

import logging

import pytest

from modelseedpy.core.msgenome import MSFeature, MSGenome
from modelseedpy.core.rast_client import RastClient, split_annotation


def test_somefunction():

    pass


def _stub_client(results):
    """A RastClient whose RPC call returns the given results in turn, recording each request."""
    client = RastClient.__new__(RastClient)  # no RPC connection needed
    client.sent = []
    results = iter(results)

    def f(p_features, *, scientific_name=None):
        client.sent.append(p_features)
        return next(results)

    client.f = f
    return client


def _rast_result(*features):
    return [{"features": list(features), "analysis_events": []}]


def test_annotate_protein_batch_chunks():
    """
    chunk_size proteins go to each RAST call, and the functions are merged
    """
    proteins = {"p1": "MA", "p2": "MB", "p3": "MC", "p4": "MD", "p5": "ME"}
    client = _stub_client(
        [
            _rast_result(
                {"id": "p1", "function": "Role A"}, {"id": "p2", "function": "Role B"}
            ),
            _rast_result({"id": "p3", "function": "Role C"}, {"id": "p4"}),
            _rast_result({"id": "p5", "function": "Role D / Role E"}),
        ]
    )
    annotations = client.annotate_protein_batch(proteins, chunk_size=2)
    assert annotations == {
        "p1": "Role A",
        "p2": "Role B",
        "p3": "Role C",
        "p5": "Role D / Role E",
    }
    assert client.sent == [
        [
            {"id": "p1", "protein_translation": "MA"},
            {"id": "p2", "protein_translation": "MB"},
        ],
        [
            {"id": "p3", "protein_translation": "MC"},
            {"id": "p4", "protein_translation": "MD"},
        ],
        [{"id": "p5", "protein_translation": "ME"}],
    ]


def test_annotate_protein_batch_one_call_by_default():
    client = _stub_client([_rast_result({"id": "p1", "function": "Role A"})])
    assert client.annotate_protein_batch({"p1": "MA", "p2": "MB"}) == {"p1": "Role A"}
    assert len(client.sent) == 1


def test_annotate_protein_batch_empty_result(caplog):
    """
    a call that returns an empty result adds nothing, and the other calls still count
    """
    client = _stub_client([None, _rast_result({"id": "p2", "function": "Role B"})])
    with caplog.at_level(logging.WARNING, logger="modelseedpy.core.rast_client"):
        annotations = client.annotate_protein_batch(
            {"p1": "MA", "p2": "MB"}, chunk_size=1
        )
    assert annotations == {"p2": "Role B"}
    assert "starting at p1" in caplog.text


def test_annotate_protein_batch_no_proteins():
    client = _stub_client([])
    assert client.annotate_protein_batch({}) == {}
    assert client.sent == []


@pytest.mark.parametrize("chunk_size", [0, -1])
def test_annotate_protein_batch_rejects_chunk_size(chunk_size):
    client = _stub_client([])
    with pytest.raises(ValueError):
        client.annotate_protein_batch({"p1": "MA"}, chunk_size=chunk_size)
    assert client.sent == []


@pytest.mark.parametrize(
    "annotation, roles",
    [
        (None, []),
        ("", []),
        ("Role A", ["Role A"]),
        ("Role A; Role B", ["Role A", "Role B"]),
        ("Role A / Role B", ["Role A", "Role B"]),
        ("Role A @ Role B", ["Role A", "Role B"]),
        ("Role A; Role B / Role C @ Role D", ["Role A", "Role B", "Role C", "Role D"]),
    ],
)
def test_split_annotation(annotation, roles):
    assert split_annotation(annotation) == roles


class _RecordingServer:
    """Stands in for RPCClient: records each request and names every protein.

    Like the server, it logs one event per stage, and the similarity event lists the
    database that the first word of the name opened (none for an unknown word).
    """

    def __init__(self, kmer_v1_works=True):
        self.calls = []
        self.kmer_v1_works = kmer_v1_works

    def call(self, method, params):
        self.calls.append((method, params))
        genus = params[0].get("scientific_name", "").split(" ")[0]
        databases = [[genus, f"NR/{genus}.fasta.nr"]] if genus == "Escherichia" else []
        events = [{"tool_name": "kmer_search", "parameters": ["-a"]}]
        if self.kmer_v1_works:
            events.append({"tool_name": "KmerAnnotationByFigfam"})
        events.append(
            {"tool_name": "annotate_proteins_similarity", "parameters": databases}
        )
        features = [{"id": f["id"], "function": "Role"} for f in params[0]["features"]]
        return [{"features": features, "analysis_events": events}]

    def names_sent(self):
        return [params[0].get("scientific_name") for _, params in self.calls]


def _recording_client(**server_options):
    client = RastClient()
    client.rpc_client = _RecordingServer(**server_options)
    return client


def _genome(scientific_name=None):
    genome = MSGenome()
    genome.add_features([MSFeature("p1", "MA"), MSFeature("p2", "MB")])
    genome.scientific_name = scientific_name
    return genome


NAME = "Escherichia coli"


@pytest.mark.parametrize(
    "annotate",
    [
        lambda c: c.annotate_genome(_genome(), scientific_name=NAME),
        lambda c: c.annotate_protein_sequence("p1", "MA", scientific_name=NAME),
        lambda c: c.annotate_protein_sequences({"p1": "MA"}, scientific_name=NAME),
        lambda c: c.annotate_protein_batch({"p1": "MA"}, scientific_name=NAME),
        lambda c: c.f1("p1", "MA", scientific_name=NAME),
    ],
)
def test_scientific_name_is_sent(annotate):
    client = _recording_client()
    annotate(client)
    assert client.rpc_client.names_sent() == [NAME]


def test_scientific_name_is_sent_with_every_chunk():
    client = _recording_client()
    proteins = {"p1": "MA", "p2": "MB", "p3": "MC"}
    client.annotate_protein_batch(proteins, chunk_size=2, scientific_name=NAME)
    assert client.rpc_client.names_sent() == [NAME, NAME]


def test_scientific_name_is_keyword_only():
    """
    a number passed as a second argument is not taken for a name
    """
    client = _recording_client()
    with pytest.raises(TypeError):
        client.annotate_protein_sequences({"p1": "MA"}, 5000)
    assert client.rpc_client.calls == []


def test_annotate_genome_uses_the_genomes_own_name():
    client = _recording_client()
    genome = _genome(NAME)
    client.annotate_genome(genome)
    client.annotate_genome(genome, scientific_name="Bacillus subtilis")
    assert client.rpc_client.names_sent() == [NAME, "Bacillus subtilis"]


def test_annotate_genome_from_fasta_sends_the_name(tmp_path):
    fasta = tmp_path / "proteins.faa"
    fasta.write_text(">p1\nMA\n>p2\nMB\n")
    client = _recording_client()
    genome, _ = client.annotate_genome_from_fasta(str(fasta), scientific_name=NAME)
    assert client.rpc_client.names_sent() == [NAME]
    assert genome.features.get_by_id("p2").ontology_terms == {"RAST": ["Role"]}


def test_a_missing_name_is_left_out_of_the_request():
    client = _recording_client()
    client.annotate_genome(_genome())
    assert "scientific_name" not in client.rpc_client.calls[0][1][0]


def test_the_name_is_sent_as_ascii():
    """
    the server fails on a first word outside Latin-1
    """
    client = _recording_client()
    client.annotate_genome(_genome("\u0160koda sp."))
    assert client.rpc_client.names_sent() == ["?koda sp."]


@pytest.mark.parametrize("result", [None, [], [{"analysis_events": None}]])
def test_a_result_without_events_is_returned(result):
    client = _recording_client()
    client.rpc_client.call = lambda method, params: result
    assert client.f([{"id": "p1", "protein_translation": "MA"}]) == result
    assert client.annotate_protein_batch({"p1": "MA"}) == {}


def test_warns_about_the_similarity_stage_when_phage_ran_too(caplog):
    """
    the phage stage logs its event under the same tool_name
    """
    client = _recording_client()
    server_call = client.rpc_client.call

    def call(method, params):
        result = server_call(method, params)
        result[0]["analysis_events"].append(
            {"tool_name": "annotate_proteins_similarity", "parameters": [["all", "x"]]}
        )
        return result

    client.rpc_client.call = call
    with caplog.at_level(logging.WARNING, logger="modelseedpy.core.rast_client"):
        client.annotate_genome(_genome("UBA1234 sp."))
    assert "no database for 'UBA1234 sp.'" in caplog.text


def test_warns_once_per_name_when_no_database_was_searched(caplog):
    client = _recording_client()
    with caplog.at_level(logging.WARNING, logger="modelseedpy.core.rast_client"):
        client.annotate_protein_batch({"p1": "MA", "p2": "MB"}, chunk_size=1)
        client.annotate_genome(_genome())
        client.annotate_genome(_genome("UBA1234 sp."))
        client.annotate_genome(_genome("UBA1234 sp."))
    assert [record.getMessage() for record in caplog.records] == [
        "RAST's similarity stage searched nothing: no scientific_name was given "
        "(annotate_genome also reads genome.scientific_name).",
        "RAST's similarity stage searched nothing: "
        "the server has no database for 'UBA1234 sp.'.",
    ]


def test_warns_when_the_server_skipped_kmer_v1(caplog):
    client = _recording_client(kmer_v1_works=False)
    with caplog.at_level(logging.WARNING, logger="modelseedpy.core.rast_client"):
        client.annotate_genome(_genome(NAME))
    assert "kmer_v1" in caplog.text


def test_no_warning_when_every_stage_ran(caplog):
    client = _recording_client()
    with caplog.at_level(logging.WARNING, logger="modelseedpy.core.rast_client"):
        client.annotate_genome(_genome(NAME))
    assert caplog.text == ""


def test_no_kmer_v1_warning_when_it_was_not_requested(caplog):
    client = _recording_client(kmer_v1_works=False)
    client.stages = [s for s in client.stages if "kmer_v1" not in s["name"]]
    with caplog.at_level(logging.WARNING, logger="modelseedpy.core.rast_client"):
        client.annotate_genome(_genome(NAME))
    assert caplog.text == ""


def test_stages():
    """
    after kmer_v2, the other stages see only the proteins without a function
    """
    client = _recording_client()
    client.annotate_protein_sequence("p1", "MA")
    assert client.rpc_client.calls[0][1][1]["stages"] == [
        {"name": "annotate_proteins_kmer_v2", "kmer_v2_parameters": {}},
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
