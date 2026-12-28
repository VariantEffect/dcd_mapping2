"""Test `dcd_mapping.resources` module."""

import copy
import json
import shutil
from pathlib import Path

import httpx
import pytest
import respx

from dcd_mapping import mavedb_data
from dcd_mapping.exceptions import ScoresetNotSupportedError
from dcd_mapping.mavedb_data import (
    convert_target_to_protein,
    get_scoreset_metadata,
    get_scoreset_records,
)
from dcd_mapping.schemas import (
    ScoresetMetadata,
    TargetGene,
    TargetSequenceType,
    TargetType,
)


@pytest.fixture
def resources_data_dir():
    """Temporarily store data resources"""
    path = Path(__file__).parent / "tmp"
    if path.exists():  # make sure it's empty
        shutil.rmtree(str(path.absolute()))
    else:
        path.mkdir()
    yield path
    shutil.rmtree(str(path.absolute()))  # clean up afterward


@pytest.fixture
def scoreset_metadata_response(fixture_data_dir: Path):
    """Provide response that client receives from MaveDB API"""
    with (fixture_data_dir / "scoreset_metadata_response.json").open() as f:
        return json.load(f)


def test_get_scoreset_metadata(
    resources_data_dir: Path, scoreset_metadata_response: dict
):
    urn = "urn:mavedb:00000093-a-1"
    with respx.mock:
        respx.get(f"https://api.mavedb.org/api/v1/score-sets/{urn}").mock(
            return_value=httpx.Response(200, json=scoreset_metadata_response[urn])
        )
        scoreset_metadata = get_scoreset_metadata(
            urn, dcd_mapping_dir=resources_data_dir
        )
        assert scoreset_metadata.urn == urn
        assert scoreset_metadata.target_genes
        assert (
            scoreset_metadata.target_genes[
                "BRCA1 translation start through RING domain"
            ].target_uniprot_ref.id
            == "uniprot:P38398"
        )
        assert (
            scoreset_metadata.target_genes[
                "BRCA1 translation start through RING domain"
            ].target_uniprot_ref.offset
            == 0
        )


def test_get_scoreset_metadata_multi_target_uniprot_refs(
    resources_data_dir: Path, scoreset_metadata_response: dict
):
    """Each target in a multi-target score set keeps its own UniProt reference."""
    urn = "urn:mavedb:00000093-a-1"
    response = copy.deepcopy(scoreset_metadata_response[urn])
    first = response["targetGenes"][0]
    first["targetSequence"]["label"] = "first"
    second = copy.deepcopy(first)
    second["targetSequence"]["label"] = "second"
    for ext_id in second["externalIdentifiers"]:
        if ext_id["identifier"]["dbName"] == "UniProt":
            ext_id["identifier"]["identifier"] = "P15056"
            ext_id["offset"] = 5
    response["targetGenes"].append(second)

    with respx.mock:
        respx.get(f"https://api.mavedb.org/api/v1/score-sets/{urn}").mock(
            return_value=httpx.Response(200, json=response)
        )
        scoreset_metadata = get_scoreset_metadata(
            urn, dcd_mapping_dir=resources_data_dir
        )

    first_ref = scoreset_metadata.target_genes["first"].target_uniprot_ref
    second_ref = scoreset_metadata.target_genes["second"].target_uniprot_ref
    assert (first_ref.id, first_ref.offset) == ("uniprot:P38398", 0)
    assert (second_ref.id, second_ref.offset) == ("uniprot:P15056", 5)


def test_get_scoreset_records(
    resources_data_dir: Path, fixture_data_dir: Path, scoreset_metadata_response: dict
):
    urn = "urn:mavedb:00000093-a-1"
    with (fixture_data_dir / f"{urn}_scores.csv").open() as f:
        scores_csv_text = f.read()
    with respx.mock:
        respx.get(f"https://api.mavedb.org/api/v1/score-sets/{urn}").mock(
            return_value=httpx.Response(200, json=scoreset_metadata_response[urn])
        )
        scoreset_metadata = get_scoreset_metadata(
            urn, dcd_mapping_dir=resources_data_dir
        )
        respx.get(f"https://api.mavedb.org/api/v1/score-sets/{urn}/scores").mock(
            return_value=httpx.Response(200, text=scores_csv_text)
        )
        scoreset_records = get_scoreset_records(
            scoreset_metadata, dcd_mapping_dir=resources_data_dir
        )
        assert (
            len(scoreset_records["BRCA1 translation start through RING domain"]) == 853
        )


@pytest.fixture
def stored_scores(resources_data_dir: Path):
    """Store a scores CSV of the given length, so it's read instead of downloaded"""
    metadata = ScoresetMetadata(
        urn="urn:mavedb:00000001-a-1", target_genes={"t": _dna_target("t")}
    )

    def _store(n_variants: int) -> ScoresetMetadata:
        rows = [
            f"{metadata.urn}#{i},c.{i}A>G,NA,NA,1" for i in range(1, n_variants + 1)
        ]
        (resources_data_dir / f"{metadata.urn}_scores.csv").write_text(
            "\n".join(["accession,hgvs_nt,hgvs_splice,hgvs_pro,score", *rows])
        )
        return metadata

    return _store


def test_a_score_set_over_the_size_limit_is_not_supported(
    resources_data_dir: Path, stored_scores, monkeypatch
):
    monkeypatch.setattr(mavedb_data, "MAX_SCORE_SET_VARIANTS", 1000)
    metadata = stored_scores(1001)

    with pytest.raises(ScoresetNotSupportedError, match="more than 1,000 variants"):
        get_scoreset_records(metadata, dcd_mapping_dir=resources_data_dir)


def test_a_score_set_at_the_size_limit_is_loaded(
    resources_data_dir: Path, stored_scores, monkeypatch
):
    monkeypatch.setattr(mavedb_data, "MAX_SCORE_SET_VARIANTS", 1000)
    metadata = stored_scores(1000)

    records = get_scoreset_records(metadata, dcd_mapping_dir=resources_data_dir)

    assert len(records["t"]) == 1000


def _dna_target(
    name: str, category: TargetType = TargetType.PROTEIN_CODING
) -> TargetGene:
    return TargetGene(
        target_gene_name=name,
        target_gene_category=category,
        target_sequence="ATGGCCAAATAA",
        target_sequence_type=TargetSequenceType.DNA,
    )


def test_convert_target_to_protein_translates_a_coding_dna_target():
    target = _dna_target("ABLIM2")

    convert_target_to_protein("urn:mavedb:00000639-0-1", "ABLIM2", target)

    assert target.target_sequence_type == TargetSequenceType.PROTEIN
    assert target.target_sequence == "MAK"


def test_convert_target_to_protein_leaves_a_noncoding_target_alone():
    target = _dna_target("HBB promoter", TargetType.REGULATORY)

    convert_target_to_protein("urn:mavedb:00000018-a-1", "HBB promoter", target)

    assert target.target_sequence_type == TargetSequenceType.DNA
    assert target.target_sequence == "ATGGCCAAATAA"
