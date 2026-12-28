"""Tests for how the map route reports failures. No BLAT or UTA is needed."""

import subprocess
from types import SimpleNamespace
from unittest.mock import Mock

import pytest
from fastapi import FastAPI
from fastapi.testclient import TestClient

from api.routers import map as map_router
from dcd_mapping import align
from dcd_mapping.exceptions import BlatNotFoundError
from dcd_mapping.schemas import ScoresetMetadata, TargetGene

URN = "urn:mavedb:00000001-a-1"
SEQUENCES = {
    "dna": "ATGGCAGCAGCAGCAGCAGCAGCAGCAGCA",
    "protein": "MAAAAAAAAA",
}


@pytest.fixture
def client():
    app = FastAPI()
    app.include_router(map_router.router)
    return TestClient(app, raise_server_exceptions=False)


@pytest.fixture
def score_set(monkeypatch):
    """Serve a one-target score set to the route instead of fetching it from MaveDB."""

    def _use(sequence_type):
        metadata = ScoresetMetadata(
            urn=URN,
            target_genes={
                "t": TargetGene(
                    target_gene_name="t",
                    target_gene_category="protein_coding",
                    target_sequence=SEQUENCES[sequence_type],
                    target_sequence_type=sequence_type,
                )
            },
        )
        for module in ("dcd_mapping.mavedb_data", "api.routers.map"):
            monkeypatch.setattr(f"{module}.get_scoreset_metadata", lambda *_: metadata)
            monkeypatch.setattr(
                f"{module}.get_scoreset_records", lambda *_: {"t": ["row"]}
            )
        monkeypatch.setattr(
            map_router, "get_raw_scoreset_metadata", lambda *_: {"urn": URN}
        )

    return _use


@pytest.fixture
def blat_exits(monkeypatch, tmp_path):
    """Make every BLAT run exit with the given code; returns the mock for call counts."""
    monkeypatch.setattr(align, "get_ref_genome_file", lambda *_, **__: tmp_path / "g")

    def _use(returncode, stdout=b""):
        run = Mock(
            return_value=subprocess.CompletedProcess([], returncode, stdout, b"")
        )
        monkeypatch.setattr(align.subprocess, "run", run)
        monkeypatch.setattr(align, "_get_blat_version", lambda _: "test")
        return run

    return _use


@pytest.fixture
def protein_stage(monkeypatch, score_set):
    """Let the route reach the protein-to-protein alignment inside ``vrs_map``."""
    score_set("protein")

    async def _select_transcripts(*_args: object):
        return {"t": None}

    def _vrs_map(**_kwargs: object):
        align.align_target_to_protein(
            SEQUENCES["protein"], SEQUENCES["protein"], silent=True
        )

    monkeypatch.setattr(
        map_router, "build_alignment_result", lambda *_: {"t": SimpleNamespace()}
    )
    monkeypatch.setattr(map_router, "select_transcripts", _select_transcripts)
    monkeypatch.setattr(map_router, "vrs_map", _vrs_map)


def test_protein_stage_alignment_failure_is_reported_as_a_mapping_error(
    client, protein_stage, blat_exits
):
    blat_exits(0)
    response = client.post(f"/api/v1/map/{URN}")
    assert response.status_code == 200
    assert "Unable to run successful BLAT" in response.json()["error_message"]


def test_protein_stage_blat_killed_returns_500(client, protein_stage, blat_exits):
    blat_exits(-9)
    response = client.post(f"/api/v1/map/{URN}")
    assert response.status_code == 500
    assert "SIGKILL" in response.json()["detail"]


def test_protein_stage_missing_blat_returns_500(client, protein_stage, monkeypatch):
    monkeypatch.setattr(align, "_run_blat", Mock(side_effect=BlatNotFoundError))
    response = client.post(f"/api/v1/map/{URN}")
    assert response.status_code == 500
    assert "BLAT command appears missing" in response.json()["detail"]


@pytest.mark.parametrize("sequence_type", ["dna", "protein"])
def test_genome_stage_blat_killed_returns_500(
    client, score_set, blat_exits, sequence_type
):
    score_set(sequence_type)
    run = blat_exits(-9)
    response = client.post(f"/api/v1/map/{URN}")
    assert response.status_code == 500
    assert "SIGKILL" in response.json()["detail"]
    assert "/tmp" not in response.json()["detail"]  # noqa: S108
    # A killed nucleotide run isn't retried at the protein level.
    assert run.call_count == 1


def test_genome_stage_blat_error_is_still_a_mapping_error(
    client, score_set, blat_exits
):
    score_set("protein")
    blat_exits(1)
    response = client.post(f"/api/v1/map/{URN}")
    assert response.status_code == 200
    assert "returned error code 1" in response.json()["error_message"]
