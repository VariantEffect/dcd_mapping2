"""Tests for retrying failed UTA connections and queries. No UTA server is needed."""

from types import SimpleNamespace
from unittest.mock import AsyncMock

import asyncpg
import pytest
from fastapi import FastAPI
from fastapi.testclient import TestClient

from api.routers import map as map_router
from dcd_mapping import lookup
from dcd_mapping.exceptions import DataLookupError

TRANSCRIPT_ROWS = [{"tx_ac": "NM_007294.3", "hgnc": "BRCA1"}]
PROTEIN_ROWS = [{"pro_ac": "NP_009225.1"}]

DROPPED = asyncpg.ConnectionDoesNotExistError(
    "connection was closed in the middle of operation"
)
CONNECT_ERRORS = [
    pytest.param(TimeoutError(), id="handshake-timeout"),
    pytest.param(ConnectionRefusedError(111, "Connect call failed"), id="refused"),
    pytest.param(ConnectionResetError(104, "Connection reset by peer"), id="reset"),
]
QUERY_CONNECTION_ERRORS = [
    pytest.param(DROPPED, id="dropped"),
    pytest.param(
        asyncpg.InterfaceError("cannot perform operation: connection is closed"),
        id="closed",
    ),
    pytest.param(ConnectionResetError(104, "Connection reset by peer"), id="reset"),
]


class _FakePool:
    """Stand-in for an asyncpg pool that raises scripted errors, one per attempt."""

    def __init__(self, acquire=(), fetch=(), rows=()):
        self.acquire_errors = list(acquire)
        self.fetch_errors = list(fetch)
        self.rows = rows
        self.acquires = 0
        self.fetches = 0
        self.expirations = 0
        self.terminations = 0

    def acquire(self):
        return self

    async def __aenter__(self):
        self.acquires += 1
        if self.acquire_errors:
            raise self.acquire_errors.pop(0)
        return SimpleNamespace(fetch=self._fetch, terminate=self._terminate)

    async def __aexit__(self, *exc_info: object):
        return False

    async def _fetch(self, _query):
        self.fetches += 1
        if self.fetch_errors:
            raise self.fetch_errors.pop(0)
        return self.rows

    def _terminate(self):
        self.terminations += 1

    async def expire_connections(self):
        self.expirations += 1


@pytest.fixture
def sleeps(monkeypatch):
    """Skip the backoff and record it."""
    sleep = AsyncMock()
    monkeypatch.setattr(lookup.asyncio, "sleep", sleep)
    return sleep


@pytest.fixture
def use_pool(monkeypatch, sleeps):
    """Serve UTA queries from the given fake pool."""

    def _use(pool, create_errors=()):
        outcomes = [*create_errors, pool]
        create_pool = AsyncMock(side_effect=outcomes)
        monkeypatch.setattr("asyncpg.create_pool", create_pool)
        uta = lookup._TimeoutUtaDatabase(db_url="postgresql://u:p@uta.test:5432/uta/s")
        monkeypatch.setattr(
            lookup, "CoolSeqToolBuilder", lambda: SimpleNamespace(uta_db=uta)
        )
        return create_pool

    return _use


async def _get_transcripts():
    return await lookup.get_transcripts("NC_000017.11", 43044295, 43125364)


@pytest.mark.asyncio
async def test_idle_connections_outlive_the_gaps_in_a_mapping_run(use_pool):
    create_pool = use_pool(_FakePool(rows=TRANSCRIPT_ROWS))
    await _get_transcripts()
    await _get_transcripts()
    create_pool.assert_awaited_once()
    assert create_pool.await_args.kwargs["max_inactive_connection_lifetime"] == 300


@pytest.mark.asyncio
@pytest.mark.parametrize("error", CONNECT_ERRORS)
async def test_get_transcripts_retries_failed_connection(use_pool, sleeps, error):
    pool = _FakePool(acquire=[error], rows=TRANSCRIPT_ROWS)
    use_pool(pool)
    assert await _get_transcripts() == [("NM_007294.3", "BRCA1")]
    assert pool.acquires == 2
    sleeps.assert_awaited_once()


@pytest.mark.asyncio
@pytest.mark.parametrize("error", QUERY_CONNECTION_ERRORS)
async def test_get_transcripts_retries_dropped_connection(use_pool, error):
    pool = _FakePool(fetch=[error], rows=TRANSCRIPT_ROWS)
    use_pool(pool)
    assert await _get_transcripts() == [("NM_007294.3", "BRCA1")]
    # The other pooled connections are as stale as the one that failed.
    assert pool.expirations == 1


@pytest.mark.asyncio
@pytest.mark.parametrize("error", CONNECT_ERRORS)
async def test_get_transcripts_retries_failed_pool_creation(use_pool, error):
    create_pool = use_pool(_FakePool(rows=TRANSCRIPT_ROWS), create_errors=[error])
    assert await _get_transcripts() == [("NM_007294.3", "BRCA1")]
    assert create_pool.await_count == 2


@pytest.mark.asyncio
async def test_get_protein_accession_retries_dropped_connection(use_pool):
    pool = _FakePool(
        acquire=[TimeoutError()],
        fetch=[DROPPED],
        rows=PROTEIN_ROWS,
    )
    use_pool(pool)
    assert await lookup.get_protein_accession("NM_007294.3") == "NP_009225.1"
    assert pool.acquires == 3


@pytest.mark.asyncio
async def test_persistent_connection_failure_raises_after_backing_off(use_pool, sleeps):
    pool = _FakePool(acquire=[TimeoutError() for _ in range(10)])
    use_pool(pool)
    with pytest.raises(DataLookupError) as exc_info:
        await _get_transcripts()
    assert isinstance(exc_info.value.__cause__, TimeoutError)
    assert pool.acquires == 3
    first, second = (call.args[0] for call in sleeps.await_args_list)
    assert 0 < first < second


@pytest.mark.asyncio
async def test_query_timeout_is_retried_once(use_pool):
    pool = _FakePool(fetch=[TimeoutError()], rows=TRANSCRIPT_ROWS)
    use_pool(pool)
    assert await _get_transcripts() == [("NM_007294.3", "BRCA1")]
    assert pool.terminations == 1


@pytest.mark.asyncio
async def test_second_query_timeout_raises(use_pool):
    pool = _FakePool(fetch=[TimeoutError(), TimeoutError()], rows=TRANSCRIPT_ROWS)
    use_pool(pool)
    with pytest.raises(DataLookupError):
        await _get_transcripts()
    assert pool.fetches == 2


@pytest.mark.asyncio
async def test_sql_error_is_not_retried(use_pool, sleeps):
    pool = _FakePool(fetch=[asyncpg.UndefinedTableError("no such table")])
    use_pool(pool)
    with pytest.raises(DataLookupError):
        await _get_transcripts()
    assert pool.fetches == 1
    sleeps.assert_not_awaited()


def test_map_route_returns_500_when_uta_stays_unavailable(use_pool, monkeypatch):
    use_pool(_FakePool(acquire=[TimeoutError() for _ in range(10)]))
    metadata = SimpleNamespace(urn="urn:mavedb:00000001-a-1", target_genes={})
    for module in ("dcd_mapping.mavedb_data", "api.routers.map"):
        monkeypatch.setattr(f"{module}.get_scoreset_metadata", lambda *_: metadata)
        monkeypatch.setattr(
            f"{module}.get_scoreset_records", lambda *_: {"BRCA1": ["row"]}
        )
    monkeypatch.setattr(map_router, "get_raw_scoreset_metadata", lambda *_: {})
    monkeypatch.setattr(map_router, "build_alignment_result", lambda *_: {})

    async def _select_transcripts(*_args: object):
        return await _get_transcripts()

    monkeypatch.setattr(map_router, "select_transcripts", _select_transcripts)

    app = FastAPI()
    app.include_router(map_router.router)
    response = TestClient(app).post("/api/v1/map/urn:mavedb:00000001-a-1")
    assert response.status_code == 500
