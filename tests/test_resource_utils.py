"""Tests for dcd_mapping.resource_utils"""

from contextlib import ExitStack
from unittest import mock

import httpx
import pytest
import respx

from dcd_mapping import resource_utils
from dcd_mapping.resource_utils import http_download, request_with_backoff


class _DummyResponse:
    def __init__(self, status_code=200, headers=None):
        self.status_code = status_code
        self.headers = headers or {}

    def raise_for_status(self):
        if not (200 <= self.status_code < 300):
            request = httpx.Request("GET", "http://example.com")
            response = httpx.Response(self.status_code, request=request)
            msg = f"HTTP {self.status_code} Error"
            raise httpx.HTTPStatusError(msg, request=request, response=response)


def _sequence_side_effect(values):
    """Turn a list of values/exceptions into a side_effect callable."""
    it = iter(values)

    def _next(*args, **kwargs):  # noqa: ANN002
        v = next(it)
        if isinstance(v, BaseException):
            raise v
        return v

    return _next


def test_success_200_returns_response():
    dummy = _DummyResponse(200)
    with mock.patch(
        "dcd_mapping.resource_utils.httpx.get", return_value=dummy
    ) as get_mock:
        resp = request_with_backoff("http://example.com/resource")
        assert resp is dummy
        get_mock.assert_called_once()


def test_timeout_then_success_retries_with_backoff():
    first_exc = httpx.TimeoutException("timeout")
    second_resp = _DummyResponse(200)
    with ExitStack() as stack:
        get_mock = stack.enter_context(
            mock.patch(
                "dcd_mapping.resource_utils.httpx.get",
                side_effect=_sequence_side_effect([first_exc, second_resp]),
            )
        )
        sleep_mock = stack.enter_context(
            mock.patch("dcd_mapping.resource_utils.time.sleep")
        )
        resp = request_with_backoff("http://example.com/resource", backoff_factor=0.5)
        assert resp is second_resp
        assert get_mock.call_count == 2
        # first backoff attempt uses factor * (2**0) == 0.5
        sleep_mock.assert_called_once_with(0.5)


def test_connection_error_until_max_raises():
    seq = [httpx.ConnectError("conn err")] * 5
    with ExitStack() as stack:
        stack.enter_context(
            mock.patch(
                "dcd_mapping.resource_utils.httpx.get",
                side_effect=_sequence_side_effect(seq),
            )
        )
        sleep_mock = stack.enter_context(
            mock.patch("dcd_mapping.resource_utils.time.sleep")
        )
        with pytest.raises(httpx.ConnectError):
            request_with_backoff(
                "http://example.com/resource", max_retries=5, backoff_factor=0.1
            )
        # should have slept 4 times (no sleep on final raise)
        assert sleep_mock.call_count == 4
        # verify exponential values: 0.1, 0.2, 0.4, 0.8
        assert [c.args[0] for c in sleep_mock.mock_calls] == [0.1, 0.2, 0.4, 0.8]


def test_5xx_then_success_retries():
    seq = [_DummyResponse(503), _DummyResponse(200)]
    with ExitStack() as stack:
        get_mock = stack.enter_context(
            mock.patch(
                "dcd_mapping.resource_utils.httpx.get",
                side_effect=_sequence_side_effect(seq),
            )
        )
        sleep_mock = stack.enter_context(
            mock.patch("dcd_mapping.resource_utils.time.sleep")
        )
        resp = request_with_backoff("http://example.com/resource", backoff_factor=0.25)
        assert resp.status_code == 200
        assert get_mock.call_count == 2
        sleep_mock.assert_called_once_with(0.25)  # first attempt sleep


def test_5xx_until_max_raises_http_error():
    seq = [_DummyResponse(500), _DummyResponse(500), _DummyResponse(500)]
    with ExitStack() as stack:
        stack.enter_context(
            mock.patch(
                "dcd_mapping.resource_utils.httpx.get",
                side_effect=_sequence_side_effect(seq),
            )
        )
        sleep_mock = stack.enter_context(
            mock.patch("dcd_mapping.resource_utils.time.sleep")
        )
        with pytest.raises(httpx.HTTPStatusError):
            request_with_backoff(
                "http://example.com/resource", max_retries=3, backoff_factor=0.1
            )
        # slept for first two attempts, then raised on third
        assert [c.args[0] for c in sleep_mock.mock_calls] == [0.1, 0.2]


def test_429_with_retry_after_header_respected():
    resp1 = _DummyResponse(429, headers={"Retry-After": "1.7"})
    resp2 = _DummyResponse(200)
    with ExitStack() as stack:
        get_mock = stack.enter_context(
            mock.patch(
                "dcd_mapping.resource_utils.httpx.get",
                side_effect=_sequence_side_effect([resp1, resp2]),
            )
        )
        sleep_mock = stack.enter_context(
            mock.patch("dcd_mapping.resource_utils.time.sleep")
        )
        resp = request_with_backoff("http://example.com/resource", backoff_factor=0.9)
        assert resp.status_code == 200
        assert get_mock.call_count == 2
        sleep_mock.assert_called_once_with(1.7)


def test_429_with_bad_retry_after_falls_back_to_backoff():
    resp1 = _DummyResponse(429, headers={"Retry-After": "not-a-number"})
    resp2 = _DummyResponse(200)
    with ExitStack() as stack:
        stack.enter_context(
            mock.patch(
                "dcd_mapping.resource_utils.httpx.get",
                side_effect=_sequence_side_effect([resp1, resp2]),
            )
        )
        sleep_mock = stack.enter_context(
            mock.patch("dcd_mapping.resource_utils.time.sleep")
        )
        resp = request_with_backoff("http://example.com/resource", backoff_factor=0.3)
        assert resp.status_code == 200
        sleep_mock.assert_called_once_with(0.3)  # backoff_factor * (2**0)


def test_non_retryable_4xx_raises_immediately():
    resp = _DummyResponse(404)
    with ExitStack() as stack:
        stack.enter_context(
            mock.patch("dcd_mapping.resource_utils.httpx.get", return_value=resp)
        )
        sleep_mock = stack.enter_context(
            mock.patch("dcd_mapping.resource_utils.time.sleep")
        )
        with pytest.raises(httpx.HTTPStatusError):
            request_with_backoff("http://example.com/resource")
        # no sleeps for non-retryable errors
        sleep_mock.assert_not_called()


def test_exhausted_retries_without_response_raises_request_exception():
    # The only way to trigger the terminal state in the function is to not even
    # attempt a request (max_retries=0)
    with (
        mock.patch(
            "dcd_mapping.resource_utils.httpx.get", return_value=_DummyResponse(500)
        ),
        mock.patch("dcd_mapping.resource_utils.time.sleep"),
        pytest.raises(
            Exception  # noqa: PT011
        ) as exc,
    ):
        request_with_backoff("http://example.com/resource", max_retries=0)
    assert "Failed to fetch" in str(exc.value)


def test_kwargs_are_passed_through_to_requests_get():
    dummy = _DummyResponse(200)
    with mock.patch(
        "dcd_mapping.resource_utils.httpx.get", return_value=dummy
    ) as get_mock:
        request_with_backoff(
            "http://example.com/resource", headers={"X-Test": "1"}, params={"q": "x"}
        )
        called_kwargs = get_mock.call_args.kwargs
        assert called_kwargs["headers"] == {"X-Test": "1"}
        assert called_kwargs["params"] == {"q": "x"}
        assert called_kwargs["timeout"] == 60


API_KEY = {"X-API-key": "test-key"}


@pytest.fixture
def _mavedb_credentials(monkeypatch):
    monkeypatch.setattr(resource_utils, "MAVEDB_API_KEY", "test-key")
    monkeypatch.setattr(resource_utils, "MAVEDB_BASE_URL", "https://api.mavedb.test")


@pytest.mark.usefixtures("_mavedb_credentials")
def test_download_follows_redirect_without_sending_the_api_key(tmp_path):
    with respx.mock:
        first = respx.get("https://github.test/scores.zip").respond(
            302, headers={"Location": "https://objects.test/scores.zip"}
        )
        second = respx.get("https://objects.test/scores.zip").respond(content=b"data")
        out = http_download("https://github.test/scores.zip", tmp_path / "scores.zip")
    assert out.read_bytes() == b"data"
    for route in (first, second):
        assert "X-API-key" not in route.calls.last.request.headers


@pytest.mark.usefixtures("_mavedb_credentials")
def test_download_from_mavedb_sends_the_api_key(tmp_path):
    with respx.mock:
        route = respx.get("https://api.mavedb.test/scores", headers=API_KEY).respond(
            content=b"data"
        )
        http_download("https://api.mavedb.test/scores", tmp_path / "scores")
    assert route.called


@pytest.mark.usefixtures("_mavedb_credentials")
@pytest.mark.parametrize(
    "target",
    [
        "https://bucket.test/scores",
        "https://api.mavedb.test.evil.test/scores",
        "http://api.mavedb.test/scores",
    ],
)
def test_redirect_away_from_mavedb_drops_the_api_key(tmp_path, target):
    with respx.mock:
        respx.get("https://api.mavedb.test/scores", headers=API_KEY).respond(
            302, headers={"Location": target}
        )
        redirected = respx.get(target).respond(content=b"data")
        http_download("https://api.mavedb.test/scores", tmp_path / "scores")
    assert "X-API-key" not in redirected.calls.last.request.headers


@pytest.mark.usefixtures("_mavedb_credentials")
def test_redirect_within_mavedb_keeps_the_api_key(tmp_path):
    with respx.mock:
        respx.get("https://api.mavedb.test/scores").respond(
            307, headers={"Location": "/scores/"}
        )
        redirected = respx.get("https://api.mavedb.test/scores/").respond(
            content=b"data"
        )
        http_download("https://api.mavedb.test/scores", tmp_path / "scores")
    assert redirected.calls.last.request.headers["X-API-key"] == "test-key"
