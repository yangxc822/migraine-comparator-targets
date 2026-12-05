from __future__ import annotations

import gzip
import json
import math
import subprocess
import time
import urllib.error
import urllib.request
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
CACHE = DATA / "cache"
TABLES = ROOT / "tables"
FIGURES = ROOT / "figures"

USER_AGENT = "Migraine-specificity research; academic secondary analysis"
CURL = r"C:\Windows\System32\curl.exe"


def fetch_bytes(url: str, retries: int = 5, timeout: int = 120) -> bytes:
    last_error: Exception | None = None
    for attempt in range(retries):
        try:
            result = subprocess.run(
                [
                    CURL,
                    "-fsSL",
                    "--max-time",
                    str(max(5, timeout)),
                    "-H",
                    f"User-Agent: {USER_AGENT}",
                    "-H",
                    "Accept: application/json",
                    url,
                ],
                capture_output=True,
                timeout=max(10, timeout + 10),
                check=True,
            )
            payload = result.stdout
            if payload[:2] == b"\x1f\x8b":
                payload = gzip.decompress(payload)
            return payload
        except (subprocess.SubprocessError, urllib.error.URLError, TimeoutError, OSError) as error:
            last_error = error
            if isinstance(error, subprocess.CalledProcessError) and error.returncode == 35:
                try:
                    request = urllib.request.Request(
                        url,
                        headers={
                            "User-Agent": USER_AGENT,
                            "Accept": "application/json",
                        },
                    )
                    with urllib.request.urlopen(request, timeout=timeout) as response:
                        payload = response.read()
                    if payload[:2] == b"\x1f\x8b":
                        payload = gzip.decompress(payload)
                    return payload
                except Exception as fallback_error:
                    last_error = fallback_error
            time.sleep(1.5 * (attempt + 1))
    raise RuntimeError(f"Request failed after {retries} attempts: {url}") from last_error


def fetch_json(url: str, retries: int = 5, timeout: int = 120):
    return json.loads(fetch_bytes(url, retries=retries, timeout=timeout).decode("utf-8"))


def post_json(url: str, payload: dict, retries: int = 5, timeout: int = 120):
    last_error: Exception | None = None
    data = json.dumps(payload).encode("utf-8")
    for attempt in range(retries):
        try:
            result = subprocess.run(
                [
                    CURL,
                    "-fsSL",
                    "--max-time",
                    str(max(5, timeout)),
                    "-H",
                    f"User-Agent: {USER_AGENT}",
                    "-H",
                    "Content-Type: application/json",
                    "-H",
                    "Accept: application/json",
                    "--data-binary",
                    data.decode("utf-8"),
                    url,
                ],
                capture_output=True,
                timeout=max(10, timeout + 10),
                check=True,
            )
            return json.loads(result.stdout.decode("utf-8"))
        except (subprocess.SubprocessError, urllib.error.URLError, TimeoutError, OSError) as error:
            last_error = error
            time.sleep(1.5 * (attempt + 1))
    raise RuntimeError(f"POST request failed after {retries} attempts: {url}") from last_error


def fetch_cached_json(url: str, cache_name: str, force: bool = False):
    CACHE.mkdir(parents=True, exist_ok=True)
    cache_path = CACHE / cache_name
    if cache_path.exists() and not force:
        with cache_path.open("r", encoding="utf-8") as handle:
            return json.load(handle)
    payload = fetch_json(url)
    with cache_path.open("w", encoding="utf-8") as handle:
        json.dump(payload, handle, ensure_ascii=False)
    return payload


def normal_two_sided_p(z: float) -> float:
    if not math.isfinite(z):
        return 1.0
    return math.erfc(abs(z) / math.sqrt(2.0))


def z_from_p(p_value: float, mlogp: float | None = None) -> float:
    if p_value and 0 < p_value < 1:
        return abs(_normal_ppf(p_value / 2.0))
    if mlogp and mlogp > 0:
        return math.sqrt(2.0 * mlogp * math.log(10.0))
    return 0.0


def _normal_ppf(q: float) -> float:
    # Acklam's rational approximation; sufficient for test statistics here.
    if q <= 0:
        return -math.inf
    if q >= 1:
        return math.inf
    if q < 0.02425:
        a = [
            -3.969683028665376e01,
            2.209460984245205e02,
            -2.759285104469687e02,
            1.383577518672690e02,
            -3.066479806614716e01,
            2.506628277459239e00,
        ]
        b = [
            -5.447609879822406e01,
            1.615858368580409e02,
            -1.556989798598866e02,
            6.680131188771972e01,
            -1.328068155288572e01,
        ]
        r = math.sqrt(-2.0 * math.log(q))
        return (((((a[0] * r + a[1]) * r + a[2]) * r + a[3]) * r + a[4]) * r + a[5]) / (
            (((b[0] * r + b[1]) * r + b[2]) * r + b[3]) * r + b[4]
        ) * r
    if q <= 1.0 - 0.02425:
        r = q - 0.5
        s = r * r
        c = [
            -7.784894002430293e-03,
            -3.223964580411365e-01,
            -2.400758277161838e00,
            -2.549732539343734e00,
            4.374664141464968e00,
            2.938163982698783e00,
        ]
        d = [
            7.784695709041462e-03,
            3.224671290700398e-01,
            2.445134137142996e00,
            3.754408661907416e00,
        ]
        return (((((c[0] * s + c[1]) * s + c[2]) * s + c[3]) * s + c[4]) * s + c[5]) * r / (
            (((d[0] * s + d[1]) * s + d[2]) * s + d[3]) * s + 1.0
        )
    return -_normal_ppf(1.0 - q)


def bh_adjust(p_values: list[float]) -> list[float]:
    n = len(p_values)
    if n == 0:
        return []
    order = sorted(range(n), key=lambda index: p_values[index])
    adjusted = [1.0] * n
    running = 1.0
    for rank_reverse, index in enumerate(reversed(order), start=1):
        rank = n - rank_reverse + 1
        running = min(running, p_values[index] * n / rank)
        adjusted[index] = min(1.0, running)
    return adjusted
