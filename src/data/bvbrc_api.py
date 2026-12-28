"""
ResistNet -- BV-BRC Data API client.

Read-only access to the public BV-BRC Data API. No credentials, no writes.

Two defects found during Phase C are guarded against here, because both fail
SILENTLY rather than raising:

1. RQL treats '/' as a path separator. An unencoded value such as 'mg/L' or
   'piperacillin/tazobactam' matches NOTHING instead of erroring. Every value
   interpolated into a query must go through rql_value().

2. The API caps a single response. Requesting more rows than the cap returns
   the cap silently, so a naive limit(50000) looks like a complete result and
   is not. paginate() walks the full result set and verifies the total against
   the Content-Range header.
"""
from __future__ import annotations

import time
import urllib.parse
from typing import Any, Iterable, Iterator

import requests

BASE = "https://www.bv-brc.org/api"
UA = {"User-Agent": "resistnet/1.0 (academic research; public data)"}

#: rows per request. The API accepts larger values but may silently truncate.
PAGE = 1000

RETRY_STATUS = (429, 500, 502, 503, 504)


def rql_value(value: Any) -> str:
    """URL-encode a value for interpolation into an RQL query.

    Mandatory for every interpolated value. See defect 1 in the module docstring.
    """
    return urllib.parse.quote(str(value), safe="")


def eq(field: str, value: Any) -> str:
    return f'eq({field},"{rql_value(value)}")'


def ne(field: str, value: Any) -> str:
    return f'ne({field},"{rql_value(value)}")'


def and_(*clauses: str) -> str:
    return "and(" + ",".join(clauses) + ")"


class BVBRC:
    def __init__(self, timeout: int = 180, pause: float = 0.15):
        self.s = requests.Session()
        self.s.headers.update(UA)
        self.timeout = timeout
        self.pause = pause

    def _get(self, url: str, headers: dict | None = None) -> requests.Response:
        last: Exception | None = None
        for attempt in range(6):
            try:
                r = self.s.get(url, headers=headers or {}, timeout=self.timeout)
                if r.status_code in RETRY_STATUS:
                    last = requests.HTTPError(f"HTTP {r.status_code}")
                    time.sleep(min(2 ** attempt, 30) + 1)
                    continue
                r.raise_for_status()
                return r
            except (requests.Timeout, requests.ConnectionError, requests.HTTPError) as e:
                last = e
                time.sleep(min(2 ** attempt, 30) + 1)
        assert last is not None
        raise last

    def count(self, collection: str, rql: str) -> int:
        """Total matching rows, from the Content-Range header."""
        r = self._get(f"{BASE}/{collection}/?{rql}&limit(1)",
                      {"Accept": "application/json", "Range": "items=0-0"})
        cr = r.headers.get("content-range", "")
        return int(cr.rsplit("/", 1)[-1]) if "/" in cr else -1

    def facet(self, collection: str, rql: str, field: str, limit: int = 200) -> dict:
        url = (f"{BASE}/{collection}/?{rql}&limit(1)"
               f"&facet((field,{field}),(mincount,1),(limit,{limit}))&json(nl,map)")
        r = self._get(url, {"Accept": "application/solr+json"})
        return (r.json().get("facet_counts", {})
                .get("facet_fields", {}).get(field, {}))

    def paginate(self, collection: str, rql: str, select: Iterable[str],
                 sort: str = "+genome_id", verify: bool = True,
                 progress: bool = False) -> list[dict]:
        """Fetch every matching row, verifying the count against Content-Range.

        Raises RuntimeError if fewer rows come back than the server reported,
        so a silent truncation cannot pass for a complete result set.
        """
        expected = self.count(collection, rql)
        sel = "select(" + ",".join(select) + ")"
        rows: list[dict] = []
        start = 0
        while True:
            url = (f"{BASE}/{collection}/?{rql}&{sel}"
                   f"&sort({sort})&limit({PAGE},{start})")
            batch = self._get(url, {"Accept": "application/json"}).json()
            if not batch:
                break
            rows.extend(batch)
            if progress:
                print(f"    {len(rows)}/{expected}", flush=True)
            if len(batch) < PAGE:
                break
            start += PAGE
            time.sleep(self.pause)
        if verify and expected >= 0 and len(rows) != expected:
            raise RuntimeError(
                f"{collection}: got {len(rows)} rows, server reported {expected}. "
                f"Refusing to return a possibly truncated result. rql={rql[:200]}")
        return rows

    def by_genome_ids(self, collection: str, genome_ids: Iterable[str],
                      select: Iterable[str], extra: str = "",
                      batch: int = 60, progress: bool = False) -> Iterator[dict]:
        """Stream rows for many genome_ids, batched with in(...)."""
        ids = list(genome_ids)
        for i in range(0, len(ids), batch):
            chunk = ids[i:i + batch]
            quoted = ",".join(f'"{rql_value(g)}"' for g in chunk)
            clause = f"in(genome_id,({quoted}))"
            rql = and_(clause, extra) if extra else clause
            for row in self.paginate(collection, rql, select, verify=False):
                yield row
            if progress:
                print(f"    genomes {min(i + batch, len(ids))}/{len(ids)}", flush=True)
            time.sleep(self.pause)
