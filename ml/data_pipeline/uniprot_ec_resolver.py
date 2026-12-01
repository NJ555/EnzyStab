"""Batched, cached UniProtKB REST resolver for EC numbers and canonical sequences."""

from __future__ import annotations

import json
import re
import time
import urllib.parse
import urllib.request
from pathlib import Path
from typing import Any


UNIPROT_ACC_RE = re.compile(r"^(?:[OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2})$")


def _extract_ec_numbers(entry: dict[str, Any]) -> list[str]:
    ecs: list[str] = []
    desc = entry.get("proteinDescription") or {}

    def _collect_from_name(name_obj: dict[str, Any] | None) -> None:
        if not isinstance(name_obj, dict):
            return
        for ec in name_obj.get("ecNumbers") or []:
            val = ec.get("value")
            if val and val not in ecs:
                ecs.append(val)

    _collect_from_name(desc.get("recommendedName"))
    for alt in desc.get("alternativeNames") or []:
        _collect_from_name(alt)
    for inc in desc.get("includes") or []:
        _collect_from_name(inc.get("recommendedName"))
        for alt in inc.get("alternativeNames") or []:
            _collect_from_name(alt)

    for comment in entry.get("comments") or []:
        if comment.get("commentType") == "CATALYTIC ACTIVITY":
            rxn = comment.get("reaction") or {}
            ec_val = rxn.get("ecNumber")
            if ec_val and ec_val not in ecs:
                ecs.append(ec_val)

    return ecs


def _extract_protein_name(entry: dict[str, Any]) -> str | None:
    desc = entry.get("proteinDescription") or {}
    rec = desc.get("recommendedName") or {}
    full = rec.get("fullName") or {}
    if full.get("value"):
        return str(full["value"])
    sub = desc.get("submissionNames") or []
    if sub and isinstance(sub[0], dict):
        return (sub[0].get("fullName") or {}).get("value")
    return None


def _entry_to_record(entry: dict[str, Any]) -> dict[str, Any]:
    return {
        "primary_accession": str(entry.get("primaryAccession") or "").upper(),
        "entry_type": entry.get("entryType"),
        "protein_name": _extract_protein_name(entry),
        "organism": (entry.get("organism") or {}).get("scientificName"),
        "ec_numbers": _extract_ec_numbers(entry),
        "sequence": (entry.get("sequence") or {}).get("value"),
        "length": (entry.get("sequence") or {}).get("length"),
        "status": "ok",
    }


def _query_batch(batch: list[str]) -> dict[str, dict[str, Any]]:
    query = " OR ".join(f"accession:{a}" for a in batch)
    params = urllib.parse.urlencode(
        {
            "query": query,
            "format": "json",
            "size": str(max(len(batch) * 2, 10)),
            "fields": "accession,id,reviewed,protein_name,organism_name,ec,sequence,cc_catalytic_activity",
        }
    )
    url = f"https://rest.uniprot.org/uniprotkb/search?{params}"
    req = urllib.request.Request(url, headers={"User-Agent": "EnzyStab-Phase1-Audit"})
    with urllib.request.urlopen(req, timeout=30) as resp:
        data = json.loads(resp.read().decode("utf-8"))

    found_map: dict[str, dict[str, Any]] = {}
    for entry in data.get("results") or []:
        rec = _entry_to_record(entry)
        prim = rec["primary_accession"]
        sec_list = [str(s).upper() for s in entry.get("secondaryAccessions") or []]
        if prim:
            found_map[prim] = rec
        for sec in sec_list:
            if sec in batch and sec not in found_map:
                found_map[sec] = rec
    return {
        acc: found_map.get(
            acc, {"primary_accession": None, "ec_numbers": [], "sequence": None, "status": "not_found"}
        )
        for acc in batch
    }


def _query_single(acc: str) -> dict[str, Any]:
    url = f"https://rest.uniprot.org/uniprotkb/{urllib.parse.quote(acc)}.json"
    req = urllib.request.Request(url, headers={"User-Agent": "EnzyStab-Phase1-Audit"})
    try:
        with urllib.request.urlopen(req, timeout=20) as resp:
            entry = json.loads(resp.read().decode("utf-8"))
        return _entry_to_record(entry)
    except Exception as e:
        return {"primary_accession": None, "ec_numbers": [], "sequence": None, "status": f"error:{e}"}


def resolve_uniprot_accessions(
    accessions: list[str],
    cache_path: Path,
    batch_size: int = 50,
) -> dict[str, dict[str, Any]]:
    cache_path.parent.mkdir(parents=True, exist_ok=True)
    cache: dict[str, dict[str, Any]] = {}
    if cache_path.exists():
        cache = json.loads(cache_path.read_text(encoding="utf-8"))

    clean_accs = sorted({a.strip().upper() for a in accessions if a and a.strip()})
    missing: list[str] = []
    for a in clean_accs:
        if not UNIPROT_ACC_RE.match(a):
            cache[a] = {"primary_accession": None, "ec_numbers": [], "sequence": None, "status": "invalid_accession_format"}
            continue
        cached = cache.get(a)
        if cached is None or str(cached.get("status", "")).startswith("error:"):
            missing.append(a)

    for i in range(0, len(missing), batch_size):
        batch = missing[i : i + batch_size]
        try:
            cache.update(_query_batch(batch))
        except Exception:
            # Fall back per-accession so one bad/obsolete ID never poisons the batch
            for acc in batch:
                cache[acc] = _query_single(acc)
                time.sleep(0.05)
        time.sleep(0.15)

    if missing or any(not UNIPROT_ACC_RE.match(a) for a in clean_accs):
        cache_path.write_text(json.dumps(cache, indent=2), encoding="utf-8")
    return cache
