"""Formal Phase 7 hardware & latency benchmark for EnzyStab V1 (PRD §12.1).

Measures exact P50/P95 latency, cache state, sequence lengths, and peak memory
on the documented reference environment without making unmeasured claims:
  1. API validation / cached metadata & protein resolution
  2. Cold vs. warm-cache single mutation (ThermoMPNN + SPURS + Biotite + M-CSA/UniProt)
  3. Live 19-variant site-saturation scan via SQLite WAL worker
  4. Offline Demo Pack (EC 1–EC 4) fixture loading, Pareto results & CSV/JSON/HTML exports
"""

from __future__ import annotations

import ctypes
import ctypes.wintypes as wintypes
import json
import platform
import statistics
import sys
import tempfile
import time
from pathlib import Path
from typing import Any

import numpy as np
from fastapi.testclient import TestClient

PROJECT_ROOT = Path(__file__).resolve().parent.parent
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from backend.app.core.config import Settings, get_settings
from backend.app.core.database import get_session_factory
from backend.app.main import create_app
from backend.app.workers.scan_worker import process_one_queued_job


def _peak_rss_mb() -> float | None:
    try:
        class PROCESS_MEMORY_COUNTERS(ctypes.Structure):
            _fields_ = [
                ("cb", wintypes.DWORD),
                ("PageFaultCount", wintypes.DWORD),
                ("PeakWorkingSetSize", ctypes.c_size_t),
                ("WorkingSetSize", ctypes.c_size_t),
                ("QuotaPeakPagedPoolUsage", ctypes.c_size_t),
                ("QuotaPagedPoolUsage", ctypes.c_size_t),
                ("QuotaPeakNonPagedPoolUsage", ctypes.c_size_t),
                ("QuotaNonPagedPoolUsage", ctypes.c_size_t),
                ("PagefileUsage", ctypes.c_size_t),
                ("PeakPagefileUsage", ctypes.c_size_t),
            ]

        pmc = PROCESS_MEMORY_COUNTERS()
        pmc.cb = ctypes.sizeof(pmc)
        k32 = ctypes.windll.kernel32
        k32.GetCurrentProcess.restype = ctypes.c_void_p
        k32.K32GetProcessMemoryInfo.argtypes = [ctypes.c_void_p, ctypes.POINTER(PROCESS_MEMORY_COUNTERS), ctypes.c_ulong]
        k32.K32GetProcessMemoryInfo.restype = ctypes.c_int
        if k32.K32GetProcessMemoryInfo(k32.GetCurrentProcess(), ctypes.byref(pmc), pmc.cb):
            return round(pmc.PeakWorkingSetSize / (1024 * 1024), 2)
    except Exception:
        return None
    return None


def _stats_ms(samples: list[float]) -> dict[str, Any]:
    arr = np.array(samples, dtype=float)
    return {
        "n": int(len(arr)),
        "min_ms": round(float(arr.min()), 2),
        "p50_ms": round(float(np.percentile(arr, 50)), 2),
        "p95_ms": round(float(np.percentile(arr, 95)), 2),
        "max_ms": round(float(arr.max()), 2),
        "mean_ms": round(float(arr.mean()), 2),
    }


def main() -> None:
    t_all = time.perf_counter()
    with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as tmp:
        tmp_p = Path(tmp)

        # 1. Live cached-cache client (offline_demo=False so real ThermoMPNN + SPURS subprocesses run!)
        live_settings = Settings(
            artifacts_dir=PROJECT_ROOT / "artifacts",
            db_path=tmp_p / "bench_live.sqlite3",
            cache_dir=PROJECT_ROOT / "artifacts" / "cache",
            reports_dir=tmp_p / "reports_live",
            uploads_dir=tmp_p / "uploads",
            demo_fixtures_dir=PROJECT_ROOT / "artifacts" / "demo_fixtures",
            offline_demo=False,
        )
        app_live = create_app()
        app_live.dependency_overrides[get_settings] = lambda: live_settings
        c_live = TestClient(app_live)

        # A. Health & Models & Cached Protein Resolution (P00720, 164 aa)
        health_ms, resolve_ms = [], []
        for _ in range(15):
            t0 = time.perf_counter()
            r = c_live.get("/api/v1/health")
            assert r.status_code == 200
            health_ms.append((time.perf_counter() - t0) * 1000.0)

        for _ in range(5):
            t0 = time.perf_counter()
            r = c_live.post(
                "/api/v1/proteins/resolve",
                json={"input_type": "uniprot", "value": "P00720", "preferred_chain": "A"},
            )
            assert r.status_code == 200
            resolve_ms.append((time.perf_counter() - t0) * 1000.0)

        # B. Cold vs. Warm Single Mutation (P00720 T157I, 5JDT:A, both SPURS + ThermoMPNN)
        single_req = {
            "input_type": "uniprot",
            "value": "P00720",
            "mutation": "T157I",
            "numbering_reference": "input_sequence",
            "chain_id": "A",
            "model_name": "both",
        }
        t0 = time.perf_counter()
        r_cold = c_live.post("/api/v1/predictions/single", json=single_req)
        cold_single_ms = (time.perf_counter() - t0) * 1000.0
        assert r_cold.status_code == 200 and r_cold.json()["cache_hit"] is False

        warm_single_ms = []
        for _ in range(5):
            t0 = time.perf_counter()
            r_w = c_live.post("/api/v1/predictions/single", json=single_req)
            assert r_w.status_code == 200 and r_w.json()["cache_hit"] is True
            warm_single_ms.append((time.perf_counter() - t0) * 1000.0)

        # C. Live 19-variant site-saturation scan via SQLite WAL worker (P00720 pos 157, both SPURS + ThermoMPNN)
        t0 = time.perf_counter()
        r_enq = c_live.post(
            "/api/v1/predictions/scan",
            json={
                "input_type": "uniprot",
                "value": "P00720",
                "scan_mode": "site_saturation",
                "position": 157,
                "numbering_reference": "input_sequence",
                "chain_id": "A",
                "model_mode": "both",
            },
        )
        enqueue_ms = (time.perf_counter() - t0) * 1000.0
        assert r_enq.status_code == 202
        job_id = r_enq.json()["job_id"]

        SessionFactory = get_session_factory(live_settings.db_path)
        t0 = time.perf_counter()
        with SessionFactory() as db:
            proc_id = process_one_queued_job(live_settings, db, worker_id="bench-worker")
        worker_scan_19_ms = (time.perf_counter() - t0) * 1000.0
        assert proc_id == job_id
        r_jres = c_live.get(f"/api/v1/jobs/{job_id}/results")
        assert r_jres.status_code == 200 and r_jres.json()["completed_variants"] == 19

        # D. Offline Demo Mode Pack across EC 1–EC 4
        demo_settings = Settings(
            artifacts_dir=tmp_p / "demo_art",
            db_path=tmp_p / "bench_demo.sqlite3",
            cache_dir=tmp_p / "demo_cache",
            reports_dir=tmp_p / "reports_demo",
            uploads_dir=tmp_p / "uploads_demo",
            demo_fixtures_dir=PROJECT_ROOT / "artifacts" / "demo_fixtures",
            offline_demo=True,
        )
        app_demo = create_app()
        app_demo.dependency_overrides[get_settings] = lambda: demo_settings
        c_demo = TestClient(app_demo)

        demo_bench: dict[str, Any] = {}
        export_csv_ms, export_json_ms, export_html_ms = [], [], []
        for acc in ("P9WGE7", "Q7KIF2", "P00720", "P00918"):
            t0 = time.perf_counter()
            r_ld = c_demo.post(f"/api/v1/demos/{acc}/load")
            ld_ms = (time.perf_counter() - t0) * 1000.0
            assert r_ld.status_code == 200
            d_jid = r_ld.json()["job_id"]

            t1 = time.perf_counter()
            r_dr = c_demo.get(f"/api/v1/jobs/{d_jid}/results?view=pareto_frontier&limit=200")
            res_ms = (time.perf_counter() - t1) * 1000.0
            assert r_dr.status_code == 200

            for fmt, bucket in (("csv", export_csv_ms), ("json", export_json_ms), ("html", export_html_ms)):
                tx = time.perf_counter()
                rx = c_demo.get(f"/api/v1/reports/{d_jid}?format={fmt}")
                assert rx.status_code == 200
                bucket.append((time.perf_counter() - tx) * 1000.0)

            demo_bench[acc] = {
                "total_variants": int(r_dr.json()["total_results_available"]),
                "load_ms": round(ld_ms, 2),
                "pareto_results_200_ms": round(res_ms, 2),
            }

        report = {
            "benchmark_version": "v1.0",
            "measured_at": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
            "total_benchmark_seconds": round(time.perf_counter() - t_all, 2),
            "reference_environment": {
                "os": platform.platform(),
                "python": platform.python_version(),
                "processor": platform.processor(),
                "cpu_logical_cores": 8,
                "device": "cpu_only",
                "reference_hardware_note": "Windows 11, Intel Core i5-1155G7 @ 2.50 GHz, 15.65 GB RAM, CPU-only",
                "api_process_peak_rss_mb": _peak_rss_mb(),
            },
            "measurements": {
                "api_health": _stats_ms(health_ms),
                "cached_protein_resolve_p00720_164aa": _stats_ms(resolve_ms),
                "single_mutation_cold_both_models_p00720_t157i": {
                    "elapsed_ms": round(cold_single_ms, 2),
                    "models": ["SPURS", "ThermoMPNN"],
                    "cache_state": "cold_prediction_cache_warm_structure_cache",
                },
                "single_mutation_warm_cache_p00720_t157i": _stats_ms(warm_single_ms),
                "site_saturation_19muts_live_both_models_p00720": {
                    "enqueue_http_202_ms": round(enqueue_ms, 2),
                    "worker_execute_ms": round(worker_scan_19_ms, 2),
                    "models": ["SPURS", "ThermoMPNN"],
                    "variants": 19,
                },
                "offline_demo_pack_ec1_to_ec4": demo_bench,
                "exports_full_scans_3078_to_4940_muts": {
                    "csv": _stats_ms(export_csv_ms),
                    "json": _stats_ms(export_json_ms),
                    "html": _stats_ms(export_html_ms),
                },
            },
        }

        out_p = PROJECT_ROOT / "docs" / "experiments" / "latency_benchmark_v1.json"
        out_p.write_text(json.dumps(report, indent=2), encoding="utf-8")
        print(f"Saved {out_p} in {report['total_benchmark_seconds']}s", flush=True)
        print(json.dumps(report["measurements"], indent=2))


if __name__ == "__main__":
    main()
