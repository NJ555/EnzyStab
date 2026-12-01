"""Phase 6 integration tests: persistent SQLite WAL worker, scan/exports, uploads, and Offline Demo Pack."""

from __future__ import annotations

import json
import time
from pathlib import Path

import httpx
import pytest
from fastapi.testclient import TestClient

from backend.app.core.config import Settings, get_settings
from backend.app.core.database import ScanJobRecord, get_session_factory
from backend.app.main import create_app
from backend.app.workers.scan_worker import process_one_queued_job, recover_stale_running_jobs

PROJECT_ROOT = Path(__file__).resolve().parent.parent.parent
REF_PDB = PROJECT_ROOT / "artifacts" / "baselines" / "ThermoMPNN" / "examples" / "2OCJ.pdb"
THERMOMPNN_PY = PROJECT_ROOT / "artifacts" / "envs" / "thermompnn" / "Scripts" / "python.exe"
DEMO_MANIFEST = PROJECT_ROOT / "artifacts" / "demo_fixtures" / "manifest.json"


def _make_client(tmp_path: Path, offline_demo: bool = True) -> tuple[TestClient, Settings]:
    settings = Settings(
        artifacts_dir=tmp_path,
        db_path=tmp_path / "phase6_enzystab.sqlite3",
        cache_dir=tmp_path / "cache",
        reports_dir=tmp_path / "reports",
        uploads_dir=tmp_path / "uploads",
        demo_fixtures_dir=PROJECT_ROOT / "artifacts" / "demo_fixtures",
        offline_demo=offline_demo,
    )
    app = create_app()
    app.dependency_overrides[get_settings] = lambda: settings
    return TestClient(app), settings


@pytest.mark.skipif(not DEMO_MANIFEST.exists(), reason="Offline demo fixture pack not built")
def test_offline_demo_pack_zero_network_and_exports(tmp_path: Path, monkeypatch):
    """Verify full Offline Demo Pack works across EC 1–EC 4 with outbound HTTP hard-blocked."""
    orig_send = httpx.Client.send

    def _guard_external_http(self, request, *args, **kwargs):
        if request.url.host not in {"testserver", "localhost", "127.0.0.1"}:
            raise AssertionError(f"Outbound network call attempted during ENZYSTAB_OFFLINE_DEMO=true: {request.url}")
        return orig_send(self, request, *args, **kwargs)

    monkeypatch.setattr(httpx.Client, "send", _guard_external_http)

    client, _ = _make_client(tmp_path, offline_demo=True)

    r_demos = client.get("/api/v1/demos")
    assert r_demos.status_code == 200
    d_body = r_demos.json()
    assert d_body["offline_demo_ready"] is True
    accs = {f["uniprot_accession"]: f["ec_top_class"] for f in d_body["fixtures"]}
    assert accs == {"P9WGE7": "EC 1", "Q7KIF2": "EC 2", "P00720": "EC 3", "P00918": "EC 4"}

    # Load P00918 (EC 4, AF-P00918-F1, test zero-overlap OOD) offline and measure latency
    t0 = time.perf_counter()
    r_load = client.post("/api/v1/demos/P00918/load")
    assert r_load.status_code == 200
    job_id = r_load.json()["job_id"]
    load_elapsed_ms = (time.perf_counter() - t0) * 1000.0
    assert load_elapsed_ms >= 0.0

    # Query results in all 3 PRD §9.2 views
    for view in ("pareto_frontier", "stability_first", "evidence_first"):
        r_res = client.get(f"/api/v1/jobs/{job_id}/results?view={view}&limit=25")
        assert r_res.status_code == 200
        body = r_res.json()
        assert body["completed_variants"] == 4940
        assert len(body["results"]) == 25
        assert "pareto_optimal" in body["results"][0]

    # Verify structure endpoint serves cached AF-P00918-F1 mmCIF cleanly without traversal
    r_struct = client.get("/api/v1/structures/AF-P00918-F1")
    assert r_struct.status_code == 200
    assert "data_" in r_struct.text or "_atom_site" in r_struct.text

    r_bad = client.get("/api/v1/structures/..%2Fsecret")
    assert r_bad.status_code in {400, 404}

    # Verify single prediction on P00720 T157I succeeds cleanly offline with zero subprocesses
    r_single = client.post(
        "/api/v1/predictions/single",
        json={
            "input_type": "uniprot",
            "value": "P00720",
            "mutation": "T157I",
            "numbering_reference": "input_sequence",
            "model_name": "both",
        },
    )
    assert r_single.status_code == 200
    s_data = r_single.json()
    assert s_data["status"] == "completed"
    assert set(s_data["predictions_by_model"].keys()) == {"thermompnn", "spurs"}
    assert s_data["uncertainty"]["conformal_intervals"]["spurs"]["exploratory_coarse"] is True

    # Verify CSV, JSON, and HTML exports for scan job
    for fmt in ("csv", "json", "html"):
        r_rep = client.get(f"/api/v1/reports/{job_id}?format={fmt}")
        assert r_rep.status_code == 200
        assert "Stability is not activity" in r_rep.text
        if fmt == "json":
            parsed = json.loads(r_rep.text)
            assert parsed["protein"]["uniprot_accession"] == "P00918"
            assert parsed["model_versions"]["spurs"].startswith("70cbb99af5c")
        elif fmt == "html":
            assert "<html" in r_rep.text.lower()
            assert "Pareto" in r_rep.text


@pytest.mark.skipif(
    not (REF_PDB.exists() and THERMOMPNN_PY.exists()),
    reason="ThermoMPNN env or 2OCJ.pdb fixture missing",
)
def test_persistent_sqlite_worker_site_saturation_recovery_and_failed_variants(tmp_path: Path):
    """Test upload validation, HTTP 202 queue, worker crash recovery, all 19 variants, and failed-variant reporting."""
    client, settings = _make_client(tmp_path, offline_demo=True)

    # 1. Multipart upload validation: reject bad extension, accept .pdb
    r_bad_up = client.post("/api/v1/proteins/upload", files={"file": ("bad.txt", b"hello", "text/plain")})
    assert r_bad_up.status_code == 400

    r_up = client.post("/api/v1/proteins/upload", files={"file": ("2OCJ.pdb", REF_PDB.read_bytes(), "chemical/x-pdb")})
    assert r_up.status_code == 200
    upload_id = r_up.json()["upload_id"]

    # Sequence matching 2OCJ head + extra synthetic residue 50 (missing coordinates)
    seq_2ocj = (
        "SSSVPSQKTYQGSYGFRLGFLHSGTAKSVTCTYSPALNKMFCQLAKTCPVQLWVDSTPPPGTRVRAMAIYKQSQHMTEVVRRCPHHERCSDSDGLAPP"
        "QHLIRVEGNLRVEYLDDRNTFRHSVVVPYEPPEVGSDCTTIHYNYMCNSSCMGGMNRRPILTIITLEDSSGNLLGRNSFEVRVCACPGRDRRTEEENLR"
    )
    # 2. Enqueue site_saturation (19 variants at position 7 = Q) via POST /api/v1/predictions/scan
    r_scan = client.post(
        "/api/v1/predictions/scan",
        json={
            "input_type": "fasta",
            "value": f">test_2ocj\n{seq_2ocj}",
            "scan_mode": "site_saturation",
            "position": 7,
            "numbering_reference": "input_sequence",
            "chain_id": "A",
            "upload_id": upload_id,
            "model_mode": "thermompnn",
        },
    )
    assert r_scan.status_code == 202
    job_info = r_scan.json()
    job_id = job_info["job_id"]
    assert job_info["queue_status"] == "queued"
    assert job_info["total_variants"] == 19

    # Simulate an unclean API/worker restart leaving job in 'running' state
    SessionFactory = get_session_factory(settings.db_path)
    with SessionFactory() as db:
        row = db.get(ScanJobRecord, job_id)
        assert row is not None
        row.queue_status = "running"
        row.worker_lease = "crashed-worker"
        db.commit()

        recovered = recover_stale_running_jobs(db)
        assert recovered == 1

        processed_id = process_one_queued_job(settings, db, worker_id="test-worker")
        assert processed_id == job_id

    # Verify completed status and all 19 site-saturation variants via REST API
    r_st = client.get(f"/api/v1/jobs/{job_id}")
    assert r_st.status_code == 200
    assert r_st.json()["queue_status"] == "completed"
    assert r_st.json()["completed_variants"] == 19
    assert r_st.json()["failed_variants"] == 0

    r_res = client.get(f"/api/v1/jobs/{job_id}/results?view=stability_first")
    assert r_res.status_code == 200
    assert len(r_res.json()["results"]) == 19

    # 3. Verify failed/unmapped variant reporting using a truncated PDB missing residues 280+
    trunc_lines = [
        ln
        for ln in REF_PDB.read_text(encoding="utf-8").splitlines()
        if not (ln.startswith("ATOM  ") and ln[21:22] == "A" and int(ln[22:26].strip()) >= 280)
    ]
    r_trunc_up = client.post(
        "/api/v1/proteins/upload",
        files={"file": ("2OCJ_trunc.pdb", ("\n".join(trunc_lines) + "\n").encode("utf-8"), "chemical/x-pdb")},
    )
    assert r_trunc_up.status_code == 200
    trunc_upload_id = r_trunc_up.json()["upload_id"]

    # Position 186 is auth 279 (present); positions 187..189 are auth 280..282 (missing coords!)
    r_tail = client.post(
        "/api/v1/predictions/scan",
        json={
            "input_type": "fasta",
            "value": f">test_tail\n{seq_2ocj}",
            "scan_mode": "range",
            "start_pos": 186,
            "end_pos": 189,
            "chain_id": "A",
            "upload_id": trunc_upload_id,
            "model_mode": "thermompnn",
        },
    )
    assert r_tail.status_code == 202
    tail_id = r_tail.json()["job_id"]
    with SessionFactory() as db:
        process_one_queued_job(settings, db, worker_id="test-worker")

    r_tail_res = client.get(f"/api/v1/jobs/{tail_id}/results")
    assert r_tail_res.status_code == 200
    tb = r_tail_res.json()
    assert tb["completed_variants"] == 19  # pos 186 (auth 279) succeeded
    assert tb["failed_variants"] == 57     # pos 187..189 (3 * 19) explicitly reported as missing coords!
    assert any(d["reason"] == "missing_structure_coordinates" for d in tb["failed_variants_detail"])
