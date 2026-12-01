"""Phase 2 FastAPI integration tests for /api/v1 vertical slice, SQLite WAL, and caching."""

from __future__ import annotations

from pathlib import Path
from fastapi.testclient import TestClient
import pytest

from backend.app.core.config import Settings, get_settings
from backend.app.main import create_app


PROJECT_ROOT = Path(__file__).resolve().parent.parent.parent
REF_PDB = PROJECT_ROOT / "artifacts" / "baselines" / "ThermoMPNN" / "examples" / "2OCJ.pdb"
THERMOMPNN_PY = PROJECT_ROOT / "artifacts" / "envs" / "thermompnn" / "Scripts" / "python.exe"


def _make_test_client(tmp_path: Path) -> TestClient:
    test_settings = Settings(
        artifacts_dir=tmp_path,
        db_path=tmp_path / "test_enzystab.sqlite3",
        cache_dir=tmp_path / "cache",
        reports_dir=tmp_path / "reports",
        offline_demo=True,
    )
    app = create_app()
    app.dependency_overrides[get_settings] = lambda: test_settings
    return TestClient(app)


def test_health_and_models_endpoints(tmp_path: Path):
    client = _make_test_client(tmp_path)
    r_health = client.get("/api/v1/health")
    assert r_health.status_code == 200
    data = r_health.json()
    assert data["status"] == "ok"
    assert data["sqlite_wal_enabled"] is True
    assert "Stability is not activity" in data["disclaimer"]

    r_models = client.get("/api/v1/models")
    assert r_models.status_code == 200
    assert r_models.json()[0]["name"] == "thermompnn"


def test_sequence_only_input_blocks_structure_dependent_predictor(tmp_path: Path):
    client = _make_test_client(tmp_path)
    res = client.post(
        "/api/v1/predictions/single",
        json={
            "input_type": "fasta",
            "value": ">test_enz\nMKTVRQERLKSIVRILERSKEPVS",
            "mutation": "A1V" if False else "K2A",
            "numbering_reference": "input_sequence",
        },
    )
    assert res.status_code == 200
    payload = res.json()
    assert payload["status"] == "blocked_no_structure"
    assert payload["prediction"] is None
    assert payload["structure"]["structure_source"] == "none"


@pytest.mark.skipif(
    not (REF_PDB.exists() and THERMOMPNN_PY.exists()),
    reason="ThermoMPNN env or 2OCJ.pdb fixture missing",
)
def test_vertical_slice_single_prediction_cache_and_json_report(tmp_path: Path):
    client = _make_test_client(tmp_path)

    # First call: cold inference on 2OCJ.pdb uploaded structure using pdb_author numbering (chain A, Q97P -> idx 4!)
    # Wait: let's check first residue in 2OCJ.pdb or use input_sequence on chain A sequence
    # First resolve 2OCJ.pdb to inspect residue 5 (K)
    r_res = client.post(
        "/api/v1/proteins/resolve",
        json={
            "input_type": "fasta",
            "value": ">2OCJ_A_head\nSSSVPSQKTYQGSYGFRLGFLHSGTAKSVTCTYSPALNKMFCQLAKTCPVQLWVDSTPPPGTRVRAMAIYKQSQHMTEVVRRCPHHERCSDSDGLAPPQHLIRVEGNLRVEYLDDRNTFRHSVVVPYEPPEVGSDCTTIHYNYMCNSSCMGGMNRRPILTIITLEDSSGNLLGRNSFEVRVCACPGRDRRTEEENLR",
            "preferred_chain": "A",
            "uploaded_structure_path": str(REF_PDB),
        },
    )
    assert r_res.status_code == 200
    assert r_res.json()["mapping"]["mapping_status"] == "OK"

    # Q8P (1-based pos 8 in SSSVPSQK... -> wait: pos 7 is Q! Let's check: 1S,2S,3S,4V,5P,6S,7Q,8K)
    req_body = {
        "input_type": "fasta",
        "value": ">2OCJ_A\nSSSVPSQKTYQGSYGFRLGFLHSGTAKSVTCTYSPALNKMFCQLAKTCPVQLWVDSTPPPGTRVRAMAIYKQSQHMTEVVRRCPHHERCSDSDGLAPPQHLIRVEGNLRVEYLDDRNTFRHSVVVPYEPPEVGSDCTTIHYNYMCNSSCMGGMNRRPILTIITLEDSSGNLLGRNSFEVRVCACPGRDRRTEEENLR",
        "mutation": "Q7P",
        "numbering_reference": "input_sequence",
        "chain_id": "A",
        "uploaded_structure_path": str(REF_PDB),
    }
    r1 = client.post("/api/v1/predictions/single", json=req_body)
    assert r1.status_code == 200
    p1 = r1.json()
    assert p1["status"] == "completed"
    assert p1["cache_hit"] is False
    assert p1["prediction"]["model_name"] == "ThermoMPNN"
    assert p1["prediction"]["ddg_enzystab_kcal_mol"] == pytest.approx(1.4316, abs=0.05)

    # Second identical call must hit content-addressed cache!
    r2 = client.post("/api/v1/predictions/single", json=req_body)
    assert r2.status_code == 200
    p2 = r2.json()
    assert p2["cache_hit"] is True
    assert p2["prediction"]["ddg_enzystab_kcal_mol"] == p1["prediction"]["ddg_enzystab_kcal_mol"]

    # JSON report export endpoint
    r_rep = client.get(f"/api/v1/reports/{p1['run_id']}?format=json")
    assert r_rep.status_code == 200
    assert r_rep.json()["run_id"] == p1["run_id"]
    assert any("Stability is not activity" in s for s in r_rep.json()["scientific_limitations"])
