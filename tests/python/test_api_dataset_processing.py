"""
POST /import/dataset/<share_uid>/status: auth, path safety and reading the upload's status.json.
POST /import/dataset/<share_uid>/reset: clearing a failed upload so a corrected file can be uploaded (#1400).
GET /import/dataset/<share_uid>/metadata: the saved metadata, to fill in the form again ("Back to metadata", #1400).
"""

import json
import subprocess
import types

import pytest
import resources.dataset_processing as dataset_processing
from flask import Flask
from flask_restful import Api
from gear.utils.job_coordination import release_lock_file, try_acquire_lock_file

SESSION = "SESS1"
SHARE = "a1b2c3d4"     # guid('short') in www/js/common.v2.js: the first block of a UUID


@pytest.fixture
def env(monkeypatch, tmp_path):
    """A test client with one valid session, uploads under tmp_path, and a recorded fake `ps`."""
    mod = dataset_processing
    ps_calls = []
    ps = types.SimpleNamespace(returncode=0)

    def fake_run(cmd, **kwargs):
        ps_calls.append(cmd)
        return types.SimpleNamespace(returncode=ps.returncode)

    uploads = tmp_path / "uploads"
    uploads.mkdir()
    monkeypatch.setattr(mod, "user_upload_file_base", uploads)
    monkeypatch.setattr(mod.geardb, "get_user_from_session_id",
                        lambda session_id=None: types.SimpleNamespace(id=1) if session_id == SESSION else None)
    monkeypatch.setattr(subprocess, "run", fake_run)

    app = Flask(__name__)
    api = Api(app)
    api.add_resource(mod.DatasetProcessingStatus, "/import/dataset/<share_uid>/status")
    # The reset endpoint (#1400); without it, its route answers 404
    if hasattr(mod, "DatasetUploadReset"):
        api.add_resource(mod.DatasetUploadReset, "/import/dataset/<share_uid>/reset")
    # The saved-metadata endpoint ("Back to metadata", #1400); without it, its route answers 404
    if hasattr(mod, "DatasetUploadMetadata"):
        api.add_resource(mod.DatasetUploadMetadata, "/import/dataset/<share_uid>/metadata")
    client = app.test_client()
    client.set_cookie("gear_session_id", SESSION)
    return types.SimpleNamespace(client=client, tmp=tmp_path, uploads=uploads, ps=ps, ps_calls=ps_calls,
                                 module=mod, staging=uploads / SESSION / SHARE)


def post(env, share=SHARE, dataset_format="expression"):
    resp = env.client.post(f"/import/dataset/{share}/status", json={"dataset_format": dataset_format})
    return resp.status_code, resp.get_json()


def write_status(env, status, path=None):
    path = path or env.staging / "status.json"
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(status))


ERROR_KEYS = {"success", "message", "status", "progress"}


def test_error_response_shape():
    body, status = dataset_processing._error_response("Nope", 418)
    assert status == 418
    assert body == {"success": False, "message": "Nope", "status": "error", "progress": 0}


def test_unknown_session(env):
    write_status(env, {"status": "complete"})
    env.client.set_cookie("gear_session_id", "NOT-A-SESSION")
    status, body = post(env)
    assert status == 401
    assert body == {"success": False, "message": "Invalid session", "status": "error", "progress": 0}


def test_missing_session_cookie(env):
    env.client.delete_cookie("gear_session_id")
    status, body = post(env)
    assert status == 401
    assert body["message"] == "Invalid session"


def test_session_that_is_not_a_plain_name(env, monkeypatch):
    # Even if the database accepted it, the session ID must not be usable to leave the uploads area
    monkeypatch.setattr(env.module.geardb, "get_user_from_session_id",
                        lambda session_id=None: types.SimpleNamespace(id=1))
    # "<uploads>/../x/status.json" would otherwise be read
    write_status(env, {"status": "complete", "secret": True}, env.tmp / "x" / "status.json")
    env.client.set_cookie("gear_session_id", "..")
    status, body = post(env, share="x")
    assert status == 401
    assert set(body) == ERROR_KEYS


@pytest.mark.parametrize("share", ["a.b", "%2E%2E", ".hidden", "bad share", "a;b"])
def test_share_id_that_is_not_a_plain_name(env, share):
    status, body = post(env, share=share)
    assert status == 400
    assert body == {"success": False, "message": "Invalid share ID", "status": "error", "progress": 0}


def test_share_id_cannot_reach_parent_directory(env):
    # "<session>/../status.json" would otherwise read the file directly under the uploads area
    (env.uploads / SESSION).mkdir()
    write_status(env, {"status": "complete", "secret": True}, env.uploads / "status.json")
    status, body = post(env, share="%2E%2E")
    assert status == 400
    assert "secret" not in body


@pytest.mark.parametrize("share", ["a1b2c3d4", "123e4567-e89b-12d3-a456-426614174000", "pytest_1"])
def test_generated_share_ids_are_accepted(env, share):
    write_status(env, {"status": "complete"}, env.uploads / SESSION / share / "status.json")
    status, _ = post(env, share=share)
    assert status == 200


def test_missing_status_file(env):
    status, body = post(env)
    assert status == 404
    assert body == {"success": False, "message": "Job status file not found", "status": "error", "progress": 0}


def test_complete_sets_progress_to_100(env):
    write_status(env, {"status": "complete", "message": "Done", "progress": 40, "dataset_id": "DS1"})
    status, body = post(env)
    assert status == 200
    assert body == {"status": "complete", "message": "Done", "progress": 100, "dataset_id": "DS1"}
    assert env.ps_calls == []


@pytest.mark.parametrize("state", ["uploaded", "extracting", "error", ""])
def test_other_statuses_are_returned_unchanged(env, state):
    write_status(env, {"status": state, "progress": 7, "process_id": 99})
    status, body = post(env)
    assert status == 200
    assert body == {"status": state, "progress": 7, "process_id": 99}
    assert env.ps_calls == []


def test_processing_with_job_id(env):
    write_status(env, {"status": "processing", "progress": 30, "job_id": "J1"})
    status, body = post(env)
    assert status == 200
    assert body == {"status": "processing", "progress": 30, "job_id": "J1"}
    assert env.ps_calls == []


def test_processing_falls_back_to_running_process(env):
    write_status(env, {"status": "processing", "progress": 30, "process_id": 123})
    status, body = post(env)
    assert status == 200
    assert body["status"] == "processing"
    assert body["progress"] == 30
    assert env.ps_calls == [["ps", "-p", "123"]]


def test_processing_with_dead_process(env):
    env.ps.returncode = 1
    write_status(env, {"status": "processing", "progress": 30, "process_id": 123})
    status, body = post(env)
    assert status == 400
    assert body["status"] == "error"
    assert body["progress"] == 0
    assert body["message"] == "The processing step failed. Please contact the gEAR team."
    assert env.ps_calls == [["ps", "-p", "123"]]


def test_processing_without_job_or_process_id(env):
    write_status(env, {"status": "processing", "progress": 30})
    status, body = post(env)
    assert status == 400
    assert body["status"] == "error"
    assert body["progress"] == 0
    assert env.ps_calls == []


def test_gosling_processing_skips_job_checks(env):
    write_status(env, {"status": "processing", "progress": 50, "completed_tracks": 1, "total_tracks": 2})
    status, body = post(env, dataset_format="gosling")
    assert status == 200
    assert body["status"] == "processing"
    assert body["completed_tracks"] == 1
    assert env.ps_calls == []


# ---------------------------------------------------------------- /reset (#1400)


def failed_upload(env, status="error", owner_id=1):
    """A staging folder after a failed processing run: the metadata, the uploaded file, leftovers."""
    staging = env.staging
    staging.mkdir(parents=True, exist_ok=True)
    (staging / "metadata.json").write_text(json.dumps({
        "owner_id": owner_id, "dataset_uid": "DS-1", "title": "My dataset", "dataset_type": "single-cell-rnaseq",
        "dataset_format": "rds", "perform_primary_analysis": True,
        # written by the processors
        "questionable_obs_columns": {"batch": "numeric"}, "obs_dtype_reviewed": False,
        "primary_variable_candidates": ["cell_type"], "ontology_terms": {}, "sample_metadata_warnings": [],
        "gene_mapping": {"method": "gene_symbols", "genes": 2},
    }))
    (staging / f"{SHARE}.rds").write_bytes(b"bad file")
    (staging / f"tmp_{SHARE}.h5ad").write_bytes(b"half converted")
    (staging / "extracted").mkdir()
    (staging / "extracted" / "matrix.mtx").write_text("x")
    (staging / ".attempt_count").write_text("2")
    write_status(env, {"status": status, "message": "Bad file", "progress": 0, "job_id": "j1"})
    return staging


def reset(env, share=SHARE):
    resp = env.client.post(f"/import/dataset/{share}/reset")
    return resp.status_code, resp.get_json()


def staged_files(staging):
    return sorted(p.name for p in staging.iterdir() if p.name != ".job.lock")


@pytest.mark.parametrize("status", ["error", "uploaded"])
def test_failed_upload_is_cleared_for_a_new_file(env, status):
    """The upload and everything processing left behind are removed; the metadata is kept."""
    staging = failed_upload(env, status=status)
    code, body = reset(env)

    assert code == 200, body
    assert body["success"] is True
    assert staged_files(staging) == ["metadata.json"]
    metadata = json.loads((staging / "metadata.json").read_text())
    assert metadata["title"] == "My dataset" and metadata["dataset_uid"] == "DS-1" and metadata["owner_id"] == 1
    # Keys a new processing run sets again
    for key in ("questionable_obs_columns", "obs_dtype_reviewed", "primary_variable_candidates",
                "ontology_terms", "sample_metadata_warnings", "gene_mapping"):
        assert key not in metadata


@pytest.mark.parametrize("status", ["queued", "processing", "complete"])
def test_upload_being_or_already_processed_is_not_cleared(env, status):
    staging = failed_upload(env, status=status)
    before = staged_files(staging)
    code, body = reset(env)
    assert code == 409, body
    assert body["success"] is False and body["problem"]
    assert staged_files(staging) == before


def test_upload_a_worker_is_processing_is_not_cleared(env):
    """status.json can lag behind: a worker holding the job lock is still running."""
    staging = failed_upload(env, status="error")
    before = staged_files(staging)
    lock = try_acquire_lock_file(staging / ".job.lock")
    try:
        code, body = reset(env)
    finally:
        release_lock_file(lock, staging / ".job.lock")
    assert code == 409, body
    assert staged_files(staging) == before


def test_another_users_upload_is_not_cleared(env):
    staging = failed_upload(env, owner_id=2)
    before = staged_files(staging)
    code, body = reset(env)
    assert code == 403, body
    assert staged_files(staging) == before


def test_reset_needs_a_valid_session(env):
    staging = failed_upload(env)
    before = staged_files(staging)
    env.client.set_cookie("gear_session_id", "NOT-A-SESSION")
    code, body = reset(env)
    assert code == 401, body
    assert staged_files(staging) == before


@pytest.mark.parametrize("share", ["..", "a.b", "x y"])
def test_reset_refuses_odd_share_ids(env, share):
    staging = failed_upload(env)
    before = staged_files(staging)
    code, body = reset(env, share=share)
    assert code in (400, 404), body   # some never reach the resource (Flask routing)
    assert staged_files(staging) == before


def test_reset_of_a_missing_upload(env):
    code, body = reset(env, share="nosuchshare")
    assert code == 404
    assert body["success"] is False


# ---------------------------------------------------------------- /metadata ("Back to metadata", #1400)


def saved_metadata(env, owner_id=1):
    """A staging folder holding the metadata saved from the form, before any file is uploaded."""
    env.staging.mkdir(parents=True, exist_ok=True)
    (env.staging / "metadata.json").write_text(json.dumps({
        # template fields, as store_expression_metadata.cgi saves them
        "title": "My dataset", "summary": "What was done", "dataset_type": "microarray",
        "contact_name": "Jane Doe", "sample_taxid": "NCBI:txid10090", "device": "OBI:0002630",
        "device_description": "", "microarray_hybridization_protocol": "Protocol A",
        # stored alongside them
        "owner_id": owner_id, "dataset_uid": "DS-1", "share_uid": SHARE, "user_pii_affirmed": "1",
        "metadata_version": "2", "perform_primary_analysis": False, "dataset_format": "",
    }))
    return env.staging


def get_metadata(env, share=SHARE):
    resp = env.client.get(f"/import/dataset/{share}/metadata")
    return resp.status_code, resp.get_json()


def test_saved_metadata_is_returned_for_the_form(env):
    saved_metadata(env)
    code, body = get_metadata(env)

    assert code == 200, body
    assert body["success"] is True
    assert body["metadata"]["title"] == "My dataset"
    assert body["metadata"]["dataset_type"] == "microarray"
    assert body["metadata"]["device"] == "OBI:0002630"
    assert body["metadata"]["microarray_hybridization_protocol"] == "Protocol A"
    assert body["user_pii_affirmed"] is True


def test_only_form_fields_are_returned(env):
    """The owner and the uploader's own bookkeeping are not form fields."""
    saved_metadata(env)
    code, body = get_metadata(env)
    assert code == 200, body
    for key in ("owner_id", "dataset_uid", "share_uid", "metadata_version", "perform_primary_analysis",
                "dataset_format"):
        assert key not in body["metadata"]


def test_another_users_metadata_is_not_returned(env):
    saved_metadata(env, owner_id=2)
    code, body = get_metadata(env)
    assert code == 403, body
    assert body["success"] is False and "metadata" not in body


def test_metadata_needs_a_valid_session(env):
    saved_metadata(env)
    env.client.set_cookie("gear_session_id", "NOT-A-SESSION")
    code, body = get_metadata(env)
    assert code == 401, body
    assert "metadata" not in body


@pytest.mark.parametrize("share", ["..", "a.b", "x y"])
def test_metadata_refuses_odd_share_ids(env, share):
    saved_metadata(env)
    code, body = get_metadata(env, share=share)
    assert code in (400, 404), body   # some never reach the resource (Flask routing)
    assert not body or "metadata" not in body


def test_metadata_of_a_missing_upload(env):
    code, body = get_metadata(env, share="nosuchshare")
    assert code == 404
    assert body["success"] is False
