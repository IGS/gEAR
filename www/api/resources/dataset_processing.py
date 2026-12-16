"""
dataset_processing.py - Report the processing status of a dataset upload, clear a failed
upload so a corrected file can be uploaded to the same submission, and return an upload's
saved metadata so the metadata form can be filled in again.

Serves, in www/api/api.py:
  /import/dataset/<share_uid>/status     for expression, spatial, and track hub (Gosling) uploads
  /import/dataset/<share_uid>/reset      after a failed upload or processing run (#1400)
  /import/dataset/<share_uid>/metadata   for "Back to metadata" in the uploader (#1400)
"""

import json
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

import geardb
from flask import request
from flask_restful import Resource
from gear import metadata_fields as mf
from gear.utils.job_coordination import release_lock_file, try_acquire_lock_file

user_upload_file_base = Path(__file__).resolve().parents[3] / 'www' / 'uploads' / 'files'

# share_uid and the session ID become directory names, so they must be plain names (no dots or separators)
SAFE_PATH_COMPONENT = re.compile(r'[A-Za-z0-9_-]+')

def _check_process_running(status_data: dict) -> None:
    """
    Verify that the process is still running; mark as error if not.

    Args:
        status_data: The status dictionary to update if process is not running
    """
    process_id = status_data.get('process_id', -1)
    if process_id == -1:
        raise Exception("No process ID found in status data to check if process is running")

    result = subprocess.run(
        ['ps', '-p', str(process_id)],
        stdout=subprocess.DEVNULL,
        stderr=subprocess.DEVNULL
    )
    if result.returncode != 0:
        raise Exception(f"Process with ID {process_id} is not running")


def _check_job_running(status_data: dict) -> None:
    """
    Verify that the job is still running; mark as error if not.

    Args:
        status_data: The status dictionary to update if job is not running
    """
    job_id = status_data.get('job_id', -1)
    if job_id == -1:
        raise Exception("No job ID found in status data to check if job is running")

def _error_response(message: str, status_code: int) -> tuple:
    """
    Generate a standardized error response.

    Args:
        message: Error message
        status_code: HTTP status code

    Returns:
        Tuple[dict, int]: (error_response, http_status_code)
    """
    return {
        'success': False,
        'message': message,
        'status': 'error',
        'progress': 0
    }, status_code

class DatasetProcessingStatus(Resource):
    """
    Unified endpoint for checking processing status of any dataset type.
    Returns status.json contents for expression datasets, spatial datasets, or trackhubs.
    """
    def post(self, share_uid):
        """
        Get processing status for a dataset upload.

        Args:
            share_uid: The share UID for the upload

        Returns:
            Tuple[dict, int]: (status_data, http_status_code)
        """

        session_id = request.cookies.get('gear_session_id', "")
        req = request.get_json() or {}
        dataset_format = req.get("dataset_format", "")  # e.g. "expression", "spatial", "gosling"

        if not SAFE_PATH_COMPONENT.fullmatch(share_uid):
            return _error_response('Invalid share ID', 400)

        if not SAFE_PATH_COMPONENT.fullmatch(session_id):
            return _error_response('Invalid session', 401)

        user = geardb.get_user_from_session_id(session_id)
        if not user:
            return _error_response('Invalid session', 401)

        # Load status file
        staging_area = user_upload_file_base / session_id / share_uid
        status_file = staging_area / "status.json"
        if not status_file.is_file():
            return _error_response("Job status file not found", 404)

        with open(status_file, 'r') as f:
            status_data = json.load(f)

            current_status = status_data.get('status', '')

            if current_status == 'complete':
                status_data['progress'] = 100
            elif current_status == 'processing' and dataset_format not in ["gosling"]:
                # ? Remove the "gosling" check
                try:
                    _check_job_running(status_data)
                except Exception as e:
                    print(f"Error checking job status: {e}", file=sys.stderr)
                    # if it doesn't work, check for a process ID (legacy implementation)
                    try:
                        _check_process_running(status_data)
                    except Exception as e:
                        print(f"Error checking process status: {e}", file=sys.stderr)
                        # If both checks fail, we assume the process has failed
                        status_data['status'] = 'error'
                        status_data['message'] = 'The processing step failed. Please contact the gEAR team.'
                        status_data['progress'] = 0
                        return status_data, 400

        return status_data, 200


# Statuses in which an upload can be cleared: processing failed, or a file was stored but its
#  processing never started. Anything else is still being processed, or has been processed.
RESETTABLE_STATUSES = {'error', 'uploaded'}

# Kept by a reset; everything else in the staging folder belongs to the previous upload attempt
KEPT_FILES = {'metadata.json'}
JOB_LOCK_FILE = '.job.lock'

# metadata.json keys written by processing, which a new processing run sets again. ontology_terms
#  and sample_metadata_warnings are written by the #390 metadata changes, gene_mapping by #1420.
PROCESSING_METADATA_KEYS = (
    'questionable_obs_columns', 'obs_dtype_reviewed',
    'primary_variable_candidates', 'ontology_terms', 'sample_metadata_warnings',
    'gene_mapping',
)


def _problem(message: str, status_code: int) -> tuple:
    return {'success': False, 'problem': message}, status_code


def _clear_previous_upload(staging_area: Path) -> None:
    """Remove the previous upload attempt from the staging folder, keeping the metadata."""
    for entry in staging_area.iterdir():
        if entry.name in KEPT_FILES or entry.name == JOB_LOCK_FILE:
            continue
        if entry.is_dir() and not entry.is_symlink():
            shutil.rmtree(entry)
        else:
            entry.unlink()

    metadata_file = staging_area / 'metadata.json'
    metadata = json.loads(metadata_file.read_text())
    for key in PROCESSING_METADATA_KEYS:
        metadata.pop(key, None)
    metadata_file.write_text(json.dumps(metadata, indent=4))


def _owned_upload(share_uid: str) -> tuple:
    """
    Finds the current user's upload in progress.

    Returns:
        (staging_area, metadata, None) for the user's own upload, or (None, None, problem) where
        problem is the (body, status code) error response to return.
    """
    session_id = request.cookies.get('gear_session_id', "")

    if not SAFE_PATH_COMPONENT.fullmatch(share_uid):
        return None, None, _problem('Invalid share ID', 400)
    if not SAFE_PATH_COMPONENT.fullmatch(session_id):
        return None, None, _problem('Invalid session', 401)
    user = geardb.get_user_from_session_id(session_id)
    if not user:
        return None, None, _problem('Invalid session', 401)

    staging_area = user_upload_file_base / session_id / share_uid
    metadata_file = staging_area / 'metadata.json'
    if not metadata_file.is_file():
        return None, None, _problem('Upload not found', 404)

    try:
        metadata = json.loads(metadata_file.read_text())
    except (OSError, ValueError):
        return None, None, _problem('The upload\'s metadata could not be read', 500)
    if not isinstance(metadata, dict) or str(metadata.get('owner_id')) != str(user.id):
        return None, None, _problem('This upload belongs to another user', 403)

    return staging_area, metadata, None


class DatasetUploadReset(Resource):
    """
    Clears a failed upload so the user can upload a corrected file (or another format) to the same
    submission, without entering the metadata again (#1400).
    """
    def post(self, share_uid):
        staging_area, _metadata, problem = _owned_upload(share_uid)
        if problem:
            return problem

        status_file = staging_area / 'status.json'
        if status_file.is_file():
            try:
                status = json.loads(status_file.read_text()).get('status', '')
            except (OSError, ValueError, AttributeError):
                status = ''
            if status and status not in RESETTABLE_STATUSES:
                return _problem(f'The upload can\'t be cleared while its status is "{status}"', 409)

        # A worker holds this lock while it processes the upload, even if status.json lags behind
        lock_path = staging_area / JOB_LOCK_FILE
        lock = try_acquire_lock_file(lock_path)
        if lock is None:
            return _problem('The upload is still being processed', 409)
        try:
            _clear_previous_upload(staging_area)
        except OSError as e:
            print(f"Could not clear upload {share_uid}: {e}", file=sys.stderr)
            return _problem('The previous upload could not be cleared', 500)
        finally:
            release_lock_file(lock, lock_path)

        return {'success': True, 'message': 'The previous upload was cleared. Upload a corrected file.'}, 200


class DatasetUploadMetadata(Resource):
    """
    Returns the metadata saved for an upload in progress, so the uploader can fill in the metadata
    form again ("Back to metadata", #1400). Only the metadata template's fields are returned, not
    the owner or the uploader's own bookkeeping.
    """
    def get(self, share_uid):
        _staging_area, metadata, problem = _owned_upload(share_uid)
        if problem:
            return problem

        form_values = {f.name: metadata[f.name] for f in mf.FIELDS if f.name in metadata}
        return {
            'success': True,
            'metadata': form_values,
            'user_pii_affirmed': str(metadata.get('user_pii_affirmed', '')) == '1',
        }, 200
