# Testing

This page covers the automated tests in the repository: the server-side pytest suite, which runs in CI, and the older UI suites kept for reference.

| Suite | Location | Runs in CI | Needs a live site or MySQL? |
|-------|----------|------------|------------------------------|
| **Server-side pytest suite** | `tests/python/` | Yes: `python_tests.yml` | No |
| Mocha + Playwright UI tests | `tests/legacy/test/` | Manual only (`mocha_tests.yml`) | Yes (loads pages from `devel.umgear.org` or `localhost:8080`) |
| SeleniumBase UI tests (v1 UI) | `tests/legacy/test_*.py` | No | Yes |
| Selenium runner (v1 UI) | `tests/legacy/run_tests` | No | Yes |

## Server-side pytest suite (`tests/python`)

The suite covers:

- **CGI scripts**, run against a fake database.
- **Flask API resources**, through Flask's test client, plus the helper functions inside them.
- **Upload processors** (`gear.anndata_processor`, `gear.spatial_processor`, `gear.spatialhandler`), using the real example files in `www/user_templates/`.
- **Library helpers** in `lib/gear/` (plotting, metadata validation, track hubs, job coordination, obs handling, full-text search).
- **Regressions:** tests for closed GitHub issues, one class per issue or area, so a fixed bug stays fixed.
- **Guards:** every server-side Python file parses, `openapi.yaml` validates, and relative Markdown links resolve.

### Layout

| Path | Purpose |
|------|---------|
| `conftest.py` | Puts `lib/` and `www/api/` on `sys.path`. Replaces `gear.db.MySQLDB.connect` with a fake before `geardb` is imported (see note below). Fixtures: `upload_session`, `tmp_cart`, `example_mex_tar`, `example_3tab_tar_gz`. |
| `helpers/cgi_harness.py` | `run_cgi(...)` runs a CGI in a subprocess and returns a `CGIResult` |
| `helpers/run_cgi.py` | Runner used by `run_cgi`: installs the fake `geardb`, then runs the script as `__main__` |
| `helpers/fake_geardb.py` | Spec-driven stand-in for `lib/geardb.py` that logs every SQL statement, commit and save |
| `fakes/` | Small modules swapped in with `fake_modules=`, named after the tests that use them (`accounts_*`, `cgi_acct_*`, `cgi_wb_*` for the workbench, `guards_*`, `regress_*`, ...). Most are fakes, such as a `gear.analysis` that returns a synthetic AnnData or a `requests` that never touches the network. `cgi_wb_real_analysis.py` and `regress_analysis.py` instead load the real `gear.analysis` with its root directory moved into a temporary tree, so path handling is tested against the real code. |
| `test_cgi_*.py` | CGI tests, grouped by area: uploads and upload path guards (`uploads`, `upload_guards`), collections and displays (`collections`, `layout_pages`), datasets and downloads, accounts and login (`accounts`, `account_pages`, `auth`), gene lists and search (`gene_lists_search`, `gene_list_edits`), the workbench (`analysis_info`, `workbench_steps`), comparison, small lookups (`misc_lookups`, `misc_guards`) and `regressions` |
| `test_api_*.py` | Flask resources and their helpers: aggregations, upload status (`dataset_processing`), track hub import and Gosling specs, orthologs, plotly NA groups, projectR helpers, top PCA genes, tSNE colors and helpers, spatial helpers, a group of small resources (`resources_small`: analyses, genes, HiGlass, SVG, ...) and `regressions` |
| `test_anndata_processor.py`, `test_spatial.py`, `test_job_coordination.py` | Upload processing, including cancellation when an upload is deleted mid-job, and the job lock/attempt helpers |
| `test_plotting_helpers.py`, `test_mg_plotting_helpers.py`, `test_metadata_validator.py`, `test_trackhub.py`, `test_utils_obs.py`, `test_fulltext.py`, `test_passwords.py`, `test_colorblind.py`, `test_spatial_colors.py`, `test_analysis_paths.py`, `test_dominosignal.py` | Library helpers in `lib/gear/` and the spatial service |
| `test_regressions_*.py` | Regression tests for closed issues in library code (`lib`, `metadata`, `orthology`, `plotting`) |
| `test_geardb_helpers.py` | Helpers in the real `geardb` module |
| `test_syntax.py`, `test_docs.py` | Guards |
| `requirements.txt`, `requirements-spatial.txt` | Pinned to the production versions in `docker/requirements.txt`. `requirements.txt` includes `tables` (PyTables), which `gear.orthology` needs to read the pandas HDF5 ortholog files in the orthology tests. |

> **Note:** some modules query the database when imported (for example `gear.orthology`). `conftest.py` patches `gear.db.MySQLDB.connect` so the real modules can be imported without a database or `gear.ini`.

### Running locally

Use Python 3.14, the production version:

```bash
python3.14 -m venv ~/venvs/gear-tests && source ~/venvs/gear-tests/bin/activate
pip install -r tests/python/requirements.txt          # or requirements-spatial.txt for the spatial tests
cd tests/python
python -m pytest                    # all tests; spatial ones skip if spatialdata isn't installed
python -m pytest -m "not bin_script"   # what the "core" CI job runs: everything except tests of bin/ scripts
python -m pytest -m bin_script      # only the tests of one-off bin/ scripts
python -m pytest -m spatial         # only the tests marked "spatial"
python -m pytest -m "not spatial"   # everything except the tests marked "spatial"
python -m pytest -m "not slow"      # quick run: skips the CGI tests that import scanpy
python -m pytest -n auto            # run in parallel, one worker per CPU (pytest-xdist)
python -m pytest test_cgi_downloads.py -k owner -v
```

The full suite takes about 6 minutes. Most of that is the CGI tests that import scanpy in their subprocess (the workbench steps in `test_cgi_workbench_steps.py`, comparison, weighted gene lists, and the workbench image and plot-step tests in `test_colorblind.py`), which are marked `slow`. `pytest -m "not slow"` skips them and takes about 2 minutes. Run the full suite before pushing, or select a single file or use `-k` while iterating.

The CGI tests create and remove their own directories under `www/uploads/files/` and files under `www/carts/`; both folders are gitignored.

### How CGI tests work

`run_cgi()` runs `www/cgi/<script>` in a subprocess from `www/cgi` (many scripts find `lib/` relative to that directory):

- **Parameters:** it sets `REQUEST_METHOD` and `QUERY_STRING` for `query=`, or a multipart body for `form=`/`files=`, plus `HTTP_COOKIE` for `cookies=`.
- **Fake database:** the runner puts `helpers/fake_geardb.py` into `sys.modules` as `geardb` before the script runs. That way it's used even by scripts that put the real `lib/` first on `sys.path`.
- **Other fakes:** other modules can be replaced with `fake_modules={"gear.analysis": path}`.

The fake database is configured with a JSON-style spec:

```python
from helpers.cgi_harness import run_cgi

DB = {
    "sessions": {"owner": 1, "other": 2},                       # session_id -> user id
    "layouts": [{"id": 10, "share_id": "L1", "user_id": 1}],
    "datasets": [{"id": "DS1", "share_id": "S1", "owner_id": 1, "is_downloadable": 0}],
    "sql": [{"match": "FROM note", "rows": [[1]]}],            # canned rows for matching queries
    "fail_sql": ["UPDATE layout"],                              # make matching statements raise
}

def test_other_user_cannot_rename():
    result = run_cgi("rename_layout.cgi", db=DB,
                     query={"session_id": "other", "layout_share_id": "L1", "layout_name": "X"})
    assert "own" in result.json()["error"]     # .json() also asserts exactly one JSON document
    assert not result.logged("layout.save")    # nothing was saved
    assert result.writes() == []               # no INSERT/UPDATE/DELETE was executed
```

`CGIResult` also has:

- `.status`: the HTTP status from a `Status:` header, 200 by default
- `.headers` (lower-cased names), `.body` and `.text`
- `.json_documents()`: every JSON document printed

If a script needs a `geardb` function the fake doesn't have, the fake raises an `AttributeError` naming `fake_geardb.py`. Add a small stub there.

### How in-process tests work

Tests of library code and Flask resources import the real modules directly, because `conftest.py` has already patched the database connection. They use pytest's `monkeypatch` to replace what the code under test would read from the database or disk:

- `test_anndata_processor.py` points `gear.anndata_processor.UPLOADS_BASE_DIR` at `tmp_path` and processes copies of the example archives.
- `test_api_aggregations.py` replaces `get_adata_*` with a small AnnData and calls the resource through `Flask.test_client()`.

Import individual resources (`from resources.aggregations import Aggregations`), not `www/api/api.py`: that module calls `setrlimit` and imports `gear.orthology`, which queries the database at import.

### Markers

A [marker](https://docs.pytest.org/en/stable/how-to/mark.html) tags tests so they can be selected with `-m`: `pytest -m spatial` runs only the tests marked `spatial`, and `pytest -m "not spatial"` runs everything else. Markers are registered in `tests/python/pytest.ini`, which also turns on `--strict-markers`, so an unregistered (for example misspelled) marker is an error.

There are two kinds of marker.

**Stack markers** mean "needs an optional dependency stack":

| Marker | Needs | Installed by |
|---|---|---|
| `spatial` | SpatialData, spatialdata-io | `requirements-spatial.txt` |

A test that needs a stack gets its marker and an import check, so it is skipped instead of failing where the stack isn't installed. Without the stack, a plain `pytest` still runs every core test; the core CI job runs the same, minus the `bin_script` tests. There are two ways to do this:

- **Whole module** (for example `test_spatial.py`): set `pytestmark = pytest.mark.spatial` near the top, and call `pytest.importorskip("spatialdata")` at module level.
- **Single test** in an otherwise core module (for example `test_analysis_paths.py`): decorate the test with `@pytest.mark.spatial`, and call `pytest.importorskip("spatialdata")` as the test's first line. A module-level `importorskip` would skip the core tests too.

To add a stack (for example `epigenome`):

1. Register the marker in `pytest.ini`.
2. In its test modules, set `pytestmark = pytest.mark.epigenome` and call `pytest.importorskip()` for its packages.
3. Add `requirements-epigenome.txt`, starting with `-r requirements.txt`.
4. Add a CI job that installs it and runs `pytest -m epigenome`.

The core job doesn't change.

**`slow`** is not a stack marker: the tests it tags need nothing extra and always run in CI. It marks tests that run a CGI which imports scanpy in a fresh subprocess, which takes a few seconds per test. It is only for a quick local run with `pytest -m "not slow"`. Mark a whole module with `pytestmark = pytest.mark.slow` (`test_cgi_workbench_steps.py`, `test_cgi_comparison.py`), or single tests and classes with `@pytest.mark.slow` (the weighted-list classes in `test_cgi_gene_list_edits.py`, and the workbench image and plot-step tests in `test_colorblind.py`). Add it to any new test that runs such a CGI.

**`bin_script`** tags tests that only cover a one-off script in `bin/`, such as a migration or backfill (`test_migrate_legacy_plot_types.py`, `test_backfill_dataset_assay.py`). The core CI job runs `pytest -m "not bin_script"`, so these don't run on every push. Run them locally with `pytest -m bin_script` when you change such a script, and before running it on a server. Mark the whole module with `pytestmark = pytest.mark.bin_script`. Don't use it for tests of library code that a script happens to call.

### CI

`.github/workflows/python_tests.yml` runs on push and pull request to `devel` and `main` when server-side code, docs, example files or the tests change. It can also be started by hand (`workflow_dispatch`). It has two jobs on Python 3.14:

- **core:** `pip install -r tests/python/requirements.txt`, then `pytest -n auto -m "not bin_script"`, so the `slow` tests run too and the tests of one-off `bin/` scripts are left out. Tests for optional stacks skip themselves, and the skips are listed in the summary.
- **spatial:** installs `requirements-spatial.txt`, then runs `pytest -n auto -m spatial` (only the tests marked `spatial`).

Both jobs run the tests in parallel with pytest-xdist (`-n auto`), so tests must not depend on each other or on running in a set order. A new push to the same branch or pull request cancels the run still in progress for it.

Other workflows are not test suites:

- `codeql.yml`: CodeQL scan of Actions, JavaScript and Python. CGIs are renamed to `.py` first.
- `version-js.yml` and `strip-versioning.yml`: cache-busting query strings; see the [cache busting guide](./misc/cache_busting_guide.md).

### Adding tests

- **Changing a CGI or API response:** add or update a test that covers both the success path and the error you're guarding against. Assert on `.json()`, so a script that prints two JSON objects or an empty body fails.
- **Permission checks:** always assert that a refused request made no writes (`result.writes() == []`).
- **Processors:** build small inputs in `tmp_path` or reuse the files in `www/user_templates/`. Keep each test to a few seconds.
- **Where a test goes:** a test for a bug fix goes in the matching regression file (`test_cgi_regressions.py`, `test_api_regressions.py` or `test_regressions_*.py`), with a docstring starting `Regression for #<issue>:`. Tests for hardening or new behavior go in the route's or module's own test file, next to its existing harness. A regression from a new feature can still go in a regression file.

## Legacy UI suites (`tests/legacy`)

These suites are not maintained. They're kept for reference, especially the notes on mocking with Playwright's `page.route()` and the list of planned UI tests in [tests/legacy/README.md](../../tests/legacy/README.md).

- **Mocha + Playwright** (`tests/legacy/test/*.test.js`): run with `cd tests/legacy && npm ci && npx playwright install && npm test`. API calls are mocked, but the pages are loaded from `https://devel.umgear.org`, or `http://localhost:8080` with `LOCAL=true`. `mocha_tests.yml` only runs when started by hand.
- **SeleniumBase** (`tests/legacy/test_*.py`) and the **Selenium runner** (`tests/legacy/run_tests`): written for the v1 UI and run against a live site, reading credentials from `gear.ini` `[test]`.

`www/js/playwright.config.js` and `www/js/tests-examples/` (untracked) are the unmodified output of `npm init playwright` and are not wired up.

## Test data

- `tests/data/*.xlsx`: uploader spreadsheet test cases, described in `tests/data/test_case_descriptions.txt`.
- `tests/data/gear-test.sql`: a small MySQL dump, gitignored. `bin/create_test_mysql_dump.py` builds one from given layouts.
- `www/user_templates/example_mex.tar` and `example_3tab.tar.gz`: example uploads, also used by the pytest suite.

## Linting

`ruff.toml` configures Ruff for Python (it includes `*.cgi` and excludes `bin/`). Run `ruff check lib www/api www/cgi listeners`. Ruff isn't run in CI, and the pre-commit config only runs the cache-version bump hook.

## Related documentation

- [Code map](./code_map.md): where page JS and CGIs live
- [API reference](./api_reference.md) and [OpenAPI spec](./openapi.yaml): the endpoints under test
- [Release test plan](./misc/release_test_plan.md): manual pre-release checklist
- [Setup guides](./setup/README.md)

---

Last updated: October 2026
