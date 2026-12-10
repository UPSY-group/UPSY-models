#!/usr/bin/env python3
"""
Select the runner OS for every test of a CI test suite, and divide the tests
into load-balanced batches.

The list of tests is read from the workflow file itself: the steps in the given
job that use ./.github/actions/run_and_check_test. Every test has three such
steps (stage: run, diff, compare), which must look like this:

      - name: ugrid (run)
        id: ugrid
        if: ${{ !cancelled() && steps.compile.outcome == 'success' && contains(matrix.tests, 'ugrid') }}
        uses: ./.github/actions/run_and_check_test
        with:
          test_path: automated_testing/UPSY/component_test_ugrid
          reference_dir: ${{ matrix.reference_dir }}
          stage: run

      - name: ugrid (diff checksum logfiles)
        if: ${{ !cancelled() && steps.ugrid.outcome == 'success' }}
        uses: ./.github/actions/run_and_check_test
        with:
          test_path: automated_testing/UPSY/component_test_ugrid
          reference_dir: ${{ matrix.reference_dir }}
          stage: diff

      - name: ugrid (compare to reference)
        ...same as the diff step, with stage: compare

i.e. the test name (= the test folder name without its prefix, e.g.
"component_test_") is the start of every step name, the id of the run step,
and appears in the `if` conditions as shown. The script checks this, and also
checks that every test folder has its steps (and vice versa), except for the
tests listed with --not-in-ci.

For every test, the runner OS is the one whose reference folder
(reference_linux / reference_macos) was most recently changed in git.

Optionally, extra items that are not tests (e.g. "unit_tests") can be given
with --per-os-items. Each of these runs once on every OS: in whichever of that
OS's test batches has room for it, or, if that OS has no tests, in a batch of
its own. The job must contain one or more
steps for it, named "<item>" or "<item> (...)", whose `if` condition contains
contains(matrix.tests, '<item>').

The tests (and extra items) for each OS are then divided over a number of
batches, balanced by how long each one took in recent completed runs of this
workflow (read from the GitHub Actions API). Items consisting of several steps
count the total time of those steps. Tests without a known duration get the
median of the known ones.

Output (written to $GITHUB_OUTPUT): batches=<JSON list of matrix entries>, e.g.
  [{"runner": "macos-latest", "reference_dir": "reference_macos",
    "batch": "1/4", "tests": ["ugrid", "mesh_creation"], "estimated_minutes": 31}, ...]
"""

import argparse
import json
import os
import statistics
import subprocess
import sys
import urllib.request
from collections import defaultdict
from datetime import datetime

import yaml

ACTION = './.github/actions/run_and_check_test'

OSES = {
    'linux': {'runner': 'ubuntu-latest', 'reference_dir': 'reference_linux'},
    'macos': {'runner': 'macos-latest',  'reference_dir': 'reference_macos'},
}

DEFAULT_SECONDS = 600.0


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--workflow', required=True, help='Path to the workflow file, e.g. .github/workflows/UPSY_test_suite.yml')
    p.add_argument('--job', required=True, help='ID of the job in that workflow that contains the test steps')
    p.add_argument('--test-dir', required=True, help='Directory containing the test folders, e.g. automated_testing/UPSY')
    p.add_argument('--test-prefix', nargs='+', required=True, help='Prefix(es) of the test folder names, e.g. component_test_ integrated_test_')
    p.add_argument('--not-in-ci', nargs='*', default=[], help='Names of tests that are deliberately not run in CI (so have no steps)')
    p.add_argument('--batches-per-os', type=int, required=True, help='Maximum number of batches per OS')
    p.add_argument('--per-os-items', nargs='*', default=[], help='Extra items (e.g. unit_tests) to run once on every OS that has tests')
    p.add_argument('--max-runs', type=int, default=20, help='Maximum number of past workflow runs to search for test durations')
    return p.parse_args()


# ===== Test list =====

STAGES = ('run', 'diff', 'compare')


def find_test_folders(test_dir, prefixes):
    """Return {test name: test folder path} for all test folders in git (test name = folder name without its prefix)."""

    out = git('ls-tree', '-d', '--name-only', 'HEAD', f'{test_dir}/')
    folders = {}
    errors = []
    for path in out.split():
        folder = os.path.basename(path)
        prefix = next((p for p in prefixes if folder.startswith(p)), None)
        if prefix is None:
            continue
        name = folder[len(prefix):]
        if name in folders:
            errors.append(f'test folders {folders[name]} and {test_dir}/{folder} have the same test name "{name}"')
        folders[name] = f'{test_dir}/{folder}'
    if errors:
        sys.exit('Error:\n  ' + '\n  '.join(errors))
    return folders


def read_test_steps(workflow, job, folders):
    """Return {test name: test path} for all test steps in the job, checking their format."""

    with open(workflow) as f:
        wf = yaml.safe_load(f)

    try:
        steps = wf['jobs'][job]['steps']
    except KeyError:
        sys.exit(f'Error: job "{job}" with steps not found in {workflow}')

    # Group the steps by test name (= step name up to " (")
    test_steps = {}
    errors = []
    for step in steps:
        if step.get('uses') != ACTION:
            continue
        step_name = str(step.get('name', ''))
        if not step_name:
            errors.append(f'every step using {ACTION} must have a name ("<test> (run)" etc.)')
            continue
        test_steps.setdefault(step_name.split(' (')[0], []).append(step)

    tests = {}
    for name, steps_of_test in test_steps.items():
        expected_path = folders.get(name)
        if expected_path is None:
            errors.append(f'test "{name}": no test folder found for this test name')
            continue
        stages = [(step.get('with') or {}).get('stage') for step in steps_of_test]
        if sorted(stages) != sorted(STAGES):
            errors.append(f'test "{name}": should have exactly one step for each stage {", ".join(STAGES)}; found stages {stages}')

        for step in steps_of_test:
            step_name = step['name']
            stage = (step.get('with') or {}).get('stage')
            test_path = (step.get('with') or {}).get('test_path')
            condition = str(step.get('if', ''))

            if test_path != expected_path:
                errors.append(f'step "{step_name}": test_path should be "{expected_path}", found "{test_path}"')
            if stage == 'run':
                if step.get('id') != name:
                    errors.append(f'step "{step_name}": should have "id: {name}"')
                if f"contains(matrix.tests, '{name}')" not in condition:
                    errors.append(f"step \"{step_name}\": \"if\" condition must contain \"contains(matrix.tests, '{name}')\"")
            elif f"steps.{name}.outcome == 'success'" not in condition:
                errors.append(f"step \"{step_name}\": \"if\" condition must contain \"steps.{name}.outcome == 'success'\"")

        tests[name] = expected_path

    if errors:
        sys.exit('Error: invalid test steps in ' + workflow + ':\n  ' + '\n  '.join(errors))
    if not tests:
        sys.exit(f'Error: no steps using {ACTION} found in job "{job}" of {workflow}')

    return tests


def check_per_os_items(workflow, job, items):
    """Check that every extra item has at least one step that is run only when it is in matrix.tests."""

    with open(workflow) as f:
        steps = yaml.safe_load(f)['jobs'][job]['steps']

    errors = []
    for item in items:
        if not any(str(step.get('name', '')).split(' (')[0] == item and
                   f"contains(matrix.tests, '{item}')" in str(step.get('if', '')) for step in steps):
            errors.append(f"no step named \"{item}\" or \"{item} (...)\" with \"contains(matrix.tests, '{item}')\" in its \"if\" condition")
    if errors:
        sys.exit('Error: invalid steps in ' + workflow + ':\n  ' + '\n  '.join(errors))


def check_test_folders(tests, folders, not_in_ci, workflow):
    """Check that every test folder has steps in the workflow, unless it is listed as not run in CI."""

    errors = []
    for name in sorted(folders.keys() - tests.keys() - set(not_in_ci)):
        errors.append(f'test folder {folders[name]} has no steps in {workflow}; please add them '
                      f'(or, if it should not run in CI, add "{name}" to --not-in-ci)')
    for name in sorted(set(not_in_ci) - folders.keys()):
        errors.append(f'"{name}" is listed in --not-in-ci, but there is no test folder for it')
    for name in sorted(set(not_in_ci) & tests.keys()):
        errors.append(f'"{name}" is listed in --not-in-ci, but also has steps in {workflow}')
    if errors:
        sys.exit('Error:\n  ' + '\n  '.join(errors))


# ===== Runner selection =====

def git(*args):
    return subprocess.run(['git', *args], check=True, capture_output=True, text=True).stdout.strip()


def last_change(path):
    """Unix timestamp of the last commit that changed path (0 if never)."""
    out = git('log', '-1', '--format=%ct', '--', path)
    return int(out) if out else 0


def select_os(test_path):
    """OS whose reference folder was changed most recently (macOS if there are none, as before)."""
    ts_linux = last_change(f'{test_path}/{OSES["linux"]["reference_dir"]}')
    ts_macos = last_change(f'{test_path}/{OSES["macos"]["reference_dir"]}')
    if ts_linux == 0 and ts_macos == 0:
        print(f'Warning: no reference folder found for {test_path}; defaulting to macOS')
        return 'macos'
    return 'linux' if ts_linux >= ts_macos else 'macos'


# ===== Test durations from previous runs =====

def api_get(url):
    req = urllib.request.Request(url, headers={'Accept': 'application/vnd.github+json'})
    token = os.environ.get('GITHUB_TOKEN')
    if token:
        req.add_header('Authorization', f'Bearer {token}')
    with urllib.request.urlopen(req, timeout=30) as response:
        return json.load(response)


def seconds_between(start, end):
    parse = lambda s: datetime.fromisoformat(s.replace('Z', '+00:00'))
    return (parse(end) - parse(start)).total_seconds()


def job_os(job):
    labels = ' '.join(job.get('labels') or []) + ' ' + job.get('name', '')
    if 'macos' in labels:
        return 'macos'
    if 'ubuntu' in labels or 'linux' in labels:
        return 'linux'
    return None


def step_item(job, step, items, prefixes):
    """
    Name of the test/item that a step of a previous run belongs to (None if none).

    Current layout: a step named "<item>" or "<item> (...)", e.g. "ugrid" or "unit_tests (perf)".
    Old layout (before tests were batched), so that balancing works from the first run:
      - one job per test, named "<test> / run" (sometimes incl. the folder prefix), with a step
        "Run test" / "Run and check test";
      - unit test jobs named "unit_tests / <os>-dev|perf"; the perf build is compiled only
        for the unit tests, so its compile step counts towards them as well.
    """
    job_name, name = job['name'], step['name']

    item = name.split(' (')[0]
    if item in items:
        return item

    if job_name.endswith(' / run') and name in ('Run test', 'Run and check test'):
        test = job_name[:-len(' / run')]
        prefix = next((p for p in prefixes if test.startswith(p)), '')
        return test[len(prefix):]

    if job_name.startswith('unit_tests / '):
        if name in ('Run unit tests', 'Check unit tests') or (name.startswith('Compile') and job_name.endswith('-perf')):
            return 'unit_tests'

    return None


def find_durations(workflow, needed, max_runs, prefixes):
    """
    Look up the duration (seconds) of the tests in recent completed runs of this workflow.
    needed: set of (os, item name) to look for. Returns {(os, item name): seconds},
    using the most recent run in which all steps of that item succeeded. An item may
    consist of several steps (e.g. the unit tests), whose durations are added up.
    """

    repo = os.environ.get('GITHUB_REPOSITORY')
    if not repo:
        print('Warning: GITHUB_REPOSITORY not set; not looking up test durations')
        return {}

    items = {name for _, name in needed}
    api = f'https://api.github.com/repos/{repo}/actions'
    durations = {}
    try:
        runs = api_get(f'{api}/workflows/{os.path.basename(workflow)}/runs?status=completed&per_page={max_runs}')['workflow_runs']
        for run in runs:
            run_totals = defaultdict(float)
            run_failed = set()
            page = 1
            while True:
                jobs = api_get(f'{api}/runs/{run["id"]}/jobs?per_page=100&page={page}')['jobs']
                for job in jobs:
                    for step in job.get('steps') or []:
                        item = step_item(job, step, items, prefixes)
                        if item is None:
                            continue
                        key = (job_os(job), item)
                        if step.get('conclusion') == 'success' and step.get('started_at') and step.get('completed_at'):
                            run_totals[key] += seconds_between(step['started_at'], step['completed_at'])
                        elif step.get('conclusion') in ('failure', 'cancelled', 'timed_out'):
                            run_failed.add(key)
                if len(jobs) < 100:
                    break
                page += 1
            for key, seconds in run_totals.items():
                if key in needed and key not in run_failed and key not in durations:
                    durations[key] = seconds
            if needed <= durations.keys():
                break
    except Exception as e:  # never fail the test suite just because timings are unavailable
        print(f'Warning: could not look up test durations from previous runs ({e}); using what was found so far')

    return durations


# ===== Load balancing =====

def balance(durations, n_batches):
    """Longest-processing-time-first: give each test (longest first) to the currently shortest batch."""
    batches = [{'tests': [], 'seconds': 0.0} for _ in range(n_batches)]
    for name, seconds in sorted(durations.items(), key=lambda kv: (-kv[1], kv[0])):
        batch = min(batches, key=lambda b: b['seconds'])
        batch['tests'].append(name)
        batch['seconds'] += seconds
    return batches


def main():
    args = parse_args()

    folders = find_test_folders(args.test_dir, args.test_prefix)
    tests = read_test_steps(args.workflow, args.job, folders)
    check_test_folders(tests, folders, args.not_in_ci, args.workflow)
    check_per_os_items(args.workflow, args.job, args.per_os_items)
    overlap = set(args.per_os_items) & tests.keys()
    if overlap:
        sys.exit(f'Error: {", ".join(sorted(overlap))} is both a test and a per-OS item')

    test_os = {name: select_os(path) for name, path in tests.items()}

    # Every OS runs each of the extra items (in a batch of their own if that OS has no tests)
    items_per_os = {os_name: [name for name in tests if test_os[name] == os_name] + args.per_os_items for os_name in OSES}

    needed = {(os_name, name) for os_name, names in items_per_os.items() for name in names}
    known = find_durations(args.workflow, needed, args.max_runs, args.test_prefix)

    all_known = list(known.values())
    matrix = []
    summary = ['| Runner | Batch | Est. time | Tests |', '|---|---|---|---|']
    for os_name, os_info in OSES.items():
        names = items_per_os[os_name]
        if not names:
            continue

        known_here = [s for (o, _), s in known.items() if o == os_name]
        fallback = statistics.median(known_here or all_known or [DEFAULT_SECONDS])
        estimates = {name: known.get((os_name, name), fallback) for name in names}
        unknown = [name for name in names if (os_name, name) not in known]
        if unknown:
            print(f'No previous duration found on {os_name} for: {", ".join(unknown)}; assuming {fallback / 60:.0f} min')

        n = min(args.batches_per_os, len(names))
        for i, batch in enumerate(balance(estimates, n), start=1):
            entry = {
                'runner': os_info['runner'],
                'reference_dir': os_info['reference_dir'],
                'batch': f'{i}/{n}',
                'tests': batch['tests'],
                'estimated_minutes': round(batch['seconds'] / 60),
            }
            matrix.append(entry)
            summary.append(f'| {entry["runner"]} | {entry["batch"]} | {entry["estimated_minutes"]} min | {", ".join(entry["tests"])} |')

    print('\n'.join(summary))
    print(json.dumps(matrix, indent=2))

    if 'GITHUB_STEP_SUMMARY' in os.environ:
        with open(os.environ['GITHUB_STEP_SUMMARY'], 'a') as f:
            f.write('### Test batches\n\n' + '\n'.join(summary) + '\n')
    if 'GITHUB_OUTPUT' in os.environ:
        with open(os.environ['GITHUB_OUTPUT'], 'a') as f:
            f.write(f'batches={json.dumps(matrix)}\n')


if __name__ == '__main__':
    main()
