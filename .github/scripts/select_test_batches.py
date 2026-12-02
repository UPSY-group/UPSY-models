#!/usr/bin/env python3
"""
Select the runner OS for every test of a CI test suite, and divide the tests
into load-balanced batches.

The list of tests is read from the workflow file itself: every step in the
given job that uses ./.github/actions/run_and_check_test is one test. Such a
step must look like this:

      - name: ugrid
        if: ${{ !cancelled() && steps.compile.outcome == 'success' && contains(matrix.tests, 'ugrid') }}
        uses: ./.github/actions/run_and_check_test
        with:
          test_path: automated_testing/UPSY/component_test_ugrid
          reference_dir: ${{ matrix.reference_dir }}

i.e. the step name is the test folder name without the test prefix, and the
`if` condition checks for that same name in matrix.tests. The script checks
this, and also checks that every test folder has a step (and vice versa).

For every test, the runner OS is the one whose reference folder
(reference_linux / reference_macos) was most recently changed in git.

The tests for each OS are then divided over a number of batches, balanced
by how long each test took in recent completed runs of this workflow (read
from the GitHub Actions API). Tests without a known duration get the median
of the known ones.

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
    p.add_argument('--test-prefix', required=True, help='Prefix of the test folder names, e.g. component_test_')
    p.add_argument('--batches-per-os', type=int, required=True, help='Maximum number of batches per OS')
    p.add_argument('--max-runs', type=int, default=20, help='Maximum number of past workflow runs to search for test durations')
    return p.parse_args()


# ===== Test list =====

def read_test_steps(workflow, job, test_dir, test_prefix):
    """Return {test name: test path} for all test steps in the job, checking their format."""

    with open(workflow) as f:
        wf = yaml.safe_load(f)

    try:
        steps = wf['jobs'][job]['steps']
    except KeyError:
        sys.exit(f'Error: job "{job}" with steps not found in {workflow}')

    tests = {}
    errors = []
    for step in steps:
        if step.get('uses') != ACTION:
            continue
        name = step.get('name')
        test_path = (step.get('with') or {}).get('test_path')
        condition = str(step.get('if', ''))
        expected_path = f'{test_dir}/{test_prefix}{name}'

        if not name or not test_path:
            errors.append(f'step {step} must have a "name" and a "with: test_path"')
            continue
        if test_path != expected_path:
            errors.append(f'step "{name}": test_path should be "{expected_path}" (step name = test folder name without "{test_prefix}"), found "{test_path}"')
        if f"contains(matrix.tests, '{name}')" not in condition:
            errors.append(f"step \"{name}\": \"if\" condition must contain \"contains(matrix.tests, '{name}')\"")
        if name in tests:
            errors.append(f'step "{name}" appears more than once')
        tests[name] = test_path

    if errors:
        sys.exit('Error: invalid test steps in ' + workflow + ':\n  ' + '\n  '.join(errors))
    if not tests:
        sys.exit(f'Error: no steps using {ACTION} found in job "{job}" of {workflow}')

    return tests


def check_test_folders(tests, workflow, test_dir, test_prefix):
    """Check that every test folder in git has a step in the workflow, and vice versa."""

    out = git('ls-tree', '-d', '--name-only', 'HEAD', f'{test_dir}/')
    folders = {os.path.basename(p) for p in out.split()}
    folder_tests = {f[len(test_prefix):] for f in folders if f.startswith(test_prefix)}

    errors = []
    for name in sorted(folder_tests - tests.keys()):
        errors.append(f'test folder {test_dir}/{test_prefix}{name} has no step in {workflow}; please add one')
    for name in sorted(tests.keys() - folder_tests):
        errors.append(f'step "{name}" in {workflow} refers to a test folder that does not exist: {tests[name]}')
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


def find_durations(workflow, needed, max_runs):
    """
    Look up the duration (seconds) of the tests in recent completed runs of this workflow.
    needed: set of (os, test name) to look for. Returns {(os, test name): seconds},
    using the most recent successful run of each test.

    Understands both the current layout (one step per test, named after the test) and
    the old one (one job per test, named "<test> / run", with a step "Run test").
    """

    repo = os.environ.get('GITHUB_REPOSITORY')
    if not repo:
        print('Warning: GITHUB_REPOSITORY not set; not looking up test durations')
        return {}

    api = f'https://api.github.com/repos/{repo}/actions'
    durations = {}
    try:
        runs = api_get(f'{api}/workflows/{os.path.basename(workflow)}/runs?status=completed&per_page={max_runs}')['workflow_runs']
        for run in runs:
            page = 1
            while True:
                jobs = api_get(f'{api}/runs/{run["id"]}/jobs?per_page=100&page={page}')['jobs']
                for job in jobs:
                    os_name = job_os(job)
                    old_style_name = job['name'][:-len(' / run')] if job['name'].endswith(' / run') else None
                    for step in job.get('steps') or []:
                        if step.get('conclusion') != 'success' or not step.get('started_at') or not step.get('completed_at'):
                            continue
                        if step['name'] in ('Run test', 'Run and check test') and old_style_name:
                            key = (os_name, old_style_name)
                        else:
                            key = (os_name, step['name'])
                        if key in needed and key not in durations:
                            durations[key] = seconds_between(step['started_at'], step['completed_at'])
                if len(jobs) < 100:
                    break
                page += 1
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

    tests = read_test_steps(args.workflow, args.job, args.test_dir, args.test_prefix)
    check_test_folders(tests, args.workflow, args.test_dir, args.test_prefix)

    test_os = {name: select_os(path) for name, path in tests.items()}

    needed = {(test_os[name], name) for name in tests}
    known = find_durations(args.workflow, needed, args.max_runs)

    all_known = list(known.values())
    matrix = []
    summary = ['| Runner | Batch | Est. time | Tests |', '|---|---|---|---|']
    for os_name, os_info in OSES.items():
        names = [name for name in tests if test_os[name] == os_name]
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
