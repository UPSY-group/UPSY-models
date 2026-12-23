#!/usr/bin/env python3
"""
Run one or more UPSY/UFEMISM tests and compare their results to the reference.

This does what CI does for a test (run, then compare to the reference folder for
this OS), without touching the reference folders (unlike update_references.csh).

Usage:
    python3 automated_testing/run_and_compare_test.py <test> [<test> ...] [options]
    python3 automated_testing/run_and_compare_test.py --list

<test> can be the full test folder name (integrated_test_MISMIP_mod_small), the
name without its prefix (MISMIP_mod_small), or a path to the test folder.

Options:
    --list               List the available tests and exit
    --skip-run           Don't run the test; only compare existing results
    --reference-dir DIR  Reference folder to compare against (default: reference_macos
                         on macOS, reference_linux on Linux)
    --quiet              Don't stream the test output (it is always written to
                         <test>/results/run_and_compare_test.log)
    --context N          Lines of context around the first checksum logfile
                         deviation (default: 3)

What it does, per test:
    1. Deletes <test>/results_checksum (the reduction to checksums refuses to
       overwrite an existing one, which would leave stale checksums to compare),
       then runs <test>/test_script.csh from the repository root, with the environment
       variables that automated_testing/<UPSY|UFEMISM>/update_references.csh sets
       (read from that script, so they stay in sync), and with the repository root
       prepended to PATH (so the UFEMISM_program copied there by
       compile_UFEMISM.csh is found).
    2. Checks the run output for signs of a crash (the test scripts' own exit status
       is that of the last command, usually the reduction to checksums, so it does
       not reflect model crashes).
    3. Runs compare_program_info.py and compare_all_netcdfs_in_test_folder.py
       against the reference folder, like CI does.
    4. If the results differ, shows the first deviating line of each checksum
       logfile (<test>/results/checksum_logfile*.txt vs the reference).

The exit status is 0 if all tests passed, 1 otherwise.

Requires the netCDF4 Python package (for the comparison scripts).
"""

import argparse
import os
import platform
import re
import shutil
import subprocess
import sys
from typing import List, Optional, Tuple

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TESTING_DIR = os.path.join(REPO_ROOT, 'automated_testing')
COMPONENTS = ('UPSY', 'UFEMISM')
TEST_PREFIXES = ('integrated_test_', 'component_test_')
LOG_NAME = 'run_and_compare_test.log'   # .log, not .txt: update_references.csh copies results/*.txt to the reference

# Patterns in the run output that indicate a crash
CRASH_PATTERNS = (
    'ERROR STOP',
    'Error termination',
    'PETSC ERROR',
    'Segmentation fault',
    'Segmentation Violation',
    'MPI_ABORT',
    'exited on signal',
    'has exited due to process',
)

# Colours only when writing to a terminal
if sys.stdout.isatty():
    GREEN, RED, BLUE, RESET = '\033[0;32m', '\033[0;31m', '\033[0;34m', '\033[0m'
else:
    GREEN = RED = BLUE = RESET = ''

# Keep this script's output in order with that of the scripts it calls
sys.stdout.reconfigure(line_buffering=True)


# ---------------------------------------------------------------------------
# Finding tests
# ---------------------------------------------------------------------------

def list_tests() -> List[Tuple[str, str]]:
    """Return (component, test folder name) for all tests that have a test_script.csh."""
    tests = []
    for component in COMPONENTS:
        component_dir = os.path.join(TESTING_DIR, component)
        for name in sorted(os.listdir(component_dir)):
            if os.path.isfile(os.path.join(component_dir, name, 'test_script.csh')):
                tests.append((component, name))
    return tests


def find_test(name: str) -> Tuple[str, str]:
    """Return (component, absolute test folder) for the given test name or path."""

    # A path to the test folder
    path = os.path.abspath(name)
    if os.path.isfile(os.path.join(path, 'test_script.csh')):
        component = os.path.basename(os.path.dirname(path))
        if component not in COMPONENTS:
            raise ValueError(f'Test folder "{name}" is not inside automated_testing/UPSY or automated_testing/UFEMISM')
        return component, path

    # A test folder name, with or without prefix
    name = os.path.basename(os.path.normpath(name))
    candidates = [name] + [prefix + name for prefix in TEST_PREFIXES]
    matches = [(component, test) for component, test in list_tests() if test in candidates]
    if not matches:
        raise ValueError(f'Could not find test "{name}" (use --list to see the available tests)')
    if len(matches) > 1:
        raise ValueError(f'Test name "{name}" is ambiguous: ' +
                         ', '.join(f'{c}/{t}' for c, t in matches))
    component, test = matches[0]
    return component, os.path.join(TESTING_DIR, component, test)


def default_reference_dir() -> str:
    system = platform.system()
    if system == 'Darwin':
        return 'reference_macos'
    if system == 'Linux':
        return 'reference_linux'
    raise RuntimeError(f'Unsupported OS "{system}"; specify --reference-dir')


# ---------------------------------------------------------------------------
# Running a test
# ---------------------------------------------------------------------------

def test_environment(component: str) -> dict:
    """Environment for running a test: the current environment, plus the setenv
    lines from automated_testing/<component>/update_references.csh, plus the
    repository root prepended to PATH."""

    env = dict(os.environ)

    script = os.path.join(TESTING_DIR, component, 'update_references.csh')
    with open(script) as f:
        for line in f:
            m = re.match(r'^\s*setenv\s+(\w+)\s+(.*?)\s*$', line)
            if m:
                value = m.group(2)
                if len(value) >= 2 and value[0] == value[-1] and value[0] in '"\'':
                    value = value[1:-1]
                env[m.group(1)] = value

    env['PATH'] = REPO_ROOT + os.pathsep + env.get('PATH', '')
    return env


def run_test(component: str, test_dir: str, quiet: bool) -> Tuple[bool, List[str]]:
    """Run the test script. Returns (no crash detected, output lines)."""

    env = test_environment(component)
    for name in ('PETSC_OPTIONS', 'OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS'):
        if name in env and name not in os.environ:
            print(f'  {name}={env[name]}')

    # The reduction to checksums at the end of the test script refuses to overwrite
    # an existing results_checksum folder, so remove it to avoid comparing stale results
    checksum_dir = os.path.join(test_dir, 'results_checksum')
    if os.path.isdir(checksum_dir):
        print(f'  Removing {os.path.relpath(checksum_dir, REPO_ROOT)}')
        shutil.rmtree(checksum_dir)

    test_script = os.path.relpath(os.path.join(test_dir, 'test_script.csh'), REPO_ROOT)
    process = subprocess.Popen(['csh', test_script], cwd=REPO_ROOT, env=env,
                               stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                               text=True, errors='replace')
    lines = []
    assert process.stdout is not None
    for line in process.stdout:
        lines.append(line)
        if not quiet:
            sys.stdout.write(line)
            sys.stdout.flush()
    process.wait()

    # Save the output (the test script removes results/ at its start, so only now)
    results_dir = os.path.join(test_dir, 'results')
    if os.path.isdir(results_dir):
        with open(os.path.join(results_dir, LOG_NAME), 'w') as f:
            f.writelines(lines)

    crash_lines = [l.rstrip() for l in lines if any(p in l for p in CRASH_PATTERNS)]
    if crash_lines:
        print(f'{RED}  Signs of a crash in the test output:{RESET}')
        for l in crash_lines[:10]:
            print(f'    {l}')
        if quiet:
            print('  Last lines of the test output:')
            for l in lines[-30:]:
                print(f'    {l.rstrip()}')
        return False, lines

    return True, lines


# ---------------------------------------------------------------------------
# Comparing to the reference
# ---------------------------------------------------------------------------

def run_comparison_script(script_name: str, test_dir: str, reference_dir: str) -> bool:
    script = os.path.join(TESTING_DIR, script_name)
    result = subprocess.run([sys.executable, script, test_dir, reference_dir], cwd=REPO_ROOT)
    return result.returncode == 0


# Header lines of a checksum logfile (written by create_checksum_logfile in
# checksum_mod.f90); skipped when looking for the first deviation, since e.g. the git
# commit hash always differs (compare_program_info.py already shows these)
CHECKSUM_HEADER = re.compile(r'^\s*(-= Checksum logfile =-|Git commit hash|has uncommitted changes|'
                             r'PETSc version|NetCDF version|OpenMPI version|Compiler)')


def strip_checksum_header(lines: List[str]) -> Tuple[int, List[str]]:
    """Return (number of header lines, the lines after the header)."""
    n = 0
    while n < len(lines) and CHECKSUM_HEADER.match(lines[n]):
        n += 1
    return n, lines[n:]


def checksum_logfiles(folder: str) -> List[str]:
    if not os.path.isdir(folder):
        return []
    return sorted(f for f in os.listdir(folder)
                  if f.startswith('checksum_logfile') and f.endswith('.txt'))


def show_first_checksum_deviations(test_dir: str, reference_dir: str, context: int) -> None:
    """For each checksum logfile, show the first line where results and reference differ."""

    dir_ref = os.path.join(test_dir, reference_dir)
    dir_mod = os.path.join(test_dir, 'results')
    files_ref = checksum_logfiles(dir_ref)
    files_mod = checksum_logfiles(dir_mod)

    if not files_ref and not files_mod:
        print('  No checksum logfiles found.')
        return
    if files_ref != files_mod:
        print(f'  Different sets of checksum logfiles: reference {files_ref}, results {files_mod}')

    for fname in sorted(set(files_ref) & set(files_mod)):
        with open(os.path.join(dir_ref, fname), errors='replace') as f:
            n_head_ref, lines_ref = strip_checksum_header(f.read().splitlines())
        with open(os.path.join(dir_mod, fname), errors='replace') as f:
            n_head_mod, lines_mod = strip_checksum_header(f.read().splitlines())

        first = next((i for i, (a, b) in enumerate(zip(lines_ref, lines_mod)) if a != b), None)
        if first is None:
            if len(lines_ref) == len(lines_mod):
                print(f'  {fname}: identical (apart from the header)')
            else:
                print(f'  {fname}: identical for the first {min(len(lines_ref), len(lines_mod))} checksums, '
                      f'but reference has {len(lines_ref)} and results {len(lines_mod)}')
            continue

        i1 = max(0, first - context)
        print(f'  {fname}: first deviation at line {first + n_head_mod + 1} (results)')
        print(f'    reference ({reference_dir}):')
        for i in range(i1, min(len(lines_ref), first + context + 1)):
            print(f'    {">" if i == first else " "} {i + n_head_ref + 1:7d}  {lines_ref[i]}')
        print('    results:')
        for i in range(i1, min(len(lines_mod), first + context + 1)):
            print(f'    {">" if i == first else " "} {i + n_head_mod + 1:7d}  {lines_mod[i]}')


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def run_and_compare(name: str, args) -> Optional[bool]:
    try:
        component, test_dir = find_test(name)
    except ValueError as e:
        print(f'{RED}ERROR: {e}{RESET}')
        return None

    test_label = f'{component}/{os.path.basename(test_dir)}'
    print(f'{GREEN}=== {BLUE}{test_label}{GREEN} ==={RESET}')

    if not os.path.isdir(os.path.join(test_dir, args.reference_dir)):
        print(f'{RED}ERROR: no {args.reference_dir} folder for {test_label}{RESET}')
        return None

    if not args.skip_run:
        print(f'{GREEN}Running {test_label}...{RESET}')
        ok, _ = run_test(component, test_dir, args.quiet)
        if not ok:
            return False

    if not os.path.isdir(os.path.join(test_dir, 'results_checksum')):
        print(f'{RED}ERROR: no results_checksum folder for {test_label} (did the test run?){RESET}')
        return False

    print(f'{GREEN}Comparing {test_label} to {args.reference_dir}...{RESET}')
    ok_info = run_comparison_script('compare_program_info.py', test_dir, args.reference_dir)
    ok_data = run_comparison_script('compare_all_netcdfs_in_test_folder.py', test_dir, args.reference_dir)

    if not ok_data:
        print(f'{GREEN}First deviations in the checksum logfiles:{RESET}')
        show_first_checksum_deviations(test_dir, args.reference_dir, args.context)

    return ok_info and ok_data


def main() -> int:
    parser = argparse.ArgumentParser(
        description='Run UPSY/UFEMISM tests and compare their results to the reference.')
    parser.add_argument('tests', nargs='*', help='test folder names (with or without prefix) or paths')
    parser.add_argument('--list', action='store_true', help='list the available tests and exit')
    parser.add_argument('--skip-run', action='store_true', help="don't run the tests; only compare existing results")
    parser.add_argument('--reference-dir', default=None, help='reference folder to compare against')
    parser.add_argument('--quiet', action='store_true', help="don't stream the test output")
    parser.add_argument('--context', type=int, default=3,
                        help='lines of context around the first checksum logfile deviation')
    args = parser.parse_args()

    if args.reference_dir is None:
        args.reference_dir = default_reference_dir()

    if args.list:
        for component, test in list_tests():
            has_ref = os.path.isdir(os.path.join(TESTING_DIR, component, test, args.reference_dir))
            print(f'{component:8s} {test:60s} {"" if has_ref else "(no " + args.reference_dir + ")"}')
        return 0

    if not args.tests:
        parser.print_usage()
        return 2

    outcomes = [(name, run_and_compare(name, args)) for name in args.tests]

    print(f'{GREEN}=== Summary ==={RESET}')
    for name, ok in outcomes:
        if ok is True:
            print(f'  {GREEN}PASSED{RESET}  {name}')
        elif ok is False:
            print(f'  {RED}FAILED{RESET}  {name}')
        else:
            print(f'  {RED}ERROR {RESET}  {name}')

    return 0 if all(ok is True for _, ok in outcomes) else 1


if __name__ == '__main__':
    sys.exit(main())
