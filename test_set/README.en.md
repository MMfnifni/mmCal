# mmCal public CLI black box

[日本語](README.md) / [Internal tests and coverage review](../docs/testing.ja.md)

Tests public syntax, exact output, numerical values, errors, definitions and history. The runner reads the files under `cases/` registered in `suites.json`. Use `--list` for live input and session counts.

## Running tests

From the repository root:

```powershell
py test_set/tester.py --list
py test_set/tester.py --exe .\build\x64\Release\mmCal.exe
py test_set/tester.py --exe .\build\x64\Release\mmCal.exe --group calculus --timings
py test_set/tester.py --exe .\build\x64\Release\mmCal.exe --suite integration_definite
py test_set/runner_tests.py
py test_set/cli_automation_tests.py --exe .\build\x64\Release\mmCal.exe
```

Listing computes live input/session counts and needs no executable. Repeated group/suite selectors form a union, executing each suite once. Unknown selectors and missing registered files exit with code 2. Explicit files or globs are also supported, but cannot be combined with group/suite selectors:

```powershell
py test_set/tester.py --exe .\build\x64\Release\mmCal.exe 'test_set/cases/integration_*.txt'
```

Executable resolution uses `--exe`, `MMCAL_EXE`, then common build directories, including the Linux CMake CLI path `build/mmCal.out`. Timeout is in seconds per process.

Each mmCal process runs in its own temporary directory. Files written by a relative `Export` path are removed with the directory when the process finishes. This keeps test output separate from files with the same name in the caller's directory.

## Corpus

| Suite/file stem under `cases/` | Group |
|---|---|
| `language_runtime` | `language` |
| `arithmetic_algebra` | `algebra` |
| `arrays_linear_algebra` | `algebra` |
| `statistics` | `functions` |
| `approximation_certification` | `certification` |
| `differentiation` | `calculus` |
| `integration_primitives` | `calculus` |
| `integration_definite` | `calculus` |
| `numerical_calculus` | `calculus` |
| `limits_series` | `calculus` |
| `solver` | `algebra` |
| `special_functions` | `functions` |
| `plot_geometry` | `geometry` |
| `domain_semantics` | `semantics` |
| `errors` | `language` |
| `composition` | `session` |

Saved results and stateful composition belong in `composition` where appropriate. Do not split a sequence using function-name matching alone. Register new files in `suites.json`; default execution uses only this catalog.

## Sessions and comparison

```text
# @session --fix 15 --angle Deg
expression ==> expected
expression => expected
expression =>> expected
```

Each session starts a new process and preserves input order, definitions, history and angle settings within that process. `# @args` is supported only before inputs. Exact comparison allows spacing and line breaks between tokens, keeping `a b` distinct from `ab` and preserving spaces in strings. Strict and loose numerical comparisons use relative tolerances 1e-10 and 1e-6, both with absolute tolerance 1e-10.

With `# @session --eval`, each expression runs in its own process. This supplies a definite end of input for unclosed delimiters and strings and checks the diagnostic and exit status.

Use an error type or `ErrorType: message` for classification/message contracts. Generic `Error` is supported but rejects `InternalError`; the current corpus contains no generic `Error` expectations. Malformed input, empty files, no active cases, abnormal process exits and protocol errors cannot produce a successful run. `skip` removes that input from evaluation, so it must not be used for setup needed by later rows.

`--timings [N]` prints the slowest files and sessions. CLI automation independently checks eval/batch protocols, stdout/stderr, exit codes, held warnings, continuation and resource stops.

## Updating expectations

Check values, necessary domains, reasons for held results, mathematical equivalence and behavior after reparsing before updating an expected output. See the [full review](../docs/testing.ja.md) for the coverage analysis.
