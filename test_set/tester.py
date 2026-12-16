# mmCalの外部検査用の実行器。
# Python 3.7以降を使用し，WindowsとPOSIXに対応する。

from __future__ import print_function

import argparse
import datetime
from decimal import Decimal
import glob
import json
import math
import os
from pathlib import Path
import re
import shlex
import subprocess
import sys
import tempfile
import time

ABS_EPS = Decimal("1e-10")
REL_EPS_STRICT = Decimal("1e-10")
REL_EPS_LOOSE = Decimal("1e-6")

ERROR_TYPES = (
    "SyntaxError", "ResourceLimitError", "DomainError", "TypeError", "NameError",
    "OverflowError", "EvaluationError", "InternalError"
)
PUBLIC_ERROR_TYPES = tuple(name for name in ERROR_TYPES if name != "InternalError")


class RunnerProtocolError(RuntimeError):
    pass

# 現在の通信形式はIn[n]>とOut[n]>である。従来の外部検査では，
# 一部のビルドがIn [n]>を使ったため，添字の前後の空白を許容する。
# これにより，従来の検査対象にも同じ実行器を使用できる。
PROMPT_RE = re.compile(r"(?:^|\n)In\s*\[\s*\d+\s*\]>[ \t]*")
OUT_RE = re.compile(r"(?:^|\n)Out\s*\[\s*\d+\s*\]>[ \t]*")


def script_dir():
    return Path(__file__).resolve().parent


def find_executable(explicit=None):
    if explicit:
        path = Path(explicit).expanduser().resolve()
        if path.is_file():
            return str(path)
        raise RuntimeError("mmCal executable not found: {}".format(path))

    env = os.environ.get("MMCAL_EXE")
    if env:
        path = Path(env).expanduser().resolve()
        if path.is_file():
            return str(path)
        raise RuntimeError("MMCAL_EXE does not exist: {}".format(path))

    base = script_dir()

    # test/_set や test_set 配下からでもプロジェクト本体の最新buildを先に探す。
    # cwdのmmCal.exeは古いコピーである可能性があるため最後に回す。
    search_roots = []
    current = base
    for _ in range(5):
        if current not in search_roots:
            search_roots.append(current)
        if current.parent == current:
            break
        current = current.parent

    candidates = []
    for root in search_roots:
        candidates.extend([
            root / "x64" / "Release" / "mmCal.exe",
            root / "build" / "x64" / "Release" / "mmCal.exe",
            root / "build" / "Release" / "mmCal.exe",
            root / "build" / "mmCal.exe",
            root / "x64" / "Release" / "mmCal",
            root / "build" / "x64" / "Release" / "mmCal",
            root / "build" / "Release" / "mmCal",
            root / "build" / "mmCal",
            root / "build" / "mmCal.out",
            root / "build" / "linux" / "Release" / "mmCal.out",
        ])
    candidates.extend([Path.cwd() / "mmCal.exe", Path.cwd() / "mmCal", Path.cwd() / "mmCal.out"])

    seen = set()
    for path in candidates:
        key = str(path)
        if key in seen:
            continue
        seen.add(key)
        if path.is_file():
            return str(path.resolve())

    raise RuntimeError(
        "mmCal executable was not found. Use --exe PATH or set MMCAL_EXE."
    )


def parse_test_sessions(path, text):
    """# @session [ARGS...] ごとに独立したプロセスを起動するための入力を読む。

    定義・角度・履歴はセッション内に保持する。# @args はケース開始前に限る。
    """
    sessions = []
    startup_args = []
    cases = []

    def flush_session():
        nonlocal startup_args, cases
        if cases:
            sessions.append((startup_args, cases))
        startup_args = []
        cases = []

    for line_number, raw in enumerate(text.splitlines(), 1):
        line = raw.strip()
        if not line:
            continue

        if line == "# @session" or line.startswith("# @session "):
            flush_session()
            arg_text = line[len("# @session"):].strip()
            startup_args = shlex.split(arg_text, posix=(os.name != "nt")) if arg_text else []
            continue

        if line.startswith("# @args "):
            if cases:
                raise RuntimeError(
                    "{}:{}: # @args must precede cases in a session; use # @session for a new isolated session"
                    .format(path, line_number)
                )
            startup_args = shlex.split(line[len("# @args "):], posix=(os.name != "nt"))
            continue

        if line.startswith("#"):
            continue

        if "==>" in line:
            expr, expected = map(str.strip, line.split("==>", 1))
            mode = "exact"
        elif "=>>" in line:
            expr, expected = map(str.strip, line.split("=>>", 1))
            mode = "loose"
        elif "=>" in line:
            expr, expected = map(str.strip, line.split("=>", 1))
            mode = "strict"
        else:
            raise RuntimeError(
                "{}:{}: expected '==>', '=>' or '=>>'".format(path, line_number)
            )

        if not expr or not expected:
            raise RuntimeError("{}:{}: missing expression or expectation".format(path, line_number))
        cases.append((line_number, expr, expected, mode))

    flush_session()
    return sessions


def parse_test_text(path, text):
    """後方互換の単一セッション用解析補助。"""
    sessions = parse_test_sessions(path, text)
    if not sessions:
        return [], []
    if len(sessions) != 1:
        raise RuntimeError("{}: contains multiple # @session groups".format(path))
    return sessions[0]


def preload_test_files(test_files):
    loaded = []
    for path in test_files:
        text = path.read_text(encoding="utf-8-sig")
        sessions = parse_test_sessions(path, text)
        if not sessions:
            raise RuntimeError("{}: contains no test cases".format(path))
        loaded.append((path, sessions))
    return loaded


def run_process(command, timeout, **kwargs):
    # 相対パスの出力を呼び出し元や並列実行中の別プロセスと共有しない。
    with tempfile.TemporaryDirectory(prefix="mmcal-blackbox-") as directory:
        return subprocess.run(
            command, cwd=directory, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
            encoding="utf-8", timeout=timeout, **kwargs)


def run_session(executable, startup_args, cases, timeout):
    if "--eval" in startup_args:
        options = [arg for arg in startup_args if arg != "--eval"]
        responses = []
        for _, expression, _, _ in cases:
            process = run_process([executable] + options + ["--eval", expression],
                                  timeout, stdin=subprocess.DEVNULL)
            output = process.stdout.strip()
            diagnostic = process.stderr.strip()
            error = first_error_type(diagnostic)
            expected_code = 0
            if error in ("SyntaxError", "ResourceLimitError"):
                expected_code = 3
            elif error == "InternalError":
                expected_code = 5
            elif error:
                expected_code = 4
            if process.returncode != expected_code or first_error_type(output) or (error and output):
                raise RunnerProtocolError(
                    "Invalid --eval response for {!r}: exit {}, stdout {!r}, stderr {!r}"
                    .format(expression, process.returncode, output, diagnostic))
            responses.append((output, diagnostic if error else output))
        return responses, 0, ""

    payload = "\n".join(case[1] for case in cases)
    if payload:
        payload += "\n"

    process = run_process([executable] + startup_args, timeout, input=payload)

    stdout = process.stdout.replace("\r\n", "\n").replace("\r", "\n")
    stderr = process.stderr.replace("\r\n", "\n").replace("\r", "\n")
    parts = PROMPT_RE.split(stdout)

    # parts[0]は起動表示である。N個の入力に対して通常はN+1個のプロンプトを出す。
    # これは，EOFを検出する前に次のプロンプトを表示するためである。
    exits = cases and re.fullmatch(r"(?:Exit\s*\[\s*\]|:exit|:quit)", cases[-1][1])
    expected_prompts = len(cases) + (0 if exits else 1)
    if len(parts) - 1 != expected_prompts:
        preview = stdout[:1200]
        if len(stdout) > len(preview):
            preview += "\n... (stdout truncated)"
        err_preview = stderr[:600]
        if len(stderr) > len(err_preview):
            err_preview += "\n... (stderr truncated)"
        raise RunnerProtocolError(
            "REPL output could not be segmented: {} cases, {} prompts\n"
            "Check the selected executable and prompt format.\nstdout preview:\n{}\nstderr preview:\n{}"
            .format(len(cases), max(0, len(parts) - 1), preview, err_preview)
        )

    responses = []
    for index in range(len(cases)):
        chunk = parts[index + 1].strip()
        matches = list(OUT_RE.finditer(chunk))
        if len(matches) > 1:
            raise RunnerProtocolError("Multiple Out labels for input {!r}".format(cases[index][1]))
        if matches:
            responses.append((chunk[matches[0].end():].strip(), chunk))
        else:
            responses.append((chunk, chunk))

    return responses, process.returncode, stderr


def unquote(text):
    text = text.strip()
    if len(text) >= 2 and text[0] == '"' and text[-1] == '"':
        try:
            return json.loads(text)
        except json.JSONDecodeError:
            # A symbolic expression can start and end with different string literals.
            return None
    return None


def first_error_line(text):
    return text.strip().split("\n", 1)[0].strip()


def first_error_type(text):
    first = first_error_line(text)
    for name in ERROR_TYPES:
        if first.startswith(name + ":"):
            return name
    return None


def parse_real(text):
    text = text.strip()
    if re.match(r"^[+-]?\d+/\d+$", text):
        numerator, denominator = text.split("/")
        return Decimal(numerator) / Decimal(denominator)
    return Decimal(text)


def parse_complex(text):
    if re.search(r"[\d.]\s+[\d.eE]", text):
        raise ValueError("separate numeric tokens")
    s = re.sub(r"\s+", "", text)
    if s in ("I", "+I"):
        return Decimal(0), Decimal(1)
    if s == "-I":
        return Decimal(0), Decimal(-1)

    # 絶対値を明示した純虚数。
    m = re.match(r"^([+-]?)(\d+(?:\.\d*)?|\.\d+|\d+/\d+)(?:[eE]([+-]?\d+))?I$", s)
    if m:
        sign = -1 if m.group(1) == "-" else 1
        mag_text = m.group(2)
        if m.group(3) is not None:
            mag_text += "e" + m.group(3)
        return Decimal(0), sign * parse_real(mag_text)

    # 指数に属さない最後の符号で，実部と虚部を分ける。
    split_at = None
    for index in range(1, len(s) - 1):
        if s[index] in "+-" and s[index - 1] not in "eE":
            split_at = index
    if split_at is not None and s.endswith("I"):
        real_text = s[:split_at]
        imag_text = s[split_at:-1]
        if imag_text in ("+", "-"):
            imag_text += "1"
        return parse_real(real_text), parse_real(imag_text)

    raise ValueError("not a complex literal")


def numeric_equal(a, b, rel_eps):
    if a.is_nan() or b.is_nan():
        return False
    if a.is_infinite() or b.is_infinite():
        return a == b
    diff = abs(a - b)
    scale = max(abs(a), abs(b))
    return diff <= ABS_EPS + rel_eps * scale


def split_top_level(inner):
    result = []
    depth = 0
    token = []
    in_string = False
    escape = False
    for ch in inner:
        if in_string:
            token.append(ch)
            if escape:
                escape = False
            elif ch == "\\":
                escape = True
            elif ch == '"':
                in_string = False
            continue
        if ch == '"':
            in_string = True
            token.append(ch)
        elif ch in "{[(":
            depth += 1
            token.append(ch)
        elif ch in "}])":
            depth -= 1
            token.append(ch)
        elif ch == "," and depth == 0:
            result.append("".join(token).strip())
            token = []
        else:
            token.append(ch)
    result.append("".join(token).strip())
    return result


def compare_structure(got, expected, rel_eps):
    got = got.strip()
    expected = expected.strip()
    if not (got.startswith("{") and got.endswith("}") and
            expected.startswith("{") and expected.endswith("}")):
        return False
    gi = got[1:-1].strip()
    ei = expected[1:-1].strip()
    if not gi or not ei:
        return gi == ei
    gs = split_top_level(gi)
    es = split_top_level(ei)
    if len(gs) != len(es):
        return False
    return all(compare_value(a, b, rel_eps) for a, b in zip(gs, es))


def normalize_symbolic(text):
    # 変数の積 a b と変数 ab，文字列内の空白など，意味を持つ境界は残す。
    return re.findall(r'"(?:\\.|[^"\\])*"|[A-Za-z_][A-Za-z_0-9]*|'
                      r'(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?|\S', text)


def compare_value(got, expected, rel_eps):
    got = got.strip()
    expected = expected.strip()

    quoted = unquote(expected)
    if quoted is not None:
        return got == quoted

    if got.startswith("{") or expected.startswith("{"):
        return compare_structure(got, expected, rel_eps)

    try:
        return numeric_equal(parse_real(got), parse_real(expected), rel_eps)
    except Exception:
        pass

    if "I" in got or "I" in expected:
        try:
            try:
                ar, ai = parse_complex(got)
            except Exception:
                ar, ai = parse_real(got), Decimal(0)
            try:
                br, bi = parse_complex(expected)
            except Exception:
                br, bi = parse_real(expected), Decimal(0)
            return numeric_equal(ar, br, rel_eps) and numeric_equal(ai, bi, rel_eps)
        except Exception:
            pass

    return normalize_symbolic(got) == normalize_symbolic(expected)


def compare_response(got, full_chunk, expected, mode):
    expected = expected.strip()
    error_line = first_error_line(full_chunk)
    error_type = first_error_type(full_chunk)

    if expected == "Error":
        ok = error_type in PUBLIC_ERROR_TYPES
        return ok, error_line if error_type is not None else "no error"
    if expected in ERROR_TYPES:
        return error_type == expected, error_line if error_type is not None else "no error"

    # ErrorType: exact message 形式では、分類だけでなく先頭のエラー文も固定する。
    for name in ERROR_TYPES:
        if expected.startswith(name + ":"):
            return error_line == expected, error_line if error_type is not None else "no error"

    if error_type is not None:
        return False, error_line

    if mode == "exact":
        quoted = unquote(expected)
        if quoted is not None:
            return got == quoted, None
        return normalize_symbolic(got) == normalize_symbolic(expected), None

    rel_eps = REL_EPS_LOOSE if mode == "loose" else REL_EPS_STRICT
    return compare_value(got, expected, rel_eps), None


def load_catalog(base=None):
    base = Path(base) if base is not None else script_dir()
    catalog = json.loads((base / "suites.json").read_text(encoding="utf-8"))
    suites = catalog.get("suites", [])
    if catalog.get("version") != 1 or not isinstance(suites, list) or not suites:
        raise RuntimeError("suites.json: expected a nonempty version-1 suite catalog")
    names, files = set(), set()
    for suite in suites:
        if not isinstance(suite, dict):
            raise RuntimeError("suites.json: each suite must be an object")
        name, group, file = (suite.get(key) for key in ("name", "group", "file"))
        if not all(isinstance(value, str) and value for value in (name, group, file)):
            raise RuntimeError("suites.json: name, group and file must be nonempty strings")
        path = Path(file)
        if path.is_absolute() or ".." in path.parts or not path.parts or path.parts[0] != "cases":
            raise RuntimeError("suites.json: test files must be relative paths under cases/")
        resolved = (base / path).resolve()
        if (base / "cases").resolve() not in resolved.parents:
            raise RuntimeError("suites.json: test files must be relative paths under cases/")
        if name in names or resolved in files:
            raise RuntimeError("suites.json: duplicate suite name or file")
        names.add(name)
        files.add(resolved)
        suite["file"] = path.as_posix()
        if not (base / path).is_file():
            raise RuntimeError("Registered test file is missing: {}".format(base / path))
    return suites


def collect_test_files(arguments, groups=(), names=()):
    if arguments:
        if groups or names:
            raise RuntimeError("Use explicit files or --group/--suite selectors, not both")
        files = []
        for item in arguments:
            matched = sorted(glob.glob(item))
            files.extend(matched if matched else [item])
        return list(dict.fromkeys(Path(path).resolve() for path in files))
    suites = load_catalog()
    for group in groups:
        if group not in {suite["group"] for suite in suites}:
            raise RuntimeError("Unknown test group: {}".format(group))
    for name in names:
        if name not in {suite["name"] for suite in suites}:
            raise RuntimeError("Unknown test suite: {}".format(name))
    return [script_dir() / suite["file"] for suite in suites
            if not (groups or names) or suite["group"] in groups or suite["name"] in names]


RUNNER_VERSION = "black-box runner r6"

def main(argv=None):
    parser = argparse.ArgumentParser(description="mmCal public CLI regression tests")
    parser.add_argument("tests", nargs="*", help="test files or glob patterns")
    parser.add_argument("--group", action="append", default=[], help="select a registered group (repeatable)")
    parser.add_argument("--suite", action="append", default=[], help="select a registered suite (repeatable)")
    parser.add_argument("--list", action="store_true", help="list selected suites and live case/session counts")
    parser.add_argument("--exe", help="path to mmCal executable")
    parser.add_argument("--timeout", type=float, default=120.0, help="timeout in seconds per isolated session")
    parser.add_argument(
        "--timings", nargs="?", const=10, type=int, default=0, metavar="N",
        help="show the N slowest test files by mmCal process wall time (default: 10)")
    args = parser.parse_args(argv)

    if not math.isfinite(args.timeout) or args.timeout <= 0:
        parser.error("--timeout must be positive and finite")

    # ファイルI/Oとtest記述のparseは計測前に完了させる。
    # Elapsed timeはmmCalの起動・評価・結果比較だけを概ね反映する。
    try:
        test_files = collect_test_files(args.tests, args.group, args.suite)
        if not test_files:
            raise RuntimeError("No test files selected")
        loaded_files = preload_test_files(test_files)
    except Exception as exc:
        print("Test preload failed: {}".format(exc), file=sys.stderr)
        return 2

    if args.list:
        catalog = {} if args.tests else {suite["file"]: suite for suite in load_catalog()}
        print("group\tsuite\tcases\tsessions\tfile")
        for path, sessions in loaded_files:
            suite = catalog.get(path.relative_to(script_dir()).as_posix(), {}) if not args.tests else {}
            print("{}\t{}\t{}\t{}\t{}".format(
                suite.get("group", "custom"), suite.get("name", path.stem),
                sum(len(cases) for _, cases in sessions), len(sessions), path.name))
        return 0

    try:
        executable = find_executable(args.exe)
    except RuntimeError as exc:
        print(str(exc), file=sys.stderr)
        return 2

    total = passed = failed = skipped = 0
    active_total = 0
    session_total = 0
    file_timings = []
    session_timings = []
    for _path, sessions in loaded_files:
        session_total += len(sessions)
        for _startup_args, cases in sessions:
            active_total += sum(1 for case in cases if case[2].lower() != "skip")
            skipped += sum(1 for case in cases if case[2].lower() == "skip")

    if not active_total:
        print("No active test cases selected.", file=sys.stderr)
        return 2

    print("mmCal {}".format(RUNNER_VERSION))
    print("Executable: {}".format(executable))
    print("Preloaded {} files / {} isolated sessions / {} tests.".format(
        len(loaded_files), session_total, active_total))
    print("Test-file I/O and parsing are excluded from Elapsed time.")
    print(datetime.datetime.now().strftime("'%y/%m/%d/%H:%M:%S") + " start")
    print("Running tests...\n")
    started = time.perf_counter()

    for test_file, sessions in loaded_files:
        file_elapsed_ms = 0.0
        file_active_count = 0

        for session_index, (startup_args, cases) in enumerate(sessions, 1):
            active = [case for case in cases if case[2].lower() != "skip"]
            total += len(active)
            file_active_count += len(active)
            if not active:
                continue

            try:
                session_started = time.perf_counter()
                responses, returncode, stderr = run_session(
                    executable, startup_args, active, args.timeout
                )
                session_elapsed_ms = (time.perf_counter() - session_started) * 1000.0
                file_elapsed_ms += session_elapsed_ms
                session_timings.append((
                    session_elapsed_ms, test_file.name, session_index, len(active)))
            except RunnerProtocolError as exc:
                print("[RUNNER ERROR] {} session {}: {}".format(
                    test_file.name, session_index, exc))
                print("Aborted: this is a runner/REPL protocol error, not {} test failures.".format(len(active)))
                return 2

            except Exception as exc:
                print("[RUNNER ERROR] {} session {}: {}".format(
                    test_file.name, session_index, exc))
                print("Aborted before assigning PASS/FAIL to this session.")
                return 2

            if returncode != 0:
                print("[RUNNER ERROR] mmCal exited with code {} ({} session {})".format(
                    returncode, test_file.name, session_index))
                return 2

            for case, response in zip(active, responses):
                line_number, expr, expected, mode = case
                got, chunk = response
                ok, info = compare_response(got, chunk, expected, mode)
                if ok:
                    passed += 1
                    shown = first_error_line(chunk) if first_error_type(chunk) else got
                    print("[PASS] {} => {}".format(expr, shown) if shown else "[PASS] {}".format(expr))
                else:
                    failed += 1
                    print("[FAIL] {}".format(expr))
                    print("  file    : {}:{} (session {})".format(
                        test_file.name, line_number, session_index))
                    print("  expected: {}".format(expected))
                    if first_error_type(chunk):
                        print("  got     : {}".format(first_error_line(chunk)))
                    else:
                        print("  got     : {}".format(got or "(empty)"))
                    if info and info != first_error_line(chunk):
                        print("  error   : {}".format(info))

            if stderr.strip():
                print("[WARN] stderr ({} session {}):\n{}".format(
                    test_file.name, session_index, stderr.strip()))

        if file_active_count:
            file_timings.append((file_elapsed_ms, test_file.name, file_active_count))

    elapsed_ms = (time.perf_counter() - started) * 1000.0
    print("\n=====================")
    print("TOTAL: {}".format(total))
    print("PASS : {}".format(passed))
    print("FAIL : {}".format(failed))
    if skipped:
        print("SKIP : {}".format(skipped))
    print("\nElapsed time: {:.3f} [ms]".format(elapsed_ms))
    if args.timings > 0 and file_timings:
        print("\nSlowest test files (mmCal process wall time):")
        for elapsed, name, count in sorted(file_timings, reverse=True)[:args.timings]:
            per_test = elapsed / count if count else 0.0
            print("  {:10.3f} ms  {:8.3f} ms/test  {:4d}  {}".format(
                elapsed, per_test, count, name
            ))
        if session_timings:
            print("\nSlowest isolated sessions:")
            for elapsed, name, session_index, count in sorted(
                    session_timings, reverse=True)[:args.timings]:
                per_test = elapsed / count if count else 0.0
                print("  {:10.3f} ms  {:8.3f} ms/test  {:4d}  {} session {}".format(
                    elapsed, per_test, count, name, session_index
                ))
    print("=====================")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
