#!/usr/bin/env python3
"""mmCalの--eval/--batch自動実行モードの入出力契約を，外部から検査する。"""

from __future__ import print_function

import argparse
from pathlib import Path
import subprocess
import sys
import signal
import tempfile
import time


def run(executable, arguments, input_text="", timeout=20):
    completed = subprocess.run(
        [executable] + list(arguments),
        input=input_text,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        universal_newlines=True,
        encoding="utf-8",
        timeout=timeout,
    )
    return (
        completed.returncode,
        completed.stdout.replace("\r\n", "\n").replace("\r", "\n"),
        completed.stderr.replace("\r\n", "\n").replace("\r", "\n"),
    )



def run_interrupted(executable, expression, timeout=20):
    with tempfile.TemporaryDirectory() as directory:
        ready = Path(directory) / "ready.svg"
        path = ready.as_posix().replace("\\", "\\\\").replace('"', '\\"')
        # The first array element runs inside the same cancellation scope as the second.
        marker = 'Export[ListPlot[{1}], "' + path + '"]'
        expression = "{" + marker + ", " + expression + "}"
        process = subprocess.Popen(
            [executable, "--eval", expression],
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            encoding="utf-8",
            creationflags=subprocess.CREATE_NEW_PROCESS_GROUP if sys.platform == "win32" else 0,
        )
        try:
            deadline = time.monotonic() + timeout
            while not ready.exists():
                require(process.poll() is None, "interrupt probe exited before evaluating its first element")
                require(time.monotonic() < deadline, "interrupt probe did not start evaluation in time")
                time.sleep(0.01)
            process.send_signal(signal.CTRL_BREAK_EVENT if sys.platform == "win32" else signal.SIGINT)
            stdout, stderr = process.communicate(timeout=timeout)
            return process.returncode, stdout, stderr
        finally:
            if process.poll() is None:
                process.kill()
            process.communicate()

def require(condition, message):
    if not condition:
        raise AssertionError(message)


def clean_stdout(stdout):
    require("mm Calculator" not in stdout, "automation stdout contains the banner")
    require("In [" not in stdout, "automation stdout contains a prompt")
    require("Out[" not in stdout, "automation stdout contains an interactive label")
    require("bye..nara" not in stdout, "automation stdout contains the farewell")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--exe", required=True, help="path to mmCal executable")
    args = parser.parse_args()
    executable = str(Path(args.exe).expanduser().resolve())
    require(Path(executable).is_file(), "mmCal executable was not found")

    checked = 0

    code, stdout, stderr = run(executable, [], "a:=43\nif[False,\na:=9\n,0]\na\n:quit\n")
    require(code == 0 and not stderr and ":help" in stdout and ":quit" in stdout,
            "the startup screen must explain help and exit")
    require(stdout.count("...> ") == 2 and "Out[2]> 0" in stdout
            and "Out[3]> 43" in stdout and "Error:" not in stdout,
            "a pasted multiline conditional executed one of its lines separately")
    checked += 1

    for malformed in ("(1}", "1)"):
        payload = "a:=43\nif[False,\n" + malformed + ",\na:=9\n,0]\na\n:quit\n"
        code, stdout, stderr = run(executable, [], payload)
        require(code == 0 and not stderr and stdout.count("SyntaxError:") == 1
                and "Out[2]> 43" in stdout and "redefined" not in stdout,
                "a mismatched inner delimiter released an assignment from a pasted expression")
        checked += 1

    code, stdout, stderr = run(executable, [], 'if[True,\n"[\\\"}]",\n0]\n:quit\n')
    require(code == 0 and not stderr and stdout.count("...> ") == 2
            and "Out[1]>" in stdout and "Error:" not in stdout,
            "escaped quotes and delimiters in strings confused the continuation prompt")
    checked += 1

    code, stdout, stderr = run(executable, [], "(1+\n:cancel\n7\n[}\n8\n:quit\n")
    require(code == 0 and not stderr and stdout.count("...> ") == 1
            and "Input cancelled." in stdout and "Out[1]> 7" in stdout
            and "SyntaxError:" in stdout and "Out[2]> 8" in stdout,
            "cancelling or entering a mismatched delimiter must allow recovery")
    checked += 1

    code, stdout, stderr = run(executable, [], "1+(\n")
    require(code == 0 and not stderr and "...> " in stdout and "expected )" in stdout
            and "Out[" not in stdout, "EOF must discard and explain an unfinished expression")
    checked += 1

    code, stdout, stderr = run(executable, ["--batch"], "\n1+\nClear[]\n\n(\n6\n")
    require(code == 3 and stdout == "Cleared\n6\n"
            and "At stdin line 2\n" in stderr and "At stdin line 5\n" in stderr,
            "batch lines must run independently and diagnostics must report physical input lines")
    checked += 1

    code, stdout, stderr = run(executable, ["--batch"], ":help sni\nsni[0]\nf[0]\n")
    require(code == 4 and "Did you mean 'sin'?" in stdout and "Did you mean 'sin'?" in stderr
            and stderr.count("Did you mean") == 1,
            "runtime spelling suggestions must agree with help and avoid arbitrary one-letter suggestions")
    checked += 1

    for expression, char, hint, column in [
        ("sin[30\u00b0]", "\u00b0", "30 Deg", 7), ('"\u00e9"+\u03c0', "\u03c0", "Pi", 5),
        ("\U0001f4d0", "\U0001f4d0", "Unexpected character", 1),
    ]:
        code, stdout, stderr = run(executable, ["--eval", expression])
        require(code == 3 and not stdout and "Unexpected character: " + char in stderr
                and hint in stderr and "1:{}:".format(column) in stderr
                and stderr.rstrip().splitlines()[-1] == " " * (column - 1) + "^",
                "Unicode diagnostics must identify a complete character and align the caret")
        checked += 1

    malformed = subprocess.run([executable, "--batch"], input=b'\x80\n"\xff"\n7\n',
                               stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=20)
    require(malformed.returncode == 3 and malformed.stdout.strip() == b"7"
            and malformed.stderr.decode("utf-8").count("Invalid UTF-8 byte") == 2,
            "malformed input must produce a decodable diagnostic and allow the next line")
    checked += 1

    malformed = subprocess.run([executable, "--batch"], input=b':help \xff\n7\n',
                               stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=20)
    require(malformed.returncode == 3 and malformed.stdout.strip() == b"7"
            and "Invalid UTF-8 byte" in malformed.stderr.decode("utf-8")
            and b"At stdin line 1" in malformed.stderr,
            "a malformed help topic must not send invalid UTF-8 to standard output")
    checked += 1

    code, stdout, stderr = run(executable, ["--batch"], "a:=1\na:=2\x1a3\na\n")
    require(code == 3 and stdout == "1\n1\n" and "At stdin line 2" in stderr,
            "an embedded SUB byte truncated the input stream or executed a partial assignment")
    checked += 1

    code, stdout, stderr = run(executable, ["--layout", "multi"],
                               "s:=series[(a+b)*x,{x,0,3}]\ninputForm[s]\n"
                               "series[x^2,{x,a+b,2}]\nseries[(1+I)*x,{x,0,1}]\n")
    require(code == 0 and not stderr
            and "Out[1]> (a+b)*x + O[x^4]" in stdout
            and "Out[2]> seriesData[x, 0, {a+b, 0, 0}, 1, 4, 1]" in stdout
            and "Out[3]> (a+b)^2 + (2a+2b)*(x-(a+b)) + (x-(a+b))^2 + O[(x-(a+b))^3]" in stdout
            and "Out[4]> (1+I)*x + O[x^2]" in stdout,
            "series display lost grouping or inputForm failed to preserve the constructor")
    checked += 1

    code, stdout, stderr = run(executable, ["--layout", "multi"],
                               "seriesData[x,Infinity,{1},-9223372036854775808,-9223372036854775807,1]\n")
    require(code == 0 and not stderr and "x^9223372036854775808 + O[x^9223372036854775807]" in stdout,
            "the exponent sign at infinity overflowed for the smallest signed series index")
    checked += 1

    payload = '2\n50%\n1 000\n5*%\n2(3+1)\n"1 000 and 50%"\n2 3\n'
    code, stdout, stderr = run(executable, [], payload)
    require(code == 0 and not stderr and stdout.count("Hint:") == 2
            and "Use /100" in stdout and "Out[2]> 100" in stdout
            and "Join the digits" in stdout and "Out[3]> 0" in stdout,
            "interactive input hints must preserve ordinary products, strings and history")
    checked += 1
    require(run(executable, ["--batch"], payload)
            == (0, '2\n100\n0\n0\n8\n"1 000 and 50%"\n6\n', ""),
            "interactive ambiguity hints changed batch behavior")
    checked += 1

    for arguments, text, expected in [
        (["--batch"], "\ufeff2+2\n6+1\n", "4\n7\n"),
        (["--eval", '"\u8a08\u7b97"'], "", '"\u8a08\u7b97"\n'),
        (["--batch"], '"\u8a08\u7b97"\n', '"\u8a08\u7b97"\n'),
    ]:
        require(run(executable, arguments, text) == (0, expected, ""),
                "UTF-8 argument or stream was changed")
        checked += 1
    code, stdout, stderr = run(executable, ["--batch"], ":fix typo\n1/3\n")
    require(code == 2 and stdout == "1/3\n" and "Usage: :fix" in stderr,
            "invalid batch :fix must report an argument error and continue")
    checked += 1

    code, stdout, stderr = run(executable, ["--help"])
    clean_stdout(stdout)
    require(code == 0 and stderr == "", "--help must succeed without diagnostics")
    require(
        stdout
        == "Usage: mmCal [--fix <0..1000>] [--angle <Deg|Rad|Grad>] [--layout <auto|single|multi>]\n"
        "       mmCal [options] --eval <expression>\n"
        "       mmCal [options] --batch\n"
        "       mmCal -v | --version\n"
        "Interactive help: :help [function]\n",
        "--help is no longer the concise startup summary",
    )
    checked += 1

    code, stdout, stderr = run(executable, ["--version"])
    clean_stdout(stdout)
    require(
        (code, stdout, stderr) == (0, "mmCal 1.6.1\n", ""),
        "--version is not synchronized with the release contract",
    )
    checked += 1

    code, stdout, stderr = run(executable, ["--eval", "1+2*3"])
    clean_stdout(stdout)
    require((code, stdout, stderr) == (0, "7\n", ""), "--eval success contract changed")
    checked += 1

    code, stdout, stderr = run(executable, ["--angle", "Deg", "--eval", "sin[30]"])
    clean_stdout(stdout)
    require(code == 0 and stdout == "1/2\n" and stderr == "", "--eval lost startup options")
    checked += 1

    for unit, expression, expected in [("Rad", "sin[Pi/2]", "1\n"), ("Grad", "sin[100]", "1\n")]:
        code, stdout, stderr = run(executable, ["--angle", unit, "--eval", expression])
        clean_stdout(stdout)
        require((code, stdout, stderr) == (0, expected, ""), "canonical angle option failed: " + unit)
        checked += 1

    for unit in ("deg", "rad", "grad"):
        code, stdout, stderr = run(executable, ["--angle", unit, "--eval", "1"])
        clean_stdout(stdout)
        require(code != 0 and stdout == "", "retired lowercase angle option was accepted: " + unit)
        require("--angle expects Deg, Rad, or Grad" in stderr, "angle option lacks canonical spelling guidance")
        checked += 1

    code, stdout, stderr = run(executable, ["--eval", "1+"])
    clean_stdout(stdout)
    require(code == 3 and stdout == "", "syntax failure must use exit code 3 and empty stdout")
    require(stderr.startswith("SyntaxError:"), "syntax failure was not sent to stderr")
    checked += 1

    code, stdout, stderr = run(executable, ["--eval", ""])
    clean_stdout(stdout)
    require(code == 3 and stdout == "", "an empty --eval expression must be a syntax failure")
    require(stderr.startswith("SyntaxError:"), "empty --eval diagnostics were not sent to stderr")
    checked += 1

    code, stdout, stderr = run(executable, ["--eval", "D[f[x],x]"])
    clean_stdout(stdout)
    require(code == 0 and stdout == "D[f[x], x]\n", "warning-bearing result changed")
    require(stderr.startswith("WARN:"), "warning was not isolated on stderr")
    checked += 1

    code, stdout, stderr = run(executable, ["--eval", "expand[(x+1)^4096]"])
    clean_stdout(stdout)
    require(code == 0 and stdout == "(x+1)^4096\n", "held expand value changed")
    require(
        stderr.startswith("WARN:") and "resource limit" in stderr and "held" in stderr,
        "resource-limited expand did not expose a held warning on stderr",
    )
    checked += 1

    code, stdout, stderr = run(
        executable, ["--eval", "isprime[18446744073709551616]"]
    )
    clean_stdout(stdout)
    require(
        code == 0 and stdout == "isprime[18446744073709551616]\n",
        "held isprime value changed",
    )
    require(
        stderr.startswith("WARN:") and "certified backend" in stderr and "held" in stderr,
        "unsupported isprime did not expose a held warning on stderr",
    )
    checked += 1

    code, stdout, stderr = run(executable, ["--eval", "log[0]"])
    clean_stdout(stdout)
    require(code == 4 and stdout == "", "evaluation failure must use exit code 4")
    require("Error:" in stderr, "evaluation failure was not sent to stderr")
    checked += 1

    code, stdout, stderr = run(executable, ["--eval"])
    clean_stdout(stdout)
    require(code == 2 and stdout == "", "argument failure must use exit code 2")
    require(stderr.startswith("Argument error:"), "argument failure was not sent to stderr")
    checked += 1

    code, stdout, stderr = run(executable, ["--bach"])
    clean_stdout(stdout)
    require(code == 2 and stdout == "", "removed --bach alias must be rejected")
    require(stderr.startswith("Argument error:"), "removed --bach alias must report an argument error")
    checked += 1

    code, stdout, stderr = run(executable, ["--layout", "multi", "--batch"])
    clean_stdout(stdout)
    require(code == 2 and stdout == "", "--layout must not alter automation output modes")
    require(
        stderr.startswith("Argument error:") and "only available in interactive mode" in stderr,
        "--layout automation rejection must be explicit",
    )
    checked += 1

    payload = "x:=2\nx^3\n1+\n4\n"
    code, stdout, stderr = run(executable, ["--batch"], payload)
    clean_stdout(stdout)
    require(code == 3, "batch must retain the highest syntax exit code")
    require(stdout == "2\n8\n4\n", "batch did not preserve state or continue after an error")
    require(stderr.startswith("SyntaxError:"), "batch syntax failure was not sent to stderr")
    checked += 1

    hostile = "-" * 50000 + "1\n"
    code, stdout, stderr = run(executable, ["--batch"], hostile)
    clean_stdout(stdout)
    require(code == 3 and stdout == "", "hostile parser input did not fail safely")
    require(stderr.startswith("ResourceLimitError:"), "resource limit is not externally identifiable")
    checked += 1

    code, stdout, stderr = run(executable, ["--batch"], "1+\nlog[0]\n5\n")
    clean_stdout(stdout)
    require(code == 4 and stdout == "5\n", "batch did not aggregate exit severity or continue")
    require("SyntaxError:" in stderr and "Error:" in stderr, "batch lost one of multiple diagnostics")
    checked += 1

    code, stdout, stderr = run(
        executable, ["--batch"], ":help sin\n2+3\nIn[1]\n"
    )
    clean_stdout(stdout)
    require(code == 0 and stderr == "", ":help sin must be a successful REPL command")
    require(
        stdout
        == "sin\n"
        "Computes sine with exact special-angle simplification where possible.\n"
        "Usage:\n"
        "  sin[x]\n"
        "Arguments: 1\n"
        "Inputs:\n"
        "  x: A real or complex angle. A bare real uses angleMode[]; Deg, Rad, or Grad overrides it.\n"
        "Notes:\n"
        "  The default session angle mode is Rad.\n"
        "Examples:\n"
        "  sin[Pi/6]  ->  1/2\n"
        "  sin[30 Deg]  ->  1/2\n"
        "  sin[100 Grad]  ->  1\n"
        "5\n"
        "5\n",
        ":help sin output changed or it consumed In[1]",
    )
    checked += 1

    code, stdout, stderr = run(executable, ["--batch"], ":quit\n2+3\n")
    clean_stdout(stdout)
    require((code, stdout, stderr) == (0, "", ""), ":quit must stop a batch session cleanly")
    checked += 1

    code, stdout, stderr = run(executable, ["--batch"], ":exit\n2+3\n")
    clean_stdout(stdout)
    require((code, stdout, stderr) == (0, "", ""), ":exit must alias :quit")
    checked += 1

    code, stdout, stderr = run(executable, ["--batch"], ":help ln\n:help noSuchFunction\n")
    clean_stdout(stdout)
    require(code == 0 and stderr == "", "help lookup must not be an evaluation failure")
    require("log (alias: ln)\n" in stdout, ":help did not resolve an alias")
    require(
        "No help for 'noSuchFunction'.\n"
        "Use :help functions or :help constants to list available topics.\n"
        in stdout,
        "unknown help lookup lost its guidance",
    )
    checked += 1

    code, stdout, stderr = run(
        executable, ["--batch"], ":help Pi\n:help sdv\n:help qr\n2+3\nIn[1]\n"
    )
    clean_stdout(stdout)
    require(code == 0 and stderr == "", "constant and suggested help must succeed")
    require("Pi\nThe exact circle constant" in stdout, ":help Pi is missing")
    require("Did you mean 'svd'?" in stdout, "sdv typo suggestion is missing")
    require(
        "Did you mean 'qrDecomposition'?" in stdout,
        "qr decomposition suggestion is missing",
    )
    require(stdout.endswith("5\n5\n"), "help lookup consumed an In[n] history slot")
    checked += 1

    code, stdout, stderr = run_interrupted(executable, "inverse[identity[500]]")
    clean_stdout(stdout)
    require(code == 3 and stdout == "", "Ctrl-C cancellation must use resource exit code 3")
    require(
        "ResourceLimitError: Evaluation cancelled by frontend" in stderr,
        "Ctrl-C was not routed through EvaluationCancellationToken",
    )
    checked += 1

    with tempfile.TemporaryDirectory() as output_dir:
        for mode in ("--eval", "--batch"):
            target = Path(output_dir) / ("\u56f3\u9762\U0001f4d0" + mode + ".svg")
            name = target.as_posix()
            expression = 'Export[Plot[x,{x,0,1}],"' + name + '"]'
            args = [mode, expression] if mode == "--eval" else [mode]
            code, stdout, stderr = run(executable, args, expression + "\n" if mode == "--batch" else "")
            require((code, stdout.strip(), stderr) == (0, '"' + name + '"', ""),
                    "Export did not report its UTF-8 destination")
            require(target.is_file() and b"<svg" in target.read_bytes(),
                    "the SVG was not written under its exact Unicode name")
            checked += 1

        if sys.platform == "win32":
            target = Path(output_dir) / "busy.svg"
            target.write_bytes(b"previous export")
            expression = 'Export[ListPlot[{1,2}],"' + target.as_posix() + '"]'
            before = set(Path(output_dir).iterdir())
            with target.open("rb") as original:
                code, stdout, stderr = run(executable, ["--eval", expression])
                require(code == 4 and not stdout and "EvaluationError" in stderr
                        and original.read() == b"previous export",
                        "Export must preserve a locked destination on replacement failure")
            require(set(Path(output_dir).iterdir()) == before, "Export left a temporary file behind")
            code, stdout, stderr = run(executable, ["--eval", expression])
            require(code == 0 and not stderr and b"<svg" in target.read_bytes(),
                    "Export should succeed after the destination is closed")
            checked += 1

        target = Path(output_dir) / "missing-point.svg"
        expression = 'Export[ListPlot[{{0,1},{3,a}}],"' + target.as_posix() + '"]'
        code, stdout, stderr = run(executable, ["--eval", expression])
        require(code != 0 and not stdout and "point 2, y coordinate a" in stderr
                and not target.exists(), "ListPlot did not identify the failing coordinate")
        checked += 1

    print("CLI automation: PASS ({} contracts)".format(checked))
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (AssertionError, subprocess.TimeoutExpired) as error:
        print("CLI automation: FAIL: {}".format(error), file=sys.stderr)
        sys.exit(1)
