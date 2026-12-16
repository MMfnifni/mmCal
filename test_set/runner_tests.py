"""外部検査の隔離性・登録漏れ・誤ったPASSを防ぐ実行器の回帰検査。"""

import contextlib
import io
import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

_previous_bytecode_setting = sys.dont_write_bytecode
try:
    sys.dont_write_bytecode = True
    import tester
finally:
    sys.dont_write_bytecode = _previous_bytecode_setting


class SessionTests(unittest.TestCase):
    def test_state_order_and_startup_options_are_preserved(self):
        sessions = tester.parse_test_sessions("fixture.txt", """
# @session --fix 15 --angle Deg
x:=7 ==> 7
D[x^2,x] ==> 2x
x ==> 7
# @session --angle Rad
x ==> x
sin[Pi/2] => 1
""")
        self.assertEqual(sessions[0][0], ["--fix", "15", "--angle", "Deg"])
        self.assertEqual([case[1] for case in sessions[0][1]], ["x:=7", "D[x^2,x]", "x"])
        self.assertEqual(sessions[1][0], ["--angle", "Rad"])
        self.assertEqual([case[1] for case in sessions[1][1]], ["x", "sin[Pi/2]"])
        self.assertEqual(sessions[1][1][0][0], 7)

    def test_comparison_modes_do_not_change_during_parsing(self):
        sessions = tester.parse_test_sessions("fixture", "1/3 ==> 1/3\n1/3 => 0.333333333333\n1/3 =>> 0.333333\n")
        self.assertEqual([case[3] for case in sessions[0][1]], ["exact", "strict", "loose"])

    def test_empty_markers_do_not_create_empty_processes(self):
        sessions = tester.parse_test_sessions("fixture", "# @session\n# @session --angle Deg\n1 ==> 1\n# @session\n")
        self.assertEqual(len(sessions), 1)
        self.assertEqual(sessions[0][0], ["--angle", "Deg"])

    def test_args_cannot_change_after_an_input(self):
        with self.assertRaisesRegex(RuntimeError, "must precede cases"):
            tester.parse_test_sessions("fixture", "1 ==> 1\n# @args --angle Deg\n")

    def test_args_before_inputs_remain_supported(self):
        self.assertEqual(tester.parse_test_sessions("fixture", "# @args --angle Grad\n1 ==> 1")[0][0],
                         ["--angle", "Grad"])

    def test_malformed_line_reports_its_location(self):
        with self.assertRaisesRegex(RuntimeError, "fixture:2:"):
            tester.parse_test_sessions("fixture", "# comment\n1 + 1\n")

    def test_missing_expression_or_expected_value_is_invalid(self):
        for line in (" ==> 1", "1 => ", "1 =>> "):
            with self.subTest(line=line), self.assertRaisesRegex(RuntimeError, "fixture:1:"):
                tester.parse_test_sessions("fixture", line)

    def test_multi_session_file_cannot_be_flattened(self):
        with self.assertRaisesRegex(RuntimeError, "multiple"):
            tester.parse_test_text("fixture", "1 ==> 1\n# @session\n2 ==> 2\n")


class CatalogTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.base = Path(self.temp.name)
        (self.base / "cases").mkdir()
        for name in ("first", "second"):
            (self.base / "cases" / (name + ".txt")).write_text("1 ==> 1\n", encoding="utf-8")
        self.suites = [dict(name="first", group="calculus", file="cases/first.txt"),
                       dict(name="second", group="algebra", file="cases/second.txt")]
        self.write_catalog()
        self.mock_dir = patch.object(tester, "script_dir", return_value=self.base)
        self.mock_dir.start()
        self.addCleanup(self.mock_dir.stop)

    def write_catalog(self):
        (self.base / "suites.json").write_text(json.dumps(dict(version=1, suites=self.suites)), encoding="utf-8")

    def test_default_run_ignores_unregistered_text_files(self):
        (self.base / "test_extra.txt").write_text("broken input", encoding="utf-8")
        self.assertEqual(tester.collect_test_files([]),
                         [self.base / "cases/first.txt", self.base / "cases/second.txt"])

    def test_overlapping_selectors_are_a_union_without_duplicates(self):
        self.assertEqual(tester.collect_test_files([], ["calculus", "calculus"], ["first", "second"]),
                         [self.base / "cases/first.txt", self.base / "cases/second.txt"])

    def test_unknown_group_is_an_error(self):
        with self.assertRaisesRegex(RuntimeError, "Unknown test group"):
            tester.collect_test_files([], ["misspelled"])

    def test_unknown_suite_is_an_error(self):
        with self.assertRaisesRegex(RuntimeError, "Unknown test suite"):
            tester.collect_test_files([], names=["misspelled"])

    def test_registered_missing_file_is_an_error(self):
        (self.base / "cases/second.txt").unlink()
        with self.assertRaisesRegex(RuntimeError, "missing"):
            tester.collect_test_files([])

    def test_duplicate_name_is_an_error(self):
        self.suites[1]["name"] = "first"
        self.write_catalog()
        with self.assertRaisesRegex(RuntimeError, "duplicate"):
            tester.load_catalog()

    def test_duplicate_file_is_an_error(self):
        self.suites[1]["file"] = "cases/first.txt"
        self.write_catalog()
        with self.assertRaisesRegex(RuntimeError, "duplicate"):
            tester.load_catalog()

    def test_equivalent_paths_cannot_register_the_same_file_twice(self):
        self.suites[1]["file"] = "cases/./first.txt"
        self.write_catalog()
        with self.assertRaisesRegex(RuntimeError, "duplicate"):
            tester.load_catalog()

    def test_catalog_cannot_escape_the_cases_directory(self):
        self.suites[0]["file"] = "../outside.txt"
        self.write_catalog()
        with self.assertRaisesRegex(RuntimeError, "under cases"):
            tester.load_catalog()

    def test_explicit_files_and_groups_cannot_silently_override_each_other(self):
        with self.assertRaisesRegex(RuntimeError, "explicit files"):
            tester.collect_test_files([str(self.base / "cases/first.txt")], ["calculus"])

    def test_repeated_explicit_files_run_once(self):
        file = str(self.base / "cases/first.txt")
        self.assertEqual(tester.collect_test_files([file, file]), [Path(file)])

    def test_empty_file_cannot_produce_a_green_run(self):
        (self.base / "cases/first.txt").write_text("# no cases\n", encoding="utf-8")
        with self.assertRaisesRegex(RuntimeError, "no test cases"):
            tester.preload_test_files([self.base / "cases/first.txt"])

    def test_listing_needs_no_executable(self):
        with patch.object(tester, "find_executable", side_effect=AssertionError("must not start")), \
                contextlib.redirect_stdout(io.StringIO()) as output:
            self.assertEqual(tester.main(["--list"]), 0)
        self.assertIn("calculus\tfirst\t1\t1", output.getvalue())

    def test_abnormal_exit_cannot_produce_a_green_run(self):
        response = ([("1", "Out[1]> 1")], 3, "")
        with patch.object(tester, "find_executable", return_value="fixture"), \
                patch.object(tester, "run_session", return_value=response), \
                contextlib.redirect_stdout(io.StringIO()) as output:
            self.assertEqual(tester.main(["--suite", "first"]), 2)
        self.assertNotIn("[PASS]", output.getvalue())
        self.assertIn("exited with code 3", output.getvalue())

    def test_all_skipped_cases_cannot_produce_a_green_run(self):
        (self.base / "cases/first.txt").write_text("1 ==> skip\n", encoding="utf-8")
        with patch.object(tester, "find_executable", return_value="fixture"), \
                patch.object(tester, "run_session", side_effect=AssertionError("must not start")), \
                contextlib.redirect_stderr(io.StringIO()):
            self.assertEqual(tester.main(["--suite", "first"]), 2)


class OracleTests(unittest.TestCase):
    def test_session_output_is_isolated_and_removed_even_on_timeout(self):
        directories = []

        def simulate_export(command, cwd, **kwargs):
            directory = Path(cwd)
            self.assertNotEqual(directory, Path.cwd())
            self.assertEqual(list(directory.iterdir()), [])
            directories.append(directory)
            (directory / "plot.svg").write_text("sample", encoding="ascii")
            if "--eval" in command:
                raise tester.subprocess.TimeoutExpired(command, kwargs["timeout"])
            return tester.subprocess.CompletedProcess(command, 0, "In [1]> Out[1]> 1\nIn [2]> ", "")

        cases = [(1, "1", "1", "exact")]
        with patch.object(tester.subprocess, "run", side_effect=simulate_export):
            tester.run_session("fixture", [], cases, 1)
            with self.assertRaises(tester.subprocess.TimeoutExpired):
                tester.run_session("fixture", ["--eval"], cases, 1)
        self.assertEqual(len(directories), 2)
        self.assertFalse(any(path.exists() for path in directories))

    def test_eval_cases_submit_incomplete_expressions_separately(self):
        cases = [(1, "(", "SyntaxError", "exact"), (2, "{1", "SyntaxError", "exact")]
        failure = tester.subprocess.CompletedProcess([], 3, "", "SyntaxError: incomplete\n")
        with patch.object(tester.subprocess, "run", return_value=failure) as run:
            responses, code, diagnostics = tester.run_session("fixture", ["--angle", "Deg", "--eval"], cases, 1)
        self.assertEqual([call.args[0] for call in run.call_args_list], [
            ["fixture", "--angle", "Deg", "--eval", "("],
            ["fixture", "--angle", "Deg", "--eval", "{1"],
        ])
        self.assertEqual((responses, code, diagnostics), ([("", "SyntaxError: incomplete")] * 2, 0, ""))

    def test_eval_rejects_a_success_status_or_output_on_syntax_failure(self):
        message = "SyntaxError: incomplete"
        for code, output, diagnostic in ((0, "", message), (3, "partial", message), (0, message, "")):
            failure = tester.subprocess.CompletedProcess([], code, output, diagnostic)
            with self.subTest(code=code, output=output), patch.object(tester.subprocess, "run", return_value=failure):
                with self.assertRaises(tester.RunnerProtocolError):
                    tester.run_session("fixture", ["--eval"], [(1, "(", "SyntaxError", "exact")], 1)

    def test_generic_error_never_accepts_internal_errors(self):
        self.assertFalse(tester.compare_response("", "InternalError: defect", "Error", "strict")[0])
        self.assertTrue(tester.compare_response("", "DomainError: outside", "Error", "strict")[0])

    def test_specific_error_type_and_message_are_independent_contracts(self):
        self.assertFalse(tester.compare_response("", "TypeError: wrong", "DomainError", "strict")[0])
        self.assertFalse(tester.compare_response("", "DomainError: wrong", "DomainError: expected", "strict")[0])
        self.assertTrue(tester.compare_response("", "DomainError: expected", "DomainError: expected", "strict")[0])

    def test_array_shape_is_not_erased_by_numeric_comparison(self):
        self.assertFalse(tester.compare_response("{{1,2}}", "", "{1,2}", "strict")[0])
        self.assertTrue(tester.compare_response("{1/2,0.25}", "", "{0.5,1/4}", "strict")[0])

    def test_exact_mode_does_not_turn_into_numeric_tolerance(self):
        self.assertFalse(tester.compare_response("0.333333333333", "", "1/3", "exact")[0])
        self.assertTrue(tester.compare_response("0.333333333333", "", "1/3", "strict")[0])

    def test_infinity_sign_and_nan_are_not_accepted_as_finite_values(self):
        self.assertFalse(tester.compare_response("inf", "", "-inf", "strict")[0])
        self.assertFalse(tester.compare_response("nan", "", "1", "strict")[0])
        self.assertFalse(tester.compare_response("1e999", "", "inf", "strict")[0])
        self.assertFalse(tester.compare_response("1e999I", "", "2e999I", "strict")[0])
        self.assertTrue(tester.compare_response("1e999", "", "10e998", "strict")[0])

    def test_close_to_zero_uses_the_absolute_tolerance(self):
        self.assertFalse(tester.compare_response("0", "", "0.0000005", "loose")[0])
        self.assertTrue(tester.compare_response("0", "", "1e-11", "strict")[0])

    def test_whitespace_preserves_symbol_boundaries_and_string_contents(self):
        self.assertFalse(tester.compare_response("a b", "", "ab", "exact")[0])
        self.assertFalse(tester.compare_response("1 000", "", "1000", "exact")[0])
        self.assertFalse(tester.compare_response("1 000I", "", "1000I", "strict")[0])
        self.assertFalse(tester.compare_response('f["a b"]', "", 'f["ab"]', "strict")[0])
        self.assertTrue(tester.compare_response("x +\n 2 y", "", "x+2y", "exact")[0])
        self.assertTrue(tester.compare_response("π", "", '"π"', "exact")[0])

    def test_repl_capture_includes_all_lines_of_a_single_result(self):
        stdout = "In [1]> Out[1]> {\n   1,\n   2\n}\nIn [2]> \n"
        value = tester.subprocess.CompletedProcess([], 0, stdout, "")
        with patch.object(tester.subprocess, "run", return_value=value):
            responses, _, _ = tester.run_session("fixture", [], [(1, "{1,2}", "{1,2}", "exact")], 1)
        self.assertTrue(tester.compare_response(*responses[0], "{1,2}", "exact")[0])

    def test_incomplete_or_extra_repl_output_is_a_protocol_error(self):
        for stdout in ("In [1]> Out[1]> 1\n",
                       "In [1]> Out[1]> 1\nIn [2]> Out[2]> 2\nIn [3]> ",
                       "In [1]> Out[1]> 1\nOut[1]> 2\nIn [2]> "):
            value = tester.subprocess.CompletedProcess([], 0, stdout, "")
            with self.subTest(output=stdout), patch.object(tester.subprocess, "run", return_value=value):
                with self.assertRaises(tester.RunnerProtocolError):
                    tester.run_session("fixture", [], [(1, "1", "1", "exact")], 1)

    def test_missing_prompts_are_protocol_errors(self):
        completed = type("Completed", (), dict(stdout="Out[1]> 1\n", stderr="", returncode=0))()
        with patch.object(tester.subprocess, "run", return_value=completed):
            with self.assertRaises(tester.RunnerProtocolError):
                tester.run_session("fixture", [], [(1, "1", "1", "exact")], 1)


if __name__ == "__main__":
    unittest.main()
