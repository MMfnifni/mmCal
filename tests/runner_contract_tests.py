"""Process and registration contracts for the C++ test runner."""

import argparse
from pathlib import Path
import re
import subprocess
import unittest
import xml.etree.ElementTree as ET


ROOT = Path(__file__).resolve().parents[1]
FAMILIES = {"AdvancedIntegration", "CalculusKnowledge"}


class RunnerContracts(unittest.TestCase):
    def invoke(self, *options, status=0):
        result = subprocess.run(
            [str(self.executable), *options], capture_output=True,
            encoding="utf-8", errors="replace", timeout=60,
        )
        self.assertEqual(result.returncode, status, result.stdout + result.stderr)
        return result

    def listing(self, *options):
        result = self.invoke("--list", *options)
        self.assertEqual(result.stderr, "")
        lines = result.stdout.splitlines()
        self.assertEqual(lines[0], "group\tsuite")
        rows = [tuple(line.split("\t")) for line in lines[1:]]
        self.assertTrue(rows)
        self.assertTrue(all(len(row) == 2 and all(row) for row in rows))
        self.assertEqual(len({name for _, name in rows}), len(rows))
        return rows

    def test_all_groups_and_selectors(self):
        catalog = self.listing()
        self.assertEqual(self.invoke("--list-suites").stdout, self.invoke("--list").stdout)
        groups = {group for group, _ in catalog}
        for group in groups:
            with self.subTest(group=group):
                self.assertEqual(self.listing("--group", group),
                                 [row for row in catalog if row[0] == group])
        extra = next(name for group, name in catalog if group != "numeric")
        expected = [row for row in catalog if row[0] == "numeric" or row[1] == extra]
        self.assertEqual(self.listing("--suite", extra, "--group=numeric", "--suite", extra), expected)

    def test_registration_matches_sources_and_families(self):
        source = (ROOT / "tests/test_main.cpp").read_text(encoding="utf-8")
        entries = re.findall(
            r'\{\s*"([^"]+)",\s*"([^"]+)",\s*mmcal::tests::(run\w+Tests),\s*"([^"]*)"\s*\}',
            source,
        )
        self.assertEqual(self.listing(), [(group, name) for name, group, _, _ in entries])
        functions = [function for _, _, function, _ in entries]
        self.assertEqual(len(set(functions)), len(functions))
        declared = set()
        for header in (ROOT / "tests").rglob("*.hpp"):
            declared.update(re.findall(r'\bvoid\s+(run\w+Tests)\s*\(', header.read_text(encoding="utf-8")))
        self.assertEqual(declared, set(functions) | {"run" + name + "Tests" for name in FAMILIES})
        self.assertEqual({family for _, _, _, family in entries if family}, FAMILIES)
        for family in FAMILIES:
            self.assertEqual(self.listing("--suite", family),
                             [(g, n) for n, g, _, f in entries if f == family])

    def test_build_registrations(self):
        cmake = (ROOT / "CMakeLists.txt").read_text(encoding="utf-8")
        group_loop = re.search(r'foreach\s*\(\s*group\s+IN\s+ITEMS\s+([^)]+)\)', cmake)
        self.assertIsNotNone(group_loop)
        self.assertCountEqual(group_loop.group(1).split(), {group for group, _ in self.listing()})
        project = ROOT / "projects/mmCal.Tests/mmCal.Tests.vcxproj"
        xml = ET.parse(project)
        for tag, pattern in (("ClCompile", "*.cpp"), ("ClInclude", "*.hpp")):
            registered = set()
            for entry in xml.findall(".//{*}" + tag):
                include = entry.get("Include")
                if include:
                    registered.add((project.parent / include.replace("\\", "/")).resolve())
            required = {path.resolve() for path in (ROOT / "tests").rglob(pattern)}
            self.assertFalse(required - registered, sorted(required - registered))

    def test_selected_suite_runs_once(self):
        result = self.invoke("--timings", "--suite", "BigInt", "--suite=BigInt")
        self.assertEqual(result.stderr, "")
        self.assertEqual(re.findall(r'^\[TIMING\] (\w+):', result.stdout, re.MULTILINE), ["BigInt"])
        self.assertRegex(result.stdout, r'passed: [1-9]\d*, failed: 0\s*$')

    def test_invalid_selectors_fail_before_execution(self):
        for options, message in [
            (["--group", "missing"], "Unknown test group"),
            (["--suite=missing"], "Unknown test suite"),
            (["--suite", "BigInt", "--suite", "missing"], "Unknown test suite"),
            (["--group"], "--group requires a name"),
            (["--suite="], "--suite requires a name"),
            (["--suite", "--timings"], "--suite requires a name"),
            (["--not-an-option"], "Unknown argument"),
        ]:
            with self.subTest(options=options):
                result = self.invoke(*options, status=2)
                self.assertEqual(result.stdout, "")
                self.assertIn(message, result.stderr)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--exe", type=Path, required=True, help="mmCal.Tests executable")
    RunnerContracts.executable = parser.parse_args().exe.resolve()
    unittest.main(argv=[__file__])
