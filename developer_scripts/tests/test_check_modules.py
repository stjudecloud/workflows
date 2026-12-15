"""Tests for developer_scripts/check_modules.py."""

from __future__ import annotations

import json
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

SCRIPT = Path(__file__).resolve().parent.parent / "check_modules.py"

SCHEMA = {"type": "object", "required": ["name", "license"]}

STRUCT = """struct FlagFilter {
    String include_if_all  # samtools -f
    String exclude_if_any  # samtools -F
}
"""


class CheckModulesTest(unittest.TestCase):
    def setUp(self) -> None:
        self._tmp = tempfile.TemporaryDirectory()
        self.root = Path(self._tmp.name)
        self.schema = self.root / "schema.json"
        self.schema.write_text(json.dumps(SCHEMA))

    def tearDown(self) -> None:
        self._tmp.cleanup()

    def write(self, rel: str, content: str) -> Path:
        path = self.root / rel
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(content)
        return path

    def make_module(
        self,
        rel: str,
        manifest: dict | None = None,
        entry: str | None = None,
        changelog: str | None = "# Change Log\n\n## Unreleased\n",
    ) -> None:
        name = Path(rel).name
        if manifest is None:
            manifest = {"name": name, "license": "MIT", "entrypoint": f"{name}.wdl"}
        self.write(f"{rel}/module.json", json.dumps(manifest))
        entry = entry if entry is not None else f"{name}.wdl"
        if entry:
            self.write(f"{rel}/{entry}", "version 1.4\n\nworkflow w {}\n")
        if changelog is not None:
            self.write(f"{rel}/CHANGELOG.md", changelog)

    def run_check(self, *extra: str) -> subprocess.CompletedProcess:
        return subprocess.run(
            [
                sys.executable,
                str(SCRIPT),
                "--root",
                str(self.root),
                "--schema",
                str(self.schema),
                *extra,
            ],
            capture_output=True,
            text=True,
            check=False,
        )

    def assert_fails_with(self, needle: str, path_prefix: str, *extra: str) -> None:
        result = self.run_check(*extra)
        self.assertEqual(result.returncode, 1, result.stdout + result.stderr)
        lines = [ln for ln in result.stdout.splitlines() if needle in ln]
        self.assertTrue(lines, f"no line containing {needle!r} in:\n{result.stdout}")
        self.assertTrue(lines[0].startswith(path_prefix), lines[0])

    def test_clean_tree_passes(self) -> None:
        self.make_module("tools/md5sum")
        result = self.run_check()
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertEqual(result.stdout, "")

    def test_schema_violation(self) -> None:
        self.make_module("tools/md5sum", manifest={"name": "md5sum"})
        self.assert_fails_with("license", "tools/md5sum/module.json:")

    def test_version_key_rejected(self) -> None:
        self.make_module(
            "tools/md5sum",
            manifest={
                "name": "md5sum",
                "license": "MIT",
                "entrypoint": "md5sum.wdl",
                "version": "1.0.0",
            },
        )
        self.assert_fails_with("git tags", "tools/md5sum/module.json:")

    def test_missing_entrypoint(self) -> None:
        self.make_module("tools/md5sum", entry="")
        self.assert_fails_with("entrypoint", "tools/md5sum/module.json:")

    def test_default_entrypoint_index_wdl(self) -> None:
        self.make_module(
            "tools/md5sum",
            manifest={"name": "md5sum", "license": "MIT"},
            entry="index.wdl",
        )
        self.assertEqual(self.run_check().returncode, 0)

    def test_nested_manifest(self) -> None:
        self.make_module("tools/md5sum")
        self.write("tools/md5sum/sub/module.json", "{}")
        self.assert_fails_with("nested", "tools/md5sum/sub/module.json:")

    def test_missing_changelog(self) -> None:
        self.make_module("tools/md5sum", changelog=None)
        self.assert_fails_with("CHANGELOG.md", "tools/md5sum")

    def test_changelog_without_unreleased(self) -> None:
        self.make_module("tools/md5sum", changelog="# Change Log\n\n## 1.0.0\n")
        self.assert_fails_with("## Unreleased", "tools/md5sum/CHANGELOG.md:")

    def test_flat_tool_file(self) -> None:
        self.write("tools/bwa.wdl", "version 1.4\n")
        self.assert_fails_with("flat file", "tools/bwa.wdl:")

    def test_dependencies_rejected(self) -> None:
        self.make_module(
            "tools/samtools",
            manifest={
                "name": "samtools",
                "license": "MIT",
                "entrypoint": "samtools.wdl",
                "dependencies": {"flag_filter": {"path": "../../x"}},
            },
        )
        self.assert_fails_with("dependencies", "tools/samtools/module.json:")

    def _struct_modules(self, copy_struct: str) -> None:
        self.make_module("data_structures/flag_filter", entry="")
        self.write(
            "data_structures/flag_filter/flag_filter.wdl",
            f"version 1.4\n\n{STRUCT}\ntask t {{}}\n",
        )
        self.make_module("tools/samtools", entry="")
        self.write(
            "tools/samtools/samtools.wdl",
            f"version 1.4\n\n# copy\n{copy_struct}\ntask s {{}}\n",
        )

    def test_struct_copy_identical_passes(self) -> None:
        self._struct_modules(STRUCT)
        result = self.run_check()
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)

    def test_struct_copy_drift(self) -> None:
        drifted = STRUCT.replace("}\n", "    String extra\n}\n")
        self._struct_modules(drifted)
        self.assert_fails_with("FlagFilter", "tools/samtools/samtools.wdl:")

    def test_struct_copy_missing(self) -> None:
        self._struct_modules("")
        self.assert_fails_with("FlagFilter", "tools/samtools/samtools.wdl:")

    def test_module_dir_without_manifest(self) -> None:
        self.write("tools/new_tool/new_tool.wdl", "version 1.4\n")
        self.assert_fails_with("missing module.json", "tools/new_tool")

    def test_root_manifest_rejected(self) -> None:
        self.make_module("tools/md5sum")
        self.write("module.json", "{}")
        self.assert_fails_with("not allowed", "module.json:")

    def test_workflow_manifest_rejected(self) -> None:
        self.make_module("tools/md5sum")
        self.write("workflows/rnaseq/module.json", "{}")
        self.assert_fails_with("not allowed", "workflows/rnaseq/module.json:")

    @unittest.skipUnless(shutil.which("sprocket"), "sprocket not installed")
    def test_consumer_check_clean_passes(self) -> None:
        self.make_module("tools/md5sum")
        result = self.run_check("--consumer-check")
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)

    @unittest.skipUnless(shutil.which("sprocket"), "sprocket not installed")
    def test_consumer_check_escaping_import(self) -> None:
        self.make_module("tools/b")
        self.make_module("tools/a", entry="")
        self.write(
            "tools/a/a.wdl", 'version 1.4\n\nimport "../b/b.wdl"\n\nworkflow w {}\n'
        )
        self.assert_fails_with("consumer check", "consumer check:", "--consumer-check")

    @unittest.skipUnless(shutil.which("sprocket"), "sprocket not installed")
    def test_consumer_check_invalid_license(self) -> None:
        self.make_module(
            "tools/md5sum",
            manifest={
                "name": "md5sum",
                "license": "Not A License!!",
                "entrypoint": "md5sum.wdl",
            },
        )
        self.assert_fails_with("consumer check", "consumer check:", "--consumer-check")


if __name__ == "__main__":
    unittest.main()
