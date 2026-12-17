#!/usr/bin/env python3
"""Check the WDL module structure of this repository.

Every immediate subdirectory of `tools/` and `data_structures/` is a module
root. See https://github.com/stjudecloud/workflows/pull/318.

Usage: check_modules.py [--root DIR] [--schema FILE] [--consumer-check]

Without `--schema`, the manifest schema is read from `sprocket dev module schema`.
`--consumer-check` also builds a scratch module that depends on every module by
local path and runs `sprocket dev module lock` and `sprocket check` on it. This
catches problems only a consumer sees, such as invalid SPDX licenses or quoted
imports that escape a module root.
Exits 0 when clean, 1 otherwise; prints one `<relative path>: <message>` line
per problem.
"""

from __future__ import annotations

import argparse
import json
import subprocess
import sys
import tempfile
from pathlib import Path

import jsonschema

MODULE_PARENTS = ("tools", "data_structures")

# (struct name, canonical file, copy file) — copies must stay byte-identical.
STRUCT_COPIES = [
    (
        "FlagFilter",
        "data_structures/flag_filter/flag_filter.wdl",
        "tools/samtools/samtools.wdl",
    ),
]


def find_module_roots(root: Path) -> list[Path]:
    roots = []
    for parent in MODULE_PARENTS:
        base = root / parent
        if base.is_dir():
            roots.extend(
                sorted(
                    p
                    for p in base.iterdir()
                    if p.is_dir() and not p.name.startswith(".")
                )
            )
    return roots


def rel(path: Path, root: Path) -> str:
    return path.relative_to(root).as_posix()


def load_manifest(module: Path, root: Path) -> tuple[dict | None, list[str]]:
    path = module / "module.json"
    try:
        return json.loads(path.read_text()), []
    except json.JSONDecodeError as exc:
        return None, [f"{rel(path, root)}: invalid JSON: {exc}"]


def check_schema(manifest: dict, module: Path, root: Path, schema: dict) -> list[str]:
    validator = jsonschema.Draft202012Validator(schema)
    where = rel(module / "module.json", root)
    return [
        f"{where}: schema: {err.message}"
        for err in sorted(validator.iter_errors(manifest), key=str)
    ]


def check_no_version(manifest: dict, module: Path, root: Path) -> list[str]:
    if "version" in manifest:
        return [
            (
                f"{rel(module / 'module.json', root)}: remove `version`; "
                "module versions come from git tags"
            )
        ]
    return []


def check_entrypoint(manifest: dict, module: Path, root: Path) -> list[str]:
    entry = manifest.get("entrypoint") or "index.wdl"
    if not (module / entry).is_file():
        return [
            f"{rel(module / 'module.json', root)}: entrypoint `{entry}` does not exist"
        ]
    return []


def check_no_nested(module: Path, root: Path) -> list[str]:
    return [
        f"{rel(p, root)}: nested module.json is invalid inside module "
        f"`{rel(module, root)}`"
        for p in sorted(module.rglob("module.json"))
        if p.parent != module
    ]


def check_changelog(module: Path, root: Path) -> list[str]:
    path = module / "CHANGELOG.md"
    if not path.is_file():
        return [f"{rel(module, root)}: missing CHANGELOG.md"]
    if "## Unreleased" not in path.read_text().splitlines():
        return [f"{rel(path, root)}: missing a `## Unreleased` section"]
    return []


def check_no_dependencies(manifest: dict, module: Path, root: Path) -> list[str]:
    if manifest.get("dependencies"):
        return [
            (
                f"{rel(module / 'module.json', root)}: phase 1 modules declare no "
                "dependencies (see https://github.com/stjudecloud/workflows/pull/318)"
            )
        ]
    return []


def check_no_flat_files(root: Path) -> list[str]:
    errors = []
    for parent in MODULE_PARENTS:
        for path in sorted((root / parent).glob("*.wdl")):
            errors.append(f"{rel(path, root)}: flat file; convert to a module")
    return errors


def check_no_stray_manifests(root: Path) -> list[str]:
    stray = [root / "module.json"] if (root / "module.json").exists() else []
    workflows = root / "workflows"
    if workflows.is_dir():
        stray.extend(sorted(workflows.rglob("module.json")))
    return [
        f"{rel(p, root)}: module.json is not allowed here; only "
        f"{' and '.join(f'`{d}/<name>/`' for d in MODULE_PARENTS)} are modules"
        for p in stray
    ]


def consumer_check(root: Path, modules: list[Path]) -> list[str]:
    def failure(cmd: str, output: str) -> list[str]:
        lines = [f"consumer check: `{cmd}` failed"]
        lines.extend(f"consumer check:   {ln}" for ln in output.splitlines() if ln)
        return lines

    with tempfile.TemporaryDirectory() as tmp:
        consumer = Path(tmp)
        manifest = {
            "name": "consumer",
            "license": "MIT",
            "dependencies": {m.name: {"path": str(m)} for m in modules},
        }
        (consumer / "module.json").write_text(json.dumps(manifest, indent=4))
        imports = "".join(f"import {m.name}\n" for m in modules)
        (consumer / "index.wdl").write_text(
            f"version 1.4\n\n{imports}\nworkflow consumer {{}}\n"
        )
        for cmd in (
            ["sprocket", "dev", "module", "lock"],
            ["sprocket", "check", "index.wdl"],
        ):
            result = subprocess.run(
                cmd, cwd=consumer, capture_output=True, text=True, check=False
            )
            if result.returncode != 0:
                return failure(" ".join(cmd), result.stdout + result.stderr)
    return []


def extract_struct(text: str, name: str) -> str | None:
    start = text.find(f"struct {name} {{")
    if start == -1:
        return None
    depth = 0
    for i in range(start, len(text)):
        if text[i] == "{":
            depth += 1
        elif text[i] == "}":
            depth -= 1
            if depth == 0:
                return text[start : i + 1]
    return None


def check_struct_copies(root: Path) -> list[str]:
    errors = []
    for name, canonical, copy in STRUCT_COPIES:
        canonical_path = root / canonical
        if not canonical_path.is_file():
            continue
        expected = extract_struct(canonical_path.read_text(), name)
        if expected is None:
            errors.append(f"{canonical}: struct `{name}` not found")
            continue
        copy_path = root / copy
        actual = (
            extract_struct(copy_path.read_text(), name) if copy_path.is_file() else None
        )
        if actual is None:
            errors.append(f"{copy}: missing copy of struct `{name}` from {canonical}")
        elif actual != expected:
            errors.append(
                f"{copy}: struct `{name}` differs from {canonical}; "
                "the copies must be identical"
            )
    return errors


def load_schema(path: str | None) -> dict:
    if path:
        return json.loads(Path(path).read_text())
    out = subprocess.run(
        ["sprocket", "dev", "module", "schema"],
        check=True,
        capture_output=True,
        text=True,
    )
    return json.loads(out.stdout)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--root", default=".", help="repository root")
    parser.add_argument("--schema", help="module.json JSON schema file")
    parser.add_argument(
        "--consumer-check",
        action="store_true",
        help="also lock and check a scratch module depending on every module",
    )
    args = parser.parse_args(argv)

    root = Path(args.root).resolve()
    schema = load_schema(args.schema)

    errors: list[str] = []
    valid_modules: list[Path] = []
    for module in find_module_roots(root):
        if not (module / "module.json").is_file():
            errors.append(f"{rel(module, root)}: missing module.json")
            continue
        valid_modules.append(module)
        manifest, load_errors = load_manifest(module, root)
        errors.extend(load_errors)
        if manifest is not None:
            errors.extend(check_schema(manifest, module, root, schema))
            errors.extend(check_no_version(manifest, module, root))
            errors.extend(check_entrypoint(manifest, module, root))
            errors.extend(check_no_dependencies(manifest, module, root))
        errors.extend(check_no_nested(module, root))
        errors.extend(check_changelog(module, root))
    errors.extend(check_no_flat_files(root))
    errors.extend(check_struct_copies(root))
    errors.extend(check_no_stray_manifests(root))
    if args.consumer_check and valid_modules:
        errors.extend(consumer_check(root, valid_modules))

    for line in errors:
        print(line)
    return 1 if errors else 0


if __name__ == "__main__":
    sys.exit(main())
