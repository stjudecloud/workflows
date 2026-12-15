#!/usr/bin/env python3
"""Check the WDL module structure of this repository.

Every directory under `tools/` and `data_structures/` that contains a
`module.json` is a module root. See design/2026-12-15-wdl-modules-design.md.

Usage: check_modules.py [--root DIR] [--schema FILE]

Without `--schema`, the manifest schema is read from `sprocket dev module schema`.
Exits 0 when clean, 1 otherwise; prints one `<relative path>: <message>` line
per problem.
"""

from __future__ import annotations

import argparse
import json
import subprocess
import sys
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
            roots.extend(sorted(p.parent for p in base.glob("*/module.json")))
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
                "dependencies (see design/2026-12-15-wdl-modules-design.md)"
            )
        ]
    return []


def check_no_flat_files(root: Path) -> list[str]:
    errors = []
    for parent in MODULE_PARENTS:
        for path in sorted((root / parent).glob("*.wdl")):
            errors.append(f"{rel(path, root)}: flat file; convert to a module")
    return errors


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
    args = parser.parse_args(argv)

    root = Path(args.root).resolve()
    schema = load_schema(args.schema)

    errors: list[str] = []
    for module in find_module_roots(root):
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

    for line in errors:
        print(line)
    return 1 if errors else 0


if __name__ == "__main__":
    sys.exit(main())
