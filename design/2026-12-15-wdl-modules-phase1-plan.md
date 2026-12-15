# WDL Modules Phase 1 Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Convert every tool wrapper and data structure in stjudecloud/workflows into its own WDL module (one directory + `module.json` each), move all WDL to `version 1.4`, and put the result on branch `refactor/wdl_modules` / draft PR #318 for structure review.

**Architecture:** Each `tools/<name>.wdl` becomes `tools/<name>/<name>.wdl` with `module.json`, `CHANGELOG.md` and `test/<name>.yaml`; same for `data_structures/<name>/`. Workflows stay non-module documents and quote-import module files by relative path. No module declares dependencies in phase 1 (Sprocket can't resolve a module's symbolic import when reached from a non-module workflow), so `samtools` carries an identical copy of the `FlagFilter` struct. A new checker script enforces the module rules in CI.

**Tech Stack:** WDL 1.4, Sprocket 0.34.1 (`sprocket check|test|format`, `sprocket dev module schema`), Python 3 + `jsonschema` (checker), GitHub Actions.

**Spec:** `design/2026-12-15-wdl-modules-design.md` (read "Design — Phase 1" and "Spike result").

## Global Constraints

- All `.wdl` files: `version 1.4`.
- Module dirs: `tools/<name>/` and `data_structures/<name>/`; `<name>` = the old file stem (e.g. `bwamem2`, `flag_filter`). Nested `module.json` is invalid.
- `module.json` keys used: `name`, `license` ("MIT"), `authors` (array of **strings**), `description`, `repository` ("https://github.com/stjudecloud/workflows"), `homepage` ("https://stjudecloud.github.io/workflows/"), `entrypoint` ("<name>.wdl"), `exclude` (["test/**"]), `tools` (array of `{name, version, license, url?, ids?}`). **No `version` key. No `dependencies` key** (phase 1).
- `tools[].url`, never `tools[].homepage`. `tools[].license` is the upstream tool's SPDX id.
- Authors: `"St. Jude Cloud Team <support@stjude.cloud>"` unless the user gives another contact (flag it in the PR description).
- `CHANGELOG.md` per module: Keep a Changelog, starts with `## Unreleased`.
- Intended initial versions (PR description only — **create no tags**): v1.0.0 for every module except `tools/util` at v0.1.0.
- No release automation in this phase. No miniwdl support.
- Never commit output of `update_container_tags.sh` or any rewritten-for-CI file.
- Spec/plan docs live in `design/` (`docs/` is gitignored generated output).

## Review Focus

1. A workflow import still pointing at an old flat path (`tools/x.wdl`) — expect `sprocket check --lint .` to fail; Task 4/5 run it repo-wide.
2. Help text / `meta` / Markdown still referencing `../data_structures/flag_filter.wdl` or `tools/<x>.wdl` — readers follow dead paths; Task 5 greps for them.
3. The `FlagFilter` copy in `samtools` drifting from the canonical struct — `quality-check-standard` would fail to type-check; Task 3's checker pins byte-identity.
4. An outside consumer importing a tool module by git — never exercised by repo CI; Task 7 runs a scratch consumer against the pushed branch.
5. `sprocket-baseline.toml` entries keyed to old paths — CI lint fails with "stale entries"; Task 5 regenerates the baseline.

---

### Task 1: Prepare branch and worktree

**Files:**
- Create (in worktree): `design/2026-12-15-wdl-modules-design.md`, `design/2026-12-15-wdl-modules-phase1-plan.md` (copied from the main checkout's `design/`)

- [ ] **Step 1: Confirm nobody else has unpushed work on the branch**

Run: `git fetch origin && git log --oneline origin/refactor/wdl_modules -12 && gh pr view 318 --repo stjudecloud/workflows --json commits --jq '.commits[-1].oid'`
Expected: tip is `dbc8a7e8` ("feat: mako implementation"). If not, stop and ask the user.

- [ ] **Step 2: Create a worktree on the branch, reset to main (user-authorized)**

```bash
git worktree add ../workflows-modules refactor/wdl_modules
cd ../workflows-modules
git reset --hard origin/main
git lfs pull
```
Expected: `git log -1` equals `origin/main`; `ls tools/*.wdl | wc -l` → 31.

- [ ] **Step 3: Commit the design and plan**

```bash
cp <main-checkout>/design/2026-12-15-wdl-modules-*.md design/
git add -- design && git commit -m "docs: WDL modules phase 1 design and plan" -- design
```

Do **not** push yet (Task 7).

---

### Task 2: Upgrade all WDL to 1.4

**Files:**
- Modify: every `*.wdl` (64 incl. `template/task-examples.wdl`)
- Modify: `sprocket-baseline.toml` (only if new diagnostics)

- [ ] **Step 1: Prove nothing is 1.4 yet**

Run: `grep -L '^version 1.4' $(git ls-files '*.wdl') | wc -l`
Expected: 64.

- [ ] **Step 2: Rewrite version lines and format**

Replace `^version 1.3$` → `version 1.4` in every tracked `.wdl`, then `sprocket format overwrite .`.

- [ ] **Step 3: Verify**

Run: `grep -L '^version 1.4' $(git ls-files '*.wdl')` → no output.
Run: `sprocket check --lint .` → exit 0. Fix any new 1.4 diagnostic in the WDL (preferred) rather than baselining; baseline only pre-existing-style notes and list them in the commit message.
Run: `sprocket test --exclude-tag slow --exclude-tag high_mem --exclude-tag gpu tools/md5sum.wdl data_structures/flag_filter.wdl` → all pass.

- [ ] **Step 4: Commit**

```bash
git commit -am "feat!: upgrade all WDL documents to version 1.4"
```

---

### Task 3: Module checker script

**Files:**
- Create: `developer_scripts/check_modules.py`
- Create: `developer_scripts/tests/test_check_modules.py`

**Interfaces:**
- Produces: CLI `python3 developer_scripts/check_modules.py [--root DIR] [--schema FILE]`. Exit 0 if clean, 1 otherwise; one line per problem: `<relative path>: <message>`. Without `--schema`, obtains the schema by running `sprocket dev module schema`. Depends only on stdlib + `jsonschema`.
- Produces: module discovery = every directory under `tools/` and `data_structures/` containing `module.json`.

Checks (each gets its own error message):
- C1 `module.json` validates against the schema.
- C2 no top-level `version` key ("versions come from git tags").
- C3 entrypoint file exists (default `index.wdl`).
- C4 no `module.json` in any subdirectory of a module root.
- C5 `CHANGELOG.md` exists in the module root and contains a line `## Unreleased`.
- C6 no `*.wdl` directly in `tools/` or `data_structures/` ("flat file; convert to a module").
- C7 no non-empty `dependencies` ("phase 1: modules declare no dependencies; see design").
- C8 struct copies byte-identical: constant `STRUCT_COPIES = [("FlagFilter", "data_structures/flag_filter/flag_filter.wdl", "tools/samtools/samtools.wdl")]`; extract text from `struct <Name> {` to its matching closing `}` in each file and compare; also error if either file or struct is missing. Skip C8 entries whose canonical file doesn't exist yet (keeps the script usable mid-conversion).

- [ ] **Step 1: Write failing tests**

`unittest` tests that build temp trees and pass `--schema` pointing to a temp schema `{"type":"object","required":["name","license"]}`. One test per check plus a clean-tree test:
- `test_clean_tree_passes` — one valid module (`tools/md5sum/` with module.json, md5sum.wdl, CHANGELOG with `## Unreleased`) → exit 0, no output.
- `test_schema_violation` — module.json missing `license` → exit 1, line starts `tools/md5sum/module.json:`.
- `test_version_key_rejected`, `test_missing_entrypoint`, `test_default_entrypoint_index_wdl` (no `entrypoint` key, `index.wdl` present → passes), `test_nested_manifest`, `test_missing_changelog`, `test_changelog_without_unreleased`, `test_flat_tool_file`, `test_dependencies_rejected`, `test_struct_copy_identical_passes`, `test_struct_copy_drift` (copy has an extra member → exit 1, message names `FlagFilter`).

- [ ] **Step 2: Run tests — expect failure**

Run: `python3 -m unittest discover -s developer_scripts/tests -v`
Expected: errors (script missing).

- [ ] **Step 3: Implement `developer_scripts/check_modules.py`**

`main(argv: list[str] | None = None) -> int`; one function per check returning `list[str]` of error lines.

- [ ] **Step 4: Run tests — expect pass; lint**

Run: `python3 -m unittest discover -s developer_scripts/tests -v` → all OK.
Run: `uv run ruff format developer_scripts/ && uv run ruff check developer_scripts/` → clean.
Run against the repo now: `uv run --with jsonschema python3 developer_scripts/check_modules.py` → reports C6 for every flat file (expected at this stage).

- [ ] **Step 5: Commit**

```bash
git add developer_scripts/check_modules.py developer_scripts/tests
git commit -m "feat: add module structure checker"
```

---

### Task 4: Convert data structures and samtools (reference conversions)

Establishes the **module conversion procedure** that Task 5 repeats.

**Files:**
- Move: `data_structures/{flag_filter,read_group}.wdl` → `data_structures/<n>/<n>.wdl`; `data_structures/test/<n>.yaml` → `data_structures/<n>/test/<n>.yaml`
- Move: `tools/samtools.wdl` → `tools/samtools/samtools.wdl`; `tools/test/samtools.yaml` → `tools/samtools/test/samtools.yaml`
- Create: `module.json`, `CHANGELOG.md` in each of the 3 module dirs
- Modify: every WDL importing these files (find with `grep -rln 'flag_filter.wdl\|read_group.wdl\|samtools.wdl' --include=*.wdl .`)
- Modify: `data_structures/CHANGELOG.md` (freeze)

**Module conversion procedure** (for module `<n>` at `<dir>` = `tools` or `data_structures`):
1. `git mv <dir>/<n>.wdl <dir>/<n>/<n>.wdl`; if `<dir>/test/<n>.yaml` exists, `git mv` it to `<dir>/<n>/test/<n>.yaml`.
2. Write `<dir>/<n>/module.json` per Global Constraints. `description`: one line from the file's purpose. `tools[]`: one entry per distinct upstream tool in the file's `container:` lines (name + version from the image tag, SPDX license of the upstream tool, `url` = project page, `ids` = `biotools:<id>` when one exists). Data-structure modules and `util` may have no `tools[]`.
3. Write `<dir>/<n>/CHANGELOG.md`: Keep a Changelog header, `## Unreleased`, `### Changed`, `- Converted to a WDL module; moved to \`<dir>/<n>/\``.
4. Fix quoted imports **inside** the moved file (paths are now one level deeper) and in every importer (`../../tools/<n>.wdl` → `../../tools/<n>/<n>.wdl`, etc.). Imports inside a module must stay inside its root — the phase 1 tools import nothing else.
5. Fix help/meta strings mentioning the old path.

- [ ] **Step 1: Apply the procedure to `flag_filter` and `read_group`**

- [ ] **Step 2: Apply the procedure to `samtools`, replacing its import with a struct copy**

Remove `import "../data_structures/flag_filter.wdl"` from `samtools.wdl`; paste the `struct FlagFilter { ... }` block **byte-identical** to the one in `data_structures/flag_filter/flag_filter.wdl` (including its comments inside the braces) above the first task, preceded by the comment `# Identical copy of data_structures/flag_filter FlagFilter; enforced by developer_scripts/check_modules.py (C8).` Update the two help strings that say `see ../data_structures/flag_filter.wdl` to `see the flag_filter module (data_structures/flag_filter/)`.

- [ ] **Step 3: Freeze `data_structures/CHANGELOG.md`**

Add a final `## Unreleased` entry: "Each data structure is now a WDL module with its own CHANGELOG.md under `data_structures/<name>/`. This file is no longer updated."

- [ ] **Step 4: Verify**

Run: `uv run --with jsonschema python3 developer_scripts/check_modules.py 2>&1 | grep -v 'flat file'` → no output (only remaining tool flat files reported).
Run: `sprocket check --lint .` → exit 0 (stale-baseline errors for moved paths are expected; if they block, run `sprocket check --lint --generate-baseline .` and re-run).
Run: `sprocket test --exclude-tag slow --exclude-tag high_mem --exclude-tag gpu data_structures/flag_filter/flag_filter.wdl data_structures/read_group/read_group.wdl tools/samtools/samtools.wdl workflows/qc/quality-check-standard.wdl` → all pass (no tests for the workflow is fine; it must at least load).
Run: `sprocket check --lint workflows/qc/quality-check-standard.wdl` → exit 0 (both `FlagFilter` definitions accepted).

- [ ] **Step 5: Commit**

```bash
git add -A data_structures tools workflows sprocket-baseline.toml
git commit -m "refactor!: convert data structures and samtools to WDL modules"
```

---

### Task 5: Convert remaining tools

**Files:**
- Move/create per procedure for the 30 remaining `tools/*.wdl`: arriba bwa bwamem2 clair deeptools deepvariant fastp fastqc fq gatk4 htseq kraken2 librarian mako manta md5sum minimap2 mosdepth multiqc mutect2 ngsderive picard qualimap salmon sambamba star strelka util vg (31 minus samtools; use whatever `ls tools/*.wdl` shows on the reset branch)
- Modify: all importing workflows; `tools/CHANGELOG.md` (freeze, same wording as Task 4 Step 3 with `tools/<name>/`); `sprocket-baseline.toml` (regenerate)

`util` specifics: `description` states "Unstable grab-bag of utility tasks; no stability guarantees (0.x)"; its CHANGELOG notes intended initial version 0.1.0.

- [ ] **Step 1: Apply the procedure to all remaining tools** (commit in 2–3 alphabetical batches if convenient; every commit must pass Step 2's `sprocket check`)

- [ ] **Step 2: Verify**

Run: `uv run --with jsonschema python3 developer_scripts/check_modules.py` → exit 0, no output.
Run: `ls tools/*.wdl data_structures/*.wdl 2>/dev/null` → no output; `ls tools/test data_structures/test 2>/dev/null` → no output (dirs removed).
Run: `grep -rnE '(tools|data_structures)/[a-z0-9_]+\.wdl' --include='*.wdl' --include='*.md' --include='*.yaml' . | grep -vE '(tools|data_structures)/([a-z0-9_]+)/\2\.wdl' | grep -v '^./design/'` → no output (no dead old-path references).
Run: `sprocket check --lint --generate-baseline . && sprocket check --lint .` → exit 0; `git diff --stat sprocket-baseline.toml` shows only path changes (same rules/count, 8 entries or fewer).
Run: `sprocket test --exclude-tag slow --exclude-tag high_mem --exclude-tag gpu .` → same pass set as `main` (record counts in the PR description; investigate any new failure).

- [ ] **Step 3: Commit**

```bash
git add -A tools workflows sprocket-baseline.toml
git commit -m "refactor!: convert all tool wrappers to WDL modules"
```

---

### Task 6: CI, scripts and docs

**Files:**
- Modify: `.github/workflows/pull-check.yaml` (add `module_check` job)
- Modify: `developer_scripts/run_sprocket_or_miniwdl.sh` → rename to `developer_scripts/run_sprocket.sh`, drop the `RUNNER`/miniwdl branches
- Modify: `README.md` (layout section), `CONTRIBUTING.md`, `best-practices.md`, `template/task-examples.wdl` header comments if they mention layout, `.github/instructions/wdl.instructions.md`
- Do **not** commit `AGENTS.md` (untracked in the user's checkout); list needed AGENTS.md edits in the PR description instead.

- [ ] **Step 1: Add the CI job**

`module_check` job in `pull-check.yaml`: checkout → `stjude-rust-labs/setup-sprocket@v1` (with `github-token`) → `pip install jsonschema` → `python3 -m unittest discover -s developer_scripts/tests` → `python3 developer_scripts/check_modules.py`.

- [ ] **Step 2: Sprocket-only runner**

Rename via `git mv`; remove miniwdl paths; usage text no longer mentions `RUNNER`. Verify: `./developer_scripts/run_sprocket.sh -t compute_checksum tools/md5sum/md5sum.wdl file=README.md` succeeds; `grep -rn miniwdl developer_scripts README.md CONTRIBUTING.md best-practices.md .github` → no output (except `.gitignore`, untouched).

- [ ] **Step 3: Docs**

README layout: `tools/<name>/` = one module per tool (`module.json`, `<name>.wdl`, `CHANGELOG.md`, `test/`), same for `data_structures/`; workflows not yet modules. CONTRIBUTING/best-practices: new tool = new module dir (with the procedure's files), WDL `version 1.4`, update the module's own `CHANGELOG.md` under `## Unreleased`, Sprocket only, phase 1 "no module dependencies" rule.

- [ ] **Step 4: Verify**

Run: `uv run python3 -c "import yaml,sys; yaml.safe_load(open('.github/workflows/pull-check.yaml'))"` → no error.
Run: cspell per `cspell.json` on changed Markdown (`npx cspell --no-progress README.md CONTRIBUTING.md best-practices.md design/*.md`) → no findings (add legitimate words to `cspell.json`).

- [ ] **Step 5: Commit**

```bash
git add -A .github developer_scripts README.md CONTRIBUTING.md best-practices.md template cspell.json
git commit -m "ci: check module structure; docs and runner for Sprocket-only modules"
```

---

### Task 7: Publish to PR #318 and consumer smoke test

- [ ] **Step 1: Force-push (user-authorized reset)**

Re-run Task 1 Step 1's check (tip still `dbc8a7e8`), then `git push --force-with-lease=refactor/wdl_modules:dbc8a7e8 origin refactor/wdl_modules`.

- [ ] **Step 2: Outside-consumer smoke test**

In the scratchpad, create a consumer module with `"dependencies": {"md5sum": {"git": "https://github.com/stjudecloud/workflows", "path": "tools/md5sum", "branch": "refactor/wdl_modules"}, "samtools": {... "path": "tools/samtools", "branch": "refactor/wdl_modules"}}` and an `index.wdl` (`version 1.4`) that does `import md5sum`, `import samtools`, and calls `md5sum.compute_checksum` plus one samtools task taking a `FlagFilter`. Run `sprocket dev module lock` then `sprocket check index.wdl`.
Expected: exit 0. (Branch selector is for the smoke test only — real consumers will use `version` once tags exist.) Report the result in the PR.

- [ ] **Step 3: Update PR #318**

Title: `refactor: WDL modules phase 1 (tools and data structures)`. Keep it draft. Body: phase 1 scope; module table (path → intended initial version: all v1.0.0, `tools/util` v0.1.0); "no tags created — release process decision deferred until structure review; must be decided before merge"; spike result and the `FlagFilter` copy; test pass counts vs `main`; author contact placeholder to confirm; AGENTS.md edits needed (version 1.4, layout, Sprocket only, per-module changelogs); smoke-test result. End with the Claude Code attribution line.

- [ ] **Step 4: Bind and check CI**

Use `mcp__ccd_pr__get_status` / `bind_pr` for PR 318; read CI results and report; fix failures in new commits.
