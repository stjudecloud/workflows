# Converting stjudecloud/workflows to WDL Modules — Design

Status: draft for approval · 2026-12-15

References:
- WDL Module Specification v1.0.0: https://github.com/openwdl/wdl/blob/wdl-1.4/modules/SPEC.md
- WDL 1.4 language spec (import forms): https://github.com/openwdl/wdl/blob/wdl-1.4/SPEC.md
- Earlier pilot (not merged): https://github.com/stjudecloud/workflows/pull/318

## Intent

Today St. Jude is effectively the only consumer of this repository. The goal is
to make the **tool wrappers** (`tools/*.wdl`) something other groups can declare
as versioned dependencies and pin safely, and later to do the same for the
finished workflows. Tool wrappers are the priority.

"Pin safely" means: a consumer who depends on `star ^2.1` gets bug fixes to
`star` and is never forced to take a breaking change because an unrelated
wrapper (e.g. `picard`) changed.

## Goals

- Every public tool wrapper is its own WDL module with its own semver, published
  by git tag, consumable via a `git` + `path` + `version` dependency.
- All WDL documents in the repo move to `version 1.4` in phase 1.
- Inter-module dependencies inside this repo are **version dependencies** on
  released tags (long-term decision), not local `path` dependencies.
- Development and CI can still test a change that spans a tool and its
  dependents in one PR.
- Phase 2 (workflows as modules) is enabled, not blocked, by phase 1 choices.

## Non-goals (phase 1)

- Converting workflows into modules (phase 2, outlined below).
- Grouping/convenience modules (e.g. `alignment`) — designed below, built later.
- A registry or discovery index (the spec defers this to OpenWDL).
- Module signing (`module.sig`) — optional in the spec; revisit later.
- **Release process and tagging** — deferred by the user until the module
  structure has been reviewed in the PR (see "Release process (deferred)").
- Supporting any engine other than Sprocket. The repo is Sprocket-only;
  miniwdl support is dropped.
- Splitting or redesigning `util` beyond marking it unstable.

## Anti-goals

- A single shared version across many tools (re-creates the coupling we are
  trying to remove).
- Duplicate copies of a tool (old flat file + module) living side by side.
- Committing CI-rewritten files (dependency overrides, container tags).
- Published modules whose declared dependencies don't match what they were
  tested against.

## Constraints from the specs (verified)

- A module is a directory with `module.json` at its root. **A nested
  `module.json` is invalid**, so a flat `tools/` with one manifest is one
  module; per-tool modules require one directory per tool.
- Module versions are git tags `v<semver>`; in a multi-module repo the tag is
  prefixed with the module's **directory path** (`tools/samtools/v1.0.0`).
  There is no `version` field in `module.json`.
- Quoted (relative) imports inside a module must resolve inside that module's
  root. Cross-module references require a declared dependency and a symbolic
  import, which requires `version 1.4` in the importing document.
- Dependency selectors: `version` (semver requirement), `tag`, `branch`,
  `commit` — exactly one. `path` selects a module subdirectory in a git repo.
  There is no override/patch mechanism (like Cargo's `[patch]`) in the spec.
- `module-lock.json` is optional for libraries; when present it must be
  committed. Only the consumer's lockfile is honored.
- Re-export works: names merged with `import * from dep` / `import { x } from
  dep` are visible to importers "exactly as if defined locally". Namespaced
  `import dep` does not propagate. Nested namespaces (`a.b.task`) are impossible.
- Scope-merging imports must not introduce duplicate names. Across `tools/`
  today, 10 task names repeat (`index` ×6, `sort` ×4, `align` ×3, `merge`,
  `markdup`, `flagstat`, `subsample`, `bam_to_fastq`, `merge_vcfs`,
  `scatter_interval_list`).

## Current state (relevant facts)

- 64 WDL documents, all `version 1.3`. (`AGENTS.md` still says 1.1 — stale.)
- 33 files in `tools/`, 120 tasks. Tools are leaves: the only tool-to-tool or
  tool-to-structure import is `tools/samtools.wdl` →
  `data_structures/flag_filter.wdl`. `tools/star.wdl` references
  `../data_structures/read_group.wdl` in help text only.
- Tests: `tools/test/<tool>.yaml`; fixtures resolved from `test/fixtures/`.
- `tools/CHANGELOG.md` is date-organized; tools have no versions today.
- Existing release tags are workflow-name-prefixed (`rnaseq-standard/v3.0.0`).
- License: MIT (whole repo).
- CI matrix discovers `*.wdl` via `find` (`sprocket-test.yaml`,
  `pull-check.yaml`); `pull-check.yaml` enforces relative internal imports and
  tagged external imports.
- CI already rewrites committed WDL before testing (`update_container_tags.sh`).

## Approaches considered

1. **In place, phased (chosen).** Phase 1 converts tools and data structures to
   per-tool modules in this repo; workflows stay non-module documents that
   quote-import the module files by relative path. Phase 2 converts workflows
   to modules with version dependencies. Chosen because it ships the priority
   (tools) first, keeps one repo/CI/Docker/fixture setup, and phase 2's
   version deps need tool tags that only phase 1 can create.
2. **Big-bang conversion on 1.4.** Rejected: workflows can't declare version
   dependencies on tool tags that don't exist yet, so it degrades into two
   steps with a long freeze between them.
3. **Separate repo for tool modules.** Rejected: shorter tags, but splits CI,
   Docker images, fixtures and changelogs, and adds friction to every
   tool+workflow change. Path-prefixed tags already support many modules per
   repo.

Within approach 1 the user decided: **one module per tool**; **version
dependencies** between modules long-term; **all documents move to 1.4 in
phase 1**. Grouping modules that re-export tool modules are wanted as an
option.

## Design — Phase 1

### Layout

```
tools/
  samtools/
    module.json
    samtools.wdl          # entrypoint (set via "entrypoint")
    CHANGELOG.md          # per-module, semver-headed
    test/samtools.yaml
  star/ ...
  util/ ...               # 0.x, see below
data_structures/
  flag_filter/
    module.json
    flag_filter.wdl
    CHANGELOG.md
    test/flag_filter.yaml
  read_group/ ...
workflows/                # unchanged structure; not modules in phase 1
```

*Builder's call (proposed):* entrypoint file keeps the tool's name
(`samtools.wdl`) with `"entrypoint": "samtools.wdl"` rather than `index.wdl`,
so file names stay meaningful in editors, diffs and `sprocket test` output.

### `module.json` (per tool)

```json
{
  "name": "samtools",
  "license": "MIT",
  "authors": ["St. Jude Cloud Team <support@stjude.cloud>"],
  "description": "WDL tasks wrapping SAMtools",
  "repository": "https://github.com/stjudecloud/workflows",
  "homepage": "https://stjudecloud.github.io/workflows/",
  "entrypoint": "samtools.wdl",
  "exclude": ["test/**"],
  "tools": [
    { "name": "samtools", "version": "1.19.2", "license": "MIT",
      "url": "https://www.htslib.org", "ids": ["biotools:samtools"] }
  ],
  "dependencies": {
    "flag_filter": {
      "git": "https://github.com/stjudecloud/workflows",
      "path": "data_structures/flag_filter",
      "version": "^1.0.0"
    }
  }
}
```

- `tools[]` is populated from the task containers (tool name + version) and
  the upstream tool's license. Multiple entries where a wrapper uses several
  images.
- `exclude: ["test/**"]` keeps tests out of published content/checksums.
- Authors/homepage values: builder to confirm the right public contact.

### Versioning and tags

- Public tool modules and data-structure modules start at **v1.0.0** (they are
  in production use and already stable).
- `tools/util` starts at **v0.1.0**. Semver 0.x carries no stability promise;
  tasks graduate to public modules (e.g. a `fastq-utils` module, or the tool
  module they belong to) as they stabilize. Candidates for graduation:
  `download`, `split_string`, `unpack_tarball`, `compression_integrity`,
  `concatenate_fastqs`, `split_fastq`. Likely internal:
  `check_fastq_and_rg_concordance`, `global_phred_scores`,
  `calc_feature_lengths`, `make_coverage_regions_bed`, `add_to_bam_header`.
- Tags: `tools/<name>/vX.Y.Z`, `data_structures/<name>/vX.Y.Z`.
- Semver contract per the module spec: same version ⇒ same interface and
  same expected outputs. Input/output renames or removals, container changes
  that alter outputs, and changed defaults that alter outputs are **major**;
  new optional inputs/tasks are **minor**; fixes with no interface/output
  change are **patch**. A repo-wide sweep (e.g. formatting, a future WDL
  version bump) bumps every touched module at the appropriate level.
- Moving to `version 1.4` happens before the v1.0.0 tags, so it is not a
  version event.

### Changelogs

- Each module gets `CHANGELOG.md` (Keep a Changelog, semver headers,
  `## Unreleased` at top).
- `tools/CHANGELOG.md` and `data_structures/CHANGELOG.md` are frozen with a
  final entry pointing to the per-module changelogs.
- `AGENTS.md` rule "update the relevant CHANGELOG" now means the module's own.

### Release process (deferred)

The user deferred the release decision (automatic tag-on-merge vs. a manual,
signed-off step) until the module structure is committed and reviewed in the
PR. Phase 1 work therefore:

- creates **no tags** and **no release automation**;
- still writes per-module changelogs with an `## Unreleased` section, so either
  release style can be adopted later;
- records the intended initial versions (v1.0.0 public, v0.1.0 `util`) in the
  PR description rather than in tags.

**Merge prerequisite:** because `samtools` declares a version dependency on
`flag_filter`, ordinary (non-CI) runs of anything importing `samtools` cannot
resolve until a `data_structures/flag_filter/v1.0.0` tag exists. The release
decision — or at minimum creating that first tag — must happen before the PR
merges to `main`. It does not block review.

### Inter-module dependencies and development override

- In phase 1 the only inter-module dependency is `samtools` → `flag_filter`
  (version dependency, `^1.0.0`). `star`'s help text pointer to `read_group`
  is updated to the new path; no dependency is added.
- **Bootstrap order:** `flag_filter` must be tagged `v1.0.0` before
  `samtools`'s dependency can resolve from git (see merge prerequisite above).
- **Network access (user decision):** runs are assumed to be able to reach
  GitHub. Accepted consequence: in phase 1, a non-module workflow that imports
  `samtools` resolves `flag_filter ^1.0.0` to the newest matching tag at run
  time, with no lockfile; full pinning arrives with phase 2 workflow modules
  and their lockfiles.
- **Struct identity:** `quality-check-standard.wdl` imports `FlagFilter`
  locally and also gets it via `samtools`. WDL allows identical duplicate
  struct definitions, so this works as long as the two match. Therefore any
  change to the `FlagFilter` struct (including adding a member) is a **major**
  version of `flag_filter`.
- **Dev/CI override:** new `developer_scripts/localize_module_deps.sh` rewrites
  every dependency whose `git` is this repository into
  `{"path": "<relative path to module>"}` in the working copy, mirroring
  `update_container_tags.sh`. CI runs it before `sprocket test` so a PR that
  changes `flag_filter` and `samtools` together tests them together.
  Rewritten manifests are never committed (`pull-check.yaml` should fail if a
  committed manifest has a `path` dependency pointing inside this repo).
- Lockfiles: tool modules are libraries; *builder's call:* no committed
  `module-lock.json` in phase 1.

### Workflows during phase 1

- Workflows remain non-module documents, upgraded to `version 1.4`.
- Their quoted relative imports are updated to the new file locations, e.g.
  `import "../../tools/samtools/samtools.wdl"`. This is legal because the
  workflow documents are not inside any module root.
- Existing workflow release tags (`rnaseq-standard/vX`) continue unchanged
  until phase 2.

### WDL 1.4 upgrade

- All 64 documents → `version 1.4`, formatted with `sprocket format`.
- Inside modules, `samtools.wdl` uses a symbolic import for its dependency
  (`import flag_filter` or `import { FlagFilter, ... } from flag_filter`).
- Optional, *builder's call:* adopt 1.4 import forms elsewhere only where it
  simplifies; not a goal.

### Branch and PR

- Reuse branch `refactor/wdl_modules` and draft PR #318 (user decision).
- Reset the branch to current `main` and redo the conversion from scratch,
  using the pilot only as reference; then force-push. (User authorized the
  reset; confirm nobody else has local work on the branch before pushing.)
- Pilot items not carried forward: the `tools/alignment/` grouping (bwa/star
  become their own modules), workflow modules for `dnaseq` and
  `bam-to-fastqs` (phase 2), `tools/mako.wdl` + `docker/mako/` (already on
  `main`). `tools/arriba/index.wdl` becomes `tools/arriba/arriba.wdl`.
- Pilot manifests predate the current spec: drop `version`, use `url` (not
  `homepage`) in `tools[]`, author strings (not objects), version
  dependencies (not in-repo `path`).
- This design doc is committed on that branch as its first commit.
- Update the PR description: phase 1 scope, the module list with intended
  initial versions, and the deferred release decision.

### CI and tooling changes

- `sprocket-test.yaml`: discovery via `find` still works with the new paths;
  add the `localize_module_deps.sh` step before tests.
- `pull-check.yaml`: (a) internal quoted imports must still be relative;
  (b) module `dependencies` must use `version` selectors (no `branch`/`commit`;
  `tag` only with justification); (c) no committed in-repo `path` deps;
  (d) every `module.json` validates (required fields, SPDX license, entrypoint
  exists) and no nested `module.json`.
- `validate-inputs.yaml` and docs generation (`cd.yaml`, `sprocket doc`):
  update hardcoded paths.
- Docs: update `README.md`, `CONTRIBUTING.md`, `best-practices.md`,
  `AGENTS.md`, `template/` and `.github/instructions/*` for the new layout,
  1.4 and per-module changelogs. Remove miniwdl from
  `developer_scripts/run_sprocket_or_miniwdl.sh` (or replace it with a
  Sprocket-only runner) and from `AGENTS.md`.

### Prerequisite / risk to retire first

Sprocket's support for 1.4 modules must cover: symbolic imports; `git`+`path`
+`version` resolution against path-prefixed tags; local `path` dependencies;
and — critically — resolving a module document's symbolic imports **when that
document is reached by a quoted import from a non-module workflow** (the
phase 1 workflow→`samtools` case). The spec does not spell out the last case.
The first implementation step is a spike on `flag_filter` + `samtools` + one
workflow that imports `samtools` to confirm this end to end (using
`localize_module_deps.sh`, since no tags exist yet).

*Fallback if unsupported (builder's call):* drop `samtools`'s dependency for
phase 1 and give the `samtools` module its own identical copy of the
`FlagFilter` struct (it uses only the struct, not the validation tasks), with
a CI check that the two copies stay byte-identical. Restore the dependency in
phase 2 or when Sprocket supports the case. Report the spike result to the
user before continuing either way.

### Spike result (2026-12-15, Sprocket 0.34.1) — fallback adopted

Probed with a scratch `ff` (struct) module, an `st` module depending on it,
and workflows importing `st`:

- A module's own symbolic import resolves when the module document is checked
  directly (after `sprocket dev module lock`; Sprocket **requires a
  `module-lock.json`** even for local `path` dependencies).
- **Fails:** a non-module workflow that quote-imports the module document —
  `error: \`ff\` is not a declared dependency`. Sprocket resolves symbolic
  imports against the root document's context, not the enclosing module.
- **Works:** a workflow that is itself a module (phase 2 shape) importing
  `st` symbolically; `st`'s dependency and its struct resolve transitively.
- **Works:** two identical `struct` definitions reaching one workflow.
- Sprocket writes local `path` dependencies into `module-lock.json` as
  **absolute paths**, so lockfiles with in-repo path deps must not be
  committed (relevant to phase 2's CI override).
- `sprocket test` discovers `tools/<name>/test/<name>.yaml` unchanged.

Consequence for phase 1: **no module declares dependencies.** `samtools`
carries an identical copy of the `FlagFilter` struct (only the struct; the
validation task/workflow stay in `data_structures/flag_filter`), enforced
byte-identical by a CI check. With no inter-module dependencies there is
nothing to lock and nothing to localize, so `localize_module_deps.sh`, the
"no committed in-repo `path` deps" check, and the `flag_filter` tag merge
prerequisite all move to phase 2. The `samtools` → `flag_filter` version
dependency is restored in phase 2, when workflows are modules.

## Design — Grouping modules (later, optional)

- A grouping module (e.g. `groups/alignment/`) contains `module.json` with
  version dependencies on member tool modules and **one small file per
  member** (`bwa.wdl` containing `import * from bwa`, etc.).
- Consumers write `import alignment/bwa` then `call bwa.align` — no renames
  needed despite repeated task names. A single merged `index.wdl` is possible
  only with explicit `as` renames for every collision.
- A grouping is versioned independently; a major bump in any member is a
  major bump of the grouping. It is a convenience, never required.
- Location (`groups/`) and membership: to decide when built.

## Design — Phase 2 (outline)

- Each workflow family becomes a module (`workflows/rnaseq/`, entrypoints for
  the user-facing workflows; `*-core` stays a sub-path file).
- Workflow modules depend on tool modules by version; `util` as `^0.x`.
- Release tags switch to path-prefixed form (`workflows/rnaseq/v4.0.0`);
  document the mapping from old tags.
- Workflow modules commit `module-lock.json` (they are the reproducible
  "applications").
- External remote-URL imports (XenoCP, SEAseq) are reviewed: convert to module
  dependencies if those projects publish modules, otherwise keep pinned URLs.

## Left to the builder

- Exact order of tool conversions within phase 1 (all in one PR vs batches),
  as long as no tool exists in both old and new locations on `main`.
- `tools[]` metadata details (bio.tools IDs, URLs) per module.
- Script implementation details for release tagging and dependency
  localization.
- Whether to use 1.4 import forms beyond what's required.

## Decided later

- Release process: automatic tag-on-merge vs. manual sign-off (after
  structure review in PR #318; must precede merge).
