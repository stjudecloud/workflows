# Change Log

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](http://keepachangelog.com/).

## 2026 December

### Changed

- Updated all WDL to v1.3 [#338](https://github.com/stjudecloud/workflows/pull/338)
- **Breaking:** replaced the `restrictive` input of `read_group.read_group_to_string` and `read_group.validate_read_group` with `permit_dangerous_characters` (default `false`), and added the same input to `read_group.get_read_groups`. By default, shell metacharacters (`$`, `` ` ``, `"`, `'`, `\`, `;`, `|`, `&`, `<`, `>`, `(`, `)`) are rejected in every `ReadGroup` field and spaces are rejected in `ID` and `SM`. Setting it to `true` validates only against the SAM specification.
- `read_group.validate_read_group` now anchors the whole `FO` and `PL` patterns, so values such as `PL:ILLUMINAX` are rejected

### Security

- `ReadGroup` fields are no longer interpolated into the `command` sections of `read_group.validate_read_group` and `read_group.inner_read_group_to_string`, preventing shell injection via crafted BAM `@RG` headers

## 2026 September

### Changed

- `read_group.inner_read_group_to_string` can now convert a `ReadGroup` struct to `Array[String]` when `split_on_field == true`[#282](https://github.com/stjudecloud/workflows/pull/282)

## 2026 February

### Changed

- Converted size checks to GB from GiB [#302](https://github.com/stjudecloud/workflows/pull/302)

## 2025 September

### Added

- Included a warning that the `read_group.get_read_groups` task will uppercase any `PL` values [#266](https://github.com/stjudecloud/workflows/pull/266)

### Changed

- Ported the python heredoc used in `read_group.get_read_groups` to a full script [#266](https://github.com/stjudecloud/workflows/pull/266)

## 2025 July

### Changed

- `read_group_to_string` now inserts tab escape sequences (`\t`) instead of tab literals when `format_as_sam_record = true` [#247](https://github.com/stjudecloud/workflows/pull/247).
- "validation tasks" no longer have output sections [#240](https://github.com/stjudecloud/workflows/pull/240).
- "lightweight tasks" now rely on the WDL spec's default `memory` and `disks` values instead of manually specifying something arbitrary [#240](https://github.com/stjudecloud/workflows/pull/240).
- `validate_string_is_12bit_oct_dec_or_hex` renamed to `validate_string_is_12bit_int` [#240](https://github.com/stjudecloud/workflows/pull/240).
- `read_group_to_string` task now named `inner_read_group_to_string`. This task should not be called by end users [#235](https://github.com/stjudecloud/workflows/pull/235).

### Added

- `read_group_to_string` workflow, which validates `ReadGroup` structs prior to converting them to strings [#235](https://github.com/stjudecloud/workflows/pull/235).
  - This should be used instead of the `inner_read_group_to_string` task.
