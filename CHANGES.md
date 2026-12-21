# Changes

Version 1.0, 21 December 2026: first version.

## Changes to the programs relative to the working archives

- `code/ceiling/previous/prior/basis/run.sh`: the line `python3 -m zipfile -e ks_middle.zip "$tmp"` is replaced by a comment line and `mkdir -p "$tmp/ks_middle" && cp -R "$base/../../../../floor/previous/." "$tmp/ks_middle/"`. The archive `ks_middle.zip` is not shipped; its files are shipped unpacked, identical, as `code/floor/previous/`. Nothing else in the script changed. This edit was made after the last full rerun of the programs, which used the archive form.

No other program or data file was changed. In the working notes (`.tex`, `.md`), references to internal files that are not shipped and to the task specification were removed or replaced by pointers to the folders of this repository; no mathematical statement or number was changed. Files left out of the working archives: the compiled PDFs and HTML readers of the notes, the archive `ks_middle.zip` (shipped unpacked), internal status records and a few README files and note sources. The package manifests (`SHA256SUMS`) list the files that are included.
