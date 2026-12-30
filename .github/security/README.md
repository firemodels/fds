# PR checks

- All authors run builds and the virus scan independently.
- Listed PR authors may merge before any tests finish.
- Other authors must pass the virus scan before maintainers may merge their PRs.
- Merging never cancels or skips the scan or selected builds.

`pr-security.yml` checks the author and runs the virus scan.
`pr-builds.yml` runs the selected Linux and Windows builds and the line-ending and file-mode checks.
The macOS (`github-osx`) and CMake workflows run on manual request.

The author list is `trusted-developers.json`. An unlisted author completes `Check PR author`
with merge permission pending until the submitted revision passes scanning. A merge
snapshot is also scanned when available; its absence does not fail the PR head scan.
Require only `FDS / PR admission` as the merge
status; the author, scan, and build checks must not be required separately.

Run the regression tests from the repository root:

```sh
python3 -B -m unittest discover -s .github/security -p 'test_*.py'
```

See the [Configuration Management Plan](../../Manuals/FDS_Config_Management_Plan/FDS_Config_Management_Plan.tex) for configuration documentation.
