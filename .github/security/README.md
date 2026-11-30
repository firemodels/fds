# PR checks

- All authors run builds and the virus scan independently.
- Listed PR authors may merge before any tests finish.
- Other authors must pass the virus scan before maintainers may merge their PRs.
- Merging never cancels or skips the scan or selected builds.

`pr-security.yml` checks the author and runs the virus scan.
`pr-builds.yml` runs the existing build/test jobs.
The author list is `trusted-developers.json`. An unlisted author fails `Check PR author`,
but scanning and builds still run. Require only `FDS / PR admission` as the merge
status; the author, scan, and build checks must not be required separately.

Run the regression tests from the repository root:

```sh
python3 -B -m unittest discover -s .github/security -p 'test_*.py'
```

See the [Configuration Management Plan](../../Manuals/FDS_Config_Management_Plan/FDS_Config_Management_Plan.tex) for configuration documentation.
