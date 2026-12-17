# FDS Repository Guidance

Follow the [Developer Commit Guidelines](https://github.com/firemodels/fds/wiki/Developer-Commit-Guidelines). Key requirements:

- Fortran: use `IMPLICIT NONE`, uppercase code, three-space indentation without tabs, and lines no longer than 132 characters. Follow existing spacing and `IF (...) THEN`, `ENDIF`, and `ENDDO` conventions.
- Use descriptive names, named constants, explicit real precision (`_EB`/`_FB`), and tolerances for real comparisons. Name long blocks and qualify their `CYCLE`/`EXIT` statements; alphabetize namelist inputs.
- Add verification tests for code changes and document new cases and inputs in the guides. Build affected source with repository makefiles in debug mode, without errors or warnings, using GNU and Intel when available.
- Update relevant manuals and release notes; mark beta features. Soft-wrap prose, follow NIST SP 811, and compile edited guides with `make_guide.sh`. Keep generated binaries and non-release PDFs out of commits.
- For every case added to the verification dataplot inputs, add a matching `\label{Dataname}` to the Verification Guide and check that the label exists exactly once, including separate dataplot names for multiple plots from one case.
- Keep changes and PRs small and focused, with no merge commits. Use descriptive commit prefixes such as `FDS Source`, `FDS User Guide`, or `Python`.

## Documentation and code comments

- Describe current behavior and usage directly. Keep change history, incident explanations, and commit-message-style prose out of general documentation and code comments.
- Keep documentation general. Mention specific platform or dependency versions only when they are needed to explain a requirement or use the software, not to recount the incident that motivated a change.
- Do not describe a policy or configuration as temporary unless an explicit plan establishes that it is temporary.
- Use comments to explain non-obvious behavior, constraints, or technical rationale needed to understand the code. Do not add comments that merely announce an edit or explain why it was made. For workflows, document how they are triggered and what they check.

## Python dependency compatibility across Firemodels

- Keep Python dependencies compatible across FDS, CFAST, and SMV on Linux, macOS, and Windows; scope platform- or Python-specific pins with environment markers.
- Validate dependency changes against the supported Python versions and affected CI/bundle builds; explicitly report any untested configurations.
