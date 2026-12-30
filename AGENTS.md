# FDS Repository Guidance

Follow the [Developer Commit Guidelines](https://github.com/firemodels/fds/wiki/Developer-Commit-Guidelines). Key requirements:

- Fortran: use `IMPLICIT NONE`, uppercase code, three-space indentation without tabs, and lines no longer than 132 characters. Follow existing spacing and `IF (...) THEN`, `ENDIF`, and `ENDDO` conventions.
- Use descriptive names, named constants, explicit real precision (`_EB`/`_FB`), and tolerances for real comparisons. Name long blocks and qualify their `CYCLE`/`EXIT` statements; alphabetize namelist inputs.
- Add verification tests for code changes and document new cases and inputs in the guides. Build affected source with repository makefiles in debug mode, without errors or warnings, using GNU and Intel when available.
- Do not add unit tests or other test code alongside source or script changes unless asked. Continuous integration (Firebot and the repository workflows) is the test: it fails if the code is incorrect. Use the fewest lines of code needed.
- Keep Fortran source (`.f90`), FDS input (`.fds`), Smokeview configuration (`.ini`), Python (`.py`), and LaTeX (`.tex`) files non-executable (mode 644); run Python scripts with `python`. Only shell scripts are executable. Preserve each file's mode when editing, create new files of these types with mode 644, and check `git diff --summary` for mode changes before handing off. The `Line_Endings` workflow fails if one of these files is executable.
- Keep changes and PRs small and focused, with no merge commits. Use descriptive commit prefixes such as `FDS Source`, `FDS User Guide`, or `Python`.

## Documentation and code comments

- Describe current behavior and usage directly. Keep change history, incident explanations, and commit-message-style prose out of general documentation and code comments.
- Keep documentation general. Mention specific platform or dependency versions only when they are needed to explain a requirement or use the software, not to recount the incident that motivated a change.
- Do not describe a policy or configuration as temporary unless an explicit plan establishes that it is temporary.
- Use comments to explain non-obvious behavior, constraints, or technical rationale needed to understand the code. Do not add comments that merely announce an edit or explain why it was made. For workflows, document how they are triggered and what they check.

## Python dependency compatibility across Firemodels

- Keep Python dependencies compatible across FDS, CFAST, and SMV on Linux, macOS, and Windows; scope platform- or Python-specific pins with environment markers.
- Validate dependency changes against the supported Python versions and affected CI/bundle builds; explicitly report any untested configurations.

## Manuals

- Update relevant manuals and release notes; mark beta features. Soft-wrap prose, follow NIST SP 811, and compile edited guides with `make_guide.sh`. Keep generated binaries and non-release PDFs out of commits.
- For every case added to the verification dataplot inputs, add a matching `\label{Dataname}` to the Verification Guide and check that the label exists exactly once, including separate dataplot names for multiple plots from one case.
- In the FDS Verification Guide and FDS Validation Guide, do not document in the text the extent to which FDS may have under or over-predicted an analytical solution or experimental measurement. The graphs and the uncertainty statistics are sufficient to quantify accuracy. Keep in mind that new FDS results are added to the repository frequently, in which case text commentary may become stale.
- Refer to FDS results as "model predictions" and experimental results as "experimental measurements". 
- Refer to experiments as "experiments" and not "tests". Sometimes experiments are labeled "Test X" but we still refer to them as experiments. A "test" usually refers to some specific qualifying requirement maintained by a professional organization, like NFPA, ASTM,etc., whereas an "experiment" is a more general term.

