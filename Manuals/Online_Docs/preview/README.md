# Local online manuals

For accessibility scope, audit commands, and remaining human review, see
[Accessibility](ACCESSIBILITY.md). Accessibility is under development; these
manuals are not currently represented as fully Section 508 compliant.

## Shared manuals home page

Serve the shared build directory to browse all completed manuals:

~~~sh
python3 -m http.server 8767 --bind 127.0.0.1 --directory build
~~~

Paste this URL into the browser:

~~~text
http://127.0.0.1:8767/
~~~

Manuals are built in English; use your browser’s translation feature when reading. The reader
offers **All manuals** in the top bar when served from this shared directory.
That link stays hidden when serving an individual manual without a catalog.
New successful builds refresh the catalog automatically; the home page also
checks for editions that finished after it was generated. Reload to see them.
To generate the catalog and upgrade navigation assets in existing editions
without rebuilding:

~~~sh
python3 preview/build_catalog.py
~~~

The home page, registry, and copied assets are generated under ignored
`build/`. After combining separate build artifacts, refresh the catalog
once in the final assembly directory using `--root DIRECTORY`.

## Build another manual

The shared builder accepts an explicit manual:

| `--manual` | Manual | Output directory under `build/` |
| --- | --- | --- |
| `tech` | Technical Reference Guide, Volume 1 | `tech-guide` |
| `user` | User Guide | `user-guide` |
| `verification` | Verification Guide, Volume 2 | `verification-guide` |
| `validation` | Validation Guide, Volume 3 | `validation-guide` |
| `config` | Configuration Management Plan, Volume 4 | `config-guide` |

From `Manuals/Online_Docs`, for example:

```sh
./preview/build_manual.sh --manual user --language en --check
./preview/build_manual.sh --manual user --language en
python3 -m http.server 8767 --bind 127.0.0.1 --directory build/user-guide/html
```

Open **http://127.0.0.1:8767/en/index.html**. The index redirects to that
manual's first chapter. Substitute the manual key and output directory from the
table for another guide. Each guide has its own navigation, PDF link, search,
and generated HTML.

The original `build_tech_guide.sh` remains a shortcut for `--manual tech`.
`--check`, `--reuse-conversion`, and `--refresh-languages` work for every manual.
The converter follows inline chapters and recursive local inputs, including
generated tables, and removes temporary `\includeonly` selections in staging.
Scientific LaTeX sources remain unchanged. Multipage `xltabular` tables are
staged as `longtable` so their captions and headers survive TeX4ht conversion;
inline code with math escapes is split into code and MathML segments.
PDF figures become SVG for the
reader; PNG/JPEG figures retain their raster format. PGFPlots raster backgrounds
are embedded through EPS using Pillow (already in the FDS pip requirements).
Graphics inside LaTeX `picture` environments also use EPS, retaining the
composite diagram's arrows, labels, and embedded artwork in its generated SVG.

Inputs are resolved from this checkout's `Manuals`, with external paths such as
`../../../fig` and `../../../cad` resolved relative to each guide's source
directory. Populate the selected guide's `SCRIPT_FIGURES` and generated table
inputs, and supply its PDF for the PDF link, before building. `--check` reports
missing inputs without writing output. Copying figures into a different FDS
checkout does not make them available here. The Validation Guide references
thousands of figures, so its first conversion can take substantially longer.
Cross-manual references also require the referenced manual's PDF and `.aux`
metadata. For example, build the User Guide PDF before converting Validation.
The reader bundles that PDF and preserves section numbers using PDF destination
links; it does not require a separately served online User Guide.
If TeX4ht omits an internal reference anchor, the reader uses the original PDF
metadata to preserve that reference's number and link to its PDF destination.
Unknown broken references still fail validation.
Validation's uncaptioned histogram gallery uses source-name labels for navigation.
These labels do not describe the data: the accessibility audit explicitly flags
each panel for a supplemental description and does not certify conformance.

Converted figures are retained in each manual's `figure-cache-v2` directory,
keyed by source content. Rebuild progress marks reused figures as `(cached)`.
Existing successful conversions can seed this cache automatically. This avoids
repeating figure conversion when only text changes. `--reuse-conversion` goes
further and skips TeX entirely, but requires unchanged conversion inputs,
including external reference metadata and PDFs. These caches are build products.

PDF figure labels use positioned SVG text with system serif, sans-serif, and monospace fonts. The converter preserves text size, placement, weight, and italic styling without embedding font files. Symbols with nonstandard character mappings remain vector artwork. PyMuPDF converts the existing PDF figures; Poppler supplies the raster and EPS staging inputs.

Separate manual outputs can be built independently; never share an `--output`
directory between manuals. GitHub Actions integration is a subsequent step.

## Build the complete Technical Guide (Volume 1)

From `Manuals/Online_Docs`, run:

```sh
./preview/build_tech_guide.sh --language en
python3 -m http.server 8766 --bind 127.0.0.1 --directory build/tech-guide/html
```

Open **http://127.0.0.1:8766/en/overview.html**. Port 8766 keeps the original
three-chapter preview at 8765 available for comparison. The launcher selects a
Python interpreter with lxml; `FDS_DOCS_PYTHON` can override it. The equivalent
Python command is `python3 preview/build_preview.py --full --language en`.

The full mode follows the source book's active chapter order and geometry flag,
including all 13 current chapters, all 18 appendices, developers, preface,
disclaimer, acknowledgments, and references. Print-only cover/logo pages stay
in the PDF. It stages all 18 referenced external figures, including the images
under `fig/fds/Geometry_Figures` and the two PGFPlots background images, converts PDF figures for browser use, and
retains the original LaTeX inputs. Generated figures must already exist locally;
release-archive downloading is still future work.
PGFPlots backgrounds use `pdftops -eps` during staging so their artwork survives
the DVI-to-SVG conversion. Other PDF figures use `pdftocairo` as before.

Useful commands:

```sh
# Check English tools, sources, and figure availability only:
./preview/build_tech_guide.sh --language en --check
# Restyle an unchanged, successfully converted full guide:
./preview/build_tech_guide.sh --language en --reuse-conversion
```

The English guide has been built and structurally validated. Visual review of
the full manual is ongoing.
Conversion diagnostics are written to
`build/tech-guide/work/Manuals/FDS_Technical_Reference_Guide/conversion.log`.
The English build reports each LaTeX pass and bibliography stage, emits an
elapsed-time update every 30 seconds during quiet conversion steps, then reports
page counts for reader assembly and validation.
The complete converter output remains in the log.
No successful edition is replaced until page inventory, references, and assets
pass validation. A failure leaves the existing served edition intact.

## Browser translation and publication

Manuals are published in English under `html/en/`. Use the browser’s built-in translation feature to read another language; the build requires no translation packages, models, or caches. `--language en` remains accepted for existing build commands. Other language values are rejected.

After combining completed manual artifacts, run `python3 preview/build_catalog.py --root DIRECTORY` in the final assembly directory. The catalog lists completed English manuals only. Do not run multiple builds against the same work/output directory concurrently.

## Three-chapter preview

This pilot converts the original Equation, Mass, and Particle chapters with
make4ht/TeX4ht, then adds a styled reader with chapter navigation, section links,
and a local search index. All chapter text is generated from the LaTeX source.

Requirements: Python 3.12+ with `lxml` (see [the FDS requirements](../../../.github/requirements.txt)), TeX Live with
make4ht, Biber, dvisvgm, Ghostscript, and Poppler's `pdftocairo`. A locally built
Technical Guide PDF, its `.aux` files, and populated `SCRIPT_FIGURES` are required.
The PDF and auxiliary files must correspond to the local source.

From `Manuals/Online_Docs`:

```sh
python3 preview/build_preview.py
python3 -m http.server 8765 --bind 127.0.0.1 --directory build/tech-preview/html
```

Open http://127.0.0.1:8765/overview.html. Use `--reuse-conversion` to rebuild the
reader after changing its CSS, HTML template, or JavaScript without rerunning TeX.

The initial run used the bundled Python interpreter at
`/Users/rmcdermo/.cache/codex-runtimes/codex-primary-runtime/dependencies/python/bin/python3`.

The build adapts only staging copies: it removes PDF-specific drivers and the
colortbl package, braces text subscripts for MathML, and links references outside
the preview to the full PDF. Table styling is supplied by CSS. On this Mac,
`LIBGS` points dvisvgm to the installed Homebrew Ghostscript library so legacy
picture diagrams retain their geometry. The particle plot is converted from its
existing generated PDF into SVG. Math uses native MathML and a local math font.

The converter rejects reported TeX errors and missing diagram content, and the
reader build checks local links, fragment targets, and assets. Details and input
hashes are recorded in `build/tech-preview/html/build-manifest.json`.

Scientific typography follows NIST SP 811 (2008), especially §10.2.3.
The reader explicitly preserves Roman differential d/D in native MathML,
while keeping quantity variables italic. Run the regression checks with
`python3 -m unittest discover -s preview -p 'test_*.py'`.

Limitations: this is a three-chapter preview, uses existing local generated
figures rather than downloading a release archive, and renumbers bibliography
entries by first use in the preview. Browser visual/interaction checks were not
performed because the browser approval service failed. The Sphinx/Pandoc
comparison is pending dependency installation; its approval service also failed.
