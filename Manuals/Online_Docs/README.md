# Online manuals

Activate the shared FDS Python environment from `.github/requirements.txt`. Build the five PDF manuals first, with their figures, generated tables, and `.aux` files. HTML conversion also requires TeX Live (`make4ht`, `biber`, `dvisvgm`, `kpsewhich`) and Poppler (`pdftocairo`, `pdftops`).

From `Manuals/Online_Docs`:

```sh
./build.sh
./serve.sh
```

Open http://127.0.0.1:8767. Stop the server with Ctrl-C.

`build.sh` builds all five English manuals in `build/`, runs their static accessibility audits, then copies the complete website to `~/.firebot/online-docs/` and creates `~/.firebot/online-docs.zip`. Set `FDS_CI_STATE_DIR` to override that parent directory, or pass `--state-dir DIRECTORY` to the build. `preview/` contains the build tools and tests. Set `FDS_DOCS_PYTHON` to override the Python interpreter. Generated manuals stay out of Git. Readers use browser translation.

Run `./build.sh --check` to check every manual's inputs without writing build output. `./build.sh --reuse-conversion` restyles existing conversions only when their input signatures still match. Failed checks, conversions, audits, or packaging preserve the previous packaged site and ZIP. Accessibility reports are written under `build/accessibility/`; human accessibility and visual review are still required. See [the detailed build instructions](preview/README.md) for individual manuals and conversion requirements.

Linux Firebot calls `build.sh` after successful PDF generation, logging to `stage5_online_docs`. With guide uploads requested (`-U`), Firebot uploads `online-docs.zip` alongside the PDFs to `firemodels/test_bundles`, release `FDS_TEST`, only when the current run built it successfully and the CI error log is empty. Building alone does not upload.

To publish the prepared ZIP to GitHub Pages, manually run **Deploy online manuals** on `master` in the `firemodels/fds` Actions tab. The workflow downloads `online-docs.zip` from `FDS_TEST` and deploys it without rebuilding the manuals. GitHub Pages must have **Settings → Pages → Source → GitHub Actions** selected. The workflow runs only when manually requested on the central repository’s `master` branch.

Run the packaging tests with `python3 -m unittest discover -s preview -p 'test_online_docs.py'`.
