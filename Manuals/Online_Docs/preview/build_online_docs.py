#!/usr/bin/env python3
"""Build, audit, and package the English FDS online manuals."""
import argparse
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile
from zipfile import BadZipFile, ZIP_DEFLATED, ZipFile
from lxml import etree

PREVIEW = Path(__file__).resolve().parent
DOCS = PREVIEW.parent
from manuals import MANUALS
from build_catalog import catalog_entries, refresh_catalog

MAX_SITE_BYTES = 1_000_000_000  # GitHub Pages published-site limit.


def compact_svg(path):
    """Remove optional path separators without rounding geometry or changing text."""
    tree = etree.parse(str(path))
    containers = {'{http://www.w3.org/2000/svg}' + name
                  for name in ('svg', 'g', 'defs', 'clipPath')}
    for element in tree.iter():
        if element.tag in containers and element.text and element.text.isspace():
            element.text = None
        parent = element.getparent()
        if parent is not None and parent.tag in containers and element.tail and element.tail.isspace():
            element.tail = None
    for element in tree.iter('{http://www.w3.org/2000/svg}path'):
        data = element.get('d')
        if data:
            data = re.sub(r'\s*([MmZzLlHhVvCcSsQqTtAa,])\s*', r'\1', data)
            data = re.sub(r'\s+(-)', r'\1', data)
            data = re.sub(r'(?<![0-9.])0\.', '.', data)
            element.set('d', data)
    tree.write(str(path), encoding='utf-8', xml_declaration=True)


def run(*arguments):
    subprocess.run([str(argument) for argument in arguments], check=True)


def check_inputs():
    failed = []
    for key in MANUALS:
        try:
            run(sys.executable, PREVIEW / 'build_preview.py', '--full', '--manual', key,
                '--language', 'en', '--check')
        except subprocess.CalledProcessError:
            failed.append(key)
    if failed:
        raise RuntimeError('Input checks failed for: ' + ', '.join(failed))


def check_archive(path):
    with ZipFile(path) as archive:
        names = set(archive.namelist())
        for name in ('index.html', 'catalog.css', 'manuals.json'):
            if name not in names:
                raise RuntimeError(f'Missing catalog file in archive: {name}')
        for manual in MANUALS.values():
            prefix = f'{manual.output}/html/en/'
            proof = json.loads(archive.read(prefix + 'build-manifest.json'))
            pages = proof.get('pages', [])
            if (proof.get('complete') is not True or proof.get('manual') != manual.key
                    or proof.get('language') != 'en' or not pages
                    or any(not isinstance(page, str) or Path(page).name != page for page in pages)):
                raise RuntimeError(f'Invalid English edition in archive: {manual.key}')
            for name in [*pages, 'index.html', 'full-guide.pdf']:
                if prefix + name not in names:
                    raise RuntimeError(f'Missing manual file in archive: {prefix + name}')
        corrupt = archive.testzip()
        if corrupt:
            raise RuntimeError(f'Corrupt archive member: {corrupt}')


def package_site(build_root, state_dir):
    """Publish only a complete site; retain the prior site and ZIP on failure."""
    if {entry['key'] for entry in catalog_entries(build_root)} != set(MANUALS):
        raise RuntimeError('All five English manuals must be complete before packaging.')
    state_dir.mkdir(parents=True, exist_ok=True)
    destination = state_dir / 'online-docs'
    archive_path = state_dir / 'online-docs.zip'
    if destination.exists():
        registry = destination / 'manuals.json'
        if not registry.is_file() or json.loads(registry.read_text()).get('kind') != 'fds-manual-catalog':
            raise RuntimeError(f'Refusing to replace an unrelated directory: {destination}')
    with tempfile.TemporaryDirectory(prefix='.online-docs-', dir=state_dir) as temporary:
        staging = Path(temporary)
        site = staging / 'site'
        for manual in MANUALS.values():
            source = build_root / manual.output / 'html'
            target = site / manual.output / 'html'
            shutil.copytree(source / 'en', target / 'en')
            for name in ('index.html', 'languages.json'):
                if (source / name).is_file():
                    shutil.copy2(source / name, target / name)
        refresh_catalog(site)
        for path in site.rglob('*.svg'):
            compact_svg(path)
        size = sum(path.stat().st_size for path in site.rglob('*') if path.is_file())
        if size > MAX_SITE_BYTES:
            raise RuntimeError(f'Online site exceeds the GitHub Pages size limit: {size} bytes')
        candidate = staging / 'online-docs.zip'
        with ZipFile(candidate, 'w', compression=ZIP_DEFLATED) as archive:
            for path in sorted(site.rglob('*')):
                if path.is_file():
                    archive.write(path, path.relative_to(site))
        check_archive(candidate)
        previous = staging / 'previous'
        if destination.exists():
            destination.rename(previous)
        try:
            site.rename(destination)
            candidate.replace(archive_path)
        except Exception:
            if destination.exists():
                destination.rename(site)
            if previous.exists():
                previous.rename(destination)
            raise
    print(f'Online manuals: {destination}', flush=True)
    print(f'Online manuals archive: {archive_path}', flush=True)
    return archive_path


def build(state_dir, reuse_conversion=False):
    check_inputs()
    for manual in MANUALS.values():
        command = [sys.executable, PREVIEW / 'build_preview.py', '--full',
                   '--manual', manual.key, '--language', 'en']
        if reuse_conversion:
            command.append('--reuse-conversion')
        run(*command)
        run(sys.executable, PREVIEW / 'audit_accessibility.py',
            '--site', DOCS / 'build' / manual.output / 'html' / 'en',
            '--report', DOCS / 'build' / 'accessibility' / f'{manual.key}.json')
    return package_site(DOCS / 'build', state_dir)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--check', action='store_true', help='Check all manual inputs without building')
    parser.add_argument('--state-dir', type=Path,
                        default=Path(os.environ.get('FDS_CI_STATE_DIR', Path.home() / '.firebot')),
                        help='Parent of online-docs/ and online-docs.zip (default: ~/.firebot)')
    parser.add_argument('--reuse-conversion', action='store_true', help='Restyle unchanged conversions when building')
    args = parser.parse_args()
    if args.reuse_conversion and args.check:
        parser.error('--reuse-conversion cannot be combined with --check')
    try:
        if args.check:
            check_inputs()
        else:
            build(args.state_dir.resolve(), args.reuse_conversion)
    except (OSError, ValueError, KeyError, BadZipFile, RuntimeError, subprocess.CalledProcessError) as error:
        print(f'Online manuals failed: {error}', file=sys.stderr)
        return 1
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
