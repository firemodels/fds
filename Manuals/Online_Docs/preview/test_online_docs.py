"""Online manual orchestration tests without TeX conversion or network access."""
import json
from decimal import Decimal
from pathlib import Path
import re
import subprocess
import tempfile
import unittest
from unittest.mock import patch
from zipfile import ZipFile
from lxml import etree

import build_online_docs as docs


class OnlineDocsTests(unittest.TestCase):
    def test_svg_compaction_preserves_path_tokens_and_text(self):
        data = 'M 0.5 -0.25 C 1.125 -2.5 3e-5 4.25 0.1 2 A 1 2 0 0 1 3 4 Z'
        with tempfile.TemporaryDirectory() as temp:
            path = Path(temp) / 'figure.svg'
            path.write_text(f'<svg xmlns="http://www.w3.org/2000/svg"><path d="{data}"/>'
                            '<text> a <tspan> b </tspan> c </text></svg>')
            docs.compact_svg(path)
            tree = etree.parse(str(path))
            compact = tree.find('{*}path').get('d')
            def tokens(value):
                items = re.findall(r'[-+]?(?:\d*\.\d+|\d+)(?:[eE][-+]?\d+)?|[A-Za-z]', value)
                return [item if item.isalpha() else Decimal(item) for item in items]
            self.assertEqual(tokens(data), tokens(compact))
            self.assertEqual(''.join(tree.find('{*}text').itertext()), ' a  b  c ')
            self.assertLess(len(compact), len(data))

    def make_editions(self, root):
        for manual in docs.MANUALS.values():
            folder = root / manual.output / 'html' / 'en'
            folder.mkdir(parents=True)
            (folder / 'build-manifest.json').write_text(json.dumps({
                'manual': manual.key, 'language': 'en', 'complete': True,
                'pages': ['chapter.html']}))
            (folder / 'index.html').write_text('English landing page')
            (folder / 'chapter.html').write_text('English chapter')
            (folder / 'full-guide.pdf').write_bytes(b'PDF fixture')
            (folder / 'assets').mkdir()
            (folder / 'assets' / 'figure.svg').write_text('<svg/>')
            # Work files and old language editions must not enter the release.
            (folder.parent / 'es').mkdir()
            (folder.parent / 'es' / 'chapter.html').write_text('Old translation')
            (root / manual.output / 'conversion.log').write_text('TeX diagnostics')

    def test_package_contains_five_english_manuals_and_catalog(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            self.make_editions(root / 'build')
            archive = docs.package_site(root / 'build', root / 'state')
            with ZipFile(archive) as zipped:
                names = zipped.namelist()
                self.assertIn('index.html', names)
                self.assertIn('catalog.js', names)
                self.assertFalse(any('/es/' in name or name.endswith('.log') for name in names))
                self.assertEqual(sum(name.endswith('full-guide.pdf') for name in names), 5)
                self.assertEqual(sum(name.endswith('figure.svg') for name in names), 5)
                registry = json.loads(zipped.read('manuals.json'))
                self.assertEqual({entry['key'] for entry in registry['manuals']}, set(docs.MANUALS))

    def test_incomplete_manual_keeps_previous_artifacts(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            self.make_editions(root / 'build')
            archive = docs.package_site(root / 'build', root / 'state')
            previous = archive.read_bytes()
            home = root / 'state' / 'online-docs' / 'index.html'
            previous_home = home.read_bytes()
            (root / 'build' / 'user-guide' / 'html' / 'en' / 'chapter.html').unlink()
            with self.assertRaisesRegex(RuntimeError, 'All five'):
                docs.package_site(root / 'build', root / 'state')
            self.assertEqual(archive.read_bytes(), previous)
            self.assertEqual(home.read_bytes(), previous_home)

    def test_missing_pdf_keeps_previous_artifacts(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            self.make_editions(root / 'build')
            archive = docs.package_site(root / 'build', root / 'state')
            previous = archive.read_bytes()
            (root / 'build' / 'user-guide' / 'html' / 'en' / 'full-guide.pdf').unlink()
            with self.assertRaisesRegex(RuntimeError, 'Missing manual file'):
                docs.package_site(root / 'build', root / 'state')
            self.assertEqual(archive.read_bytes(), previous)
            self.assertTrue((root / 'state/online-docs/user-guide/html/en/full-guide.pdf').is_file())

    def test_failed_archive_replacement_rolls_back_site(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            self.make_editions(root / 'build')
            archive = docs.package_site(root / 'build', root / 'state')
            previous = archive.read_bytes()
            chapter = root / 'state/online-docs/user-guide/html/en/chapter.html'
            (root / 'build/user-guide/html/en/chapter.html').write_text('New chapter')
            replace = Path.replace

            def fail_archive(path, target):
                if Path(target) == archive:
                    raise OSError('Archive replacement failed')
                return replace(path, target)

            with patch.object(Path, 'replace', fail_archive):
                with self.assertRaisesRegex(OSError, 'Archive replacement'):
                    docs.package_site(root / 'build', root / 'state')
            self.assertEqual(chapter.read_text(), 'English chapter')
            self.assertEqual(archive.read_bytes(), previous)

    def test_unrelated_destination_is_preserved(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            self.make_editions(root / 'build')
            site = root / 'state/online-docs'
            site.mkdir(parents=True)
            (site / 'index.html').write_text('Unrelated')
            with self.assertRaisesRegex(RuntimeError, 'unrelated'):
                docs.package_site(root / 'build', root / 'state')
            self.assertEqual((site / 'index.html').read_text(), 'Unrelated')

    def test_oversized_site_keeps_previous_archive(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            self.make_editions(root / 'build')
            archive = docs.package_site(root / 'build', root / 'state')
            previous = archive.read_bytes()
            with patch.object(docs, 'MAX_SITE_BYTES', 1):
                with self.assertRaisesRegex(RuntimeError, 'size limit'):
                    docs.package_site(root / 'build', root / 'state')
            self.assertEqual(archive.read_bytes(), previous)

    def test_all_preflights_run_but_failed_inputs_prevent_build_and_upload(self):
        calls = []

        def fail_check(*arguments):
            calls.append(arguments)
            if '--manual' in arguments and arguments[arguments.index('--manual') + 1] == 'tech':
                raise subprocess.CalledProcessError(1, arguments)

        with patch.object(docs, 'run', side_effect=fail_check), patch.object(docs, 'package_site') as package:
            with self.assertRaisesRegex(RuntimeError, 'tech'):
                docs.build(Path('unused'))
            self.assertEqual(len(calls), 5)
            self.assertTrue(all('--check' in command for command in calls))
            package.assert_not_called()

    def test_audit_failure_prevents_packaging(self):
        def fail_audit(*arguments):
            if str(arguments[1]).endswith('audit_accessibility.py'):
                raise subprocess.CalledProcessError(1, arguments)

        with patch.object(docs, 'check_inputs'), patch.object(docs, 'run', side_effect=fail_audit), \
                patch.object(docs, 'package_site') as package:
            with self.assertRaises(subprocess.CalledProcessError):
                docs.build(Path('unused'))
            package.assert_not_called()

    def test_successful_build_audits_each_manual_without_uploading(self):
        with patch.object(docs, 'check_inputs') as preflight, patch.object(docs, 'run') as run, \
                patch.object(docs, 'package_site') as package:
            docs.build(Path('state'), reuse_conversion=True)
            preflight.assert_called_once()
            commands = [call.args for call in run.call_args_list]
            self.assertEqual(len(commands), 10)
            self.assertEqual(sum('--reuse-conversion' in command for command in commands), 5)
            self.assertFalse(any(command[0] == 'gh' for command in commands))
            package.assert_called_once_with(docs.DOCS / 'build', Path('state'))

    def test_launcher_resolves_paths_from_another_working_directory(self):
        import os
        import sys
        with tempfile.TemporaryDirectory() as temp:
            result = subprocess.run([str(docs.DOCS / 'build.sh'), '--help'], cwd=temp,
                                    env={**os.environ, 'FDS_DOCS_PYTHON': sys.executable},
                                    capture_output=True, text=True)
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertIn('--check', result.stdout)
            self.assertIn('--reuse-conversion', result.stdout)


if __name__ == '__main__':
    unittest.main()
