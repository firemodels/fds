"""Offline regression tests; no real malware/EICAR files or network requests."""

import copy
import hashlib
import io
import json
import os
from pathlib import Path
import subprocess
import sys
import tarfile
import tempfile
import unittest
from unittest.mock import patch
import urllib.error

import pr_security as security


HEAD = "a" * 40
BASE = "b" * 40
MERGE = "c" * 40
ROOT = Path(__file__).resolve().parents[2]


def pull_request():
    return {"state": "open", "head": {"sha": HEAD, "repo": {"full_name": "outsider/fds", "private": False}},
            "base": {"sha": BASE}, "user": {"login": "author", "type": "User"},
            "merge_commit_sha": MERGE, "mergeable": True, "changed_files": 1}


class IdentityTests(unittest.TestCase):
    def test_matching_id_retains_trust_after_rename_but_reused_username_does_not(self):
        with patch.object(security, "api") as api:
            for login, account_id, expected in (("member", 123, True), ("renamed", 123, True), ("member", 456, False)):
                user = {"login": login, "id": account_id, "type": "User"}
                self.assertEqual(security.trusted_developer(user, {123}), expected)
            api.assert_not_called()

    def test_bots_and_missing_or_invalid_ids_are_not_trusted(self):
        for account_id in (None, "123", True, 456):
            self.assertFalse(security.trusted_developer({"id": account_id, "type": "User"}, {123}))
        self.assertFalse(security.trusted_developer({"id": 123, "type": "Bot"}, {123}))

    def test_null_ids_are_excluded_and_invalid_configuration_fails(self):
        with tempfile.TemporaryDirectory() as name:
            path = Path(name) / "trusted-developers.json"
            with patch.object(security, "TRUSTED_DEVELOPERS", path):
                path.write_text(json.dumps({"developers": [{"id": 123}, {"id": None}]}))
                self.assertEqual(security.load_developers(), {123})
                for account_id in (True, "123", 0, -1):
                    path.write_text(json.dumps({"developers": [{"id": account_id}]}))
                    with self.assertRaises(ValueError):
                        security.load_developers()

    def test_policy_is_loaded_beside_trusted_helper_not_from_working_directory(self):
        self.assertEqual(security.TRUSTED_DEVELOPERS, Path(security.__file__).with_name("trusted-developers.json"))
        with tempfile.TemporaryDirectory() as name:
            original = Path.cwd()
            expected = security.load_developers()
            try:
                os.chdir(name)
                Path("trusted-developers.json").write_text('{"developers": [{"login": "attacker", "id": 999}]}')
                self.assertEqual(security.load_developers(), expected)
            finally:
                os.chdir(original)


class AuthorTests(unittest.TestCase):
    def prepare(self, trusted=False, policy_error=False):
        pull = pull_request()
        pull["user"]["id"] = 123 if trusted else 456
        with patch.object(security, "event_pull", return_value=("developer/fds", 7, HEAD, pull)), \
                patch.object(security, "load_developers", side_effect=ValueError("invalid policy") if policy_error else None,
                             return_value={123}), \
                patch.object(security, "api", return_value=pull), \
                patch.object(security, "status") as status, patch.object(security, "outputs") as output:
            if trusted and not policy_error:
                security.prepare()
            else:
                with self.assertRaises((RuntimeError, ValueError)):
                    security.prepare()
            return status.call_args_list, output

    def test_listed_author_gets_early_merge_permission_without_scan(self):
        calls, output = self.prepare(trusted=True)
        self.assertEqual([(c.args[2], c.args[3]) for c in calls],
                         [(security.ADMISSION, "pending"), (security.ADMISSION, "success")])
        output.assert_called_once_with({"trusted": "true"})

    def test_unlisted_author_fails_author_check_but_merge_waits_for_scan(self):
        calls, output = self.prepare()
        self.assertTrue(all(c.args[2:4] == (security.ADMISSION, "pending") for c in calls))
        output.assert_called_once_with({"trusted": "false"})

    def test_policy_error_denies_merge_and_does_not_publish_scan_result(self):
        calls, output = self.prepare(policy_error=True)
        self.assertEqual(calls[-1].args[2:4], (security.ADMISSION, "failure"))
        self.assertTrue(all(c.args[2] != security.SCAN for c in calls))
        output.assert_not_called()


class PreparationTests(unittest.TestCase):
    def prepare(self, pull=None, event_sha=HEAD, parents=None, later_pull=None):
        pull = pull or pull_request()
        sequence = [pull, later_pull] if later_pull is not None else [pull]
        event = {"number": 7, "pull_request": {"head": {"sha": event_sha}}}

        def api(path, **kwargs):
            if path.endswith("/git/commits/" + MERGE):
                return {"parents": [{"sha": sha} for sha in (parents if parents is not None else [BASE, HEAD])]}
            return copy.deepcopy(sequence.pop(0) if len(sequence) > 1 else sequence[0])

        with tempfile.TemporaryDirectory() as folder:
            event_path = Path(folder) / "event.json"
            event_path.write_text(json.dumps(event))
            with patch.dict(os.environ, {"GITHUB_EVENT_PATH": str(event_path), "GITHUB_REPOSITORY": "developer/fds"}), \
                    patch.object(security, "api", side_effect=api), \
                    patch.object(security, "status") as status, \
                    patch.object(security, "load_developers", side_effect=AssertionError("Scan must not read trust policy")), \
                    patch.object(security, "outputs") as output, patch.object(security.time, "sleep"):
                security.prepare_scan()
                status.assert_not_called()
                return output.call_args.args[0]

    def test_scans_every_author_without_reading_trust_policy(self):
        for account_id in (123, 456):
            pull = pull_request()
            pull["user"]["id"] = account_id
            with self.subTest(account_id=account_id):
                result = self.prepare(pull)
                self.assertEqual(result["head_sha"], HEAD)
                self.assertEqual(result["merge_sha"], MERGE)

    def test_stale_event_does_not_admit_a_new_revision(self):
        with self.assertRaisesRegex(ValueError, "stale"):
            self.prepare(event_sha="d" * 40)

    def test_merged_pr_still_prepares_scan(self):
        pull = pull_request()
        pull.update(state="closed", merged=True)
        for parents in ([BASE, HEAD], [BASE]):
            with self.subTest(parents=parents):
                result = self.prepare(pull=pull, parents=parents)
                self.assertEqual(result["head_sha"], HEAD)
                self.assertEqual(result["merge_sha"], MERGE)

    def test_merge_during_preparation_keeps_scanning(self):
        initial = pull_request()
        initial["merge_commit_sha"] = None
        merged = pull_request()
        merged.update(state="closed", merged=True)
        merged["base"]["sha"] = MERGE
        result = self.prepare(pull=initial, later_pull=merged, parents=[BASE])
        self.assertEqual(result["merge_sha"], MERGE)

    def test_open_pr_still_requires_matching_merge_parents(self):
        self.assertEqual(self.prepare(parents=[BASE])["merge_sha"], "")

    def test_merged_pr_with_deleted_source_fork_uses_receiving_repository(self):
        pull = pull_request()
        pull.update(state="closed", merged=True)
        pull["head"]["repo"] = None
        self.assertEqual(self.prepare(pull=pull)["head_repo"], "developer/fds")

    def test_conflict_still_permits_head_scan_but_no_build_snapshot(self):
        pull = pull_request()
        pull.update(merge_commit_sha=None, mergeable=False)
        self.assertEqual(self.prepare(pull)["merge_sha"], "")

    def test_path_filters_include_python_and_renames_and_fail_open_to_more_tests(self):
        self.assertEqual(security.build_selection([{"filename": "Manuals/a.tex"}], True), (False, False))
        self.assertEqual(security.build_selection([{"filename": "Utilities/Python/setup.py"}], True), (True, True))
        self.assertEqual(security.build_selection([{"filename": "CMakeLists.txt"}], True), (False, True))
        self.assertEqual(security.build_selection([{"filename": "old.txt", "previous_filename": "Build/makefile"}], True), (True, True))
        self.assertEqual(security.build_selection([], False), (True, True))


class AdmissionTests(unittest.TestCase):
    def finish(self, trusted=False, outcome="success", current=None, merge=MERGE):
        environment = {"GITHUB_REPOSITORY": "developer/fds", "HEAD_SHA": HEAD, "BASE_SHA": BASE,
                       "PR_NUMBER": "7", "MERGE_SHA": merge, "TRUSTED": str(trusted).lower(),
                       "SCAN_RESULT": outcome}
        with patch.dict(os.environ, environment), patch.object(security, "api", return_value=current or pull_request()), \
                patch.object(security, "status") as status:
            try:
                security.finish()
                passed = True
            except RuntimeError:
                passed = False
            return passed, status.call_args_list

    def test_outsiders_require_successful_scan_on_head_and_exact_merge(self):
        passed, calls = self.finish()
        self.assertTrue(passed)
        self.assertEqual([(call.args[1], call.args[2], call.args[3]) for call in calls],
                         [(HEAD, security.SCAN, "success"), (MERGE, security.ADMISSION, "success"),
                          (HEAD, security.ADMISSION, "success")])
        for result in ("failure", "cancelled", "skipped", "", "in_progress"):
            passed, calls = self.finish(outcome=result)
            self.assertFalse(passed)
            self.assertTrue(all(call.args[3] == "failure" for call in calls))

    def test_developer_scan_never_changes_early_admission(self):
        for result in ("success", "failure", "cancelled", "skipped"):
            passed, calls = self.finish(trusted=True, outcome=result)
            self.assertEqual(passed, result == "success")
            self.assertEqual(len(calls), 1)
            self.assertEqual(calls[0].args[2], security.SCAN)

    def test_missing_scan_metadata_never_grants_merge_permission(self):
        for result in ("success", "failure", "cancelled", "skipped"):
            with self.subTest(result=result):
                passed, calls = self.finish(outcome=result, merge="")
                self.assertFalse(passed)
                self.assertEqual([(c.args[1], c.args[2], c.args[3]) for c in calls],
                                 [(HEAD, security.SCAN, "failure"), (HEAD, security.ADMISSION, "failure")])

    def test_failed_scan_writes_summary_even_if_publishing_status_fails(self):
        with tempfile.TemporaryDirectory() as name:
            summary = Path(name) / "summary.md"
            environment = {"GITHUB_REPOSITORY": "developer/fds", "HEAD_SHA": HEAD,
                           "MERGE_SHA": "", "SCAN_RESULT": "failure", "GITHUB_STEP_SUMMARY": str(summary)}
            with patch.dict(os.environ, environment), \
                    patch.object(security, "status", side_effect=RuntimeError("API unavailable")):
                with self.assertRaisesRegex(RuntimeError, "API unavailable"):
                    security.finish()
            self.assertIn("Virus scan: failure", summary.read_text())

    def test_scan_finishes_and_publishes_external_admission_after_merge(self):
        current = pull_request()
        current.update(state="closed", merged=True)
        current["base"]["sha"] = "d" * 40
        for trusted in (True, False):
            passed, calls = self.finish(trusted=trusted, current=current)
            self.assertTrue(passed)
            expected = [security.SCAN] + ([] if trusted else [security.ADMISSION, security.ADMISSION])
            self.assertEqual([call.args[2] for call in calls], expected)
            self.assertTrue(all(call.args[3] == "success" for call in calls))

    def test_stale_scan_does_not_admit_changed_head_base_or_closed_pr(self):
        for field in ("head", "base", "state"):
            current = pull_request()
            if field == "state":
                current[field] = "closed"
            else:
                current[field]["sha"] = "e" * 40
            passed, calls = self.finish(current=current)
            self.assertFalse(passed)
            self.assertEqual([call.args[2] for call in calls], [security.SCAN])


class BuildSelectionTests(unittest.TestCase):
    def select(self, current=None, trusted=False):
        current = copy.deepcopy(current or pull_request())
        current["user"]["id"] = 123 if trusted else 456
        event = {"number": 7, "pull_request": {"head": {"sha": HEAD}, "base": {"sha": BASE}}}

        def api(path):
            if "/files?" in path:
                return [{"filename": "Source/main.f90"}]
            if path == "/repos/developer/fds/pulls/7":
                return current
            raise AssertionError("Build selection must not query security results: " + path)

        with tempfile.TemporaryDirectory() as folder:
            event_path = Path(folder) / "event.json"
            event_path.write_text(json.dumps(event))
            with patch.dict(os.environ, {"GITHUB_EVENT_PATH": str(event_path), "GITHUB_REPOSITORY": "developer/fds",
                                         "GITHUB_SHA": MERGE}), \
                    patch.object(security, "api", side_effect=api), \
                    patch.object(security, "outputs") as output, patch.object(security.time, "sleep") as sleep, \
                    patch.object(security, "load_developers", side_effect=AssertionError("Builds must not check trust")):
                security.select_builds()
                sleep.assert_not_called()
                output.assert_called_once_with({"conventional": "true", "cmake": "true"})

    def test_all_authors_start_builds_without_security_results_before_and_after_merge(self):
        for trusted in (True, False):
            for merged in (False, True):
                current = pull_request()
                if merged:
                    current.update(state="closed", merged=True)
                    current["base"]["sha"] = "d" * 40
                with self.subTest(trusted=trusted, merged=merged):
                    self.select(current=current, trusted=trusted)

    def test_changed_or_closed_pr_never_starts_stale_tests(self):
        for field in ("head", "base", "state"):
            current = pull_request()
            if field == "state":
                current[field] = "closed"
            else:
                current[field]["sha"] = "d" * 40
            with self.subTest(field=field), self.assertRaisesRegex((ValueError, RuntimeError), "stale"):
                self.select(current=current)


class ArchiveTests(unittest.TestCase):
    def archive(self, folder, files):
        path = folder / "snapshot.tar.gz"
        with tarfile.open(path, "w:gz") as archive:
            for name, content, kind in files:
                info = tarfile.TarInfo(name)
                info.type = kind
                if kind == tarfile.REGTYPE:
                    info.size = len(content)
                    info.mode = 0o777
                    archive.addfile(info, io.BytesIO(content))
                else:
                    info.linkname = "/etc/passwd"
                    archive.addfile(info)
        return path

    def extract(self, files):
        with tempfile.TemporaryDirectory() as name:
            folder = Path(name)
            destination = folder / "source"
            destination.mkdir()
            count = security.extract_snapshot(self.archive(folder, files), destination)
            return count, {str(p.relative_to(destination)): p.read_bytes() for p in destination.rglob("*") if p.is_file()}

    def test_all_extensions_and_hidden_files_are_preserved_without_execution(self):
        files = [("root/.github/workflows/evil.yml", b"test", tarfile.REGTYPE),
                 ("root/run.sh", b"this must never execute", tarfile.REGTYPE),
                 ("root/Manuals/test.pdf", b"pdf test", tarfile.REGTYPE)]
        count, extracted = self.extract(files)
        self.assertEqual(count, 3)
        self.assertEqual(extracted["run.sh"], b"this must never execute")

    def test_unsafe_paths_and_duplicate_entries_fail_closed(self):
        for path in ("../escape", "/root/absolute", "root/../escape", "root/a\n::error::oops", "root/a\\b"):
            with self.subTest(path=path), self.assertRaises(ValueError):
                self.extract([(path, b"data", tarfile.REGTYPE)])
        with self.assertRaisesRegex(ValueError, "Duplicate"):
            self.extract([("root/same", b"1", tarfile.REGTYPE)] * 2)

    def test_links_devices_submodules_and_lfs_do_not_get_a_clean_result(self):
        for kind in (tarfile.SYMTYPE, tarfile.LNKTYPE, tarfile.CHRTYPE, tarfile.FIFOTYPE):
            with self.subTest(kind=kind), self.assertRaises(ValueError):
                self.extract([("root/link", b"", kind)])
        for name, content in (("root/.gitmodules", b"[submodule]"), ("root/large.bin", security.LFS_POINTER + b"\n")):
            with self.subTest(name=name), self.assertRaises(ValueError):
                self.extract([(name, content, tarfile.REGTYPE)])

    def test_oversized_snapshot_fails_instead_of_skipping(self):
        files = [("root/a", b"12345", tarfile.REGTYPE)]
        for limit in ("MAX_FILE", "MAX_TOTAL", "MAX_FILES"):
            with self.subTest(limit=limit), patch.object(security, limit, 0), self.assertRaises(ValueError):
                self.extract(files)

    def test_empty_snapshot_fails_closed(self):
        with self.assertRaisesRegex(ValueError, "Empty"):
            self.extract([])


class ScannerTests(unittest.TestCase):
    def test_only_successful_complete_scans_pass(self):
        cases = [(0, "Scanned files: 1\n", True), (1, "Scanned files: 1\n", False),
                 (2, "Scanned files: 1\n", False), (0, "WARNING: skipped\nScanned files: 1\n", False),
                 (0, "Scanned files: 0\n", False), (0, "", False)]
        with tempfile.TemporaryDirectory() as name:
            path = Path(name)
            (path / "source.f90").write_text("program test\nend program\n")
            for code, output, expected in cases:
                with self.subTest(code=code, output=output), patch.object(security.subprocess, "run", return_value=subprocess.CompletedProcess([], code, output)):
                    if expected:
                        security.clamav(path)
                    else:
                        with self.assertRaises(RuntimeError):
                            security.clamav(path)

    def test_timeout_does_not_pass(self):
        with tempfile.TemporaryDirectory() as name, patch.object(security.subprocess, "run", side_effect=subprocess.TimeoutExpired("clamscan", 1200)):
            with self.assertRaises(subprocess.TimeoutExpired):
                security.clamav(Path(name))

    def test_repository_and_sha_are_validated_before_download(self):
        with patch.object(security.urllib.request, "urlopen") as request:
            for repo, sha in (("../bad", HEAD), ("dev/fds", "master"), ("dev/fds", HEAD + "\n")):
                with self.subTest(repo=repo, sha=sha), self.assertRaises(ValueError):
                    security.download(repo, sha, Path("unused"))
            request.assert_not_called()


class ManifestTests(unittest.TestCase):
    def entry(self, name="source.f90", content=b"source"):
        digest = hashlib.sha1(f"blob {len(content)}\0".encode() + content).hexdigest()
        return {"path": name, "type": "blob", "mode": "100644", "size": len(content), "sha": digest}

    def manifest(self, entries, truncated=False):
        with patch.object(security, "api", side_effect=[
            {"tree": {"sha": BASE}}, {"sha": BASE, "truncated": truncated, "tree": entries},
        ]):
            return security.snapshot_manifest("developer/fds", HEAD)

    def test_git_tree_rejects_truncation_and_hidden_gitlinks(self):
        with self.assertRaises(ValueError):
            self.manifest([self.entry()], truncated=True)
        for kind, mode in (("commit", "160000"), ("blob", "120000")):
            entry = self.entry()
            entry.update(type=kind, mode=mode)
            with self.subTest(mode=mode), self.assertRaises(ValueError):
                self.manifest([entry])

    def test_archive_must_match_every_git_blob(self):
        manifest = self.manifest([self.entry()])
        with tempfile.TemporaryDirectory() as name:
            destination = Path(name)
            path = destination / "source.f90"
            path.write_bytes(b"source")
            security.verify_snapshot(destination, manifest)
            path.write_bytes(b"change")
            with self.assertRaisesRegex(ValueError, "differs"):
                security.verify_snapshot(destination, manifest)
            path.unlink()
            with self.assertRaisesRegex(ValueError, "omits"):
                security.verify_snapshot(destination, manifest)
            path.write_bytes(b"source")
            (destination / "extra").write_bytes(b"extra")
            with self.assertRaisesRegex(ValueError, "adds"):
                security.verify_snapshot(destination, manifest)


class WorkflowTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        # Ruby/Psych is available on GitHub's standard Ubuntu runner and macOS.
        # Parsing, rather than text matching alone, also catches indentation bugs.
        script = ('require "yaml"; require "json"; '
                  'puts JSON.generate(Dir[ARGV[0]].to_h {|f| [File.basename(f), YAML.safe_load(File.read(f))]})')
        result = subprocess.run(["ruby", "-e", script, str(ROOT / ".github/workflows/*.yml")],
                                check=True, capture_output=True, text=True)
        cls.workflows = json.loads(result.stdout)

    def test_builds_use_pull_request_and_security_never_calls_builds(self):
        builds = self.workflows["pr-builds.yml"]
        self.assertNotIn("run_builds", json.dumps(builds))
        self.assertNotIn("merged", json.dumps(builds))
        gate = self.workflows["pr-security.yml"]
        self.assertIn("pull_request", builds.get("on", builds.get("true")))
        self.assertIn("pull_request_target", gate.get("on", gate.get("true")))
        self.assertEqual(set(gate["jobs"]), {"author", "scan", "result"})
        for job in gate["jobs"].values():
            self.assertNotIn("uses", job)
        self.assertNotIn("virus-scan.yml", self.workflows)

    def test_security_uses_trusted_code(self):
        gate = self.workflows["pr-security.yml"]
        for job in gate["jobs"].values():
            for step in job["steps"]:
                if step.get("uses", "").startswith("actions/checkout@"):
                    self.assertEqual(step["with"]["ref"], "${{ github.workflow_sha }}")
                    self.assertIs(step["with"]["persist-credentials"], False)
                    self.assertIs(step["with"]["allow-unsafe-pr-checkout"], True)
                    self.assertNotIn("allow-unsafe-checkout", step["with"])

    def test_build_selector_matches_pr_workflow_revision_and_command(self):
        workflow = self.workflows["pr-builds.yml"]
        job = workflow["jobs"]["selection"]
        steps = job["steps"]
        # A PR can introduce a command absent from its base branch's helper.
        self.assertEqual(steps[0]["with"]["ref"], "${{ github.sha }}")
        self.assertIs(steps[0]["with"]["persist-credentials"], False)
        self.assertEqual(job.get("permissions", workflow["permissions"]),
                         {"contents": "read", "pull-requests": "read"})
        command = steps[1]["run"].split()
        self.assertEqual(command[:2], ["python3", ".github/security/pr_security.py"])
        with patch.object(sys, "argv", command[1:]), patch.object(security, "select_builds") as select:
            security.main()
        select.assert_called_once_with()

    def test_every_build_depends_only_on_selection_and_uses_exact_event_merge(self):
        jobs = self.workflows["pr-builds.yml"]["jobs"]
        self.assertNotIn("needs", jobs["selection"])
        self.assertNotIn("if", jobs["selection"])
        for name in ("linux", "macos", "windows", "line-endings"):
            with self.subTest(job=name):
                self.assertEqual(jobs[name]["needs"], "selection")
                self.assertNotIn("always()", jobs[name].get("if", ""))
                self.assertEqual(jobs[name]["with"]["ref"], "${{ github.sha }}")
                self.assertEqual(jobs[name]["permissions"], {"contents": "read"})
                self.assertNotIn("secrets", jobs[name])

    def test_only_author_and_report_jobs_have_write_permissions(self):
        for name, workflow in self.workflows.items():
            for job_name, job in workflow["jobs"].items():
                permissions = job.get("permissions", workflow.get("permissions", {}))
                writes = [key for key, value in permissions.items() if value == "write"]
                if name == "pr-security.yml" and job_name in ("author", "result"):
                    self.assertEqual(writes, ["statuses"])
                else:
                    self.assertEqual(writes, [])
                if name != "pr-security.yml":
                    for step in job.get("steps", []):
                        self.assertNotIn("allow-unsafe-pr-checkout", step.get("with", {}))

    def test_developer_admission_does_not_depend_on_scan_and_failures_are_reported(self):
        jobs = self.workflows["pr-security.yml"]["jobs"]
        self.assertNotIn("needs", jobs["author"])
        self.assertNotIn("needs", jobs["scan"])
        self.assertNotIn("if", jobs["scan"])
        self.assertEqual(jobs["scan"]["permissions"], {"contents": "read", "pull-requests": "read"})
        self.assertIn("sudo freshclam", jobs["scan"]["steps"][2]["run"])
        self.assertEqual(jobs["result"]["needs"], ["author", "scan"])
        self.assertEqual(jobs["result"]["if"], "always()")
        self.assertEqual(jobs["result"]["steps"][-1]["env"]["SCAN_RESULT"], "${{ needs.scan.result }}")
        self.assertEqual(jobs["result"]["steps"][-1]["env"]["HEAD_SHA"],
                         "${{ github.event.pull_request.head.sha }}")
        self.assertNotIn("needs.author", json.dumps(jobs["scan"]))
        self.assertIn("pr_security.py prepare-scan", jobs["scan"]["steps"][1]["run"])

    def test_build_summary_fails_for_failed_blocked_or_cancelled_required_jobs(self):
        job = self.workflows["pr-builds.yml"]["jobs"]["result"]
        self.assertEqual(job["name"], "FDS / PR builds")
        self.assertEqual(job["if"], "always()")
        script = job["steps"][0]["run"].split("\n", 1)[1].rsplit("PYTHON", 1)[0]
        results = {name: {"result": "success"} for name in job["needs"]}
        results["selection"]["outputs"] = {"conventional": "true"}

        def run(value):
            return subprocess.run([sys.executable, "-c", script],
                                  env={**os.environ, "RESULTS": json.dumps(value)}, capture_output=True).returncode

        self.assertEqual(run(results), 0)
        for name in results:
            for state in ("failure", "cancelled", "skipped"):
                changed = copy.deepcopy(results)
                changed[name]["result"] = state
                with self.subTest(job=name, state=state):
                    self.assertNotEqual(run(changed), 0)
        results["selection"]["outputs"] = {"conventional": "false"}
        for name in ("linux", "macos", "windows"):
            results[name]["result"] = "skipped"
        self.assertEqual(run(results), 0)


if __name__ == "__main__":
    unittest.main()
