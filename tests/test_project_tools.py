#!/usr/bin/env python3
"""D12.5 / D12.6: project tools + Examples catalog + restricted key fetch."""

from __future__ import annotations

import io
import json
import os
import tarfile
import tempfile
import unittest
from pathlib import Path

import yaml
from contextlib import redirect_stderr, redirect_stdout
from datetime import datetime, timezone
from unittest import mock

from jarvishep2.client import dispatch_project, main
from jarvishep2.official_project_library import (
    DEFAULT_OFFICIAL_LIBRARY_INDEX_URL,
    OfficialCatalogError,
    OfficialProjectFetchError,
    OfficialProjectFetchReport,
    OfficialProjectNotFoundError,
    _download_archive,
    _normalize_catalog,
    fetch_official_project,
    format_project_list_table,
    get_official_project,
    list_official_projects,
    load_official_project_catalog,
    official_projects_match,
    refresh_official_project_catalog,
)
from jarvishep2.project_crypto import (
    encrypt_file,
    is_openssl_encrypted_file,
    maybe_decrypt_archive,
)
from jarvishep2.project_packager import (
    create_project_package,
    create_project_package_from_manifest,
    create_project_pack_manifest,
)
from jarvishep2.runtime_config import get_archive_backpressure_config
from jarvishep2.project_scaffold import (
    PROJECT_DESCRIPTOR_NAME,
    PROJECT_MARKER_NAME,
    PROJECT_SUBDIRS,
    create_project_scaffold,
)
from jarvishep2.task_config import load_task_yaml


class ProjectScaffoldTests(unittest.TestCase):
    def test_create_scaffold_layout_and_v2_yaml(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = create_project_scaffold("DemoProject", cwd=tmp)
            self.assertTrue(os.path.isdir(root))
            for sub in PROJECT_SUBDIRS:
                self.assertTrue(os.path.isdir(os.path.join(root, sub)))
            self.assertTrue(os.path.isfile(os.path.join(root, PROJECT_MARKER_NAME)))
            self.assertTrue(os.path.isfile(os.path.join(root, PROJECT_DESCRIPTOR_NAME)))
            quick = os.path.join(root, "bin", "quickstart_bridson_operas.yaml")
            self.assertTrue(os.path.isfile(quick))
            for name in (
                "quickstart_random.yaml",
                "quickstart_random_operas.yaml",
                "quickstart_random_calculator.yaml",
            ):
                self.assertTrue(os.path.isfile(os.path.join(root, "bin", name)))
            defaults = os.path.join(root, "deps", "environment_default.yaml")
            self.assertTrue(os.path.isfile(defaults))

            calculator = os.path.join(root, "bin", "quickstart_calculator.yaml")
            with open(calculator, encoding="utf-8") as handle:
                self.assertNotIn("calculators/echo", handle.read())

            config = load_task_yaml(quick)
            self.assertEqual(config["Runtime"]["mode"], "redis")
            self.assertIn("workers", config["Runtime"])
            self.assertEqual(
                get_archive_backpressure_config(config),
                {"enabled": True, "high_water_sec": 10.0, "low_water_sec": 3.0},
            )
            with open(quick, encoding="utf-8") as handle:
                text = handle.read()
            self.assertNotIn("\nRuntime:", text)

    def test_create_refuses_existing_directory(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            create_project_scaffold("Exists", cwd=tmp)
            with self.assertRaises(FileExistsError):
                create_project_scaffold("Exists", cwd=tmp)

    def test_cli_project_create(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            cwd = os.getcwd()
            try:
                os.chdir(tmp)
                code = dispatch_project(["create", "CliDemo"])
            finally:
                os.chdir(cwd)
            self.assertEqual(code, 0)
            self.assertTrue(os.path.isdir(os.path.join(tmp, "CliDemo", "bin")))


class ProjectPackTests(unittest.TestCase):
    def test_archive_names_use_hour_stamp_and_sequence(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = create_project_scaffold("NamedProject", cwd=tmp)
            stamp = datetime.now(timezone.utc).strftime("%m%d%H")

            first = create_project_package(root, profile="share")
            second = create_project_package(root, profile="share")

            self.assertEqual(
                os.path.basename(first.archive_path),
                f"NamedProject_share_{stamp}_01.tar.gz",
            )
            self.assertEqual(
                os.path.basename(second.archive_path),
                f"NamedProject_share_{stamp}_02.tar.gz",
            )

    def test_pack_share_and_manifest(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = create_project_scaffold("PackMe", cwd=tmp)
            report = create_project_package(root, profile="share")
            self.assertTrue(os.path.isfile(report.archive_path))
            self.assertGreater(report.included_files, 0)
            with tarfile.open(report.archive_path, "r:gz") as tar:
                names = tar.getnames()
            self.assertTrue(any(n.endswith("jarvis.project.yaml") for n in names))
            self.assertTrue(any("quickstart_bridson_operas.yaml" in n for n in names))

            man = create_project_pack_manifest(root, profile="repro", manifest_dir=tmp)
            self.assertTrue(os.path.isfile(man.manifest_path))
            self.assertEqual(man.profile, "repro")

    def test_manifest_package_matches_profile_layout_and_checksums(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = create_project_scaffold("SameLayout", cwd=tmp)
            manifest_dir = Path(tmp) / "manifests"
            cwd_dir = Path(tmp) / "elsewhere"
            cwd_dir.mkdir()
            profile = create_project_package(root, profile="share")
            manifest = create_project_pack_manifest(root, profile="share", manifest_dir=str(manifest_dir))
            with mock.patch("os.getcwd", return_value=str(cwd_dir)):
                packed = create_project_package_from_manifest(manifest.manifest_path)
            self.assertEqual(Path(packed.archive_path).parent, manifest_dir)
            with tarfile.open(profile.archive_path) as first, tarfile.open(packed.archive_path) as second:
                self.assertEqual(set(first.getnames()), set(second.getnames()))
                checksums = "SameLayout/.jarvis-pack/checksums.sha256"
                self.assertEqual(first.extractfile(checksums).read(), second.extractfile(checksums).read())
                metadata = json.load(second.extractfile("SameLayout/.jarvis-pack/manifest.json"))
                self.assertEqual(metadata["included_files"], packed.included_files)
                self.assertEqual(metadata["payload_bytes"], packed.total_bytes)
                self.assertEqual(metadata["profile"], "share")

    def test_manifest_excludes_distinguish_files_and_directories(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = create_project_scaffold("Excludes", cwd=tmp)
            with open(os.path.join(root, "jarvis.project.yaml"), "a") as handle:
                handle.write("\npack:\n  exclude:\n    - bin/quickstart_random.yaml\n    - data/\n")
            report = create_project_pack_manifest(root, profile="share", manifest_dir=tmp)
            payload = yaml.safe_load(Path(report.manifest_path).read_text())
            self.assertIn("bin/quickstart_random.yaml", payload["exclude"])
            self.assertNotIn("bin/quickstart_random.yaml/", payload["exclude"])
            self.assertIn("data/", payload["exclude"])

    def test_runtime_directories_excluded_from_share_and_repro(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = create_project_scaffold("RuntimeData", cwd=tmp)
            runtime = [
                "outputs/scan/.redis/dump.rdb",
                "outputs/scan/.jarvis2/state.json",
                "deps/build/Example/lib/libexample.a",
                "deps/build/logs/library-Example.log",
            ]
            kept = ["outputs/scan/DATABASE/samples.csv", "deps/src/example.tar.gz"]
            for rel in runtime + kept:
                path = Path(root) / rel
                path.parent.mkdir(parents=True, exist_ok=True)
                path.write_text("data")
            for mode in ("share", "repro", "full"):
                with self.subTest(mode=mode):
                    direct = create_project_package(root, profile=mode)
                    manifest = create_project_pack_manifest(root, profile=mode, manifest_dir=tmp)
                    # Directory includes must enforce the runtime exclusions too.
                    payload = yaml.safe_load(Path(manifest.manifest_path).read_text())
                    payload["include"] = ["bin/", "deps/", "outputs/"]
                    payload["exclude"] = []
                    Path(manifest.manifest_path).write_text(yaml.safe_dump(payload))
                    manual = create_project_package_from_manifest(manifest.manifest_path)
                    for report in (direct, manual):
                        with tarfile.open(report.archive_path) as archive:
                            names = set(archive.getnames())
                        for rel in kept:
                            self.assertIn("RuntimeData/" + rel, names)
                        for rel in runtime:
                            self.assertEqual("RuntimeData/" + rel in names, mode == "full")

    def test_share_pack_includes_deps_unless_project_excludes_them(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = create_project_scaffold("DependencyPack", cwd=tmp)
            included = os.path.join(root, "deps", "runtime", "source.txt")
            excluded = os.path.join(root, "deps", "private", "weights.bin")
            calculator = os.path.join(root, "calculators", "cached", "main")
            log = os.path.join(root, "logs", "run.log")
            for path, content in (
                (included, "required dependency"),
                (excluded, "private dependency"),
                (calculator, "local build"),
                (log, "local log"),
            ):
                os.makedirs(os.path.dirname(path), exist_ok=True)
                with open(path, "w", encoding="utf-8") as handle:
                    handle.write(content)
            with open(os.path.join(root, "jarvis.project.yaml"), "a", encoding="utf-8") as handle:
                handle.write("\npack:\n  exclude:\n    - deps/private/\n")

            report = create_project_package(root, profile="share")
            with tarfile.open(report.archive_path, "r:gz") as tar:
                names = tar.getnames()

            self.assertIn("DependencyPack/deps/runtime/source.txt", names)
            self.assertNotIn("DependencyPack/deps/private/weights.bin", names)
            self.assertNotIn("DependencyPack/calculators/cached/main", names)
            self.assertNotIn("DependencyPack/logs/run.log", names)

    def test_project_pack_excludes_are_local_and_apply_to_all_profiles(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = create_project_scaffold("ExcludePrivate", cwd=tmp)
            private_dir = os.path.join(root, "deps", "private")
            os.makedirs(private_dir, exist_ok=True)
            with open(os.path.join(private_dir, "weights.bin"), "wb") as handle:
                handle.write(b"private weights")
            with open(os.path.join(root, "jarvis.project.yaml"), "a", encoding="utf-8") as handle:
                handle.write("\npack:\n  exclude:\n    - deps/private/\n")

            for profile in ("share", "repro", "full"):
                report = create_project_package(root, profile=profile)
                with tarfile.open(report.archive_path, "r:gz") as tar:
                    names = tar.getnames()
                self.assertFalse(
                    any("deps/private/" in name for name in names),
                    f"deps/private was included in {profile} package",
                )

            other_root = create_project_scaffold("KeepPrivate", cwd=tmp)
            other_private = os.path.join(other_root, "deps", "private", "weights.bin")
            os.makedirs(os.path.dirname(other_private), exist_ok=True)
            with open(other_private, "wb") as handle:
                handle.write(b"keep this in an unrelated project")
            report = create_project_package(other_root, profile="full")
            with tarfile.open(report.archive_path, "r:gz") as tar:
                self.assertIn("KeepPrivate/deps/private/weights.bin", tar.getnames())

    def test_share_pack_can_allowlist_files_under_an_excluded_directory(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = create_project_scaffold("BinFilter", cwd=tmp)
            for name in (
                "adaptive_alpha.yaml",
                "adaptive_beta.yaml",
                "other.yaml",
            ):
                with open(os.path.join(root, "bin", name), "w", encoding="utf-8") as handle:
                    handle.write("Scan: {}\n")
            with open(os.path.join(root, "jarvis.project.yaml"), "a", encoding="utf-8") as handle:
                handle.write(
                    "\npack:\n"
                    "  share:\n"
                    "    exclude:\n"
                    "      - bin/\n"
                    "    include:\n"
                    "      - bin/adaptive_alpha.yaml\n"
                    "      - bin/adaptive_beta.yaml\n"
                )

            report = create_project_package(root, profile="share")
            with tarfile.open(report.archive_path, "r:gz") as tar:
                names = tar.getnames()

            bin_names = {
                name.split("/", 1)[1]
                for name in names
                if "/bin/" in name
            }
            self.assertEqual(
                bin_names,
                {
                    "bin/adaptive_alpha.yaml",
                    "bin/adaptive_beta.yaml",
                },
            )


class OfficialLibraryTests(unittest.TestCase):
    def test_default_index_points_at_examples_github(self) -> None:
        self.assertIn("Jarvis-Examples", DEFAULT_OFFICIAL_LIBRARY_INDEX_URL)
        self.assertIn("catalog/official_project_library.json", DEFAULT_OFFICIAL_LIBRARY_INDEX_URL)

    def test_packaged_catalog_browse_and_info(self) -> None:
        with mock.patch(
            "jarvishep2.official_project_library._read_catalog_from_url",
            side_effect=OfficialCatalogError("offline"),
        ):
            projects = list_official_projects()
        self.assertTrue(projects)
        names = {p["name"] for p in projects}
        self.assertIn("Eggbox", names)
        egg = next(p for p in projects if p["name"] == "Eggbox")
        self.assertEqual(egg["access"], "public")
        self.assertFalse(egg["requires_key"])

        table = format_project_list_table(projects)
        self.assertIn("Eggbox", table)
        self.assertIn("public", table)
        self.assertIn("no", table)  # Key column

        with mock.patch(
            "jarvishep2.official_project_library._read_catalog_from_url",
            side_effect=OfficialCatalogError("offline"),
        ):
            egg = get_official_project("Eggbox")
        self.assertEqual(egg["name"], "Eggbox")

        with self.assertRaises(OfficialProjectNotFoundError):
            with mock.patch(
                "jarvishep2.official_project_library._read_catalog_from_url",
                side_effect=OfficialCatalogError("offline"),
            ):
                get_official_project("DefinitelyMissingProjectXYZ")

    def test_restricted_entry_normalized(self) -> None:
        payload = {
            "schema_version": 1,
            "projects": [
                {
                    "name": "SecretToy",
                    "access": "restricted",
                    "requires_key": True,
                    "encryption": {
                        "scheme": "openssl-aes-256-cbc",
                        "hint": "ask Alice",
                    },
                    "archive_url": "https://example.test/secret.jenc",
                    "summary": "private",
                },
                {
                    "name": "OpenToy",
                    "access": "public",
                    "archive_url": "https://example.test/open.tar.gz",
                },
            ],
        }
        with mock.patch(
            "jarvishep2.official_project_library._load_catalog_payload",
            return_value=payload,
        ):
            projects = list_official_projects()
        by_name = {p["name"]: p for p in projects}
        self.assertTrue(by_name["SecretToy"]["requires_key"])
        self.assertEqual(by_name["SecretToy"]["access"], "restricted")
        self.assertEqual(by_name["SecretToy"]["encryption_hint"], "ask Alice")
        self.assertFalse(by_name["OpenToy"]["requires_key"])
        table = format_project_list_table(projects)
        self.assertIn("required", table)
        self.assertIn("SecretToy", table)

    def test_schema_version_reject_future_major(self) -> None:
        payload = {
            "schema_version": 99,
            "library_name": "test",
            "projects": [{"name": "X", "entrypoint": "bin/a.yaml"}],
        }
        with mock.patch(
            "jarvishep2.official_project_library._load_catalog_payload",
            return_value=payload,
        ):
            with self.assertRaises(OfficialCatalogError):
                load_official_project_catalog()

    def test_cli_browse_and_removed_list_command(self) -> None:
        with mock.patch(
            "jarvishep2.official_project_library._read_catalog_from_url",
            side_effect=OfficialCatalogError("offline"),
        ):
            self.assertEqual(dispatch_project(["browse"]), 0)
            with redirect_stdout(io.StringIO()), redirect_stderr(io.StringIO()):
                self.assertNotEqual(dispatch_project(["list"]), 0)

    def test_cli_browse_uses_rich_project_panel(self) -> None:
        payload = {
            "schema_version": 1,
            "library_name": "official Jarvis library",
            "projects": [
                {
                    "name": "Eggbox",
                    "category": "sampling",
                    "summary": "public share package",
                    "access": "public",
                    "requires_key": False,
                    "entrypoint": "bin/Example_Bridson_Operas.yaml",
                },
                {
                    "name": "iDM",
                    "category": "dark-matter",
                    "summary": "restricted share package",
                    "access": "restricted",
                    "requires_key": True,
                    "entrypoint": "bin/task.yaml",
                },
            ],
        }
        output = io.StringIO()
        with mock.patch(
            "jarvishep2.official_project_library._load_catalog_payload",
            return_value=payload,
        ), mock.patch(
            "jarvishep2.official_project_library.refresh_official_project_catalog",
            return_value=_normalize_catalog(payload),
        ), redirect_stdout(output):
            self.assertEqual(dispatch_project(["browse"]), 0)

        rendered = output.getvalue()
        self.assertIn("Official library", rendered)
        self.assertIn("NAME", rendered)
        self.assertIn("CATEGORY", rendered)
        self.assertIn("Key: required", rendered)
        self.assertIn("Jarvis project fetch Eggbox", rendered)
        self.assertIn("Jarvis project fetch iDM --key 'YOUR_KEY'", rendered)
        self.assertNotIn("Official library catalog updated", rendered)

    def test_cli_browse_reports_catalog_update_after_refresh(self) -> None:
        shown = {
            "schema_version": 1,
            "library_name": "official Jarvis library",
            "projects": [
                {
                    "name": "Eggbox",
                    "category": "sampling",
                    "summary": "public share package",
                    "access": "public",
                    "archive_url": "https://example.test/Eggbox_old.tar.gz",
                    "entrypoint": "bin/Example_Bridson_Operas.yaml",
                }
            ],
        }
        fresh = {
            "schema_version": 1,
            "library_name": "official Jarvis library",
            "projects": [
                {
                    "name": "Eggbox",
                    "category": "sampling",
                    "summary": "public share package",
                    "access": "public",
                    "archive_url": "https://example.test/Eggbox_new.tar.gz",
                    "entrypoint": "bin/Example_Bridson_Operas.yaml",
                },
                {
                    "name": "GMFit",
                    "category": "dark-matter",
                    "summary": "restricted share package",
                    "access": "restricted",
                    "requires_key": True,
                    "archive_url": "https://example.test/GMFit_new.tar.gz.jenc",
                    "entrypoint": "bin/task.yaml",
                },
            ],
        }
        output = io.StringIO()
        with mock.patch(
            "jarvishep2.official_project_library._load_catalog_payload",
            return_value=shown,
        ), mock.patch(
            "jarvishep2.official_project_library.refresh_official_project_catalog",
            return_value=_normalize_catalog(fresh),
        ) as refresh, redirect_stdout(output):
            self.assertEqual(dispatch_project(["browse"]), 0)

        refresh.assert_called_once()
        rendered = output.getvalue()
        self.assertIn("Official library", rendered)
        self.assertIn("Eggbox", rendered)
        self.assertIn("Official library catalog updated", rendered)

    def test_refresh_official_project_catalog_writes_user_cache(self) -> None:
        payload = {
            "schema_version": 1,
            "library_name": "official Jarvis library",
            "projects": [
                {
                    "name": "GMFit",
                    "archive_url": "https://example.test/GMFit_share_new.tar.gz.jenc",
                }
            ],
        }
        with tempfile.TemporaryDirectory() as tmp:
            cache = os.path.join(tmp, "official_catalog.json")
            with mock.patch(
                "jarvishep2.official_project_library.USER_CATALOG_CACHE_PATH",
                cache,
            ), mock.patch(
                "jarvishep2.official_project_library._read_catalog_from_url",
                return_value=payload,
            ) as reader:
                catalog = refresh_official_project_catalog()
            self.assertTrue(reader.call_args.kwargs.get("cache_bust"))
            self.assertEqual(catalog["projects"][0]["name"], "GMFit")
            with open(cache, encoding="utf-8") as handle:
                stored = json.load(handle)
            self.assertEqual(
                stored["projects"][0]["archive_url"],
                "https://example.test/GMFit_share_new.tar.gz.jenc",
            )

    def test_read_catalog_from_url_supports_file_index(self) -> None:
        from jarvishep2.official_project_library import _read_catalog_from_url

        payload = {
            "schema_version": 1,
            "projects": [{"name": "LocalToy", "archive_url": "https://example.test/x.tar.gz"}],
        }
        with tempfile.TemporaryDirectory() as tmp:
            path = os.path.join(tmp, "official_project_library.json")
            with open(path, "w", encoding="utf-8") as handle:
                json.dump(payload, handle)
            loaded = _read_catalog_from_url(f"file://{path}", timeout_sec=5.0)
            busted = _read_catalog_from_url(
                f"file://{path}", timeout_sec=5.0, cache_bust=True
            )
        self.assertEqual(loaded["projects"][0]["name"], "LocalToy")
        self.assertEqual(busted["projects"][0]["name"], "LocalToy")

    def test_official_projects_match_detects_archive_url_change(self) -> None:
        left = [{"name": "GMFit", "archive_url": "https://example.test/old.jenc"}]
        right = [{"name": "GMFit", "archive_url": "https://example.test/new.jenc"}]
        self.assertTrue(official_projects_match(left, list(left)))
        self.assertFalse(official_projects_match(left, right))

    def test_cli_info_uses_rich_project_card(self) -> None:
        output = io.StringIO()
        with mock.patch(
            "jarvishep2.official_project_library._read_catalog_from_url",
            side_effect=OfficialCatalogError("offline"),
        ), redirect_stdout(output):
            self.assertEqual(dispatch_project(["info", "Eggbox"]), 0)

        rendered = output.getvalue()
        self.assertIn("Official project", rendered)
        self.assertIn("Eggbox", rendered)
        self.assertIn("KEY REQUIRED", rendered)
        self.assertIn("COMPATIBILITY", rendered)
        self.assertIn("bin/Example_Bridson_Operas.yaml", rendered)

    def test_main_project_passthrough(self) -> None:
        code = main(["project", "-h"])
        self.assertEqual(code, 0)

    def test_fetch_restricted_without_key_fails(self) -> None:
        payload = {
            "schema_version": 1,
            "projects": [
                {
                    "name": "Locked",
                    "access": "restricted",
                    "requires_key": True,
                    "archive_url": "https://example.test/x.jenc",
                    "encryption": {"scheme": "openssl-aes-256-cbc"},
                }
            ],
        }
        with mock.patch(
            "jarvishep2.official_project_library._load_catalog_payload",
            return_value=payload,
        ):
            with mock.patch.dict(os.environ, {}, clear=False):
                os.environ.pop("JARVIS_PROJECT_FETCH_KEY", None)
                with self.assertRaises(OfficialProjectFetchError):
                    fetch_official_project("Locked")

    def _write_mini_project_tarball(self, tmp: str) -> str:
        proj = os.path.join(tmp, "Mini")
        os.makedirs(os.path.join(proj, "bin"))
        with open(
            os.path.join(proj, ".jarvis-project.json"), "w", encoding="utf-8"
        ) as handle:
            json.dump({"format": "jarvis-hep-standalone-project", "version": 1}, handle)
        with open(os.path.join(proj, "bin", "run.yaml"), "w", encoding="utf-8") as handle:
            handle.write("Scan:\n  name: mini\n")
        tar_path = os.path.join(tmp, "mini.tar.gz")
        with tarfile.open(tar_path, "w:gz") as tar:
            tar.add(proj, arcname="Mini")
        return tar_path

    def test_fetch_retries_once_after_catalog_refresh_on_download_error(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tar_path = self._write_mini_project_tarball(tmp)
            stale = {
                "schema_version": 1,
                "projects": [
                    {
                        "name": "Mini",
                        "access": "public",
                        "archive_url": f"file://{os.path.join(tmp, 'missing_old.tar.gz')}",
                        "archive_root": ".",
                        "entrypoint": "bin/run.yaml",
                    }
                ],
            }
            fresh = {
                "schema_version": 1,
                "projects": [
                    {
                        "name": "Mini",
                        "access": "public",
                        "archive_url": f"file://{tar_path}",
                        "archive_root": ".",
                        "entrypoint": "bin/run.yaml",
                    }
                ],
            }
            dest = os.path.join(tmp, "out", "Mini")
            stderr = io.StringIO()
            with mock.patch(
                "jarvishep2.official_project_library._load_catalog_payload",
                return_value=stale,
            ), mock.patch(
                "jarvishep2.official_project_library.refresh_official_project_catalog",
                return_value=_normalize_catalog(fresh),
            ) as refresh, redirect_stderr(stderr):
                report = fetch_official_project("Mini", target_dir=dest, progress=False)

            refresh.assert_called_once()
            self.assertEqual(report.project_name, "Mini")
            self.assertTrue(os.path.isfile(os.path.join(dest, "bin", "run.yaml")))
            self.assertIn("refreshed official library catalog", stderr.getvalue())

    def test_fetch_errors_when_retry_download_still_fails(self) -> None:
        stale = {
            "schema_version": 1,
            "projects": [
                {
                    "name": "Mini",
                    "access": "public",
                    "archive_url": "file:///no/such/old.tar.gz",
                    "archive_root": ".",
                }
            ],
        }
        fresh = {
            "schema_version": 1,
            "projects": [
                {
                    "name": "Mini",
                    "access": "public",
                    "archive_url": "file:///no/such/new.tar.gz",
                    "archive_root": ".",
                }
            ],
        }
        with tempfile.TemporaryDirectory() as tmp:
            dest = os.path.join(tmp, "Mini")
            with mock.patch(
                "jarvishep2.official_project_library._load_catalog_payload",
                return_value=stale,
            ), mock.patch(
                "jarvishep2.official_project_library.refresh_official_project_catalog",
                return_value=_normalize_catalog(fresh),
            ) as refresh, redirect_stderr(io.StringIO()):
                with self.assertRaises(OfficialProjectFetchError) as ctx:
                    fetch_official_project("Mini", target_dir=dest, progress=False)
            refresh.assert_called_once()
            self.assertIn("Cannot download project archive", str(ctx.exception))
            self.assertIn("new.tar.gz", str(ctx.exception))
            self.assertFalse(os.path.exists(dest))

    def test_fetch_keeps_original_error_when_catalog_refresh_fails(self) -> None:
        stale = {
            "schema_version": 1,
            "projects": [
                {
                    "name": "Mini",
                    "access": "public",
                    "archive_url": "file:///no/such/old.tar.gz",
                    "archive_root": ".",
                }
            ],
        }
        with tempfile.TemporaryDirectory() as tmp:
            dest = os.path.join(tmp, "Mini")
            with mock.patch(
                "jarvishep2.official_project_library._load_catalog_payload",
                return_value=stale,
            ), mock.patch(
                "jarvishep2.official_project_library.refresh_official_project_catalog",
                side_effect=OfficialCatalogError("offline"),
            ), redirect_stderr(io.StringIO()):
                with self.assertRaises(OfficialProjectFetchError) as ctx:
                    fetch_official_project("Mini", target_dir=dest, progress=False)
            self.assertIn("old.tar.gz", str(ctx.exception))
            self.assertNotIn("offline", str(ctx.exception))

    def test_fetch_does_not_refresh_catalog_when_download_succeeds(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tar_path = self._write_mini_project_tarball(tmp)
            payload = {
                "schema_version": 1,
                "projects": [
                    {
                        "name": "Mini",
                        "access": "public",
                        "archive_url": f"file://{tar_path}",
                        "archive_root": ".",
                        "entrypoint": "bin/run.yaml",
                    }
                ],
            }
            dest = os.path.join(tmp, "out", "Mini")
            with mock.patch(
                "jarvishep2.official_project_library._load_catalog_payload",
                return_value=payload,
            ), mock.patch(
                "jarvishep2.official_project_library.refresh_official_project_catalog",
            ) as refresh:
                report = fetch_official_project("Mini", target_dir=dest, progress=False)
            refresh.assert_not_called()
            self.assertEqual(report.project_name, "Mini")
            self.assertTrue(os.path.isfile(os.path.join(dest, "bin", "run.yaml")))


class ProjectCryptoTests(unittest.TestCase):
    def test_cli_encrypt_and_pack_encrypt(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = create_project_scaffold("EncMe", cwd=tmp)
            cwd = os.getcwd()
            try:
                os.chdir(tmp)
                code = dispatch_project(
                    ["pack", "EncMe", "--share", "--encrypt", "--key", "cli-secret"]
                )
            finally:
                os.chdir(cwd)
            self.assertEqual(code, 0)
            jencs = [
                os.path.join(tmp, name)
                for name in os.listdir(tmp)
                if name.endswith(".jenc")
            ]
            self.assertTrue(jencs, "expected encrypted pack next to project parent")
            self.assertTrue(is_openssl_encrypted_file(jencs[0]))
            self.assertFalse(os.path.exists(jencs[0][:-len(".jenc")]))

            # encrypt subcommand on a plain file
            plain = os.path.join(tmp, "manual.bin")
            with open(plain, "wb") as handle:
                handle.write(b"payload-for-encrypt-cmd")
            code = dispatch_project(["encrypt", plain, "--key", "cli-secret"])
            self.assertEqual(code, 0)
            self.assertTrue(os.path.isfile(plain + ".jenc"))
            self.assertTrue(os.path.isfile(plain))

    def test_openssl_encrypt_decrypt_roundtrip(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            plain = os.path.join(tmp, "payload.tar.gz")
            enc = os.path.join(tmp, "payload.tar.gz.jenc")
            # Minimal gzip-ish content is fine; openssl only needs bytes.
            with open(plain, "wb") as handle:
                handle.write(b"hello-jarvis-secret-payload-0123456789")
            encrypt_file(plain, enc, key="unit-test-key")
            self.assertTrue(is_openssl_encrypted_file(enc))
            out = maybe_decrypt_archive(
                enc,
                requires_key=True,
                encryption_scheme="openssl-aes-256-cbc",
                key="unit-test-key",
            )
            self.assertNotEqual(out, enc)
            with open(out, "rb") as handle:
                self.assertEqual(handle.read(), b"hello-jarvis-secret-payload-0123456789")
            os.unlink(out)

    def test_openssl_key_is_not_on_the_command_line(self) -> None:
        import subprocess

        from jarvishep2 import project_crypto

        if project_crypto._openssl_bin() is None:
            self.skipTest("openssl is not installed")
        key = "unit-test-key-not-in-argv"
        calls: list[list[str]] = []
        real_run = subprocess.run

        def spy(args, **kwargs):
            calls.append([str(arg) for arg in args])
            return real_run(args, **kwargs)

        with tempfile.TemporaryDirectory() as tmp:
            plain = os.path.join(tmp, "payload.tar.gz")
            enc = plain + ".jenc"
            out = os.path.join(tmp, "roundtrip")
            with open(plain, "wb") as handle:
                handle.write(b"payload")
            with mock.patch.object(project_crypto.subprocess, "run", side_effect=spy):
                project_crypto.encrypt_file(plain, enc, key=key)
                project_crypto.decrypt_file(enc, out, key=key)
            with open(out, "rb") as handle:
                self.assertEqual(handle.read(), b"payload")
        self.assertEqual(len(calls), 2)
        for argv in calls:
            self.assertFalse(any(key in arg for arg in argv), argv)
        self.assertNotIn(project_crypto._OPENSSL_PASS_ENV, os.environ)

    def test_fetch_encrypted_archive_end_to_end(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            # Build a tiny project tarball then encrypt it.
            proj = os.path.join(tmp, "Mini")
            os.makedirs(os.path.join(proj, "bin"))
            with open(os.path.join(proj, ".jarvis-project.json"), "w", encoding="utf-8") as handle:
                json.dump({"format": "jarvis-hep-standalone-project", "version": 1}, handle)
            with open(os.path.join(proj, "bin", "run.yaml"), "w", encoding="utf-8") as handle:
                handle.write("Scan:\n  name: mini\n")
            tar_path = os.path.join(tmp, "mini.tar.gz")
            with tarfile.open(tar_path, "w:gz") as tar:
                tar.add(proj, arcname="Mini")
            enc_path = os.path.join(tmp, "mini.tar.gz.jenc")
            encrypt_file(tar_path, enc_path, key="secret-mini")

            payload = {
                "schema_version": 1,
                "projects": [
                    {
                        "name": "Mini",
                        "access": "restricted",
                        "requires_key": True,
                        "archive_url": f"file://{enc_path}",
                        "archive_root": ".",
                        "entrypoint": "bin/run.yaml",
                        "encryption": {"scheme": "openssl-aes-256-cbc"},
                    }
                ],
            }
            dest = os.path.join(tmp, "out", "Mini")
            with mock.patch(
                "jarvishep2.official_project_library._load_catalog_payload",
                return_value=payload,
            ):
                report = fetch_official_project(
                    "Mini",
                    target_dir=dest,
                    key="secret-mini",
                )
            self.assertEqual(report.project_name, "Mini")
            self.assertTrue(os.path.isfile(os.path.join(dest, "bin", "run.yaml")))
            self.assertTrue(report.required_key)

    def test_download_archive_reports_byte_progress(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            src = os.path.join(tmp, "payload.bin")
            payload = b"x" * ((64 * 1024) + 17)
            with open(src, "wb") as handle:
                handle.write(payload)
            dest = os.path.join(tmp, "out.bin")
            seen: list[tuple[int, int | None]] = []
            size = _download_archive(
                f"file://{src}",
                dest,
                timeout_sec=5.0,
                on_bytes=lambda done, total: seen.append((done, total)),
            )
            self.assertEqual(size, len(payload))
            self.assertGreaterEqual(len(seen), 2)
            self.assertEqual(seen[0][0], 0)
            self.assertEqual(seen[-1][0], len(payload))
            self.assertEqual(seen[-1][1], len(payload))
            with open(dest, "rb") as handle:
                self.assertEqual(handle.read(), payload)

    def test_fetch_renders_download_progress_bar(self) -> None:
        from rich.console import Console

        with tempfile.TemporaryDirectory() as tmp:
            proj = os.path.join(tmp, "Mini")
            os.makedirs(os.path.join(proj, "bin"))
            with open(
                os.path.join(proj, ".jarvis-project.json"), "w", encoding="utf-8"
            ) as handle:
                json.dump(
                    {"format": "jarvis-hep-standalone-project", "version": 1}, handle
                )
            with open(os.path.join(proj, "bin", "run.yaml"), "w", encoding="utf-8") as handle:
                handle.write("Scan:\n  name: mini\n")
            tar_path = os.path.join(tmp, "mini.tar.gz")
            with tarfile.open(tar_path, "w:gz") as tar:
                tar.add(proj, arcname="Mini")

            payload = {
                "schema_version": 1,
                "projects": [
                    {
                        "name": "Mini",
                        "access": "public",
                        "archive_url": f"file://{tar_path}",
                        "archive_root": ".",
                        "entrypoint": "bin/run.yaml",
                    }
                ],
            }
            dest = os.path.join(tmp, "out", "Mini")
            buf = io.StringIO()
            with mock.patch.dict(os.environ, {"TERM": "xterm-256color"}):
                console = Console(
                    file=buf,
                    force_terminal=True,
                    width=100,
                    color_system="standard",
                    highlight=False,
                    legacy_windows=False,
                )
                with mock.patch(
                    "jarvishep2.official_project_library._load_catalog_payload",
                    return_value=payload,
                ):
                    report = fetch_official_project(
                        "Mini",
                        target_dir=dest,
                        progress=True,
                        progress_console=console,
                    )
            rendered = buf.getvalue()
            self.assertEqual(report.project_name, "Mini")
            self.assertTrue(os.path.isfile(os.path.join(dest, "bin", "run.yaml")))
            self.assertIn("Jarvis project fetch", rendered)
            self.assertIn("Mini", rendered)
            self.assertIn("Download", rendered)
            self.assertIn("mini.tar.gz", rendered)

    def test_cli_fetch_uses_rich_success_panel(self) -> None:
        report = OfficialProjectFetchReport(
            project_name="Eggbox",
            target_dir="/tmp/Eggbox",
            entrypoint="bin/Example_Bridson_Operas.yaml",
            access="public",
            required_key=False,
        )
        output = io.StringIO()
        with mock.patch(
            "jarvishep2.official_project_library.fetch_official_project",
            return_value=report,
        ), redirect_stdout(output):
            self.assertEqual(dispatch_project(["fetch", "Eggbox"]), 0)

        rendered = output.getvalue()
        self.assertIn("Fetched", rendered)
        self.assertIn("Eggbox", rendered)
        self.assertIn("SAVED TO", rendered)
        self.assertIn("/tmp/Eggbox", rendered)
        self.assertIn("ENTRYPOINT", rendered)
        self.assertIn("bin/Example_Bridson_Operas.yaml", rendered)


if __name__ == "__main__":
    unittest.main()
