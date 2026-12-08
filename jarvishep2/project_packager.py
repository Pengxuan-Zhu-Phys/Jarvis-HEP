#!/usr/bin/env python3
from __future__ import annotations

from dataclasses import dataclass
from datetime import datetime, timezone
import hashlib
import json
import os
import platform
import sys
import tarfile
import tempfile
from pathlib import Path
from io import BytesIO

import yaml


PROJECT_MARKERS = (".jarvis-project.json", "jarvis.project.yaml")
ALLOWED_PROFILES = ("share", "repro", "full")

ALWAYS_EXCLUDE_DIRS = {
    "__pycache__",
    ".git",
    ".mypy_cache",
    ".pytest_cache",
    ".ruff_cache",
}
RUNTIME_EXCLUDE_DIRS = {".redis", ".jarvis2"}

ALWAYS_EXCLUDE_BASENAMES = {
    ".DS_Store",
}
ALWAYS_EXCLUDE_SUFFIXES = (
    ".pyc",
    ".pyo",
    ".tmp",
    ".swp",
    ".lock",
)

SHARE_TOPLEVEL_DIRS = {
    "bin",
    "data",
    # Dependency sources are required to make a shared project runnable. A
    # project may opt out of individual dependency paths via ``pack.exclude``.
    "deps",
    "outputs",
    "images",
}
SHARE_TOPLEVEL_FILES = {
    ".jarvis-project.json",
    "jarvis.project.yaml",
    "README.md",
}


class ProjectPackError(RuntimeError):
    pass


class ProjectNotFoundError(ProjectPackError):
    pass


class ProjectProfileError(ProjectPackError):
    pass


def _sampler_assets(root: str, included: list[str], profile: str) -> dict[str, bytes]:
    from jarvishep2.project_samplers import sampler_assets
    try:
        return sampler_assets(root, included, profile)
    except Exception as exc:
        raise ProjectPackError(f"Cannot export sampler sources: {exc}") from exc


def _add_sampler_assets(tar, assets: dict[str, bytes], prefix: str = "") -> None:
    for name, payload in assets.items():
        info = tarfile.TarInfo(str(Path(prefix) / name) if prefix else name)
        info.size = len(payload)
        info.mode = 0o644
        tar.addfile(info, BytesIO(payload))


def _without_generated_assets(files: list[str]) -> list[str]:
    """Replace previously fetched sampler assets when repacking a project."""
    generated = {f".jarvis-pack/{name}" for name in (
        "samplers.json", "manifest.json", "checksums.sha256", "included_files.txt", "excluded_files.txt")}
    return [rel for rel in files if rel not in generated
            and not rel.startswith(".jarvis-pack/samplers/")]


@dataclass(frozen=True)
class ProjectPackRules:
    excludes: tuple[str, ...] = ()
    includes: tuple[str, ...] = ()


@dataclass
class ProjectPackReport:
    project_root: str
    archive_path: str
    profile: str
    included_files: int
    excluded_files: int
    total_bytes: int


@dataclass
class ProjectPackManifestReport:
    project_root: str
    manifest_path: str
    pack_id: str
    profile: str
    included_files: int
    excluded_files: int
    output: str


def _jarvis_version() -> str:
    # Keep package archives in lockstep with ``Jarvis -v`` / the PyPI release.
    from jarvishep2.versioning import get_runtime_version

    return get_runtime_version()


def _is_project_root(path: str) -> bool:
    for marker in PROJECT_MARKERS:
        if os.path.isfile(os.path.join(path, marker)):
            return True
    return False


def _sha256(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f1:
        while True:
            chunk = f1.read(1024 * 1024)
            if not chunk:
                break
            h.update(chunk)
    return h.hexdigest()


def _normalize_profile(profile: str) -> str:
    p = str(profile or "").strip().lower()
    if not p:
        p = "repro"
    if p not in ALLOWED_PROFILES:
        raise ProjectProfileError(
            f"Unsupported profile '{profile}'. Expected one of: "
            + ", ".join(ALLOWED_PROFILES)
        )
    return p


def _normalize_pack_rule(value: object, key: str) -> tuple[str, ...]:
    if value is None:
        return ()
    if not isinstance(value, list):
        raise ProjectPackError(f"Project pack '{key}' must be a list.")

    rules: list[str] = []
    for item in value:
        if not isinstance(item, str) or not item.strip():
            raise ProjectPackError(f"Project pack '{key}' contains an invalid path.")
        raw = item.strip().replace("\\", "/")
        if raw.startswith("/"):
            raise ProjectPackError(f"Project pack '{key}' path must be relative: {item}")
        is_dir = raw.endswith("/")
        parts = [part for part in raw.split("/") if part not in ("", ".")]
        if not parts or any(part == ".." for part in parts):
            raise ProjectPackError(f"Project pack '{key}' contains an invalid path: {item}")
        if len(parts[0]) == 2 and parts[0][1] == ":":
            raise ProjectPackError(f"Project pack '{key}' path must be relative: {item}")
        rule = "/".join(parts)
        rules.append(rule + "/" if is_dir else rule)
    return tuple(rules)


def _load_project_pack_rules(project_root: str, profile: str) -> ProjectPackRules:
    """Load optional, project-local pack rules from ``jarvis.project.yaml``."""
    config_path = os.path.join(project_root, "jarvis.project.yaml")
    if not os.path.isfile(config_path):
        return ProjectPackRules()

    try:
        with open(config_path, "r", encoding="utf-8") as handle:
            payload = yaml.safe_load(handle) or {}
    except OSError as exc:
        raise ProjectPackError(f"Failed to read project descriptor: {exc}") from exc
    except yaml.YAMLError as exc:
        raise ProjectPackError(f"Invalid project descriptor YAML: {exc}") from exc

    if not isinstance(payload, dict):
        raise ProjectPackError("Project descriptor must contain a YAML mapping.")
    pack = payload.get("pack") or {}
    if not isinstance(pack, dict):
        raise ProjectPackError("Project descriptor 'pack' must be a mapping.")

    profile_pack = pack.get(profile) or {}
    if not isinstance(profile_pack, dict):
        raise ProjectPackError(f"Project descriptor 'pack.{profile}' must be a mapping.")

    excludes = list(_normalize_pack_rule(pack.get("exclude"), "exclude"))
    excludes.extend(_normalize_pack_rule(profile_pack.get("exclude"), f"{profile}.exclude"))
    includes = _normalize_pack_rule(profile_pack.get("include"), f"{profile}.include")
    return ProjectPackRules(excludes=tuple(excludes), includes=includes)


def _pack_rule_matches(relpath: str, rule: str) -> bool:
    rel = relpath.rstrip("/")
    target = rule.rstrip("/")
    return rel == target or (rule.endswith("/") and rel.startswith(target + "/"))


def _pack_directory_exclusion(relpath: str, rules: ProjectPackRules) -> str | None:
    directory = relpath.rstrip("/")
    for include in rules.includes:
        included = include.rstrip("/")
        if included == directory or included.startswith(directory + "/"):
            return None
    for exclude in rules.excludes:
        if _pack_rule_matches(directory + "/", exclude):
            return exclude
    return None


def _directory_exclusion(directories: list[str], profile: str) -> str | None:
    if profile != "full" and directories[:2] == ["deps", "build"]:
        return "exclude-dir:deps/build"
    for part in directories:
        if part in ALWAYS_EXCLUDE_DIRS or (profile != "full" and part in RUNTIME_EXCLUDE_DIRS):
            return f"exclude-dir:{part}"
    return None


def _common_exclude(parts: list[str], basename: str, profile: str) -> str | None:
    reason = _directory_exclusion(parts[:-1], profile)
    if reason is not None:
        return reason
    if basename in ALWAYS_EXCLUDE_BASENAMES:
        return f"exclude-name:{basename}"
    for suffix in ALWAYS_EXCLUDE_SUFFIXES:
        if basename.endswith(suffix):
            return f"exclude-suffix:{suffix}"
    return None


def _select_profile(
    profile: str,
    relpath: str,
    rules: ProjectPackRules | None = None,
) -> tuple[bool, str]:
    parts = relpath.split("/")
    top = parts[0]
    basename = parts[-1]
    rules = rules or ProjectPackRules()

    common = _common_exclude(parts, basename, profile)
    if common is not None:
        return False, common

    if profile == "full":
        keep, reason = True, "include:full"
    elif profile == "share":
        if len(parts) == 1:
            if top in SHARE_TOPLEVEL_FILES:
                keep, reason = True, "include:share-root"
            else:
                keep, reason = False, "share-root-filter"
        elif top in SHARE_TOPLEVEL_DIRS:
            keep, reason = True, "include:share-dir"
        else:
            keep, reason = False, "share-dir-filter"
    else:
        # repro (default): keep all non-hidden top-level entries and explicit markers.
        if len(parts) == 1:
            if top in PROJECT_MARKERS:
                keep, reason = True, "include:repro-marker"
            elif top.startswith("."):
                keep, reason = False, "repro-hidden-root-file"
            else:
                keep, reason = True, "include:repro-root"
        elif top.startswith("."):
            keep, reason = False, "repro-hidden-root-dir"
        else:
            keep, reason = True, "include:repro"

    # A project-local include may reopen a path excluded by the same project
    # config (for example, share excludes all of bin/ and includes two cards).
    if not keep:
        return False, reason
    if any(_pack_rule_matches(relpath, include) for include in rules.includes):
        return True, "include:project-pack"
    for exclude in rules.excludes:
        if _pack_rule_matches(relpath, exclude):
            return False, f"pack-exclude:{exclude}"
    return keep, reason


def _collect_project_files(project_root: str, profile: str) -> tuple[list[str], list[tuple[str, str]], int]:
    included: list[str] = []
    excluded: list[tuple[str, str]] = []
    total_bytes = 0
    rules = _load_project_pack_rules(project_root, profile)

    for root, dirs, files in os.walk(project_root):
        dirs.sort()
        files.sort()

        rel_root = os.path.relpath(root, project_root)
        if rel_root == ".":
            prefix_parts: list[str] = []
        else:
            prefix_parts = rel_root.replace("\\", "/").split("/")

        # Prune always-excluded directories early.
        kept_dirs = []
        for dname in dirs:
            directory_parts = prefix_parts + [dname]
            drel = "/".join(directory_parts)
            reason = _directory_exclusion(directory_parts, profile)
            if reason is not None:
                excluded.append((drel + "/", reason))
                continue
            pack_exclude = _pack_directory_exclusion(drel, rules)
            if pack_exclude is not None:
                excluded.append((drel + "/", f"pack-exclude:{pack_exclude}"))
                continue
            kept_dirs.append(dname)
        dirs[:] = kept_dirs

        for fname in files:
            rel = "/".join(prefix_parts + [fname]) if prefix_parts else fname
            keep, reason = _select_profile(profile, rel, rules)
            if not keep:
                excluded.append((rel, reason))
                continue
            fpath = os.path.join(project_root, rel)
            try:
                size = int(os.path.getsize(fpath))
            except OSError:
                size = 0
            total_bytes += max(0, size)
            included.append(rel)

    included.sort()
    excluded.sort(key=lambda x: x[0])
    return included, excluded, total_bytes


def _next_pack_id(output_dir: str) -> tuple[str, str]:
    date_part = datetime.now().strftime("%Y%m%d")
    for idx in range(1, 1000):
        pack_id = f"pack_{date_part}_{idx:03d}"
        manifest_path = os.path.join(output_dir, f"{pack_id}.yaml")
        if not os.path.exists(manifest_path):
            return pack_id, manifest_path
    raise ProjectPackError(f"No available pack manifest name in: {output_dir}")


def _next_archive_name(output_dir: str, project_name: str, profile: str) -> str:
    """Return a compact, collision-safe archive name for the current UTC hour."""
    stamp = datetime.now(timezone.utc).strftime("%m%d%H")
    prefix = f"{project_name}_{profile}_{stamp}"
    for idx in range(1, 1000):
        archive_name = f"{prefix}_{idx:02d}.tar.gz"
        archive_path = os.path.join(output_dir, archive_name)
        encrypted_path = archive_path + ".jenc"
        if not os.path.exists(archive_path) and not os.path.exists(encrypted_path):
            return archive_name
    raise ProjectPackError(f"No available archive name in: {output_dir}")


def _manifest_exclude_entries(excluded: list[tuple[str, str]]) -> list[str]:
    entries: list[str] = []
    seen: set[str] = set()
    for rel, _reason in excluded:
        entry = rel
        if entry not in seen:
            seen.add(entry)
            entries.append(entry)
    return entries


def create_project_pack_manifest(
    project_root: str | None,
    profile: str = "repro",
    manifest_dir: str | None = None,
) -> ProjectPackManifestReport:
    target = os.getcwd() if project_root is None else str(project_root)
    target = os.path.abspath(os.path.expanduser(target))
    profile = _normalize_profile(profile)

    if not os.path.isdir(target):
        raise ProjectNotFoundError(f"Project directory not found: {target}")
    if not _is_project_root(target):
        raise ProjectNotFoundError("Jarvis project not found in target path.")

    included, excluded, _total_bytes = _collect_project_files(target, profile=profile)
    if not included:
        raise ProjectPackError("No files selected for manifest.")

    output_dir = os.getcwd() if manifest_dir is None else str(manifest_dir)
    output_dir = os.path.abspath(os.path.expanduser(output_dir))
    os.makedirs(output_dir, exist_ok=True)
    pack_id, manifest_path = _next_pack_id(output_dir)

    project_name = os.path.basename(os.path.normpath(target))
    output_name = _next_archive_name(output_dir, project_name, profile)
    exclude_entries = _manifest_exclude_entries(excluded)
    payload = {
        "pack_id": pack_id,
        "mode": profile,
        "project_root": target,
        "output": output_name,
        "include": included,
        "exclude": exclude_entries,
    }

    with open(manifest_path, "w", encoding="utf-8") as f1:
        yaml.safe_dump(payload, f1, sort_keys=False)

    return ProjectPackManifestReport(
        project_root=target,
        manifest_path=manifest_path,
        pack_id=pack_id,
        profile=profile,
        included_files=len(included),
        excluded_files=len(exclude_entries),
        output=output_name,
    )


def _load_manifest_yaml(manifest_path: str) -> dict:
    try:
        with open(manifest_path, "r", encoding="utf-8") as f1:
            payload = yaml.safe_load(f1)
    except OSError as exc:
        raise ProjectPackError(f"Failed to read pack manifest: {exc}") from exc
    except yaml.YAMLError as exc:
        raise ProjectPackError(f"Invalid pack manifest YAML: {exc}") from exc

    if not isinstance(payload, dict):
        raise ProjectPackError("Pack manifest must contain a YAML mapping.")
    return payload


def _manifest_list(payload: dict, key: str) -> list[str]:
    value = payload.get(key, [])
    if value is None:
        return []
    if not isinstance(value, list):
        raise ProjectPackError(f"Pack manifest '{key}' must be a list.")
    entries: list[str] = []
    for item in value:
        if not isinstance(item, str) or not item.strip():
            raise ProjectPackError(f"Pack manifest '{key}' contains an invalid path.")
        entries.append(item.strip().replace("\\", "/"))
    return entries


def _validate_manifest_relpath(relpath: str, key: str) -> str:
    if os.path.isabs(relpath) or (len(relpath) >= 2 and relpath[1] == ":"):
        raise ProjectPackError(f"Pack manifest '{key}' path must be relative: {relpath}")
    is_dir = relpath.endswith("/")
    parts = relpath.replace("\\", "/").split("/")
    if any(part == ".." for part in parts):
        raise ProjectPackError(f"Pack manifest '{key}' path cannot traverse upward: {relpath}")
    cleaned = "/".join(part for part in parts if part not in ("", "."))
    if not cleaned:
        raise ProjectPackError(f"Pack manifest '{key}' contains an empty path.")
    if is_dir:
        return cleaned.rstrip("/") + "/"
    return cleaned


def _is_manifest_excluded(relpath: str, excludes: list[str]) -> bool:
    rel = relpath.rstrip("/")
    for raw in excludes:
        is_dir = raw.endswith("/")
        ex = raw.rstrip("/")
        if rel == ex:
            return True
        if is_dir and rel.startswith(ex + "/"):
            return True
    return False


def _manifest_exclude_rules(project_root: str, excludes: list[str]) -> list[str]:
    rules: list[str] = []
    for rel in excludes:
        src = os.path.join(project_root, rel)
        if rel.endswith("/") or os.path.isdir(src):
            rules.append(rel.rstrip("/") + "/")
        else:
            rules.append(rel.rstrip("/"))
    return rules


def _manifest_skip_reason(relpath: str, excludes: list[str], profile: str) -> str | None:
    parts = relpath.split("/")
    common = _common_exclude(parts, parts[-1], profile)
    if common is not None:
        return common
    if _is_manifest_excluded(relpath, excludes):
        return "manifest-exclude"
    return None


def _expand_manifest_include(
    project_root: str,
    relpath: str,
    excludes: list[str],
    profile: str,
) -> tuple[list[str], list[tuple[str, str]]]:
    src = os.path.join(project_root, relpath)
    if not os.path.exists(src):
        raise ProjectPackError(f"Included path does not exist: {relpath}")

    rel = relpath.rstrip("/")
    if os.path.isfile(src):
        reason = _manifest_skip_reason(rel, excludes, profile)
        if reason is not None:
            return [], [(rel, reason)]
        return [rel], []

    if not os.path.isdir(src):
        raise ProjectPackError(f"Included path is not a file or directory: {relpath}")

    included: list[str] = []
    excluded: list[tuple[str, str]] = []
    for root, dirs, files in os.walk(src):
        dirs.sort()
        files.sort()

        kept_dirs = []
        for dname in dirs:
            dpath = os.path.join(root, dname)
            drel = os.path.relpath(dpath, project_root).replace("\\", "/")
            reason = _manifest_skip_reason(drel + "/", excludes, profile)
            if reason is not None:
                excluded.append((drel + "/", reason))
                continue
            kept_dirs.append(dname)
        dirs[:] = kept_dirs

        for fname in files:
            fpath = os.path.join(root, fname)
            if not os.path.isfile(fpath):
                continue
            frel = os.path.relpath(fpath, project_root).replace("\\", "/")
            reason = _manifest_skip_reason(frel, excludes, profile)
            if reason is not None:
                excluded.append((frel, reason))
                continue
            included.append(frel)

    return included, excluded


def _expand_manifest_includes(
    project_root: str,
    includes: list[str],
    excludes: list[str],
    profile: str,
) -> tuple[list[str], list[tuple[str, str]]]:
    final_files: list[str] = []
    excluded: list[tuple[str, str]] = []
    seen: set[str] = set()

    for rel in includes:
        expanded, skipped = _expand_manifest_include(project_root, rel, excludes, profile)
        excluded.extend(skipped)
        for item in expanded:
            if item not in seen:
                seen.add(item)
                final_files.append(item)

    final_files.sort()
    return final_files, sorted(set(excluded))


def create_project_package_from_manifest(manifest_path: str) -> ProjectPackReport:
    manifest = os.path.abspath(os.path.expanduser(str(manifest_path)))
    payload = _load_manifest_yaml(manifest)

    project_root = payload.get("project_root")
    if not isinstance(project_root, str) or not project_root.strip():
        raise ProjectPackError("Pack manifest requires 'project_root'.")
    project_root = os.path.abspath(os.path.expanduser(project_root.strip()))
    if not os.path.isdir(project_root):
        raise ProjectNotFoundError(f"Project directory not found: {project_root}")

    mode = _normalize_profile(str(payload.get("mode") or "repro"))
    output = payload.get("output")
    if not isinstance(output, str) or not output.strip():
        raise ProjectPackError("Pack manifest requires 'output'.")
    output = os.path.expanduser(output.strip())
    archive_path = os.path.abspath(os.path.join(os.path.dirname(manifest), output))

    includes = [
        _validate_manifest_relpath(rel, "include")
        for rel in _manifest_list(payload, "include")
    ]
    excludes = [
        _validate_manifest_relpath(rel, "exclude")
        for rel in _manifest_list(payload, "exclude")
    ]
    exclude_rules = _manifest_exclude_rules(project_root, excludes)

    final_files, excluded = _expand_manifest_includes(
        project_root,
        includes,
        exclude_rules,
        mode,
    )
    if not final_files:
        raise ProjectPackError("No files selected for packaging.")

    output_parent = os.path.dirname(archive_path)
    if output_parent:
        os.makedirs(output_parent, exist_ok=True)

    recorded = {rel: reason for rel, reason in excluded}
    for rel in exclude_rules:
        recorded.setdefault(rel, "manifest-exclude")
    return _write_project_package(
        project_root, archive_path, mode, final_files, sorted(recorded.items())
    )


def _write_metadata_files(
    meta_root: str,
    *,
    project_name: str,
    profile: str,
    archive_name: str,
    included: list[str],
    excluded: list[tuple[str, str]],
    checksums: list[str],
    total_bytes: int,
) -> dict[str, str]:
    os.makedirs(meta_root, exist_ok=True)
    manifest_path = os.path.join(meta_root, "manifest.json")
    checksums_path = os.path.join(meta_root, "checksums.sha256")
    included_path = os.path.join(meta_root, "included_files.txt")
    excluded_path = os.path.join(meta_root, "excluded_files.txt")

    manifest = {
        "format": "jarvis-hep-project-package",
        "version": 1,
        "project_name": project_name,
        "profile": profile,
        "archive_name": archive_name,
        "created_at_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "jarvis_hep_version": _jarvis_version(),
        "python_version": sys.version.split()[0],
        "platform": platform.platform(),
        "included_files": len(included),
        "excluded_files": len(excluded),
        "payload_bytes": int(total_bytes),
    }
    with open(manifest_path, "w", encoding="utf-8") as f1:
        json.dump(manifest, f1, indent=2, ensure_ascii=False)
        f1.write("\n")

    with open(checksums_path, "w", encoding="utf-8") as f1:
        for line in checksums:
            f1.write(line + "\n")

    with open(included_path, "w", encoding="utf-8") as f1:
        for rel in included:
            f1.write(rel + "\n")

    with open(excluded_path, "w", encoding="utf-8") as f1:
        for rel, reason in excluded:
            f1.write(f"{reason}\t{rel}\n")

    return {
        "manifest": manifest_path,
        "checksums": checksums_path,
        "included": included_path,
        "excluded": excluded_path,
    }


def create_project_package(project_root: str | None, profile: str = "repro") -> ProjectPackReport:
    target = os.getcwd() if project_root is None else str(project_root)
    target = os.path.abspath(os.path.expanduser(target))
    profile = _normalize_profile(profile)

    if not os.path.isdir(target):
        raise ProjectNotFoundError(f"Project directory not found: {target}")
    if not _is_project_root(target):
        raise ProjectNotFoundError("Jarvis project not found in target path.")

    included, excluded, total_bytes = _collect_project_files(target, profile=profile)
    if not included:
        raise ProjectPackError("No files selected for packaging.")

    project_name = os.path.basename(os.path.normpath(target))
    output_root = os.path.dirname(target)
    archive_name = _next_archive_name(output_root, project_name, profile)
    archive_path = os.path.join(output_root, archive_name)

    return _write_project_package(target, archive_path, profile, included, excluded)


def _write_project_package(
    target: str, archive_path: str, profile: str,
    included: list[str], excluded: list[tuple[str, str]],
) -> ProjectPackReport:
    """Write the same payload layout and audit records for both pack entry points."""
    project_name = os.path.basename(os.path.normpath(target))
    archive_name = os.path.basename(archive_path)
    checksums: list[str] = []
    assets = _sampler_assets(target, included, profile)
    # Generated assets supersede any index left by a previous fetched package.
    included = _without_generated_assets(included)
    total_bytes = sum(map(len, assets.values()))
    with tarfile.open(archive_path, "w:gz") as tar:
        for rel in included:
            src = os.path.join(target, rel)
            total_bytes += max(0, int(os.path.getsize(src)))
            checksums.append(f"{_sha256(src)}  {rel}")
            arcname = os.path.join(project_name, rel)
            tar.add(src, arcname=arcname, recursive=False)
        _add_sampler_assets(tar, assets, project_name)
        for rel, payload in assets.items():
            checksums.append(f"{hashlib.sha256(payload).hexdigest()}  {rel}")
        included += list(assets)

        with tempfile.TemporaryDirectory() as tmpdir:
            meta_paths = _write_metadata_files(
                os.path.join(tmpdir, ".jarvis-pack"),
                project_name=project_name,
                profile=profile,
                archive_name=archive_name,
                included=included,
                excluded=excluded,
                checksums=checksums,
                total_bytes=total_bytes,
            )
            for _, mpath in sorted(meta_paths.items()):
                rel = os.path.relpath(mpath, tmpdir).replace("\\", "/")
                arcname = os.path.join(project_name, rel)
                tar.add(mpath, arcname=arcname, recursive=False)

    return ProjectPackReport(
        project_root=target,
        archive_path=archive_path,
        profile=profile,
        included_files=len(included),
        excluded_files=len(excluded),
        total_bytes=total_bytes,
    )
