#!/usr/bin/env python3
"""Official project catalog client (D12.5 / D12.6).

True source of the catalog is a **GitHub JSON** in Jarvis-Examples (no PyPI package)::

    https://raw.githubusercontent.com/Pengxuan-Zhu-Phys/Jarvis-Examples/main/catalog/official_project_library.json

Override with ``JARVIS_OFFICIAL_LIBRARY_INDEX_URL`` (https or file://). Offline fallback:
last valid cache for the selected URL, then the packaged snapshot for the official index.
"""

from __future__ import annotations

from contextlib import suppress
from dataclasses import dataclass
from hashlib import sha256
from importlib import resources as importlib_resources
from pathlib import Path
import json
import os
import shutil
import sys
import tarfile
import tempfile
import time
from typing import Any, Callable
from urllib.parse import unquote, urlparse
from urllib.request import Request, urlopen
import zipfile

from jarvishep2.project_crypto import (
    ENCRYPTION_SCHEME_NONE,
    ENCRYPTION_SCHEME_OPENSSL,
    PROJECT_FETCH_KEY_ENV,
    ProjectCryptoError,
    maybe_decrypt_archive,
)

DEFAULT_OFFICIAL_LIBRARY_NAME = "official Jarvis library"
# D12.6: catalog lives in Jarvis-Examples (GitHub JSON only — no PyPI package).
DEFAULT_OFFICIAL_LIBRARY_INDEX_URL = (
    "https://raw.githubusercontent.com/Pengxuan-Zhu-Phys/Jarvis-Examples/main/"
    "catalog/official_project_library.json"
)
OFFICIAL_LIBRARY_INDEX_ENV = "JARVIS_OFFICIAL_LIBRARY_INDEX_URL"
OFFICIAL_LIBRARY_TIMEOUT_ENV = "JARVIS_OFFICIAL_LIBRARY_TIMEOUT_SEC"
DEFAULT_TIMEOUT_SEC = 20.0
OFFICIAL_LIBRARY_CARD_PATH = ("card", "official_project_library.json")
CATALOG_CACHE_DIR = Path.home() / ".jarvis" / "cache" / "project-catalogs"
SUPPORTED_SCHEMA_MAJOR = 1
_DOWNLOAD_CHUNK_SIZE = 64 * 1024
_FETCH_ACCENT = "#c8c8ff"


class OfficialLibraryError(RuntimeError):
    pass


class OfficialCatalogError(OfficialLibraryError):
    pass


class _UnsupportedCatalogVersion(OfficialCatalogError):
    pass


class OfficialProjectNotFoundError(OfficialLibraryError):
    pass


class OfficialProjectFetchError(OfficialLibraryError):
    pass


@dataclass(frozen=True)
class OfficialProjectFetchReport:
    project_name: str
    target_dir: str
    entrypoint: str
    access: str = "public"
    required_key: bool = False


def _coerce_timeout(timeout_sec: float | None) -> float:
    if timeout_sec is not None:
        try:
            value = float(timeout_sec)
            if value > 0:
                return value
        except Exception:
            pass
    env_value = os.environ.get(OFFICIAL_LIBRARY_TIMEOUT_ENV, "")
    if env_value:
        try:
            value = float(env_value)
            if value > 0:
                return value
        except Exception:
            pass
    return DEFAULT_TIMEOUT_SEC


def _read_packaged_catalog() -> dict:
    try:
        card = importlib_resources.files("jarvishep2")
        for part in OFFICIAL_LIBRARY_CARD_PATH:
            card = card.joinpath(part)
        with card.open("r", encoding="utf-8") as f1:
            payload = json.load(f1)
    except Exception as exc:
        raise OfficialCatalogError(
            f"Cannot load packaged official Jarvis library metadata: {exc}"
        ) from exc
    return payload


def _catalog_cache_path(index_url: str) -> Path:
    digest = sha256(index_url.encode("utf-8")).hexdigest()
    return CATALOG_CACHE_DIR / f"{digest}.json"


def _read_user_cache_catalog(path: Path) -> dict | None:
    try:
        return _normalize_catalog(json.loads(path.read_text(encoding="utf-8")))
    except (OSError, ValueError, OfficialCatalogError):
        return None


def _write_user_cache_catalog(path: Path, payload: dict) -> None:
    tmp = None
    try:
        path.parent.mkdir(parents=True, exist_ok=True)
        with tempfile.NamedTemporaryFile(
            mode="w", dir=path.parent, encoding="utf-8", delete=False,
        ) as handle:
            tmp = Path(handle.name)
            json.dump(payload, handle, indent=2)
            handle.write("\n")
        tmp.replace(path)
    except OSError:
        # Lack of a writable cache must not prevent using a valid online catalog.
        if tmp is not None:
            with suppress(OSError):
                tmp.unlink(missing_ok=True)


def _effective_index_url(index_url: str | None) -> str:
    effective_url = (
        str(index_url).strip()
        if index_url is not None
        else str(os.environ.get(OFFICIAL_LIBRARY_INDEX_ENV) or "").strip()
    )
    if not effective_url:
        effective_url = DEFAULT_OFFICIAL_LIBRARY_INDEX_URL
    return effective_url


def _read_catalog_from_url(
    index_url: str,
    timeout_sec: float,
    *,
    cache_bust: bool = False,
) -> dict:
    parsed = urlparse(index_url)
    if parsed.scheme not in {"https", "http", "file"}:
        raise OfficialCatalogError(
            f"Unsupported official Jarvis library source URL scheme: {parsed.scheme or '<none>'}"
        )

    fetch_url = index_url
    headers = {"User-Agent": "Jarvis-HEP"}
    if cache_bust and parsed.scheme in {"https", "http"}:
        sep = "&" if parsed.query else "?"
        fetch_url = f"{index_url}{sep}jarvis_cb={int(time.time())}"
        headers["Cache-Control"] = "no-cache"
        headers["Pragma"] = "no-cache"

    try:
        request = Request(fetch_url, headers=headers)
        with urlopen(request, timeout=timeout_sec) as response:
            payload = json.loads(response.read().decode("utf-8"))
    except Exception as exc:
        raise OfficialCatalogError(
            f"Cannot read official Jarvis library source: {index_url} ({exc})"
        ) from exc

    return payload


def _normalize_access(entry: dict) -> tuple[str, bool, str, str]:
    """Return (access, requires_key, encryption_scheme, encryption_hint)."""
    encryption = entry.get("encryption") if isinstance(entry.get("encryption"), dict) else {}
    scheme = str(
        encryption.get("scheme")
        or entry.get("encryption_scheme")
        or ENCRYPTION_SCHEME_NONE
    ).strip().lower()
    if scheme in {"", "null"}:
        scheme = ENCRYPTION_SCHEME_NONE

    raw_access = str(entry.get("access") or "").strip().lower()
    if raw_access in {"public", "open"}:
        access = "public"
    elif raw_access in {"restricted", "private", "encrypted", "closed"}:
        access = "restricted"
    elif scheme not in {ENCRYPTION_SCHEME_NONE, "none"}:
        access = "restricted"
    else:
        access = "public"

    if "requires_key" in entry:
        requires_key = bool(entry.get("requires_key"))
    else:
        requires_key = access == "restricted" or scheme not in {
            ENCRYPTION_SCHEME_NONE,
            "none",
        }

    if requires_key and scheme in {ENCRYPTION_SCHEME_NONE, "none"}:
        scheme = ENCRYPTION_SCHEME_OPENSSL

    if access == "public":
        requires_key = False
        if scheme not in {ENCRYPTION_SCHEME_NONE, "none"}:
            # Explicit encryption on a "public" row still needs a key.
            requires_key = True
            access = "restricted"

    hint = str(encryption.get("hint") or entry.get("key_hint") or "").strip()
    return access, requires_key, scheme, hint


def _normalize_project_entry(entry: object) -> dict | None:
    if not isinstance(entry, dict):
        return None

    name = str(entry.get("name") or "").strip()
    if not name:
        return None

    access, requires_key, scheme, hint = _normalize_access(entry)

    return {
        "name": name,
        "category": str(entry.get("category") or "").strip(),
        "summary": str(entry.get("summary") or "").strip(),
        "entrypoint": str(entry.get("entrypoint") or "").strip(),
        "archive_url": str(entry.get("archive_url") or "").strip(),
        "archive_root": str(entry.get("archive_root") or "").strip(),
        "compatibility_notes": str(entry.get("compatibility_notes") or "").strip(),
        "min_hep_version": str(entry.get("min_hep_version") or "").strip(),
        "access": access,
        "requires_key": requires_key,
        "encryption_scheme": scheme,
        "encryption_hint": hint,
    }


def _normalize_catalog(payload: object) -> dict:
    if not isinstance(payload, dict):
        raise OfficialCatalogError("Official Jarvis library metadata must be a JSON object.")

    schema_version = payload.get("schema_version")
    if schema_version is not None:
        try:
            major = int(str(schema_version).split(".", 1)[0])
        except (TypeError, ValueError) as exc:
            raise OfficialCatalogError(
                f"Invalid catalog schema_version: {schema_version!r}"
            ) from exc
        if major > SUPPORTED_SCHEMA_MAJOR:
            raise _UnsupportedCatalogVersion(
                f"Official library catalog schema_version {schema_version} is newer "
                "than this Jarvis supports; please upgrade Jarvis-HEP."
            )

    projects = payload.get("projects")
    if not isinstance(projects, list):
        raise OfficialCatalogError(
            "Official Jarvis library metadata is missing the 'projects' list."
        )

    normalized = []
    for item in projects:
        project = _normalize_project_entry(item)
        if project is None:
            raise OfficialCatalogError("Each catalog project must be an object with a name.")
        normalized.append(project)

    normalized.sort(key=lambda entry: entry["name"].lower())

    return {
        "library_name": str(payload.get("library_name") or DEFAULT_OFFICIAL_LIBRARY_NAME),
        "schema_version": schema_version if schema_version is not None else 1,
        "projects": normalized,
    }


def _fetch_catalog(index_url: str, timeout_sec: float, *, cache_bust: bool) -> dict:
    payload = _read_catalog_from_url(index_url, timeout_sec, cache_bust=cache_bust)
    catalog = _normalize_catalog(payload)
    _write_user_cache_catalog(_catalog_cache_path(index_url), payload)
    return catalog


def load_official_project_catalog(
    index_url: str | None = None,
    *,
    timeout_sec: float | None = None,
) -> dict:
    url = _effective_index_url(index_url)
    try:
        return _fetch_catalog(url, _coerce_timeout(timeout_sec), cache_bust=False)
    except _UnsupportedCatalogVersion:
        raise  # Keep the explicit upgrade diagnostic for newer catalogs.
    except OfficialCatalogError:
        cached = _read_user_cache_catalog(_catalog_cache_path(url))
        if cached is not None:
            return cached
        if url != DEFAULT_OFFICIAL_LIBRARY_INDEX_URL:
            raise
        return _normalize_catalog(_read_packaged_catalog())


def refresh_official_project_catalog(
    index_url: str | None = None,
    *,
    timeout_sec: float | None = None,
) -> dict:
    """Refresh the selected index without falling back to cached metadata."""
    return _fetch_catalog(
        _effective_index_url(index_url), _coerce_timeout(timeout_sec), cache_bust=True,
    )


def official_projects_match(left: list[dict], right: list[dict]) -> bool:
    """Return True when two project lists describe the same catalog entries."""
    return _projects_fingerprint(left) == _projects_fingerprint(right)


def _projects_fingerprint(projects: list[dict]) -> str:
    rows = [
        (
            str(project.get("name") or ""),
            str(project.get("archive_url") or ""),
            str(project.get("summary") or ""),
            str(project.get("access") or ""),
            bool(project.get("requires_key")),
            str(project.get("entrypoint") or ""),
        )
        for project in projects
    ]
    rows.sort(key=lambda row: row[0].lower())
    return json.dumps(rows, ensure_ascii=False)


def list_official_projects(index_url: str | None = None) -> list[dict]:
    catalog = load_official_project_catalog(index_url=index_url)
    return list(catalog["projects"])


def _find_official_project(catalog: dict, project_name: str) -> dict:
    name = str(project_name or "").strip()
    if not name:
        raise OfficialProjectNotFoundError("Missing official project name.")

    for project in catalog.get("projects") or []:
        if str(project.get("name") or "").lower() == name.lower():
            return project

    raise OfficialProjectNotFoundError(
        f"Official project not found in the official Jarvis library: {name}"
    )


def get_official_project(project_name: str, index_url: str | None = None) -> dict:
    catalog = load_official_project_catalog(index_url=index_url)
    return _find_official_project(catalog, project_name)


def format_project_list_table(projects: list[dict]) -> str:
    """Plain-text project table for non-Rich consumers (shows key requirements)."""
    headers = ("Name", "Access", "Key", "Category", "Summary")
    rows: list[tuple[str, str, str, str, str]] = []
    for project in projects:
        access = str(project.get("access") or "public")
        needs_key = bool(project.get("requires_key"))
        key_label = "required" if needs_key else "no"
        rows.append(
            (
                str(project.get("name") or ""),
                access,
                key_label,
                str(project.get("category") or "-"),
                str(project.get("summary") or ""),
            )
        )
    if not rows:
        return "No verified projects are listed in the official library."

    widths = [len(h) for h in headers]
    for row in rows:
        for idx, cell in enumerate(row):
            widths[idx] = max(widths[idx], min(len(cell), 48 if idx == 4 else 24))

    def fmt_row(cells: tuple[str, ...] | list[str]) -> str:
        parts = []
        for idx, cell in enumerate(cells):
            text = cell if len(cell) <= widths[idx] else cell[: widths[idx] - 1] + "…"
            parts.append(f"{text:<{widths[idx]}}")
        return "  ".join(parts)

    lines = [
        fmt_row(headers),
        "  ".join("-" * w for w in widths),
        *[fmt_row(row) for row in rows],
        "",
        "Key: required → fetch needs --key or "
        f"{PROJECT_FETCH_KEY_ENV}; no → open download.",
    ]
    return "\n".join(lines)


def _progress_wanted(progress: bool | None) -> bool:
    if progress is not None:
        return bool(progress)
    try:
        if not sys.stderr.isatty():
            return False
    except Exception:
        return False
    term = str(os.environ.get("TERM") or "").strip().lower()
    return term not in {"", "dumb", "unknown"}


def _archive_filename(archive_url: str) -> str:
    name = os.path.basename(unquote(urlparse(archive_url).path or ""))
    return name or "archive"


def _file_url_path(archive_url: str) -> str | None:
    parsed = urlparse(archive_url)
    if parsed.scheme != "file":
        return None
    path = unquote(parsed.path or "")
    if os.path.isfile(path):
        return path
    return None


def _response_content_length(response: Any, archive_url: str) -> int | None:
    headers = getattr(response, "headers", None)
    raw = None
    if headers is not None:
        try:
            raw = headers.get("Content-Length")
        except Exception:
            raw = None
    if raw is not None:
        try:
            size = int(raw)
            if size > 0:
                return size
        except (TypeError, ValueError):
            pass
    path = _file_url_path(archive_url)
    if path is not None:
        try:
            size = os.path.getsize(path)
        except OSError:
            return None
        if size > 0:
            return size
    return None


class _FetchDownloadUI:
    """Transient Rich panel + byte bar for ``Jarvis project fetch``."""

    def __init__(
        self,
        project_name: str,
        archive_url: str,
        *,
        enabled: bool,
        console: Any | None = None,
    ) -> None:
        self.project_name = project_name
        self.archive_name = _archive_filename(archive_url)
        self.enabled = enabled
        self._console = console
        self._live: Any = None
        self._progress: Any = None
        self._task_id: Any = None
        self.last_done = 0
        self.last_total: int | None = None

    def __enter__(self) -> "_FetchDownloadUI":
        if not self.enabled:
            return self
        from rich import box
        from rich.console import Console
        from rich.live import Live
        from rich.panel import Panel
        from rich.progress import (
            BarColumn,
            DownloadColumn,
            Progress,
            SpinnerColumn,
            TaskProgressColumn,
            TextColumn,
            TimeRemainingColumn,
            TransferSpeedColumn,
        )

        console = self._console or Console(stderr=True, highlight=False)
        accent = _FETCH_ACCENT
        self._progress = Progress(
            SpinnerColumn(style=f"bold {accent}"),
            TextColumn(f"[bold {accent}]{{task.description}}"),
            BarColumn(
                bar_width=None,
                style="grey37",
                complete_style=f"bold {accent}",
                finished_style="bold green",
                pulse_style=accent,
            ),
            TaskProgressColumn(),
            DownloadColumn(binary_units=True),
            TransferSpeedColumn(),
            TimeRemainingColumn(compact=True),
            auto_refresh=False,
            expand=True,
            console=console,
        )
        self._task_id = self._progress.add_task(
            f"Connecting  {self.archive_name}",
            total=None,
        )
        panel = Panel(
            self._progress,
            title=(
                f"[bold]Jarvis project fetch[/] [dim]·[/] "
                f"[bold {accent}]{self.project_name}[/]"
            ),
            subtitle="[dim]official library[/]",
            box=box.ROUNDED,
            border_style=accent,
            padding=(0, 1),
        )
        self._live = Live(
            panel,
            console=console,
            refresh_per_second=16,
            transient=True,
        )
        self._live.start(refresh=True)
        return self

    def __exit__(self, exc_type: Any, exc: Any, tb: Any) -> bool:
        if self._live is None:
            return False
        try:
            if (
                exc is None
                and self._progress is not None
                and self._task_id is not None
            ):
                total = self.last_total or self.last_done or 1
                self._progress.update(
                    self._task_id,
                    description=f"Downloaded  {self.archive_name}",
                    completed=total,
                    total=total,
                )
                self._live.refresh()
        finally:
            self._live.stop()
        return False

    def on_bytes(self, done: int, total: int | None) -> None:
        self.last_done = done
        if total and total > 0:
            self.last_total = total
        if self._progress is None or self._task_id is None:
            return
        description = (
            f"Download  {self.archive_name}"
            if done
            else f"Connecting  {self.archive_name}"
        )
        kwargs: dict[str, Any] = {"completed": done, "description": description}
        if self.last_total:
            kwargs["total"] = self.last_total
        self._progress.update(self._task_id, **kwargs)
        self._live.refresh()


def _download_archive(
    archive_url: str,
    target_path: str,
    timeout_sec: float,
    *,
    on_bytes: Callable[[int, int | None], None] | None = None,
) -> int:
    parsed = urlparse(archive_url)
    if parsed.scheme not in {"https", "http", "file"}:
        raise OfficialProjectFetchError(
            f"Unsupported archive URL scheme: {parsed.scheme or '<none>'}"
        )

    downloaded = 0
    try:
        with urlopen(archive_url, timeout=timeout_sec) as response, open(
            target_path, "wb"
        ) as handle:
            total = _response_content_length(response, archive_url)
            if on_bytes is not None:
                on_bytes(0, total)
            while True:
                chunk = response.read(_DOWNLOAD_CHUNK_SIZE)
                if not chunk:
                    break
                handle.write(chunk)
                downloaded += len(chunk)
                if on_bytes is not None:
                    on_bytes(downloaded, total)
    except OfficialProjectFetchError:
        raise
    except Exception as exc:
        raise OfficialProjectFetchError(
            f"Cannot download project archive: {archive_url} ({exc})"
        ) from exc
    return downloaded


def _download_official_archive(
    project: dict,
    archive_path: str,
    timeout_sec: float,
    *,
    progress: bool | None,
    progress_console: Any | None,
) -> None:
    archive_url = str(project.get("archive_url") or "").strip()
    if not archive_url:
        raise OfficialProjectFetchError(
            f"No archive_url configured for official project: {project['name']}"
        )
    with _FetchDownloadUI(
        project["name"],
        archive_url,
        enabled=_progress_wanted(progress),
        console=progress_console,
    ) as download_ui:
        _download_archive(
            archive_url,
            archive_path,
            timeout_sec=timeout_sec,
            on_bytes=download_ui.on_bytes if download_ui.enabled else None,
        )


def _ensure_fetch_key(project: dict, key: str | None) -> bool:
    requires_key = bool(project.get("requires_key"))
    if not requires_key:
        return False
    from jarvishep2.project_crypto import resolve_fetch_key

    if resolve_fetch_key(key):
        return True
    hint = project.get("encryption_hint") or ""
    msg = (
        f"Project '{project['name']}' is restricted. Fetch with:\n"
        f"  Jarvis project fetch {project['name']} --key YOUR_KEY\n"
        f"or set {PROJECT_FETCH_KEY_ENV}."
    )
    if hint:
        msg += f"\nKey hint: {hint}"
    raise OfficialProjectFetchError(msg)


def _is_within_directory(base: str, target: str) -> bool:
    base_real = os.path.realpath(base)
    target_real = os.path.realpath(target)
    if base_real == target_real:
        return True
    return target_real.startswith(base_real + os.sep)


def _safe_extract_tar(archive_path: str, destination: str) -> None:
    with tarfile.open(archive_path, "r:*") as tf:
        for member in tf.getmembers():
            member_path = os.path.join(destination, member.name)
            if not _is_within_directory(destination, member_path):
                raise OfficialProjectFetchError(
                    f"Unsafe archive path encountered: {member.name}"
                )
            if member.islnk() or member.issym():
                raise OfficialProjectFetchError(
                    f"Symbolic links are not allowed in official project archives: {member.name}"
                )
        try:
            tf.extractall(destination, filter="data")
        except TypeError:
            tf.extractall(destination)


def _safe_extract_zip(archive_path: str, destination: str) -> None:
    with zipfile.ZipFile(archive_path, "r") as zf:
        for name in zf.namelist():
            member_path = os.path.join(destination, name)
            if not _is_within_directory(destination, member_path):
                raise OfficialProjectFetchError(
                    f"Unsafe archive path encountered: {name}"
                )
        zf.extractall(destination)


def _extract_archive(archive_path: str, destination: str) -> None:
    if tarfile.is_tarfile(archive_path):
        _safe_extract_tar(archive_path, destination)
        return
    if zipfile.is_zipfile(archive_path):
        _safe_extract_zip(archive_path, destination)
        return
    raise OfficialProjectFetchError(
        "Unsupported archive format. Expected tar/zip (or encrypted openssl blob)."
    )


def _resolve_archive_project_root(extract_root: str, project: dict) -> str:
    archive_root = str(project.get("archive_root") or "").strip()
    # "." means "auto-detect" (not literal extract_root), matching public catalog entries.
    if archive_root and archive_root not in {".", "./"}:
        candidate = os.path.join(extract_root, archive_root)
        if os.path.isdir(candidate):
            return candidate
        raise OfficialProjectFetchError(
            f"Configured archive_root not found for project {project['name']}: {archive_root}"
        )

    direct_name_root = os.path.join(extract_root, project["name"])
    if os.path.isdir(direct_name_root):
        return direct_name_root

    top_entries = sorted(
        entry
        for entry in os.listdir(extract_root)
        if entry not in {".", "..", "__MACOSX"}
    )
    top_dirs = [
        entry for entry in top_entries if os.path.isdir(os.path.join(extract_root, entry))
    ]
    if len(top_dirs) == 1:
        return os.path.join(extract_root, top_dirs[0])

    if os.path.exists(os.path.join(extract_root, ".jarvis-project.json")):
        return extract_root

    raise OfficialProjectFetchError(
        "Cannot locate project root in archive. "
        "The official Jarvis library metadata must set archive_root."
    )


def _install_fetched_project(source: str, target: str) -> None:
    # Stage on the destination filesystem so the final rename is atomic.
    with tempfile.TemporaryDirectory(dir=os.path.dirname(target), prefix=".jarvis-fetch-") as tmp:
        staged = os.path.join(tmp, "project")
        shutil.copytree(source, staged)
        try:
            if os.name == "nt":
                # On Windows rename already refuses an existing destination.
                os.rename(staged, target)
                return
            # POSIX rename can replace an existing empty directory. Claim the name first.
            os.mkdir(target, mode=0o700)
        except FileExistsError as exc:
            raise OfficialProjectFetchError(f"Target directory already exists: {target}") from exc
        try:
            os.replace(staged, target)
        except BaseException:
            # Only our own empty reservation needs cleanup.
            with suppress(OSError):
                os.rmdir(target)
            raise


def fetch_official_project(
    project_name: str,
    target_dir: str | None = None,
    *,
    index_url: str | None = None,
    timeout_sec: float | None = None,
    key: str | None = None,
    progress: bool | None = None,
    progress_console: Any | None = None,
) -> OfficialProjectFetchReport:
    project = get_official_project(project_name, index_url=index_url)
    archive_url = str(project.get("archive_url") or "").strip()
    if not archive_url:
        raise OfficialProjectFetchError(
            f"No archive_url configured for official project: {project['name']}"
        )

    requires_key = _ensure_fetch_key(project, key)

    resolved_target = (
        os.path.abspath(os.path.join(os.getcwd(), project["name"]))
        if target_dir is None
        else os.path.abspath(os.path.expanduser(str(target_dir)))
    )
    if os.path.lexists(resolved_target):
        raise OfficialProjectFetchError(
            f"Target directory already exists: {resolved_target}"
        )

    target_parent = os.path.dirname(resolved_target)
    if target_parent:
        os.makedirs(target_parent, exist_ok=True)

    timeout = _coerce_timeout(timeout_sec)
    plain_tmp: str | None = None

    try:
        with tempfile.TemporaryDirectory() as tmpdir:
            archive_path = os.path.join(tmpdir, "official_project.archive")
            extract_root = os.path.join(tmpdir, "extract")
            os.makedirs(extract_root, exist_ok=True)

            try:
                _download_official_archive(
                    project,
                    archive_path,
                    timeout_sec=timeout,
                    progress=progress,
                    progress_console=progress_console,
                )
            except OfficialProjectFetchError as download_exc:
                # Stale catalog JSON often points at a retired GitHub release
                # asset (HTTP 404). Refresh once, then retry the download.
                try:
                    catalog = refresh_official_project_catalog(
                        index_url=index_url,
                        timeout_sec=timeout,
                    )
                except OfficialCatalogError:
                    raise download_exc
                project = _find_official_project(catalog, project["name"])
                requires_key = _ensure_fetch_key(project, key)
                print(
                    "[Jarvis] Download failed; refreshed official library "
                    "catalog, retrying...",
                    file=sys.stderr,
                )
                _download_official_archive(
                    project,
                    archive_path,
                    timeout_sec=timeout,
                    progress=progress,
                    progress_console=progress_console,
                )
            try:
                plain_path = maybe_decrypt_archive(
                    archive_path,
                    requires_key=requires_key,
                    encryption_scheme=str(project.get("encryption_scheme") or "none"),
                    key=key,
                )
            except ProjectCryptoError as exc:
                raise OfficialProjectFetchError(str(exc)) from exc

            if plain_path != archive_path:
                plain_tmp = plain_path
            _extract_archive(plain_path, extract_root)
            # Notices name resolved paths; resolve the root too so the prefix
            # swap below works when the temp dir is behind a symlink (macOS).
            source_root = os.path.realpath(_resolve_archive_project_root(extract_root, project))
            from jarvishep2.project_samplers import inspect_packaged_samplers
            sampler_notices = inspect_packaged_samplers(source_root)
            _install_fetched_project(source_root, resolved_target)
            for notice in sampler_notices:
                print(f"[Jarvis] {notice.replace(source_root, resolved_target)}")
    except (OfficialProjectFetchError, OfficialProjectNotFoundError):
        raise
    except Exception as exc:
        raise OfficialProjectFetchError(
            f"Failed to fetch official project '{project['name']}': {exc}"
        ) from exc
    finally:
        if plain_tmp and os.path.isfile(plain_tmp):
            try:
                os.unlink(plain_tmp)
            except OSError:
                pass

    return OfficialProjectFetchReport(
        project_name=project["name"],
        target_dir=resolved_target,
        entrypoint=project.get("entrypoint") or "",
        access=str(project.get("access") or "public"),
        required_key=requires_key,
    )


__all__ = [
    "DEFAULT_OFFICIAL_LIBRARY_INDEX_URL",
    "OFFICIAL_LIBRARY_INDEX_ENV",
    "PROJECT_FETCH_KEY_ENV",
    "OfficialCatalogError",
    "OfficialLibraryError",
    "OfficialProjectFetchError",
    "OfficialProjectFetchReport",
    "OfficialProjectNotFoundError",
    "fetch_official_project",
    "format_project_list_table",
    "get_official_project",
    "list_official_projects",
    "load_official_project_catalog",
    "official_projects_match",
    "refresh_official_project_catalog",
]
