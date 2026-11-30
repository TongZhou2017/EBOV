"""Prepare package data files with sub-figure-prefixed names."""
from __future__ import annotations

import shutil
from pathlib import Path

from .config import DEFAULT_DATA_ROOT
from .data_manifest import resolve_manifest, resolve_manifest_group


def _copy_tree(src: Path, dst: Path, overwrite: bool) -> list[Path]:
    """Copy all files from src tree into dst tree, preserving relative paths."""
    created: list[Path] = []
    for p in sorted(src.rglob("*")):
        if not p.is_file():
            continue
        rel = p.relative_to(src)
        target = dst / rel
        if target.exists() and not overwrite:
            created.append(target)
            continue
        target.parent.mkdir(parents=True, exist_ok=True)
        if target.exists():
            target.unlink()
        shutil.copy2(p, target)
        created.append(target)
    return created


def prepare_data(
    recipe_name: str,
    data_root: Path | None = None,
    symlink: bool = False,
    overwrite: bool = False,
    fallback_tables_dir: Path | None = None,
    include_source_tables: bool = False,
) -> list[Path]:
    """Copy/symlink source data files for ``recipe_name`` into the package data directory.

    Parameters
    ----------
    recipe_name
        Sub-figure recipe label.
    data_root
        Root of the package data directory.  Defaults to ``data``.
    symlink
        Create symlinks instead of copies (saves disk space; fragile if sources move).
    overwrite
        Replace existing target files.
    fallback_tables_dir
        If no explicit manifest exists, copy this entire directory tree with
        original names under ``<data_root>/<recipe>/source/``.
    include_source_tables
        Even when an explicit manifest exists, also copy the fallback tables
        directory as ``source/`` so unmapped inputs are available for inspection.

    Returns
    -------
    List of created target paths.
    """
    data_root = data_root or DEFAULT_DATA_ROOT
    manifest = resolve_manifest(recipe_name)
    group_name = resolve_manifest_group(recipe_name)
    created: list[Path] = []

    # Explicit manifest (sub-figure-prefixed names)
    if manifest:
        for source, target_name in manifest:
            src = Path(source)
            if not src.exists():
                raise FileNotFoundError(f"Missing source data file: {src}")
            target_dir = data_root / group_name
            target_dir.mkdir(parents=True, exist_ok=True)
            dst = target_dir / target_name
            if dst.exists() and not overwrite:
                created.append(dst)
                continue
            if dst.exists():
                dst.unlink()
            if symlink:
                dst.symlink_to(src.resolve())
            else:
                shutil.copy2(src, dst)
            created.append(dst)

    # Fallback / full source tables tree
    use_fallback = bool(
        fallback_tables_dir is not None
        and fallback_tables_dir.exists()
        and (not manifest or include_source_tables)
    )
    if use_fallback:
        target_dir = data_root / recipe_name / "source"
        created.extend(_copy_tree(fallback_tables_dir, target_dir, overwrite))

    if not created:
        raise FileNotFoundError(
            f"No source data manifest defined for {recipe_name} and no fallback tables directory found."
        )
    return created


def list_prepared_data(recipe_name: str, data_root: Path | None = None) -> list[Path]:
    """Return files already present in the package data directory for a recipe."""
    data_root = data_root or DEFAULT_DATA_ROOT
    target_dir = data_root / recipe_name
    if not target_dir.exists():
        return []
    return sorted(p for p in target_dir.rglob("*") if p.is_file())
