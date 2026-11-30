"""Execution engine for EBOV figure recipes.

The runner never modifies the analysis scripts.  It supports two
reproduction strategies:

1. **Workspace reproduction**.  A disposable workspace is built under
   ``outputs/<recipe>/``.  The workspace contains symlinks to input
   directories and real output directories.

2. **In-place reproduction** (used for standalone scripts in ``scripts/panels/``).
   These scripts write to ``scripts/outputs/<recipe>/``.

3. **Custom-data reproduction** – create a temporary workspace, copy the script,
   and rewrite top-level ``root``/``ROOT``/``TABS`` style path variables so the
   script reads from ``--data-dir`` and writes to ``--output-dir``.
"""
from __future__ import annotations

import fnmatch
import os
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import Iterable

from .config import DEFAULT_OUTPUT_ROOT, PACKAGE_ROOT


class RecipeRunner:
    """Run a single recipe.

    Parameters
    ----------
    recipe
        Recipe dictionary (see :mod:`recipes`).
    data_dir
        Directory to use as the data root.  ``None`` means use the built-in
        defaults.
    output_dir
        Directory to write outputs to.  ``None`` means use the built-in default.
    verbose
        Forward underlying script stdout/stderr to the terminal.
    """

    def __init__(
        self,
        recipe: dict,
        data_dir: Path | None = None,
        output_dir: Path | None = None,
        verbose: bool = False,
    ) -> None:
        self.recipe = recipe
        self.data_dir = data_dir
        self.output_dir = output_dir
        self.verbose = verbose

    def run(self) -> Path:
        """Execute the recipe and return the primary output path."""
        steps = self.recipe.get("steps")
        if not steps:
            steps = [self._step_from_recipe(self.recipe)]
        if not steps:
            raise ValueError(f"Recipe {self.recipe['name']} has no steps")

        if (self.data_dir is not None or self.output_dir is not None) and not self.recipe.get(
            "supports_custom_data", False
        ):
            raise RuntimeError(
                f"Recipe {self.recipe['name']} does not support custom data/output directories. "
                "Omit --data-dir and --output-dir to reproduce with built-in defaults."
            )

        last_output: Path | None = None
        for step in steps:
            last_output = self._run_step(step)
        if last_output is None:
            raise RuntimeError("Recipe produced no output")
        return last_output

    def _step_from_recipe(self, recipe: dict) -> dict:
        return {
            "script": recipe["script"],
            "cwd": recipe.get("cwd", Path(recipe["script"]).parent),
            "path_replacements": recipe.get("path_replacements", {}),
            "default_data_dir": recipe.get("default_data_dir"),
            "default_output_dir": recipe.get("default_output_dir"),
            "root_dir": recipe.get("root_dir"),
            "siblings": recipe.get("siblings", []),
            "extra_roots": recipe.get("extra_roots", []),
            "seed_outputs": recipe.get("seed_outputs", []),
            "supports_custom_data": recipe.get("supports_custom_data", False),
            "computed_output": recipe.get("computed_output", False),
        }

    def _run_step(self, step: dict) -> Path:
        script = Path(step["script"])
        if not script.exists():
            raise FileNotFoundError(f"Source script not found: {script}")

        if self.data_dir is not None or self.output_dir is not None:
            return self._run_custom(step, script)

        use_workspace = step.get("workspace_mode")
        if use_workspace is None:
            # Standalone panel scripts manage their own output paths.
            use_workspace = "/panels/" not in str(script)
        if use_workspace:
            return self._run_workspace(step, script)
        return self._run_inplace(step, script)

    def _run_inplace(self, step: dict, script: Path) -> Path:
        """Run a panel script from a temporary copy so the source file is never edited.

        Path replacements (e.g. per-panel output directories) are applied to the
        temporary copy; the script under ``scripts/panels/`` stays unchanged.
        """
        data_dir = self.data_dir or (Path(step["default_data_dir"]) if step.get("default_data_dir") else None)
        output_dir = self.output_dir or (Path(step["default_output_dir"]) if step.get("default_output_dir") else None)

        replacements = dict(step.get("path_replacements", {}))
        for key in list(replacements.keys()):
            val = replacements[key]
            if data_dir is not None:
                val = val.replace("{DATA_DIR}", str(data_dir))
            if output_dir is not None:
                val = val.replace("{OUTPUT_DIR}", str(output_dir))
            replacements[key] = val

        with tempfile.TemporaryDirectory(prefix="ebov_fig_") as tmp:
            tmp_path = Path(tmp)
            shim = tmp_path / script.name
            shutil.copy2(script, shim)
            # Copy explicitly declared siblings plus any local Python modules the script imports.
            copied = {shim.name}
            for sibling in step.get("siblings", []):
                src = Path(sibling)
                if src.exists():
                    copied.add(src.name)
                    if src.is_dir():
                        shutil.copytree(src, tmp_path / src.name, dirs_exist_ok=True)
                    else:
                        shutil.copy2(src, tmp_path / src.name)
            for local in script.parent.glob("*.py"):
                if local.name not in copied:
                    shutil.copy2(local, tmp_path / local.name)

            self._patch_all_scripts(tmp_path, replacements)

            # Resolve defaults so every recipe receives explicit environment
            # variables even when the user did not supply --data-dir/--output-dir.
            data_dir = self.data_dir or (Path(step["default_data_dir"]) if step.get("default_data_dir") else None)
            output_dir = self.output_dir or (Path(step["default_output_dir"]) if step.get("default_output_dir") else None)
            root_dir = self.data_dir
            if root_dir is None and step.get("root_dir"):
                root_dir = Path(step["root_dir"])

            env = os.environ.copy()
            env["EBOV_PACKAGE_ROOT"] = str(PACKAGE_ROOT)
            env["EBOV_FIG_RECIPE"] = self.recipe["name"]
            env["EBOV_FIG_MODE"] = "inplace"
            if data_dir is not None:
                env["EBOV_FIG_DATA_DIR"] = str(data_dir)
                env["EBOV_DATA_DIR"] = str(data_dir)
            if output_dir is not None:
                env["EBOV_FIG_OUTPUT_DIR"] = str(output_dir)
                env["EBOV_OUTPUT_DIR"] = str(output_dir)
            if root_dir is not None:
                env["EBOV_FIG_ROOT_DIR"] = str(root_dir)

            cmd = self._default_cmd(shim, step)
            self._exec(cmd, cwd=tmp_path, env=env)

        return Path(self.recipe["output"])

    def _run_workspace(self, step: dict, script: Path) -> Path:
        """Run a script in a disposable workspace so original outputs are untouched."""
        project_root = Path(step.get("project_root", str(script.parent.parent))).resolve()
        workspace = DEFAULT_OUTPUT_ROOT / self.recipe["name"]
        shutil.rmtree(workspace, ignore_errors=True)
        extra_root_map = self._prepare_workspace(
            project_root,
            workspace,
            script,
            step.get("siblings", []),
            step.get("extra_roots", []),
            step.get("seed_outputs", []),
        )

        # Patch any hard-coded project root so scripts that use absolute paths
        # write into the workspace instead of the original tree.  Also patch
        # additional roots the script sources or references.
        data_dir = self.data_dir or (Path(step["default_data_dir"]) if step.get("default_data_dir") else None)
        output_dir = self.output_dir or (Path(step["default_output_dir"]) if step.get("default_output_dir") else None)

        replacements: dict[str, str] = {str(project_root): str(workspace)}
        replacements.update(extra_root_map)
        replacements.update(step.get("path_replacements", {}))
        for key in list(replacements.keys()):
            val = replacements[key]
            if data_dir is not None:
                val = val.replace("{DATA_DIR}", str(data_dir))
            if output_dir is not None:
                val = val.replace("{OUTPUT_DIR}", str(output_dir))
            replacements[key] = val.replace("{WORKSPACE}", str(workspace))

        self._patch_all_scripts(workspace / "scripts", replacements)

        copied_script = workspace / "scripts" / script.name

        env = os.environ.copy()
        env["EBOV_PACKAGE_ROOT"] = str(PACKAGE_ROOT)
        env["EBOV_FIG_RECIPE"] = self.recipe["name"]
        env["EBOV_FIG_MODE"] = "workspace"
        if data_dir is not None:
            env["EBOV_FIG_DATA_DIR"] = str(data_dir)
            env["EBOV_DATA_DIR"] = str(data_dir)
        if output_dir is not None:
            env["EBOV_FIG_OUTPUT_DIR"] = str(output_dir)
            env["EBOV_OUTPUT_DIR"] = str(output_dir)

        cmd = self._default_cmd(copied_script, step)
        self._exec(cmd, cwd=workspace / "scripts", env=env)

        self._prune_workspace_outputs(workspace)

        # Map the declared output path from the original project root to the workspace.
        orig_output = Path(self.recipe["output"]).resolve()
        rel = orig_output.relative_to(project_root)
        return workspace / rel

    def _prepare_workspace(
        self,
        project_root: Path,
        workspace: Path,
        script: Path,
        siblings: list[str],
        extra_roots: list[str],
        seed_outputs: list[str],
    ) -> dict[str, str]:
        """Build a workspace: symlink inputs, copy the script + siblings, real output dirs.

        ``seed_outputs`` are files/directories copied into the workspace ``figs/``
        directory before the script runs; they serve as inputs for compositing
        scripts and are pruned after the run unless they match ``keep_outputs``.

        Returns a mapping from extra-root absolute paths to their workspace
        subdirectories so callers can patch those references in copied scripts.
        """
        workspace.mkdir(parents=True, exist_ok=True)
        scripts_dir = workspace / "scripts"
        scripts_dir.mkdir(exist_ok=True)
        sibling_names = {Path(s).name for s in siblings}
        output_names = {"figs", "exports", "outputs"}
        copy_output_names = {"tables"}  # both input and output; keep a private copy

        # If the target script does not live directly under project_root/scripts,
        # copy it into the workspace scripts directory now.  This supports recipes
        # whose scripts are in sibling directories such as panels/.
        script_dest = scripts_dir / script.name
        if not script_dest.exists():
            shutil.copy2(script, script_dest)

        for item in sorted(project_root.iterdir()):
            dest = workspace / item.name
            if item.name == "scripts":
                for child in sorted(item.iterdir()):
                    child_dest = scripts_dir / child.name
                    if child.name == script.name or child.name in sibling_names:
                        if child.is_dir():
                            shutil.copytree(child, child_dest, dirs_exist_ok=True)
                        else:
                            shutil.copy2(child, child_dest)
                    elif not child_dest.exists():
                        if child.is_dir():
                            child_dest.symlink_to(child.resolve(), target_is_directory=True)
                        else:
                            child_dest.symlink_to(child.resolve())
            elif item.name in output_names:
                dest.mkdir(exist_ok=True)
            elif item.name in copy_output_names:
                dest.mkdir(exist_ok=True)
                if item.is_dir():
                    shutil.copytree(item, dest, dirs_exist_ok=True, symlinks=True)
            elif item.is_dir():
                if not dest.exists():
                    dest.symlink_to(item.resolve(), target_is_directory=True)
            else:
                if not dest.exists():
                    dest.symlink_to(item.resolve())

        # Copy sibling scripts that live outside the project root.
        for src_str in siblings:
            src = Path(src_str)
            if not src.exists():
                continue
            child_dest = scripts_dir / src.name
            if child_dest.exists():
                continue
            if src.is_dir():
                shutil.copytree(src, child_dest, dirs_exist_ok=True)
            else:
                shutil.copy2(src, child_dest)

        for src_str in seed_outputs:
            src = Path(src_str)
            if not src.exists():
                continue
            # Preserve the source path relative to the project root so scripts
            # find inputs at the expected nested locations.
            try:
                rel = src.relative_to(project_root)
            except ValueError:
                rel = Path("figs") / src.name
            dest = workspace / rel
            dest.parent.mkdir(parents=True, exist_ok=True)
            if src.is_dir():
                shutil.copytree(src, dest, dirs_exist_ok=True)
            else:
                shutil.copy2(src, dest)

        extra_root_map: dict[str, str] = {}
        for root_str in extra_roots:
            root = Path(root_str).resolve()
            if not root.is_dir():
                continue
            sub = workspace / root.name
            sub.mkdir(parents=True, exist_ok=True)
            for item in sorted(root.iterdir()):
                dest = sub / item.name
                if item.name in output_names:
                    dest.mkdir(exist_ok=True)
                elif item.is_dir():
                    if not dest.exists():
                        dest.symlink_to(item.resolve(), target_is_directory=True)
                else:
                    if not dest.exists():
                        dest.symlink_to(item.resolve())
            extra_root_map[str(root)] = str(sub)
        return extra_root_map

    def _patch_all_scripts(self, scripts_dir: Path, replacements: dict[str, str]) -> None:
        """Apply path replacements to every copied script file under scripts_dir.

        Symlinks are skipped so the original project scripts are never modified.
        """
        for root, _dirs, files in os.walk(scripts_dir, followlinks=False):
            for name in files:
                path = Path(root) / name
                if path.is_symlink() or path.suffix.lower() not in {".r", ".py"}:
                    continue
                patched = self._patch_script(path.read_text(encoding="utf-8"), replacements)
                path.write_text(patched, encoding="utf-8")

    def _prune_workspace_outputs(self, workspace: Path) -> None:
        """Remove non-final files from workspace output directories.

        Output directories may be seeded into the workspace so scripts can
        use already generated panels as inputs. After the run, only the
        listed panel outputs (and any explicitly listed extras) are kept.

        Directory symlinks are never followed, so the original project tree is
        never touched.
        """
        keep = self.recipe.get("keep_outputs")
        if not keep:
            output_file = Path(self.recipe["output"])
            keep = [f"{output_file.stem}.*"]

        output_names = {"figs", "exports", "outputs"}
        pruned_files = 0
        pruned_dirs = 0
        output_dirs: list[Path] = []

        for root, _dirs, files in os.walk(workspace, followlinks=False):
            root_path = Path(root)
            if root_path.name not in output_names:
                continue
            output_dirs.append(root_path)
            for name in files:
                path = root_path / name
                if path.is_symlink():
                    continue
                if any(fnmatch.fnmatch(name, pat) for pat in keep):
                    continue
                path.unlink()
                pruned_files += 1

        for out_dir in output_dirs:
            for root, _dirs, _files in os.walk(out_dir, topdown=False, followlinks=False):
                root_path = Path(root)
                if root_path == out_dir:
                    continue
                if root_path.is_symlink():
                    continue
                if root_path.is_dir() and not any(root_path.iterdir()):
                    root_path.rmdir()
                    pruned_dirs += 1

        if self.verbose and (pruned_files or pruned_dirs):
            print(f"[EBOV] pruned {pruned_files} non-final output file(s) and {pruned_dirs} empty dir(s)")

    def _run_custom(self, step: dict, script: Path) -> Path:
        """Run a shimmed copy of the script against custom paths."""
        data_dir = self.data_dir or step.get("default_data_dir") or script.parent
        output_dir = self.output_dir or step.get("default_output_dir") or script.parent
        if self.recipe.get("computed_output") and self.output_dir is not None and self.output_dir != data_dir:
            raise RuntimeError(
                "This recipe computes output paths relative to the data root. "
                "Use --data-dir only, or set --output-dir to the same directory as --data-dir."
            )
        output_dir.mkdir(parents=True, exist_ok=True)

        replacements: dict[str, str] = {}
        if step.get("default_data_dir"):
            replacements[str(step["default_data_dir"])] = str(data_dir)
        if step.get("default_output_dir"):
            replacements[str(step["default_output_dir"])] = str(output_dir)
        replacements.update(step.get("path_replacements", {}))

        # Expand template placeholders used in recipes.
        for key in list(replacements.keys()):
            val = replacements[key]
            val = val.replace("{DATA_DIR}", str(data_dir)).replace("{OUTPUT_DIR}", str(output_dir))
            replacements[key] = val

        with tempfile.TemporaryDirectory(prefix="ebov_fig_") as tmp:
            shim = Path(tmp) / script.name
            patched = self._patch_script(script.read_text(encoding="utf-8"), replacements)
            shim.write_text(patched, encoding="utf-8")

            # Some scripts source sibling files; copy those into the temp dir.
            for sibling in step.get("siblings", []):
                src = Path(sibling)
                if src.exists():
                    shutil.copy2(src, Path(tmp) / src.name)

            env = os.environ.copy()
            env["EBOV_PACKAGE_ROOT"] = str(PACKAGE_ROOT)
            env["EBOV_FIG_RECIPE"] = self.recipe["name"]
            env["EBOV_FIG_MODE"] = "custom"
            env["EBOV_FIG_DATA_DIR"] = str(data_dir)
            env["EBOV_DATA_DIR"] = str(data_dir)
            env["EBOV_FIG_OUTPUT_DIR"] = str(output_dir)
            env["EBOV_OUTPUT_DIR"] = str(output_dir)
            root_dir = self.data_dir if self.data_dir is not None else step.get("root_dir")
            if root_dir is not None:
                env["EBOV_FIG_ROOT_DIR"] = str(root_dir)

            cmd = self._default_cmd(shim, step)
            self._exec(cmd, cwd=tmp, env=env)

        relative = self.recipe.get("output_under_data_dir")
        if relative:
            return output_dir / relative
        return output_dir / Path(self.recipe["output"]).name

    def _default_cmd(self, script: Path, step: dict | None = None) -> list[str]:
        suffix = script.suffix.lower()
        if suffix == ".r":
            cmd = ["Rscript", str(script)]
        elif suffix == ".py":
            cmd = [sys.executable, str(script)]
        else:
            raise ValueError(f"Unsupported script type: {suffix}")
        if step:
            cmd.extend(step.get("args", []))
        return cmd

    def _exec(self, cmd: list[str], cwd: str | Path, env: dict[str, str]) -> None:
        if self.verbose:
            print(f"[EBOV] cd {cwd} && {' '.join(cmd)}")
        result = subprocess.run(cmd, cwd=cwd, env=env, capture_output=not self.verbose, text=True)
        if not self.verbose and result.stdout:
            print(result.stdout, end="")
        if not self.verbose and result.stderr:
            print(result.stderr, end="", file=sys.stderr)
        if result.returncode != 0:
            raise RuntimeError(f"Command failed with exit code {result.returncode}: {' '.join(cmd)}")

    @staticmethod
    def _patch_script(source: str, replacements: dict[str, str]) -> str:
        """Apply simple literal path replacements.

        Replacements are applied longest-first so that child paths are patched
        before their parent roots.  The replacement text is treated literally,
        so backslashes and numeric back-references in paths are not interpreted.
        """
        patched = source
        for old in sorted(replacements.keys(), key=len, reverse=True):
            new = replacements[old]
            patched = re.sub(re.escape(old), lambda _m: new, patched)
        return patched


def list_outputs(output_path: Path) -> Iterable[Path]:
    """Yield output files produced by a recipe run."""
    if output_path.is_file():
        yield output_path
    elif output_path.is_dir():
        for ext in ("*.png", "*.pdf", "*.svg", "*.tiff"):
            yield from sorted(output_path.glob(ext))
