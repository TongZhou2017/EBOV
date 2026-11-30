"""Command-line interface for figure-panel analysis methods."""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

from . import __version__
from .config import DEFAULT_OUTPUT_ROOT
from .data_manager import DEFAULT_DATA_ROOT, prepare_data
from .data_manifest import resolve_manifest_group
from .recipes import list_figure_groups, list_recipes, resolve_recipe
from .runner import RecipeRunner, list_outputs


def _build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="EBOV",
        description=(
            "Run EBOV figure-panel analysis methods. "
            "Commands are listed by figure; see `EBOV list`."
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  # List commands by figure.
  EBOV list

  # After placing input tables under data/, run a panel.
  EBOV FigS1a
  EBOV Fig2c
  EBOV Fig6c

  # Use a custom data directory.
  EBOV Fig6c --data-dir /path/to/custom/data
        """.strip(),
    )
    parser.add_argument("--version", action="version", version=f"%(prog)s {__version__}")
    subparsers = parser.add_subparsers(dest="command", required=True, help="Analysis command")

    # Special ``list`` subcommand.
    list_parser = subparsers.add_parser("list", help="List analysis commands by figure")
    list_parser.set_defaults(func=_cmd_list)

    # ``prepare-data`` subcommand.
    prep_parser = subparsers.add_parser(
        "prepare-data",
        help="Copy source data files into the package data directory",
    )
    prep_parser.add_argument(
        "recipe",
        choices=list(list_recipes().keys()),
        help="Sub-figure whose source data should be prepared.",
    )
    prep_parser.add_argument(
        "--data-root",
        type=Path,
        default=DEFAULT_DATA_ROOT,
        help=f"Target root for prepared data. Defaults to {DEFAULT_DATA_ROOT}.",
    )
    prep_parser.add_argument(
        "--symlink",
        action="store_true",
        help="Create symlinks instead of copies.",
    )
    prep_parser.add_argument(
        "--overwrite",
        action="store_true",
        help="Overwrite existing target files.",
    )
    prep_parser.add_argument(
        "--include-source",
        action="store_true",
        help="Also copy the full source tables directory as source/ when a manifest exists.",
    )
    prep_parser.add_argument(
        "--no-fallback",
        action="store_true",
        help="Do not copy the source tables directory when no explicit manifest exists.",
    )
    prep_parser.set_defaults(func=_cmd_prepare_data)

    # Dynamic subcommands for each recipe.
    for name, meta in list_recipes().items():
        sub = subparsers.add_parser(name, help=meta["description"])
        sub.add_argument(
            "--data-dir",
            type=Path,
            default=None,
            help="Override the built-in data root directory.",
        )
        sub.add_argument(
            "--output-dir",
            type=Path,
            default=None,
            help="Override the output directory. For recipes with computed output paths this must match --data-dir.",
        )
        sub.add_argument(
            "--verbose", "-v",
            action="store_true",
            help="Forward underlying script stdout/stderr to the terminal.",
        )
        sub.add_argument(
            "--dry-run",
            action="store_true",
            help="Print the recipe details without executing.",
        )
        sub.set_defaults(func=_cmd_run, recipe_name=name)

    return parser


def _cmd_list(_args: argparse.Namespace) -> int:
    recipes = list_recipes()
    print(f"Available recipes ({len(recipes)}), listed by figure:")
    for title, names in list_figure_groups():
        print(f"\n  {title}")
        for name in names:
            print(f"    {name:12s} {recipes[name]['description']}")
    print("\nUse `EBOV <recipe> --help` for per-recipe options.")
    print("Place input tables under data/ as described in INPUTS.md.")
    return 0


def _cmd_prepare_data(args: argparse.Namespace) -> int:
    recipe = resolve_recipe(args.recipe)
    fallback = None
    if not args.no_fallback:
        # default_data_dir lives inside the first step for multi-step recipes.
        steps = recipe.get("steps")
        first_step = steps[0] if isinstance(steps, list) and steps else recipe
        default_data_dir = first_step.get("default_data_dir") if isinstance(first_step, dict) else None
        if default_data_dir is None:
            default_data_dir = recipe.get("default_data_dir")
        if default_data_dir:
            candidate = Path(default_data_dir) / "tables"
            if candidate.exists():
                fallback = candidate
    try:
        created = prepare_data(
            args.recipe,
            data_root=args.data_root,
            symlink=args.symlink,
            overwrite=args.overwrite,
            fallback_tables_dir=fallback,
            include_source_tables=args.include_source,
        )
    except Exception as exc:  # noqa: BLE001
        print(f"Error: {exc}", file=sys.stderr)
        return 1

    group = resolve_manifest_group(args.recipe)
    target_root = args.data_root / group
    print(f"[EBOV] Prepared {len(created)} data file(s) under {target_root}:")
    for path in created:
        tag = "(link)" if path.is_symlink() else "(copy)"
        rel = path.relative_to(target_root)
        print(f"  {tag} {rel}")
    return 0


def _cmd_run(args: argparse.Namespace) -> int:
    recipe = resolve_recipe(args.recipe_name)

    output_dir = args.output_dir
    if output_dir is None and args.data_dir is not None:
        # When only --data-dir is supplied, write outputs back into the custom
        # data tree (the natural location for recipes with computed paths).
        output_dir = args.data_dir

    if args.dry_run:
        print(f"Recipe: {recipe['name']}")
        print(f"Description: {recipe['description']}")
        print(f"Supports custom data: {recipe.get('supports_custom_data', False)}")
        steps = recipe.get("steps")
        if not steps:
            steps = [{"script": recipe["script"]}]
        # Predict where the output will actually land.
        primary_step = steps[0]
        script = Path(primary_step["script"])
        use_workspace = primary_step.get("workspace_mode")
        if use_workspace is None:
            # Standalone panel scripts run in-place; everything else uses a workspace.
            use_workspace = "/panels/" not in str(script)
        if args.data_dir or args.output_dir:
            print(f"Primary output: {recipe['output']}")
        elif use_workspace:
            project_root = Path(primary_step.get("project_root", str(script.parent.parent))).resolve()
            workspace = DEFAULT_OUTPUT_ROOT / recipe["name"]
            orig_output = Path(recipe["output"]).resolve()
            rel = orig_output.relative_to(project_root)
            print(f"Primary output: {workspace / rel}")
        else:
            print(f"Primary output: {recipe['output']}")
        for i, step in enumerate(steps, 1):
            print(f"  Step {i}: {step['script']}")
            print(f"            cwd={step.get('cwd', '-')}")
        if args.data_dir:
            print(f"Custom data-dir: {args.data_dir}")
        if output_dir:
            print(f"Custom output-dir: {output_dir}")
        return 0

    try:
        runner = RecipeRunner(
            recipe,
            data_dir=args.data_dir,
            output_dir=output_dir,
            verbose=args.verbose,
        )
        output = runner.run()
    except Exception as exc:  # noqa: BLE001
        print(f"Error: {exc}", file=sys.stderr)
        return 1

    print(f"\n[EBOV] Primary output: {output}")
    if output.exists():
        print(f"                 size: {output.stat().st_size} bytes")
    else:
        print("                 (file not found at expected path)")

    # Also report sibling outputs in the same directory.
    out_dir = output.parent if output.is_file() else output
    siblings = [p for p in list_outputs(out_dir) if p != output]
    if siblings:
        print(f"                 sibling outputs in {out_dir}:")
        for s in siblings[:10]:
            print(f"                   - {s.name}")
        if len(siblings) > 10:
            print(f"                   ... and {len(siblings) - 10} more")

    return 0


def main(argv: list[str] | None = None) -> int:
    parser = _build_parser()
    args = parser.parse_args(argv)
    return args.func(args)
