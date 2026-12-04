#!/usr/bin/env python3
"""Copy a verified private run into the local manuscript workspace."""

import argparse
import csv
import hashlib
import os
import shutil
from pathlib import Path


CODE = ("R", "scripts", "tests", "README.md", "DATA_SETUP.md",
        "ANALYSIS_METHODS_STATISTICAL_RATIONALE.md", "install_dependencies.R",
        "run_all.R", "run_lipoprotein_story.R", "run_meta_analysis.R")
PRIVATE_PATHS = ("/data/", "/logs/", "/results/", "/figures/", "/All_raw_data/",
                 "/genotype_PCA/", "/thgp_db_*.tsv", "__pycache__/")


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def copy_new(source, target):
    target.parent.mkdir(parents=True, exist_ok=True)
    if not target.exists():
        shutil.copy2(source, target)
    elif not target.is_file() or digest(source) != digest(target):
        raise FileExistsError(f"Conflicting workspace file: {target}")


def link_directory(alias, target):
    target.mkdir(parents=True, exist_ok=True)
    alias.parent.mkdir(parents=True, exist_ok=True)
    if alias.is_symlink() and alias.resolve() == target.resolve():
        return
    if alias.exists() or alias.is_symlink():
        raise FileExistsError(f"Conflicting workspace path: {alias}")
    alias.symlink_to(os.path.relpath(target, alias.parent), target_is_directory=True)


def files_under(path):
    if path.is_file():
        yield path
    else:
        yield from (file for file in sorted(path.rglob("*"))
                    if file.is_file() and "__pycache__" not in file.parts)


def prepare_workspace(code, run, workspace):
    if workspace == code or workspace == run:
        raise ValueError("The workspace must be a separate directory")
    workspace.mkdir(mode=0o700, parents=True, exist_ok=True)
    for name in ("data", "logs", "results", "figures"):
        (workspace / name).mkdir(mode=0o700, exist_ok=True)
    ignore = workspace / ".gitignore"
    if not ignore.exists():
        ignore.write_text("\n".join(PRIVATE_PATHS) + "\n", encoding="utf-8")
    for name in CODE:
        for file in files_under(code / name):
            copy_new(file, workspace / file.relative_to(code))

    copied = []

    def import_file(source, destination):
        copy_new(source, destination)
        copied.append((str(destination.relative_to(workspace)), str(source), digest(source)))

    for name in ("data", "logs"):
        for file in files_under(run / name):
            rel = file.relative_to(run)
            if rel.parts[:3] == ("data", "processed", "cardiochek_audit"):
                rel = Path("results", *rel.parts[2:])
            import_file(file, workspace / rel)
    if (workspace / "results/cardiochek_audit").exists():
        link_directory(workspace / "data/processed/cardiochek_audit",
                       workspace / "results/cardiochek_audit")

    results = workspace / "results"
    figures = workspace / "figures"
    link_directory(results / "combined_manuscript_figures", results / "combined_results")
    for file in files_under(run / "results"):
        parts = list(file.relative_to(run / "results").parts)
        combined = parts[0] == "combined_manuscript_figures"
        if combined:
            parts[0] = "combined_results"
        if "figures" in parts[:-1]:
            index = parts.index("figures")
            relative_figure = Path(*parts[:index]) if not combined else Path("combined_figures")
            directory = figures / relative_figure
            link_directory(results.joinpath(*parts[:index + 1]), directory)
            dest = directory.joinpath(*parts[index + 1:])
        else:
            dest = results.joinpath(*parts)
        import_file(file, dest)

    with (results / "imported_run_manifest.csv").open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream)
        writer.writerow(("workspace_path", "verified_run_source", "sha256"))
        writer.writerows(sorted(copied))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("verified_run", type=Path)
    parser.add_argument("publication_folder", type=Path)
    args = parser.parse_args()
    run = args.verified_run.resolve(strict=True)
    for name in ("data/processed/nmr_analysis_log10_scaled_iqr_filtered.rds", "results", "logs"):
        if not (run / name).exists():
            parser.error(f"Verified run is missing {name}")
    prepare_workspace(Path(__file__).resolve().parents[2], run, args.publication_folder.resolve())


if __name__ == "__main__":
    main()
