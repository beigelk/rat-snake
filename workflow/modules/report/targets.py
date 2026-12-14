"""Final outputs of the report module for rule all."""

FILES = {"html": "report.html", "docx": "report.docx", "notion": "report_notion.docx"}


def targets(config, paths):
    """Return the report in every format of ``report.formats``, and the per-rule reports.

    Args:
        config: Snakemake config dict.
        paths: snake_core.paths.ProjectPaths for this run.
    """
    out = [paths.report(FILES[f]) for f in config["report"]["formats"]]
    if config.get("export", {}).get("reports", True):
        out.append(paths.report("rules"))
    return out
