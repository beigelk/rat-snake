"""rule_reports: one methods-style report per rule.

Snakemake script (rule ``rule_reports``). Runs after every other output and
turns the R and Python jobs' records (``<output>/records/``, kept by snake-core's
``record.R`` and ``job.py``) into ``reports/rules/<module>/<rule>/<rule>.{html,docx}`` and
``<rule>_notion.docx``, plus ``reports/rules/index.html``. See
``snake_core.rule_reports``.

Params:  root, project, formats, docstrings (rule -> docstring), limits
         (``export``: report_max_rows, report_max_figures, report_max_tables)
"""

from snake_core.logging import log_message, redirect_to_log
from snake_core.rule_reports import build_rule_reports

redirect_to_log(snakemake.log[0])
par = snakemake.params
lim = dict(par.limits or {})
written = build_rule_reports(
    par.root, snakemake.output[0], docstrings=dict(par.docstrings), formats=list(par.formats),
    project=par.project, max_rows=lim.get("report_max_rows", 15),
    max_figures=lim.get("report_max_figures", 12), max_tables=lim.get("report_max_tables", 8),
    log=lambda m: log_message(m, level="INFO"),
)
log_message(f"Rule reports written; index: {written.get('html', written.get('md'))}", level="DONE")
