# PlasTrace 0.1.0

Internal installation acceptance build: install-check-12.
The software and report version remain 0.1.0.

PlasTrace processes bacterial isolate paired-end reads, original assembly
graphs, matching classification results, or candidate-bin inputs into candidate
plasmid clusters, a cluster-by-isolate matrix, and a standalone offline report.

## User guides

- [Installation, database preparation, and running an analysis](docs/INSTALL.md)
- [Input files, sample sheets, and intermediate entry points](docs/INPUTS.md)
- [Results, table fields, and tracing candidate-bin sequences](docs/OUTPUTS.md)

The included analysis backend uses Trim Galore, Unicycler, plasmidCC/gplasCC and
Mash. The installation entry is install.sh; its --help option describes fresh
installation and reuse of existing tool environments and databases. Daily
analysis uses the PlasTrace command and its --help option.

Fresh installations default to an 8-core workflow budget, with 8 threads for
assembly, plasmidCC classification and Mash. gplasCC binning reserves one core;
QC retains one Trim Galore core. Reused configurations retain their own resource
settings. On a batch system, request at least the configured workflow core budget.

The default workflow discovers paired samples from an input directory and records
its own sample manifest. An omitted output selects a stable project path below
PlasTrace_results, printed before execution. Explicit output and sample tables
remain supported. The installed profile supplies the chosen database and eight cores.

Optional --batch processes all unfinished samples in sequential internal batches
(--batch-size defaults to ten) during one invocation. Each batch finishes before
the next starts, without another user submission. Intermediate batches record
progress; the last batch performs one global Mash/network analysis and publishes
the complete cohort report. Without --batch the full cohort is processed normally.
All batches share the allocation's total wall time. Failed/interrupted work can
be resumed after the usual lock and identity checks. --adopt-run verifies and
reuses compatible completed stage outputs; it does not reassemble accepted samples.

Restricted networks can select a Conda mirror with --channel-base and a Python
package index with --pip-index-url. These choices apply to this installation;
user-wide package-manager settings are preserved. Bootstrap failures and later
installation diagnostics are recorded in the installation's logs/install.log.
The installer supplies network timeouts and bounded automatic retries for
temporary connection/read failures. Each attempt has its own log; a final failure
prints the complete command output. Dependency conflicts are reported immediately.

The archive includes checked plasmidCC 1.0.1 and gplas 1.0.1 Python wheels.
The installer validates their sizes and SHA256 values and installs those exact
files. Other Python dependencies are also installed as wheels. Conda environments,
remaining Python dependencies and the selected reference database are prepared
separately. Initial installation therefore still needs the selected package sources.

Installation subprocesses and native version checks limit numerical-library
threads to one; the configured analysis budget remains eight cores. All eight
native version checks must pass before installation.json records readiness.
Each native check records its command, exit status, full output and elapsed time
in logs/tool-checks and logs/install.log. The included install.sh performs the
whole installation; no additional repair or completion script is required.

Target platform: Linux x86_64 with glibc. Initial preparation needs internet
access when tool packages or an official database are not already available.
The General reference index occupies approximately 50.3 GB before environment
and analysis storage. Databases are prepared once and reused. Biological
analysis does not silently download or change the selected reference database.

This package contains software and installation resources. It excludes project
development notes, private machine configuration, old releases and sample data.
Outputs include an offline HTML report, JSON, candidate/cluster tables and the
matrix; unresolved fragment details are included when available.

Distribution status: internal installation acceptance. All rights reserved;
see LICENSE. Public redistribution has not been authorized.

The normal analysis command generates an English HTML report.
