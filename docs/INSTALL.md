# PlasTrace installation and usage

This guide covers PlasTrace 0.1.0 on Linux x86_64. Adjust the example paths for your workstation or cluster. Run the installer once to prepare the tools and a default database, then use the `PlasTrace` command for analysis.

## 1. Obtain the software and reference database

1. Open the [complete PlasTrace 0.1.0 installation archive](../installers/PlasTrace-0.1.0.tar.gz) and select **Download raw file**. Also download the [SHA-256 checksum file](../installers/PlasTrace-0.1.0.tar.gz.sha256).
2. Select a database for your samples. On a computer with internet access, open its Zenodo record below, download the archive from **Files**, and record the published MD5 checksum. Transfer the installation archive and database archive to a location accessible from the analysis server. An existing copy of the same database archive can be used directly. For extracted indexes, follow Section 2.2.
3. The General archive is approximately 29.8 GB, and its extracted indexes occupy approximately 50.3 GB. Allow space for the archive, indexes, tool environments, package caches, and analysis outputs. Sizes for other databases are listed in their Zenodo records.

The database locations below follow the bundled plasmidCC 1.0.1 download definitions and the installer registry. The gplasCC paper lists General and the six additional species-specific databases. The *E. coli* entry uses the existing Centrifuge index linked by the upstream software. [gplasCC paper](https://doi.org/10.1093/nargab/lqag028) · [Upstream E. coli database instructions](https://gitlab.com/mmb-umcu/plasmid-ec-allspecies/-/tree/1.3.1?ref_type=tags#database-downloads)

| `--database` value | Official Zenodo record | Database archive | Extracted index prefix |
|---|---|---|---|
| `General` (default) | [7431957](https://zenodo.org/records/7431957) | [general_plasmid_db.tar.gz](https://zenodo.org/record/7431957/files/general_plasmid_db.tar.gz) | `general_plasmid_db` |
| `Escherichia_coli` | [1311641](https://zenodo.org/records/1311641) | [chromosome_plasmid_db.tar.gz](https://zenodo.org/record/1311641/files/chromosome_plasmid_db.tar.gz) | `chromosome_plasmid_db` |
| `Klebsiella_pneumoniae` | [7194565](https://zenodo.org/records/7194565) | [K_pneumoniae_plasmid_db.tar.gz](https://zenodo.org/record/7194565/files/K_pneumoniae_plasmid_db.tar.gz) | `K_pneumoniae_plasmid_db` |
| `Acinetobacter_baumannii` | [7326823](https://zenodo.org/records/7326823) | [A_baumannii_plasmid_db.tar.gz](https://zenodo.org/record/7326823/files/A_baumannii_plasmid_db.tar.gz) | `A_baumannii_plasmid_db` |
| `Staphylococcus_aureus` | [7133406](https://zenodo.org/records/7133406) | [S_aureus_plasmid_db.tar.gz](https://zenodo.org/record/7133406/files/S_aureus_plasmid_db.tar.gz) | `S_aureus_plasmid_db` |
| `Salmonella_enterica` | [7133407](https://zenodo.org/records/7133407) | [S_enterica_plasmid_db.tar.gz](https://zenodo.org/record/7133407/files/S_enterica_plasmid_db.tar.gz) | `S_enterica_plasmid_db` |
| `Enterococcus_faecium` | [10472051](https://zenodo.org/records/10472051) | [E_faecium_centrifuge_db.tar.gz](https://zenodo.org/records/10472051/files/E_faecium_centrifuge_db.tar.gz) | `E_faecium_c_plasmid_db` |
| `Enterococcus_faecalis` | [10471306](https://zenodo.org/records/10471306) | [E_faecalis_centrifuge_db.tar.gz](https://zenodo.org/records/10471306/files/E_faecalis_centrifuge_db.tar.gz) | `E_faecalis_c_plasmid_db` |

## 2. Run the installer

Place the downloaded files in `$HOME/plastrace-install-media`, or adjust the path to their actual location. Use a Linux session where installation is permitted by your site. Choose an installation prefix separate from the extracted source directory.

```bash
PT_MEDIA="$HOME/plastrace-install-media"
PT_PREFIX="$HOME/software/PlasTrace"
cd "$PT_MEDIA"
sha256sum -c PlasTrace-0.1.0.tar.gz.sha256
tar -xzf PlasTrace-0.1.0.tar.gz
cd PlasTrace-0.1.0
```

Run the installer from the directory extracted from `installers/PlasTrace-0.1.0.tar.gz`. The installer verifies the archive's complete payload manifest. The GitHub repository also contains documentation and version-control files, so use the installation archive for the steps in this guide.

Choose one of the database preparation methods below. Initial tool installation requires access to the selected package sources. Use `--channel-base` and `--pip-index-url` when your site provides accessible Conda and Python package mirrors. The installer can use Conda, Mamba, or Micromamba, and accepts an explicit executable through `--manager`. If none is available, `install.sh` can bootstrap Micromamba from its official source.

### 2.1 Install from a downloaded database archive

Keep the database archive in `.tar.gz` format and supply its path together with the published MD5 checksum. For General, run the following command. For a species-specific database, change the database name, archive path, and checksum together.

```bash
bash install.sh --prefix "$PT_PREFIX" \
  --database General \
  --database-archive "$PT_MEDIA/general_plasmid_db.tar.gz" \
  --archive-md5 1194df632d748d00210b0f7201ae199b
```

The installer verifies the archive and extracts its indexes to `<prefix>/databases/<database>/indexes/`. Supplying both the archive and its MD5 checksum allows database preparation without contacting Zenodo. With `--database-archive` alone, the installer requests checksum metadata from Zenodo.

### 2.2 Use existing database indexes

Provide the common prefix of three indexes prepared by your administrator or extracted from a verified official archive. Replace the example `/shared/databases/` path with the actual location. The `.1.cf`, `.2.cf`, and `.3.cf` files must be readable on the analysis node. Omit these suffixes from the prefix argument.

```bash
bash install.sh --prefix "$PT_PREFIX" \
  --database General \
  --database-prefix /shared/databases/General/general_plasmid_db
```

Any species-specific database in Section 1 can be selected by changing both `--database` and the index prefix. This method references the existing files directly. Retain the database record identifier and file checksums for provenance.

### 2.3 Download the database during installation

On a server that can access Zenodo, provide the database name and let the installer retrieve metadata, download the archive, verify it, and extract the indexes.

```bash
bash install.sh --prefix "$PT_PREFIX" --database General
```

### 2.4 Check the installation

A fresh installation prepares five environments and runs eight native tool version checks. Successful installation prints `PlasTrace 0.1.0 is ready.`. Installation records are saved to `<prefix>/installation.json` and `<prefix>/logs/install.log`.

| Installed component | Location under the installation prefix |
|---|---|
| PlasTrace application | `application/releases/0.1.0/` |
| Python 3.12 and Snakemake 9.27.0 | `environments/runtime/` |
| Trim Galore 2.3.0 and dependencies | `environments/qc/` |
| Unicycler 0.5.1, SPAdes 4.3.0, and dependencies | `environments/assembly/` |
| Centrifuge, plasmidCC 1.0.1, gplas 1.0.1, and dependencies | `environments/classification/` |
| Mash 2.3 | `environments/mash/` |
| Settings, execution profile, and command | `settings.json`, `profiles/default/`, `bin/PlasTrace` |

```bash
PT="$PT_PREFIX/bin/PlasTrace"
"$PT" --version
"$PT" show-config --command dag --split-stages --from reads --check-paths
```

The second command shows the analysis configuration and checks the tool and index paths. Subsequent analyses use `bin/PlasTrace`, whose launcher selects the required tool environments.

## 3. Prepare input and run an analysis

Place paired-end reads in an input directory. Supported filename pairs include `sampleA_1.fastq.gz` and `sampleA_2.fastq.gz`, or `sampleA_R1.fastq.gz` and `sampleA_R2.fastq.gz`. For scattered files or irregular names, use `--samplesheet` with a TSV containing `sample_id`, `read1`, and `read2`. Relative read paths are resolved from the sample sheet's directory.

See the [input guide](INPUTS.md) for directory layouts, a downloadable [`reads.tsv` template](templates/reads.tsv), and separate sample sheet templates for assembly graphs, classification results, and external bins.

Run the following command in a Linux session with allocated compute resources, using a new output directory. Set `PT` to the absolute installed command path when opening a new terminal.

```bash
PT="$HOME/software/PlasTrace/bin/PlasTrace"
"$PT" --from reads --input /path/to/fastq --output /path/to/new_run
```

All discovered samples are included by default. With directory input, add `--select-samples sampleA,sampleB` to select specific samples. The workflow normally schedules the full cohort. Add `--batch --batch-size 10` for automatic internal batching. The final batch generates the cohort-wide matrix and report.

### Use another prepared database

To analyze another species, supply its species declaration and matching index prefix together, and use a new output directory. The indexes may be on shared storage or extracted from a verified official archive. For *Enterococcus faecalis*, run the following command.

```bash
"$PT" --from reads \
  --input /path/to/efa_fastq --output /path/to/new_efa_run \
  --species Enterococcus_faecalis \
  --database-prefix /shared/databases/Enterococcus_faecalis/E_faecalis_c_plasmid_db
```

`--species` declares the classification setting. The selected index comes from `--database-prefix` or the installed configuration. Each reads- or assembly-entry run uses one database. Analyze cohorts requiring different databases in separate runs. Existing assembly graphs, matching classification results, or complete candidate-bin inputs can be processed with `--from assembly`, `--from classification`, or `--from bins`, respectively. Classification- and bins-entry runs start after classification.

## 4. Run on a workstation or cluster

On a standalone Linux workstation, use the installation and analysis commands in Sections 2 and 3. On a shared cluster, follow site rules for installation and request CPU, memory, and wall time on a single node. In an allocated interactive session, run the same analysis command. For background execution, submit it through your site's scheduler.

PlasTrace uses Snakemake within the allocated node. A fresh installation defaults to `--cores 8 --threads 8 --memory-mb 65536`. The allocation must cover the workflow budget and execution overhead. The default scheduler reservations are 61440 MB for each classification or binning task. Keep `--threads`, `--cores`, and the memory budget consistent with the granted resources and the requirements of individual stages.

| Execution environment | Starting the analysis |
|---|---|
| Standalone Linux or allocated interactive session | Run the command in Section 3 |
| SGE | Submit through `qsub` with the site's parallel environment, CPU, memory, time, and log settings |
| Slurm | Submit through `sbatch` with the site's single-node CPU, memory, time, and partition settings |
| PBS | Submit through `qsub` with the site's PBS resource settings |
| LSF | Submit through `bsub` with the site's single-node resource and queue settings |

PlasTrace has been run under SGE. The other entries describe how site schedulers can launch the same single-node command. Queue names, account settings, memory units, and time limits follow local documentation. [Slurm sbatch](https://slurm.schedmd.com/sbatch.html) · [PBS user guide](https://help.altair.com/2024.1.0/PBS%20Professional/PBSReferenceGuide2024.1.pdf) · [Scheduler examples](https://training.nextflow.io/latest/config_exec/01_packaging_and_execution/#2-select-an-execution-platform)

For background execution, save the following as `run-plastrace.sh`, using absolute paths accessible from the compute node. Add the species declaration and index prefix from Section 3 when selecting another database.

```bash
#!/usr/bin/env bash
exec /path/to/PlasTrace/bin/PlasTrace \
  --from reads --input /path/to/fastq --output /path/to/new_run \
  --cores 8 --threads 8 --memory-mb 65536
```

For example, submit it to Slurm as follows. Adjust the example 72G allocation and 24-hour limit to your site's requirements and dataset. Under SGE, PBS, or LSF, submit the same script with the corresponding site-specific resource settings.

```bash
sbatch --nodes=1 --ntasks=1 --cpus-per-task=8 --mem=72G --time=24:00:00 run-plastrace.sh
```

## 5. Check progress, view results, and resume

1. Check whether the job has started with your scheduler's status command. Examples include `qstat -u "$USER"` under SGE and `squeue -u "$USER"` under Slurm.
2. Read the `invocation` field in the output directory's `dag.json`, then inspect `snakemake.stderr` in that invocation directory. The first invocation normally writes `logs/invocation-001/snakemake.stderr`.
3. After the top-level `dag.json` reports `status=success`, open `results/report.html` in a browser. The report is in English. The matrix using display labels is `results/cluster_isolate_readable.tsv`, and the matrix using original cluster IDs is `results/cluster_isolate_bin_derived.tsv`. Rows represent candidate plasmid clusters, and columns represent samples.
4. To resume interrupted work, confirm that the previous processes have exited, then use the same build, inputs, analysis settings, and output directory with `--resume`. PlasTrace verifies completed stages and reuses compatible results.

For output file locations, table fields, candidate-bin FASTA paths, and assembly-node membership, see the [output guide](OUTPUTS.md).
