# PlasTrace output guide

This guide describes the outputs of PlasTrace 0.1.0, build `install-check-12`. Paths below are relative to the analysis output directory selected with `--output`. For the normal workflow, check that the top-level `dag.json` reports `status=success` before reviewing the published results.

## 1. Find the result you need

| What to inspect | File | Main contents |
|---|---|---|
| Offline graphical report | `results/report.html` | English sample overview, cluster membership, candidate-bin details, matrix preview, and downloads of selected result tables |
| Complete report data | `results/report.json` | Sample and candidate records, clusters, matrix values, analysis parameters, and recorded sources |
| Matrix with PC labels | `results/cluster_isolate_readable.tsv` | Cluster-by-isolate matrix using labels such as `PC001` |
| Matrix with internal cluster IDs | `results/cluster_isolate_bin_derived.tsv` | The same matrix using `cluster_id` values |
| Cluster membership of each bin | `results/clusters.tsv` | `bin_id`, `cluster_id`, `cluster_size`, and `cluster_type` |
| PC label to cluster ID mapping | `results/cluster_labels.tsv` | `cluster_label`, `cluster_id`, `bin_count`, and `sample_count` |
| Candidate-bin sequences and source isolates | `results/standard/bins.tsv` | `bin_id`, `sample_id`, `fasta_path`, sequence checksums, lengths, contig counts, and available tool/database metadata |
| Assembly segments assigned to each bin | `results/standard/bin_nodes.tsv` | `bin_id`, `sample_id`, `assembly_id`, and `node_id` |
| Assembly node identifiers | `results/standard/nodes.tsv` | Graph-node identifiers and their recorded FASTA mapping information |
| Samples included in the matrix | `results/sample_status.tsv` | `sample_id`, `input_status`, `included`, `reason`, and `bin_count` |
| Status of individual stages | `results/standard/stage_status.tsv` | Per-sample stage status, reasons, timestamps, and exit codes |
| Network connections | `results/edges.tsv` | Connected bin pairs and their Mash distances |
| Unbinned contig details, when available | `results/unbinned_fragments.tsv` | Records of contigs not assigned to candidate bins |
| Published output and provenance file locations | `results/result_index.tsv` | File paths, sample/stage information, and SHA-256 checksums |

The available records depend on the entry point and stages run. In particular, a run started with `--from bins` does not recreate the upstream assembly or classification records; see Section 4.

## 2. Inspect the report and matrix

Copy `results/report.html` to a computer with a browser and open it directly. The report works offline. Review **Sample status**, then use the filters under **Clusters and sample membership** and **Candidate bin details** to locate a sample, cluster, or candidate bin.

The report embeds selected result tables for download, including cluster membership, label mapping, network edges, and the matrices when present. On-screen previews are limited; use the downloaded TSV files for complete tables. Candidate-bin FASTA files are separate files and are not embedded in the HTML report.

Matrix rows represent clusters, and columns represent included isolates. A value of `1` means that an isolate contributed at least one candidate bin to that cluster; `0` means that it contributed none in the recorded analysis. Check `results/sample_status.tsv` for inclusion decisions and sample status.

`cluster_size` in `clusters.tsv` and `bin_count` in `cluster_labels.tsv` count candidate bins. `sample_count` counts distinct source isolates, so a cluster with several bins can still represent a single isolate. Clusters are connected components of the bin network. PC labels are assigned within the current run and may change when the analyzed samples or cluster membership change.

## 3. Trace a candidate bin to its FASTA file and cluster

Set `PT_OUT` to your completed analysis directory and open the bin table:

```bash
PT_OUT="/path/to/completed_run"
less -S "$PT_OUT/results/standard/bins.tsv"
```

Choose a `bin_id` and read its `sample_id` and `fasta_path`. In `less`, press `/`, enter the identifier, and press **Enter** to search. Press `n` for the next match, use the arrow keys to scroll, and press `q` to exit. `-S` keeps long table rows on one line.

Open the exact path recorded in `fasta_path`, replacing the placeholder below:

```bash
less -S "/path/copied/from/fasta_path"
```

A candidate-bin FASTA can contain several sequence records. Its record headers need not contain the `bin_id`; the `fasta_path` field links the table entry to its sequence file. The table also records `length_bp`, `contig_count`, and the FASTA file's `sha256` checksum.

Open the membership table and search for the same `bin_id` to find its `cluster_id`:

```bash
less -S "$PT_OUT/results/clusters.tsv"
```

Then find that `cluster_id` in the label table to obtain the corresponding PC label:

```bash
less -S "$PT_OUT/results/cluster_labels.tsv"
```

## 4. Trace assembly-node membership

For bins reconstructed from assembly graphs in the current run, open the node-membership table and search for the same `bin_id`:

```bash
less -S "$PT_OUT/results/standard/bin_nodes.tsv"
```

Each row links the bin to one assembly-graph segment. Read `node_id` together with `sample_id` and `assembly_id` to identify the source graph. `results/standard/nodes.tsv` records the graph-node identifiers and their available FASTA mapping information.

With `--from bins`, PlasTrace imports the supplied candidate-bin sequences for downstream comparison. It does not reconstruct or import their original assembly-node assignments, even when the input bins came from an earlier PlasTrace run. The new run's `bin_nodes.tsv` can therefore contain only its header. Consult the original binning run for these assignments. Upstream classification details and unbinned-contig records are likewise not reconstructed by the bins entry point.

## 5. Locate files and retain a usable run directory

Open the file index to locate stage outputs and provenance records:

```bash
less -S "$PT_OUT/results/result_index.tsv"
```

The index columns are `sample_id`, `stage`, `status`, `execution_id`, `role`, `relative_path`, and `sha256`. Resolve `relative_path` against the analysis output directory, not against `results/`. `sha256` records the indexed file's content checksum.

`fasta_path` in `bins.tsv` may be an absolute path on the analysis host. Keep the full run directory when retaining FASTA files and provenance. If the directory is moved, the recorded absolute paths may need to be located under the new root; PlasTrace does not automatically rewrite paths inside an existing result table. Copying only the HTML report retains the report display and its embedded table downloads, but does not copy the candidate FASTA files or all stage outputs.

For input formats and entry-point selection, see [INPUTS.md](INPUTS.md). For installation, progress checks, and resuming a run, see [INSTALL.md](INSTALL.md).
