# PlasTrace input guide

This guide covers PlasTrace 0.1.0 (`install-check-12`). Complete the [installation](INSTALL.md) first and set `PT` to the path of the installed launcher.

```bash
PT="$HOME/software/PlasTrace/bin/PlasTrace"
```

Choose the entry point that matches your data. Use either `--input` or `--samplesheet` once per run and choose a new output directory separate from the input. Open a template on GitHub and use **Download raw file** to save it. Keep it as UTF-8 tab-separated text with the header in the order shown. Replace the example paths and sample IDs before running. Relative paths start from the sheet's directory. Absolute paths are also accepted.

| Entry point | Start with | Sample sheet template |
|---|---|---|
| `--from reads` | Paired-end FASTQ files | [`reads.tsv`](templates/reads.tsv) |
| `--from assembly` | Compatible GFA assembly graphs | [`assembly.tsv`](templates/assembly.tsv) |
| `--from classification` | Compatible GFA graphs and matching plasmidCC classification files | [`classification.tsv`](templates/classification.tsv) |
| `--from bins` | A completed PlasTrace output or complete external FASTA bins | [`external-bins.tsv`](templates/external-bins.tsv) (external bins) |

## Paired-end reads

For automatic discovery, place FASTQ pairs in one directory. Each sample needs one R1 and one R2 file with a common prefix and `_1`/`_2` or `_R1`/`_R2` mate suffixes. PlasTrace uses the prefix as the sample ID. In a layout with one subdirectory per sample, it uses the subdirectory name as the sample ID. Use the same paired suffix conventions or `R1` and `R2` as the file stems inside each subdirectory.

The `reads.tsv` template uses the layout below. In this example the template assigns `isolateA` and `isolateB` as the sample IDs. Directory discovery uses `seqA` and `seqB` instead. Keep the sheet alongside the `fastq/` directory if you use the example relative paths.

```text
dataset/
  reads.tsv
  fastq/
    seqA_R1.fastq.gz
    seqA_R2.fastq.gz
    seqB_R1.fastq.gz
    seqB_R2.fastq.gz
```

Choose one of these commands from the directory containing `dataset/`.

```bash
"$PT" --from reads --input dataset/fastq --output runs/reads-directory
"$PT" --from reads --samplesheet dataset/reads.tsv --output runs/reads-sheet
```

For directory input, use `--select-samples seqA,seqB` to select a subset by the discovered IDs. The workflow writes the detected IDs and read paths to `manifests/discovered_samples.tsv` in the output directory. For sample sheet input, select the rows you want to process before running.

## Assembly graphs

Use a compatible GFA with numeric segment IDs. Each segment line must have exactly the `LN:i:<length>` and `dp:f:<coverage>` tags, in that order. The template maps each sample ID to its GFA. Its example paths resolve to `dataset/graphs/isolateA.gfa` and `dataset/graphs/isolateB.gfa` when you save the sheet at `dataset/assembly.tsv`.

```bash
"$PT" --from assembly --samplesheet dataset/assembly.tsv --output runs/from-assembly
```

For one graph, use `--input dataset/graphs/isolateA.gfa --sample-id isolateA` in place of `--samplesheet dataset/assembly.tsv`. For an existing PlasTrace run, `--input` can point to the run root containing `assembly/<sample>/assembly/assembly.gfa` for each sample. The assembly entry point runs classification using the selected database.

## Matching classification results

Use the same GFA, minimum contig length, and classification cutoffs used to produce the classification results. The `classification_dir` in each row must contain `sample_filtered.fasta`, `sample_centrifuge_classified.txt`, and `sample_gplas.tab`, either directly or in a `sample/` subdirectory. The template uses the same graph paths as `assembly.tsv` and places the classifier outputs under `dataset/classification/<sample>/`.

```bash
"$PT" --from classification --samplesheet dataset/classification.tsv \
  --output runs/from-classification
```

For one graph, supply `--input` with the GFA path, `--sample-id` with the sample ID, and `--classification-dir` with its matching classifier output directory. This entry point starts at binning.

## Completed bins

For a previous PlasTrace run, point `--input` to the run directory containing `results/standard/samples.tsv`, `results/standard/bins.tsv`, and `results/standard/stage_status.tsv`. Keep the referenced bin FASTA files in place. PlasTrace checks the recorded completion status and the referenced files before using the bins.

```bash
"$PT" --from bins --input runs/completed-run --output runs/from-plastrace-bins
```

For external bins, place the candidate FASTA files directly inside one directory per isolate. Use one uncompressed `.fa`, `.fna`, or `.fasta` file per candidate bin. PlasTrace excludes files with `unbinned` in the basename. In the sample sheet, `bins_dir` points to the isolate's bin directory and `bins_complete` must be `true` to declare that all candidates from the completed binning step are supplied. The template expects directories at `dataset/bins/isolateA/` and `dataset/bins/isolateB/` when the sheet is saved at `dataset/external-bins.tsv`.

```bash
"$PT" --from bins --samplesheet dataset/external-bins.tsv --output runs/from-external-bins
```

Alternatively, point to the parent directory and declare completion on the command line. The sample IDs then come from the subdirectory names.

```bash
"$PT" --from bins --input dataset/bins --bins-complete --output runs/from-bin-directories
```
