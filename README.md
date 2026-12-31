# MitoPipeline (mitogenome-batch-processor)
MitoPipeline is a reproducible Snakemake/Python workflow for assembly and analysis of mitogenomes from paired-end and whole-genome sequencing reads. This pipeline exists in a broader context of ecological surveying of freshwater fish, and was designed to create a database of mitogenomes for freshwater fish (~140 samples). However, the pipeline's design focuses on reproducibility, error handling, reporting, and portability to future datasets and organism types and could be readily adapted for assemblies of different types of organisms.

# Table of Contents
- [Pipeline Overview](#pipeline-overview)
- [Dependencies](#dependencies)
- [Installation](#installation)
- [Setup](#setup)
    + [Input Directory](#input-directory)
    + [Config](#config)
    + [Manifest](#manifest)
- [Running the Pipeline](#running-the-pipeline)
- [Validating Your Setup (Dry Run/Test Run)]()
- [Background](#background)
- [v0.2.0 Changelist](#v020-changelist)

# Pipeline Overview
## Features
MitoPipeline is a comprehensive workflow for both assembling genomes and reporting on their biological validity. MitoPipeline integrates the major stages of mitogenome analysis into a single configurable workflow:

<img src="zmisc/images/flowchart.png" alt="" style="display: block; margin: 0 auto;">

 This pipeline takes raw paired-end format sequence data (in fastq.gz format) and returns the following:
- An assembled mitogenome (via Getorganelle), classified as circular, fragmented, or missing, with an automatic multi-strategy rescue protocol for assemblies that don't come out circular on the first attempt.
- Annotations (MITOS2), a BLAST-based phylogenetic placement against a local reference database nad genome map/tree figures.
- FastQC reports at three points: raw reads, trimmed reads, and reads recruited by GetOrganelle during assembly.
- A detailed per-sample PDF report and a run-level PDF report.
- A submission-ready metadata bundle for GenBank, SRA, BioProject, and BioSample archival, with a checklist of anything still missing and how to add to the dataset. 

This pipeline features a number of abstraction techniques to increase the fidelity of intermediate scripts, maintainability, reproducibility, and logging. Namely:
- **Snakemake Orchestration:** Snakemake orchestration allows for the seamless integration of bioinformatic tools without having to worry about versions and conda environments. It ensures that users have fine grain control over the parallelization of tasks running across the pipeline to maximize resource usage.
- **Object-Oriented Design:** Individual tools within the pipeline are abstracted into API's that inherit from a `BaseTool` class. Expected behaviors of tools are codified beforehand so that addition/removal of tools is self-consistent. These API's are called in execution scripts that are ultimately managed by Snakemake. 
- **Robust Logging:** Logging is completed per-step and per-sample, with output to the console tightly controlled by Snakemake and execution scripts. This ensures that the console is not cluttered by the output of individual tools but is ultimately reflective of the scripts that Snakemake is currently running and errors that were run along the way. Logging is standardized by the `logging` package defined in base `Python`. 
- **Provenance Control and Error Handling:** Because of the standardization of tool behavior, the pipeline is able to intelligently self-regulate silent failures, crashes, and warnings to help with debugging of code and troubleshooting datasets that will not assemble.
- **Detailed Reporting:** Run metrics (including machine usage) alongside biological data and plausibility of the genome is reported in detailed pdf documents at the end of the run.

# Dependencies
Only three dependencies need to be installed on a machine which will run MitoPipeline:
- **Python >= 3.11** (`pyproject.toml` requires >= 3.11)
- **Conda or Mamba** (so Snakemake can provision each tool's own isolated environment from the `envs/` folder)
- **Linux (or Unix-like operating system):** Most of the tools run require a Unix-like environment to run. The OOM monitor specifically (see below) requires a Linux environment with a callable user `systemd` session. This pipeline will also work with WSL or other virtual OS but expect throttling if writing to a drive managed by your native OS.

The following are recommended nice-to-haves:
- **Linux with a callable user `systemd` session:** Verify this by running command `systemd-run --user --scope` and that no errors are reurned. The launcher for this pipeline wraps itself in a memory-capped cgroup and runs a background out of memory (OOM) monitor that intelligently requeues samples before the kernel kills it outright, increasing memory/thread reservations on each retry. If this is not possible, the pipeline logs that containment unavailable and runs directly - tasks that take up more compute than can be handled by the machine are killed and not requeued. The pipeline works either way - you lose the proactive OOM-recovery behavior described in [Troubleshooting](#troubleshooting).

**You do NOT have to install the bioinformatics tools utilized in this pipeline (e.g. `GetOrganelle`, `BLAST`, `MITOS2`, `MAFFT`, `IQ-TREE`, `pandoc`, `typst`, or `table2asn`). This is done automatically by Snakemake during environment creation.**

# Installation
1. Clone the repository.
```
git clone https://github.com/cacayan2/mitopipeline
```

2. From the repository root, install the package and its dependencies with the following command:
```
pip install -e .
```

3. Confirm Snakemake is on your PATH: 
```
snakemake --version
```

4. That's it! All associated dependencies, including databases tools, are installed automatically upon launching the pipeline for the first time.

# Setup
This pipeline was designed around the availability of metadata. Two different types of pipeline initialization are available:
- [Input Directory Only Pipeline Run](#input-directory-only-pipeline-run)
- [Manifest Pipeline Run](#manifest-pipeline-run)

The pipeline is configured using configuration `.yaml` files. Acceptable formats can be found in `ctrl/configs` - **a properly formatted config must always be passed to the pipeline launcher in order for the pipeline to execute correctly**.  

## Input Directory Only Pipeline Run
The bare minimum required to run this pipeline is a dataset containing paired-end sequencing data. This option allows the pipeline to be run without any metadata. To use this option:
1. Edit your pipeline config so that:
    - `job_configuration.input_directory points` should point to a folder of FASTQ's containing your dataset.
    - `job_configuration.manifest` should be left blank.
2. Execute the pipeline.

In order for this to be correct, the paired-end sample files should follow naming conventions:
- \<sample>_R1/\<sample>_R2
- \<sample>_1/\<sample>_2
- \<sample>_r1/\<sample>_2
- Illumina-style `...R1_001.fastq.gz` is also recognized

before the `.fastq.gz`/`.fq.gz` extension. The pipeline automatically discovers these samples and pairs their files accordingly.

**Tradeoff:** Samples discovered this way have no organism/species information. GetOrganelle requires a seed sequence in order to recruit reads for assembly - not having this metadata makes it fall back to its generic bulit-in reference (`animal_mt`: usually still works, less tailored and takes longer) and your archival metadata will be missing the organism field to be filled in by hand afterward. 

## Manifest Pipeline Run
This is the recommended better-supported path the pipeline was designed around. To do this, create a manifest file (in `.tsv` format) for the pipeline run (see [Manifest](#manifest) for information on how to configure) and set the following in your pipeline config:
- `job_configuration.manifest`: The address of your manifest file.
- `input_directory`: Leave this blank - this will be explicitly declared in your manifest file.

## Config
A config (in `.yaml` format) is a requirement of every pipeline run. Every time you launch the pipeline (see [Running the Pipeline](#running-the-pipeline)), you will pass the path to the config in the CLI. As a starting point, see `updated_config.yaml` in `ctrl/configs` and adjust settings to customize to your own pipeline run. 

Looking at `updated_config.yaml`, you will see three top-level blocks:

**1. `job_configuration`:** The only section with required fields and must always be checked before running the pipeline.
- `output_root`: Where this run's results get written. Use a new, empty (or non-existent) folder per run. Snakemake has the capability to continue runs from pre-existing outputs, but it's recommended to allow the pipeline to run to completion to prevent corrupt outputs/intermediate files from contaminating your output directory. 
- `manifest` or `input_directory`: Exactly one must be specified (see [Input Directory Only Pipeline Run](#input-directory-only-pipeline-run) and [Manifest Pipeline Run](#manifest-pipeline-run)).
- `job_id`: A short name for this run - shows up in logs and the final report. If none is provided (e.g. blank/null value), one will be randomly generated.
- `validate_input_files`: Leave `true` unless you have a specific reason to skip file-existence checks. This helps catch typos in the paths provided in the manifest before exhausting hours of compute.

FIX THIS BEFORE RELEASING!!!
**2. `resources`**: The only *two* user-facing resource knobs in the whole pipeline.
- `cores`, `ram_gb`

**3. `stages`**: An on/off switch for every stage of the pipeline which includes the nested `assembly_post.contig_selection` / `assembly_post.assembly_rescue` pair and `table2asn_validation`. Everything defaults to `true`; stages are interdependent (turning `assembly` starves everything downstream). Only disable stages for isolated debugging.

**4. `stage_options`**: Per-tool settings, organized by stage. You won't need to touch most of these for a real pipeline run, but please review individual settings and relevant documentation before running a pipeline. Worth mentioning before a real run: 
- `stage_options.assembly.seed.mode`: `mitofish_gene` (default) cuts the target locus from the MitoFish reference for seeding - recommended for most runs since it avoids the repeat-rich control region that can derail early GetOrganelle rounds on deep libraries. Alternatives (`mitofish_genome`, `default`) are documented inline in the config.  
- `stage_options.assembly_post.assembly_rescue`: Controls what happens when a primary assembly isn't circular. The default three-profile chain (`candidate_guided` &rarr; `full_pool_alternate_seed` &rarr; `full_pool_relaxed_graph`) is tuned to target common failure points for different assemblies. For more informaiton, please see [Primary Assembly and Rescue](#primary-assembly-and-rescue).
- `stage_options.phylogeny.blast.taxon_scope`: NCBI taxonomic scope for the local BLAST reference database, default `Actinopterygii` (bony fish, ~3900 records as of 10/19/2026) - change this if the target organism is different. `ncbi_max_records` is a high ceiling, not a tuning target. Keep in mind phylogeny searches for mitochondrial DNA is filtered to complete mitochondrial genomes - discrepancies between constructed trees and your target organism is likely reflective of database sparsity.
- `stage_options.report_export.pandoc.engine`: This must be an **absolute path** to the `typst` binary, not the bare `typst` command. Check the inline comment in the config before assuming the default is usable as-is.
- `stage_options.archival.*`: Fill these in gradually. Anything left blank here is reported at the end of a run as a "missing metadata" hint with an exaample on how to supply (see [Completing Your Submission Metadata](#completing-your-submission-metadata)).

Everything else in `stage_options` has a working default an inline comment explaining it. All settings relevant to final assembly and downstream analysis are reported in generated `.pdf` reports following completion of a pipeline run. 

## Manifest
The manifest is a `TSV` file, one row per sample. This is the recommended way to describe your samples - downstream steps including seed selection, reporting, and archival become much more accurate with this additional metadata. 

**Required Columns**: The pipeline **will** refuse to run without this (see `REQUIRED_COLUMNS` in `utils/manifest/manifest_parser.py`):
- `sample_id`: This must be unique across every row - your chosen identifier for the samples to be assembled and analyzed.
- `r1`, `r2`: Paths to a sample's forward/reverse read files. Absolute or paths are acceptable, however the relative paths must resolve first to the manifest's own directory or against `input_directory` if you specified one.

**Strongly Recommended**:
- `organism`: Full scientific name (e.g. `Etheostoma nigrum`). If omitted, the pipeline builds it from `genus` + `species` (+ `subspecies`) columsn if present. Provide at least one of the two options - a sample with no organism information will still assemble, but with weaker seed-selection and incomplete-archival tradeoffs specified in [Input Directory Only Pipeline Run](#input-directory-only-pipeline-run).

**Optional**:
- `genus`, `species`, `subspecies`: Used to build `organism` if not given directly directly and carried through into reports.
- Other metadata (see table below): Every non-blank column the parser finds is kept verbatim and carried through as per-sample metadata. No code change is required to add a column. The archival stages (SRA, BioSample, GenBank) read specific manifest columns directly when present, and a manifest value always takes priority over the matching `stage_options_archival.*` config default - this is the only way to vary a value per sample (e.g. `collection_date`, `instrument_mdoel` if different samples used different sequencing runs).

| **Record** |                                                                      **Columns Read From Manifest**                                                                     | **Notes**                                                                                                                                                       |
|:----------:|:-----------------------------------------------------------------------------------------------------------------------------------------------------------------------:|-----------------------------------------------------------------------------------------------------------------------------------------------------------------|
| SRA        | `library_ID`, `title`, `library_strategy`, `library_source`, `library_selection`, `library_layout`, `platform`, `instrument_model`, `filetype`, `filename (+filename2)` | `instrument_model` doesn't have a safe default and should name the sequencer and varies by run/lane.                                                            |
| BioSample  | `organism`, `collection_date`, `geo_loc_name`, `isolation_source`                                                                                                       | Specimen-collection information doesn't have a safe default - see [Completing Your Submission Metadata](#completing-your-submission-metadata)                   |
| GenBank    | `organism`, plus pipeline-produced assembly/annotation outputs                                                                                                          | Missing assembly/annotation outputs mean that a sample's assembly or annotation didn't succeed - these aren't values that can be set in the manifest or config. |

A minimal manifest only needs these three required columns:
```
sample_id   r1  r2  organism
my_sample_001   reads/my_sample_001_R1.fastq.gz reads/mysample_001_R2.fastq.gz  Etheostoma nigrum
```

See `tests/fixtures/gargammel_e2e/manifest.tsv` for a concrete example. Reads in this fixture directory were simulated using Gargammel from complete mitochondrial genomes published on NCBI from *Danio rerio* (circular, fragmented, and missing outcomes). 

## Optimizing CPU/RAM Usage

## Primary Assembly and Rescue

# Running the Pipeline
## New Pipeline Run
For a new pipeline run (no output directory, no intermediate files generated only raw data), do one of the following:
- Specify a unique pipeline job id in the config under `job_configuration.job_id` in the config.
- Leave `job_configuration.job_id` blank or `null` (if you want the pipeline to generate a job_id for you) in the config.

And always:
- Specify an output root with `job_configuration.output_root`. The pipeline will make a subfolder named after `job_id` that will populate with intermediate files and outputs.

Once your config (and manifest, if used) are ready, run the command:

```
python src/mitopipeline/launcher/pipeline_launcher.py --config /path/to/your_config.yaml
```

Other flags (for more information on these, run `pipeline_launcher.py --help`):
- `--snakefile PATH`: Defaults to `ctrl/Snakefile`, should not have to change this.
- `--no-conda`: Disables the conda environment management (not recommended).
- `--dry-run`: See [Validating Your Setup (Dry Run)](#validating-your-setup-dry-run).
- `--print-shell-cmds`: Prints the shell commands Snakemake runs (useful for debugging - may be too verbose for standard pipeline runs).
- `--rerun-triggers {mtime,params,input,software-env,code}`: This argument is passed straight through to Snakemake's own flag of the same name. See [Existing Pipeline Run](#existing-pipeline-run) for more information.

For a long run, launch inside `tmux` or `screen` so it survives a disconnected terminal and you can reattach to check on it later (read the documentation on [`tmux`](https://github.com/tmux/tmux/wiki) and [`screen`](https://www.gnu.org/software/screen/manual/screen.html)). 

On a Linux machine with a reachable `systemd session`, this plain command automatically re-launches itself inside a memory-capped cgroup and starts a background OOM monitor scoped to that run, no separate script or manual `systemd-run` invocation needed. See [Troubleshooting](#troubleshooting) for more information about what this means for you in practice. 

## Existing Pipeline Run
For an existing pipeline run (an output directory exists/intermediate files generated already), do both of the following:
- Specify the existing job id via `job_configuration.job_id` in the config.
- Specify the existing output root via `job_configuration.output_root` in the config. This should be the parent folder of the folder named after `job_id` populated with outputs and intermediate files. 

Once your config (and manifest, if used) are ready, run the command:

```
python src/mitopipeline/launcher/pipeline_launcher.py --config /path/to/your_config.yaml
```

Other flags (for more information on these, run `pipeline_launcher.py --help`):
- `--snakefile PATH`: Defaults to `ctrl/Snakefile`, should not have to change this.
- `--no-conda`: Disables the conda environment management (not recommended).
- `--dry-run`: See [Validating Your Setup (Dry Run)](#validating-your-setup-dry-run)
- `--print-shell-cmds`: Prints the shell commands Snakemake runs (useful for debugging - may be too verbose for standard pipeline runs).
- `--rerun-triggers {mtime,params,input,software-env,code}`: This argument is passed straight through to Snakemake's own flag of the same name. Passing `mtime` alone is the way to resume a run after its output directories were moved/renamed without Snakemake re-running every already finished job just because recorded input paths changed.

For a long run, launch inside `tmux` or `screen` so it survives a disconnected terminal and you can reattach to check on it later (read the documentation on [`tmux`](https://github.com/tmux/tmux/wiki) and [`screen`](https://www.gnu.org/software/screen/manual/screen.html)). 

On a Linux machine with a reachable `systemd session`, this plain command automatically re-launches itself inside a memory-capped cgroup and starts a background OOM monitor scoped to that run, no separate script or manual `systemd-run` invocation needed. See [Troubleshooting](#troubleshooting) for more information about what this means for you in practice. 

## Validating Your Setup (Dry Run)
Before committing hours of compute, especially for the first time you use a new config or manifest, run:

```
python src/mitopipeline/launcher/pipeline_launcher.py --config path/to/your_config.yaml --dry-run --printshellcmds
```

This builds the execution plan (every task that Snakemake will execute) without running any tool. This helps catch manifest typos, missing files, and config mistakes in minutes instead of hours. Always do this before a real run on new data, and again after changing a manifest or config mid-run (see [Troubleshooting](#troubleshooting)).

## Understanding Your Outputs
Inside your `output_root`, results are organized by numbered stage folder (e.g. `04d-assembly/`, `07-assembly_rescue/`, `11-phylogeny/`), each one with one subfolder per sample. Two places matter the most:
- **Each sample's PDF report**: This is the main information to read - this includes sample metadata, an aggregated data section linking directly to the sample files, read trimming/filtering, read QC, assembly, annotation, BLAST, validation, circular genome map, phylogenetic tree, NCBI archival readiness, compute resources, and a methods section citing detected tool versions and settings used. The run-level report aggregates across every sample and adds the run's own IQ-TREE figure and job execution metadata. You will find all of this under the folder `13-report_pdf/`.
- **`aggregated_data/`**: Inside each sample's own folder, this collects everything needed for NCBI submission in one flat tree (this is not regenerated data but copied from each stage's output):
    + `assemblies/<sample>.assembly.fasta`
    + `annotations/<sample>.annotated.fasta`, `annotations/gff/<sample>.annotation.gff`
    + `phylogenies/<sample>/treefile.nwk`, `<sample>.tree_figure.png`
    + `archival/sra/sra_metadata.tsv`, `archival/biosample/biosample_metadata.tsv`, `archival/bioproject/bioproject.metadata.json`, `archival/genbank/genbank_metadata.tsv`
    + `archival/genbank/<sample>/` - this includes the sample's entire GenBank submission package (`.fasta`/`.gff`/`.tbl` plus `.sqn`/`.val`/`.stats`/`.dr`/`.gbf`) once the `table2asn_validation` stage runs)
    + `archival/archival_validation.tsv` - the per-sample readiness record
    + `archival/submission_checklist.md` - a human-readable checklist (see [Completing Your Submission Metadata](#completing-your-submission-metadata))
    + `archival/md5_checksums.tsv` - MD5 over every collected file

## Completing Your Submission Metadata
Running a fresh manifest will typically show samples **not yet ready** for NCBi submission review - this is by design. The pipeline correctly reports missing specimen metadata that you must supply. Some typically missing metadata fields are shown below:

| **Missing Field**  | **Required By** | **Notes**                                                                                  |
|--------------------|-----------------|--------------------------------------------------------------------------------------------|
| `collection_date`  | BioSample       | The date the specimen was collected.                                                       |
| `geo_loc_name`     | BioSample       | NCBI's controlled `Country: Region, Locality` format for where the specimen was collected. |
| `isolation_source` | BioSample       | The environment the specimen came from (e.g. "freshwater river sediment").                 |
| `instrument_model` | SRA             | The real sequencer model used - not recoverable from the FASTQ files themselves.           |

Missing information will be indicated in two places both pointing at the same fields:
- `submission_checklist.md`: contains a per-sample checkbox list, Raw FASTQ / Assembly / Annotation / SRA / BioSample / GenBank / table2asn, each unchecked item naming its own blocker.
- Each sample's PDF report's "NCBI Archival Readiness" section, found in `13-report_pdf/`.

Both include a "how to complete" line per missing field with an example. 

**How to Complete**: 

1. Prefer a manifest column over a config default whenever the value changes over each sample (e.g. `collection_date`, `instrument_model` if different samples used different sequencing runs) - and add the column to your TSV, on value per row.
2. Use the matching `stage_options.archival.{sra,biosample}.*` config default only when one value covers the whole run (e.g. every sample came from the same river on the same day).
3. Re-run the pipeline (see [Existing Pipeline Run](#existing-pipeline-run)). Only the affected archival and report stages regenerated - already-completed assembly, annotation, and other stages are not-rerun as Snakemake only replaces the stale outputs. (This guarantees edits to <ins>manifest data</ins> - editing Python code that reads it will likely trigger reruns of computationally expensive steps). 
4. Re-check `submission-checklist.md` - a sample with every box checked is ready for manual upload through the NCBI Submission Portal. **This pipeline never submits on the user's behalf.**

# Troubleshooting

# Background
The original goal of this project was the development of a pipeline which will batch process and assemble raw reads from samples of fish tissue into completed mitogenomes that comprise a reference database for freshwater fish species in Illinois. This reference database would ideally then be published to NCBI GenBank and compiled into a microbiology resource announcement. 

# v0.2.0 Changelist
> **v0.2.0:** This version represents a continuation of the work started in v0.1.0 and is a complete overhaul of the original project design. While the core functionality and deliverables are preserved, when v0.1.0 was executed on sequencing data: ~40% of the data assembled, with less than 10% reaching the end of the pipeline before crashing. Changelist:
> - **Complete Metadata Collection for BioProject, Biosample, SRA, and GenBank**
>   + The pipeline is able to aggregate metadata in order to create the required submittables for NCBI data archival.
>   + Hints for how to add missing metadata are generated at the end of a pipeline run.
> - **Improved Reporting Capability**
>   + More aesthetically pleasing reports that are easier and color-coded to identify problems with the job.
>   + A more dynamic methods section with robust metadata collection protocols.
>   + Added capability to run fastQC on reads recruited by GetOrganelle to help diagnose troublesome data.
>   + Reports also include specs from the machine that ran the pipeline.
> - **Better Repository Organization**
>   + Files are organized in folders by step number for easier maintenance and extension.
>   + All files and folders less ambiguously and generous in-code commenting/docstrings.
>   + All artifacts required for publication are contained in a folder called "aggregated_data" in the output folder.
> - **Seed Selection**
>   + Fully implemented a canonical fallback sequence for biomarkers based on coverage to use for read recruitment in assembly.
>   + Supports assembly rescue capability.
> - **BLAST Phylogeny Inference**
>   + A local BLAST database is constructed to create phylogenies. 
>   + This database contains entries for *Actinopterygii* only to save space (can be changed in config).
> - **Improved Rescue Capability**
>   + <ins>Original Design:</ins> Say a hypothetical assembly would fail. v0.1.0 would take reads recruited by GetOrganelle and run them through MiniMap2 to obtain additional sequences from the original pool of sequences. GetOrganelle would then run on the originally recruited sequences and the new ones obtained by Minimap2 - this would not protect against (but instead reinforced) gaps in the genome. 
>   + <ins>New Design:</ins> Three different strategies are employed for rescue, done sequentially until a full genome is obtained or all fail. The first is the original design - this will help boost coverage of existing reads and help cut out noise. The second changes which seed is utilized, ensuring the seed isn't necessarily the issue with assembly. The third reads the full pool of reads again with the original seed used for the assembly but widens the k-mer list, raises target coverage, and allows more assembly rounds - assists with targeting complex or low-coverage regions.
> - **Improved Testing Capability**
>   + Test were written to assist with detecting edge cases and failures to detect regression when coding new sections of the pipeline and to prevent debugging on actual pipeline runs (which would take hours per run).
>   + As per Dr. Burns' advice, fixtures for quick testing were produced using Gargammel. These are small enough to upload to GitHub and can be used for a quick test of the pipeline before running on real data. 
>   + Test fixtures are simulated Illumina NGS sequencing reads of a completed *Danio rerio* mitogenome. Three different simulated datasets were produced: a complete genome, a genome with gaps in the middle, and one that is so broken that no assembly would be produced, ensuring the pipeline runs despite problematic datasets. 
> - **Robust Error Handling and Logging**
>   + Visbility for crashes and stages in the pipeline was difficult to track in v0.1.0. Logging provides both centralized (in a master log file) and decentralized (in log files designated to samples/steps) formatting allowing for thorough debugging of problematic reads.
>   + Errors and missing data are handled more intelligently preventing silent failures from crashing downstream steps.
