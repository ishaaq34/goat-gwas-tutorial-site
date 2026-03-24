# A Realistic Beginner Tutorial: Goat SNP Discovery and GWAS from FASTQ

## 1. Preparation and Study Design

This opening step fixes the scientific question, cohort, pilot strategy, and resource envelope before any reads are downloaded. That up-front discipline matters because many failures in livestock resequencing GWAS begin with unstable phenotype labels, inconsistent sample names, or unrealistic assumptions about compute.

### Purpose and Scope

Computationally, this tutorial converts public paired-end goat whole-genome `FASTQ` files into a quality-controlled genotype matrix suitable for structure-aware GWAS. Biologically, it aims to localize genomic regions associated with horned versus normal polled status in goats using real low-coverage resequencing data.

The workflow is:

`public FASTQ -> read QC -> alignment -> BAM QC -> joint SNP calling -> SNP filtering -> PCA/kinship -> mixed-model GWAS`

This is an interval-localization workflow, not a guarantee of direct causal SNP discovery. For goat horn status, associated SNPs may tag an underlying structural event rather than represent the causal lesion themselves.

> **Why this matters**  
> If phenotype labels, sample identifiers, cohort composition, or available disk are unstable at the start, the rest of the pipeline can be technically correct but scientifically unreliable.

### Core Inputs and Expected Output

Required inputs:

- paired-end goat WGS `FASTQ.gz` files from a public repository such as SRA
- a curated tab-delimited metadata table with at least `FID`, `IID`, `run_accession`, `biosample`, `bioproject`, `phenotype_label`, `sex`, and `keep`
- one reference assembly used consistently across alignment and variant calling, for example `ref/ARS1.fa`
- enough storage and compute for low-coverage whole-genome resequencing

Representative metadata:

```tsv
FID IID run_accession biosample bioproject phenotype_label sex keep
SRR12345678 SRR12345678 SRR12345678 SAMN12345678 PRJNA734084 horned F 1
```

Expected analysis-ready outputs:

- cleaned reads in `trimmed_fastq/`
- indexed BAM files in `alignments/`
- multisample VCF files in `variants/`
- genotype matrices in `plink/`
- PCA, kinship, and GWAS outputs in `results/`

The critical object passed forward is a coherent sample-by-variant matrix in which sample names, phenotype labels, reference coordinates, and genotype quality remain consistent.

### Dataset and Pilot Plan

Use the goat horn-status study from [Guo et al., 2021](https://pmc.ncbi.nlm.nih.gov/articles/PMC8555091/) as the teaching dataset.

- Primary first-pass cohort: [`PRJNA734084`](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA734084)
- Optional extension after the primary cohort works: [`PRJNA548681`](https://www.ncbi.nlm.nih.gov/sra/?term=PRJNA548681)
- Deferred larger alternative: [`PRJNA1077730`](https://pmc.ncbi.nlm.nih.gov/articles/PMC11218382/)

First-pass design:

- phenotype: `horned` versus normal `polled`
- exclude `PIS` from the initial binary GWAS
- start with a balanced pilot of `8-10` horned and `8-10` polled animals inside `PRJNA734084`
- scale to all curatable horned and polled animals in `PRJNA734084` only after the pilot is stable
- add `PRJNA548681` only if the goal shifts from workflow validation to closer paper-level reproduction

Why this design is preferable:

- `PRJNA734084` is large enough for a real pilot but small enough to stay tractable
- starting from raw `FASTQ` teaches the full error chain from sequencing to association
- excluding `PIS` keeps the first phenotype contrast biologically cleaner
- delaying the extension cohort avoids introducing project-level structure before the core pipeline has been validated

Alternative choices are reasonable when the goal changes:

- use a processed VCF or SNP-chip matrix if the aim is GWAS statistics only
- use a GATK-style workflow if methodological reproduction matters more than simplicity
- include `PIS` from the start only if the goal is full trait architecture rather than a clean first binary comparison

!!! example "First-pass cohort definition"

    ```text
    Primary cohort: PRJNA734084
    Phenotype for first GWAS: horned vs normal polled
    Exclude initially: PIS
    Pilot target: 16-20 animals total
    Optional scale-up: PRJNA548681 after pilot validation
    ```

### Quantitative Acceptance Criteria

| Metric | Expected Range | Concern Threshold | Interpretation |
|--------|----------------|------------------|----------------|
| Phenotype completeness among `keep=1` samples | `100%` labeled | `<100%` | Missing labels mean the analysis target is not fully specified. |
| Sample-ID concordance across metadata and downstream files | exact match | any mismatch | Inconsistent identifiers will break phenotype-to-genotype integration. |
| Reference-assembly consistency | one assembly | any mixture | Mixed coordinates invalidate comparison and annotation. |
| Usable pilot size after curation | `16-20` total | `<16` | Smaller cohorts may debug syntax but are weak as a teaching GWAS. |
| Minimum class size in pilot | `>=8` per class | `<8` | Small classes become fragile after QC attrition. |
| Pilot class balance | `1:1` to `2:1` | worse than `3:1` | Severe imbalance reduces interpretability. |
| Expected mean depth | ideally `>=5x`; `~6.24x` acceptable | most samples `<3x` | Very low depth increases genotype uncertainty and missingness. |
| Number of BioProjects in the first pilot | `1` | `>1` | Multi-project pilots introduce avoidable structure too early. |

How to verify:

- count missing phenotype labels among `keep=1` samples
- compare `FID`, `IID`, `run_accession`, BAM `SM`, VCF sample names, and PLINK sample IDs
- tabulate horned versus polled counts before download
- use the paper-reported depth as a prior, then confirm after alignment

### Compute Envelope

Resource estimates should be tied to the pilot rather than guessed from final compressed files alone.

| Metric | Expected Range | Concern Threshold | Interpretation |
|--------|----------------|------------------|----------------|
| Per-sample compressed `FASTQ.gz` size | `6-12 GB` | `>15 GB` or `<4 GB` | Outliers may indicate incomplete download, unusual depth, or other anomalies. |
| Pilot compressed `FASTQ.gz` total | `100-240 GB` | `>250 GB` | Reasonable for a `16-20` sample low-coverage pilot. |
| Peak pilot workspace | `250-500 GB` | `>80%` of free disk | Includes raw reads, temporary files, BAMs, and QC outputs. |
| Peak full-cohort workspace | `400-700 GB` | `>80%` of free disk | Full local execution becomes fragile above this range. |
| Free temp space before `fasterq-dump` | `>=3x` final gzipped batch size | `<2x` | `fasterq-dump` expands reads before recompression. |
| Available RAM | `64-128 GB` comfortable | `<32 GB` | Lower memory increases risk for sort and multisample processing. |
| Available CPU cores | `12-16` comfortable | `<8` | Lower core counts are workable but slow. |
| Pilot wall time | `12-48 hours` | `>72 hours` | Longer runs usually indicate I/O bottlenecks or overparallelization. |

Minimal preflight audit:

```bash
df -h .
du -sh raw_fastq trimmed_fastq alignments variants 2>/dev/null
```

Production audit:

```bash
mkdir -p logs/resource_audit

{
  date
  echo
  echo "[filesystem]"
  df -h .
  echo
  echo "[current_workspace_usage]"
  du -sh raw_fastq trimmed_fastq qc alignments variants plink results 2>/dev/null
} | tee logs/resource_audit/$(date +%F)_disk_audit.txt
```

### Decision rules

Proceed only if all of the following are true:

- phenotype labels are unambiguous and complete
- sample identifiers can be propagated consistently from `FASTQ` to BAM to VCF to phenotype files
- one reference assembly is fixed in advance
- the pilot can be formed inside `PRJNA734084` with at least `8` animals per phenotype class
- `PIS` is excluded from the initial binary GWAS
- projected pilot workspace remains comfortably below available disk capacity
- temporary space is sufficient for `fasterq-dump` expansion

Investigate before proceeding if:

- class balance is marginal
- expected depth varies sharply across planned samples
- any identifier mapping is incomplete but potentially recoverable
- pilot storage would consume roughly `70-80%` of available disk

!!! danger "Stop Condition"

    Do not proceed if phenotype labels remain ambiguous, sample identifiers cannot be matched across metadata systems, most planned samples are expected below `3x`, or the pilot cannot be executed without exceeding safe local disk limits. Under those conditions, downstream results would be invalid or infrastructure-driven.

### Common Failure Modes

!!! failure "Phenotype labels cannot be mapped to run accessions"

    **Symptom:** the paper describes horned and polled groups, but repository metadata do not identify which run belongs to which phenotype.  
    **Likely cause:** the phenotype map exists only in the supplement or narrative text.  
    **Diagnosis:** compare `SRR`, `SAMN`, project IDs, sample aliases, and supplementary tables side by side.  
    **Fix:** build a master metadata table before download and exclude unresolved samples.

!!! failure "The pilot is too small or too imbalanced"

    **Symptom:** one class collapses after excluding ambiguous samples or `PIS`.  
    **Likely cause:** the initial curation rule was too restrictive.  
    **Diagnosis:** tabulate counts by phenotype, sex, and project before any compute-heavy step.  
    **Fix:** revise the pilot subset, expand only to a compatible extension cohort, or choose a different teaching cohort.

!!! failure "Sample names stop matching across pipeline stages"

    **Symptom:** phenotype files do not match BAM, VCF, or PLINK sample names.  
    **Likely cause:** `FID/IID`, run accession, and BAM `SM` were not harmonized at the start.  
    **Diagnosis:** compare the metadata table with BAM headers and downstream sample IDs.  
    **Fix:** standardize identifiers to the run accession in the first pass and regenerate derived files.

!!! failure "Resource planning is too optimistic"

    **Symptom:** `fasterq-dump` or `samtools sort` fails with missing space, truncated files, or killed processes.  
    **Likely cause:** temp space, scratch space, or peak BAM footprint was underestimated.  
    **Diagnosis:** inspect `df -h`, directory growth, and audit logs during the pilot.  
    **Fix:** reduce batch size, use larger scratch space, or move the workflow to stronger hardware before scaling up.

### Conceptual Logic

This tutorial is a measurement hierarchy. Reads are noisy observations of an unknown genome; alignment places those observations in a reference coordinate system; variant calling converts read evidence into genotype estimates; GWAS tests whether genotype differences covary with phenotype after accounting for structure and relatedness. Errors introduced early are not neutral: poor reads distort alignment, poor alignment distorts genotype likelihoods, and poor genotypes distort the final association model.

Cohort design is part of that same logic. A phased single-project pilot separates technical validation from biological expansion. In this trait, a strong SNP signal can still be biologically meaningful even when the underlying causal lesion is structural.

### Reproducibility and Risks

This tutorial assumes a consistent short-read toolchain, formalized later in [Step 2](#2-software), including:

- `sra-tools >=3.0`
- `fastp >=0.23`
- `bwa >=0.7.17`
- `samtools >=1.18`
- `bcftools >=1.18`
- `PLINK 1.9`
- `GEMMA >=0.98`
- `MultiQC`

Reference dependency:

- goat ARS1 assembly, `GCA_001704415.1`

Core assumptions:

- data are paired-end Illumina goat whole-genome resequencing reads
- the first-pass phenotype is binary and excludes `PIS`
- `PRJNA734084` is sufficient for a balanced single-project pilot
- raw reads, trimmed reads, BAMs, and temporary files may coexist during validation

Key risks:

- low coverage increases genotype uncertainty
- livestock phenotype metadata may be incomplete or indirect
- batch effects may appear when projects are combined
- relatedness can inflate association signals if not modeled
- storage or temp-space limits can selectively remove samples and bias the effective cohort

!!! note

    Step 2 turns this design into a reproducible software environment. The later steps should be read as execution of the plan fixed here, not as a place to redefine the cohort or phenotype on the fly.

---

**============================== STEP 2 ==============================**

## 2. Software

This step fixes the software environment that will be used for every later command. In a workflow that spans download, QC, alignment, variant calling, and mixed-model association, the environment is not a cosmetic convenience. It determines which command-line interfaces exist, which options are accepted, which file formats are emitted, and whether the tutorial can be rerun reproducibly on the same machine or by another user.

### 2.1 Purpose

Computationally, the goal here is to install a single reproducible software environment containing all core command-line tools required by the tutorial. Biologically, the goal is to ensure that the goat resequencing and GWAS pipeline is executed with a toolchain appropriate for short-read whole-genome analysis rather than with an ad hoc mixture of system binaries.

This step solves a recurrent reproducibility problem in bioinformatics tutorials: commands may look correct on paper but fail or behave differently because one machine has incompatible versions of `bcftools`, `samtools`, `plink`, or `gemma`, while another resolves those tools from different channels or from the system `PATH`.

> **Why this matters**  
> The environment is part of the method. If the same command resolves to different binaries across runs, then discrepancies in VCF structure, QC outputs, or association results may reflect software drift rather than biological signal.

### 2.2 Input-Output Clarity

Inputs required for this step:

- the environment specification in [envs/goat-gwas.yml](resources/envs/goat-gwas.yml)
- a working `conda` installation on the host system
- access to the `bioconda` and `conda-forge` channels declared in the environment file

Critical structure of the environment file:

- environment name: `goat-gwas`
- channels:
  - `conda-forge`
  - `bioconda`
- core dependencies:
  - `python=3.11`
  - `sra-tools`, `pigz`, `parallel`
  - `fastqc`, `multiqc`, `fastp`
  - `bwa`, `samtools`, `bcftools`, `htslib`, `tabix`, `vcftools`
  - `plink`, `gemma`, `snpeff`
  - `r-base`, `r-data.table`, `r-ggplot2`, `r-qqman`

Outputs expected from this step:

- an activated `conda` environment named `goat-gwas`
- a consistent `PATH` in which the tutorial's tools resolve from that environment
- a software audit record that captures the installed versions before data processing begins

!!! example "Core environment snippet"

    ```yaml
    name: goat-gwas
    channels:
      - conda-forge
      - bioconda
    dependencies:
      - python=3.11
      - bwa
      - samtools
      - bcftools
      - plink
      - gemma
    ```

### 2.3 Method and Parameter Justification

The tutorial uses a `conda` environment because the workflow mixes multiple independent command-line ecosystems:

- sequence download and compression tools
- short-read QC and trimming tools
- alignment and variant-calling tools
- classical GWAS tools
- R packages for plotting and downstream summaries

Bundling them in one environment is justified because:

- the workflow depends on mutually compatible bioinformatics binaries
- channel-based resolution is simpler for learners than manual source builds
- a single specification file can be version-controlled with the tutorial itself

Key methodological choices and why they are appropriate:

- `python=3.11`
  - modern enough for current packages without forcing an unnecessarily new interpreter
- `conda-forge` plus `bioconda`
  - standard channel pairing for reproducible scientific software installation
- explicit inclusion of `plink` and `gemma`
  - required because the final tutorial is not just a variant-calling workflow; it ends in association testing
- inclusion of `snpeff`
  - not required for the pilot GWAS itself, but appropriate for downstream annotation and interpretation

Alternative environment strategies and when they are preferable:

- `mamba` or `micromamba`
  - preferable when dependency solving is slow or the user is building environments repeatedly
- container images such as Docker or Apptainer
  - preferable for manuscript-grade portability across machines or HPC systems
- module-based cluster environments
  - preferable when local `conda` installation is restricted but curated modules are available

!!! tip "When an alternative environment strategy is preferable"

    Use a container rather than a raw `conda` environment when the workflow must be rerun across multiple machines or submitted to a cluster where node-level software drift is a serious concern.

### 2.4 Command Review and Improvement

The original command was sufficient for a first install, but it did not verify that the resolved binaries actually match the intended tutorial environment.

#### 2.4.1 Minimal Version

```bash
conda env create -f envs/goat-gwas.yml
conda activate goat-gwas
```

#### 2.4.2 Production Version

Create the environment from the version-controlled YAML file first. This ensures the software stack is resolved from the tutorial specification rather than from whatever happens to be installed already.

```bash
conda env create -f envs/goat-gwas.yml
```

Activate the environment before checking paths or versions. Without activation, later audit commands may capture system binaries rather than the intended tutorial tools.

```bash
conda activate goat-gwas
```

Create a dedicated audit directory and initialize a dated audit log. This keeps the installation record separate from later pipeline logs.

```bash
mkdir -p logs/software_audit
audit_log="logs/software_audit/$(date +%F)_software_check.txt"
: > "$audit_log"
```

Record the date of the software audit first. This provides a simple timestamp showing when the environment state was captured.

```bash
date | tee -a "$audit_log"
echo | tee -a "$audit_log"
```

Check which binaries are being resolved in the active shell. This verifies that the commands are being taken from the activated environment rather than from the system `PATH`.

```bash
echo "[tool_paths]" | tee -a "$audit_log"
which python fastqc multiqc fastp bwa samtools bcftools vcftools plink gemma snpeff | tee -a "$audit_log"
echo | tee -a "$audit_log"
```

Then record the versions of the core tools. This creates the reproducibility record that will matter later if a tool upgrade changes command behavior or output fields.

```bash
echo "[versions]" | tee -a "$audit_log"
python --version | tee -a "$audit_log"
fastqc --version | tee -a "$audit_log"
multiqc --version | tee -a "$audit_log"
fastp --version | tee -a "$audit_log"
bwa 2>&1 | head -n 3 | tee -a "$audit_log"
samtools --version | head -n 1 | tee -a "$audit_log"
bcftools --version | head -n 1 | tee -a "$audit_log"
vcftools --version | tee -a "$audit_log"
plink --version | tee -a "$audit_log"
gemma -h 2>&1 | head -n 2 | tee -a "$audit_log"
snpEff -version | tee -a "$audit_log"
echo | tee -a "$audit_log"
```

Why this version is better:

- `conda env create -f envs/goat-gwas.yml` makes the environment derive directly from the version-controlled specification
- `which ...` verifies that binaries resolve from the activated environment rather than from the system `PATH`
- explicit version capture creates an audit trail before any data are processed

!!! note

    The crucial issue is not only whether installation succeeds, but whether the active binaries are the intended ones. A hidden system `bcftools` or `plink` binary can make later command behavior diverge from the tutorial even when the environment appears to be activated.

### 2.5 QC checks

| Metric | Expected Range | Concern Threshold | Interpretation |
|--------|----------------|------------------|----------------|
| Environment creation status | exit code `0` | nonzero exit code | The environment did not resolve cleanly and should not be treated as installed. |
| Core binary availability | `100%` of core tools found | any missing core tool | Missing tools invalidate the corresponding workflow stages. |
| Tool path consistency | all major tools resolve inside the `goat-gwas` environment prefix | any major tool resolves outside the environment | The active shell is mixing environments or falling back to system binaries. |
| Python version | `3.11.x` | major/minor mismatch | Indicates drift from the declared environment file. |
| Software audit log | one dated log created before analysis | no audit log | Installation may still work, but reproducibility is weakened. |
| Solver/channel stability | environment resolves without channel conflicts | repeated package conflicts or channel overrides | The environment may not be reproducible across machines without further pinning. |

How to compute and interpret these criteria:

- treat environment creation as successful only if `conda env create` exits cleanly
- run `which` for the core tools and inspect whether the paths point into the active environment
- record versions before beginning downloads so later discrepancies can be traced to software rather than data
- if any core binary is missing, do not continue to later steps under the assumption that it will be fixed implicitly

!!! warning

    Poor software QC at this stage propagates silently. A pipeline may start successfully and only fail later when a tool-specific option, output format, or version-dependent behavior is encountered in the middle of the workflow.

### 2.6 Decision rules

Decision logic:

- Condition A -> proceed  
  Proceed if the environment creates successfully, all core binaries resolve from the active `goat-gwas` environment, and a software audit log has been recorded.
- Condition B -> investigate  
  Investigate if the environment activates but one or more optional tools are missing, if version outputs show minor drift from expectations, or if some commands resolve outside the environment prefix.
- Condition C -> stop  
  Stop if core tools such as `bwa`, `samtools`, `bcftools`, `plink`, or `gemma` are unavailable or if the shell is clearly mixing system binaries with environment binaries.

!!! danger "Stop Condition"

    Do not start data download or processing if the environment is only partially installed or if key tools resolve outside the intended environment. Continuing under those conditions makes later failures difficult to diagnose and can compromise reproducibility of every subsequent step.

### 2.7 Common failure modes

!!! failure "Environment solving fails or stalls indefinitely"

    **Symptom:** `conda env create` never resolves cleanly or exits with package-conflict errors.  
    **Likely cause:** channel conflicts, outdated local solver metadata, or platform-specific package incompatibility.  
    **Diagnosis:** inspect the solver output and confirm that `conda-forge` and `bioconda` are enabled in the intended order.  
    **Fix:** retry with a clean solver state, consider `mamba`, and avoid mixing ad hoc extra channels unless they are documented.

!!! failure "The environment activates, but commands resolve to system binaries"

    **Symptom:** `which samtools` or `which bcftools` points outside the `goat-gwas` environment.  
    **Likely cause:** the shell `PATH` was not refreshed correctly or another environment remains active.  
    **Diagnosis:** compare `which` outputs for the core tools immediately after activation.  
    **Fix:** deactivate conflicting environments, reactivate `goat-gwas`, and verify the paths again before continuing.

!!! failure "`plink` or `gemma` exists, but command behavior does not match the tutorial"

    **Symptom:** expected options fail or version output suggests a different major release or build.  
    **Likely cause:** a mismatched binary is being invoked, or the installed package differs from the classic tool syntax assumed by the tutorial.  
    **Diagnosis:** capture `plink --version` and `gemma -h` output in the software audit log.  
    **Fix:** reinstall within the controlled environment and verify that the active binaries match the tutorial assumptions before generating downstream files.

!!! failure "The user begins the workflow without a software audit record"

    **Symptom:** commands worked initially, but later inconsistencies cannot be traced to a specific environment state.  
    **Likely cause:** installation was treated as a one-time setup step rather than part of the formal method.  
    **Diagnosis:** check whether a dated audit file exists in `logs/software_audit/`.  
    **Fix:** pause the analysis, record the current environment state, and rerun any critical early steps if tool identity is uncertain.

### 2.8 What this step is really doing

In computational genomics, the software environment is part of the analytical apparatus, not merely a convenience layer. Each tool embodies assumptions about file parsing, default filters, output fields, and command semantics. Two pipelines that appear identical at the shell-command level can diverge materially if one resolves `bcftools`, `plink`, or `samtools` from different builds or major versions.

The conceptual point is that reproducibility begins before the first read is downloaded. Environment control reduces the degrees of freedom in the method so that differences observed later are more likely to reflect data and modeling choices rather than hidden implementation drift.

!!! note

    The environment defines the operational meaning of the commands in the tutorial. Without that control layer, even correctly copied commands may not represent the same method across runs.

### 2.9 What carries forward

The next step, [Step 3](#3-project-layout), uses the installed environment to create a standardized project directory structure.

Information passed forward:

- a verified environment name: `goat-gwas`
- a validated set of executable binaries for download, QC, alignment, variant calling, and GWAS
- an auditable software log that can be referenced if later outputs behave unexpectedly

!!! note

    Directory layout only becomes meaningful once the command-line tools that will populate those directories are confirmed to exist and resolve consistently.

### 2.10 Reproducibility notes

This step depends directly on the environment specification in [envs/goat-gwas.yml](resources/envs/goat-gwas.yml), which currently declares:

- `python=3.11`
- `sra-tools`, `pigz`, `parallel`
- `fastqc`, `multiqc`, `fastp`
- `bwa`, `samtools`, `bcftools`, `htslib`, `vcftools`, `tabix`
- `plink`, `gemma`, `snpeff`
- `r-base`, `r-data.table`, `r-ggplot2`, `r-qqman`

Assumptions:

- `conda` is available and functioning on the host machine
- the declared channels remain reachable and resolve compatible packages
- the tutorial will use the activated environment consistently rather than mixing system binaries

Known risks:

- solver behavior can differ across platforms and conda installations
- package builds may change over time if the environment is recreated long after the tutorial was written
- hidden `PATH` contamination can make the environment appear correct while actually invoking external binaries

!!! warning

    Reproducibility at this stage depends on more than the YAML file itself. It also depends on channel state, solver behavior, platform, and whether the user records the installed binary versions before analysis begins.

---

**============================== STEP 3 ==============================**

## 3. Project Layout

This step defines the on-disk structure of the project before any metadata, reference files, reads, or variant calls are created. In a sequencing workflow, directory layout is not decorative. It determines whether the analysis remains auditable, whether temporary files overwrite validated outputs, and whether pilot and scale-up phases can be compared without confusion.

### 3.1 Purpose

Computationally, the goal here is to create a deterministic workspace layout for raw data, cleaned data, alignments, QC summaries, variant files, association results, and logs. Biologically, the goal is to preserve a transparent chain of custody from public goat sequencing reads to the final GWAS outputs.

This step solves a practical but important problem: if files from different stages are stored ad hoc, it becomes difficult to distinguish raw from processed data, pilot from full-cohort outputs, or validated results from temporary intermediates. In livestock resequencing workflows, that confusion often leads to accidental reuse of stale files, inconsistent reruns, and weak provenance.

> **Why this matters**  
> Directory structure is a method-control step. A clear layout makes it possible to trace where each object came from, identify which phase created it, and rerun failed stages without silently contaminating later results with leftover files.

### 3.2 Input-Output Clarity

Inputs required for this step:

- an initialized project workspace, here rooted at `/Users/rajaishaqnabikhan/Desktop/Apply/GWAS`
- the staged workflow defined in earlier sections, including raw reads, trimmed reads, BAMs, VCFs, PLINK files, and GWAS outputs
- the expectation that pilot and full-cohort runs may be executed at different times on the same filesystem

Outputs expected from this step:

- a standardized directory hierarchy that separates file types and analysis stages
- writable locations for downloads, temporary products, QC reports, and final results
- a layout that supports restartability without requiring the user to infer where each file should live

Core directories used by the tutorial:

- `ref/`
  - reference genome FASTA and indexes
- `metadata/`
  - phenotype files, run lists, sample sheets
- `raw_fastq/`
  - downloaded compressed FASTQ files
- `trimmed_fastq/`
  - cleaned reads after `fastp`
- `qc/fastqc/`, `qc/fastp/`, `qc/multiqc/`
  - read-level QC outputs
- `alignments/`
  - BAM files and BAM lists
- `stats/`
  - alignment summaries such as `flagstat` and `samtools stats`
- `variants/`
  - raw and filtered VCF files
- `plink/`
  - BED/BIM/FAM and QC outputs for GWAS preparation
- `results/pca/`, `results/gwas/`
  - population structure and association outputs
- `logs/`
  - software audits, resource audits, and pipeline logs

!!! example "Intended workspace structure"

    ```text
    GWAS/
    ├── ref/
    ├── metadata/
    ├── raw_fastq/
    ├── trimmed_fastq/
    ├── qc/
    │   ├── fastqc/
    │   ├── fastp/
    │   └── multiqc/
    ├── alignments/
    ├── stats/
    ├── variants/
    ├── plink/
    ├── results/
    │   ├── pca/
    │   └── gwas/
    └── logs/
    ```

### 3.3 Method and Parameter Justification

The tutorial uses a stage-oriented directory layout rather than a sample-oriented layout because most downstream tools operate on cohorts, not on isolated per-sample folders. Joint calling, PLINK conversion, PCA, and GWAS all require shared cohort-level files, so organizing by analytical stage makes the workflow easier to inspect and rerun.

Why this layout is appropriate:

- it separates immutable or rarely changed inputs such as `ref/` and `metadata/` from generated outputs
- it distinguishes raw reads from cleaned reads so QC decisions can be audited
- it isolates cohort-level genotype products in `variants/` and `plink/`
- it reserves `results/` for interpretive outputs rather than intermediate objects
- it creates a consistent place for logs, which are often neglected but critical for troubleshooting

Why the command uses `mkdir -p`:

- repeated execution is safe because existing directories are not treated as errors
- the tutorial can be resumed after interruption without manual cleanup just to recreate folders

Alternative layout strategies and when they are preferable:

- sample-oriented subdirectories
  - preferable for very large production pipelines where each sample is processed independently before aggregation
  - less convenient for a small teaching GWAS with heavy cohort-level analysis
- workflow-manager output directories
  - preferable when using Snakemake or Nextflow with rule-specific working directories
  - unnecessary for a first manual tutorial if provenance is already explicit
- separate `pilot/` and `full/` root directories
  - preferable when the user expects to maintain both analyses permanently side by side
  - optional here because the tutorial primarily teaches one active phase at a time

!!! tip "When an alternative layout is preferable"

    If you expect to keep both the pilot and the full cohort on disk for long periods, it is often cleaner to place each under its own top-level analysis directory rather than mixing all outputs under one active workspace.

### 3.4 Command Review and Improvement

The original command captured the core idea correctly, but it did not explicitly prepare locations for log subdirectories that are already referenced in earlier steps.

#### 3.4.1 Minimal Version

```bash
mkdir -p ref metadata raw_fastq trimmed_fastq qc/fastp qc/fastqc qc/multiqc \
  alignments stats variants plink results/pca results/gwas logs
```

#### 3.4.2 Production Version

Create the core input and intermediate directories first. These hold the reference, metadata, raw reads, cleaned reads, alignments, and variant-level outputs that the rest of the pipeline depends on.

```bash
mkdir -p \
  ref \
  metadata \
  raw_fastq \
  trimmed_fastq \
  qc/fastp \
  qc/fastqc \
  qc/multiqc \
  alignments \
  stats \
  variants \
  plink
```

Create the results directories next. Keeping analytical outputs separate from intermediate files makes the workflow easier to interpret and easier to clean up safely.

```bash
mkdir -p \
  results/pca \
  results/gwas
```

Finally, create the audit and pipeline-log directories. These keep software, resource, and execution records available for debugging and reproducibility checks.

```bash
mkdir -p \
  logs/software_audit \
  logs/resource_audit \
  logs/pipeline
```

Why this version is better:

- the production version remains simple but makes log destinations explicit
- no temporary directories are forced here because their optimal placement can depend on the hardware and scratch filesystem
- directory creation should happen before downloads so file paths used later in the tutorial are valid from the start

!!! note

    The key issue is not the shell syntax itself. It is that every later command assumes these paths are stable, meaningful, and unambiguous. If directories are improvised mid-analysis, provenance becomes harder to reconstruct.

### 3.5 QC checks

| Metric | Expected Range | Concern Threshold | Interpretation |
|--------|----------------|------------------|----------------|
| Required directory creation rate | `100%` of required directories created | any missing required directory | Later commands may fail or write outputs into unintended locations. |
| Directory writability | all active output directories writable | any non-writable output directory | The workflow cannot be executed reproducibly in that location. |
| Raw/trimmed separation | raw and cleaned reads stored in separate directories | any mixing of raw and trimmed reads | Read provenance becomes ambiguous and QC comparison is weakened. |
| Result/intermediate separation | final outputs stored outside intermediate directories | results mixed with temporary products | Interpretation and cleanup become error-prone. |
| Log capture readiness | `logs/` plus audit subdirectories present before execution | logs created ad hoc or missing | Troubleshooting and method auditability are degraded. |
| Phase contamination | one active meaning per directory | pilot and full-cohort products indistinguishable | Later analyses may accidentally combine mismatched files. |

How to compute and interpret these criteria:

- list the created directories and confirm they match the intended layout before downloads begin
- test writability by creating or touching a trivial file in the workspace if permissions are uncertain
- inspect whether raw reads, trimmed reads, BAMs, and VCFs are clearly separated by stage
- confirm that logs and final results do not share directories with temporary or transient files

!!! warning

    Poor layout QC propagates operational errors into biological interpretation. If raw, cleaned, and cohort-level outputs are mixed, later failures may be diagnosed incorrectly because the underlying file provenance is no longer clear.

### 3.6 Decision rules

Decision logic:

- Condition A -> proceed  
  Proceed if all required directories exist, are writable, and separate raw data, processed data, QC outputs, and final results cleanly.
- Condition B -> investigate  
  Investigate if the layout mostly exists but some log destinations are missing, if pilot and full-cohort outputs are likely to share names, or if writability is uncertain on the chosen filesystem.
- Condition C -> stop  
  Stop if required directories cannot be created, if outputs would be written into ambiguous shared locations, or if the workspace root is not stable enough to support the full analysis.

!!! danger "Stop Condition"

    Do not begin downloads or alignment in a workspace where raw data, processed outputs, and results are likely to overwrite each other or where directory permissions are uncertain. Continuing under those conditions risks irreversible confusion about which files belong to which stage of the pipeline.

### 3.7 Common failure modes

!!! failure "Raw and trimmed reads become mixed in one directory"

    **Symptom:** both original and cleaned FASTQ files appear together with similar names, making it unclear which files should be aligned.  
    **Likely cause:** the layout was not created in advance or output paths were improvised during trimming.  
    **Diagnosis:** inspect the read directories and compare command outputs against the intended path structure.  
    **Fix:** separate `raw_fastq/` and `trimmed_fastq/` explicitly and rerun only the affected steps with corrected paths.

!!! failure "Logs are missing when the pipeline later fails"

    **Symptom:** the user knows a command failed or behaved oddly, but no software audit or resource audit records exist.  
    **Likely cause:** the layout reserved no explicit place for logs, so diagnostic outputs were never recorded consistently.  
    **Diagnosis:** check whether `logs/software_audit/`, `logs/resource_audit/`, and pipeline log locations exist and contain dated files.  
    **Fix:** create the log structure before resuming and capture environment and resource state before rerunning critical steps.

!!! failure "Pilot outputs and later full-cohort outputs become indistinguishable"

    **Symptom:** BAM lists, filtered VCFs, or PLINK outputs are present, but it is unclear which cohort phase produced them.  
    **Likely cause:** the same filenames were reused across phases without documenting the active state of the workspace.  
    **Diagnosis:** inspect timestamps, manifest files, and run lists to determine whether outputs correspond to the pilot or a later expansion.  
    **Fix:** keep explicit run lists in `metadata/`, use phase-specific filenames where needed, and avoid scaling up until pilot outputs have been validated or archived.

!!! failure "Commands write into unexpected locations outside the project root"

    **Symptom:** output files appear in the home directory, a system temp directory, or a previous project workspace.  
    **Likely cause:** the working directory was not controlled or commands were run before the project layout was initialized.  
    **Diagnosis:** use `pwd` and inspect recent output paths against the documented project structure.  
    **Fix:** return to the project root, recreate the intended directory tree, and rerun any commands that wrote outputs to the wrong location.

### 3.8 What this step is really doing

Directory structure is a form of externalized memory for the workflow. A good layout encodes the analytical state of each file: whether it is raw evidence, cleaned evidence, an alignment product, a cohort-level genotype representation, or an interpretive result. That matters because sequencing workflows are iterative. Users often revisit trimming, rerun alignment on a subset, or regenerate filtered VCFs with adjusted thresholds.

The conceptual point is that file organization helps preserve causal ordering in the analysis. By separating raw data from derived data and intermediates from final outputs, the layout reduces the risk that later steps quietly depend on stale or misclassified files.

!!! note

    In this workflow, layout is part of provenance control. It helps ensure that the final GWAS result can be traced back through a sequence of clearly defined data transformations rather than through an opaque pile of similarly named files.

### 3.9 What carries forward

The next step, [Step 4](#4-prepare-metadata-carefully), uses the directory structure defined here to place the curated phenotype sheet and pilot run lists in a stable metadata location.

Information passed forward:

- a fixed root for all subsequent file paths
- dedicated locations for reference files, metadata, reads, BAMs, VCFs, PLINK outputs, and results
- a logging structure that supports software and resource audits

!!! note

    Metadata curation becomes much easier when the project already has a dedicated `metadata/` directory and the rest of the workflow paths are fixed in advance.

### 3.10 Reproducibility notes

This step assumes:

- the workspace root will remain stable for the duration of the project
- the user has write permission in the project directory
- later steps will honor the documented directory names rather than invent alternative paths ad hoc

Reference dependencies at this stage are indirect but important:

- the reference FASTA and its indexes will be stored in `ref/`
- phenotype and run-list files will be stored in `metadata/`
- all later path examples in the tutorial assume this layout exactly

Known risks:

- pilot and full-cohort outputs may still become mixed if filenames are reused carelessly
- users may run commands from outside the project root and create shadow outputs elsewhere
- hidden scratch or temporary-file behavior can still place large transient files outside the visible project tree

!!! warning

    Reproducibility of later steps depends on the path contract established here. If the directory layout changes mid-analysis or if outputs are written to undocumented locations, later commands may still run but the workflow will be much harder to audit or reproduce.

---

**============================== STEP 4 ==============================**

## 4. Prepare Metadata Carefully

This step creates the authoritative sample manifest for the analysis. In this tutorial, metadata curation is not clerical work. It is the step that decides which sequencing runs correspond to which animals, which phenotype each animal belongs to, which samples enter the first binary GWAS, and how sample identifiers will propagate into BAM, VCF, PLINK, and GEMMA files.

### 4.1 Purpose

Computationally, the goal here is to build a validated tab-delimited metadata table that can serve as the join key across all later workflow stages. Biologically, the goal is to encode horn-status phenotype assignments for goats in a way that is traceable to repository accessions and publication-level sample descriptions.

This step solves the central data-integration problem of the tutorial: repository metadata alone are usually insufficient to define the biological phenotype. In livestock datasets, trait labels are often described in the paper or supplement rather than directly in the SRA title. Without an explicit curated manifest, downstream commands may run successfully while connecting the wrong phenotype labels to the wrong genotype files.

> **Why this matters**  
> This metadata table is the bridge between sequencing evidence and phenotype inference. If that bridge is wrong, every later stage can still execute syntactically while producing biologically invalid results.

### 4.2 Input-Output Clarity

Inputs required for this step:

- the BioProject metadata for [`PRJNA734084`](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA734084)
- the corresponding SRA Run Selector export for the selected cohort
- the trait interpretation and sample descriptions from [Guo et al. 2021](https://pmc.ncbi.nlm.nih.gov/articles/PMC8555091/)
- the local template file [metadata/phenotype_template.tsv](resources/metadata/phenotype_template.tsv)

Expected input structures:

- Run Selector export
  - tab-delimited table
  - usually includes fields such as run accession, BioSample, instrument, library layout, and total bases
- curated phenotype template
  - tab-delimited text with the following fields:
    - `FID`
    - `IID`
    - `run_accession`
    - `biosample`
    - `bioproject`
    - `phenotype_label`
    - `phenotype_gemma`
    - `phenotype_plink`
    - `sex`
    - `keep`
    - `note`

Outputs expected from this step:

- a curated [metadata/phenotype_template.tsv](resources/metadata/phenotype_template.tsv) with one row per sequencing run used in the analysis
- stable sample identifiers that can later be copied into BAM read groups and phenotype files
- an explicit `keep` flag encoding the current analysis phase
- a metadata validation log documenting whether the table passes basic structural checks

!!! example "Metadata template structure"

    ```tsv
    FID IID run_accession biosample bioproject phenotype_label phenotype_gemma phenotype_plink sex keep note
    SRR12345678 SRR12345678 SRR12345678 SAMN12345678 PRJNA734084 horned 0 1 F 1 first-pass horned sample
    SRR12345679 SRR12345679 SRR12345679 SAMN12345679 PRJNA734084 polled 1 2 F 1 first-pass polled sample
    SRR12345680 SRR12345680 SRR12345680 SAMN12345680 PRJNA734084 PIS -9 -9 F 0 excluded from the initial binary GWAS
    ```

### 4.3 Method and Parameter Justification

The metadata table in this tutorial is intentionally explicit because multiple downstream tools interpret sample identity differently. `samtools`, `bcftools`, `PLINK`, and `GEMMA` do not share a single universal sample-mapping convention unless the user imposes one.

Key design choices and why they are justified:

- `FID` and `IID` equal to `run_accession` in the first pass
  - appropriate because the teaching cohort is initially organized as one sequencing run per analytical sample
  - reduces the risk of ID drift between BAM sample names, VCF sample columns, and PLINK phenotype files
- `phenotype_label` as a human-readable biological label
  - necessary for interpretation and auditability
- `phenotype_gemma` and `phenotype_plink` as explicit coded fields
  - avoids recoding the phenotype repeatedly in later steps
- `keep` as a phase-control variable
  - allows the same master table to support pilot, full-primary, and later extension analyses without deleting rows
- `PIS` coded but excluded initially
  - preserves the biological record without contaminating the first binary horned-versus-polled contrast

Why the encoding is currently:

- `horned` -> `phenotype_gemma = 0`, `phenotype_plink = 1`
- `polled` -> `phenotype_gemma = 1`, `phenotype_plink = 2`
- `PIS` -> `phenotype_gemma = -9`, `phenotype_plink = -9`, `keep = 0` for the first binary run

Alternative metadata strategies and when they are preferable:

- use a biological-sample identifier rather than `run_accession` as `FID/IID`
  - preferable when one animal has multiple sequencing runs that will later be merged
- maintain separate master and analysis-specific manifests
  - preferable when many cohort variants are being evaluated in parallel
- store phenotype coding outside the main sample sheet
  - preferable in highly automated pipelines, but less transparent for a first tutorial

!!! tip "When an alternative identifier strategy is preferable"

    If a single goat is represented by multiple sequencing runs, the better long-term choice is usually to assign `FID/IID` at the biological-sample level and keep run accessions as subordinate fields rather than treating every run as an independent animal.

### 4.4 Command Review and Improvement

The original step was procedural rather than executable. That is appropriate for curation itself, but the section still benefits from a concrete validation layer once the table has been filled.

#### 4.4.1 Minimal Version

Use the template and inspect it manually after curation:

```bash
column -t -s $'\t' metadata/phenotype_template.tsv | less -S
```

#### 4.4.2 Production Version

Validate the most important structural and biological rules immediately after editing. Run the checks one by one rather than as a single collapsed block, so you can see exactly which rule failed and why.

```bash
mkdir -p logs/pipeline
: > logs/pipeline/metadata_validation.txt
```

Start by checking field count. This script tests whether every data row has exactly the expected `11` tab-delimited fields. If a row has fewer or more columns, downstream parsing can silently shift values into the wrong variables.

```bash
echo "[bad_field_count]" | tee -a logs/pipeline/metadata_validation.txt
awk -F '\t' 'NF!=11 {print NR, NF, $0}' metadata/phenotype_template.tsv | tee -a logs/pipeline/metadata_validation.txt
echo | tee -a logs/pipeline/metadata_validation.txt
```

Next, check for missing required fields. This script looks for blank entries in the columns that the tutorial actually uses downstream: identifiers, accession mapping, phenotype, coded phenotype, sex, and `keep`.

```bash
echo "[missing_required_fields]" | tee -a logs/pipeline/metadata_validation.txt
awk -F '\t' 'NR>1 && ($1=="" || $2=="" || $3=="" || $4=="" || $5=="" || $6=="" || $7=="" || $8=="" || $9=="" || $10=="") {print NR, $0}' metadata/phenotype_template.tsv | tee -a logs/pipeline/metadata_validation.txt
echo | tee -a logs/pipeline/metadata_validation.txt
```

Then test whether `run_accession` is unique. This script counts how many times each run accession appears. In this tutorial, one row should represent one sequencing run, so duplicates usually mean double-counting or unresolved sample/run structure.

```bash
echo "[duplicate_run_accessions]" | tee -a logs/pipeline/metadata_validation.txt
awk -F '\t' 'NR>1 {n[$3]++} END {for (k in n) if (n[k] > 1) print k, n[k]}' metadata/phenotype_template.tsv | tee -a logs/pipeline/metadata_validation.txt
echo | tee -a logs/pipeline/metadata_validation.txt
```

Now verify that the phenotype labels are controlled vocabulary values. This script checks that the `phenotype_label` column contains only `horned`, `polled`, or `PIS`, because later phenotype coding assumes exactly those labels.

```bash
echo "[invalid_phenotype_labels]" | tee -a logs/pipeline/metadata_validation.txt
awk -F '\t' 'NR>1 && $6 !~ /^(horned|polled|PIS)$/ {print NR, $6}' metadata/phenotype_template.tsv | tee -a logs/pipeline/metadata_validation.txt
echo | tee -a logs/pipeline/metadata_validation.txt
```

Check the `keep` field separately. This script ensures the active-cohort flag is machine-readable as only `0` or `1`. If other values are allowed to persist, later sample-subsetting commands become ambiguous.

```bash
echo "[invalid_keep_values]" | tee -a logs/pipeline/metadata_validation.txt
awk -F '\t' 'NR>1 && $10 !~ /^(0|1)$/ {print NR, $10}' metadata/phenotype_template.tsv | tee -a logs/pipeline/metadata_validation.txt
echo | tee -a logs/pipeline/metadata_validation.txt
```

After that, test first-pass identifier concordance. This script checks that all rows marked `keep=1` use `FID = IID = run_accession`, which keeps sample identity stable across metadata, BAM headers, VCF sample names, and PLINK files in the first-pass workflow.

```bash
echo "[first_pass_id_mismatch]" | tee -a logs/pipeline/metadata_validation.txt
awk -F '\t' 'NR>1 && $10==1 && ($1!=$3 || $2!=$3) {print NR, $1, $2, $3}' metadata/phenotype_template.tsv | tee -a logs/pipeline/metadata_validation.txt
echo | tee -a logs/pipeline/metadata_validation.txt
```

Then check whether the human-readable phenotype labels agree with the coded phenotype columns. This script tests the explicit rule set used in the tutorial: `horned -> 0 / 1`, `polled -> 1 / 2`, and `PIS -> -9 / -9`.

```bash
echo "[phenotype_code_mismatch]" | tee -a logs/pipeline/metadata_validation.txt
awk -F '\t' 'NR>1 && (($6=="horned" && !($7==0 && $8==1)) || ($6=="polled" && !($7==1 && $8==2)) || ($6=="PIS" && !($7==-9 && $8==-9))) {print NR, $6, $7, $8}' metadata/phenotype_template.tsv | tee -a logs/pipeline/metadata_validation.txt
echo | tee -a logs/pipeline/metadata_validation.txt
```

Finally, enforce the first-pass exclusion of `PIS`. This script checks that no row marked `keep=1` is also labeled `PIS`, because the initial binary GWAS is defined only for `horned` versus normal `polled`.

```bash
echo "[first_pass_pis_violations]" | tee -a logs/pipeline/metadata_validation.txt
awk -F '\t' 'NR>1 && $10==1 && $6=="PIS" {print NR, $0}' metadata/phenotype_template.tsv | tee -a logs/pipeline/metadata_validation.txt
echo | tee -a logs/pipeline/metadata_validation.txt
```

Why this version is better:

- the curation itself is manual, but the resulting table should still be machine-validated
- the production checks focus on the exact failure modes that later break BAM/VCF/PLINK consistency
- the `keep` field is treated as part of the formal cohort definition, not as an informal comment

!!! note

    The important parameters here are the identity rules and phenotype encodings, not a specific software flag. This metadata table becomes the source of truth for sample inclusion and phenotype interpretation in every later step.

### 4.5 QC checks

| Metric | Expected Range | Concern Threshold | Interpretation |
|--------|----------------|------------------|----------------|
| Mandatory field completeness among data rows | `100%` complete | any blank required field | Missing fields break phenotype joins or downstream file generation. |
| `run_accession` uniqueness | `100%` unique for the active manifest | any duplicate run accession | Duplicates suggest double-counting or unresolved multi-run structure. |
| First-pass ID concordance | `100%` of `keep=1` rows have `FID = IID = run_accession` | any mismatch | Later BAM, VCF, and PLINK sample IDs may drift apart. |
| Allowed phenotype labels | only `horned`, `polled`, `PIS` | any other label | Biological state is not encoded consistently. |
| Phenotype-code concordance | `100%` consistent with label rules | any mismatch | Human-readable labels and analysis codes disagree. |
| `keep` field validity | only `0` or `1` | any other value | Cohort membership is not machine-readable. |
| First-pass `PIS` inclusion | `0` rows with `keep=1` and `phenotype_label=PIS` | any such row | The first binary GWAS is no longer biologically well defined. |
| One-row-per-run structure | `100%` | unresolved duplicate or merged run ambiguity | The analysis unit is unclear. |

How to compute and interpret these criteria:

- use the validation commands above after every major metadata edit
- inspect duplicate `run_accession` values before moving to pilot-run generation
- check phenotype label and phenotype code agreement explicitly rather than assuming it is obvious from the table
- review all `keep=1` rows as the formal current cohort, not just the whole manifest

!!! warning

    Metadata QC failures are especially dangerous because they often do not crash commands. Instead, they silently distort the genotype-phenotype mapping that the GWAS model assumes is correct.

### 4.6 Decision rules

Decision logic:

- Condition A -> proceed  
  Proceed if required fields are complete, `run_accession` values are unique, phenotype labels and analysis codes are consistent, all `keep=1` rows represent the intended current cohort, and no `PIS` samples remain in the first binary analysis set.
- Condition B -> investigate  
  Investigate if a small number of rows have uncertain phenotype assignment, if one or two sample identifiers are inconsistent but recoverable from the paper or Run Selector export, or if a potential multi-run sample has not yet been resolved.
- Condition C -> stop  
  Stop if phenotype assignment cannot be justified at the run level, if duplicate run accessions or unresolved sample duplications remain, or if the active `keep=1` cohort does not correspond to the intended horned-versus-polled analysis.

!!! danger "Stop Condition"

    Do not create pilot run lists or phenotype files from a metadata table that still contains ambiguous phenotype mapping, duplicate run identities, or `PIS` samples marked `keep=1` for the initial binary GWAS. Continuing from that table would invalidate the downstream association design.

### 4.7 Common failure modes

!!! failure "Phenotype labels cannot be matched confidently to SRA runs"

    **Symptom:** the Run Selector export contains accessions, but the horn-status labels exist only in the paper or supplement and cannot be aligned cleanly.  
    **Likely cause:** repository metadata do not carry the biological phenotype explicitly.  
    **Diagnosis:** compare run accession, BioSample, paper sample names, and supplementary tables side by side before filling the template.  
    **Fix:** exclude any run whose phenotype cannot be justified unambiguously and record that exclusion in the `note` field or a separate curation log.

!!! failure "The same animal is represented more than once without being recognized"

    **Symptom:** one biological sample appears to contribute multiple rows that are later treated as independent animals.  
    **Likely cause:** multiple sequencing runs or duplicated repository entries were not identified during curation.  
    **Diagnosis:** inspect repeated BioSample identifiers, paper sample names, and note whether multiple run accessions point to the same animal.  
    **Fix:** decide explicitly whether to merge runs later or exclude duplicates from the first pass; do not let them remain as silent pseudoreplicates.

!!! failure "Human-readable phenotype labels and coded phenotype columns disagree"

    **Symptom:** a row is labeled `horned`, but `phenotype_gemma` or `phenotype_plink` encodes it as if it were `polled`, or vice versa.  
    **Likely cause:** manual editing introduced inconsistent recoding.  
    **Diagnosis:** run the code-concordance checks immediately after editing the table.  
    **Fix:** regenerate or manually correct the coded phenotype fields so they follow a single documented mapping.

!!! failure "`keep=1` rows do not reflect the intended analysis phase"

    **Symptom:** pilot files include excluded samples, `PIS` rows, or extension-cohort samples that were not meant for the current run.  
    **Likely cause:** the `keep` field was treated informally and not audited before downstream file generation.  
    **Diagnosis:** filter the table to `keep=1` and review those rows as the active cohort definition.  
    **Fix:** reset `keep` systematically before generating pilot lists and store phase-specific validation outputs.

### 4.8 What this step is really doing

The metadata table is the statistical join layer of the entire pipeline. Read-level evidence and genotype matrices have no phenotypic meaning until they are attached to a sample manifest that defines who each sample is and which trait state it represents. In that sense, metadata curation is part of the model specification, not a preprocessing footnote.

This matters because metadata errors are not random noise. They change the inferential target itself. A mislabeled phenotype is equivalent to fitting the association model on the wrong response variable. A duplicated animal masquerading as two independent samples changes the effective sample size and relatedness structure. An inconsistent ID map breaks the link between biological sample and genotype vector.

!!! note

    The key reasoning point is that genotype quality cannot rescue phenotype misassignment. Even perfect BAMs and high-confidence SNPs produce invalid GWAS results if the sample manifest is wrong.

### 4.9 What carries forward

The next step, [Step 5](#5-download-the-reference-genome), does not use the phenotype table directly, but the following step, [Step 6](#6-build-a-pilot-run-list), depends on it immediately.

Information passed forward:

- a curated set of run accessions
- stable `FID/IID` choices for downstream phenotype and genotype files
- machine-readable phenotype encodings for PLINK and GEMMA
- a validated `keep` field that defines the current analysis cohort

!!! note

    The pilot run list and phenotype files generated later are only as correct as the `keep`, `run_accession`, and phenotype columns defined here.

### 4.10 Reproducibility notes

This step depends on:

- [metadata/phenotype_template.tsv](resources/metadata/phenotype_template.tsv)
- the Run Selector export for [`PRJNA734084`](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA734084)
- the sample descriptions in [Guo et al. 2021](https://pmc.ncbi.nlm.nih.gov/articles/PMC8555091/)
- the shell environment from [Step 2](#2-software) for validation commands such as `awk`, `column`, and `tee`

Assumptions:

- the first-pass cohort can be represented as one analytical row per sequencing run
- phenotype assignment is recoverable from the paper and repository metadata
- the first binary GWAS excludes `PIS`
- `FID` and `IID` are intentionally synchronized with `run_accession` for the first pass

Known risks:

- incomplete or ambiguous livestock metadata in public repositories
- unnoticed multi-run or duplicate-sample structure
- phenotype miscoding during manual editing
- cohort drift if `keep` flags are changed without revalidation
- batch effects later if metadata from multiple BioProjects are merged without explicit documentation

!!! warning

    Reproducibility of the entire tutorial depends heavily on this table. If phenotype mapping, identifier choices, or `keep` assignments are changed without a recorded validation pass, later outputs may still be generated but will be much harder to trust or reproduce.

---

**============================== STEP 5 ==============================**

## 5. Download the Reference Genome

This step fixes the reference coordinate system for the entire workflow. In a resequencing pipeline, the reference genome is not just a background file. It defines where reads align, how genomic positions are labeled, which alleles are considered reference versus alternate, and how later annotation and visualization are interpreted.

### 5.1 Purpose

Computationally, the goal here is to obtain one goat reference FASTA, place it in the project workspace, and create the index files required for alignment and region-based sequence access. Biologically, the goal is to lock the horn-status GWAS onto a single goat assembly so that BAM coordinates, variant coordinates, annotation, and biological interpretation all refer to the same genome.

This step solves a major source of hidden inconsistency in livestock genomics: reference drift. If alignment uses one assembly, annotation uses another, and later interpretation uses a third naming system, the pipeline may still run, but chromosome positions and candidate regions become difficult or impossible to interpret correctly.

The tutorial uses the goat ARS1 reference assembly, which is represented in official NCBI resources as [`GCF_001704415.1` ARS1](https://www.ncbi.nlm.nih.gov/genome/annotation_euk/Capra_hircus/102/) and is the assembly referred to elsewhere in the tutorial as `GCA_001704415.1`.

> **Why this matters**  
> The reference genome is the coordinate contract of the pipeline. Once it is fixed, every later file derives meaning from it. If it changes mid-analysis, positional comparisons across BAMs, VCFs, plots, and annotations are no longer guaranteed to be coherent.

### 5.2 Input-Output Clarity

Inputs required for this step:

- one goat ARS1 genomic FASTA obtained from an official source
- the project directory layout established in [Step 3](#3-project-layout)
- the software environment from [Step 2](#2-software), especially `bwa`, `samtools`, and shell utilities for auditing

Expected input object:

- `ref/ARS1.fa`
  - plain FASTA text file
  - one sequence record per chromosome or scaffold
  - should represent the chosen ARS1 coordinate system consistently

Outputs expected from this step:

- `ref/ARS1.fa`
  - the canonical reference FASTA used throughout the tutorial
- `ref/ARS1.fa.fai`
  - `samtools faidx` index
- `ref/ARS1.fa.amb`
- `ref/ARS1.fa.ann`
- `ref/ARS1.fa.bwt`
- `ref/ARS1.fa.pac`
- `ref/ARS1.fa.sa`
  - `bwa` index sidecar files
- optional reference audit logs in `logs/pipeline/`

Biological and structural expectations for the ARS1 reference:

- the assembly is a goat reference assembly
- official NCBI annotation resources list ARS1 as a reference assembly with `30` assembled chromosomes plus unplaced scaffolds
- the file may use accession-style sequence names rather than simplified `chr1`, `chr2`, etc., depending on the source FASTA

!!! example "Expected reference-related files"

    ```text
    ref/ARS1.fa
    ref/ARS1.fa.fai
    ref/ARS1.fa.amb
    ref/ARS1.fa.ann
    ref/ARS1.fa.bwt
    ref/ARS1.fa.pac
    ref/ARS1.fa.sa
    ```

### 5.3 Method and Parameter Justification

ARS1 is used here because it is the assembly already aligned with the rest of the tutorial's sample interpretation and downstream tooling. The relevant issue is not whether ARS1 is the newest possible goat assembly, but whether one stable coordinate system is used consistently from alignment through GWAS interpretation.

Why ARS1 is appropriate for this tutorial:

- it is a recognized goat reference assembly in official NCBI resources
- the rest of the tutorial already assumes this assembly in file naming and interpretation
- it is appropriate for short-read goat resequencing workflows and widely used in existing goat analyses

Why the FASTA is indexed with both `bwa` and `samtools`:

- `bwa index`
  - required before short reads can be aligned efficiently with `bwa mem`
- `samtools faidx`
  - required for rapid region lookup by tools such as `bcftools mpileup` and other downstream utilities

Why the local name `ref/ARS1.fa` is useful:

- it avoids extremely long assembly filenames in every command
- it standardizes the path used across the tutorial
- it makes it easier to audit whether all commands are pointing to the same file

Alternative reference strategies and when they are preferable:

- use the RefSeq FASTA explicitly rather than the GenBank counterpart
  - preferable when downstream annotation tools or databases are built around RefSeq naming conventions
- use a newer goat assembly
  - preferable when the goal is novel comparative work rather than consistency with this tutorial's coordinate system
- use a graph or pangenome reference
  - preferable for advanced structural-variation analyses, but not for a first end-to-end short-read GWAS tutorial

!!! tip "When an alternative reference choice is preferable"

    If your downstream annotation and gene models are strictly tied to RefSeq resources, choose the RefSeq ARS1 FASTA and keep that choice consistent everywhere instead of mixing a GenBank FASTA with RefSeq-based annotation objects.

### 5.4 Command Review and Improvement

The original step correctly captured the essential indexing commands, but it did not distinguish between obtaining the reference and validating that the local FASTA really represents the intended coordinate system.

#### 5.4.1 Minimal Version

After placing the chosen ARS1 FASTA at `ref/ARS1.fa`, create the required indexes:

```bash
bwa index ref/ARS1.fa
samtools faidx ref/ARS1.fa
```

#### 5.4.2 Production Version

Index the reference and record a minimal audit of its identity and readiness. Run the commands one by one so that indexing failures and reference-identity problems are easier to diagnose.

```bash
mkdir -p logs/pipeline
: > logs/pipeline/reference_validation.txt
```

Start by building the `bwa` index. This command creates the sidecar files needed for short-read alignment, including the FM-index structures used by `bwa mem` to search the reference efficiently.

```bash
bwa index ref/ARS1.fa
```

Then build the FASTA index with `samtools faidx`. This command creates `ref/ARS1.fa.fai`, which allows rapid sequence lookup by contig and coordinate and is required by many downstream tools.

```bash
samtools faidx ref/ARS1.fa
```

Next, check that the main FASTA and all expected index sidecar files exist. This command confirms that the alignment and FASTA indexes were actually created and are visible at the expected paths.

```bash
echo "[reference_file]" | tee -a logs/pipeline/reference_validation.txt
ls -lh ref/ARS1.fa ref/ARS1.fa.fai ref/ARS1.fa.amb ref/ARS1.fa.ann ref/ARS1.fa.bwt ref/ARS1.fa.pac ref/ARS1.fa.sa | tee -a logs/pipeline/reference_validation.txt
echo | tee -a logs/pipeline/reference_validation.txt
```

After that, record a checksum for the FASTA itself. This command creates a reproducible fingerprint of the exact reference sequence file used in the analysis, which is useful when the same assembly name can exist in multiple local copies or downloads.

```bash
echo "[reference_sha256]" | tee -a logs/pipeline/reference_validation.txt
shasum -a 256 ref/ARS1.fa | tee -a logs/pipeline/reference_validation.txt
echo | tee -a logs/pipeline/reference_validation.txt
```

Then inspect the FASTA headers directly. This command previews the first few sequence names so you can confirm that chromosome and contig naming look consistent with the coordinate system expected later in alignment, calling, and plotting.

```bash
echo "[first_fasta_headers]" | tee -a logs/pipeline/reference_validation.txt
grep '^>' ref/ARS1.fa | head -n 10 | tee -a logs/pipeline/reference_validation.txt
echo | tee -a logs/pipeline/reference_validation.txt
```

Next, inspect the `.fai` index preview. This command shows the first two columns of the FASTA index, which provide the contig name and sequence length used by coordinate-aware tools.

```bash
echo "[fai_preview]" | tee -a logs/pipeline/reference_validation.txt
cut -f1,2 ref/ARS1.fa.fai | head -n 10 | tee -a logs/pipeline/reference_validation.txt
echo | tee -a logs/pipeline/reference_validation.txt
```

Finally, count the number of indexed sequence records. This command gives a simple summary of how many contigs or chromosomes are represented in the FASTA index, which helps catch truncated or incomplete reference files.

```bash
echo "[sequence_record_count]" | tee -a logs/pipeline/reference_validation.txt
wc -l ref/ARS1.fa.fai | tee -a logs/pipeline/reference_validation.txt
echo | tee -a logs/pipeline/reference_validation.txt
```

Why this version is better:

- the minimal version is sufficient for the pipeline to run
- the production version verifies that the FASTA exists, that the expected index sidecars were created, and that sequence naming can be inspected before alignment begins
- `shasum -a 256` provides a reproducible fingerprint of the exact FASTA used in the analysis

!!! note

    The most important issue is not the transport mechanism used to obtain the FASTA. It is whether the analysis uses one stable, documented reference file whose identity can be verified later.

### 5.5 QC checks

| Metric | Expected Range | Concern Threshold | Interpretation |
|--------|----------------|------------------|----------------|
| Reference FASTA presence | exactly one active `ref/ARS1.fa` | missing file or multiple competing reference FASTAs used interchangeably | The coordinate system is not fixed unambiguously. |
| `bwa` index completeness | all `5` expected sidecar files present | any missing sidecar file | Alignment cannot proceed reliably. |
| `faidx` index presence | `ref/ARS1.fa.fai` exists | missing `.fai` | Region-based access for calling and inspection will fail. |
| Sequence-record count in `.fai` | at least `30` assembled chromosomal records plus additional sequences expected | `<30` total records or obviously truncated file | The FASTA may be incomplete or not represent the intended assembly. |
| FASTA fingerprinting | one recorded checksum | no checksum or undocumented file replacement | Later reproducibility is weakened. |
| Naming-system consistency | one stable header style across the pipeline | mixed or changing sequence naming conventions | Later BAM/VCF/annotation joins may become confusing or incompatible. |

How to compute and interpret these criteria:

- verify the presence of all index files immediately after running the indexing commands
- inspect the first FASTA headers and `.fai` preview to understand the naming convention before alignment
- use the `.fai` line count as a basic sanity check that the FASTA is not obviously truncated
- record a checksum once and treat any later checksum change as a different reference object, even if the local filename is unchanged

!!! warning

    Reference QC failures are especially destructive because they propagate into every coordinate-bearing output in the workflow. If the reference is wrong or unstable, later BAMs and VCFs can no longer be interpreted with confidence, even if they were generated without command-line errors.

### 5.6 Decision rules

Decision logic:

- Condition A -> proceed  
  Proceed if `ref/ARS1.fa` exists, `bwa` and `samtools` indexes are complete, the FASTA headers appear coherent, and the file identity has been recorded.
- Condition B -> investigate  
  Investigate if the file indexes successfully but the header naming is unexpected, the total sequence-record count looks suspicious, or there is uncertainty about whether the file is the GenBank or RefSeq representation of ARS1.
- Condition C -> stop  
  Stop if the reference cannot be indexed cleanly, if the FASTA appears truncated or inconsistent, or if multiple competing goat references are already present and the active one is not documented clearly.

!!! danger "Stop Condition"

    Do not align reads until one specific ARS1 FASTA has been fixed, indexed, and documented. If the coordinate system is uncertain at this stage, every later BAM and VCF will inherit that uncertainty.

### 5.7 Common failure modes

!!! failure "The wrong goat assembly is downloaded or reused"

    **Symptom:** the FASTA exists, but later chromosome names, positions, or annotation resources do not agree with the rest of the tutorial.  
    **Likely cause:** a different goat assembly, such as an older or alternative build, was downloaded or copied into `ref/ARS1.fa`.  
    **Diagnosis:** inspect FASTA headers, compare the documented accession and assembly name, and review the checksum log.  
    **Fix:** replace the file with the intended ARS1 FASTA, regenerate all indexes, and discard any downstream outputs created from the wrong reference.

!!! failure "The FASTA is incomplete or corrupted"

    **Symptom:** indexing fails, the `.fai` record count is suspiciously low, or the file size is implausibly small.  
    **Likely cause:** interrupted download, partial decompression, or manual file corruption.  
    **Diagnosis:** rerun the reference validation audit and inspect the checksum and header preview.  
    **Fix:** reacquire the FASTA from the original source, overwrite the damaged file, and rebuild all indexes.

!!! failure "Annotation resources do not match the alignment reference"

    **Symptom:** later gene annotation or interpretation uses a different assembly naming system or coordinate basis.  
    **Likely cause:** the FASTA was chosen from one assembly representation while annotation databases were pulled from another or from a different build entirely.  
    **Diagnosis:** compare the assembly identity used for the FASTA with the annotation source and sequence naming scheme.  
    **Fix:** rebuild or redownload the annotation resource so it matches the chosen ARS1 reference exactly, or restart from a single consistent reference choice.

!!! failure "Sequence names look unfamiliar and are assumed to be wrong"

    **Symptom:** FASTA headers use accession-style identifiers rather than simplified `chr` names, and the user suspects the wrong file was downloaded.  
    **Likely cause:** official NCBI FASTAs often use accession-based naming conventions.  
    **Diagnosis:** inspect the header preview and compare it against the assembly source and `.fai` output.  
    **Fix:** keep the naming system if it is internally consistent; do not rename sequence headers ad hoc unless every downstream resource will be updated to match.

### 5.8 What this step is really doing

Reference genomes provide the coordinate geometry of the entire pipeline. Read alignment is not just about matching sequences; it is about mapping short fragments into a fixed positional system. Variant calling then expresses differences relative to the reference allele at those positions. Association results, annotation, and follow-up interpretation all inherit that positional system.

The key conceptual point is that a variant is not defined only by its observed alternate allele. It is defined relative to a reference sequence at a reference position. If the reference changes, the representation of the same biological signal may also change. That is why reference choice must be frozen early and documented explicitly.

!!! note

    In this workflow, the reference genome is the coordinate backbone connecting sequencing evidence to biological interpretation. Stability of that backbone matters as much as correctness of the aligner or caller.

### 5.9 What carries forward

The next step, [Step 6](#6-build-a-pilot-run-list), returns briefly to cohort organization, but the indexed reference established here will be consumed directly in [Step 10](#10-align-to-the-goat-reference) and [Step 11](#11-joint-snp-calling).

Information passed forward:

- one fixed reference FASTA path: `ref/ARS1.fa`
- complete `bwa` and `samtools` indexes
- documented header naming and file identity

!!! note

    Even though the immediate next step is metadata-derived run-list generation, the analysis now has a frozen coordinate system, which prevents later ambiguity when alignment and variant calling begin.

### 5.10 Reproducibility notes

This step depends on:

- the software stack from [Step 2](#2-software), especially `bwa` and `samtools`
- the project layout from [Step 3](#3-project-layout)
- official NCBI reference resources for goat ARS1, including the [`Capra hircus` annotation report for ARS1](https://www.ncbi.nlm.nih.gov/genome/annotation_euk/Capra_hircus/102/)

Assumptions:

- the local file `ref/ARS1.fa` represents the intended ARS1 coordinate system
- the same reference file will be used for alignment, variant calling, and any annotation or visualization performed later
- sequence names will not be renamed ad hoc after indexing

Known risks:

- confusion between GenBank and RefSeq representations of ARS1
- accidental substitution of another goat assembly under the same local filename
- checksum drift if the reference file is replaced after indexing
- sequence-name incompatibility if external annotation resources are chosen carelessly

!!! warning

    Reproducibility of all coordinate-bearing outputs depends on this file. If `ref/ARS1.fa` changes after BAMs or VCFs have been created, those outputs should be treated as belonging to a different analysis and should not be mixed with results from the new reference.

---

**============================== STEP 6 ==============================**

## 6. Build a Pilot Run List

This step converts the curated master metadata table into the specific cohort files that the pilot analysis will actually use. It is the first point at which the full manifest is reduced to an active analysis set. From here onward, the workflow no longer operates on all possible samples, but on the subset encoded by `keep=1`.

### 6.1 Purpose

Computationally, the goal here is to derive machine-readable pilot cohort files from the validated metadata table. Biologically, the goal is to lock the first horned-versus-polled analysis to a concrete set of goat samples and phenotype encodings that can be passed consistently into download, alignment, PLINK, and later GWAS steps.

This step solves a common cohort-definition problem: a master metadata table may describe many candidate rows, but downstream tools need simple phase-specific files with exact sample membership and exact column structure. If those derived files are not generated deterministically, the active cohort can drift away from the curated manifest without the user noticing.

> **Why this matters**  
> This is the point where the abstract pilot cohort becomes operational. Every subsequent command that loops over samples or loads phenotype data will inherit whatever this step writes to disk.

### 6.2 Input-Output Clarity

Input required for this step:

- the validated master table [metadata/phenotype_template.tsv](resources/metadata/phenotype_template.tsv)

Critical input fields used here:

- `run_accession`
  - used to generate the pilot sequencing run list
- `FID`, `IID`
  - used for phenotype and covariate files
- `phenotype_plink`
  - used for the PLINK phenotype file
- `sex`
  - used to derive a numeric sex covariate
- `keep`
  - used to define the active pilot cohort

Outputs expected from this step:

- `metadata/pilot_runs.txt`
  - one run accession per line
  - used by download, trimming, and alignment loops
- `metadata/polled.plink.pheno`
  - three-column PLINK phenotype file: `FID IID phenotype`
- `metadata/sex.plink.cov`
  - three-column covariate file: `FID IID sex_code`
- optional `logs/pipeline/pilot_manifest_validation.txt`
  - validation report confirming that the derived files are consistent

Expected structure examples:

!!! example "Derived pilot files"

    ```text
    metadata/pilot_runs.txt
    SRR12345678
    SRR12345679
    ```
    
    ```tsv
    metadata/polled.plink.pheno
    SRR12345678 SRR12345678 1
    SRR12345679 SRR12345679 2
    ```
    
    ```tsv
    metadata/sex.plink.cov
    SRR12345678 SRR12345678 0
    SRR12345679 SRR12345679 1
    ```

Here, the tutorial-specific coding remains:

- PLINK phenotype:
  - `1` for `horned`
  - `2` for `polled`
- sex covariate:
  - `1` for male
  - `0` for female

### 6.3 Method and Parameter Justification

This step derives analysis-specific files from the master manifest rather than editing small ad hoc files by hand. That design is justified because the metadata table is already the curated source of truth, and derived cohort files should be reproducible projections of that table rather than independent manually maintained objects.

Why `keep=1` is used as the cohort selector:

- it allows the same master table to support pilot, full-primary, and later extension phases
- it reduces the chance that samples disappear from the analysis simply because they were omitted from a hand-written run list
- it makes cohort changes auditable as metadata edits rather than undocumented file replacements

Why separate files are generated:

- `pilot_runs.txt`
  - optimized for shell loops and download commands
- `polled.plink.pheno`
  - matches PLINK's expected phenotype-file structure
- `sex.plink.cov`
  - provides a simple covariate file for later association steps or QC checks

Why deterministic ordering matters:

- stable sample order improves reproducibility
- deterministic files are easier to compare across reruns
- later tools often assume that phenotype and genotype files refer to the same cohort, even when they do not require identical row order at this stage

Alternative strategies and when they are preferable:

- maintain separate pilot-only metadata tables
  - preferable when many different cohort subsets are tested in parallel
- generate GEMMA phenotype files directly here
  - preferable if the workflow is built entirely around GEMMA and family/sample order is already fixed
- use a workflow manager to derive manifests automatically
  - preferable in more automated production pipelines, but heavier than needed for this tutorial

!!! tip "When a different manifest strategy is preferable"

    If you plan to compare many cohort definitions systematically, it is often cleaner to generate phase-specific manifest files from a single master table with scripted targets rather than editing the `keep` column repeatedly by hand.

### 6.4 Command Review and Improvement

The original commands captured the core logic, but they did not enforce deterministic run ordering or verify that the three derived files all represent the same active cohort.

#### 6.4.1 Minimal Version

```bash
awk -F '\t' 'NR>1 && $10==1 {print $3}' metadata/phenotype_template.tsv > metadata/pilot_runs.txt
awk -F '\t' 'BEGIN{OFS="\t"} NR>1 && $10==1 {print $1,$2,$8}' metadata/phenotype_template.tsv > metadata/polled.plink.pheno
awk -F '\t' 'BEGIN{OFS="\t"} NR>1 && $10==1 {sex=($9=="M"?1:0); print $1,$2,sex}' metadata/phenotype_template.tsv > metadata/sex.plink.cov
```

#### 6.4.2 Production Version

Create the pipeline log directory and initialize a dedicated validation log first. This gives the cohort-derivation step its own audit trail.

```bash
mkdir -p logs/pipeline
: > logs/pipeline/pilot_manifest_validation.txt
```

Materialize the active pilot cohort into its own manifest. This converts the `keep` logic from an implicit filter into an explicit cohort file that can be validated and archived.

```bash
awk -F '\t' 'BEGIN{OFS="\t"} NR==1 || $10==1 {print}' \
  metadata/phenotype_template.tsv > metadata/pilot_manifest.tsv
```

Derive the run list from the pilot manifest and sort it uniquely. This makes the pilot download order deterministic and removes accidental duplicates.

```bash
awk -F '\t' 'NR>1 && $10==1 {print $3}' \
  metadata/pilot_manifest.tsv | sort -u > metadata/pilot_runs.txt
```

Create the PLINK phenotype file from the pilot manifest. This file carries the phenotype coding into the genotype-matrix steps later in the workflow.

```bash
awk -F '\t' 'BEGIN{OFS="\t"} NR>1 {print $1,$2,$8}' \
  metadata/pilot_manifest.tsv > metadata/polled.plink.pheno
```

Create the sex covariate file from the same manifest. This keeps phenotype and covariate derivation tied to the same active cohort definition.

```bash
awk -F '\t' 'BEGIN{OFS="\t"} NR>1 {sex=($9=="M"?1:0); print $1,$2,sex}' \
  metadata/pilot_manifest.tsv > metadata/sex.plink.cov
```

Now record the number of active manifest rows. This is the reference count that the derived run, phenotype, and covariate files should agree with.

```bash
echo "[pilot_manifest_rows]" | tee -a logs/pipeline/pilot_manifest_validation.txt
awk 'END{print NR-1}' metadata/pilot_manifest.tsv | tee -a logs/pipeline/pilot_manifest_validation.txt
echo | tee -a logs/pipeline/pilot_manifest_validation.txt
```

Check the number of pilot runs. This confirms how many sequencing runs will actually be downloaded and processed.

```bash
echo "[pilot_runs_count]" | tee -a logs/pipeline/pilot_manifest_validation.txt
wc -l metadata/pilot_runs.txt | tee -a logs/pipeline/pilot_manifest_validation.txt
echo | tee -a logs/pipeline/pilot_manifest_validation.txt
```

Check the phenotype-file row count. This ensures the phenotype file still represents the same active cohort.

```bash
echo "[plink_pheno_count]" | tee -a logs/pipeline/pilot_manifest_validation.txt
wc -l metadata/polled.plink.pheno | tee -a logs/pipeline/pilot_manifest_validation.txt
echo | tee -a logs/pipeline/pilot_manifest_validation.txt
```

Check the covariate-file row count. This verifies that the sex covariate file was derived for the same set of samples.

```bash
echo "[plink_cov_count]" | tee -a logs/pipeline/pilot_manifest_validation.txt
wc -l metadata/sex.plink.cov | tee -a logs/pipeline/pilot_manifest_validation.txt
echo | tee -a logs/pipeline/pilot_manifest_validation.txt
```

Inspect duplicate pilot runs explicitly. Any output here is a warning that the same run may enter the analysis more than once.

```bash
echo "[duplicate_pilot_runs]" | tee -a logs/pipeline/pilot_manifest_validation.txt
sort metadata/pilot_runs.txt | uniq -d | tee -a logs/pipeline/pilot_manifest_validation.txt
echo | tee -a logs/pipeline/pilot_manifest_validation.txt
```

Finally, preview the pilot manifest itself. This makes it easier to catch obvious phenotype or inclusion mistakes before downloads begin.

```bash
echo "[pilot_manifest_preview]" | tee -a logs/pipeline/pilot_manifest_validation.txt
column -t -s $'\t' metadata/pilot_manifest.tsv | head -n 12 | tee -a logs/pipeline/pilot_manifest_validation.txt
echo | tee -a logs/pipeline/pilot_manifest_validation.txt
```

Why this version is better:

- the production version creates an explicit `pilot_manifest.tsv` so the active pilot cohort is materialized, not just implied
- `sort -u` ensures that the run list is deterministic and duplicate-free
- validation checks compare sample counts across all derived files before downloads begin

!!! note

    The important improvement here is not syntactic elegance. It is converting the active cohort into explicit files that can be validated and archived, so later steps do not depend on an uninspected interpretation of the `keep` column.

### 6.5 QC checks

| Metric | Expected Range | Concern Threshold | Interpretation |
|--------|----------------|------------------|----------------|
| Active pilot sample count | typically `16-20` | `<16` or unexpectedly large | The pilot may be too small to be instructive or too large for a true pilot. |
| `pilot_runs.txt` uniqueness | `100%` unique run accessions | any duplicate line | Duplicate runs risk pseudoreplication or repeated downloads. |
| Manifest-to-run count concordance | identical counts between `keep=1` rows and run-list lines | any mismatch | The active cohort was not projected correctly. |
| Phenotype-file row count | equal to active pilot sample count | any mismatch | The phenotype file does not represent the full active cohort. |
| Covariate-file row count | equal to active pilot sample count | any mismatch | The covariate file does not represent the full active cohort. |
| First-pass phenotype composition | only `horned` and `polled` among active rows | any `PIS` or unexpected label | The binary pilot design has been violated. |
| Sex-code validity in `sex.plink.cov` | only `0` or `1` | any other value | Covariate encoding is inconsistent. |
| Empty-line count in derived files | `0` | any empty line | Downstream commands may fail or parse incorrectly. |

How to compute and interpret these criteria:

- compare `awk 'END{print NR-1}' metadata/pilot_manifest.tsv` with `wc -l` on the derived files
- check `uniq -d` on `pilot_runs.txt` to ensure no duplicated runs
- review the active rows in `pilot_manifest.tsv`, not just the master table, because that file defines the current phase operationally
- treat count mismatches as structural errors rather than minor formatting issues

!!! warning

    Derived cohort-file errors are dangerous because they can survive quietly into download and analysis steps. A mismatched run list or phenotype file often does not fail immediately; it simply makes later sample-level results inconsistent.

### 6.6 Decision rules

Decision logic:

- Condition A -> proceed  
  Proceed if the active pilot cohort size is as intended, `pilot_runs.txt` contains unique accessions, and all derived phenotype/covariate files have matching row counts and valid encodings.
- Condition B -> investigate  
  Investigate if counts are close but not identical, if the pilot size differs slightly from expectation, or if one or two rows contain questionable sex or phenotype encodings that can still be repaired from the master manifest.
- Condition C -> stop  
  Stop if the run list contains duplicates, if the derived files disagree on cohort size, or if the active pilot cohort still includes rows inconsistent with the intended horned-versus-polled analysis.

!!! danger "Stop Condition"

    Do not begin FASTQ download from `metadata/pilot_runs.txt` unless the run list, PLINK phenotype file, and covariate file all represent the same validated active cohort. If these files diverge here, every later sample-level result becomes harder to interpret and reconcile.

### 6.7 Common failure modes

!!! failure "`pilot_runs.txt` contains duplicate run accessions"

    **Symptom:** the same `SRR...` accession appears more than once, causing repeated downloads or repeated sample processing.  
    **Likely cause:** the master metadata table contains duplicate active rows or the run list was generated without uniqueness checks.  
    **Diagnosis:** run `sort metadata/pilot_runs.txt | uniq -d` and inspect the active manifest rows for those accessions.  
    **Fix:** resolve the duplication in the master metadata table, regenerate the pilot manifest, and rebuild all derived files.

!!! failure "The phenotype file and run list have different numbers of samples"

    **Symptom:** download loops process one set of samples while PLINK later sees a different set of rows.  
    **Likely cause:** one derived file was regenerated after a metadata edit and another was not.  
    **Diagnosis:** compare line counts across `pilot_runs.txt`, `polled.plink.pheno`, and `sex.plink.cov`.  
    **Fix:** regenerate all derived cohort files together from the same current master manifest rather than updating them individually.

!!! failure "`PIS` or excluded samples leak into the pilot cohort"

    **Symptom:** the pilot run list includes samples that were not intended for the first binary GWAS.  
    **Likely cause:** `keep` flags were not updated carefully before file generation.  
    **Diagnosis:** inspect `metadata/pilot_manifest.tsv` and confirm that active rows contain only the intended phenotype classes.  
    **Fix:** correct the `keep` field in the master metadata table, rerun the derivation commands, and revalidate counts and composition.

!!! failure "Covariate coding is inconsistent with the metadata table"

    **Symptom:** the sex covariate file contains missing values or unexpected numeric codes.  
    **Likely cause:** sex values in the master table were missing, nonstandard, or recoded inconsistently.  
    **Diagnosis:** inspect the `sex` column in the active manifest and compare it with the generated `sex.plink.cov` values.  
    **Fix:** standardize the sex column in the master metadata table before regeneration and document the coding convention used.

### 6.8 What this step is really doing

This step is an example of cohort materialization. The master metadata table describes the universe of potentially usable samples, but most computational tools do not operate on that abstract universe. They operate on concrete file objects that define one active analysis set. `pilot_runs.txt` defines which sequencing datasets will be fetched and processed. The PLINK phenotype and covariate files define how those same samples will later enter statistical analyses.

The conceptual point is that a cohort is not only a biological idea. It is also a collection of synchronized file representations. A mismatch among those representations means the computational cohort and the biological cohort are no longer the same object.

!!! note

    In this workflow, the pilot cohort becomes real only when its sample membership is written consistently into run lists and phenotype files. That materialization step is where many subtle reproducibility problems either get prevented or introduced.

### 6.9 What carries forward

The next step, [Step 7](#7-download-fastq-files), consumes `metadata/pilot_runs.txt` directly to retrieve the sequencing data for the active pilot cohort.

Information passed forward:

- `metadata/pilot_runs.txt`
  - the sequencing runs that will actually be downloaded
- `metadata/polled.plink.pheno`
  - the pilot phenotype encoding for PLINK-based downstream steps
- `metadata/sex.plink.cov`
  - the pilot sex covariate file
- optionally `metadata/pilot_manifest.tsv`
  - a frozen record of the active pilot cohort

!!! note

    The downstream download and analysis steps do not reinterpret the master metadata table directly. They trust the files created here, which is why validation at this stage matters so much.

### 6.10 Reproducibility notes

This step depends on:

- the validated master metadata table from [Step 4](#4-prepare-metadata-carefully)
- the project layout from [Step 3](#3-project-layout)
- shell tools such as `awk`, `sort`, `uniq`, `wc`, and `tee`

Assumptions:

- `keep=1` correctly identifies the intended pilot cohort
- each active row corresponds to one sequencing run that should be processed independently in the pilot
- `phenotype_plink` and `sex` have already been curated and validated upstream

Known risks:

- stale derived files if the master metadata table changes after file generation
- duplicated or excluded samples remaining active because the run list was not regenerated
- pilot files becoming inconsistent if regenerated separately rather than as a set
- later sample-order assumptions being violated if cohort files are edited manually

!!! warning

    Reproducibility of the active pilot cohort depends on regenerating these files whenever the master manifest changes. If `metadata/phenotype_template.tsv` is edited after these files are created, the safest assumption is that the derived files are stale until rebuilt and revalidated.

---

**============================== STEP 7 ==============================**

## 7. Download FASTQ Files

This step materializes the active pilot cohort as actual sequencing files in the workspace. Up to this point, the cohort exists as metadata and manifest files. Here, each selected SRA accession is converted into paired-end `FASTQ.gz` files that can be inspected, trimmed, aligned, and ultimately incorporated into the GWAS.

### 7.1 Purpose

Computationally, the goal here is to retrieve the sequencing data for the active pilot cohort, convert archive-format records into paired-end FASTQ files, and compress them into a stable on-disk representation for downstream analysis. Biologically, the goal is to ensure that the horned-versus-polled pilot cohort is represented by the actual read data corresponding to the curated run accessions selected in [Step 6](#6-build-a-pilot-run-list).

This step solves an important format-conversion problem: the SRA archive is not itself the final analysis format used by the rest of the pipeline. Short-read QC, trimming, and alignment operate on FASTQ files with preserved mate pairing. If download and conversion are incomplete, the workflow may proceed with missing or truncated read pairs and the resulting technical failures can masquerade as biological poor quality.

> **Why this matters**  
> The pilot cohort is only actionable once every curated run accession has been converted into the paired read files that downstream tools expect. This step turns cohort membership into read-level evidence.

### 7.2 Input-Output Clarity

Inputs required for this step:

- the active pilot run list [metadata/pilot_runs.txt](resources/metadata/pilot_runs.txt)
- the software environment from [Step 2](#2-software), especially `prefetch`, `fasterq-dump`, `pigz`, and `parallel`
- adequate disk and temporary space as planned in [Compute Envelope](#compute-envelope)
- the directory structure from [Step 3](#3-project-layout), especially `raw_fastq/` and `logs/`

Expected input structure:

- `metadata/pilot_runs.txt`
  - one SRA run accession per line
  - for example:

!!! example "Pilot run list"

    ```text
    SRR12345678
    SRR12345679
    ```

Outputs expected from this step:

- `raw_fastq/${run}_1.fastq.gz`
  - compressed mate 1 reads
- `raw_fastq/${run}_2.fastq.gz`
  - compressed mate 2 reads
- optional SRA cache files created by `prefetch`
  - may be stored in the tool's configured cache location unless redirected explicitly
- optional logs such as `logs/pipeline/download_fastq.log` and `logs/pipeline/download_validation.txt`

Expected output naming:

- one pair of FASTQ files per run accession
- filenames should match the accession exactly because later steps assume the pattern:
  - `raw_fastq/SRR12345678_1.fastq.gz`
  - `raw_fastq/SRR12345678_2.fastq.gz`

### 7.3 Method and Parameter Justification

The tutorial uses a three-part download workflow:

- `prefetch`
  - retrieves the run in SRA-managed archive form
- `fasterq-dump`
  - converts the archive into paired FASTQ files
- `pigz`
  - recompresses the uncompressed FASTQ outputs into `gzip` format to reduce disk usage

This approach is justified because:

- `prefetch` is the standard archive retrieval tool in `sra-tools`
- `fasterq-dump` is designed for high-throughput conversion from SRA archives to FASTQ
- `pigz` is much more practical than storing uncompressed FASTQ files in a WGS workflow with limited disk

Why the current parameterization is conservative:

- `-j 3` in GNU Parallel
  - limits the number of runs processed simultaneously so that temporary-space and I/O pressure remain manageable on a typical workstation
- `--max-size 200G`
  - acts as a guardrail against unexpectedly large accessions or accidental misuse
- `--threads 8`
  - accelerates conversion while remaining consistent with the moderate hardware assumptions used throughout the tutorial

Why only the pilot is downloaded first:

- it keeps network, disk, and temp-space demands within the limits already validated in earlier steps
- it reveals conversion and storage problems before the full cohort is requested
- it prevents large wasted downloads if metadata curation or environment setup still contain mistakes

Alternative download strategies and when they are preferable:

- direct FASTQ download from ENA
  - preferable when mirrored FASTQ files are available and the main goal is speed rather than strict SRA-tool workflow consistency
- explicit SRA cache directory inside the project
  - preferable when the user wants all raw acquisition artifacts retained under one workspace root
- sequential one-run-at-a-time download
  - preferable on machines with very limited disk or weak I/O performance

!!! tip "When an alternative download strategy is preferable"

    If disk and temp-space are the main bottleneck, reduce concurrency to one run at a time or use an explicit large temporary directory rather than increasing `parallel` jobs aggressively.

### 7.4 Command Review and Improvement

The original command was appropriate as a compact teaching example, but it did not stop immediately on per-run failure in a clearly documented way, nor did it validate the final compressed outputs before the pipeline moved on.

#### 7.4.1 Minimal Version

```bash
cat metadata/pilot_runs.txt | parallel -j 3 '
  prefetch {} --max-size 200G &&
  fasterq-dump {} --split-files --threads 8 --outdir raw_fastq &&
  pigz raw_fastq/{}_1.fastq raw_fastq/{}_2.fastq
'
```

#### 7.4.2 Production Version

Create the log directory and initialize the download-validation log first. This keeps the acquisition audit separate from later QC and alignment logs.

```bash
mkdir -p logs/pipeline
: > logs/pipeline/download_validation.txt
```

Download and convert the pilot runs in parallel. This command performs retrieval, FASTQ conversion, and compression in one per-accession pipeline, while `--halt now,fail=1` stops the batch if any accession fails.

```bash
parallel -a metadata/pilot_runs.txt -j 3 --halt now,fail=1 '
  prefetch {} --max-size 200G &&
  fasterq-dump {} --split-files --threads 8 --outdir raw_fastq &&
  pigz raw_fastq/{}_1.fastq raw_fastq/{}_2.fastq
' | tee logs/pipeline/download_fastq.log
```

Record how many runs were expected from the pilot manifest. This gives the reference count for all downstream FASTQ checks.

```bash
echo "[expected_runs]" | tee -a logs/pipeline/download_validation.txt
wc -l metadata/pilot_runs.txt | tee -a logs/pipeline/download_validation.txt
echo | tee -a logs/pipeline/download_validation.txt
```

Record how many FASTQ files should exist if every run produced two mates. This converts the run count into the expected file count.

```bash
echo "[expected_fastq_files]" | tee -a logs/pipeline/download_validation.txt
awk 'END{print 2*NR}' metadata/pilot_runs.txt | tee -a logs/pipeline/download_validation.txt
echo | tee -a logs/pipeline/download_validation.txt
```

Count the FASTQ files that were actually produced. This is the first coarse check for missing or duplicate mate files.

```bash
echo "[observed_fastq_files]" | tee -a logs/pipeline/download_validation.txt
find raw_fastq -maxdepth 1 -name '*.fastq.gz' | wc -l | tee -a logs/pipeline/download_validation.txt
echo | tee -a logs/pipeline/download_validation.txt
```

Finally, validate each run one by one. This loop checks that both mate files exist and that each gzip-compressed file passes an integrity test.

```bash
echo "[per_run_fastq_check]" | tee -a logs/pipeline/download_validation.txt
while read -r run; do
  if [ -s raw_fastq/${run}_1.fastq.gz ] && \
     [ -s raw_fastq/${run}_2.fastq.gz ] && \
     gzip -t raw_fastq/${run}_1.fastq.gz raw_fastq/${run}_2.fastq.gz 2>/dev/null; then
    echo "OK ${run}"
  else
    echo "FAIL ${run}"
  fi
done < metadata/pilot_runs.txt | tee -a logs/pipeline/download_validation.txt
echo | tee -a logs/pipeline/download_validation.txt
```

Why this version is better:

- `parallel -a metadata/pilot_runs.txt` is clearer than piping `cat` into `parallel`
- `--halt now,fail=1` stops the batch promptly if any accession fails instead of allowing a mixed success state to accumulate silently
- the validation block checks not just presence but gzip integrity of the output files

!!! note

    The crucial issue here is not simply whether bytes were downloaded. It is whether each intended run accession produced a complete, correctly paired, readable FASTQ file set that can be trusted as the input to raw-read QC.

### 7.5 QC checks

| Metric | Expected Range | Concern Threshold | Interpretation |
|--------|----------------|------------------|----------------|
| Download completion rate | `100%` of pilot runs completed | any failed run | The active cohort is incomplete. |
| FASTQ file count | exactly `2 x` number of pilot runs | any mismatch | At least one mate file is missing or duplicated. |
| Per-run mate completeness | both `_1.fastq.gz` and `_2.fastq.gz` present for every run | any missing mate | The read pair is incomplete and downstream paired-end steps are invalid. |
| Gzip integrity | `100%` of FASTQ pairs pass `gzip -t` | any failed integrity test | Files may be truncated or corrupted. |
| Per-run compressed size | multi-GB and broadly consistent with low-coverage WGS expectations | tiny outlier files or extreme cohort outliers | May indicate incomplete conversion, wrong accession, or damaged data. |
| Mate-size balance | `_1` and `_2` files of similar order of magnitude | one mate dramatically smaller than the other | Suggests incomplete output or pairing-related failure. |
| Temp-space sufficiency during conversion | no temp-space failure | any `No space left on device` or aborted conversion | Conversion environment is inadequate for the current batch size. |
| Failed-accession count in log | `0` | any failure entry | The batch should not be treated as ready for QC. |

How to compute and interpret these criteria:

- compare `wc -l metadata/pilot_runs.txt` against the number of generated `.fastq.gz` files divided by two
- use `gzip -t` to confirm that compressed outputs are readable
- inspect file sizes with `ls -lh raw_fastq/*fastq.gz` and look for outliers rather than expecting exact equality
- treat one-mate-missing cases as structural failures, not minor warnings

!!! warning

    Poor download QC propagates directly into read QC and alignment. Missing or truncated FASTQ files often look like bad biological samples later, when the real problem is incomplete acquisition or conversion.

### 7.6 Decision rules

Decision logic:

- Condition A -> proceed  
  Proceed if every accession in `metadata/pilot_runs.txt` yields exactly one readable `_1.fastq.gz` and one readable `_2.fastq.gz` file, with no failed runs in the validation log.
- Condition B -> investigate  
  Investigate if file counts are close but not exact, if one or two runs produce suspiciously small files, or if the download log suggests recoverable transient failures.
- Condition C -> stop  
  Stop if any accession lacks a mate file, if gzip integrity fails for any output, or if the batch required ad hoc manual repair that was not documented.

!!! danger "Stop Condition"

    Do not run raw-read QC on a partially successful or structurally inconsistent download set. If the pilot FASTQ files are incomplete or corrupted, later sample failures will be uninterpretable because they will reflect acquisition problems rather than biology or library quality.

### 7.7 Common failure modes

!!! failure "`prefetch` succeeds, but `fasterq-dump` aborts with insufficient disk or temp space"

    **Symptom:** the run archive is retrieved, but FASTQ conversion fails partway through with space-related errors.  
    **Likely cause:** `fasterq-dump` expands data into large temporary files and the active filesystem cannot support that expansion.  
    **Diagnosis:** inspect the download log, check free space on the working and temporary filesystems, and look for partially written FASTQ files in `raw_fastq/`.  
    **Fix:** free space, reduce concurrency, or rerun using a larger temporary directory before regenerating the affected run completely.

!!! failure "One mate file is missing or much smaller than the other"

    **Symptom:** `raw_fastq/${run}_1.fastq.gz` exists but `_2.fastq.gz` is absent, empty, or implausibly small, or vice versa.  
    **Likely cause:** interrupted conversion, interrupted compression, or incomplete paired-end materialization.  
    **Diagnosis:** inspect file sizes, rerun `gzip -t`, and compare the affected run against the rest of the cohort.  
    **Fix:** delete the incomplete pair for that run and rerun the full retrieval and conversion for that accession.

!!! failure "The download log contains failed or unreachable accessions"

    **Symptom:** one or more run accessions in the pilot list do not convert successfully.  
    **Likely cause:** metadata typo, accession withdrawal, network interruption, or repository-side issue.  
    **Diagnosis:** compare failed accessions against `metadata/pilot_runs.txt` and confirm that each accession is valid in the curated manifest.  
    **Fix:** correct any metadata errors first; if the accession is valid but retrieval remains unstable, rerun that accession separately and document the result.

!!! failure "FASTQ files are created, but outside the expected project location"

    **Symptom:** some outputs appear in another directory or the SRA cache contains files while `raw_fastq/` is incomplete.  
    **Likely cause:** the working directory or default tool cache behavior was not understood.  
    **Diagnosis:** inspect the current working directory, tool logs, and the actual locations of generated files.  
    **Fix:** rerun from the project root with explicit output paths and, if needed, document or configure the cache location more explicitly.

### 7.8 What this step is really doing

This step is more than file transfer. It converts one representation of sequencing evidence into another. Repository archives are optimized for storage and distribution, whereas FASTQ files are optimized for downstream sequence analysis. During conversion, the analysis must preserve the identity of each run and the pairing relationship between mate 1 and mate 2 reads.

The key conceptual point is that sequencing runs are technical measurement units. The pipeline assumes that each run accession in the active cohort corresponds to one concrete pair of read files. If that translation from accession to paired FASTQ is incomplete, the downstream analysis no longer reflects the curated cohort definition faithfully.

!!! note

    In this workflow, download is part of data generation, not merely logistics. The quality of the analysis depends on faithful, complete transformation from curated accessions to paired read files.

### 7.9 What carries forward

The next step, [Step 8](#8-raw-read-qc), consumes the files created here directly from `raw_fastq/`.

Information passed forward:

- one validated pair of compressed FASTQ files per pilot accession
- a raw-read directory ready for FastQC and MultiQC
- a download log and validation log that can explain any later outlier sample before the user assumes a biological cause

!!! note

    Raw read QC is only interpretable if the download set is complete and structurally sound. The files produced here become the evidence base for every later sequencing-quality judgment.

### 7.10 Reproducibility notes

This step depends on:

- the pilot cohort files from [Step 6](#6-build-a-pilot-run-list)
- the `sra-tools` utilities declared in [envs/goat-gwas.yml](resources/envs/goat-gwas.yml)
- `pigz` and `parallel`
- sufficient disk and temp-space headroom as defined in [Compute Envelope](#compute-envelope)

Assumptions:

- every accession in `metadata/pilot_runs.txt` is valid and intended for immediate processing
- the pilot consists of paired-end runs that should yield two FASTQ files per accession
- network access and repository availability are adequate during retrieval

Known risks:

- temporary-space exhaustion during conversion
- inconsistent default cache behavior of `prefetch`
- stale or invalid run accessions if the manifest changes after derivation
- partial downloads or interrupted compression producing structurally invalid files

!!! warning

    Reproducibility of the raw-read set depends on recording which accessions were downloaded, when they were downloaded, and whether each resulting FASTQ pair passed integrity checks. If these files are regenerated later without documentation, raw-QC differences may be confounded with download-state differences.

---

**============================== STEP 8 ==============================**

## 8. Raw Read QC

This step evaluates the sequencing reads before any trimming or alignment is performed. The purpose is not to produce a generic QC report for its own sake, but to inspect the raw evidence and decide whether the pilot data behave like plausible paired-end goat whole-genome reads or whether technical artifacts are already obvious.

### 8.1 Purpose

Computationally, the goal here is to summarize raw-read quality characteristics for every downloaded FASTQ file and aggregate them across the cohort. Biologically, the goal is to detect technical problems, such as severe end-of-read quality decay, adapter contamination, abnormal sequence composition, or outlier samples, before those problems propagate into trimming, mapping, and SNP calling.

This step solves a key pre-alignment diagnostic problem: once reads are trimmed or aligned, it becomes harder to distinguish intrinsic sequencing artifacts from processing effects. Raw-read QC therefore serves as the baseline observation point for the unmodified sequencing data.

> **Why this matters**  
> Raw-read QC is the first empirical check on whether the downloaded files are biologically plausible and technically usable. It determines whether the next step should perform only conservative cleanup or whether deeper troubleshooting is required first.

### 8.2 Input-Output Clarity

Inputs required for this step:

- the validated raw FASTQ files in `raw_fastq/` from [Step 7](#7-download-fastq-files)
- the software environment from [Step 2](#2-software), especially `fastqc` and `multiqc`
- the project QC directories from [Step 3](#3-project-layout)

Expected input structure:

- one compressed FASTQ file per mate
- filenames following the pattern:
  - `raw_fastq/${run}_1.fastq.gz`
  - `raw_fastq/${run}_2.fastq.gz`

Outputs expected from this step:

- `qc/fastqc/*_fastqc.html`
  - per-file interactive FastQC reports
- `qc/fastqc/*_fastqc.zip`
  - per-file archived FastQC results
- `qc/multiqc/multiqc_report.html`
  - aggregated cohort-level QC report
- optional QC validation logs in `logs/pipeline/`

!!! example "Expected QC outputs"

    ```text
    qc/fastqc/SRR12345678_1_fastqc.html
    qc/fastqc/SRR12345678_2_fastqc.html
    qc/multiqc/multiqc_report.html
    ```

### 8.3 Method and Parameter Justification

The tutorial uses `FastQC` plus `MultiQC` because they provide complementary views of the same data:

- `FastQC`
  - inspects each FASTQ file individually
  - useful for detecting mate-specific problems and file-level anomalies
- `MultiQC`
  - aggregates all FastQC outputs into one cohort-level report
  - useful for detecting outlier samples and common run-wide patterns

Why raw-read QC is performed before trimming:

- it shows the unmodified quality landscape of the sequencing run
- it allows the user to justify trimming based on observed artifacts rather than habit
- it preserves a baseline against which post-trimming reports can be compared

Why this pair of tools is appropriate for a first realistic tutorial:

- they are widely used and easy to interpret
- they expose the exact technical issues most relevant to short-read WGS preprocessing
- they scale well to the modest pilot cohort used here

Alternative QC strategies and when they are preferable:

- use `fastp` reports alone
  - preferable for very compact workflows, but less ideal when you want an explicit pre-trimming baseline
- add contamination-screening tools such as `FastQ Screen`
  - preferable if cross-species contamination is suspected
- use workflow-manager-integrated QC dashboards
  - preferable in larger production pipelines with many cohorts

!!! tip "When additional QC is preferable"

    If one or more pilot samples show extremely abnormal GC profiles or unexpectedly poor mapping later, it is often worth adding contamination-screening or taxonomic classification rather than relying on FastQC alone.

### 8.4 Command Review and Improvement

The original commands were correct for a small tutorial, but they did not record whether the expected number of reports was actually produced.

#### 8.4.1 Minimal Version

```bash
fastqc raw_fastq/*.fastq.gz --outdir qc/fastqc
multiqc qc/fastqc --outdir qc/multiqc
```

#### 8.4.2 Production Version

Create the pipeline log directory and initialize the raw-QC validation log first. This gives the pre-trimming QC stage a dedicated audit file.

```bash
mkdir -p logs/pipeline
: > logs/pipeline/raw_fastq_qc_validation.txt
```

Run `FastQC` on every raw FASTQ file. This produces one report per mate file and establishes the pre-trimming quality baseline.

```bash
fastqc --threads 8 raw_fastq/*.fastq.gz --outdir qc/fastqc
```

Aggregate the per-file reports with `MultiQC`. This gives a cohort-level summary that is easier to compare across samples.

```bash
multiqc qc/fastqc --outdir qc/multiqc
```

Count the number of input FASTQ files. This is the baseline against which the number of generated FastQC reports should be judged.

```bash
echo "[input_fastq_files]" | tee -a logs/pipeline/raw_fastq_qc_validation.txt
find raw_fastq -maxdepth 1 -name '*.fastq.gz' | wc -l | tee -a logs/pipeline/raw_fastq_qc_validation.txt
echo | tee -a logs/pipeline/raw_fastq_qc_validation.txt
```

Count the HTML reports produced by `FastQC`. This checks whether every FASTQ file generated a human-readable report.

```bash
echo "[fastqc_html_reports]" | tee -a logs/pipeline/raw_fastq_qc_validation.txt
find qc/fastqc -maxdepth 1 -name '*_fastqc.html' | wc -l | tee -a logs/pipeline/raw_fastq_qc_validation.txt
echo | tee -a logs/pipeline/raw_fastq_qc_validation.txt
```

Count the ZIP reports produced by `FastQC`. These archives are what `MultiQC` reads and are part of the reproducibility record.

```bash
echo "[fastqc_zip_reports]" | tee -a logs/pipeline/raw_fastq_qc_validation.txt
find qc/fastqc -maxdepth 1 -name '*_fastqc.zip' | wc -l | tee -a logs/pipeline/raw_fastq_qc_validation.txt
echo | tee -a logs/pipeline/raw_fastq_qc_validation.txt
```

Confirm that the `MultiQC` report was created. This verifies that the cohort-level aggregation step completed successfully.

```bash
echo "[multiqc_report]" | tee -a logs/pipeline/raw_fastq_qc_validation.txt
ls -lh qc/multiqc/multiqc_report.html | tee -a logs/pipeline/raw_fastq_qc_validation.txt
echo | tee -a logs/pipeline/raw_fastq_qc_validation.txt
```

Why this version is better:

- `FastQC` runs per FASTQ file, so the expected report count tracks the number of raw input files, not the number of biological samples
- `MultiQC` should be run only after all FastQC reports are generated, otherwise the cohort summary is incomplete
- the validation block ensures that report generation itself succeeded before the content of the reports is interpreted

!!! note

    The critical issue at this stage is not merely that a QC command ran. It is that every input FASTQ produced a corresponding report and that those reports are preserved as the baseline reference for later post-trimming comparison.

### 8.5 QC checks

| Metric | Expected Range | Concern Threshold | Interpretation |
|--------|----------------|------------------|----------------|
| FastQC report completion | one HTML and one ZIP per input FASTQ | any missing report | QC coverage is incomplete and some files were not assessed. |
| Per-base quality profile | high quality across most cycles with moderate end decay acceptable | sustained median quality dropping below about `Q20` across a large tail segment | Suggests substantial read-end degradation and likely need for trimming. |
| Adapter content | low or end-restricted signal | strong adapter enrichment or broad contamination pattern across many reads | Indicates real adapter carryover that should be addressed before alignment. |
| GC-content profile | cohort-consistent unimodal pattern | one sample with strongly shifted or irregular GC profile | May indicate contamination, library artifact, or unusual composition. |
| Overrepresented sequences | low-level technical sequences acceptable | abundant non-adapter overrepresented sequences | Suggests contamination, primer artifacts, or problematic library structure. |
| Sample-to-sample concordance | most samples broadly similar | one or a few severe outliers | Outlier samples should be investigated before automatic trimming decisions are generalized. |
| Raw file QC coverage | all mate files represented | any mate missing from FastQC/MultiQC summary | The QC baseline is incomplete and cannot support cohort-level decisions. |

How to compute and interpret these criteria:

- use the FastQC modules to inspect per-base quality, adapter content, GC distribution, and overrepresented sequences
- use MultiQC to compare the same metrics across the full pilot cohort and detect outliers
- judge problematic signals in cohort context rather than interpreting every FastQC warning as a failure
- treat strong adapter signal or severe end-of-read decay as evidence for trimming, not as reasons to discard the sample immediately

!!! warning

    Raw-QC signals are diagnostic, not cosmetic. Ignoring strong adapter or quality-decay patterns here can lower mapping quality and inflate downstream noise, while overreacting to minor warnings can lead to unnecessary data loss through aggressive trimming.

### 8.6 Decision rules

Decision logic:

- Condition A -> proceed  
  Proceed if every raw FASTQ file has a FastQC report, the cohort-level MultiQC summary is complete, and the main issues are modest end-quality decay or low-to-moderate adapter carryover consistent with routine trimming.
- Condition B -> investigate  
  Investigate if one or two samples show unusual GC structure, strongly degraded quality, or severe outlier behavior relative to the rest of the pilot.
- Condition C -> stop  
  Stop if report generation is incomplete, if a large fraction of files show extreme degradation inconsistent with usable WGS data, or if one or more samples appear structurally corrupted rather than merely low quality.

!!! danger "Stop Condition"

    Do not move directly into trimming if the raw-QC reports reveal missing files, obviously corrupted FASTQs, or severe unexplained outliers across the pilot. Those cases should be diagnosed before routine cleanup because they may reflect download or sample-level failure rather than ordinary sequencing noise.

### 8.7 Common failure modes

!!! failure "FastQC reports are missing for some FASTQ files"

    **Symptom:** not every file in `raw_fastq/` has a corresponding HTML and ZIP report.  
    **Likely cause:** incomplete command execution, unreadable input file, or path mismatch.  
    **Diagnosis:** compare the number of `raw_fastq/*.fastq.gz` files with the number of FastQC outputs in `qc/fastqc/`.  
    **Fix:** identify the missing input file, confirm it is readable, and rerun FastQC for the missing file or the full batch.

!!! failure "One sample shows extreme GC-profile deviation from the cohort"

    **Symptom:** MultiQC reveals one raw FASTQ pair with a markedly different GC curve from the rest.  
    **Likely cause:** contamination, sample mix-up, or library-specific artifact.  
    **Diagnosis:** compare both mates of the affected run, inspect overrepresented sequences, and follow the sample into later alignment QC if it is retained.  
    **Fix:** flag the sample for extra scrutiny; do not assume routine trimming alone will resolve the issue.

!!! failure "Adapter contamination is widespread and stronger than expected"

    **Symptom:** FastQC shows clear adapter enrichment across many files, particularly toward read ends.  
    **Likely cause:** read-through into adapters or suboptimal library-fragment length relative to read length.  
    **Diagnosis:** inspect adapter-content plots across the cohort and confirm the pattern is consistent with technical contamination rather than a single-file anomaly.  
    **Fix:** proceed to trimming with an explicit expectation that adapter removal should materially improve the post-trim QC profile.

!!! failure "Quality drops so sharply at read ends that a sample looks unusable"

    **Symptom:** the per-base quality profile falls steeply over a substantial fraction of the read length.  
    **Likely cause:** poor sequencing chemistry, damaged library, or run-specific quality decay.  
    **Diagnosis:** compare both mates, check whether the sample is an isolated outlier, and inspect whether file sizes and download integrity from Step 10 were normal.  
    **Fix:** trim conservatively first if the sample is otherwise structurally intact, but be prepared to flag or exclude it later if alignment QC remains poor.

### 8.8 What this step is really doing

Raw-read QC is a model check on the sequencing process. Base-quality scores approximate the instrument's confidence in each called base, and their positional decay reflects how read reliability changes across sequencing cycles. Adapter-content modules reveal whether the sequencing read length extended beyond insert size into technical sequence. GC-content profiles provide a coarse but useful signature of library composition and potential contamination.

The key conceptual point is that QC does not yet tell you whether a biological hypothesis is true. It tells you whether the observed reads are consistent with the technical assumptions needed for reliable preprocessing and genotype inference. In that sense, raw-read QC is a measurement-quality assessment, not a variant-quality assessment.

!!! note

    This step evaluates the evidence source, not the variants. It is meant to decide whether the reads are technically suitable for conservative cleaning and alignment, not whether any specific SNP is trustworthy.

### 8.9 What carries forward

The next step, [Step 9](#9-trim-and-filter-reads), uses the raw-QC findings to justify conservative read cleaning.

Information passed forward:

- a full pre-trimming quality baseline for every raw FASTQ file
- cohort-level knowledge of adapter content, quality decay, GC behavior, and outliers
- evidence for whether trimming should be routine, cautious, or paired with deeper troubleshooting

!!! note

    The post-trimming QC interpretation in Step 12 only makes sense relative to the baseline established here. Without a raw-QC baseline, it is impossible to tell whether trimming actually improved the data.

### 8.10 Reproducibility notes

This step depends on:

- the validated raw FASTQ files from [Step 7](#7-download-fastq-files)
- the software stack from [Step 2](#2-software), especially `fastqc` and `multiqc`
- the QC directory layout from [Step 3](#3-project-layout)

Assumptions:

- the FASTQ files in `raw_fastq/` are complete and gzip-readable
- both mates of each paired-end run are present
- the pilot cohort is small enough that per-file and cohort-level QC can both be reviewed manually

Known risks:

- missing FastQC reports due to partial execution
- misinterpretation of normal WGS warnings as fatal errors
- failure to notice cohort-wide outliers because only individual reports were examined
- conflating raw-read QC with downstream variant confidence

!!! warning

    Reproducibility of read-QC interpretation depends on preserving the original FastQC and MultiQC outputs. If raw reads are replaced or redownloaded later, the original QC baseline should not be assumed to apply to the new files without regeneration.

---

**============================== STEP 9 ==============================**

## 9. Trim and Filter Reads

This step performs the first true read-level cleanup of the sequencing data. It is not yet a variant-filtering step. Its role is to remove or trim obvious technical artifacts while preserving as much genuine sequence information as possible for downstream alignment and SNP discovery.

### 9.1 Purpose

Computationally, the goal here is to clean the raw paired-end FASTQ files by removing adapter sequence, trimming poor-quality sequence, and filtering obviously problematic reads. Biologically, the goal is to improve the trustworthiness of read alignment and variant evidence for a low-coverage goat whole-genome pilot cohort.

This step solves a delicate tradeoff problem: raw reads often contain technical artifacts that harm mapping and SNP calling, but this dataset is also low coverage, so aggressive trimming can remove information the GWAS actually needs. The objective is therefore conservative cleanup, not maximal read shortening.

> **Why this matters**  
> Trimming is the point where sequencing artifacts first become an explicit preprocessing decision. If done too weakly, noise propagates into alignment and genotype calling; if done too aggressively, coverage is sacrificed before the analysis has a chance to use it.

### 9.2 Input-Output Clarity

Inputs required for this step:

- the validated raw read files in `raw_fastq/` from [Step 8](#8-raw-read-qc)
- the pilot run list [metadata/pilot_runs.txt](resources/metadata/pilot_runs.txt)
- the software environment from [Step 2](#2-software), especially `fastp` and `multiqc`

Expected input structure:

- `raw_fastq/${run}_1.fastq.gz`
  - mate 1 raw reads
- `raw_fastq/${run}_2.fastq.gz`
  - mate 2 raw reads
- `metadata/pilot_runs.txt`
  - one run accession per line

Outputs expected from this step:

- `trimmed_fastq/${run}_1.fastq.gz`
  - cleaned mate 1 reads
- `trimmed_fastq/${run}_2.fastq.gz`
  - cleaned mate 2 reads
- `qc/fastp/${run}.html`
  - per-sample human-readable trimming report
- `qc/fastp/${run}.json`
  - machine-readable report for summarization
- `qc/multiqc/multiqc_report.html`
  - cohort-level summary including `fastp` outputs

!!! example "Trimmed-read outputs"

    ```text
    trimmed_fastq/SRR12345678_1.fastq.gz
    trimmed_fastq/SRR12345678_2.fastq.gz
    qc/fastp/SRR12345678.html
    qc/fastp/SRR12345678.json
    ```

### 9.3 Method and Parameter Justification

The tutorial uses `fastp` rather than the paper's original `Trimmomatic` workflow because `fastp` provides a compact, fast, and inspectable implementation that is well suited to teaching. This is a methodological simplification for the tutorial, not a claim of exact paper reproduction.

Why `fastp` is appropriate here:

- it performs adapter detection and quality filtering in one tool
- it generates both human-readable and machine-readable QC reports
- it is efficient for modest pilot cohorts on workstation-scale hardware

Why the trimming strategy is conservative:

- the goat pilot is based on relatively low-coverage WGS
- low coverage makes every retained base more valuable for downstream genotype evidence
- the main goal is to remove obvious technical noise, not to optimize reads for maximal cosmetic QC scores

Important parameter logic:

- `--detect_adapter_for_pe`
  - appropriate because paired-end libraries often reveal adapter contamination reliably through mate relationships
  - especially useful when public metadata do not document adapters cleanly
- `--thread 8`
  - a compute setting that balances speed with modest hardware assumptions
- report generation via `--html` and `--json`
  - essential because trimming decisions should be auditable, not invisible

Alternative trimming strategies and when they are preferable:

- `Trimmomatic`
  - preferable when the goal is closer procedural reproduction of the published workflow
- `cutadapt`
  - preferable when adapter sequences are known explicitly and fine-grained adapter control is important
- more aggressive quality trimming
  - preferable only when raw-QC evidence clearly shows severe read-end degradation and the loss of coverage is justified

!!! tip "When a different trimming strategy is preferable"

    If your goal is manuscript-faithful reproduction of the original study, switch to `Trimmomatic` and document the adapter and quality settings explicitly. For the teaching workflow here, interpretability and auditability matter more than exact procedural matching.

### 9.4 Command Review and Improvement

The original command was already close to a good production command because it processed paired-end reads jointly and produced per-sample reports. The main improvement needed is clearer staging and explicit validation that every input sample produced paired trimmed outputs and reports.

#### 9.4.1 Minimal Version

```bash
while read -r run; do
  fastp \
    -i raw_fastq/${run}_1.fastq.gz \
    -I raw_fastq/${run}_2.fastq.gz \
    -o trimmed_fastq/${run}_1.fastq.gz \
    -O trimmed_fastq/${run}_2.fastq.gz \
    --thread 8 \
    --detect_adapter_for_pe \
    --html qc/fastp/${run}.html \
    --json qc/fastp/${run}.json
done < metadata/pilot_runs.txt

multiqc qc/fastp --outdir qc/multiqc
```

#### 9.4.2 Production Version

Create the trimming-validation log first. This keeps post-trimming checks separate from raw-download and raw-QC logs.

```bash
mkdir -p logs/pipeline
: > logs/pipeline/trimmed_fastq_validation.txt
```

Run `fastp` across the active pilot cohort. This loop preserves mate pairing while generating both cleaned FASTQ files and per-sample trimming reports.

```bash
while read -r run; do
  fastp \
    -i raw_fastq/${run}_1.fastq.gz \
    -I raw_fastq/${run}_2.fastq.gz \
    -o trimmed_fastq/${run}_1.fastq.gz \
    -O trimmed_fastq/${run}_2.fastq.gz \
    --thread 8 \
    --detect_adapter_for_pe \
    --html qc/fastp/${run}.html \
    --json qc/fastp/${run}.json
done < metadata/pilot_runs.txt
```

Aggregate the `fastp` reports with `MultiQC`. This makes it easier to compare trimming behavior across the whole pilot.

```bash
multiqc qc/fastp --outdir qc/multiqc
```

Record the expected sample count. This is the number of trimming outputs and reports that should exist if no sample was silently dropped.

```bash
echo "[expected_samples]" | tee -a logs/pipeline/trimmed_fastq_validation.txt
wc -l metadata/pilot_runs.txt | tee -a logs/pipeline/trimmed_fastq_validation.txt
echo | tee -a logs/pipeline/trimmed_fastq_validation.txt
```

Count the trimmed FASTQ files produced. This is the first file-level check that both mates were emitted for the full cohort.

```bash
echo "[trimmed_fastq_files]" | tee -a logs/pipeline/trimmed_fastq_validation.txt
find trimmed_fastq -maxdepth 1 -name '*.fastq.gz' | wc -l | tee -a logs/pipeline/trimmed_fastq_validation.txt
echo | tee -a logs/pipeline/trimmed_fastq_validation.txt
```

Count the HTML reports generated by `fastp`. These reports are the main human-readable record of what trimming changed.

```bash
echo "[fastp_html_reports]" | tee -a logs/pipeline/trimmed_fastq_validation.txt
find qc/fastp -maxdepth 1 -name '*.html' | wc -l | tee -a logs/pipeline/trimmed_fastq_validation.txt
echo | tee -a logs/pipeline/trimmed_fastq_validation.txt
```

Count the JSON reports generated by `fastp`. These are the machine-readable files that `MultiQC` uses for summary statistics.

```bash
echo "[fastp_json_reports]" | tee -a logs/pipeline/trimmed_fastq_validation.txt
find qc/fastp -maxdepth 1 -name '*.json' | wc -l | tee -a logs/pipeline/trimmed_fastq_validation.txt
echo | tee -a logs/pipeline/trimmed_fastq_validation.txt
```

Finally, validate each sample one by one. This confirms that both trimmed mates and both report files exist for every intended run.

```bash
echo "[per_sample_trimmed_fastq_check]" | tee -a logs/pipeline/trimmed_fastq_validation.txt
while read -r run; do
  if [ -s trimmed_fastq/${run}_1.fastq.gz ] && \
     [ -s trimmed_fastq/${run}_2.fastq.gz ] && \
     [ -s qc/fastp/${run}.html ] && \
     [ -s qc/fastp/${run}.json ]; then
    echo "OK ${run}"
  else
    echo "FAIL ${run}"
  fi
done < metadata/pilot_runs.txt | tee -a logs/pipeline/trimmed_fastq_validation.txt
echo | tee -a logs/pipeline/trimmed_fastq_validation.txt
```

Why this version is better:

- paired-end reads are processed jointly so mate synchronization is preserved
- report generation is part of the method, not an optional add-on
- validation focuses on file completeness because trimming should not silently drop samples from the cohort

!!! note

    The important question is not whether reads changed, but whether they changed in a way that improves downstream alignment without causing hidden coverage loss or sample dropout.

### 9.5 QC checks

| Metric | Expected Range | Concern Threshold | Interpretation |
|--------|----------------|------------------|----------------|
| Trimmed-file completeness | two trimmed FASTQ files per pilot run | any missing file | The cohort is incomplete after trimming. |
| `fastp` report completeness | one HTML and one JSON report per pilot run | any missing report | Trimming cannot be audited properly. |
| Read retention | often `>85-90%` retained for routine WGS cleanup | `<70-80%` retained for a sample without strong prior reason | Suggests unusually severe trimming or poor input quality. |
| Base retention | often `>80-90%` retained | large loss across many samples | Indicates aggressive trimming or widespread poor-quality sequence. |
| Adapter reduction | clearly reduced relative to raw-QC baseline | little or no reduction despite strong initial signal | Adapter removal may be ineffective or the problem may be something else. |
| Q20/Q30 profile | stable or improved after trimming | no improvement or new severe degradation | Trimming may not be helping as intended. |
| Mean read-length reduction | modest shortening expected | strong shortening across the cohort | May indicate over-aggressive cleanup that sacrifices low-coverage evidence. |
| Sample-to-sample trimming consistency | broadly similar across cohort | one sample loses far more reads/bases than the rest | The sample may be technically problematic and should be flagged before alignment. |

How to compute and interpret these criteria:

- inspect the `fastp` HTML reports for per-sample before/after comparisons
- use the `fastp` JSON outputs summarized by MultiQC for cohort-level comparison
- compare raw-QC and post-trim QC side by side rather than interpreting trimmed metrics in isolation
- treat extreme sample-specific loss as a diagnostic signal, not just a numeric inconvenience

!!! warning

    Over-trimming is a real analytical risk in low-coverage WGS. A cleaner-looking read profile is not automatically a better dataset if the price is substantial loss of usable sequence depth.

### 9.6 Decision rules

Decision logic:

- Condition A -> proceed  
  Proceed if every pilot sample yields paired trimmed FASTQ files and reports, adapter signal is reduced where expected, and retention is broadly consistent with conservative cleanup.
- Condition B -> investigate  
  Investigate if one or two samples lose much more data than the rest, if adapter reduction is weaker than expected, or if trimming improvements are marginal relative to the raw-QC baseline.
- Condition C -> stop  
  Stop if trimming output is incomplete, if substantial cohort-wide data loss suggests an overly aggressive or misconfigured strategy, or if one or more samples appear structurally damaged rather than merely noisy.

!!! danger "Stop Condition"

    Do not move into alignment if trimming produced missing mate files, missing reports, or severe unexplained sample attrition. Those failures change the effective cohort and the usable depth of evidence before mapping even begins.

### 9.7 Common failure modes

!!! failure "One sample loses far more reads than the rest after trimming"

    **Symptom:** the `fastp` report shows dramatic read or base loss for a single run while the rest of the cohort looks stable.  
    **Likely cause:** severe adapter contamination, poor input quality, or a sample-specific technical problem.  
    **Diagnosis:** compare the affected sample against its raw FastQC profile and against cohort-level MultiQC summaries.  
    **Fix:** inspect the raw input carefully, confirm that the sample was downloaded correctly, and flag the sample for extra scrutiny in alignment QC.

!!! failure "Adapter signal remains strong even after trimming"

    **Symptom:** post-trim reports still show substantial adapter contamination.  
    **Likely cause:** adapter contamination is stronger or more complex than expected, or auto-detection was insufficient.  
    **Diagnosis:** compare the raw FastQC adapter-content pattern with the post-trim `fastp` report and inspect whether the problem affects one sample or the whole cohort.  
    **Fix:** consider a more explicit adapter-trimming strategy or a different tool if the technical pattern clearly justifies it.

!!! failure "Trimming appears to improve QC, but too much sequence is lost"

    **Symptom:** Q-scores and adapter metrics improve, but retained bases and read lengths drop sharply across the cohort.  
    **Likely cause:** cleanup is too aggressive relative to the low-coverage WGS design.  
    **Diagnosis:** review retained-read and retained-base fractions in the `fastp` reports and compare them across samples.  
    **Fix:** prefer a more conservative configuration; for this tutorial, preserving usable depth is more important than maximizing cosmetic QC metrics.

!!! failure "Output files or reports are missing for one or more samples"

    **Symptom:** some samples have no trimmed mate files or no HTML/JSON report.  
    **Likely cause:** interrupted execution, unreadable input file, or path mismatch.  
    **Diagnosis:** compare expected sample count from `metadata/pilot_runs.txt` with the count of trimmed FASTQ and report files.  
    **Fix:** rerun trimming for the failed sample(s) only after confirming raw input integrity.

### 9.8 What this step is really doing

Read trimming is a bias-variance tradeoff at the sequence level. Low-quality bases and adapter sequence increase noise in alignment and allele evidence, but removing too much sequence reduces the amount of information available for mapping and genotype inference. In low-coverage WGS, that tradeoff is especially sharp because each retained read contributes materially to downstream confidence.

The key conceptual point is that this step acts on reads, not on variants. It changes the evidence from which genotypes will later be inferred. That means trimming decisions affect mapping quality, depth, allele counts, and ultimately genotype likelihoods, even though no SNP has been called yet.

!!! note

    This is why trimming and variant filtering should not be conceptually conflated. Trimming controls the quality of read evidence; variant filtering controls the quality of inferred genotype calls later in the workflow.

### 9.9 What carries forward

The next step, [Step 10](#10-align-to-the-goat-reference), consumes the trimmed FASTQ files as the actual alignment inputs.

Information passed forward:

- paired cleaned reads in `trimmed_fastq/`
- per-sample `fastp` reports and a MultiQC summary
- a post-trim view of whether the cohort remains technically coherent enough for mapping

!!! note

    Alignment quality in the next step should be interpreted partly in light of the trimming outcomes here. A sample that trims badly is already warning you that its BAM may also behave differently from the rest of the cohort.

### 9.10 Reproducibility notes

This step depends on:

- the raw FASTQ files from [Step 8](#8-raw-read-qc)
- the pilot run list from [Step 6](#6-build-a-pilot-run-list)
- the `fastp` and `multiqc` tools from [Step 2](#2-software)

Assumptions:

- the input FASTQ files are complete and gzip-readable
- the pilot cohort is paired-end and should remain paired after trimming
- the tutorial intentionally favors conservative cleanup over manuscript-exact reproduction of the paper's trimming tool

Known risks:

- over-trimming in a low-coverage dataset
- mistaking sample-specific download or library problems for routine trimming outcomes
- relying on `fastp` auto-detection when a more explicit adapter strategy might be needed
- forgetting that trimming changes the evidence base for all later genotype inference

!!! warning

    Reproducibility of this step depends on preserving both the trimmed FASTQ files and the `fastp` reports. If trimming is rerun later with different defaults or a different tool, the resulting alignment and variant-calling behavior should be treated as belonging to a different preprocessing regime.

---

**============================== STEP 10 ==============================**

## 10. Align to the Goat Reference

This step maps the cleaned paired-end reads to the goat reference genome, converts the alignments into duplicate-marked indexed BAM files, and generates the first coordinate-based QC summaries for the pilot cohort.

### 10.1 Purpose

Computationally, the goal here is to place each trimmed read onto the ARS1 goat reference assembly and transform the resulting alignments into analysis-ready BAM files suitable for joint SNP calling. Biologically, the goal is to ensure that horned and polled goats are represented in a common genomic coordinate system before genotype inference begins.

This step solves a central inference problem: until reads are aligned, bases have no stable genomic position and cannot contribute meaningfully to SNP discovery. Alignment is therefore not only a file-conversion step; it is the stage that defines where sequence evidence will count in the downstream GWAS.

> **Why this matters**  
> Step 9 improved the quality of read evidence. Step 10 assigns that evidence to specific genomic coordinates. If mapping quality is poor, later genotype calls will inherit that uncertainty even if the variant caller itself is working correctly.

### 10.2 Input-Output Clarity

Inputs required for this step:

- the trimmed paired-end reads in `trimmed_fastq/` from [Step 9](#9-trim-and-filter-reads)
- the indexed goat reference assembly in `ref/`, established in [Step 5](#5-download-the-reference-genome)
- the pilot run list [metadata/pilot_runs.txt](resources/metadata/pilot_runs.txt)
- the software environment from [Step 2](#2-software), especially `bwa`, `samtools`, and `multiqc`

Expected input structure:

- `trimmed_fastq/${run}_1.fastq.gz`
  - mate 1 cleaned reads
- `trimmed_fastq/${run}_2.fastq.gz`
  - mate 2 cleaned reads
- `ref/ARS1.fa`
  - reference FASTA
- `ref/ARS1.fa.fai` and BWA index files
  - required by downstream alignment tools

Outputs expected from this step:

- `alignments/${run}.dedup.bam`
  - duplicate-marked coordinate-sorted BAM
- `alignments/${run}.dedup.bam.bai`
  - BAM index
- `stats/${run}.flagstat.txt`
  - compact alignment summary
- `stats/${run}.samtools_stats.txt`
  - detailed alignment statistics
- `qc/multiqc_alignment/multiqc_report.html`
  - cohort-level alignment QC summary

Intermediate BAMs that may be retained temporarily:

- `alignments/${run}.namesort.bam`
- `alignments/${run}.fixmate.bam`
- `alignments/${run}.positionsort.bam`

!!! example "Alignment outputs"

    ```text
    alignments/SRR12345678.dedup.bam
    alignments/SRR12345678.dedup.bam.bai
    stats/SRR12345678.flagstat.txt
    stats/SRR12345678.samtools_stats.txt
    qc/multiqc_alignment/multiqc_report.html
    ```

### 10.3 Method and Parameter Justification

The tutorial uses `bwa mem` followed by the `samtools sort -> fixmate -> sort -> markdup` chain because this is a standard and transparent short-read whole-genome workflow for coordinate-consistent variant discovery.

Why `bwa mem` is appropriate here:

- it is widely used for short-read whole-genome alignment
- it performs well for paired-end Illumina reads against a mammalian reference
- it is stable, well-documented, and practical for teaching

Why read groups are added during alignment:

- downstream tools often use the `SM` tag as the sample identity
- stable read-group sample names make BAM, VCF, and phenotype files easier to keep synchronized
- failing to set read groups early often creates avoidable sample-label problems later

Why the post-alignment BAM workflow is structured this way:

- `samtools sort -n`
  - required before `fixmate`
- `samtools fixmate -m`
  - fills mate fields and records information later used by duplicate marking
- coordinate sorting
  - required for `markdup`, indexing, and efficient regional access
- `samtools markdup`
  - prevents duplicate inflation from distorting depth and allele counts

Important parameter logic:

- `-t 12` in `bwa mem`
  - a practical thread setting for workstation-scale analysis
- `-R "@RG\\tID:${run}\\tSM:${run}\\tPL:ILLUMINA"`
  - sets read-group ID, sample name, and platform explicitly
- `samtools sort -n -@ 8`
  - sorts by read name with moderate parallelism
- `samtools markdup -@ 8`
  - keeps duplicate marking fast without assuming large server resources

Alternative alignment strategies and when they are preferable:

- `bwa-mem2`
  - preferable when speed is a priority and the environment supports it cleanly
- Picard or GATK duplicate-marking workflows
  - preferable when manuscript-faithful reproduction matters more than a lighter tutorial stack
- skipping duplicate marking
  - only defensible if a study design explicitly justifies it, which this tutorial does not

!!! tip "When a different alignment strategy is preferable"

    If your aim is strict paper-level reproduction, switch to the exact aligner and duplicate-marking stack used in the publication. For this tutorial, transparency, reproducibility, and stable sample naming matter more than exact procedural matching.

### 10.4 Command Review and Improvement

The original command sequence was directionally correct. The main improvements needed are explicit cohort-level validation and a cohort-wide summary that lets you compare samples before joint calling.

#### 10.4.1 Minimal Version

```bash
while read -r run; do
  bwa mem -t 12 \
    -R "@RG\tID:${run}\tSM:${run}\tPL:ILLUMINA" \
    ref/ARS1.fa \
    trimmed_fastq/${run}_1.fastq.gz \
    trimmed_fastq/${run}_2.fastq.gz | \
    samtools sort -n -@ 8 -o alignments/${run}.namesort.bam

  samtools fixmate -m alignments/${run}.namesort.bam alignments/${run}.fixmate.bam
  samtools sort -@ 8 -o alignments/${run}.positionsort.bam alignments/${run}.fixmate.bam
  samtools markdup -@ 8 alignments/${run}.positionsort.bam alignments/${run}.dedup.bam
  samtools index alignments/${run}.dedup.bam

  samtools flagstat alignments/${run}.dedup.bam > stats/${run}.flagstat.txt
  samtools stats alignments/${run}.dedup.bam > stats/${run}.samtools_stats.txt
done < metadata/pilot_runs.txt
```

#### 10.4.2 Production Version

Create the alignment log and the MultiQC output directory first. This keeps alignment validation and cohort-level BAM QC separate from earlier read-level logs.

```bash
mkdir -p logs/pipeline qc/multiqc_alignment
: > logs/pipeline/alignment_validation.txt
```

Run the per-sample alignment and BAM-processing workflow. This loop aligns each sample, constructs name-sorted and position-sorted BAMs, marks duplicates, indexes the final BAM, and writes per-sample QC summaries.

```bash
while read -r run; do
  bwa mem -t 12 \
    -R "@RG\tID:${run}\tSM:${run}\tPL:ILLUMINA" \
    ref/ARS1.fa \
    trimmed_fastq/${run}_1.fastq.gz \
    trimmed_fastq/${run}_2.fastq.gz | \
    samtools sort -n -@ 8 -o alignments/${run}.namesort.bam

  samtools fixmate -m alignments/${run}.namesort.bam alignments/${run}.fixmate.bam
  samtools sort -@ 8 -o alignments/${run}.positionsort.bam alignments/${run}.fixmate.bam
  samtools markdup -@ 8 alignments/${run}.positionsort.bam alignments/${run}.dedup.bam
  samtools index alignments/${run}.dedup.bam

  samtools flagstat alignments/${run}.dedup.bam > stats/${run}.flagstat.txt
  samtools stats alignments/${run}.dedup.bam > stats/${run}.samtools_stats.txt
done < metadata/pilot_runs.txt
```

Aggregate the alignment QC outputs with `MultiQC`. This provides the cohort-level summary needed to identify mapping or duplication outliers.

```bash
multiqc stats --outdir qc/multiqc_alignment
```

Record the expected sample count from the pilot manifest. This gives the reference number for BAM and QC output completeness.

```bash
echo "[expected_samples]" | tee -a logs/pipeline/alignment_validation.txt
wc -l metadata/pilot_runs.txt | tee -a logs/pipeline/alignment_validation.txt
echo | tee -a logs/pipeline/alignment_validation.txt
```

Count the final duplicate-marked BAM files. This checks whether each intended sample produced a final alignment file.

```bash
echo "[dedup_bams]" | tee -a logs/pipeline/alignment_validation.txt
find alignments -maxdepth 1 -name '*.dedup.bam' | wc -l | tee -a logs/pipeline/alignment_validation.txt
echo | tee -a logs/pipeline/alignment_validation.txt
```

Count the BAM index files. These are required for region-based inspection and downstream variant calling.

```bash
echo "[bam_indexes]" | tee -a logs/pipeline/alignment_validation.txt
find alignments -maxdepth 1 -name '*.dedup.bam.bai' | wc -l | tee -a logs/pipeline/alignment_validation.txt
echo | tee -a logs/pipeline/alignment_validation.txt
```

Count the `flagstat` reports. These are the main high-level alignment summaries for each sample.

```bash
echo "[flagstat_reports]" | tee -a logs/pipeline/alignment_validation.txt
find stats -maxdepth 1 -name '*.flagstat.txt' | wc -l | tee -a logs/pipeline/alignment_validation.txt
echo | tee -a logs/pipeline/alignment_validation.txt
```

Count the full `samtools stats` reports. These provide the more detailed BAM-level QC used for deeper troubleshooting.

```bash
echo "[samtools_stats_reports]" | tee -a logs/pipeline/alignment_validation.txt
find stats -maxdepth 1 -name '*.samtools_stats.txt' | wc -l | tee -a logs/pipeline/alignment_validation.txt
echo | tee -a logs/pipeline/alignment_validation.txt
```

Finally, validate each sample one by one. This loop checks that every intended run produced a final BAM, index, and both QC summaries.

```bash
echo "[per_sample_alignment_check]" | tee -a logs/pipeline/alignment_validation.txt
while read -r run; do
  if [ -s alignments/${run}.dedup.bam ] && \
     [ -s alignments/${run}.dedup.bam.bai ] && \
     [ -s stats/${run}.flagstat.txt ] && \
     [ -s stats/${run}.samtools_stats.txt ]; then
    echo "OK ${run}"
  else
    echo "FAIL ${run}"
  fi
done < metadata/pilot_runs.txt | tee -a logs/pipeline/alignment_validation.txt
echo | tee -a logs/pipeline/alignment_validation.txt
```

Why this version is better:

- the read-group `SM` tag is part of the sample-identity contract, not decorative metadata
- alignment is streamed into `samtools sort` to avoid writing large intermediate SAM files
- validation focuses on complete BAM, index, and QC outputs for every pilot sample

!!! note

    Alignment is not complete when the BAM exists; it is complete only when the cohort has coordinate-sorted, duplicate-marked, indexed BAMs plus auditable QC summaries for every expected sample.

### 10.5 QC checks

| Metric | Expected Range | Concern Threshold | Interpretation |
|--------|----------------|------------------|----------------|
| Final BAM completeness | one `.dedup.bam` and one `.bai` per pilot run | any missing BAM or index | The cohort is incomplete before joint calling. |
| `flagstat`/`samtools stats` completeness | one of each report per pilot run | any missing report | Alignment cannot be audited properly. |
| Mapping rate | often `>95%` for same-species WGS | `<85-90%` | Low mapping can indicate contamination, reference mismatch, or poor library quality. |
| Properly paired rate | often `>85-90%` | `<70-80%` | Suggests pairing problems, poor alignment, or library damage. |
| Duplicate rate | often low to moderate; ideally `<15-20%` in a clean pilot | `>30-40%` | High duplication can distort depth and allele counts. |
| Sample-to-sample consistency | broadly similar across the pilot | one clear outlier | Outliers should be investigated before joint calling. |
| Total mapped reads relative to cohort | near cohort median | strong deficit in one sample | May reflect poor input quality or alignment failure. |

How to compute and interpret these criteria:

- use `samtools flagstat` for mapping and properly paired summaries
- inspect `samtools stats` for deeper per-sample alignment characteristics
- compare samples in the MultiQC report rather than reading each report in isolation
- treat strong sample outliers as a biological-risk signal, not just a technical nuisance

!!! warning

    A bad BAM is not contained to one file. Poor alignment inflates missingness, weakens genotype evidence, and can introduce false structure into the variant matrix used for GWAS.

### 10.6 Decision rules

Decision logic:

- Condition A -> proceed  
  Proceed if every pilot sample yields a duplicate-marked indexed BAM plus QC reports, mapping and pairing statistics are broadly consistent with same-species WGS, and no sample is an extreme outlier.
- Condition B -> investigate  
  Investigate if one or two samples show weaker mapping, lower pairing, or unusually high duplicate rates but the cohort is otherwise coherent.
- Condition C -> stop  
  Stop if BAM outputs are incomplete, mapping quality is broadly poor, or a sample is so aberrant that joint calling would clearly be dominated by technical noise.

!!! danger "Stop Condition"

    Do not move into joint SNP calling if one or more samples are missing BAM/index files, if the cohort shows generally poor mapping, or if a major alignment outlier remains unexplained. Those problems directly distort the evidence base for the multisample VCF.

### 10.7 Common failure modes

!!! failure "Mapping rate is much lower than expected for one sample"

    **Symptom:** `flagstat` shows a mapping rate far below the rest of the cohort.  
    **Likely cause:** contamination, poor-quality input, damaged library, or sample mismatch.  
    **Diagnosis:** compare the sample's raw-QC and trim-QC reports with its alignment metrics; inspect whether the problem is isolated or cohort-wide.  
    **Fix:** verify sample identity, confirm the input files are correct, and flag the sample before joint calling.

!!! failure "Properly paired rate is unexpectedly low"

    **Symptom:** many reads map, but a much smaller fraction are properly paired.  
    **Likely cause:** pairing inconsistency, fragment problems, or degraded library structure.  
    **Diagnosis:** inspect `flagstat`, compare mate statistics across samples, and confirm that trimmed mates remain synchronized.  
    **Fix:** re-check the trimming outputs and the alignment inputs for that sample before proceeding.

!!! failure "Duplicate rate is very high"

    **Symptom:** `samtools stats` or MultiQC shows a much higher duplicate burden than the rest of the pilot.  
    **Likely cause:** low library complexity or heavy PCR duplication.  
    **Diagnosis:** compare the duplicate pattern against cohort medians and against total mapped-read counts.  
    **Fix:** keep duplicates marked, interpret depth-based evidence cautiously, and consider whether the sample remains usable for joint calling.

!!! failure "BAM sample identity does not match phenotype metadata"

    **Symptom:** downstream tools later show sample-name mismatches between BAMs, VCFs, and phenotype files.  
    **Likely cause:** missing or inconsistent read-group sample names.  
    **Diagnosis:** inspect BAM headers and confirm the `SM` tag equals the run accession.  
    **Fix:** rerun alignment with explicit read groups before continuing.

### 10.8 What this step is really doing

Alignment is a probabilistic assignment problem. Each read is matched to the reference genome based on sequence similarity, pairing information, and error tolerance. Mapping quality reflects how confidently the aligner believes a read belongs at its reported position rather than somewhere else. That confidence matters because variant calling later assumes that aligned bases are meaningful evidence for a genomic locus.

This is why alignment quality and duplicate marking are inseparable from genotype quality. Ambiguous mapping or duplicate inflation can create false depth, distorted allele counts, and misleading genotype likelihoods. In a low-coverage pilot, those distortions matter even more because there is less redundant evidence to absorb them.

!!! note

    Alignment does not merely organize reads. It determines which observations are allowed to count as evidence at each genomic position.

### 10.9 What carries forward

The next step, [Step 11](#11-joint-snp-calling), consumes the duplicate-marked indexed BAM files as the direct evidence base for multisample variant calling.

Information passed forward:

- coordinate-sorted duplicate-marked BAMs in `alignments/`
- BAM indexes for regional access
- per-sample alignment summaries and a cohort-level MultiQC report

!!! note

    If a sample is already an alignment outlier here, interpret any later genotype or association oddities for that sample in light of the BAM QC rather than treating them as purely variant-level problems.

### 10.10 Reproducibility notes

This step depends on:

- the trimmed FASTQ files from [Step 9](#9-trim-and-filter-reads)
- the indexed ARS1 reference from [Step 5](#5-download-the-reference-genome)
- the pilot run list from [Step 6](#6-build-a-pilot-run-list)
- the `bwa`, `samtools`, and `multiqc` tools from [Step 2](#2-software)

Assumptions:

- trimmed mates remain synchronized and gzip-readable
- the reference assembly is fixed and correctly indexed
- sample identity will be carried forward through the BAM `SM` tag
- the pilot is same-species goat WGS, so mapping should generally be strong

Known risks:

- poor sample-specific input quality can persist after trimming
- duplicate inflation can distort depth-based evidence
- inconsistent read groups can break later sample matching
- premature deletion of intermediate or QC files can make the step hard to audit

!!! warning

    Reproducibility of this step depends on preserving the final BAMs, BAM indexes, and alignment QC reports. If alignment is rerun later with different reference files, thread settings, or duplicate-marking logic, the resulting BAM set should be treated as a different analytical state.

---

**============================== STEP 11 ==============================**

## 11. Joint SNP Calling

This step converts the coordinate-sorted duplicate-marked BAM files into a multisample raw SNP callset, producing the first cohort-wide genotype matrix that can later be filtered for GWAS.

### 11.1 Purpose

Computationally, the goal here is to summarize aligned read evidence across all pilot animals and infer candidate SNP genotypes in a single multisample VCF. Biologically, the goal is to create a joint goat genotype callset in which horned and polled animals can be compared at shared genomic sites.

This step solves the transition from read-level evidence to site-level genotype inference. Until now, the workflow has prepared data quality and genomic coordinates. Here, the analysis begins asking which loci differ from the reference and what genotype each animal most likely carries.

> **Why this matters**  
> Alignment established where reads belong. Joint calling decides which genomic differences are supported strongly enough to enter the cohort genotype matrix. If this step is noisy, later PLINK QC and GWAS filtering must work against a distorted starting callset.

### 11.2 Input-Output Clarity

Inputs required for this step:

- duplicate-marked indexed BAM files in `alignments/` from [Step 10](#10-align-to-the-goat-reference)
- the indexed goat reference assembly `ref/ARS1.fa`
- the software environment from [Step 2](#2-software), especially `bcftools`, `tabix`, and shell utilities

Expected input structure:

- `alignments/${run}.dedup.bam`
  - final alignment file for one pilot sample
- `alignments/${run}.dedup.bam.bai`
  - BAM index
- `ref/ARS1.fa`
  - reference FASTA used by `bcftools mpileup`

Outputs expected from this step:

- `alignments/bamlist.txt`
  - sorted list of BAM inputs used for calling
- `variants/raw.snps.vcf.gz`
  - compressed multisample raw SNP callset
- `variants/raw.snps.vcf.gz.tbi`
  - VCF index
- `stats/raw.snps.bcftools_stats.txt`
  - summary statistics for the raw callset
- `logs/pipeline/raw_vcf_validation.txt`
  - file and sample-level validation summary

!!! example "Raw calling outputs"

    ```text
    alignments/bamlist.txt
    variants/raw.snps.vcf.gz
    variants/raw.snps.vcf.gz.tbi
    stats/raw.snps.bcftools_stats.txt
    logs/pipeline/raw_vcf_validation.txt
    ```

### 11.3 Method and Parameter Justification

The tutorial uses `bcftools mpileup | bcftools call` rather than a heavier GATK pipeline because it is transparent, reproducible, and realistic for a first end-to-end teaching workflow.

Why joint calling is appropriate here:

- all samples are evaluated in one shared variant-discovery framework
- allele counts, missingness, and variant presence are represented consistently across the cohort
- downstream conversion to PLINK is simpler than merging many single-sample callsets

Why this teaching workflow uses `bcftools`:

- it provides a lighter-weight variant-calling stack than GATK
- it is practical on workstation-scale hardware
- it still exposes the key logic of pileup-based genotype inference

Important parameter logic:

- `-f ref/ARS1.fa`
  - fixes the reference coordinate system for all called sites
- `-b alignments/bamlist.txt`
  - makes the cohort definition explicit and reproducible
- `-q 20`
  - excludes ambiguously mapped reads from genotype evidence
- `-Q 20`
  - excludes weak base calls even within mapped reads
- `-a FORMAT/AD,FORMAT/DP`
  - preserves allele depth and total depth for later QC and interpretation
- `-Ou`
  - streams intermediate BCF efficiently into the caller
- `-m`
  - uses the modern multiallelic calling model
- `-v`
  - outputs variant positions only, which is appropriate for this teaching pipeline

Alternative calling strategies and when they are preferable:

- GATK HaplotypeCaller-based workflows
  - preferable when methodological fidelity to a publication matters more than simplicity
- gVCF-based cohort calling
  - preferable for larger studies or formal production pipelines
- per-sample calling followed by merging
  - generally worse for a cohort GWAS tutorial because it complicates genotype harmonization

!!! tip "When a different calling strategy is preferable"

    If your objective is close paper-level reproduction, adopt the original `GATK 3.8`-style logic and document every change explicitly. For this tutorial, `bcftools` is the better balance of realism, speed, and inspectability.

### 11.4 Command Review and Improvement

The original teaching command was reasonable, but it needed a fuller validation layer so the cohort, sample count, and raw VCF structure are checked before filtering begins.

#### 11.4.1 Minimal Version

```bash
find alignments -name "*.dedup.bam" | sort > alignments/bamlist.txt

bcftools mpileup \
  -f ref/ARS1.fa \
  -b alignments/bamlist.txt \
  -q 20 \
  -Q 20 \
  -a FORMAT/AD,FORMAT/DP \
  -Ou | \
bcftools call \
  -m \
  -v \
  -Oz \
  -o variants/raw.snps.vcf.gz

tabix -p vcf variants/raw.snps.vcf.gz
```

#### 11.4.2 Production Version

Create the raw-VCF validation log first. This keeps the raw-call audit separate from BAM-level QC and later filtering logs.

```bash
mkdir -p logs/pipeline
: > logs/pipeline/raw_vcf_validation.txt
```

Build the BAM list deterministically. This file defines the cohort that enters joint calling and should be stable and sortable.

```bash
find alignments -maxdepth 1 -name "*.dedup.bam" | sort > alignments/bamlist.txt
```

Run joint raw SNP calling across the BAM list. This command converts the cohort’s aligned read evidence into the first multisample SNP callset.

```bash
bcftools mpileup \
  -f ref/ARS1.fa \
  -b alignments/bamlist.txt \
  -q 20 \
  -Q 20 \
  -a FORMAT/AD,FORMAT/DP \
  -Ou | \
bcftools call \
  -m \
  -v \
  -Oz \
  -o variants/raw.snps.vcf.gz
```

Index the raw VCF immediately after calling. This is required for efficient random access and later downstream filtering.

```bash
tabix -p vcf variants/raw.snps.vcf.gz
```

Generate a `bcftools stats` report for the raw callset. This provides the first structured summary of callset composition and broad quality characteristics.

```bash
bcftools stats variants/raw.snps.vcf.gz > stats/raw.snps.bcftools_stats.txt
```

Record how many BAMs were expected from the pilot cohort. This is the cohort-size baseline for evaluating the BAM list and VCF sample count.

```bash
echo "[expected_bams]" | tee -a logs/pipeline/raw_vcf_validation.txt
wc -l metadata/pilot_runs.txt | tee -a logs/pipeline/raw_vcf_validation.txt
echo | tee -a logs/pipeline/raw_vcf_validation.txt
```

Record how many BAMs entered the BAM list. This confirms that the joint caller used the intended number of alignment files.

```bash
echo "[bamlist_entries]" | tee -a logs/pipeline/raw_vcf_validation.txt
wc -l alignments/bamlist.txt | tee -a logs/pipeline/raw_vcf_validation.txt
echo | tee -a logs/pipeline/raw_vcf_validation.txt
```

Count the VCF samples. This tests whether the raw callset still represents the same cohort as the BAM list.

```bash
echo "[vcf_samples]" | tee -a logs/pipeline/raw_vcf_validation.txt
bcftools query -l variants/raw.snps.vcf.gz | wc -l | tee -a logs/pipeline/raw_vcf_validation.txt
echo | tee -a logs/pipeline/raw_vcf_validation.txt
```

Count the number of raw variant records. This is a coarse sanity check that the callset is nonempty and of plausible size.

```bash
echo "[vcf_variant_count]" | tee -a logs/pipeline/raw_vcf_validation.txt
bcftools view -H variants/raw.snps.vcf.gz | wc -l | tee -a logs/pipeline/raw_vcf_validation.txt
echo | tee -a logs/pipeline/raw_vcf_validation.txt
```

Check whether the VCF index exists. This ensures the raw callset is operational for downstream region-based access.

```bash
echo "[vcf_index_exists]" | tee -a logs/pipeline/raw_vcf_validation.txt
if [ -s variants/raw.snps.vcf.gz.tbi ]; then echo YES; else echo NO; fi | tee -a logs/pipeline/raw_vcf_validation.txt
echo | tee -a logs/pipeline/raw_vcf_validation.txt
```

Finally, print the sample names stored in the VCF. This makes cohort-identity drift visible before any filtering occurs.

```bash
echo "[sample_names]" | tee -a logs/pipeline/raw_vcf_validation.txt
bcftools query -l variants/raw.snps.vcf.gz | tee -a logs/pipeline/raw_vcf_validation.txt
echo | tee -a logs/pipeline/raw_vcf_validation.txt
```

Why this version is better:

- `find ... | sort` makes BAM order explicit and reproducible
- the reference and BAM list fully define the raw calling cohort
- validation should confirm that the VCF sample count matches the expected pilot size

!!! note

    A raw VCF is not ready for interpretation just because it was created successfully. It must also represent the intended cohort, contain nonzero variant output, and preserve expected sample identities.

### 11.5 QC checks

| Metric | Expected Range | Concern Threshold | Interpretation |
|--------|----------------|------------------|----------------|
| BAM-list completeness | one BAM per expected pilot sample | any missing BAM | The cohort definition for calling is incomplete. |
| Raw VCF existence and index | both present | missing VCF or missing index | The callset is not operational for filtering and inspection. |
| VCF sample count | exactly matches pilot BAM count | any mismatch | Cohort identity has drifted between BAMs and VCF. |
| Raw variant count | nonzero and usually large for whole-genome SNP calls | zero or implausibly small | Suggests a calling failure or empty evidence stream. |
| Ti/Tv ratio from `bcftools stats` | often roughly `1.8-2.2` for a broad mammalian raw SNP set | `<1.5` or extreme instability | May indicate excessive noise, though raw callsets are noisier than filtered sets. |
| Sample-depth consistency | broadly tracks alignment depth patterns | one strong outlier | May indicate a problematic BAM entering the callset. |
| Missingness burden in raw calls | expected to be nontrivial but not catastrophic | extreme missingness across many sites/samples | Suggests poor evidence quality before filtering. |

How to compute and interpret these criteria:

- use `wc -l alignments/bamlist.txt` and `bcftools query -l` to compare cohort size before and after calling
- use `bcftools view -H ... | wc -l` as a simple raw variant-count check
- use `bcftools stats` to inspect transition/transversion behavior and broad callset characteristics
- interpret raw-call metrics as preliminary: the next step still applies SNP filtering

!!! warning

    Raw-call QC is not optional. If the unfiltered VCF is cohort-incomplete or grossly noisy, later variant filtering can hide the symptom without fixing the underlying evidence problem.

### 11.6 Decision rules

Decision logic:

- Condition A -> proceed  
  Proceed if the BAM list matches the intended pilot cohort, the raw VCF and index exist, sample identities are correct, and broad callset statistics are plausible for a raw mammalian SNP set.
- Condition B -> investigate  
  Investigate if the VCF exists but the sample count is mismatched, the Ti/Tv signal is unusual, or one sample appears to contribute disproportionately weak evidence.
- Condition C -> stop  
  Stop if the VCF is missing or empty, if sample identities do not match the intended cohort, or if raw-call statistics strongly suggest that poor BAMs or misconfigured calling are dominating the result.

!!! danger "Stop Condition"

    Do not move into SNP filtering if the raw VCF does not represent the intended pilot samples, has zero or implausibly few variants, or shows major evidence-quality pathologies that trace back to alignment or calling misconfiguration.

### 11.7 Common failure modes

!!! failure "The VCF sample list does not match the pilot cohort"

    **Symptom:** `bcftools query -l` returns fewer, more, or differently named samples than expected.  
    **Likely cause:** the BAM list is incomplete, contains stale files, or BAM sample identities drifted upstream.  
    **Diagnosis:** compare `metadata/pilot_runs.txt`, `alignments/bamlist.txt`, BAM headers, and the VCF sample list directly.  
    **Fix:** rebuild the BAM list, verify BAM `SM` tags, and rerun calling with the corrected cohort.

!!! failure "The raw VCF contains unexpectedly few variants"

    **Symptom:** variant count is zero or far smaller than expected for whole-genome SNP calling.  
    **Likely cause:** empty BAM list, broken evidence stream, or severe filtering at the calling stage.  
    **Diagnosis:** inspect `alignments/bamlist.txt`, confirm BAM readability, and validate that `bcftools mpileup` is seeing the intended files and reference.  
    **Fix:** correct the BAM list or input files, then rerun the callset generation.

!!! failure "Ti/Tv ratio or other broad stats look extreme"

    **Symptom:** `bcftools stats` reports a transition/transversion pattern far outside a plausible mammalian raw SNP range.  
    **Likely cause:** noisy BAMs, mapping problems, or poor evidence-quality thresholds.  
    **Diagnosis:** compare the abnormal callset against alignment QC and inspect whether one or more outlier BAMs are driving the pattern.  
    **Fix:** review BAM quality first, then reconsider calling thresholds only if the underlying alignment evidence is sound.

!!! failure "Raw calls are dominated by missingness or weak depth"

    **Symptom:** many sites have poor cohort coverage or unstable genotype evidence.  
    **Likely cause:** low-coverage data plus one or more weak BAMs, or aggressive evidence loss upstream.  
    **Diagnosis:** compare VCF-level depth behavior against alignment summaries and trimming outcomes.  
    **Fix:** flag problematic samples, then filter only after confirming whether the issue is sample-specific or cohort-wide.

### 11.8 What this step is really doing

Variant calling converts aligned read evidence into genotype hypotheses. `bcftools mpileup` summarizes what bases were observed at each locus and with what qualities; `bcftools call` then infers whether the cohort supports a non-reference allele and which genotypes are plausible across samples. The key point is that genotype inference is conditional on alignment quality, base quality, depth, and the cohort context in which the evidence is evaluated.

This is why joint calling matters for GWAS. The output is not just a list of differences from the reference; it is the first cohort-wide genotype matrix from which allele frequencies, missingness, and downstream association inputs will be derived.

!!! note

    Raw variant calling is an evidence-integration step, not a final truth set. The next filtering stage exists because the raw VCF intentionally retains both strong and borderline candidate sites.

### 11.9 What carries forward

The next step, [Step 12](#12-filter-to-high-confidence-snps), refines this raw multisample VCF into a more trustworthy SNP set for PLINK conversion and GWAS QC.

Information passed forward:

- a cohort-defined raw multisample VCF in `variants/raw.snps.vcf.gz`
- a VCF index for efficient region access
- a raw-call statistics report in `stats/raw.snps.bcftools_stats.txt`
- validation that the VCF sample list matches the intended pilot BAM cohort

!!! note

    Filtering in Step 12 should be interpreted as refinement of this raw callset, not as a substitute for validating whether the raw VCF itself is coherent.

### 11.10 Reproducibility notes

This step depends on:

- duplicate-marked indexed BAM files from [Step 10](#10-align-to-the-goat-reference)
- the fixed ARS1 reference assembly from [Step 5](#5-download-the-reference-genome)
- the `bcftools` and `tabix` tools from [Step 2](#2-software)

Assumptions:

- BAM files are readable, indexed, and belong to the intended pilot cohort
- the reference assembly used for calling is the same one used for alignment
- mapping and base-quality thresholds of 20 are a reasonable teaching compromise for this dataset
- the tutorial prioritizes a practical raw callset over exact paper-level reproduction

Known risks:

- poor BAMs can create noisy or incomplete variant evidence
- sample-name mismatches can silently corrupt phenotype integration later
- low coverage can increase raw-call missingness and genotype uncertainty
- changing the calling model or thresholds later will create a meaningfully different raw VCF state

!!! warning

    Reproducibility of this step depends on preserving the BAM list, reference assembly, raw VCF, VCF index, and raw-call statistics. If calling is rerun later with different thresholds or a different caller, the resulting callset should be treated as a different analytical object.

---

**============================== STEP 12 ==============================**

## 12. Filter to High-Confidence SNPs

Keep only biallelic SNPs first:

```bash
bcftools view \
  -m2 -M2 \
  -v snps \
  -Oz \
  -o variants/raw.biallelic.snps.vcf.gz \
  variants/raw.snps.vcf.gz

tabix -p vcf variants/raw.biallelic.snps.vcf.gz
```

Apply simple study-level filters:

```bash
vcftools \
  --gzvcf variants/raw.biallelic.snps.vcf.gz \
  --maf 0.05 \
  --max-missing 0.90 \
  --minQ 30 \
  --recode \
  --recode-INFO-all \
  --out variants/pilot.filtered

bgzip -c variants/pilot.filtered.recode.vcf > variants/pilot.filtered.vcf.gz
tabix -p vcf variants/pilot.filtered.vcf.gz
```

### 12.1 Why these filters are only a starting point

This dataset is relatively low coverage. For publication-grade analysis, you would think more carefully about:

- genotype quality thresholds
- depth filters per sample and per site
- possible imputation
- relatedness and family structure
- batch effects between projects if you combine `PRJNA734084` and `PRJNA548681`

For learning, the filters above are acceptable.

---

**============================== STEP 13 ==============================**

## 13. Convert to PLINK and Run Genotype QC

This step converts the filtered multisample VCF into PLINK binary files and applies the first genotype-matrix QC filters that determine which samples and SNPs are retained for structure analysis and GWAS.

### 13.1 Purpose

Computationally, the goal here is to transform the filtered SNP callset into an efficient matrix format and remove samples or markers with excessive missingness or insufficient allele frequency support. Biologically, the goal is to produce a goat genotype dataset that is stable enough for PCA, kinship estimation, and mixed-model association.

This step solves the transition from a sequencing-oriented VCF to a population-genetic matrix. A raw or lightly filtered VCF is suitable for variant inspection, but GWAS tools typically require a more standardized genotype representation with explicit sample and marker QC.

> **Why this matters**  
> Step 12 produced a more trustworthy SNP set, but it is still a VCF. Step 13 turns that callset into the genotype matrix that downstream population-structure and GWAS tools actually consume.

### 13.2 Input-Output Clarity

Inputs required for this step:

- the filtered VCF from [Step 12](#12-filter-to-high-confidence-snps)
- the software environment from [Step 2](#2-software), especially `plink`

Expected input structure:

- `variants/pilot.filtered.vcf.gz`
  - compressed filtered multisample SNP callset
- `variants/pilot.filtered.vcf.gz.tbi`
  - VCF index

Outputs expected from this step:

- `plink/pilot_raw.bed`, `plink/pilot_raw.bim`, `plink/pilot_raw.fam`
  - direct VCF-to-PLINK conversion output
- `plink/pilot_qc.bed`, `plink/pilot_qc.bim`, `plink/pilot_qc.fam`
  - genotype matrix after sample and marker QC
- `plink/pilot_raw_qcstats.imiss`, `plink/pilot_raw_qcstats.lmiss`, `plink/pilot_raw_qcstats.frq`
  - pre-filter missingness and allele-frequency summaries
- `plink/pilot_qcstats.imiss`, `plink/pilot_qcstats.lmiss`, `plink/pilot_qcstats.frq`
  - post-filter QC summaries
- `logs/pipeline/plink_qc_validation.txt`
  - validation summary for conversion and retention

!!! example "PLINK outputs"

    ```text
    plink/pilot_raw.bed
    plink/pilot_raw.bim
    plink/pilot_raw.fam
    plink/pilot_qc.bed
    plink/pilot_qc.bim
    plink/pilot_qc.fam
    logs/pipeline/plink_qc_validation.txt
    ```

### 13.3 Method and Parameter Justification

The tutorial uses PLINK binary format because it is efficient for sample-by-marker matrix operations and is a standard input format for PCA, pruning, and mixed-model preparation.

Why conversion to PLINK is appropriate here:

- PLINK stores genotype matrices compactly and supports cohort-level QC efficiently
- downstream steps such as LD pruning and PCA are simpler in PLINK format
- sample and marker counts are easy to audit through `.fam` and `.bim`

Important parameter logic:

- `--double-id`
  - sets `FID=IID` when pedigree structure is not the focus of the tutorial
- `--allow-extra-chr`
  - avoids unnecessary failures when chromosome naming is non-human or noncanonical
- `--set-missing-var-ids @:#`
  - ensures all retained SNPs have usable IDs even if the VCF lacks complete identifiers
- `--mind 0.10`
  - removes samples with more than `10%` missing genotypes
- `--geno 0.10`
  - removes SNPs missing in more than `10%` of samples
- `--maf 0.05`
  - excludes very rare variants that are unstable or uninformative in a small pilot GWAS

Why HWE filtering is not used here:

- this is a small pilot cohort
- breed structure and phenotype enrichment can make HWE difficult to interpret cleanly
- aggressive HWE filtering at this stage can remove sites for reasons unrelated to simple technical error

Alternative QC strategies and when they are preferable:

- PLINK 2
  - preferable for larger cohorts or when `pgen` workflows are already established
- stricter missingness thresholds
  - preferable for larger or higher-coverage cohorts with enough marker redundancy
- adding HWE or depth-informed genotype QC
  - preferable in publication-grade analyses after the pilot logic is already stable

!!! tip "When a different QC strategy is preferable"

    If the cohort is larger, cleaner, or intended for publication-level inference, tighten missingness thresholds and consider additional filters such as HWE, heterozygosity review, and depth-informed genotype checks. For this pilot tutorial, the priority is a stable and interpretable starting matrix.

### 13.4 Command Review and Improvement

The original commands were a good minimal start, but they needed explicit pre- and post-QC summaries so you can see what the filters actually removed rather than treating `pilot_qc` as a black box.

#### 13.4.1 Minimal Version

```bash
plink \
  --vcf variants/pilot.filtered.vcf.gz \
  --double-id \
  --allow-extra-chr \
  --set-missing-var-ids @:# \
  --make-bed \
  --out plink/pilot_raw

plink \
  --bfile plink/pilot_raw \
  --mind 0.10 \
  --geno 0.10 \
  --maf 0.05 \
  --allow-extra-chr \
  --make-bed \
  --out plink/pilot_qc
```

#### 13.4.2 Production Version

Create the PLINK-QC validation log first. This keeps conversion and matrix-filtering checks separate from raw VCF and PCA logs.

```bash
mkdir -p logs/pipeline
: > logs/pipeline/plink_qc_validation.txt
```

Convert the filtered VCF into a raw PLINK binary dataset first. This creates the matrix representation before any sample- or marker-level PLINK filtering is applied.

```bash
plink \
  --vcf variants/pilot.filtered.vcf.gz \
  --double-id \
  --allow-extra-chr \
  --set-missing-var-ids @:# \
  --make-bed \
  --out plink/pilot_raw
```

Compute missingness and allele-frequency summaries on the raw PLINK matrix. These files show what entered QC before any PLINK filters were enforced.

```bash
plink \
  --bfile plink/pilot_raw \
  --missing \
  --freq \
  --allow-extra-chr \
  --out plink/pilot_raw_qcstats
```

Apply the PLINK genotype-QC filters. This produces the cleaned matrix that will feed PCA and GWAS.

```bash
plink \
  --bfile plink/pilot_raw \
  --mind 0.10 \
  --geno 0.10 \
  --maf 0.05 \
  --allow-extra-chr \
  --make-bed \
  --out plink/pilot_qc
```

Recompute missingness and allele-frequency summaries after filtering. These summaries show what survived and make retention behavior auditable.

```bash
plink \
  --bfile plink/pilot_qc \
  --missing \
  --freq \
  --allow-extra-chr \
  --out plink/pilot_qcstats
```

Record the number of raw PLINK samples. This is the baseline sample count before PLINK-level QC.

```bash
echo "[raw_samples]" | tee -a logs/pipeline/plink_qc_validation.txt
wc -l plink/pilot_raw.fam | tee -a logs/pipeline/plink_qc_validation.txt
echo | tee -a logs/pipeline/plink_qc_validation.txt
```

Record the number of raw PLINK variants. This is the baseline marker count before PLINK-level QC.

```bash
echo "[raw_variants]" | tee -a logs/pipeline/plink_qc_validation.txt
wc -l plink/pilot_raw.bim | tee -a logs/pipeline/plink_qc_validation.txt
echo | tee -a logs/pipeline/plink_qc_validation.txt
```

Record the number of post-QC samples. This shows how many animals remained after missingness filtering.

```bash
echo "[qc_samples]" | tee -a logs/pipeline/plink_qc_validation.txt
wc -l plink/pilot_qc.fam | tee -a logs/pipeline/plink_qc_validation.txt
echo | tee -a logs/pipeline/plink_qc_validation.txt
```

Record the number of post-QC variants. This shows how many SNPs remained after missingness and MAF filtering.

```bash
echo "[qc_variants]" | tee -a logs/pipeline/plink_qc_validation.txt
wc -l plink/pilot_qc.bim | tee -a logs/pipeline/plink_qc_validation.txt
echo | tee -a logs/pipeline/plink_qc_validation.txt
```

Compute the sample retention fraction. This provides a compact summary of how much of the cohort survived QC.

```bash
echo "[sample_retention_fraction]" | tee -a logs/pipeline/plink_qc_validation.txt
awk 'BEGIN{r=0;q=0} FNR==NR{r=$1; next} {q=$1; if(r>0) print q/r; else print "NA"}' \
  <(wc -l < plink/pilot_raw.fam) <(wc -l < plink/pilot_qc.fam) | tee -a logs/pipeline/plink_qc_validation.txt
echo | tee -a logs/pipeline/plink_qc_validation.txt
```

Compute the variant retention fraction. This summarizes how much of the marker set survived matrix-level filtering.

```bash
echo "[variant_retention_fraction]" | tee -a logs/pipeline/plink_qc_validation.txt
awk 'BEGIN{r=0;q=0} FNR==NR{r=$1; next} {q=$1; if(r>0) print q/r; else print "NA"}' \
  <(wc -l < plink/pilot_raw.bim) <(wc -l < plink/pilot_qc.bim) | tee -a logs/pipeline/plink_qc_validation.txt
echo | tee -a logs/pipeline/plink_qc_validation.txt
```

Why this version is better:

- conversion and QC should be separated so raw and filtered matrices can be compared
- pre-QC missingness and frequency summaries are useful for diagnosing whether filters are behaving reasonably
- retention fractions matter because a pilot can become too small to interpret if filters are too aggressive

!!! note

    Genotype QC is only interpretable when you can compare what entered and what survived. Without raw-versus-filtered counts, it is hard to tell whether the final matrix is appropriately curated or accidentally over-filtered.

### 13.5 QC checks

| Metric | Expected Range | Concern Threshold | Interpretation |
|--------|----------------|------------------|----------------|
| PLINK conversion completeness | `.bed`, `.bim`, `.fam` all present | any missing file | The genotype matrix was not created successfully. |
| Raw sample count | matches filtered VCF sample count | any mismatch | Sample identity drifted during conversion. |
| Raw variant count | nonzero and broadly consistent with Step 12 output | zero or implausibly small | Conversion or upstream VCF handling failed. |
| Post-QC sample missingness | all retained samples `<=10%` missing | any retained sample `>10%` | Sample-level QC is not being enforced correctly. |
| Post-QC marker missingness | all retained markers `<=10%` missing | any retained marker `>10%` | Marker-level QC is not being enforced correctly. |
| Minor allele frequency | all retained markers `>=0.05` | many borderline rare sites remain unexpectedly | Small-cohort stability may be poor. |
| Sample retention | preferably high; often `>80-90%` in a coherent pilot | major sample loss | The pilot may become too small for meaningful structure and GWAS analysis. |
| Variant retention | should remain substantial after QC | extreme collapse | Indicates over-stringent filters or very poor raw genotype quality. |

How to compute and interpret these criteria:

- use `.fam` line counts for sample counts and `.bim` line counts for variant counts
- use `plink --missing` outputs (`.imiss`, `.lmiss`) to confirm post-QC missingness behavior
- use `plink --freq` outputs to inspect allele-frequency distribution before and after filtering
- compare retention fractions rather than looking only at final counts

!!! warning

    In a small pilot, over-filtering can make the final matrix look technically clean but analytically weak. A very small surviving sample set or a heavily collapsed marker set may undermine the next PCA step.

### 13.6 Decision rules

Decision logic:

- Condition A -> proceed  
  Proceed if PLINK conversion succeeded, sample names remain consistent, post-QC missingness thresholds are met, and the retained sample/marker counts remain large enough for population-structure analysis.
- Condition B -> investigate  
  Investigate if sample or variant retention is noticeably lower than expected, or if one sample is close to the missingness cutoff while the rest of the cohort is stable.
- Condition C -> stop  
  Stop if PLINK conversion fails, sample identity drifts, or QC removes so many samples or markers that the pilot matrix is no longer suitable for PCA and GWAS preparation.

!!! danger "Stop Condition"

    Do not move into structure analysis if the PLINK matrix is incomplete, if sample identities do not match the intended cohort, or if QC collapses the pilot to a biologically or statistically uninformative size.

### 13.7 Common failure modes

!!! failure "PLINK conversion fails or produces incomplete output"

    **Symptom:** one or more of `.bed`, `.bim`, or `.fam` is missing.  
    **Likely cause:** malformed VCF records, unsupported chromosome naming without `--allow-extra-chr`, or upstream file corruption.  
    **Diagnosis:** inspect the PLINK log and confirm that `variants/pilot.filtered.vcf.gz` is readable and indexed.  
    **Fix:** validate the VCF first, then rerun conversion with the appropriate chromosome-handling settings.

!!! failure "Sample count changes unexpectedly at conversion time"

    **Symptom:** `.fam` contains fewer or differently named samples than the filtered VCF.  
    **Likely cause:** sample-name handling drift, malformed VCF sample columns, or stale input files.  
    **Diagnosis:** compare VCF sample names with `.fam` entries directly.  
    **Fix:** confirm the input VCF is the intended current file and rerun conversion after fixing name consistency.

!!! failure "QC removes too many variants"

    **Symptom:** post-QC `.bim` is much smaller than expected.  
    **Likely cause:** low-coverage missingness, poor raw genotype quality, or thresholds that are too strict for the pilot.  
    **Diagnosis:** inspect `.lmiss` and `.frq` outputs to see whether missingness or rarity is driving attrition.  
    **Fix:** review whether the problem is cohort-wide evidence quality or merely an over-stringent pilot filter.

!!! failure "QC removes too many samples"

    **Symptom:** the pilot becomes too small after applying `--mind 0.10`.  
    **Likely cause:** one or more samples had poor genotype completeness, often reflecting upstream alignment or calling problems.  
    **Diagnosis:** inspect `.imiss` and compare flagged samples back to alignment and calling QC.  
    **Fix:** investigate the offending samples upstream rather than assuming the issue is purely PLINK-level.

### 13.8 What this step is really doing

PLINK conversion is more than a format change. It turns the VCF into an explicit sample-by-marker matrix, which is the representation used by most downstream population-genetic and association methods. Genotype QC then acts on that matrix by removing rows or columns whose information content is too weak or too unstable for reliable inference.

Missingness and MAF filters serve different purposes. Missingness filters reduce uncertainty introduced by poorly observed samples or loci, while MAF filters remove sites that are too rare to be informative in a small pilot cohort. In a low-coverage GWAS tutorial, those filters are a compromise between matrix cleanliness and retaining enough information for structure analysis.

!!! note

    This step is the first point where the data are handled explicitly as a genotype matrix rather than a sequencing-derived variant file. That shift is what makes PCA and GWAS possible in the next stages.

### 13.9 What carries forward

The next step, [Step 14](#14-check-population-structure), uses the QC-filtered PLINK dataset to test whether cohort structure or outliers could confound the GWAS.

Information passed forward:

- `plink/pilot_qc.bed`, `.bim`, and `.fam`
- pre- and post-QC missingness summaries
- pre- and post-QC allele-frequency summaries
- retained sample and marker counts after genotype filtering

!!! note

    Any unusual PCA pattern in Step 14 should be interpreted partly in light of the sample-retention and missingness behavior observed here.

### 13.10 Reproducibility notes

This step depends on:

- the filtered VCF from [Step 12](#12-filter-to-high-confidence-snps)
- the `plink` tool from [Step 2](#2-software)

Assumptions:

- the filtered VCF contains the intended final pilot cohort from Step 12
- chromosome naming may require `--allow-extra-chr`
- the pilot is small enough that moderate MAF and missingness thresholds are more appropriate than highly aggressive filtering
- the tutorial prioritizes stable matrix construction over exhaustive publication-grade QC

Known risks:

- low-coverage missingness can remove more samples or markers than expected
- inconsistent sample naming can silently propagate into PCA and GWAS
- over-stringent filters can make a technically clean but analytically weak matrix
- rerunning QC with different thresholds produces a meaningfully different genotype dataset

!!! warning

    Reproducibility of this step depends on preserving the raw and QCed PLINK files, the PLINK logs, and the missingness/frequency summaries. If thresholds are changed later, the resulting `pilot_qc` dataset should be treated as a different analysis state.

---

**============================== STEP 14 ==============================**

## 14. Check Population Structure

This step tests whether the QC-filtered genotype matrix contains population structure or sample outliers that could confound the GWAS if ignored.

### 14.1 Purpose

Computationally, the goal here is to reduce redundancy through LD pruning and then summarize the major axes of genetic variation with principal component analysis. Biologically, the goal is to determine whether horned and polled animals differ genetically in ways that reflect background structure rather than only the trait of interest.

This step solves a key confounding problem in association studies: if genotype variation tracks ancestry, breed substructure, project origin, or mislabeled samples, apparent phenotype associations can be inflated or distorted. PCA provides an early check before mixed-model GWAS is run.

> **Why this matters**  
> Step 13 created a cleaner genotype matrix. Step 14 asks whether that matrix contains hidden structure. If strong structure is present, a naive association model can mistake ancestry differences for trait biology.

### 14.2 Input-Output Clarity

Inputs required for this step:

- the QC-filtered PLINK dataset from [Step 13](#13-convert-to-plink-and-run-genotype-qc)
- the curated metadata table in [metadata/phenotype_template.tsv](resources/metadata/phenotype_template.tsv)
- the software environment from [Step 2](#2-software), especially `plink`

Expected input structure:

- `plink/pilot_qc.bed`, `plink/pilot_qc.bim`, `plink/pilot_qc.fam`
  - genotype matrix after sample and marker QC
- phenotype and sex labels in the metadata table
  - used for interpretation after PCA

Outputs expected from this step:

- `plink/pilot_pruned.prune.in`
  - markers retained after LD pruning
- `plink/pilot_pruned.prune.out`
  - markers excluded by LD pruning
- `results/pca/pilot.eigenvec`
  - per-sample principal component scores
- `results/pca/pilot.eigenval`
  - eigenvalues for the principal components
- `results/pca/pilot.annotated.tsv`
  - PCA scores merged with phenotype metadata for interpretation
- `logs/pipeline/pca_validation.txt`
  - sample-count and file-completeness validation

!!! example "PCA outputs"

    ```text
    plink/pilot_pruned.prune.in
    results/pca/pilot.eigenvec
    results/pca/pilot.eigenval
    results/pca/pilot.annotated.tsv
    logs/pipeline/pca_validation.txt
    ```

### 14.3 Method and Parameter Justification

The tutorial uses LD pruning followed by PCA because principal components are meant to summarize broad ancestry-like structure, not dense clusters of highly correlated nearby SNPs.

Why LD pruning is necessary:

- nearby SNPs in strong linkage disequilibrium can overweight local haplotypes
- PCA on an unpruned marker set can overemphasize correlated genomic regions rather than broad structure
- pruning makes the PCA axes more interpretable as genome-wide structure summaries

Why the current pruning parameters are appropriate:

- `--indep-pairwise 50 5 0.2`
  - uses a `50`-SNP window
  - shifts the window by `5` SNPs at a time
  - removes one SNP from pairs with `r^2 > 0.2`
- this is a common practical compromise for small to moderate GWAS datasets
- it reduces redundancy without stripping the matrix too aggressively

Why PCA is appropriate here:

- it provides an unsupervised view of the strongest axes of genetic variation
- it can reveal outliers, hidden structure, or project-driven clustering
- the top PCs can later be used for interpretation or, in some workflows, as covariates

Alternative structure checks and when they are preferable:

- kinship matrix inspection
  - preferable when close relatedness is the dominant concern
- ADMIXTURE or clustering models
  - preferable when ancestry decomposition is the main question
- retaining more or fewer PCs
  - depends on cohort size and complexity; a small pilot should not be overinterpreted from too many axes

!!! tip "When a different structure strategy is preferable"

    If the cohort becomes larger or more heterogeneous, combine PCA with kinship review and project-aware plotting. For this pilot tutorial, LD-pruned PCA is the simplest defensible first structure check.

### 14.4 Command Review and Improvement

The original commands captured the essential mechanics, but they needed a validation layer and an annotated PCA table so the PCs can be interpreted against phenotype labels rather than as unlabeled numbers.

#### 14.4.1 Minimal Version

```bash
plink \
  --bfile plink/pilot_qc \
  --indep-pairwise 50 5 0.2 \
  --allow-extra-chr \
  --out plink/pilot_pruned

plink \
  --bfile plink/pilot_qc \
  --extract plink/pilot_pruned.prune.in \
  --pca 10 \
  --allow-extra-chr \
  --out results/pca/pilot
```

#### 14.4.2 Production Version

Create the PCA output and validation-log directories first. This keeps structure-analysis artifacts separate from the genotype-matrix files.

```bash
mkdir -p logs/pipeline results/pca
: > logs/pipeline/pca_validation.txt
```

Run LD pruning on the QCed matrix. This creates the marker subset used for structure analysis.

```bash
plink \
  --bfile plink/pilot_qc \
  --indep-pairwise 50 5 0.2 \
  --allow-extra-chr \
  --out plink/pilot_pruned
```

Run PCA on the pruned marker set. This produces the eigenvectors and eigenvalues that summarize the major axes of genotype variation.

```bash
plink \
  --bfile plink/pilot_qc \
  --extract plink/pilot_pruned.prune.in \
  --pca 10 \
  --allow-extra-chr \
  --out results/pca/pilot
```

Annotate the PCA output with phenotype and sex metadata. This makes the eigenvector file interpretable in biological terms rather than only as unlabeled sample coordinates.

```bash
awk 'BEGIN{OFS="\t"} FNR==NR && NR>1 {pheno[$2]=$7; sex[$2]=$9; next} \
     FNR==1 {print "FID","IID","PHENO","SEX","PC1","PC2","PC3","PC4","PC5","PC6","PC7","PC8","PC9","PC10"; next} \
     {print $1,$2,pheno[$2],sex[$2],$3,$4,$5,$6,$7,$8,$9,$10,$11,$12}' \
     metadata/phenotype_template.tsv results/pca/pilot.eigenvec > results/pca/pilot.annotated.tsv
```

Record the number of QCed samples entering PCA. This gives the sample-count baseline for the PCA outputs.

```bash
echo "[qc_samples]" | tee -a logs/pipeline/pca_validation.txt
wc -l plink/pilot_qc.fam | tee -a logs/pipeline/pca_validation.txt
echo | tee -a logs/pipeline/pca_validation.txt
```

Record the number of retained pruned markers. This shows how many SNPs contributed to the PCA.

```bash
echo "[pruned_markers_retained]" | tee -a logs/pipeline/pca_validation.txt
wc -l plink/pilot_pruned.prune.in | tee -a logs/pipeline/pca_validation.txt
echo | tee -a logs/pipeline/pca_validation.txt
```

Record the number of removed markers. This helps interpret whether pruning behaved reasonably.

```bash
echo "[pruned_markers_removed]" | tee -a logs/pipeline/pca_validation.txt
wc -l plink/pilot_pruned.prune.out | tee -a logs/pipeline/pca_validation.txt
echo | tee -a logs/pipeline/pca_validation.txt
```

Count the annotated PCA samples. This checks whether annotation preserved the full QCed cohort.

```bash
echo "[pca_samples]" | tee -a logs/pipeline/pca_validation.txt
tail -n +2 results/pca/pilot.annotated.tsv | wc -l | tee -a logs/pipeline/pca_validation.txt
echo | tee -a logs/pipeline/pca_validation.txt
```

Count the eigenvalues produced. This is a simple completeness check on the PCA output itself.

```bash
echo "[pca_eigenvalues]" | tee -a logs/pipeline/pca_validation.txt
wc -l results/pca/pilot.eigenval | tee -a logs/pipeline/pca_validation.txt
echo | tee -a logs/pipeline/pca_validation.txt
```

Why this version is better:

- PCA should be run on the pruned marker set, not the full post-QC genotype matrix
- annotated PCA output makes phenotype-aware interpretation much easier
- sample counts should match between the QCed PLINK matrix and the PCA table

!!! note

    PCA is only useful when you can tie each point back to a real sample and phenotype label. A valid eigenvector file without annotation is still hard to interpret biologically.

### 14.5 QC checks

| Metric | Expected Range | Concern Threshold | Interpretation |
|--------|----------------|------------------|----------------|
| Pruned-marker retention | substantial subset of post-QC markers | extremely small retained set | May indicate over-pruning or an unexpectedly tiny input set. |
| PCA sample count | exactly matches `plink/pilot_qc.fam` | any mismatch | Sample loss or file mismatch occurred between QC and PCA. |
| Top PC interpretability | no obvious technical artifact dominating by default | one extreme outlier or complete phenotype/project separation on PC1 | Suggests possible confounding or sample-level problems. |
| Outlier burden | none or very few mild outliers | one or more extreme isolated samples | May indicate mislabeled, contaminated, or technically unusual samples. |
| Project-driven separation | minimal in a single-project pilot | any strong project-like clustering if mixed cohorts are used later | Signals confounding risk in scale-up analyses. |

How to compute and interpret these criteria:

- compare line counts between `plink/pilot_qc.fam` and `results/pca/pilot.annotated.tsv`
- inspect the number of retained pruned markers through `prune.in`
- plot or inspect `PC1` and `PC2` using the annotated PCA table
- color PCA points by phenotype, sex, and later by project if cohorts are combined

!!! warning

    PCA is descriptive, not corrective by itself. A visually strong separation on early PCs is a warning about confounding, not proof of a causal trait signal.

### 14.6 Decision rules

Decision logic:

- Condition A -> proceed  
  Proceed if PCA completed successfully, all expected samples are present, and there is no severe unexplained outlier or overwhelming structure signal that makes the cohort obviously confounded.
- Condition B -> investigate  
  Investigate if one or two samples are clear outliers, or if horned and polled groups separate strongly on early PCs in a way that may reflect background structure rather than trait biology.
- Condition C -> stop  
  Stop if PCA sample counts do not match the QCed PLINK dataset, if extreme outliers remain unexplained, or if the cohort appears so structurally stratified that GWAS interpretation would be unreliable without further action.

!!! danger "Stop Condition"

    Do not move into GWAS if PCA reveals sample mismatches, extreme outliers, or major confounding structure that has not been investigated. A mixed-model can mitigate structure, but it does not excuse ignoring obvious cohort pathologies.

### 14.7 Common failure modes

!!! failure "PCA sample count does not match the QCed PLINK matrix"

    **Symptom:** fewer samples appear in `pilot.eigenvec` than in `pilot_qc.fam`.  
    **Likely cause:** incomplete PCA output, stale files, or an execution problem.  
    **Diagnosis:** compare counts directly and inspect PLINK logs for failed or partial runs.  
    **Fix:** rerun PCA after confirming that the pruned marker list and QCed PLINK files are current and complete.

!!! failure "One sample is an extreme PCA outlier"

    **Symptom:** one point lies far away from the rest of the pilot on PC1 or PC2.  
    **Likely cause:** sample mislabeling, contamination, technical artifact, or unusual ancestry.  
    **Diagnosis:** trace that sample back through PLINK missingness, raw variant QC, alignment QC, and metadata.  
    **Fix:** investigate the sample systematically before deciding whether to exclude it.

!!! failure "Horned and polled groups separate strongly on early PCs"

    **Symptom:** phenotype groups cluster apart even before GWAS.  
    **Likely cause:** true trait-correlated structure, hidden relatedness, or a confounded cohort composition.  
    **Diagnosis:** compare PC separation with metadata such as sex, project, and sample subset; inspect whether outliers or batch patterns are involved.  
    **Fix:** do not assume the pattern is biological signal alone; proceed into mixed-model GWAS cautiously and document the confounding risk.

!!! failure "Too few markers remain after pruning"

    **Symptom:** `prune.in` is very small relative to the QCed marker set.  
    **Likely cause:** over-pruning, small input marker set, or unusual LD structure.  
    **Diagnosis:** compare marker counts before and after pruning and inspect whether upstream marker attrition was already severe.  
    **Fix:** reassess whether the genotype matrix is too small or too filtered for a meaningful PCA.

### 14.8 What this step is really doing

PCA reduces a high-dimensional genotype matrix into a small number of orthogonal axes that explain the major patterns of variation across samples. In GWAS, those axes are not themselves the goal; they are a diagnostic lens on ancestry, structure, outliers, and hidden technical stratification.

LD pruning matters because PCA is sensitive to correlated markers. Without pruning, dense local haplotypes can dominate the variance structure and make the PCs less representative of broad genome-wide relationships. In a pilot GWAS, the purpose of PCA is therefore not fine population-history reconstruction, but confounding detection.

!!! note

    The question in this step is not “Do the groups differ?” but “Could background genotype structure make the groups appear to differ even if the causal signal is weaker than it looks?”

### 14.9 What carries forward

The next step, [Step 15](#15-run-a-mixed-model-gwas), uses the QCed genotype matrix with the structure context established here to run association testing in a way that is more robust to relatedness and confounding.

Information passed forward:

- the QCed PLINK matrix from Step 13
- the pruned marker list used for PCA
- PCA scores and eigenvalues
- an interpretation of whether the cohort contains concerning outliers or visible structure

!!! note

    If Step 15 produces a strong association signal, interpret it in light of the PCA patterns seen here. A Manhattan peak is more convincing when the structure check has already been addressed.

### 14.10 Reproducibility notes

This step depends on:

- the QCed PLINK dataset from [Step 13](#13-convert-to-plink-and-run-genotype-qc)
- the metadata table in [metadata/phenotype_template.tsv](resources/metadata/phenotype_template.tsv)
- the `plink` tool from [Step 2](#2-software)

Assumptions:

- the QCed genotype matrix is large enough to support a meaningful PCA
- phenotype and sex annotations are available for interpretation
- the pilot remains a single-project cohort unless explicitly expanded later
- PCA is being used as a structure diagnostic rather than a final inferential endpoint

Known risks:

- small pilot size can make PCA patterns noisy
- sample outliers may reflect technical artifacts rather than biology
- future multi-project scale-up can introduce stronger structure than is visible here
- overinterpreting PC separation can be as misleading as ignoring it

!!! warning

    Reproducibility of this step depends on preserving the pruned marker lists, eigenvectors, eigenvalues, annotated PCA table, and PLINK logs. If pruning parameters or marker filters change later, the PCA should be treated as a different structure analysis state.

---

**============================== STEP 15 ==============================**

## 15. Run a Mixed-Model GWAS

This step runs the first association model using a kinship-aware mixed model so that relatedness and residual structure are less likely to inflate the horned-versus-polled signal.

### 15.1 Purpose

Computationally, the goal here is to build phenotype and covariate vectors in PLINK sample order, estimate a kinship matrix, and run a mixed-model SNP association test. Biologically, the goal is to detect genomic regions associated with polled versus horned status while accounting for background genetic similarity among the goats.

This step solves a core GWAS validity problem: a naive association test can confuse relatedness or structure with phenotype signal. A mixed model uses a kinship matrix to absorb part of that background covariance before testing each SNP.

> **Why this matters**  
> Step 14 checked whether structure exists. Step 15 uses that context and the genotype matrix itself to fit an association model that is more robust than simple uncorrected case-control testing.

### 15.2 Input-Output Clarity

Inputs required for this step:

- the QCed PLINK dataset from [Step 13](#13-convert-to-plink-and-run-genotype-qc)
- the phenotype metadata table [metadata/phenotype_template.tsv](resources/metadata/phenotype_template.tsv)
- the software environment from [Step 2](#2-software), especially `gemma`

Expected input structure:

- `plink/pilot_qc.bed`, `plink/pilot_qc.bim`, `plink/pilot_qc.fam`
  - GWAS-ready genotype matrix
- `metadata/phenotype_template.tsv`
  - `phenotype_gemma` in column `7`
  - `sex` in column `9`
  - `keep` in column `10`

Outputs expected from this step:

- `metadata/gemma_pheno_map.txt`
  - sample-to-phenotype lookup table
- `metadata/gemma_sex_map.txt`
  - sample-to-sex lookup table
- `metadata/polled.gemma.pheno`
  - one-column phenotype file in `.fam` order
- `metadata/sex.gemma.cov`
  - one-column covariate file in `.fam` order
- `output/pilot_kinship.cXX.txt`
  - realized relatedness matrix from GEMMA
- `output/pilot_polled_lmm.assoc.txt`
  - SNP-level association results
- `logs/pipeline/gemma_validation.txt`
  - validation summary for sample order and output completeness

!!! example "GWAS outputs"

    ```text
    metadata/polled.gemma.pheno
    metadata/sex.gemma.cov
    output/pilot_kinship.cXX.txt
    output/pilot_polled_lmm.assoc.txt
    logs/pipeline/gemma_validation.txt
    ```

### 15.3 Method and Parameter Justification

The tutorial uses `GEMMA` because it provides a practical mixed-model workflow for small to moderate datasets and integrates naturally with PLINK binary inputs.

Why a mixed model is appropriate here:

- relatedness is plausible even within a breed-focused pilot
- residual structure may remain even after PCA review
- the kinship term helps absorb background similarity that could otherwise inflate associations

Why `GEMMA` is reasonable for this teaching workflow:

- it is lightweight and works directly with PLINK files
- it supports kinship estimation and mixed-model association in one framework
- it is widely used in teaching and methodological examples

Important parameter logic:

- `-gk 1`
  - estimates a centered relatedness matrix from the genotype data
- `-lmm 4`
  - uses GEMMA's standard linear mixed-model association mode
- `-c metadata/sex.gemma.cov`
  - includes sex as a simple fixed-effect covariate
- `-p metadata/polled.gemma.pheno`
  - supplies the phenotype in exact sample order

Important modeling caveat:

- the horned-versus-polled trait is binary
- `GEMMA -lmm 4` is therefore a pragmatic linear-model approximation for this small teaching dataset
- this is acceptable for learning, but it is not the ideal logistic mixed-model formulation for large formal case-control analyses

Alternative association strategies and when they are preferable:

- logistic mixed-model tools such as SAIGE, REGENIE, or GMMAT
  - preferable for larger binary-trait studies
- adding PCs as covariates
  - preferable when PCA suggests residual structure not fully captured by kinship alone
- simpler linear or chi-square testing
  - generally worse here because it ignores relatedness

!!! tip "When a different GWAS model is preferable"

    For publication-grade binary-trait studies, prefer a logistic mixed-model framework or at least justify carefully why an LMM approximation is acceptable. For this pilot tutorial, GEMMA is a practical bridge between realism and tractability.

### 15.4 Command Review and Improvement

The original commands captured the essential sequence, but they needed a clearer phenotype/covariate construction step, explicit sample-order validation, and an auditable check that the association result actually corresponds to the intended cohort.

#### 15.4.1 Minimal Version

```bash
awk 'NR>1 && $10==1 {print $2, $7}' metadata/phenotype_template.tsv > metadata/gemma_pheno_map.txt
awk 'NR>1 && $10==1 {sex=($9=="M"?1:0); print $2, sex}' metadata/phenotype_template.tsv > metadata/gemma_sex_map.txt

awk 'FNR==NR {a[$1]=$2; next} {print a[$2]}' metadata/gemma_pheno_map.txt plink/pilot_qc.fam > metadata/polled.gemma.pheno
awk 'FNR==NR {a[$1]=$2; next} {print a[$2]}' metadata/gemma_sex_map.txt plink/pilot_qc.fam > metadata/sex.gemma.cov

gemma \
  -bfile plink/pilot_qc \
  -gk 1 \
  -o pilot_kinship

gemma \
  -bfile plink/pilot_qc \
  -k output/pilot_kinship.cXX.txt \
  -c metadata/sex.gemma.cov \
  -p metadata/polled.gemma.pheno \
  -lmm 4 \
  -o pilot_polled_lmm
```

#### 15.4.2 Production Version

Create the GEMMA validation log first. This keeps the association-model audit separate from PLINK and PCA validation.

```bash
mkdir -p logs/pipeline
: > logs/pipeline/gemma_validation.txt
```

Create the phenotype lookup table from the metadata sheet. This isolates the active cohort and its GWAS phenotype coding before the rows are reordered into `.fam` order.

```bash
awk 'NR>1 && $10==1 {print $2, $7}' metadata/phenotype_template.tsv > metadata/gemma_pheno_map.txt
```

Create the sex covariate lookup table from the same active cohort. This keeps phenotype and covariate derivation synchronized.

```bash
awk 'NR>1 && $10==1 {sex=($9=="M"?1:0); print $2, sex}' metadata/phenotype_template.tsv > metadata/gemma_sex_map.txt
```

Reorder the phenotype vector into PLINK `.fam` order. This is the critical step that makes the GEMMA phenotype file align with the genotype matrix.

```bash
awk 'FNR==NR {a[$1]=$2; next} {print a[$2]}' metadata/gemma_pheno_map.txt plink/pilot_qc.fam > metadata/polled.gemma.pheno
```

Reorder the covariate vector into the same `.fam` order. GEMMA assumes row alignment rather than matching by sample ID.

```bash
awk 'FNR==NR {a[$1]=$2; next} {print a[$2]}' metadata/gemma_sex_map.txt plink/pilot_qc.fam > metadata/sex.gemma.cov
```

Estimate the kinship matrix first. This produces the background covariance object used by the mixed model.

```bash
gemma \
  -bfile plink/pilot_qc \
  -gk 1 \
  -o pilot_kinship
```

Run the mixed-model association test after kinship estimation. This uses the kinship matrix plus the aligned phenotype and covariate vectors to generate SNP-level association output.

```bash
gemma \
  -bfile plink/pilot_qc \
  -k output/pilot_kinship.cXX.txt \
  -c metadata/sex.gemma.cov \
  -p metadata/polled.gemma.pheno \
  -lmm 4 \
  -o pilot_polled_lmm
```

Record the number of samples in the `.fam` file. This is the baseline row count that phenotype and covariate files must match exactly.

```bash
echo "[fam_samples]" | tee -a logs/pipeline/gemma_validation.txt
wc -l plink/pilot_qc.fam | tee -a logs/pipeline/gemma_validation.txt
echo | tee -a logs/pipeline/gemma_validation.txt
```

Record the phenotype row count. This checks whether the phenotype vector is complete and aligned to the cohort size.

```bash
echo "[phenotype_rows]" | tee -a logs/pipeline/gemma_validation.txt
wc -l metadata/polled.gemma.pheno | tee -a logs/pipeline/gemma_validation.txt
echo | tee -a logs/pipeline/gemma_validation.txt
```

Record the covariate row count. This ensures the covariate vector matches the same sample order and size.

```bash
echo "[covariate_rows]" | tee -a logs/pipeline/gemma_validation.txt
wc -l metadata/sex.gemma.cov | tee -a logs/pipeline/gemma_validation.txt
echo | tee -a logs/pipeline/gemma_validation.txt
```

Check whether the kinship file exists. The mixed model should not be interpreted if this file is missing.

```bash
echo "[kinship_exists]" | tee -a logs/pipeline/gemma_validation.txt
if [ -s output/pilot_kinship.cXX.txt ]; then echo YES; else echo NO; fi | tee -a logs/pipeline/gemma_validation.txt
echo | tee -a logs/pipeline/gemma_validation.txt
```

Check whether the association file exists. This confirms that the GWAS model completed and wrote output.

```bash
echo "[assoc_exists]" | tee -a logs/pipeline/gemma_validation.txt
if [ -s output/pilot_polled_lmm.assoc.txt ]; then echo YES; else echo NO; fi | tee -a logs/pipeline/gemma_validation.txt
echo | tee -a logs/pipeline/gemma_validation.txt
```

Finally, count the number of association-result rows. This is a simple check that the output is not empty even when the file exists.

```bash
echo "[assoc_row_count]" | tee -a logs/pipeline/gemma_validation.txt
if [ -s output/pilot_polled_lmm.assoc.txt ]; then
  tail -n +2 output/pilot_polled_lmm.assoc.txt | wc -l
else
  echo 0
fi | tee -a logs/pipeline/gemma_validation.txt
echo | tee -a logs/pipeline/gemma_validation.txt
```

Why this version is better:

- GEMMA phenotype and covariate files must match `.fam` order exactly
- sample-order validation is essential because GEMMA does not use sample IDs to align rows
- kinship estimation and association should be treated as distinct outputs, each worth validating

!!! note

    In GEMMA, a perfectly formed phenotype file with the wrong row order is still wrong. Row order is part of the model specification.

### 15.5 QC checks

| Metric | Expected Range | Concern Threshold | Interpretation |
|--------|----------------|------------------|----------------|
| Phenotype row count | exactly matches `.fam` row count | any mismatch | Sample order or sample inclusion is broken. |
| Covariate row count | exactly matches `.fam` row count | any mismatch | Covariate alignment is broken. |
| Kinship file existence | present and nonempty | missing or empty | The mixed model cannot be fit as intended. |
| Association result existence | present and nonempty | missing or empty | GWAS did not run successfully. |
| Association row count | nonzero and typically close to tested SNP count | zero or implausibly small | Suggests the model failed or the marker set is not entering the test correctly. |
| Genomic inflation impression | broadly reasonable in a small pilot | extreme inflation or deflation | May indicate unresolved confounding, tiny sample size effects, or modeling problems. |
| Top-hit plausibility | strongest signals should be regionally interpretable | only scattered isolated noise | May indicate limited power or a low-quality input matrix. |

How to compute and interpret these criteria:

- compare line counts of `.fam`, phenotype, and covariate files
- confirm that `output/pilot_kinship.cXX.txt` and `output/pilot_polled_lmm.assoc.txt` exist and are nonempty
- compare association row count with the number of tested SNPs in the QCed matrix
- inspect the association results together with the PCA context from Step 14

!!! warning

    A GWAS output file is not itself evidence that the model was valid. Sample-order mismatch, phenotype miscoding, or unresolved structure can produce apparently clean output files with misleading statistics.

### 15.6 Decision rules

Decision logic:

- Condition A -> proceed  
  Proceed if phenotype and covariate row counts match `.fam`, kinship estimation succeeds, the association result file is complete, and the output looks broadly plausible given the pilot size.
- Condition B -> investigate  
  Investigate if the model runs but the result looks unstable, inflated, unexpectedly empty, or inconsistent with the structure context from Step 14.
- Condition C -> stop  
  Stop if sample-order alignment fails, the kinship file is missing, the association file is empty, or the phenotype encoding itself is uncertain.

!!! danger "Stop Condition"

    Do not interpret GWAS results if phenotype/covariate row counts do not match the PLINK sample count, if GEMMA outputs are incomplete, or if the binary phenotype encoding is not clearly defined and documented.

### 15.7 Common failure modes

!!! failure "Phenotype file rows do not match `.fam` order"

    **Symptom:** GEMMA runs or fails unpredictably, and the phenotype vector does not match the sample matrix correctly.  
    **Likely cause:** phenotype mapping was created without enforcing `.fam` order.  
    **Diagnosis:** compare row counts and regenerate the phenotype using `.fam` as the ordering template.  
    **Fix:** rebuild `metadata/polled.gemma.pheno` and `metadata/sex.gemma.cov` from the `.fam` file exactly as shown.

!!! failure "Kinship file is missing or empty"

    **Symptom:** `output/pilot_kinship.cXX.txt` is absent or zero bytes.  
    **Likely cause:** GEMMA kinship estimation failed, often because of input or file-path problems.  
    **Diagnosis:** inspect the GEMMA log and confirm that `plink/pilot_qc` exists and is readable.  
    **Fix:** rerun the kinship step first and do not attempt association until the kinship file is valid.

!!! failure "Association output exists but looks biologically implausible"

    **Symptom:** only scattered isolated hits appear, or the output seems dominated by noise.  
    **Likely cause:** limited pilot power, remaining confounding, phenotype miscoding, or low-quality upstream genotypes.  
    **Diagnosis:** compare the GWAS output with PCA context, sample retention, and marker retention from the previous steps.  
    **Fix:** treat the pilot as a workflow validation stage and inspect upstream quality rather than overinterpreting the hit list.

!!! failure "Binary trait is analyzed with a simple LMM approximation"

    **Symptom:** the method works technically, but the user assumes it is the definitive model for a binary trait.  
    **Likely cause:** the teaching simplification is mistaken for a publication-optimal model.  
    **Diagnosis:** review whether the tutorial notes that `-lmm 4` is a pragmatic approximation here.  
    **Fix:** keep the pilot workflow, but document clearly that larger formal case-control studies may need logistic mixed-model methods.

### 15.8 What this step is really doing

A mixed model separates fixed effects from background covariance. In this case, the SNP being tested is evaluated while the kinship matrix captures part of the genome-wide similarity among animals. That matters because related goats tend to share many alleles, and a naive association test can mistake that shared background for locus-specific association.

For this tutorial, the model is intentionally pragmatic. The phenotype is binary, but the LMM is used as an accessible teaching approximation. The important concept is not that this is the ultimate binary-trait model; it is that relatedness-aware association is more defensible than ignoring covariance altogether.

!!! note

    The key inferential shift here is from “Which SNPs differ between groups?” to “Which SNPs remain associated after background genetic similarity has been partially modeled?”

### 15.9 What carries forward

The next step, [Step 16](#16-what-result-should-you-expect), interprets what a successful pilot GWAS should look like and explains why a regional signal on chromosome 1 is more realistic than exact causal-SNP recovery.

Information passed forward:

- the kinship matrix from `GEMMA`
- the mixed-model association result file
- a validated phenotype/covariate ordering
- the understanding that this pilot result is a structure-aware first-pass association analysis

!!! note

    The next interpretation step should be grounded in the limits documented here: small pilot size, low coverage, and an LMM approximation for a binary trait.

### 15.10 Reproducibility notes

This step depends on:

- the QCed PLINK dataset from [Step 13](#13-convert-to-plink-and-run-genotype-qc)
- the metadata table in [metadata/phenotype_template.tsv](resources/metadata/phenotype_template.tsv)
- the `gemma` tool from [Step 2](#2-software)

Assumptions:

- `phenotype_gemma` in the metadata table is coded appropriately for the tutorial
- `keep=1` correctly defines the active pilot cohort
- sex is a reasonable first covariate for this pilot analysis
- the small pilot justifies a pragmatic mixed-model teaching setup rather than a full publication-grade binary-trait workflow

Known risks:

- phenotype miscoding can invalidate the association test
- sample-order mistakes can silently corrupt GEMMA inputs
- small sample size can make effect estimates and p-values unstable
- changing kinship or association parameters later creates a different GWAS state

!!! warning

    Reproducibility of this step depends on preserving the metadata-derived phenotype files, the kinship file, the GEMMA logs, and the association output. If phenotype coding, covariates, or model settings change later, the resulting GWAS should be treated as a different analysis state.

---

**============================== STEP 16 ==============================**

## 16. What Result Should You Expect?

You should not promise yourself an exact replication from a tiny pilot subset. But if the workflow is working, you should expect:

- the strongest signals on goat chromosome `1`
- one region near `150.3-150.8 Mb`
- another region near `128.3-131.3 Mb`

This is a key learning point:

- your SNP GWAS points to the region
- the underlying biology in this trait involves structural variation
- the top associated SNP is not automatically the causal mutation

That is exactly the kind of realism a good GWAS tutorial should teach.

---

**============================== STEP 17 ==============================**

## 17. Structural-Variant Follow-Up

This step moves from SNP-level association to read-level mechanism checking. The goal is not to prove a structural variant from a tiny pilot alone, but to inspect whether the associated chromosome `1` intervals show depth and breakpoint-style patterns consistent with the biology reported in [Guo et al., 2021](https://pmc.ncbi.nlm.nih.gov/articles/PMC8555091/).

### 17.1 Purpose

Computationally, the goal here is to revisit the chromosome `1` GWAS intervals at BAM level, summarize local depth patterns, and visually inspect alignments for soft-clipped, split, or discordant read evidence. Biologically, the goal is to test whether the association peak is likely tagging structural variation rather than a single directly causal SNP.

This step solves a central interpretation problem in resequencing GWAS: SNP association often localizes a region, but it does not by itself identify the mutational mechanism. For this goat horn-status example, the biologically honest follow-up is to inspect whether the associated region contains read-level signatures compatible with the structural interpretation described in the paper.

> **Why this matters**  
> Step 15 tests statistical association. Step 17 asks whether the associated interval behaves like a structurally altered region when the original reads are examined directly.

### 17.2 Input-Output Clarity

Inputs required for this step:

- duplicate-marked and indexed BAM files from [Step 10](#10-align-to-the-goat-reference)
- phenotype metadata from [metadata/phenotype_template.tsv](resources/metadata/phenotype_template.tsv)
- the associated chromosome `1` intervals motivated by [Step 16](#16-what-result-should-you-expect)
- the goat reference genome from [Step 5](#5-download-the-reference-genome)
- a genome browser such as [IGV](https://igv.org/) plus `samtools`

Expected input structure:

- `alignments/*.dedup.bam`
- `alignments/*.dedup.bam.bai`
- sample labels indicating `horned`, `polled`, and optionally `PIS`
- approximate candidate intervals:
  - `chr1:129424781-129434939`
  - `chr1:150334286-150818098`

Outputs expected from this step:

- `regions/horn_sv_candidates.bed`
  - candidate intervals to inspect consistently across samples
- `stats/sv_followup/horn_sv.depth.tsv`
  - per-position depth across the candidate intervals
- `results/sv_followup/`
  - saved screenshots, notes, or small summary tables from manual inspection
- optional `igv/goat_horn_sv_session.xml`
  - a reusable IGV session file if you save the browser state

!!! example "Candidate region file"

    ```text
    chr1    129424780   129434939   deletion_candidate
    chr1    150334285   150818098   duplication_candidate
    ```

### 17.3 Method and Parameter Justification

This tutorial uses a combined visual-plus-quantitative follow-up:

- `samtools depth` for targeted depth summaries
- `IGV` for direct inspection of alignment patterns
- phenotype-group comparison across horned, polled, and optionally `PIS` samples

Why this combination is appropriate:

- depth shifts can reveal deletion- or duplication-like behavior
- visual alignment review can reveal clusters of soft-clipped or discordant reads near breakpoints
- a browser-based check teaches the difference between statistical association and molecular mechanism

Important reasoning behind the suggested settings:

- targeted interval inspection is used instead of whole-genome SV scanning
  - this keeps the analysis tied to the GWAS signal
- `samtools depth -aa`
  - retains positions even when depth falls to zero, which matters for deletion-like signatures
- including `PIS` only at this stage
  - helps explore mechanism without contaminating the first binary GWAS model
- using multiple animals per phenotype class
  - reduces the risk of mistaking one poor-quality sample for a trait-level structural pattern

Alternative strategies and when they are preferable:

- `mosdepth`
  - preferable when you want faster, cleaner region-level depth summaries across many BAMs
- formal SV callers such as `Manta`, `DELLY`, `LUMPY`, or `smoove`
  - preferable for publication-grade breakpoint discovery and event genotyping
- assembly- or long-read-based validation
  - preferable when exact breakpoint reconstruction is the goal

!!! tip "When a different SV approach is better"

    If the tutorial is later expanded into a manuscript-grade analysis, treat IGV plus depth review as hypothesis support, not final SV proof. Formal callers or orthogonal validation become more appropriate at that stage.

### 17.4 Command Review and Improvement

The original step correctly emphasized bringing `PIS` back in and inspecting the chromosome `1` regions, but it was too brief to be reproducible. The improved version turns that idea into a traceable interval-inspection workflow.

#### 17.4.1 Minimal Version

```bash
mkdir -p regions stats/sv_followup results/sv_followup

printf "chr1\t129424780\t129434939\tdeletion_candidate\nchr1\t150334285\t150818098\tduplication_candidate\n" \
  > regions/horn_sv_candidates.bed

samtools depth -aa -b regions/horn_sv_candidates.bed alignments/*.dedup.bam \
  > stats/sv_followup/horn_sv.depth.tsv
```

Then open the BAMs in `IGV`, load `ref/ARS1.fa`, navigate to both candidate intervals, and compare horned, polled, and `PIS` animals for:

- depth shifts across the interval
- clusters of soft-clipped reads
- discordant paired-end spacing or orientation

#### 17.4.2 Production Version

Create the region, results, and validation directories first. This keeps structural follow-up artifacts separate from GWAS outputs.

```bash
mkdir -p regions stats/sv_followup results/sv_followup logs/pipeline igv
: > logs/pipeline/sv_followup_validation.txt
```

Write the candidate-region BED file explicitly. This fixes the intervals being reviewed so that every sample is inspected against the same coordinates.

```bash
printf "chr1\t129424780\t129434939\tdeletion_candidate\nchr1\t150334285\t150818098\tduplication_candidate\n" \
  > regions/horn_sv_candidates.bed
```

Extract depth across the candidate regions for all final BAMs. This produces the quantitative backbone for the visual SV follow-up.

```bash
samtools depth -aa -b regions/horn_sv_candidates.bed alignments/*.dedup.bam \
  > stats/sv_followup/horn_sv.depth.tsv
```

Record the exact candidate intervals reviewed. This makes the structural inspection reproducible and easier to compare with the GWAS signal.

```bash
echo "[candidate_regions]" | tee -a logs/pipeline/sv_followup_validation.txt
cat regions/horn_sv_candidates.bed | tee -a logs/pipeline/sv_followup_validation.txt
echo | tee -a logs/pipeline/sv_followup_validation.txt
```

Count the depth-summary rows. This confirms that the interval-depth extraction produced real output.

```bash
echo "[depth_rows]" | tee -a logs/pipeline/sv_followup_validation.txt
wc -l stats/sv_followup/horn_sv.depth.tsv | tee -a logs/pipeline/sv_followup_validation.txt
echo | tee -a logs/pipeline/sv_followup_validation.txt
```

Count the BAMs entering the structural follow-up. This provides the sample-count context for interpreting the depth matrix.

```bash
echo "[bam_count]" | tee -a logs/pipeline/sv_followup_validation.txt
find alignments -maxdepth 1 -name "*.dedup.bam" | wc -l | tee -a logs/pipeline/sv_followup_validation.txt
echo | tee -a logs/pipeline/sv_followup_validation.txt
```

Suggested `IGV` view settings for manual review:

- show soft-clipped bases
- view paired reads as pairs
- color alignments by insert size or pair orientation
- compare at least two animals per phenotype class when possible

!!! note

    The key output of this step is not a single screenshot. It is a reproducible claim that the same interval was inspected across a defined set of samples with a documented reference assembly and candidate-region file.

### 17.5 QC checks

| Metric | Expected Range | Concern Threshold | Interpretation |
|--------|----------------|------------------|----------------|
| Candidate region file | exactly 2 expected intervals | wrong coordinates or wrong chromosome | The follow-up is no longer tied to the GWAS signal. |
| Depth summary rows | nonzero and proportional to interval size times BAM count | zero or implausibly tiny output | Depth extraction failed or the inputs were incomplete. |
| Group-consistent depth shift | repeated directional pattern across multiple animals in a phenotype class | visible change in only one sample | Suggests sample-specific noise rather than a trait-linked event. |
| Breakpoint-style reads | clustered soft clips or discordant pairs near similar positions across related samples | isolated single-read artifacts | Weak evidence for structural variation. |
| Concordance with GWAS interval | strongest read-level irregularities overlap the associated region | patterns appear far away from the GWAS signal | The structural follow-up may be disconnected from the actual association result. |

How to compute and interpret these criteria:

- confirm that `regions/horn_sv_candidates.bed` contains the intended intervals only
- ensure `stats/sv_followup/horn_sv.depth.tsv` is nonempty and spans both regions
- summarize depth by sample and phenotype group, not just by single positions
- interpret soft-clipped and discordant read patterns only when they recur across multiple animals

!!! warning

    Low-coverage WGS can make structural evidence subtle. A weak or absent signal in one sample does not disprove an SV, but a claim based on one noisy sample should not be treated as convincing.

### 17.6 Decision rules

Decision logic:

- Condition A -> proceed  
  Proceed if the depth extraction worked, the inspected intervals match the GWAS region, and the read-level evidence shows phenotype-consistent patterns across more than one animal.
- Condition B -> investigate  
  Investigate if the depth signal is weak, the browser evidence is inconsistent across samples, or the pattern depends entirely on one borderline sample.
- Condition C -> stop  
  Stop short of making a mechanistic claim if the region inspected is not the associated region, if the BAM/reference combination is inconsistent, or if no reproducible group-level pattern can be defended.

!!! danger "Stop Condition"

    Do not describe a structural mechanism as supported if the evidence comes from a mismatched reference assembly, a misidentified sample set, or a single isolated visualization artifact.

### 17.7 Common failure modes

!!! failure "No structural pattern is visible in IGV"

    **Symptom:** the interval looks ordinary across all displayed animals.  
    **Likely cause:** pilot sample size is too small, coverage is too low, or the wrong animals were loaded.  
    **Diagnosis:** verify phenotype labels, confirm the candidate coordinates, and compare depth across a larger or more appropriate subset.  
    **Fix:** expand to the full curated cohort or add the extension cohort before concluding that no SV-related signal exists.

!!! failure "Apparent breakpoint evidence occurs in only one sample"

    **Symptom:** one BAM shows striking soft clips or discordant pairs, but the rest do not.  
    **Likely cause:** sample-specific mapping artifact, local low complexity, or poor library quality.  
    **Diagnosis:** inspect nearby regions, compare mapping quality, and ask whether the same feature recurs in animals of the same phenotype.  
    **Fix:** do not treat the event as trait-linked unless it reproduces across multiple relevant animals.

!!! failure "Depth differences look dramatic but are driven by coverage imbalance"

    **Symptom:** one phenotype group appears to have lower or higher depth everywhere, not only in the candidate interval.  
    **Likely cause:** global coverage differences between samples rather than a localized deletion or duplication.  
    **Diagnosis:** compare the candidate interval against nearby flanking regions or chromosome-wide depth summaries.  
    **Fix:** normalize depth before interpretation and emphasize localized shifts rather than absolute per-sample coverage.

!!! failure "Structural interpretation is made directly from the top SNP"

    **Symptom:** the tutorial narrative treats the lead SNP as if it proves the deletion or duplication.  
    **Likely cause:** confusion between tagging association and causal mechanism.  
    **Diagnosis:** check whether the claimed mechanism is supported by BAM-level evidence in the interval rather than only by SNP ranking.  
    **Fix:** rewrite the interpretation so the GWAS localizes the region and the BAM review provides separate mechanistic support.

### 17.8 What this step is really doing

SNP GWAS and structural follow-up answer different questions. The GWAS asks whether allele frequencies near a locus covary with phenotype more than expected under background relatedness. Structural follow-up asks whether the aligned reads themselves show signatures of a larger genomic rearrangement.

This distinction matters because linkage disequilibrium allows ordinary SNPs to tag nearby structural events. A strong association peak can therefore be real even when the top SNP is not causal. Deletions tend to reduce local depth and may create breakpoint-adjacent soft clips or abnormal pair spacing. Duplications can increase local depth and generate anomalous mapping patterns, but repetitive sequence can also mimic these signals. The goal here is not to overclaim, but to teach why mechanism requires read-level evidence in addition to SNP statistics.

!!! note

    The conceptual shift in this step is from locus localization to mechanism evaluation. That shift is one of the most important scientific lessons in the whole tutorial.

### 17.9 What carries forward

This step completes the analytical portion of the tutorial. The remaining section collects the main literature, dataset, and software sources used throughout the workflow.

Information passed forward:

- the candidate intervals worth prioritizing
- notes on whether depth and breakpoint-style evidence were consistent across phenotype groups
- a clearer understanding of whether the pilot GWAS likely tagged a structural mechanism

!!! note

    If you expand this tutorial later, start with a larger cohort rerun and stricter filtering, then add formal structural-variant calling once the region-level signal is stable.

### 17.10 Reproducibility notes

This step depends on:

- `samtools >=1.18`
- a genome browser such as `IGV`
- the same goat reference assembly used throughout the tutorial, `ARS1` / `GCA_001704415.1`
- the deduplicated BAMs and indexes from [Step 10](#10-align-to-the-goat-reference)

Assumptions:

- the chromosome `1` coordinates are interpreted on the same reference assembly used for alignment
- the BAMs loaded for visual review correspond to correctly labeled horned, polled, and optional `PIS` animals
- the pilot and extension cohorts were not mixed in a way that confounds phenotype interpretation

Known risks:

- low coverage weakens both depth and breakpoint-style evidence
- repetitive sequence can create misleading alignment artifacts
- manual IGV review is informative but not a substitute for formal SV calling
- screenshots without saved region files, sample lists, and notes are hard to reproduce

!!! warning

    Reproducibility of this step depends on preserving the candidate-region BED file, the exact sample list reviewed, the reference assembly, and any saved `IGV` session or screenshots. If those change later, the structural interpretation should be treated as a different analysis state.

---

**============================== STEP 18 ==============================**

## 18. Sources

Main dataset and paper:

- Guo et al., 2021, BMC Genomics: <https://pmc.ncbi.nlm.nih.gov/articles/PMC8555091/>
- BioProject `PRJNA734084`: <https://www.ncbi.nlm.nih.gov/bioproject/PRJNA734084>
- BioProject `PRJNA548681`: <https://www.ncbi.nlm.nih.gov/sra/?term=PRJNA548681>

Scale-up dataset if you want a harder second project later:

- 2024 goat horn-status study with `106` WGS samples, `PRJNA1077730`: <https://pmc.ncbi.nlm.nih.gov/articles/PMC11218382/>

Official tool documentation:

- SRA Toolkit: <https://github.com/ncbi/sra-tools/wiki>
- BWA: <https://github.com/lh3/bwa>
- SAMtools: <https://www.htslib.org/doc/samtools.html>
- BCFtools: <https://samtools.github.io/bcftools/bcftools.html>
- VCFtools: <https://vcftools.github.io/man_latest.html>
- PLINK 1.9: <https://www.cog-genomics.org/plink/1.9/>
- GEMMA: <https://github.com/genetics-statistics/GEMMA>
- FastQC: <https://www.bioinformatics.babraham.ac.uk/projects/fastqc/>
- MultiQC: <https://multiqc.info/>
