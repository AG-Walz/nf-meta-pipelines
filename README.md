# nf-meta-pipelines

Chains of nf-core pipelines, each one wired end to end and driven by a single YAML file.
There is no pipeline code here. The nf-core pipelines do the work.

## Pick a folder

| folder | you have | you get |
|---|---|---|
| **[WES-paired-tumour-normal](WES-paired-tumour-normal/)** | tumour and matched normal WES, plus immunopeptidome MS | somatic variants, mutated protein FASTA, identified peptides, MHC binding predictions |
| **[WES-tumour-only](WES-tumour-only/)** | tumour WES only, plus immunopeptidome MS | the same outputs, with inherited variants mixed into the somatic calls |

**Use the paired folder whenever a matched normal exists.** Without a normal, nothing separates a
somatic mutation from a variant the patient inherited. On one exome pair measured in this lab,
Mutect2 tumour-only passed 1,330 calls where the same tumour against its own normal passed 734.
Roughly half of a tumour-only call set is germline. Those become self peptides, not neoepitopes.

## The chain

Both folders run the same four pipelines in the same order.

```
   FASTQ                MS raw files
     |                       |
     v                       |
  1. sarek                   |
     |  VCF                  |
     v                       |
  2. epitopeprediction       |
     |  protein FASTA        |
     +-----------> 3. mhcquant
                       |  identified peptides
                       v
                   4. epitopeprediction
                       |  binding predictions
                       v
                    results/
```

| stage | pipeline | in | out |
|---|---|---|---|
| 1 | [sarek](https://github.com/nf-core/sarek) | FASTQ | VCF |
| 2 | [epitopeprediction](https://github.com/nf-core/epitopeprediction) | VCF | mutated protein FASTA |
| 3 | [mhcquant](https://github.com/nf-core/mhcquant) | MS raw files + FASTA | identified peptides |
| 4 | [epitopeprediction](https://github.com/nf-core/epitopeprediction) | identified peptides | MHC binding predictions |

**No step converts FASTQ to FASTA.** Stage 2 builds the protein sequences from the variant calls,
not from reads. It uses bcftools, Ensembl VEP and pVACtools `generate_protein_fasta`. A separate
FASTQ-to-FASTA tool is therefore not needed anywhere in this chain.

## How a folder works

Each folder holds one `pipeline.yaml` and one `run.sh`.

- `pipeline.yaml` holds every setting for all four stages. This is the only file you edit.
- `run.sh` reads it, writes the samplesheet each stage needs, and runs the stage.

You write three input files per folder, under `assets/`:

| file | one row per | what it says |
|---|---|---|
| `samplesheet.csv` | FASTQ pair per lane | which reads belong to which patient |
| `patients.csv` | patient | the patient's HLA typing |
| `ms_runs.tsv` | MS run | which raw file belongs to which patient |

`run.sh` builds every other samplesheet from the output of the stage before it.

```bash
cd WES-paired-tumour-normal
./run.sh                 # all four stages
./run.sh sarek           # one stage
./run.sh --list          # the stage names
```

Every stage uses `-resume`. Stop a run and start it again, and it carries on.

## shared/

| file | what |
|---|---|
| [`nextflow.config`](shared/nextflow.config) | resource limits. **Lower `executor { cpus; memory }` to match your machine.** It ships sized for a 28-core, 500 GB box |
| [`build_bed.sh`](shared/build_bed.sh) | builds the target BED from your capture kit files. Run it once per kit |
| [`reference.md`](shared/reference.md) | the deep reference: every sarek flag, what each output is, and what bites |
| `pipeline.py`, `make_samplesheets.py` | what `run.sh` uses. You do not call these yourself |

## Requirements

Docker, Java 17+, Python 3 with PyYAML, `curl`, `bedtools`, `bcftools`, and
**Nextflow 25.10.x — not 26.x**, which aborts on a valid paired samplesheet.
`get.nextflow.io` installs 26.x by default, so pin it:

```bash
mamba create -y -p ~/envs/nfmeta -c conda-forge -c bioconda \
  nextflow=25.10.4 openjdk=17 bedtools bcftools pyyaml
export PATH=~/envs/nfmeta/bin:$PATH
```

sarek downloads the reference genome itself on the first run. You need **~60 GB free on
`/var/lib/containerd`** — docker puts image layers there whatever its `data-root` says — and a few
hundred GB where you launch.

Stage 2 needs two more references: an Ensembl GRCh38 FASTA and a VEP cache. Stage 3 needs a
reviewed human proteome. Each folder's README lists them.

## Pipeline versions

| pipeline | pinned here | current upstream |
|---|---|---|
| sarek | 3.9.0 | 3.12.0 |
| epitopeprediction | 3.2.0 | 3.2.0 |
| mhcquant | 3.3.0 | 3.3.0 |

sarek stays at 3.9.0 because that is the version these folders are validated against. 3.12.0 sorts
`--intervals` into reference order itself and fails early on a bad BED. It also changes caller
defaults. Do not bump it in the middle of a cohort. Calls made by two versions are not comparable.

To bump it, change `sarek._version` in a folder's `pipeline.yaml`.
