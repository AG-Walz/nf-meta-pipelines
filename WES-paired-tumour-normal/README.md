# WES paired tumour/normal

Tumour and matched normal exomes, plus immunopeptidome MS, in. Neoepitope candidates out.

Four nf-core pipelines run in order. You edit one file, `pipeline.yaml`, and run `./run.sh`.

| stage | pipeline | in | out |
|---|---|---|---|
| 1 | sarek | tumour + normal FASTQ | somatic VCF per patient, germline VCF per normal |
| 2 | epitopeprediction | those VCFs | mutated protein FASTA |
| 3 | mhcquant | MS raw files + FASTA | identified peptides |
| 4 | epitopeprediction | identified peptides | MHC binding predictions |

Stage 2 builds the protein sequences from the variant calls, not from reads. No FASTQ-to-FASTA
step is needed.

## Before you start

You need all of these. Put them anywhere; you give the paths in `pipeline.yaml`.

| reference | where | used by |
|---|---|---|
| capture kit BED files | your kit vendor | step 1 below |
| `Homo_sapiens_assembly38.fasta.fai` | [Broad](https://storage.googleapis.com/gcp-public-data--broad-references/hg38/v0/Homo_sapiens_assembly38.fasta.fai) | step 1 below |
| Ensembl GRCh38 primary assembly FASTA, with `.fai` | [Ensembl](https://ftp.ensembl.org/pub/release-116/fasta/homo_sapiens/dna/) | stage 2 |
| VEP cache, release 116 | see [stage 2](#stage-2-references) below | stage 2 |
| reviewed human proteome FASTA | [UniProt UP000005640](https://www.uniprot.org/proteomes/UP000005640) | stage 3 |

The genome sarek calls against and the genome VEP annotates against must both be GRCh38.
Build and contig names then match, and stage 2 can read stage 1's output.

## Run it

Launch from this directory. sarek writes relative CRAM paths, so the second sarek run only
resolves them from where the first one started.

### 1. Build the target BED

Do this once per capture kit. Download every BED file your kit ships. Many ship two: exome plus
mito.

1. Download the reference index and your kit BED files.
2. Open [`../shared/build_bed.sh`](../shared/build_bed.sh).
3. List every kit BED in `BEDS`. Set `FAI`, `PADDING` and `OUTPUT`.
4. Run it.

```bash
mkdir -p ../references
curl -fL -o ../references/Homo_sapiens_assembly38.fasta.fai \
  https://storage.googleapis.com/gcp-public-data--broad-references/hg38/v0/Homo_sapiens_assembly38.fasta.fai
curl -fL -o ../references/kit1.bed '<your capture kit target BED>'
../shared/build_bed.sh
```

It prints a region count and a total in bases. That is the only signal it worked, because it does
not stop on errors. A whole-exome kit at 30 bp of padding lands near 200,000 regions and 45–55 Mb.
A few hundred regions means it read only part of your input.

### 2. Write the three input files

Copy nothing. The files are already in `assets/`. Edit them in place.

**`assets/samplesheet.csv`** — one row per FASTQ pair per lane. Paths must be absolute.

```csv
patient,sex,status,sample,lane,fastq_1,fastq_2
P1,NA,1,P1_tumour,L001,/abs/path/P1_tumour.1.fastq.gz,/abs/path/P1_tumour.2.fastq.gz
P1,NA,0,P1_normal,L001,/abs/path/P1_normal.1.fastq.gz,/abs/path/P1_normal.2.fastq.gz
```

`status` is 1 for tumour and 0 for normal. Every patient needs exactly one 0.
**Nothing checks that you got the roles right.** See
[`../shared/reference.md`](../shared/reference.md#the-samplesheet).

**`assets/patients.csv`** — one row per patient, with that patient's HLA typing.

```csv
patient,alleles_class_i,alleles_class_ii
P1,A*01:01;A*02:01;B*07:02;B*24:02;C*03:01;C*04:01,DRB1*01:01;DRB1*15:01
```

Separate alleles with `;`. Leave a column empty to skip that MHC class.
`patient` must match `patient` in `samplesheet.csv`.

**`assets/ms_runs.tsv`** — one row per MS run. Tab separated. Paths must be absolute.

```tsv
ID	Sample	Condition	ReplicateFileName
1	P1	class_I	/abs/path/P1_run1.raw
```

`Sample` must match `patient` in `patients.csv`. Rows that share `Sample` and `Condition` are
merged before rescoring.

### 3. Fill in pipeline.yaml

Open [`pipeline.yaml`](pipeline.yaml). Replace every `CHANGE_ME`. There are four:

| key | what |
|---|---|
| `run.reference_proteome` | the UniProt FASTA |
| `sarek.intervals` | the `OUTPUT` of step 1 |
| `epitopeprediction_fasta.ref_fasta` | the Ensembl GRCh38 FASTA |
| `epitopeprediction_fasta.vep_cache` | the VEP cache |

One optional setting is worth knowing. `run.also_call_tumour_alone` calls each tumour alone
against the reference as well, next to the paired call. The chain never reads that output. It
shows how much of a tumour-only call set is inherited, which is how the 1,330-against-734 figure
was measured. It is off by default because it adds Mutect2 time on every sample.

Then lower `executor { cpus; memory }` in [`../shared/nextflow.config`](../shared/nextflow.config)
to match your machine. It ships sized for a 28-core, 500 GB box. A smaller machine will
over-commit and die.

### 4. Run

```bash
./run.sh --preview
```

```bash
./run.sh
```

`--preview` checks that sarek's paths exist. It does not check the samplesheet's roles or the
BED's contig order. Nothing does.

Run one stage at a time while you set things up:

```bash
./run.sh sarek
```

Expect roughly 17 hours per tumour/normal pair on a 28-core machine for stage 1.

## What you get

Under `results/`:

| path | what |
|---|---|
| `sarek/variant_calling/mutect2/<T>_vs_<N>/*.mutect2.filtered.vcf.gz` | the somatic VCF |
| `sarek/vs_reference/variant_calling/haplotypecaller/<N>/*.filtered.vcf.gz` | the germline VCF |
| `sarek/vcf_check.tsv` | columns, records and PASS calls per VCF |
| `epitopeprediction_fasta/variant_fasta/<patient>.annotated.fasta` | mutated protein sequences |
| `epitopeprediction_fasta/predictions/<patient>.tsv` | predicted binding, before any MS evidence |
| `mhcquant/search_db/<patient>_search_db.fasta` | the search database that patient's spectra were searched against |
| `mhcquant/*.tsv` | identified peptides, FDR filtered |
| `epitopeprediction_binding/predictions/<patient>.tsv` | **binding predictions for the peptides the MS actually measured** |
| `*/params/` | the exact parameters each stage ran with |

The last row is the result. It lists peptides that were both measured on the patient's HLA and
predicted to bind.

## Read the run

`results/sarek/vcf_check.tsv` is the first thing to open. Read it against the values measured on
one exome pair at a 49.6 Mb target, in
[`../shared/reference.md`](../shared/reference.md#checking-a-run).

Two numbers matter most:

- The somatic VCF should have **2 genotype columns, tumour first**. One column, or a filename with
  no `_vs_`, means that patient had no `status=0` row. Tens of thousands of PASS calls means
  tumour and normal are swapped.
- The germline VCF should hold near **45,000 records at 98 % PASS**. Under 20,000 points to a
  coverage or BED problem. Over 60,000 means the BED is wider than the kit.

## Things that bite

- **A swapped tumour and normal is undetectable.** Reading the samplesheet before you launch is
  the only defence there is.
- **The search database must hold the canonical proteome.** `run.sh` concatenates it with each
  patient's variant FASTA. Search against the variant FASTA alone and every self peptide goes
  unassigned, which makes the FDR meaningless.
- **Stage 4 reads the peptide column named by `peptide_col_name`.** If mhcquant names it something
  other than `sequence`, `run.sh` stops and prints the header it found. Set the key to match.
- **The germline VCF is context, not a source of peptides.** epitopeprediction uses it to put each
  peptide on the patient's own background. Germline variants never become peptides of their own.

Everything else: **[`../shared/reference.md`](../shared/reference.md)**.
