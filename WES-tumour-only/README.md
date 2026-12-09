# WES tumour-only

Tumour exomes with no matched normal, plus immunopeptidome MS, in. Neoepitope candidates out.

Four nf-core pipelines run in order. You edit one file, `pipeline.yaml`, and run `./run.sh`.

| stage | pipeline | in | out |
|---|---|---|---|
| 1 | sarek | tumour FASTQ | tumour-only VCF per patient |
| 2 | epitopeprediction | that VCF | mutated protein FASTA |
| 3 | mhcquant | MS raw files + FASTA | identified peptides |
| 4 | epitopeprediction | identified peptides | MHC binding predictions |

Stage 2 builds the protein sequences from the variant calls, not from reads. No FASTQ-to-FASTA
step is needed.

## Read this first

**Without a matched normal, nothing separates a somatic mutation from a variant the patient
inherited.** Mutect2 in tumour-only mode uses a panel of normals and a population frequency
resource to remove common inherited variants. Both are population-level. Neither knows what this
patient inherited.

On one exome pair measured in this lab, Mutect2 tumour-only passed 1,330 calls on the tumour.
The same tumour against its own normal passed 734. **Roughly half of a tumour-only call set is
germline.** Those variants become self peptides, not neoepitopes.

Two consequences follow.

1. Treat every output as a candidate to confirm, never as a called neoepitope.
2. Use [`../WES-paired-tumour-normal`](../WES-paired-tumour-normal/) whenever a normal exists.

This folder also loses the germline context. The paired folder gives epitopeprediction a germline
VCF, which puts each peptide on the patient's own sequence. Here each peptide sits on the
reference sequence. A peptide that carries an inherited variant outside the mutation site will
have the reference residue there, and it will not match the measured spectrum.

One partial defence is set by default: `epitopeprediction_fasta.proteome_reference` drops any
variant peptide that also occurs in the normal human proteome. It catches common inherited
variants. It does not catch the ones private to this patient.

## Before you start

You need all of these. Put them anywhere; you give the paths in `pipeline.yaml`.

| reference | where | used by |
|---|---|---|
| capture kit BED files | your kit vendor | step 1 below |
| `Homo_sapiens_assembly38.fasta.fai` | [Broad](https://storage.googleapis.com/gcp-public-data--broad-references/hg38/v0/Homo_sapiens_assembly38.fasta.fai) | step 1 below |
| Ensembl GRCh38 primary assembly FASTA, with `.fai` | [Ensembl](https://ftp.ensembl.org/pub/release-116/fasta/homo_sapiens/dna/) | stage 2 |
| VEP cache, release 116 | see `vep_cache` in `pipeline.yaml` | stage 2 |
| reviewed human proteome FASTA | [UniProt UP000005640](https://www.uniprot.org/proteomes/UP000005640) | stages 2 and 3 |

The genome sarek calls against and the genome VEP annotates against must both be GRCh38.
Build and contig names then match, and stage 2 can read stage 1's output.

## Run it

Launch from this directory.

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

The files are already in `assets/`. Edit them in place.

**`assets/samplesheet.csv`** — one row per FASTQ pair per lane. Paths must be absolute.

```csv
patient,sex,status,sample,lane,fastq_1,fastq_2
P1,NA,1,P1_tumour,L001,/abs/path/P1_tumour.1.fastq.gz,/abs/path/P1_tumour.2.fastq.gz
P2,NA,1,P2_tumour,L001,/abs/path/P2_tumour.1.fastq.gz,/abs/path/P2_tumour.2.fastq.gz
```

Every row must have `status` 1. **Add a `status` 0 row and this pipeline refuses to run**, because
the paired folder handles that case properly. One patient per tumour.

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

Open [`pipeline.yaml`](pipeline.yaml). Replace every `CHANGE_ME`. There are five:

| key | what |
|---|---|
| `run.reference_proteome` | the UniProt FASTA |
| `sarek.intervals` | the `OUTPUT` of step 1 |
| `epitopeprediction_fasta.ref_fasta` | the Ensembl GRCh38 FASTA |
| `epitopeprediction_fasta.vep_cache` | the VEP cache |
| `epitopeprediction_fasta.proteome_reference` | the UniProt FASTA again, as the self-peptide filter |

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

`--preview` checks that sarek's paths exist. It does not check the BED's contig order.
Nothing does.

Run one stage at a time while you set things up:

```bash
./run.sh sarek
```

## What you get

Under `results/`:

| path | what |
|---|---|
| `sarek/variant_calling/mutect2/<T>/*.mutect2.filtered.vcf.gz` | the tumour-only VCF. **About half germline** |
| `sarek/vcf_check.tsv` | columns, records and PASS calls per VCF |
| `epitopeprediction_fasta/variant_fasta/<patient>.annotated.fasta` | mutated protein sequences |
| `epitopeprediction_fasta/predictions/<patient>.tsv` | predicted binding, before any MS evidence |
| `mhcquant/search_db/<patient>_search_db.fasta` | the search database that patient's spectra were searched against |
| `mhcquant/*.tsv` | identified peptides, FDR filtered |
| `epitopeprediction_binding/predictions/<patient>.tsv` | **binding predictions for the peptides the MS actually measured** |
| `*/params/` | the exact parameters each stage ran with |

The last row is the result. It lists peptides that were both measured on the patient's HLA and
predicted to bind. The MS evidence is real. Whether a given peptide is tumour-specific is not
established by this folder.

## Read the run

`results/sarek/vcf_check.tsv` is the first thing to open. The tumour-only VCF has **one genotype
column** and a filename with no `_vs_`. That is correct here. In the paired folder it would mean a
missing normal.

A tumour-only exome landing near 1,300 PASS calls is the expected order of magnitude. Tens of
thousands means the panel of normals did not apply; check that `--genome GATK.GRCh38` resolved.

## Things that bite

- **About half of stage 1 is germline.** This is the whole caveat of the folder. Nothing
  downstream removes it.
- **The search database must hold the canonical proteome.** `run.sh` concatenates it with each
  patient's variant FASTA. Search against the variant FASTA alone and every self peptide goes
  unassigned, which makes the FDR meaningless.
- **Stage 4 reads the peptide column named by `peptide_col_name`.** If mhcquant names it something
  other than `sequence`, `run.sh` stops and prints the header it found. Set the key to match.
- **Strelka and HaplotypeCaller are not in `tools`.** sarek has no tumour-only Strelka. Its
  germline model and HaplotypeCaller would call the tumour as if it were a normal.

Everything else: **[`../shared/reference.md`](../shared/reference.md)**. It was written for the
paired pipeline. The target BED, `nextflow.config` and "What bites" sections apply here unchanged.
