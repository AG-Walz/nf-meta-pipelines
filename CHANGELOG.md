# Changelog

## Unreleased — repository split

Renamed from `variant-caller` to `nf-meta-pipelines`, and split into two self-contained
pipeline folders. Each folder now runs a four-stage nf-core chain, not sarek alone.

- **[`WES-paired-tumour-normal/`](WES-paired-tumour-normal/)** — the previous pipeline, extended
  from sarek to the full chain: sarek, epitopeprediction, mhcquant, epitopeprediction.
- **[`WES-tumour-only/`](WES-tumour-only/)** — new. The same chain without a matched normal.
  Its README states the limit plainly: Mutect2 tumour-only passed 1,330 calls where the paired
  call passed 734, so roughly half of its output is inherited.
- **One `pipeline.yaml` per folder** holds every setting for all four stages. It replaces the
  shell variables at the top of the old `run.sh`. Keys prefixed `_` are notes and are dropped
  before nextflow sees the block.
- **`run.sh` builds the samplesheet each stage needs** from the stage before it, and takes stage
  names as arguments. `shared/make_samplesheets.py` does the work and stops with a named reason
  rather than writing a sheet that would run on the wrong file.
- **Stage 3 concatenates the reference proteome with each patient's variant FASTA** before the MS
  search. The variant FASTA holds mutation windows only. Searching against it alone leaves every
  self peptide unassigned and makes the FDR meaningless.
- `nextflow.config`, `build_bed.sh` and `reference.md` moved to `shared/`.
- `TUMOUR_VS_REF` became `run.also_call_tumour_alone` and is now **off** by default. It was on.
  The chain never read its output; it is a diagnostic. Turn it on to reproduce the
  1,330-against-734 comparison.
- Pipelines pinned at sarek 3.9.0, epitopeprediction 3.2.0, mhcquant 3.3.0. sarek 3.12.0 is
  current and is not adopted yet: it changes caller defaults, and calls made by two versions are
  not comparable.

### Note on the chain

No step converts FASTQ to FASTA. epitopeprediction 3.x builds the protein sequences from the
variant calls with bcftools, Ensembl VEP and pVACtools `generate_protein_fasta`. A separate
FASTQ-to-FASTA tool is not needed anywhere in this chain.

## Unreleased

- `--tools mutect2,strelka,manta`: Strelka as an independent second caller, Manta only as its indel
  candidate source. `--only_paired_variant_calling true` stops sarek calling germline variants on
  the normal, which any tool with a germline mode otherwise does.
- `nextflow.config`: `STRELKA_.*` at 2 cpus / 4 GB, sized from the trace.
- `run.sh`: `TOOLS`, `TUMOUR_VS_NORMAL`, `TUMOUR_VS_REF` and `NORMAL_VS_REF` variables. The two
  `_VS_REF` switches add a second sarek run from the recalibrated CRAMs that calls each selected
  sample alone, once as tumour-only and once as germline, under `results/vs_reference/`.
- `haplotypecaller` in the default `TOOLS` and `NORMAL_VS_REF` on by default, so every run also
  yields a filtered germline VCF per normal, the context epitopeprediction needs to build mutant
  peptides on the patient's own sequence (#4, @axelwalter).
- `run.sh` writes `results/vcf_check.tsv` when it finishes: genotype columns, records and PASS
  calls per VCF. `docs/reference.md` lists the values measured on the pilot pair to read it
  against. Mutect2 tumour-only passed 682 calls on a normal against 734 paired, so that output is
  documented as germline background, not a somatic call set.
- `TUMOUR_VS_REF` on by default too, so one run of `run.sh` gives all three comparisons — paired
  somatic, tumour-alone, normal-alone/germline — without editing the switches. `OUTDIR`'s comment
  now says to name it per run; `WORKDIR` stays shared across runs so `-resume` keeps reusing its
  cache.

## 0.1.0 — 2026-09-01

First release. Tumour/normal FASTQ → one paired somatic VCF per patient, by running stock
[nf-core/sarek](https://github.com/nf-core/sarek) 3.9.0 with Mutect2: two editable shell scripts,
a resource config, and a samplesheet.

Requires Docker, Java 17+, `bedtools`, `bcftools` and Nextflow 25.10.x.
