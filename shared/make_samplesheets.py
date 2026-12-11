#!/usr/bin/env python3
"""Build the samplesheet one stage needs from the stage before it.

Stage 1 reads a samplesheet you wrote. Stages 2, 3 and 4 read a samplesheet
built here, because each one points at files the stage before it produced.

Subcommands:
    variants   sarek VCFs        -> epitopeprediction samplesheet (stage 2)
    database   stage 2 FASTAs    -> per-patient MS search databases
    mhcquant   your MS run list  -> mhcquant samplesheet (stage 3)
    peptides   mhcquant peptides -> epitopeprediction samplesheet (stage 4)

Every subcommand stops with a named reason rather than writing a sheet that
would fail later or, worse, run on the wrong file.
"""

import argparse
import csv
import glob
import os
import subprocess
import sys


def die(message):
    sys.exit(f"make_samplesheets.py: {message}")


def read_csv(path, what):
    if not os.path.exists(path):
        die(f"{what} not found: {path}")
    with open(path, newline="") as handle:
        rows = [r for r in csv.DictReader(handle) if any((v or "").strip() for v in r.values())]
    if not rows:
        die(f"{what} has no data rows: {path}")
    return rows


def read_tsv(path, what):
    if not os.path.exists(path):
        die(f"{what} not found: {path}")
    with open(path, newline="") as handle:
        rows = [r for r in csv.DictReader(handle, delimiter="\t")
                if any((v or "").strip() for v in r.values())]
    if not rows:
        die(f"{what} has no data rows: {path}")
    return rows


def one_file(pattern, what):
    """Resolve a glob to exactly one existing file, or explain why not."""
    hits = sorted(glob.glob(pattern))
    if not hits:
        die(f"no {what} at: {pattern}\n"
            f"             The stage before this one did not produce it. "
            f"Check its nextflow log.")
    if len(hits) > 1:
        listing = "\n               ".join(hits)
        die(f"more than one {what} matches: {pattern}\n"
            f"             Found:\n               {listing}\n"
            f"             Remove the ones you do not want and run again.")
    return hits[0]


def sarek_roles(samplesheet):
    """Map each patient to its tumour and normal sample ids."""
    roles = {}
    for row in read_csv(samplesheet, "sarek samplesheet"):
        patient = (row.get("patient") or "").strip()
        sample = (row.get("sample") or "").strip()
        status = (row.get("status") or "").strip()
        if not patient or not sample:
            continue
        entry = roles.setdefault(patient, {"tumour": set(), "normal": set()})
        if status == "1":
            entry["tumour"].add(sample)
        elif status == "0":
            entry["normal"].add(sample)
        else:
            die(f"patient {patient}, sample {sample}: status is '{status}'. "
                f"It must be exactly 1 (tumour) or 0 (normal).")
    return roles


def allele_rows(patient_row):
    """Return the (mhc_class, alleles) pairs a patient row asks for."""
    out = []
    for column, mhc_class in (("alleles_class_i", "I"), ("alleles_class_ii", "II")):
        value = (patient_row.get(column) or "").strip()
        if value:
            out.append((mhc_class, value))
    if not out:
        die(f"patient {patient_row.get('patient')}: no alleles. Fill "
            f"alleles_class_i, alleles_class_ii, or both, in patients.csv.")
    return out


# --------------------------------------------------------------------------
# Stage 2 — epitopeprediction samplesheet from sarek's VCFs
# --------------------------------------------------------------------------
def cmd_variants(args):
    patients = read_csv(args.patients, "patients.csv")
    roles = sarek_roles(args.sarek_samplesheet)
    paired = args.mode == "paired"

    rows = []
    for patient_row in patients:
        patient = (patient_row.get("patient") or "").strip()
        if not patient:
            continue
        if patient not in roles:
            die(f"patient {patient} is in patients.csv but not in "
                f"{args.sarek_samplesheet}. The two must agree.")

        tumours = sorted(roles[patient]["tumour"])
        normals = sorted(roles[patient]["normal"])
        if len(tumours) != 1:
            die(f"patient {patient}: expected exactly one tumour sample, "
                f"found {len(tumours)}: {tumours or 'none'}")

        tumour = tumours[0]
        germline_vcf = ""

        if paired:
            if len(normals) != 1:
                die(f"patient {patient}: expected exactly one normal sample, "
                    f"found {len(normals)}: {normals or 'none'}\n"
                    f"             A patient with no normal runs tumour-only and "
                    f"finishes without error, handing you inherited variants "
                    f"called as somatic. Use the WES-tumour-only folder for those.")
            normal = normals[0]
            somatic = one_file(
                os.path.join(args.outdir, "variant_calling", "mutect2",
                             f"{tumour}_vs_{normal}", "*.mutect2.filtered.vcf.gz"),
                f"somatic VCF for patient {patient}")
            germline_vcf = one_file(
                os.path.join(args.outdir, "vs_reference", "variant_calling",
                             "haplotypecaller", normal,
                             "*.haplotypecaller.filtered.vcf.gz"),
                f"germline VCF for patient {patient}")
        else:
            if normals:
                die(f"patient {patient} has a normal sample ({normals[0]}) in "
                    f"{args.sarek_samplesheet}.\n"
                    f"             Use the WES-paired-tumour-normal folder: it "
                    f"separates somatic from inherited variants, and this one "
                    f"cannot.")
            somatic = one_file(
                os.path.join(args.outdir, "variant_calling", "mutect2",
                             tumour, "*.mutect2.filtered.vcf.gz"),
                f"tumour-only VCF for patient {patient}")

        tumor_sample = vcf_tumour_column(somatic, patient, tumour)
        for mhc_class, alleles in allele_rows(patient_row):
            row = {"sample": patient, "alleles": alleles,
                   "mhc_class": mhc_class, "filename": os.path.abspath(somatic),
                   "tumor_sample": tumor_sample}
            if paired:
                row["germline_vcf"] = os.path.abspath(germline_vcf)
            rows.append(row)

    fields = ["sample", "alleles", "mhc_class", "filename", "tumor_sample"]
    if paired:
        fields.append("germline_vcf")
    write_csv(args.out, fields, rows)
    print(f"wrote {args.out}: {len(rows)} rows, {len(patients)} patients")


def vcf_tumour_column(vcf, patient, tumour):
    """Read the VCF's genotype columns and pick the tumour one.

    sarek names the file from the bare sample ids but names the genotype
    columns `<patient>_<sample>`. epitopeprediction wants the column name.
    """
    try:
        output = subprocess.run(["bcftools", "query", "-l", vcf],
                                capture_output=True, text=True, check=True).stdout
    except FileNotFoundError:
        die("bcftools is not on PATH. It is needed to read the VCF's genotype "
            "columns. Install it, then run again.")
    except subprocess.CalledProcessError as error:
        die(f"bcftools could not read {vcf}: {error.stderr.strip()}")

    columns = [c for c in output.split() if c]
    if not columns:
        die(f"{vcf} has no genotype columns.")

    expected = f"{patient}_{tumour}"
    if expected in columns:
        return expected
    if tumour in columns:
        return tumour
    die(f"{vcf}: cannot tell which genotype column is the tumour.\n"
        f"             Columns: {', '.join(columns)}\n"
        f"             Expected '{expected}' or '{tumour}'.")


# --------------------------------------------------------------------------
# Stage 3 — per-patient search database, then the mhcquant samplesheet
# --------------------------------------------------------------------------
def cmd_database(args):
    """Concatenate the reference proteome with each patient's variant FASTA.

    The variant FASTA holds mutation windows only. Searching MS spectra against
    it alone leaves every self peptide unassigned and makes the FDR meaningless.
    """
    if not os.path.exists(args.reference_proteome):
        die(f"reference proteome not found: {args.reference_proteome}\n"
            f"             Set run.reference_proteome in pipeline.yaml. Download "
            f"a reviewed human proteome from https://www.uniprot.org/proteomes/UP000005640")

    os.makedirs(args.out_dir, exist_ok=True)
    patients = read_csv(args.patients, "patients.csv")
    written = []

    for patient_row in patients:
        patient = (patient_row.get("patient") or "").strip()
        if not patient:
            continue
        variant_fasta = one_file(
            os.path.join(args.fasta_dir, "variant_fasta", f"{patient}*.fasta"),
            f"variant FASTA for patient {patient}")

        # mhcquant validates --fasta against a `.fasta` suffix, so use it here too.
        combined = os.path.join(args.out_dir, f"{patient}_search_db.fasta")
        with open(combined, "w") as out:
            for source in (args.reference_proteome, variant_fasta):
                with open(source) as handle:
                    for line in handle:
                        out.write(line)
                    if not line.endswith("\n"):
                        out.write("\n")
        written.append((patient, combined))
        print(f"  {patient}: {args.reference_proteome} + {variant_fasta} -> {combined}")

    if not written:
        die("no patients found in patients.csv")
    print(f"wrote {len(written)} search databases under {args.out_dir}")


def cmd_mhcquant(args):
    runs = read_tsv(args.ms_runs, "ms_runs.tsv")
    required = ["ID", "Sample", "Condition", "ReplicateFileName"]
    missing = [c for c in required if c not in runs[0]]
    if missing:
        die(f"{args.ms_runs} is missing column(s): {', '.join(missing)}\n"
            f"             Header must be: {chr(9).join(required)}")

    rows = []
    for run in runs:
        sample = (run["Sample"] or "").strip()
        spectra = (run["ReplicateFileName"] or "").strip()
        if not os.path.exists(spectra):
            die(f"MS file not found: {spectra}\n"
                f"             Paths in {args.ms_runs} must be absolute and must "
                f"exist on this machine.")
        database = os.path.join(args.db_dir, f"{sample}_search_db.fasta")
        if not os.path.exists(database):
            die(f"no search database for Sample '{sample}': {database}\n"
                f"             `Sample` in {args.ms_runs} must match `patient` in "
                f"patients.csv.")
        rows.append({"ID": (run["ID"] or "").strip(),
                     "Sample": sample,
                     "Condition": (run["Condition"] or "").strip(),
                     "ReplicateFileName": os.path.abspath(spectra),
                     "Fasta": os.path.abspath(database)})

    write_tsv(args.out, ["ID", "Sample", "Condition", "ReplicateFileName", "Fasta"], rows)
    print(f"wrote {args.out}: {len(rows)} MS runs")


# --------------------------------------------------------------------------
# Stage 4 — epitopeprediction samplesheet from mhcquant's peptide table
# --------------------------------------------------------------------------
def cmd_peptides(args):
    patients = read_csv(args.patients, "patients.csv")

    candidates = [p for p in sorted(glob.glob(os.path.join(args.mhcquant_dir, "*.tsv")))
                  if "intermediate_results" not in p]
    if not candidates:
        die(f"no peptide table (*.tsv) directly under {args.mhcquant_dir}\n"
            f"             mhcquant writes its FDR-filtered peptides there. "
            f"Check that stage 3 finished.")

    rows = []
    for patient_row in patients:
        patient = (patient_row.get("patient") or "").strip()
        if not patient:
            continue
        matches = [p for p in candidates if os.path.basename(p).startswith(patient)]
        if not matches:
            die(f"no peptide table for patient {patient} under {args.mhcquant_dir}\n"
                f"             Tables found: "
                f"{', '.join(os.path.basename(c) for c in candidates)}")
        if len(matches) > 1:
            die(f"more than one peptide table for patient {patient}: "
                f"{', '.join(os.path.basename(m) for m in matches)}")

        table = matches[0]
        check_peptide_column(table, args.peptide_col_name)
        for mhc_class, alleles in allele_rows(patient_row):
            rows.append({"sample": patient, "alleles": alleles,
                         "mhc_class": mhc_class,
                         "filename": os.path.abspath(table)})

    write_csv(args.out, ["sample", "alleles", "mhc_class", "filename"], rows)
    print(f"wrote {args.out}: {len(rows)} rows")


def check_peptide_column(table, column):
    with open(table, newline="") as handle:
        header = handle.readline().rstrip("\n").split("\t")
    if column not in header:
        die(f"{table} has no column '{column}'.\n"
            f"             epitopeprediction reads the peptide sequence from the "
            f"column named by peptide_col_name.\n"
            f"             Columns in this table: {', '.join(header)}\n"
            f"             Set epitopeprediction_binding.peptide_col_name in "
            f"pipeline.yaml to the right one.")


# --------------------------------------------------------------------------
def write_csv(path, fields, rows):
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    with open(path, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def write_tsv(path, fields, rows):
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    with open(path, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest="command", required=True)

    p = sub.add_parser("variants", help="sarek VCFs -> epitopeprediction samplesheet")
    p.add_argument("--mode", choices=["paired", "tumour-only"], required=True)
    p.add_argument("--patients", required=True)
    p.add_argument("--sarek-samplesheet", required=True)
    p.add_argument("--outdir", required=True, help="sarek's output directory")
    p.add_argument("--out", required=True)
    p.set_defaults(func=cmd_variants)

    p = sub.add_parser("database", help="reference proteome + variant FASTA per patient")
    p.add_argument("--patients", required=True)
    p.add_argument("--fasta-dir", required=True, help="stage 2 output directory")
    p.add_argument("--reference-proteome", required=True)
    p.add_argument("--out-dir", required=True)
    p.set_defaults(func=cmd_database)

    p = sub.add_parser("mhcquant", help="MS run list -> mhcquant samplesheet")
    p.add_argument("--ms-runs", required=True)
    p.add_argument("--db-dir", required=True)
    p.add_argument("--out", required=True)
    p.set_defaults(func=cmd_mhcquant)

    p = sub.add_parser("peptides", help="mhcquant peptides -> epitopeprediction samplesheet")
    p.add_argument("--patients", required=True)
    p.add_argument("--mhcquant-dir", required=True)
    p.add_argument("--peptide-col-name", default="sequence")
    p.add_argument("--out", required=True)
    p.set_defaults(func=cmd_peptides)

    args = parser.parse_args()
    args.func(args)


if __name__ == "__main__":
    main()
