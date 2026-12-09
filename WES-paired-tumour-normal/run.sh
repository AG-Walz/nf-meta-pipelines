#!/usr/bin/env bash
# Run the WES paired tumour/normal chain. Edit pipeline.yaml first, not this file.
#
#   ./run.sh                          run all four stages in order
#   ./run.sh sarek                    run one stage
#   ./run.sh mhcquant epitopeprediction_binding
#   ./run.sh --preview                check sarek's paths without running
#   ./run.sh --list                   print the stage names
#
# Every stage uses -resume. Stop a run and start it again, and it carries on.
# Launch it from this directory. sarek writes relative CRAM paths, so the
# second sarek run only resolves them from where the first one started.

set -euo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
SHARED=$(cd "${HERE}/../shared" && pwd)
CONFIG=${HERE}/pipeline.yaml
STAGES=(sarek epitopeprediction_fasta mhcquant epitopeprediction_binding)

cd "${HERE}"

params()  { python3 "${SHARED}/pipeline.py" params "${CONFIG}" "$1" "$2"; }
get()     { python3 "${SHARED}/pipeline.py" get    "${CONFIG}" "$1" "${2-}"; }
sheets()  { python3 "${SHARED}/make_samplesheets.py" "$@"; }
step()    { printf '\n=== %s ===\n' "$1"; }

# The JVM prefers IPv4. On an IPv6-only host sarek's https config include fails
# and the run dies before it reads a parameter.
export NXF_OPTS="-Djava.net.preferIPv6Addresses=true"

PREVIEW=()
WANTED=()
for arg in "$@"; do
    case "${arg}" in
        --preview) PREVIEW=(-preview) ;;
        --list)    printf '%s\n' "${STAGES[@]}"; exit 0 ;;
        --help|-h) sed -n '2,13p' "$0"; exit 0 ;;
        -*)        echo "run.sh: unknown option ${arg}" >&2; exit 1 ;;
        *)         WANTED+=("${arg}") ;;
    esac
done
[[ ${#WANTED[@]} -eq 0 ]] && WANTED=("${STAGES[@]}")

for stage in "${WANTED[@]}"; do
    case " ${STAGES[*]} " in
        *" ${stage} "*) ;;
        *) echo "run.sh: '${stage}' is not a stage. Try --list." >&2; exit 1 ;;
    esac
done

PROFILE=$(get run.profile docker)
WORKDIR=$(get run.workdir work)
OUTDIR=$(get run.outdir results)
PATIENTS=$(get run.patients assets/patients.csv)
PARAMS=${OUTDIR}/params
mkdir -p "${PARAMS}"

# Resource overrides only. Parameters passed with -c produce errors.
COMMON=(-profile "${PROFILE}" -c "${SHARED}/nextflow.config" -work-dir "${WORKDIR}" -resume)

wants() { [[ " ${WANTED[*]} " == *" $1 "* ]]; }


# ---------------------------------------------------------------------------
# Stage 1 — sarek. Two runs: the paired somatic call, then each sample alone
# against the reference for the germline VCF stage 2 needs.
# ---------------------------------------------------------------------------
if wants sarek; then
    step "1/4  sarek — FASTQ to VCF"
    VERSION=$(get sarek._version)
    params sarek "${PARAMS}/sarek.yaml"

    nextflow run nf-core/sarek -r "${VERSION}" "${COMMON[@]}" \
        -params-file "${PARAMS}/sarek.yaml" \
        --outdir "${OUTDIR}/sarek" "${PREVIEW[@]}"

    if [[ ${#PREVIEW[@]} -eq 0 ]]; then
        # sarek routes a sample by `status` alone, so list each sample twice under
        # two made-up patients. `<sample>_only` with status 1 reaches Mutect2 in
        # tumour-only mode. The bare id with status 0 reaches HaplotypeCaller,
        # whose filtered VCF is the germline context stage 2 uses.
        # Every normal gets the status 0 row. That row is the only required one:
        # it makes the germline VCF. The status 1 rows are the tumour-only-mode
        # diagnostic, on both tumour and normal, and they cost Mutect2 time.
        TUMOUR_ALONE=$(get run.also_call_tumour_alone false)
        SINGLE=${OUTDIR}/sarek/vs_reference/samplesheet.csv
        mkdir -p "$(dirname "${SINGLE}")"
        awk -F, -v t="${TUMOUR_ALONE}" 'NR == 1 { print; next }
            $3 == 0 { print $4 "_germline," $2 ",0," $4 "," $5 "," $6 }
            t == "true" { print $4 "_only," $2 ",1," $4 "_only," $5 "," $6 }' \
            "${OUTDIR}/sarek/csv/recalibrated.csv" > "${SINGLE}"

        # A params file of its own, rather than flags that have to beat the
        # first run's params file on the command line.
        params sarek "${PARAMS}/sarek_vs_reference.yaml" \
            "input=${SINGLE}" "step=variant_calling"

        nextflow run nf-core/sarek -r "${VERSION}" "${COMMON[@]}" \
            -params-file "${PARAMS}/sarek_vs_reference.yaml" \
            --outdir "${OUTDIR}/sarek/vs_reference"
    fi

    if [[ ${#PREVIEW[@]} -gt 0 ]]; then
        echo "-preview checked sarek's paths only."
        echo "It cannot check the samplesheet's tumour/normal roles. Nothing can."
        exit 0
    fi

    # Columns, records and PASS calls per VCF. shared/reference.md says what to expect.
    { printf 'samples\trecords\tpass\tvcf\n'
      for f in $(find "${OUTDIR}/sarek" -path '*variant_calling*' -name '*.vcf.gz' \
                      ! -name '*genome*' ! -name '*_sv*'); do
          printf '%s\t%s\t%s\t%s\n' "$(bcftools query -l "$f" | paste -sd,)" \
              "$(bcftools view -H "$f" | wc -l)" \
              "$(bcftools view -H -f PASS "$f" | wc -l)" "${f#"${OUTDIR}"/sarek/}"
      done; } | tee "${OUTDIR}/sarek/vcf_check.tsv" | column -t
fi


# ---------------------------------------------------------------------------
# Stage 2 — epitopeprediction. VCF to mutated protein FASTA.
# ---------------------------------------------------------------------------
if wants epitopeprediction_fasta; then
    step "2/4  epitopeprediction — VCF to protein FASTA"
    VERSION=$(get epitopeprediction_fasta._version)
    SHEET=${OUTDIR}/epitopeprediction_fasta/samplesheet.csv
    params epitopeprediction_fasta "${PARAMS}/epitopeprediction_fasta.yaml"

    sheets variants --mode paired \
        --patients "${PATIENTS}" \
        --sarek-samplesheet "$(get sarek.input)" \
        --outdir "${OUTDIR}/sarek" \
        --out "${SHEET}"

    nextflow run nf-core/epitopeprediction -r "${VERSION}" "${COMMON[@]}" \
        -params-file "${PARAMS}/epitopeprediction_fasta.yaml" \
        --input "${SHEET}" \
        --outdir "${OUTDIR}/epitopeprediction_fasta"
fi


# ---------------------------------------------------------------------------
# Stage 3 — mhcquant. MS raw files searched against each patient's own database.
# ---------------------------------------------------------------------------
if wants mhcquant; then
    step "3/4  mhcquant — MS spectra to identified peptides"
    VERSION=$(get mhcquant._version)
    SHEET=${OUTDIR}/mhcquant/samplesheet.tsv
    DB_DIR=${OUTDIR}/mhcquant/search_db
    params mhcquant "${PARAMS}/mhcquant.yaml"

    echo "Building one search database per patient:"
    sheets database \
        --patients "${PATIENTS}" \
        --fasta-dir "${OUTDIR}/epitopeprediction_fasta" \
        --reference-proteome "$(get run.reference_proteome)" \
        --out-dir "${DB_DIR}"

    sheets mhcquant \
        --ms-runs "$(get mhcquant._samplesheet)" \
        --db-dir "${DB_DIR}" \
        --out "${SHEET}"

    nextflow run nf-core/mhcquant -r "${VERSION}" "${COMMON[@]}" \
        -params-file "${PARAMS}/mhcquant.yaml" \
        --input "${SHEET}" \
        --outdir "${OUTDIR}/mhcquant"
fi


# ---------------------------------------------------------------------------
# Stage 4 — epitopeprediction. Binding predictions for the measured peptides.
# ---------------------------------------------------------------------------
if wants epitopeprediction_binding; then
    step "4/4  epitopeprediction — binding predictions"
    VERSION=$(get epitopeprediction_binding._version)
    SHEET=${OUTDIR}/epitopeprediction_binding/samplesheet.csv
    params epitopeprediction_binding "${PARAMS}/epitopeprediction_binding.yaml"

    sheets peptides \
        --patients "${PATIENTS}" \
        --mhcquant-dir "${OUTDIR}/mhcquant" \
        --peptide-col-name "$(get epitopeprediction_binding.peptide_col_name sequence)" \
        --out "${SHEET}"

    nextflow run nf-core/epitopeprediction -r "${VERSION}" "${COMMON[@]}" \
        -params-file "${PARAMS}/epitopeprediction_binding.yaml" \
        --input "${SHEET}" \
        --outdir "${OUTDIR}/epitopeprediction_binding"
fi

printf '\nDone. Results under %s/\n' "${OUTDIR}"
