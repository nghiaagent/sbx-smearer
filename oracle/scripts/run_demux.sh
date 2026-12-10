#!/usr/bin/env bash
# Run a Demux container on synthetic raw reads (README.md).
# Usage: scripts/run_demux.sh VERSION RAW.fastq SHEET.csv OUTDIR [extra demux args]
# VERSION is 1.1.0 or 1.2.0. ENGINE=docker (default) or apptainer. THREADS (default 4).
set -euo pipefail

version="$1"; raw="$2"; sheet="$3"; outdir="$4"; shift 4
engine="${ENGINE:-docker}"
threads="${THREADS:-4}"
image="ghcr.io/roche-axelios/xoos/demux:${version}"

abs() { (cd "$(dirname "$1")" && echo "$(pwd)/$(basename "$1")"); }
raw="$(abs "${raw}")"; sheet="$(abs "${sheet}")"
mkdir -p "${outdir}"; outdir="$(abs "${outdir}")"

case "${version}" in
    1.1.*) args=(--input /in/raw.fastq --out-dir /out --sample-sheet /in/sheet.csv) ;;
    1.2.*) args=(--reads /in/raw.fastq --output-dir /out --sample-sheet /in/sheet.csv
                 --adapter-design-name SBX-D) ;;
    *) echo "unsupported version ${version}" >&2; exit 2 ;;
esac
args+=(--threads "${threads}" --compression-type none --overwrite "$@")

case "${engine}" in
    docker)
        docker run --rm --platform linux/amd64 \
            -v "${raw}:/in/raw.fastq:ro" -v "${sheet}:/in/sheet.csv:ro" -v "${outdir}:/out" \
            "${image}" /apps/demux "${args[@]}" ;;
    apptainer)
        apptainer exec \
            --bind "${raw}:/in/raw.fastq:ro,${sheet}:/in/sheet.csv:ro,${outdir}:/out" \
            "docker://${image}" /apps/demux "${args[@]}" ;;
    *) echo "unknown ENGINE ${engine}" >&2; exit 2 ;;
esac
