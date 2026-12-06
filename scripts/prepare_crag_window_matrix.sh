#!/usr/bin/env bash
# Regenerate the CRAG BH01 chr22 window matrix.
#
# What this produces
# ------------------
#   validation/crag/BH01.chr22_matrix.txt.gz
#
# the per-CpG matrix FinaleMe's CpgMultiMetricsStatsV2 writes for the
# 1 Mb window of chr22 (19,000,005-20,000,005) that the CRAG BH01 depth
# control is measured on. scripts/prepare_crag_depth_control.py reads it
# and writes results/crag_bh01_depth_control.json.
#
# Where the inputs come from
# --------------------------
#   * BH01.chr22.deep.bam   the CRAG BAM (Zenodo 6914806), a healthy
#                            donor's MspI-digested chr22 library
#   * CG_motif...bedgraph.gz the ENCODE/UCSC CpG-motif bedgraph; the
#                            window bedgraph is this file restricted to
#                            the window, and nothing else
#   * hg19.2bit              the reference the tool reads the CpG's
#                            reference base from
#   * FinaleMe 0.58          the jar and its lib/ directory
#
# Three things make this slow, and all three are avoidable
# --------------------------------------------------------
# 1. The tool iterates over EVERY CpG in the bedgraph, and for each one
#    queries the BAM. Given the whole-genome bedgraph it spends most of
#    its time on the 23 million CpGs that are not on chr22 at all -- the
#    BAM has one chromosome. This script therefore hands it a bedgraph
#    that holds the window and nothing else.
# 2. The BAM is read over the network. Copying it and the 2bit to local
#    disk first removes several milliseconds of latency per query.
# 3. In the deep region the library is ~30x covered, and the tool
#    re-reads the whole 16 kb index window for every CpG it looks at, so
#    it costs ~0.8 s per CpG. The window is therefore split into chunks
#    that are run in parallel; the concatenation of the chunk matrices is
#    the matrix, row for row.
#
# Usage
# -----
#   DEEPCATCH_FINALE_ME=/path/to/FinaleMe-main \
#   DEEPCATCH_CRAG_DIR=/path/to/crag-inputs \
#   bash scripts/prepare_crag_window_matrix.sh
#
# Environment overrides:
#   DEEPCATCH_FINALE_ME   the FinaleMe checkout (the jar and lib/)
#   DEEPCATCH_CRAG_DIR    a directory holding the BAM, the bedgraph and
#                         the 2bit (default: the sibling of the
#                         methylation cohort directory)
#   DEEPCATCH_WINDOW      the window, as START:END on chr22
#                         (default 19000005:19500005)
#   DEEPCATCH_CHUNKS      how many chunks to run in parallel (default 10)
#   DEEPCATCH_WORK        a scratch directory (default: a temp dir)
set -euo pipefail

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
FINALEME_DIR="${DEEPCATCH_FINALE_ME:-${REPO_ROOT}/../FinaleMe-main}"
METHYLATION_DIR="${DEEPCATCH_METHYLATION_DIR:-${REPO_ROOT}/../methylation_cohort}"
CRAG_DIR="${DEEPCATCH_CRAG_DIR:-$(dirname "${METHYLATION_DIR}")/finaleme}"
WINDOW="${DEEPCATCH_WINDOW:-19000005:19500005}"
WINDOW_START="${WINDOW%%:*}"
WINDOW_END="${WINDOW##*:}"
CHUNKS="${DEEPCATCH_CHUNKS:-10}"

JAR="${FINALEME_DIR}/target/FinaleMe-0.58-jar-with-dependencies.jar"
CLASSPATH="target/FinaleMe-0.58-jar-with-dependencies.jar:lib/gatk-package-distribution-3.3.jar:lib/sis-jhdf5-batteries_included.jar:lib/java-genomics-io.jar:lib/igv.jar"

if [[ ! -f "${JAR}" ]]; then
    echo "[CRAG] ${JAR} is missing." >&2
    echo "[CRAG]       Set DEEPCATCH_FINALE_ME to the FinaleMe 0.58 checkout" >&2
    echo "[CRAG]       (the directory holding target/FinaleMe-0.58-jar-with-dependencies.jar" >&2
    echo "[CRAG]       and lib/). A checkout of the source is enough; the jar" >&2
    echo "[CRAG]       is also published with the project." >&2
    exit 1
fi
if ! command -v java >/dev/null 2>&1; then
    echo "[CRAG] java is not on PATH" >&2
    exit 1
fi
if ! command -v samtools >/dev/null 2>&1; then
    echo "[CRAG] samtools is not on PATH (the BAM has to be indexed)" >&2
    exit 1
fi

WORK="${DEEPCATCH_WORK:-$(mktemp -d)}"
mkdir -p "${WORK}"
echo "[CRAG] work directory: ${WORK}"

# --- locate the inputs -----------------------------------------------------
find_input () {
    local pattern="$1"
    local hit
    hit="$(find "${CRAG_DIR}" -maxdepth 4 -name "${pattern}" 2>/dev/null | head -1)"
    if [[ -z "${hit}" ]]; then
        echo "[CRAG] no file matching ${pattern} under ${CRAG_DIR}" >&2
        exit 1
    fi
    echo "${hit}"
}

BAM="$(find_input 'BH01.chr22.deep.bam')"
BEDGRAPH="$(find_input 'CG_motif.hg19.common_chr.pos_only.bedgraph.gz')"
TWOBIT="$(find_input 'hg19.2bit')"
echo "[CRAG] BAM      ${BAM}"
echo "[CRAG] bedgraph ${BEDGRAPH}"
echo "[CRAG] 2bit     ${TWOBIT}"

# --- copy to local disk: the BAM is read over the network ------------------
echo "[CRAG] copying the BAM and the 2bit to local disk"
cp "${BAM}" "${WORK}/BH01.chr22.deep.bam"
cp "${TWOBIT}" "${WORK}/hg19.2bit"
samtools index "${WORK}/BH01.chr22.deep.bam"

# --- the window bedgraph: the CpG list restricted to the window -------------
echo "[CRAG] building the window bedgraph (chr22:${WINDOW_START}-${WINDOW_END})"
python3 - "${BEDGRAPH}" "${WINDOW_START}" "${WINDOW_END}" \
        "${WORK}/window.bedgraph" <<'PY'
import gzip
import sys

bedgraph, start, end, out = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
kept = 0
with gzip.open(bedgraph, "rt") as src, open(out, "w") as dst:
    for line in src:
        if not line.startswith("chr22\t"):
            continue
        s = int(line.split("\t")[1])
        if start <= s < end:
            dst.write(line)
            kept += 1
print(f"[CRAG] {kept} CpGs in the window")
PY

# --- split into chunks -----------------------------------------------------
mkdir -p "${WORK}/chunks"
python3 - "${WORK}/window.bedgraph" "${WORK}/chunks" "${CHUNKS}" <<'PY'
import os
import sys

bed, out_dir, k = sys.argv[1], sys.argv[2], int(sys.argv[3])
with open(bed) as fh:
    rows = fh.readlines()
per = (len(rows) + k - 1) // k
for i in range(k):
    part = rows[i * per:(i + 1) * per]
    with open(os.path.join(out_dir, f"w_{i:02d}.bed"), "w") as dst:
        dst.writelines(part)
print(f"[CRAG] {len(rows)} CpGs split into {k} chunks")
PY

# --- the matrix ------------------------------------------------------------
run_one () {
    local k=$1
    cd "${FINALEME_DIR}" || exit 1
    java -Xmx1G -cp "${CLASSPATH}" \
        org.cchmc.epifluidlab.finaleme.utils.CpgMultiMetricsStatsV2 \
        "${WORK}/hg19.2bit" \
        "${WORK}/chunks/w_$(printf %02d "${k}").bed" \
        "${WORK}/BH01.chr22.deep.bam" \
        "${WORK}/chunks/m_$(printf %02d "${k}").txt.gz" \
        -wgsMode -minMapQ 0 -minBaseQ 0 \
        > "${WORK}/chunks/log_$(printf %02d "${k}").txt" 2>&1
    echo "[CRAG] chunk ${k} done"
}
export -f run_one
export WORK FINALEME_DIR CLASSPATH

mkdir -p "${REPO_ROOT}/validation/crag"
seq 0 $((CHUNKS - 1)) | xargs -P "${CHUNKS}" -I{} bash -c 'run_one {}'

# --- merge the chunks, in position order -----------------------------------
python3 - "${WORK}/chunks" "${CHUNKS}" \
        "${REPO_ROOT}/validation/crag/BH01.chr22_matrix.txt.gz" <<'PY'
import gzip
import io
import os
import sys

chunks_dir, k, out = sys.argv[1], int(sys.argv[2]), sys.argv[3]
# mtime=0 so the merged matrix is byte-reproducible: the artifact records
# its SHA-256, and a regeneration has to hash to the same value.
with gzip.GzipFile(out, "wb", mtime=0) as raw, \
        io.TextIOWrapper(raw, encoding="utf-8") as dst:
    for i in range(k):
        path = os.path.join(chunks_dir, f"m_{i:02d}.txt.gz")
        with gzip.open(path, "rt") as src:
            header = src.readline()
            if i == 0:
                dst.write(header)
            for line in src:
                dst.write(line)
        print(f"[CRAG] merged {os.path.basename(path)}")
PY

echo "[CRAG] wrote validation/crag/BH01.chr22_matrix.txt.gz"
if command -v shasum >/dev/null 2>&1; then
    shasum -a 256 "${REPO_ROOT}/validation/crag/BH01.chr22_matrix.txt.gz"
fi
echo "[CRAG] next: python3 scripts/prepare_crag_depth_control.py"
