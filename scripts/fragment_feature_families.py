#!/usr/bin/env python3
"""What carries the motif block's signal -- and a third representation.

The question
------------
On a complete cache the motif configuration reads 0.9779 against the
base's 0.9684, and every control is clean: permuting the vectors among
the samples falls back to the base (0.9658), the library depth does not
carry it (0.9683), the noise columns do not (0.9652), the solver's seed
does not (0.9778) and no arm separates the studies (0.467-0.474). So the
lift is a per-sample signal carried by the 4-mer end-motif profile --
and the plan's one open question is *what* that signal is.

The motif block is a 256-dimensional summary of ten to a hundred and
fifty million fragments per sample. The fragments themselves are still on
the share (`frag_cache/`), so the summary can be taken apart in one
streaming pass over each file, and this script computes several feature
families at once:

``motif4`` / ``motif3`` / ``motif5`` / ``motif6``
    The end-motif profile at four k-mer lengths. If the signal is
    k-mer specific, it will not survive the change of k.
``length``
    The fragment-length profile over 100-220 bp (24 bins). If the
    "end-motif" signal is really a nucleosome signal, this will carry it.
``end_gc``
    The GC fraction of the 5' ends, and the fraction of ends whose
    sequence contains a CpG dinucleotide -- the cleavage signature a
    DNase-like nuclease would leave.
``chrom_gc``
    The end-GC fraction per chromosome: where in the genome the end
    composition differs.

Each family is then measured the way the motif block was: added to the
base matrix, on the benchmark's own protocol, with the values permuted
among the samples as its control. The family that carries the lift is
both the answer to "what is the signal" and a third candidate
representation.

Usage:
    export DEEPCATCH_NAS_ROOT=<the share's root>
    python3 scripts/fragment_feature_families.py --samples 120
    python3 scripts/fragment_feature_families.py --all-samples
    python3 scripts/fragment_feature_families.py --measure-only
"""
from __future__ import annotations

import argparse
import fcntl
import gc
import gzip
import importlib.util
import json
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

_HERE = Path(__file__).resolve().parent
_REPO = _HERE.parent
if str(_REPO) not in sys.path:
    sys.path.insert(0, str(_REPO))
if str(_HERE) not in sys.path:
    sys.path.insert(0, str(_HERE))

from representation import (  # noqa: E402
    DEFAULT_REPRESENTATION,
    REPRESENTATIONS,
)

from _paths import NAS_ROOT  # noqa: E402

#: The fragment-length window the repository's extractors use.
MIN_FRAG_LEN = 100
MAX_FRAG_LEN = 220
#: The length profile's bins (5 bp each over the window).
LENGTH_BINS = 24
#: The k-mer lengths whose end profiles are computed.
KMERS = (3, 4, 5, 6)
#: The longest end sequence read from the reference per fragment.
MAX_K = max(KMERS)
#: The contigs the per-chromosome profile is aligned to. The fragment
#: files carry the whole hg38 contig set, including the unplaced
#: scaffolds, and each sample's subset of them differs (190-193
#: contigs here), so a raw per-sample vector cannot be stacked across
#: samples. The standard chromosomes are what the profile is about.
CANONICAL_CONTIGS = tuple([f"chr{i}" for i in range(1, 23)]
                           + ["chrX", "chrY", "chrM"])
#: The feature families, by the suffix their files carry.
FAMILY_NAMES = ("motif3", "motif4", "motif5", "motif6", "length",
                "end_gc", "chrom_gc")

#: The reverse complement, on bytes. The counting loop works on bytes
#: end to end: decoding every end of every fragment to a string is the
#: most expensive thing in the pass.
_COMP_BYTES = bytes.maketrans(b"ACGT", b"TGCA")


def _kmer_tables() -> Dict[int, Dict[bytes, int]]:
    """The k-mer -> index maps, built once.

    The extractor used to compute the index from the string, one base at
    a time, for every end of every fragment. The tables turn that into
    one dictionary lookup on the k-mer's bytes. The index is the same:
    the first base is the most significant two bits, A=0, C=1, G=2, T=3,
    and a k-mer with a base outside ACGT is not in the table, which is
    what the old code's -1 meant.
    """
    tables: Dict[int, Dict[bytes, int]] = {}
    letters = b"ACGT"
    for k in KMERS:
        table: Dict[bytes, int] = {}
        for index in range(4 ** k):
            code = index
            seq = bytearray(k)
            for position in range(k - 1, -1, -1):
                seq[position] = letters[code & 3]
                code >>= 2
            table[bytes(seq)] = index
        tables[k] = table
    return tables


_KMER_TABLES = _kmer_tables()


def _load_module(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


class _Features:
    """The feature families, counted in one pass over a fragment file.

    The counts are the same ones the string-based extractor produced: the
    k-mer index is the same index, the base pairs are the same pairs, and
    a k-mer with a base outside ACGT is skipped, which is what the old
    code's -1 meant. It is 1.9x faster because it works on bytes and
    looks the k-mer up in a table instead of decoding it base by base.
    """

    def __init__(self, genome):
        self._genome = genome
        self._counts = {k: np.zeros(4 ** k, dtype=np.int64) for k in KMERS}
        self._length = np.zeros(LENGTH_BINS, dtype=np.int64)
        self._end_gc_bases = 0
        self._end_gc = 0
        self._cpg_ends = 0
        self._chrom_gc_bases: Dict[str, int] = {}
        self._chrom_gc: Dict[str, int] = {}
        self._chroms: List[str] = []
        self.n_records = 0
        self.n_frags = 0
        self._tail = b""
        # The chromosome's bases, held once per chromosome change: the
        # fragment files are position-sorted, so a chromosome change
        # happens a couple of dozen times per sample, not per fragment.
        self._chrom: Optional[str] = None
        self._seq = b""
        self._chrom_len = 0

    def _load_chromosome(self, chrom: str) -> bool:
        try:
            seq = self._genome.chromosome_bytes(chrom)
        except Exception:
            return False
        self._seq = seq
        self._chrom_len = len(seq)
        self._chrom = chrom
        return True

    def feed(self, chunk: bytes) -> None:
        data = self._tail + chunk
        cut = data.rfind(b"\n")
        if cut < 0:
            self._tail = data
            return
        block = data[: cut + 1]
        self._tail = data[cut + 1:]
        buf = np.frombuffer(block, dtype=np.uint8)
        ends = np.flatnonzero(buf == 10)
        n_lines = int(ends.size)
        if not n_lines:
            return
        starts = np.empty(n_lines, dtype=np.int64)
        starts[0] = 0
        starts[1:] = ends[:-1] + 1
        counts = self._counts
        tables = _KMER_TABLES
        for position in range(n_lines):
            line = block[starts[position]: ends[position]]
            parts = line.split(b"\t")
            if len(parts) < 3:
                continue
            try:
                chrom = parts[0].decode("ascii")
                start = int(parts[1])
                end = int(parts[2])
            except (ValueError, UnicodeDecodeError):
                continue
            self.n_records += 1
            length = end - start
            if not (MIN_FRAG_LEN <= length <= MAX_FRAG_LEN):
                continue
            if chrom != self._chrom:
                if not self._load_chromosome(chrom):
                    continue
            if start < 0 or start + MAX_K > self._chrom_len:
                continue
            if end - MAX_K < 0 or end > self._chrom_len:
                continue
            seq = self._seq
            left = seq[start:start + MAX_K].upper()
            right = seq[end - MAX_K:end].upper().translate(_COMP_BYTES)[::-1]
            self.n_frags += 1
            bin_index = (length - MIN_FRAG_LEN) * LENGTH_BINS // (
                MAX_FRAG_LEN - MIN_FRAG_LEN)
            if 0 <= bin_index < LENGTH_BINS:
                self._length[bin_index] += 1
            if chrom not in self._chrom_gc_bases:
                self._chrom_gc_bases[chrom] = 0
                self._chrom_gc[chrom] = 0
                self._chroms.append(chrom)
            for motif in (left, right):
                for k in KMERS:
                    index = tables[k].get(motif[:k], -1)
                    if index >= 0:
                        counts[k][index] += 1
                self._end_gc_bases += len(motif)
                self._end_gc += motif.count(b"G") + motif.count(b"C")
                self._chrom_gc_bases[chrom] += len(motif)
                self._chrom_gc[chrom] += motif.count(b"G") + motif.count(b"C")
                if b"CG" in motif[:4]:
                    self._cpg_ends += 1

    def result(self) -> Dict[str, np.ndarray]:
        out: Dict[str, np.ndarray] = {}
        for k in KMERS:
            total = max(int(self._counts[k].sum()), 1)
            out[f"motif{k}"] = self._counts[k].astype(np.float64) / total
        length_total = max(int(self._length.sum()), 1)
        out["length"] = self._length.astype(np.float64) / length_total
        bases = max(self._end_gc_bases, 1)
        out["end_gc"] = np.asarray([
            self._end_gc / bases,
            self._cpg_ends / max(self._end_gc_bases // 2, 1),
        ], dtype=np.float64)
        profile = np.zeros(len(self._chroms), dtype=np.float64)
        for index, chrom in enumerate(self._chroms):
            count = max(self._chrom_gc_bases[chrom], 1)
            profile[index] = self._chrom_gc[chrom] / count
        out["chrom_gc"] = profile
        return out

    def chrom_order(self) -> List[str]:
        return list(self._chroms)


#: The mapped reference, one per worker process. The genome is 3.27 GB,
#: so it is opened once per worker and reused for every sample that
#: worker takes -- opening it per sample would read the whole genome
#: again for every sample.
_GENOME_CACHE: Dict[str, object] = {}


def _genome(ref_path: str):
    reference = _GENOME_CACHE.get(ref_path)
    if reference is None:
        fetch = _load_module("fetch_motif_cache",
                             _HERE / "fetch_motif_cache.py")
        reference = fetch._Genome(ref_path)
        _GENOME_CACHE[ref_path] = reference
    return reference


def _open_fragment_stream(path: Path):
    """Open a fragment file, whatever the server actually sent.

    FinaleDB serves the entries under a ``.bgz`` name, but only 173 of
    the 658 files in the share are gzip: the fetch script streams
    ``gzip.GzipFile`` past the download and writes the *decompressed*
    records, so the cached file is the plain TSV. The magic byte
    decides, and the two carry the same bytes.
    """
    with open(path, "rb") as probe:
        magic = probe.read(2)
    if magic == b"\x1f\x8b":
        handle = gzip.open(path, "rb")
        raw = getattr(handle, "fileobj", None)
    else:
        handle = open(path, "rb")
        raw = handle
    # The reference is 3.27 GB and the fragment streams are 1 GB each;
    # with eight workers the streams evict the reference from the page
    # cache, and every chromosome switch then reads it back from the
    # share. F_NOCACHE keeps the one-pass record reads out of the
    # cache so the reference stays resident.
    try:
        if raw is not None:
            fcntl.fcntl(raw.fileno(), fcntl.F_NOCACHE, 1)
    except (AttributeError, OSError, ValueError):
        pass
    return handle


def compute_sample(sample: str, seqrun_id: int, frag_path: Path,
                   ref_path: str, out_dir: Path) -> Dict[str, object]:
    """One sample: one pass over its fragments, every family at once.

    The reference is mapped in each worker rather than passed in: the
    genome is 3.27 GB and an argument would be pickled into every
    worker.
    """
    started = time.time()
    genome = _genome(ref_path)
    counters = _Features(genome)
    # The loop below allocates a few hundred million short-lived objects
    # (one bytes split, two ints and a string per fragment). CPython
    # frees them by reference count, so the cycle collector only adds
    # work: measured, it spent more time in `gen_dealloc` than in the
    # counting itself. It is off for the duration of the pass.
    gc.disable()
    with _open_fragment_stream(frag_path) as handle:
        while True:
            chunk = handle.read(1 << 22)
            if not chunk:
                break
            counters.feed(chunk)
    families = counters.result()
    out_dir.mkdir(parents=True, exist_ok=True)
    payload = {"sample": sample, "seqrun_id": seqrun_id,
               "n_records_read": counters.n_records,
               "n_fragments_used": counters.n_frags,
               "chromosomes": counters.chrom_order()}
    for name, vector in families.items():
        np.save(out_dir / f"{sample}.{name}.npy", vector.astype(np.float32))
    payload["families"] = {name: int(vector.size)
                            for name, vector in families.items()}
    payload["seconds"] = round(time.time() - started, 1)
    # The record is written next to the vectors, so an interrupted run
    # resumes where it stopped instead of losing the provenance of the
    # samples it already did.
    (out_dir / f"{sample}.features.json").write_text(
        json.dumps(payload, indent=1, sort_keys=True), encoding="utf-8")
    return payload


def choose_subset(labels: Dict[str, int], studies: Dict[str, str],
                  size: int, seed: int) -> List[str]:
    """A class-balanced, study-balanced subset of the cohort."""
    rng = np.random.default_rng(seed)
    buckets: Dict[Tuple[str, int], List[str]] = {}
    for sample, label in labels.items():
        buckets.setdefault((studies.get(sample, "?"), label), []).append(sample)
    for key in buckets:
        buckets[key] = sorted(buckets[key])
    keys = sorted(buckets)
    # One sample from each (study, class) bucket per round, until the
    # subset is full. The buckets are emptied as they are drawn from, so
    # the round-robin stops when they run out.
    picked: List[str] = []
    while len(picked) < size:
        drew = False
        for key in keys:
            pool = buckets[key]
            if not pool:
                continue
            position = int(rng.integers(len(pool)))
            picked.append(pool.pop(position))
            drew = True
            if len(picked) >= size:
                break
        if not drew:
            break
    return sorted(set(picked))


def _base_matrix(labels, studies, features_dir,
                 representation: str = "per-sample-normalised"):
    """The base matrix the families are measured against.

    The representation is a parameter, not a constant, because the two
    channels are different representations and the project's headline
    stands on one of them (docs/beachhead/GC_ARM_DECISION.md).
    """
    from load5_gc_corrected import (load5_gc_corrected,
                                     load5_gc_corrected_cv)

    if representation == "per-sample-normalised":
        X, y, st = load5_gc_corrected(labels, studies, str(features_dir),
                                      gc_corrected=False)
    else:
        X, y, st = load5_gc_corrected_cv(labels, studies,
                                         str(features_dir),
                                         seeds=(42, 13, 7, 99, 1234))
    return X, y, st


def _aligned_chrom_gc(measured: Sequence[str],
                      families: Dict[str, Dict[str, np.ndarray]],
                      records: Dict[str, Dict[str, object]]
                      ) -> Tuple[np.ndarray, int]:
    """The per-chromosome end-GC profile, on one fixed set of contigs.

    A contig a sample does not carry is filled with the **cohort mean**
    of that contig, not with zero: a zero would make the absence of the
    contig a zero/non-zero pattern, which is the same shape of trap that
    §4.2 measured on the motif cache (a fill pattern that reads as a
    class proxy). The mean carries no information about the absence.
    """
    per_contig: Dict[str, List[float]] = {}
    for sample in measured:
        contigs = records[sample].get("chromosomes") or []
        vector = families[sample]["chrom_gc"]
        if len(contigs) != len(vector):
            raise ValueError(
                f"{sample}: {len(contigs)} contigs but a {len(vector)}-dim "
                f"chromosome profile")
        for contig, value in zip(contigs, vector):
            per_contig.setdefault(contig, []).append(float(value))
    means = {contig: float(np.mean(values))
             for contig, values in per_contig.items()}
    matrix = np.zeros((len(measured), len(CANONICAL_CONTIGS)), dtype=float)
    filled = 0
    for row, sample in enumerate(measured):
        contigs = records[sample].get("chromosomes") or []
        lookup = dict(zip(contigs, families[sample]["chrom_gc"]))
        for column, contig in enumerate(CANONICAL_CONTIGS):
            if contig in lookup:
                matrix[row, column] = lookup[contig]
            else:
                matrix[row, column] = means.get(contig, 0.0)
                filled += 1
    return matrix, filled


def _label_null(y: np.ndarray, seeds: Sequence[int], cache,
                draws: int = 5) -> Dict[str, object]:
    """The foldwise permuted-label null, on the cached fold components.

    The representation is unsupervised, so the cached PCA stays valid: the
    labels are permuted inside the same fold blocks and the arm is
    refitted. The permutation is the repository's shared one
    (``src/foundation/label_control.py``), not a second implementation.

    Two details matter for the number to mean anything. Each seed's
    permutation is built on **that seed's** fold blocks, so the
    permutation is fold-local for every seed and not only for the last
    one. And the null is repeated over several draws: a single
    class-count-preserving permutation leaves the AUC of a permuted
    label vector at 0.5 only in expectation, and the deviation grows
    with how well the arm scores the real labels -- a single draw would
    have read high for exactly the arms that score highest, which is
    the opposite of what a control has to do.
    """
    from cross_study_model_design import fit_predict, roc_auc_score
    from src.foundation.label_control import (assert_not_degenerate,
                                              foldwise_permuted_labels)

    per_draw: List[List[float]] = []
    for draw in range(draws):
        per_seed: List[float] = []
        for sd in seeds:
            folds = [cache[(sd, fold)][:2] for fold in range(5)]
            y_perm = foldwise_permuted_labels(y, folds,
                                               seed=20261208 + draw)
            assert_not_degenerate(y, y_perm)
            oof = np.zeros(len(y))
            for fold in range(5):
                tr, te, ptr, pte = cache[(sd, fold)]
                oof[te] = fit_predict("lr", ptr, y_perm[tr], pte, sd)
            per_seed.append(round(float(roc_auc_score(y_perm, oof)), 4))
        per_draw.append(per_seed)
    means = [round(float(np.mean(row)), 4) for row in per_draw]
    return {
        "draws": draws,
        "per_draw_mean_auc": means,
        "mean_auc": round(float(np.mean(means)), 4),
        "std_auc": round(float(np.std(means)), 4),
        "max_auc": round(float(np.max(means)), 4),
    }


def _true_confound(X: np.ndarray, y: np.ndarray, st: np.ndarray,
                   seeds: Sequence[int], pca_n: int) -> Dict[str, float]:
    """The true-confound control: the class is the study.

    Cancer = one study, healthy = the other. A model that separates them
    has separated the study, not the disease. The control has to collapse
    for every configuration, including the ones that look better than the
    baseline.
    """
    from cross_study_model_design import roc_auc_score, run_protocol

    studies = sorted(set(st.tolist()))
    out: Dict[str, float] = {}
    if len(studies) != 2:
        return out
    for left, right in ((studies[0], studies[1]), (studies[1], studies[0])):
        mask = ((y == 1) & (st == left)) | ((y == 0) & (st == right))
        oof, _, _, _ = run_protocol(X[mask], y[mask], st[mask],
                                    list(seeds), pca_n, ["lr"])
        out[f"cancer_{left}_healthy_{right}"] = round(
            float(roc_auc_score(y[mask], oof["lr"])), 4)
    return out


def load_family(out_dir: Path, sample: str, family: str
                ) -> Optional[np.ndarray]:
    """One family's vector for one sample, or None if it is not there.

    The family is matched by its suffix rather than by "the file name
    without the sample's prefix": two samples of this cohort carry a dot
    in their name (CGPLLU14_D0.33, CGPLLU86_D0.5), and the prefix rule
    reads one sample's files as another's.
    """
    path = out_dir / f"{sample}.{family}.npy"
    if not path.is_file():
        return None
    return np.load(path).astype(np.float64)


def main(argv: Optional[Sequence[str]] = None) -> int:
    parser = argparse.ArgumentParser(
        description=__doc__.split("\n")[0],
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument("--nas-root", default=(str(NAS_ROOT)
                                              if NAS_ROOT else None))
    parser.add_argument("--samples", type=int, default=120,
                         help="the subset size for the feature computation")
    parser.add_argument("--all-samples", action="store_true",
                         help="use every sample of the cohort instead of a "
                              "balanced subset")
    parser.add_argument("--workers", type=int, default=8)
    parser.add_argument("--representation",
                        choices=REPRESENTATIONS,
                        default=DEFAULT_REPRESENTATION,
                        help="which coverage channel the families are "
                             "measured against "
                             "(docs/beachhead/GC_ARM_DECISION.md)")
    parser.add_argument("--seed", type=int, default=20261211)
    parser.add_argument("--measure-only", action="store_true",
                         help="skip the computation and only measure what is "
                              "already in the cache")
    parser.add_argument("--out-dir", default=None,
                         help="the feature cache (default: <nas>/projects/"
                              "deepcatch/fragment_features)")
    parser.add_argument("--frag-dir", default=None,
                         help="the fragment cache (default: <nas>/projects/"
                              "deepcatch/frag_cache)")
    parser.add_argument("--ref", default=None,
                         help="the hg38 FASTA (default: <nas>/projects/"
                              "deepcatch/inputs/hg38/hg38.fa)")
    parser.add_argument("--out", default=str(
        _REPO / "results" / "fragment_feature_families.json"))
    args = parser.parse_args(argv)

    if args.nas_root is None:
        raise SystemExit("no NAS share: pass --nas-root or set "
                         "DEEPCATCH_NAS_ROOT")
    nas = Path(args.nas_root)
    out_dir = Path(args.out_dir) if args.out_dir else \
        nas / "projects" / "deepcatch" / "fragment_features"
    frag_dir = Path(args.frag_dir) if args.frag_dir else \
        nas / "projects" / "deepcatch" / "frag_cache"
    ref_path = Path(args.ref) if args.ref else \
        nas / "projects" / "deepcatch" / "inputs" / "hg38" / "hg38.fa"

    started = time.time()
    from _paths import FEATURES_DIR, LABELS_TSV
    from cross_study_finallydb import (apply_cell_line_filter,
                                        load_labels_multiclass)

    labels, studies, disease_class, publication = \
        load_labels_multiclass(str(LABELS_TSV), {"6", "8"})
    apply_cell_line_filter(labels, studies, disease_class, publication)

    fetch = _load_module("fetch_motif_cache", _HERE / "fetch_motif_cache.py")
    seqruns = fetch.build_seqrun_map(["6", "8"], out_dir / "seqrun_map.json")
    if args.all_samples:
        # The whole cohort, not a balanced subset: the subset was for
        # reading the signal's identity, the cohort is for quoting it.
        subset = sorted(s for s in labels if s in seqruns)
        mode = "every sample of the cohort"
    else:
        subset = [s for s in choose_subset(labels, studies, args.samples,
                                           args.seed) if s in seqruns]
        mode = "a class- and study-balanced subset"
    print(f"[feat] cohort: {len(subset)} samples ({mode})", file=sys.stderr)

    if not args.measure_only:
        records: List[Dict[str, object]] = []
        pending: List[str] = []
        for sample in subset:
            done = out_dir / f"{sample}.features.json"
            if done.is_file():
                # An earlier run already did this sample: its record is
                # on disk, so the pass is resumed rather than repeated.
                records.append(json.loads(done.read_text(encoding="utf-8")))
                continue
            frag = frag_dir / f"EE{seqruns[sample]}.hg38.frag.tsv.bgz"
            if not frag.is_file():
                continue
            pending.append(sample)
        print(f"[feat] {len(records)} of {len(subset)} subset samples are "
              f"already computed; {len(pending)} to do", file=sys.stderr,
              flush=True)
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            futures = {}
            for sample in pending:
                frag = frag_dir / f"EE{seqruns[sample]}.hg38.frag.tsv.bgz"
                futures[pool.submit(compute_sample, sample, seqruns[sample],
                                    frag, str(ref_path), out_dir)] = sample
            for index, future in enumerate(as_completed(futures)):
                # One unreadable file must not take the whole pass down:
                # the sample is recorded as failed and the rest go on.
                try:
                    record = future.result()
                except Exception as error:
                    sample = futures[future]
                    record = {"sample": sample, "status": "error",
                              "error": f"{type(error).__name__}: {error}"}
                    print(f"[feat] {index + 1}/{len(futures)} {sample} FAILED "
                          f"{record['error']}", file=sys.stderr, flush=True)
                    continue
                records.append(record)
                print(f"[feat] {index + 1}/{len(futures)} "
                      f"{record['sample']} {record['n_fragments_used']} frags "
                      f"{record['seconds']}s", file=sys.stderr, flush=True)
        out_dir.mkdir(parents=True, exist_ok=True)
        (out_dir / "feature_manifest.json").write_text(
            json.dumps({"records": records}, indent=1, sort_keys=True),
            encoding="utf-8")
        print(f"[feat] wrote {out_dir}", file=sys.stderr)

    # ---- the measurement: every family as a candidate representation ----
    from cross_study_model_design import paired_test, run_protocol
    from load5_with_motifs import _motif_block

    legacy_dir = Path(str(FEATURES_DIR))
    _, order = _motif_block(labels, str(legacy_dir), "zero_fill")
    X_base, y, st = _base_matrix(labels, studies, legacy_dir,
                                  args.representation)
    position = {sample: index for index, sample in enumerate(order)}
    # A subset sample without the five DELFI channels (or without the FSD
    # profile) has no row in the base matrix: it cannot be measured. The
    # dropped ones are reported rather than silently ignored.
    in_base = [s for s in subset if s in position]
    dropped = [s for s in subset if s not in position]
    if dropped:
        print(f"[feat] {len(dropped)} cohort samples have no base matrix "
              f"row and cannot be measured: {dropped}", file=sys.stderr)

    families: Dict[str, Dict[str, np.ndarray]] = {}
    records: Dict[str, Dict[str, object]] = {}
    for record_path in sorted(out_dir.glob("*.features.json")):
        record = json.loads(record_path.read_text(encoding="utf-8"))
        records[str(record["sample"])] = record
    for path in sorted(out_dir.glob("*.motif4.npy")):
        sample = path.name[: -len(".motif4.npy")]
        if sample not in position:
            continue
        block = {}
        # The family is matched by its suffix, not by "the file name
        # without the sample's prefix": two samples of this cohort carry
        # a dot in their name (CGPLLU14_D0.33, CGPLLU86_D0.5), and the
        # prefix rule reads one sample's files as another's.
        for family in FAMILY_NAMES:
            vector = load_family(out_dir, sample, family)
            if vector is not None:
                block[family] = vector
        families[sample] = block

    # The rows of the base matrix and the rows of the family matrix
    # have to be the same samples in the same order.
    measured = [s for s in in_base if s in families]
    if len(measured) < len(in_base):
        print(f"[feat] {len(measured)} of {len(in_base)} cohort samples have "
              f"features; measuring those", file=sys.stderr)
    rows = np.asarray([position[s] for s in measured])
    X_sub = X_base[rows]
    y_sub = y[rows]
    st_sub = st[rows]
    names = sorted({name for block in families.values() for name in block})
    chrom_gc_matrix, chrom_gc_filled = _aligned_chrom_gc(
        measured, families, records)
    seeds = (42, 13, 7, 99, 1234)
    pca_n = 200
    results: Dict[str, object] = {}
    for name in names:
        if name == "chrom_gc":
            matrix = chrom_gc_matrix
        else:
            matrix = np.vstack([families[s][name] for s in measured])
        X_arm = np.hstack([X_sub, matrix])
        _, per_seed, cache, _ = run_protocol(
            X_arm, y_sub, st_sub, seeds, pca_n, ["lr"])
        real = [round(float(a), 4) for a in per_seed["lr"]]
        rng = np.random.default_rng(20261211)
        shuffled = matrix[rng.permutation(len(matrix))]
        _, per_seed_s, _, _ = run_protocol(
            np.hstack([X_sub, shuffled]), y_sub, st_sub, seeds, pca_n, ["lr"])
        shuffled_auc = [round(float(a), 4) for a in per_seed_s["lr"]]
        results[name] = {
            "n_features": int(matrix.shape[1]),
            "per_seed_auc": real,
            "mean_auc": round(float(np.mean(real)), 4),
            "std_auc": round(float(np.std(real)), 4),
            "shuffled_per_seed_auc": shuffled_auc,
            "shuffled_mean_auc": round(float(np.mean(shuffled_auc)), 4),
            "paired_vs_shuffled": paired_test(real, shuffled_auc),
            "label_null": _label_null(y_sub, seeds, cache),
            "true_confound": _true_confound(X_arm, y_sub, st_sub, seeds,
                                            pca_n),
        }
        print(f"[feat] {name:10s} {matrix.shape[1]:5d} dims  "
              f"real {results[name]['mean_auc']:.4f}  "
              f"shuffled {results[name]['shuffled_mean_auc']:.4f}  "
              f"label null {results[name]['label_null']['mean_auc']:.4f}",
              file=sys.stderr, flush=True)

    _, base_per_seed, base_cache, _ = run_protocol(
        X_sub, y_sub, st_sub, seeds, pca_n, ["lr"])
    base_auc = [round(float(a), 4) for a in base_per_seed["lr"]]
    base_controls = {
        "label_null": _label_null(y_sub, seeds, base_cache),
        "true_confound": _true_confound(X_sub, y_sub, st_sub, seeds, pca_n),
    }
    payload = {
        "schema_version": "1.0",
        "generated_at": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        "wall_seconds": round(time.time() - started, 1),
        "representation": args.representation,
        "question": "Which fragment-derived feature family carries the "
                    "signal the motif block carries, and is there a third "
                    "candidate representation?",
        "subset": {
            "n_samples": len(subset),
            "n_measured": len(measured),
            "mode": mode,
            "seed": args.seed,
            "samples": subset,
            "measured_samples": measured,
            "dropped_no_base_row": dropped,
            "n_dropped_no_base_row": len(dropped),
            "protocol": {
                "seeds": [42, 13, 7, 99, 1234],
                "pca_components": 200,
                "arm": "lr",
                "control": "the family's own values permuted among the "
                           "measured samples",
            },
        },
        "base": {
            "per_seed_auc": base_auc,
            "mean_auc": round(float(np.mean(base_auc)), 4),
            "std_auc": round(float(np.std(base_auc)), 4),
            **base_controls,
        },
        "chrom_gc_alignment": {
            "canonical_contigs": list(CANONICAL_CONTIGS),
            "n_filled_with_the_cohort_mean": chrom_gc_filled,
            "note": "the samples carry different subsets of the hg38 "
                    "contigs (190-193 here, the unplaced scaffolds "
                    "included), so the per-chromosome profile is aligned to "
                    "the standard chromosomes, and a contig a sample lacks "
                    "is filled with that contig's cohort mean rather than "
                    "with zero -- a zero would make the absence of the "
                    "contig a zero/non-zero pattern",
        },
        "families": results,
    }
    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(payload, indent=2, sort_keys=True),
                        encoding="utf-8")
    print(f"[feat] wrote {out_path}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
