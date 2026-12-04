"""bin/perchr_inv.sh: delly INV per chromosome, in parallel, with a cap per chromosome.

A fake `docker` runs the container command locally and a stub `delly` writes a small BGZF VCF per chromosome (real bcftools does the
concatenation, host or the pipeline's image). Asserted: (a) a complete run yields one INV file whose record count is the sum of the
parts and a header-only not-assessed record; (b) one failing chromosome and (b2) one that hits its cap give exit 1, NO INV file and a
row naming the chromosome (time_limit_exceeded for a cap, task_failed for a failure); (c) with the memory logger running in the
background the script still returns (the first version hung 21 h on a bare `wait`); a concatenation that cannot work exits 5; an
OUTDIR that is not empty is refused.
"""
import os
import re
import shutil
import subprocess

import pytest

from test_delly_merge_fail_loud import _bcftools_dir

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SCRIPT = os.path.join(REPO, "bin", "perchr_inv.sh")
needs = pytest.mark.skipif(shutil.which("bgzip") is None or shutil.which("tabix") is None, reason="bgzip/tabix not on PATH")

HDR = ("##fileformat=VCFv4.2\n##FILTER=<ID=PASS,Description=\"p\">\n##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"t\">\n"
       "##INFO=<ID=END,Number=1,Type=Integer,Description=\"e\">\n##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">\n"
       "##contig=<ID=chr1,length=100000>\n##contig=<ID=chr2,length=100000>\n##contig=<ID=chr3,length=100000>\n##contig=<ID=chrM,length=16000>\n"
       "##contig=<ID=chrUn_x,length=5000>\n")

STUB_DELLY = r'''#!/bin/bash
# stub delly: write a bgzipped VCF with two INV records for the one contig the exclude file leaves in
while [ $# -gt 0 ]; do case "$1" in -x) excl=$2; shift 2;; -g) fa=$2; shift 2;; -o) out=$2; shift 2;; -t) shift 2;; *) shift;; esac; done
chr=$(awk 'NR==FNR{x[$1]=1; next} !($1 in x){print $1; exit}' "$excl" "$fa.fai")
[ "$chr" = "${STUB_FAIL:-none}" ] && { echo "stub failure on $chr" >&2; exit 1; }
[ "$chr" = "${STUB_SLEEP:-none}" ] && sleep ${STUB_SLEEP_SECS:-30}
[ "$chr" = "${STUB_KILL:-none}" ] && kill -KILL $$
sample=${STUB_SAMPLE:-S1}; [ "$chr" = "${STUB_OTHER_SAMPLE_ON:-none}" ] && sample=OTHER
{ printf '%s' "$STUB_HDR"; printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t%s\n' "$sample"
  for p in 1000 2000; do printf '%s\t%s\tINV_%s_%s\tN\t<INV>\t90\tPASS\tSVTYPE=INV;END=%s\tGT\t0/1\n' "$chr" "$p" "$chr" "$p" $((p+500)); done
} | bgzip -c > "$out"
'''

FAKE_DOCKER = r'''#!/bin/bash
# fake docker: `stats` prints a line; `run ... IMAGE cmd` runs cmd locally in the -w directory
if [ "$1" = stats ]; then [ -s "$FAKE_NAMES" ] && while read -r n; do echo "$(date +%s) $n 1GiB"; done < "$FAKE_NAMES"; exit 0; fi
shift; wd=
while [ $# -gt 0 ]; do
  case " $FAKE_IMAGES " in *" $1 "*) shift; break;; esac
  [ "$1" = --name ] && { echo "$2" >> "$FAKE_NAMES"; shift 2; continue; }
  [ "$1" = -w ] && { wd=$2; shift 2; continue; }
  shift
done
[ -n "$wd" ] && cd "$wd"
exec "$@"
'''


def _images():
    cfg = open(os.path.join(REPO, "conf", "docker.config")).read()
    out = []
    for proc in ("DELLY_CALL_SVTYPE", "DELLY_MERGE"):
        out.append(re.search(r"withName: '" + proc + r"'\s*\{ container = '([^']+)'", cfg).group(1))
    return " ".join(out)


def _setup(tmp_path):
    bdir = _bcftools_dir(tmp_path)
    if bdir is None:
        pytest.skip("no recent bcftools (host or docker image)")
    fake = tmp_path / "fakebin"
    fake.mkdir()
    (fake / "docker").write_text(FAKE_DOCKER)
    (fake / "delly").write_text(STUB_DELLY)
    for f in ("docker", "delly"):
        (fake / f).chmod(0o755)
    fa = tmp_path / "ref.fa"
    fa.write_text(">chr1\nACGT\n")
    (tmp_path / "ref.fa.fai").write_text("chr1\t100000\t6\t60\t61\nchr2\t100000\t6\t60\t61\nchr3\t100000\t6\t60\t61\nchrM\t16000\t6\t60\t61\nchrUn_x\t5000\t6\t60\t61\n")
    bam = tmp_path / "x.bam"
    bam.write_text("not read by the stub")
    env = dict(os.environ, PATH=f"{fake}{os.pathsep}{bdir}{os.pathsep}{os.environ['PATH']}", FAKE_IMAGES=_images(), STUB_HDR=HDR, FAKE_NAMES=str(tmp_path / "names.txt"))
    return str(bam), str(fa), env


def _run(tmp_path, env, cap=60, out="out", timeout=120):
    bam, fa = str(tmp_path / "x.bam"), str(tmp_path / "ref.fa")
    return subprocess.run(["bash", SCRIPT, "S1", bam, str(tmp_path / out), str(cap), fa], env=env, capture_output=True, text=True, timeout=timeout)


@needs
def test_complete_run_concatenates_and_records_nothing_not_assessed(tmp_path):
    _, _, env = _setup(tmp_path)
    r = _run(tmp_path, env)
    assert r.returncode == 0, r.stdout + r.stderr
    out = tmp_path / "out"
    assert "8 INV records from 4 chromosomes" in r.stdout                     # chr1, chr2, chr3, chrM x 2 records; chrUn_x is not a task
    assert not (out / "chrUn_x.bcf").exists() and all((out / f"{c}.done").read_text().startswith(f"{c} rc=0") for c in ("chr1", "chr2", "chr3", "chrM"))
    assert (out / "S1.delly.INV.vcf").stat().st_size > 0 and not (out / "S1.delly.INV.tmp.bcf").exists()
    assert (out / "S1.sv_not_assessed.tsv").read_text() == "sample\tcaller\tsvtype\treason\tlimit\n"


@needs
def test_one_failing_chromosome_fails_the_run_and_names_it(tmp_path):
    _, _, env = _setup(tmp_path)
    r = _run(tmp_path, dict(env, STUB_FAIL="chr3"))
    assert r.returncode == 1 and "failed: chr3" in r.stderr
    out = tmp_path / "out"
    assert not (out / "S1.delly.INV.vcf").exists()                           # a partial set is never merged
    rows = (out / "S1.sv_not_assessed.tsv").read_text().splitlines()
    assert rows[1].split("\t")[3] == "task_failed" and "chr3" in rows[1]


@needs
def test_a_chromosome_that_hits_its_cap_fails_the_run_as_time_limit(tmp_path):
    _, _, env = _setup(tmp_path)
    r = _run(tmp_path, dict(env, STUB_SLEEP="chr2"), cap=2)
    assert r.returncode == 1 and "capped: chr2" in r.stderr
    out = tmp_path / "out"
    assert (out / "chr2.capped").exists() and not (out / "S1.delly.INV.vcf").exists() and (out / "chr1.bcf").exists()
    row = (out / "S1.sv_not_assessed.tsv").read_text().splitlines()[1].split("\t")
    assert row[3] == "time_limit_exceeded" and "chr2" in row[4] and "2s per chromosome" in row[4]


@needs
def test_returns_with_the_memory_logger_running_and_it_logs_the_named_containers(tmp_path):
    """The hang: a bare `wait` also waited for the logger loop, which only ends when the script does. And the logger filters
    `docker stats` by name, so every chromosome container must carry the name perchr_<sample>_<chr> (it logged nothing without)."""
    _, _, env = _setup(tmp_path)
    log = tmp_path / "mem.log"
    r = _run(tmp_path, dict(env, PERCHR_MEM_LOG=str(log), PERCHR_MEM_LOG_EVERY="1", STUB_SLEEP="chr1", STUB_SLEEP_SECS="4"), timeout=60)   # a hang fails by timeout
    assert r.returncode == 0, r.stdout + r.stderr
    names = set((tmp_path / "names.txt").read_text().split())
    assert names == {f"perchr_S1_{c}" for c in ("chr1", "chr2", "chr3", "chrM")}
    assert log.exists() and "perchr_S1_chr1" in log.read_text()


@needs
def test_a_sigkill_that_is_not_the_cap_is_a_failure_not_a_time_limit(tmp_path):
    """Exit 137 is any SIGKILL (out of memory, an outside kill); only the script's own watchdog makes a chromosome 'capped'."""
    _, _, env = _setup(tmp_path)
    r = _run(tmp_path, dict(env, STUB_KILL="chr2"))
    assert r.returncode == 1 and "failed: chr2" in r.stderr and "capped: none" in r.stderr
    out = tmp_path / "out"
    assert (out / "chr2.done").read_text().startswith("chr2 rc=137") and not (out / "chr2.capped").exists()
    row = (out / "S1.sv_not_assessed.tsv").read_text().splitlines()[1].split("\t")
    assert row[3] == "task_failed" and "chr2" in row[4]


@needs
def test_concatenation_that_cannot_work_exits_5_without_an_inv_file(tmp_path):
    _, _, env = _setup(tmp_path)
    r = _run(tmp_path, dict(env, STUB_OTHER_SAMPLE_ON="chr2"))             # another sample name on one chromosome: concat refuses
    assert r.returncode == 5 and "concatenation failed" in r.stderr
    assert not (tmp_path / "out" / "S1.delly.INV.vcf").exists() and not (tmp_path / "out" / "S1.delly.INV.tmp.bcf").exists()


@needs
def test_a_non_empty_outdir_and_bad_arguments_are_refused(tmp_path):
    _, _, env = _setup(tmp_path)
    (tmp_path / "out").mkdir()
    (tmp_path / "out" / "stale").write_text("x")
    assert _run(tmp_path, env).returncode == 2
    assert _run(tmp_path, env, cap=0, out="out2").returncode == 2
