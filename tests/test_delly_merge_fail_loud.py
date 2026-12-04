"""DELLY_MERGE (modules/delly/merge.nf) must not write an empty or partial merged VCF when `bcftools concat` fails.

The process pipes `bcftools concat | bcftools sort`; without pipefail a failing concat left an empty or partial file and the run
went on. It now runs under pipefail and checks that the output holds every input record. Real bcftools, run under Nextflow.
"""
import glob
import os
import shutil
import subprocess

import pytest

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
HARNESS = os.path.join(REPO, "tests", "fixtures", "delly_merge_proc.nf")


BCF_IMG = "quay.io/biocontainers/bcftools:1.21--h8b25389_0"


def _host_bcftools_dir():
    """A bcftools new enough for `view -O b`/`concat -a`, with bgzip and tabix on PATH."""
    for cand in [shutil.which("bcftools")] + sorted(glob.glob(os.path.expanduser("~/miniconda3/envs/*/bin/bcftools"))):
        if not cand:
            continue
        out = subprocess.run([cand, "--version"], capture_output=True, text=True).stdout.split()
        try:
            ver = tuple(int(x) for x in out[1].split("."))
        except (IndexError, ValueError):
            continue
        if ver >= (1, 15) and shutil.which("bgzip") and shutil.which("tabix"):
            return os.path.dirname(cand)
    return None


def _docker_user():
    info = subprocess.run(["docker", "info"], capture_output=True, text=True).stdout.lower()
    return "0:0" if "rootless" in info else f"{os.getuid()}:{os.getgid()}"


def _bcftools_dir(tmp_path):
    """Host bcftools if recent, else a wrapper that runs the pipeline's bcftools image (bgzip and tabix from the host)."""
    d = _host_bcftools_dir()
    if d:
        return d
    if shutil.which("docker") and shutil.which("bgzip") and shutil.which("tabix") and \
            subprocess.run(["docker", "image", "inspect", BCF_IMG], capture_output=True).returncode == 0:
        w = tmp_path / "wrapbin"
        w.mkdir(exist_ok=True)
        real_docker = shutil.which("docker")        # absolute: another test puts a fake `docker` first on PATH
        (w / "bcftools").write_text(f'#!/bin/bash\nexec {real_docker} run --rm -i --user {_docker_user()} -v {tmp_path}:{tmp_path} -w "$PWD" {BCF_IMG} bcftools "$@"\n')
        (w / "bcftools").chmod(0o755)
        return str(w)
    return None


needs = pytest.mark.skipif(shutil.which("nextflow") is None or shutil.which("java") is None,
                           reason="nextflow or java not available")

HDR = ("##fileformat=VCFv4.2\n##FILTER=<ID=PASS,Description=\"p\">\n##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"t\">\n"
       "##INFO=<ID=END,Number=1,Type=Integer,Description=\"e\">\n##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">\n"
       "##contig=<ID=chr1,length=1000000>\n")


def _vcf(path, sample, records):
    path.write_text(HDR + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + sample + "\n" + "".join(records))


def _prepare_and_run(tmp_path, names, truncating_concat=False, harness=HARNESS):
    """Five delly inputs as real BCF (delly writes BCF under a .vcf name), then the DELLY_MERGE process under Nextflow."""
    bdir = _bcftools_dir(tmp_path)
    if bdir is None:
        pytest.skip("no recent bcftools (host or docker image)")
    for i, t in enumerate(["DEL", "INS", "INV", "DUP", "BND"]):
        recs = [f"chr1\t{1000 + 100 * i + k}\t{t}{k}\tN\t<{t}>\t.\tPASS\tSVTYPE={t};END={5000 + k}\tGT\t0/1\n" for k in range(3)]
        _vcf(tmp_path / f"{t}.txt", names.get(t, "S1"), recs)
        # an output name ending in .vcf makes bcftools write text whatever -O says, so write .bcf and rename (delly's own naming)
        subprocess.run([os.path.join(bdir, "bcftools"), "view", "-O", "b", "-o", str(tmp_path / f"{t}.bcf"), str(tmp_path / f"{t}.txt")], check=True)
        os.replace(tmp_path / f"{t}.bcf", tmp_path / f"S1.delly.{t}.vcf")
    if truncating_concat:
        # a concat that dies mid-stream after writing a header and a few records (what a pipe without pipefail would not notice)
        shim = tmp_path / "shim"
        shim.mkdir(exist_ok=True)
        (shim / "bcftools").write_text(f'#!/bin/bash\nif [ "$1" = concat ]; then {os.path.join(bdir, "bcftools")} "$@" | head -n 12; exit 1; fi\nexec {os.path.join(bdir, "bcftools")} "$@"\n')
        (shim / "bcftools").chmod(0o755)
        bdir = str(shim)
    env = dict(os.environ, PATH=bdir + os.pathsep + os.environ["PATH"], NXF_OFFLINE="true", NXF_ANSI_LOG="false")
    return subprocess.run(["nextflow", "run", harness, "--dir", str(tmp_path), "--outdir", str(tmp_path / "o"), "-work-dir", str(tmp_path / "w")],
                          cwd=tmp_path, env=env, capture_output=True, text=True, timeout=300)


@needs
def test_merge_keeps_every_record_when_inputs_agree(tmp_path):
    r = _prepare_and_run(tmp_path, {})
    assert r.returncode == 0, r.stdout + r.stderr
    assert "OUT S1.delly.sv.vcf.gz" in r.stdout


@needs
def test_merge_fails_when_concat_fails(tmp_path):
    """INV input with another sample name: index succeeds, `bcftools concat` fails; the process must fail, not publish an empty VCF."""
    r = _prepare_and_run(tmp_path, {"INV": "OTHER"})
    assert r.returncode != 0
    assert "OUT S1.delly.sv.vcf.gz" not in r.stdout


@needs
def test_merge_fails_when_concat_dies_after_writing_part_of_the_output(tmp_path):
    """The silent case: concat writes a header and some records, then fails; `bcftools sort` is happy with that. Needs pipefail."""
    r = _prepare_and_run(tmp_path, {}, truncating_concat=True)
    assert r.returncode != 0
    assert "OUT S1.delly.sv.vcf.gz" not in r.stdout
