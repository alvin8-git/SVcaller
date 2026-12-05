"""Folding a re-run delly INV result into a published merged VCF (bin/fold_delly_inv_core.sh).

A fake `jasmine` on PATH stands in for the real one (the real tool was run in its container, see
docs/CHANGES.md). What is asserted: the new INV records enter with the Manta,Delly SUPP_VEC of width 2 and
sort among the existing ones; the Delly pre-filter (PASS, canonical chromosome) and the single-caller
> 10 kb rule match the pipeline's; every existing record is kept byte for byte; the script refuses a merged
VCF that already holds INV, a duplicate ID, an undeclared INFO key; the two awk programs equal the ones in
modules/jasmine/merge.nf.
"""
import gzip
import os
import re
import shutil
import stat
import subprocess

import pytest

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CORE = os.path.join(REPO, "bin", "fold_delly_inv_core.sh")
pytestmark = pytest.mark.skipif(shutil.which("bgzip") is None or shutil.which("tabix") is None,
                                reason="bgzip/tabix not on PATH")

HDR = ("##fileformat=VCFv4.2\n##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"t\">\n"
       "##INFO=<ID=SVLEN,Number=1,Type=Integer,Description=\"l\">\n##INFO=<ID=END,Number=1,Type=Integer,Description=\"e\">\n"
       "##INFO=<ID=SUPP,Number=1,Type=String,Description=\"s\">\n##INFO=<ID=SUPP_VEC,Number=1,Type=String,Description=\"v\">\n"
       "##INFO=<ID=CIPOS,Number=2,Type=Integer,Description=\"c\">\n"
       "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">\n##SVcaller_callers=Manta,Delly\n"
       "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n")


def _gz(path, text):
    with gzip.open(path, "wt") as fh:
        fh.write(text)


# fake jasmine: second file of file_list, SUPP/SUPP_VEC appended as the real one does for a Delly-only record
FAKE_JASMINE = r'''#!/bin/sh
for a in "$@"; do case $a in file_list=*) fl=${a#file_list=};; out_file=*) of=${a#out_file=};; esac; done
d=$(sed -n 2p "$fl")
awk 'BEGIN{OFS="\t"} /^#/{print;next} {$8=$8";SUPP=1;SUPP_VEC=01;STRANDS=++"; print}' "$d" > "$of"
'''


def _run(tmp_path, merged_records, delly_records, merged_hdr=HDR):
    bindir = tmp_path / "fakebin"
    bindir.mkdir(exist_ok=True)
    j = bindir / "jasmine"
    j.write_text(FAKE_JASMINE)
    j.chmod(j.stat().st_mode | stat.S_IEXEC)
    _gz(tmp_path / "m.vcf.gz", merged_hdr + merged_records)
    dhdr = ("##fileformat=VCFv4.2\n##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"t\">\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n")
    _gz(tmp_path / "d.vcf.gz", dhdr + delly_records)
    env = dict(os.environ, PATH=f"{bindir}:{os.environ['PATH']}")
    return subprocess.run(["bash", CORE, "S1", "m.vcf.gz", "d.vcf.gz", "out.vcf.gz", "ref.fa"],
                          cwd=tmp_path, env=env, capture_output=True, text=True, timeout=60)


DEL = "chr1\t1000\tDEL001\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=2000;SVLEN=-1000;SUPP=2;SUPP_VEC=11;STRANDS=??\tGT\t0/1\n"
TRA = "chr3\t500\tBND001\tN\tN[chr5:100[\t.\tPASS\tSVTYPE=TRA;SUPP=1;SUPP_VEC=10;STRANDS=??\tGT\t0/1\n"


def inv(chrom, pos, end, i, flt="PASS", extra="DR=3;PE=9", fmt="GT:GL", gt="0/1:-1,-2"):
    return (f"{chrom}\t{pos}\tINV{i:03d}\tN\t<INV>\t90\t{flt}\tSVTYPE=INV;END={end};{extra}\t{fmt}\t{gt}\n")


def _records(path):
    return [l for l in gzip.open(path, "rt").read().splitlines() if not l.startswith("#")]


def test_inv_records_enter_with_two_bit_supp_vec_and_sorted(tmp_path):
    r = _run(tmp_path, DEL + TRA, inv("chr2", 5000, 9000, 1) + inv("chr1", 1500, 3000, 2))
    assert r.returncode == 0, r.stderr
    rows = _records(tmp_path / "out.vcf.gz")
    assert [x.split("\t")[2] for x in rows] == ["DEL001", "INV002", "INV001", "BND001"]  # chr1, chr1, chr2, chr3
    new = [x for x in rows if "INV" in x.split("\t")[2]]
    assert all("SUPP_VEC=01" in x and x.split("\t")[8] == "GT" and x.split("\t")[9] == "0/1" for x in new)
    keys = {k.split("=")[0] for x in new for k in x.split("\t")[7].split(";")}
    assert keys == {"SVTYPE", "END", "SUPP", "SUPP_VEC", "STRANDS"}                      # INFO cut to the pipeline's keep list
    assert "folded_inv_records=2" in r.stdout
    assert os.path.exists(tmp_path / "out.vcf.gz.tbi")
    old = [DEL.rstrip("\n"), TRA.rstrip("\n")]
    assert all(o in rows for o in old)                                       # existing records untouched
    hdr = gzip.open(tmp_path / "out.vcf.gz", "rt").read().split("\n#CHROM")[0]
    assert "##SVcaller_callers=Manta,Delly" in hdr



def test_prefilter_and_single_caller_large_rule(tmp_path):
    recs = (inv("chr1", 1, 500, 1, flt="LowQual") + inv("chrUn_x", 1, 500, 2) + inv("chr1", 100, 20000, 3, extra="SVLEN=19900")   # >10 kb, one caller: dropped
            + inv("chr1", 200, 9000, 4, extra="SVLEN=8800"))
    r = _run(tmp_path, DEL, recs)
    assert r.returncode == 0, r.stderr
    ids = [x.split("\t")[2] for x in _records(tmp_path / "out.vcf.gz")]
    assert "INV004" in ids and not {"INV001", "INV002", "INV003"} & set(ids)


def test_no_passing_calls_leaves_the_merged_records_unchanged(tmp_path):
    r = _run(tmp_path, DEL + TRA, inv("chr1", 1, 500, 1, flt="LowQual"))
    assert r.returncode == 0, r.stderr
    assert _records(tmp_path / "out.vcf.gz") == [DEL.rstrip("\n"), TRA.rstrip("\n")]
    assert "folded_inv_records=0" in r.stdout


def test_refuses_merged_vcf_with_existing_inv(tmp_path):
    r = _run(tmp_path, inv("chr1", 5, 900, 9).replace("DR=3;PE=9", "SUPP=1"), inv("chr1", 100, 900, 1))
    assert r.returncode == 1 and "already holds 1 INV records" in r.stderr and not (tmp_path / "out.vcf.gz").exists()


def test_refuses_duplicate_id(tmp_path):
    clash = DEL.replace("DEL001", "INV001")
    r = _run(tmp_path, clash, inv("chr1", 100, 900, 1))
    assert r.returncode == 1 and "ID already exists" in r.stderr and not (tmp_path / "out.vcf.gz").exists()


def test_info_key_unused_by_merged_vcf_aborts(tmp_path):
    r = _run(tmp_path, DEL.replace(";STRANDS=??", ""), inv("chr1", 100, 900, 1))     # STRANDS neither declared nor on any record
    assert r.returncode == 1 and "not used by the merged VCF: STRANDS" in r.stderr and not (tmp_path / "out.vcf.gz").exists()


def _awk_blocks(text):
    return [re.sub(r"\\\\", r"\\", re.sub(r"\s+", " ", b)) for b in re.findall(r"awk (?:-v [^']*)?'(.*?)'", text, re.S)]


def test_awk_programs_match_jasmine_merge_module():
    core = open(CORE).read()
    nf = open(os.path.join(REPO, "modules", "jasmine", "merge.nf")).read()
    nf_norm = re.sub(r"\\\\", r"\\", re.sub(r"\\(\$)", r"\1", nf))        # undo Nextflow's \$ and \\ escapes
    nf_norm = re.sub(r"\s+", " ", nf_norm.replace('\\"', '"'))
    assert len(_awk_blocks(core)) == 2          # not vacuous: the Delly pre-filter and the post-merge filter
    for blk in _awk_blocks(core):
        norm = re.sub(r"\s+", " ", blk.replace('\\"', '"'))
        assert norm in nf_norm, "awk program in fold_delly_inv_core.sh differs from modules/jasmine/merge.nf:\n" + blk[:200]


DRIVER = os.path.join(REPO, "bin", "fold_delly_inv.sh")
GATK_IMG = "broadinstitute/gatk:4.5.0.0"
JAS_IMG = "quay.io/biocontainers/jasminesv:1.1.5--hdfd78af_0"
BCF_IMG = "quay.io/biocontainers/bcftools:1.21--h8b25389_0"


def _docker_has(*images):
    if shutil.which("docker") is None:
        return False
    return all(subprocess.run(["docker", "image", "inspect", i], capture_output=True).returncode == 0 for i in images)


needs_docker = pytest.mark.skipif(not _docker_has(GATK_IMG, JAS_IMG, BCF_IMG) or shutil.which("bgzip") is None or shutil.which("tabix") is None,
                                  reason="docker images (gatk, jasmine, bcftools) not available")

VHDR = ("##fileformat=VCFv4.2\n##FILTER=<ID=PASS,Description=\"p\">\n##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"t\">\n"
        "##INFO=<ID=END,Number=1,Type=Integer,Description=\"e\">\n##INFO=<ID=SVLEN,Number=1,Type=Integer,Description=\"l\">\n"
        "##INFO=<ID=SUPP,Number=1,Type=Integer,Description=\"s\">\n##INFO=<ID=SUPP_VEC,Number=1,Type=String,Description=\"v\">\n"
        "##INFO=<ID=STRANDS,Number=1,Type=String,Description=\"x\">\n##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">\n"
        "##contig=<ID=chr1,length=1000000>\n##contig=<ID=chr2,length=1000000>\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n")


def _docker_user():
    """Rootless docker maps container root to the invoking user; a numeric --user would map to an unrelated subuid and cannot write."""
    info = subprocess.run(["docker", "info"], capture_output=True, text=True).stdout.lower()
    return "0:0" if "rootless" in info else f"{os.getuid()}:{os.getgid()}"


def _driver_setup(tmp_path, inv_records):
    """merged VCF with one DEL, a delly INV file as a REAL BCF (made by bcftools in its image), a stand-in fasta."""
    merged = tmp_path / "S1.sv_merged.vcf"
    merged.write_text(VHDR + "chr1\t1000\tDEL001\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=2000;SVLEN=-1000;STARTVARIANCE=0;ENDVARIANCE=0;AVG_LEN=-1000;AVG_START=1000;AVG_END=2000;SUPP_VEC_EXT=11;IDLIST_EXT=a,b;SUPP_EXT=2;SUPP=2;SUPP_VEC=11;SVMETHOD=JASMINE;IDLIST=a,b;STRANDS=??\tGT\t0/1\n")
    subprocess.run(["bgzip", "-f", str(merged)], check=True)
    subprocess.run(["tabix", "-p", "vcf", str(merged) + ".gz"], check=True)
    (tmp_path / "in.vcf").write_text(VHDR + inv_records)     # the BCF below is named .bcf: a .vcf name makes bcftools write text
    subprocess.run(["docker", "run", "--rm", "--user", _docker_user(), "-v", f"{tmp_path}:{tmp_path}", "-w", str(tmp_path), BCF_IMG,
                    "bcftools", "view", "-O", "b", "-o", "delly.bcf", "in.vcf"], check=True, capture_output=True)
    (tmp_path / "ref.fa").write_text(">chr1\nACGT\n")
    return str(merged) + ".gz", str(tmp_path / "delly.bcf"), str(tmp_path / "ref.fa")


def _fold(tmp_path, merged, dinv, fa, env=None, out="out"):
    return subprocess.run(["bash", DRIVER, "S1", merged, dinv, fa, str(tmp_path / out)], capture_output=True, text=True, timeout=600,
                          env=dict(os.environ, OG_DOCKER_USER=f"--user {_docker_user()}", **(env or {})))


@needs_docker
def test_driver_fails_on_a_text_vcf_and_leaves_nothing_behind(tmp_path):
    """The input a failed concatenation once produced: plain text, not BCF. It must abort, and a re-run must not be blocked."""
    merged, _, fa = _driver_setup(tmp_path, "")
    text_vcf = tmp_path / "text.vcf"
    text_vcf.write_text(VHDR + "chr2\t5000\tINV1\tN\t<INV>\t200\tPASS\tSVTYPE=INV;END=9000;SVLEN=4000\tGT\t0/1\n")
    r = _fold(tmp_path, merged, str(text_vcf), fa)
    assert r.returncode != 0
    assert not os.path.exists(tmp_path / "out" / "S1.sv_merged.vcf.gz") and os.listdir(tmp_path / "out") == []     # no partial output, work folder gone
    r2 = _fold(tmp_path, merged, str(text_vcf), fa)                                                                # not blocked by "OUTDIR not empty"
    assert r2.returncode != 0 and "is not empty" not in r2.stderr


@needs_docker
def test_driver_refuses_an_inv_input_without_records_unless_told(tmp_path):
    merged, header_only_bcf, fa = _driver_setup(tmp_path, "")
    r = _fold(tmp_path, merged, header_only_bcf, fa)
    assert r.returncode != 0 and "no records" in r.stderr and os.listdir(tmp_path / "out") == []
    r = _fold(tmp_path, merged, header_only_bcf, fa, env={"FOLD_ALLOW_EMPTY": "1"})           # explicitly marked "no INV calls"
    assert r.returncode == 0, r.stderr
    assert os.path.exists(tmp_path / "out" / "S1.sv_merged.vcf.gz") and "folded_inv_records=0" in r.stdout


@needs_docker
def test_driver_folds_a_real_bcf_end_to_end(tmp_path):
    merged, bcf, fa = _driver_setup(tmp_path, "chr2\t5000\tINV00000001\tN\t<INV>\t200\tPASS\tSVTYPE=INV;END=9000;SVLEN=4000\tGT\t0/1\n")
    r = _fold(tmp_path, merged, bcf, fa)
    assert r.returncode == 0, r.stderr
    assert "folded_inv_records=1" in r.stdout
    rows = [l for l in gzip.open(tmp_path / "out" / "S1.sv_merged.vcf.gz", "rt").read().splitlines() if not l.startswith("#")]
    assert len(rows) == 2 and any("SVTYPE=INV" in x and "SUPP_VEC=01" in x for x in rows)


def test_core_survives_a_merged_vcf_too_big_for_the_pipe_buffer(tmp_path):
    """`zcat | awk ... exit` ended the pipe early; under pipefail the script aborted silently on a real (18,000-record) merged VCF,
    while the small fixtures of the other tests finished before the SIGPIPE could happen."""
    recs = [f"chr1\t{1000 + i}\tDEL{i:06d}\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END={2000 + i};SVLEN=-1000;SUPP=2;SUPP_VEC=11;STRANDS=??\tGT\t0/1\n" for i in range(200000)]
    r = _run(tmp_path, "".join(recs), inv("chr2", 5000, 9000, 1))
    assert r.returncode == 0, r.stdout + r.stderr
    assert "folded_inv_records=1" in r.stdout
