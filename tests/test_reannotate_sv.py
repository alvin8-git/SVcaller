"""bin/reannotate_sv.sh must take its image tags from the repo config (no drifting copy), mirror the pipeline's commands,
refuse unsafe invocations (stale OUTDIR, raw BAM for the depth check, unstated SV_PON) and write provenance."""
import json
import os
import re
import subprocess

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SCRIPT = os.path.join(REPO, "bin", "reannotate_sv.sh")


def _read(*p):
    with open(os.path.join(REPO, *p)) as fh:
        return fh.read()


def _run(*args):
    return subprocess.run(["bash", SCRIPT, *args], capture_output=True, text=True)


def test_images_come_from_repo_config():
    out = _run("--print-images")
    assert out.returncode == 0
    got = dict(l.split("=", 1) for l in out.stdout.split())
    assert got["annotsv"] in _read("conf", "docker.config") and got["samtools"] in _read("conf", "docker.config")
    assert got["utils"] in _read("nextflow.config")
    assert got["annotsv"] == re.search(r"container '([^']*annotsv[^']*)'", _read("modules", "annotsv", "annotate.nf")).group(1)
    assert got["svpon"] == re.search(r"container '([^']*annotsv[^']*)'", _read("modules", "sv_pon", "annotate.nf")).group(1)


def test_no_hardcoded_image_and_same_commands():
    s = _read("bin", "reannotate_sv.sh")
    code = "\n".join(l for l in s.splitlines() if not l.lstrip().startswith("#"))
    assert "quay.io" not in code and "svcaller/utils" not in code
    nf = _read("modules", "annotsv", "annotate.nf")
    for flag in ("-genomeBuild GRCh38", "-SVminSize 50", "-tx ENSEMBL", "-annotationMode both"):
        assert flag in nf and flag in code
    for step in ("sv_af_filter.py", "caller_consensus.py"):
        assert step in nf and step in code
    assert "depth_check.py" in _read("modules", "depth", "depth_check.nf") and "depth_check.py" in code
    pon = _read("modules", "sv_pon", "annotate.nf")
    for frag in ("bedtools intersect", "-u -f 0.5 -r -wa", 'SV_PON;'):
        assert frag in pon and frag in code
    assert "filter_chroms.sh" in _read("modules", "samtools", "filter_chroms.nf") and "filter_chroms.sh" in code


def test_usage_error_is_2_and_tag_parse_failure_is_3(tmp_path):
    assert _run().returncode == 2
    # tag-parse failure: a copy of the script in a repo layout without conf/ must exit 3, not 2
    (tmp_path / "bin").mkdir()
    cp = tmp_path / "bin" / "reannotate_sv.sh"
    cp.write_text(open(SCRIPT).read())
    assert subprocess.run(["bash", str(cp), "--print-images"], capture_output=True).returncode == 3


def _inputs(tmp_path):
    for n in ("a.vcf.gz", "b.bam", "b.bam.bai", "p.bed", "r.bam", "r.bam.bai", "r.fai"):
        (tmp_path / n).write_text("x")
    db = tmp_path / "Annotations_Human"
    db.mkdir()
    return db


def test_stale_outdir_refused(tmp_path):
    db = _inputs(tmp_path)
    out = tmp_path / "out"
    out.mkdir()
    (out / "S.annotated.tsv").write_text("stale")
    r = _run("--annotsv-db", str(db), "--validated-bam", str(tmp_path / "b.bam"), "--no-sv-pon", "S", str(tmp_path / "a.vcf.gz"), str(out))
    assert r.returncode == 2 and "not empty" in r.stderr
    assert (out / "S.annotated.tsv").read_text() == "stale"


def test_raw_bam_alone_and_unstated_sv_pon_refused(tmp_path):
    db = _inputs(tmp_path)
    v, out = str(tmp_path / "a.vcf.gz"), str(tmp_path / "o")
    r = _run("--annotsv-db", str(db), "--raw-bam", str(tmp_path / "r.bam"), "--no-sv-pon", "S", v, out)
    assert r.returncode == 2 and "validated" in r.stderr
    r = _run("--annotsv-db", str(db), "--validated-bam", str(tmp_path / "b.bam"), "S", v, out)
    assert r.returncode == 2 and "sv-pon" in r.stderr


def test_options_accepted_after_positionals(tmp_path):
    db = _inputs(tmp_path)
    r = _run("S", str(tmp_path / "a.vcf.gz"), str(tmp_path / "o"), "--validated-bam", str(tmp_path / "b.bam"), "--no-sv-pon", "--annotsv-db", str(db / "x"))
    assert "Annotations_Human" in r.stderr  # parsed the option after the positionals, then rejected the bad db name


def test_every_variable_in_the_final_echo_is_assigned():
    """`set -u` aborted the script on the final echo ($COMMIT was never assigned) after all outputs were written."""
    import re
    src = open(os.path.join(REPO, "bin", "reannotate_sv.sh")).read()
    last = [l for l in src.splitlines() if l.startswith('echo "OK ')][-1]
    for var in set(re.findall(r"\$([A-Za-z_][A-Za-z0-9_]*)", last)):
        assert re.search(rf"(^|[\s;(]){var}=", src.replace(last, "")), f"${var} is used in the final echo but never assigned"
