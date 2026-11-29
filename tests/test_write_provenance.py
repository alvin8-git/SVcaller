"""provenance.json writer: schema, 'not reported' fallback, and never-fail guarantees."""
import json
import os
import shutil
import subprocess
import sys

import pytest

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(REPO, "bin"))
import write_provenance as wp  # noqa: E402

KEYS = {"pipeline", "svcaller_commit", "generated_utc", "sample", "reference", "tools", "images"}
STATE = ("v1-3-gabc", "abc123-dirty")


def _q(image, cmd):
    if "delly" in image:
        raise RuntimeError("boom")          # query raises
    if "annotsv" in image:
        return None                          # tool cannot report
    return "9.9.9"


def test_schema_and_not_reported(tmp_path):
    imgs = {"MANTA_CALL": "q/manta:1", "DELLY_CALL_SVTYPE": "q/delly:1", "ANNOTSV": "q/annotsv:1"}
    p = wp.write(str(tmp_path), "S1", "/ref/x.fa", imgs, querier=_q, state=STATE)
    doc = json.load(open(p))
    assert p == str(tmp_path / "S1" / "provenance.json")
    assert KEYS <= set(doc)
    assert doc["svcaller_commit"] == "abc123-dirty" and doc["sample"] == "S1"
    assert doc["reference"] == {"path": "/ref/x.fa"}
    assert doc["tools"]["manta"] == "9.9.9" and doc["images"]["manta"] == "q/manta:1"
    assert doc["tools"]["delly"] == "not reported"
    assert doc["tools"]["annotsv"] == "not reported"
    assert doc["tools"]["gatk"] == "not reported" and doc["images"]["gatk"] == "not reported"
    assert "abc123" not in "".join(doc["tools"].values())  # repo commit never a tool version


def test_main_exit_zero_when_docker_missing(tmp_path, monkeypatch):
    monkeypatch.setenv("PATH", "")
    assert wp.main(["--outdir", str(tmp_path), "--sample", "S2", "--ref-fasta", "/r.fa"]) == 0
    doc = json.load(open(tmp_path / "S2" / "provenance.json"))
    assert KEYS <= set(doc) and set(doc["tools"].values()) == {"not reported"}


def test_unwritable_outdir_does_not_raise(tmp_path):
    f = tmp_path / "afile"
    f.write_text("x")
    assert wp.write(str(f / "sub"), "S3", "/r.fa", {}, querier=_q, state=STATE) is None
    assert wp.main(["--outdir", str(f / "sub"), "--sample", "S3"]) == 0
    assert wp.main([]) == 0  # bad args


GIT = shutil.which("git")
pytestmark_git = pytest.mark.skipif(GIT is None, reason="git not installed")


def _git_env(monkeypatch):
    monkeypatch.setenv("GIT_CONFIG_GLOBAL", os.devnull)
    monkeypatch.setenv("GIT_CONFIG_NOSYSTEM", "1")


def _repo(tmp_path):
    r = tmp_path / "stamp_test"
    (r / "bin").mkdir(parents=True)
    (r / "bin" / "tool.py").write_text("x = 1\n")

    def g(*a):
        subprocess.run(["git", "-C", str(r), "-c", "user.name=t", "-c", "user.email=t@t",
                        "-c", "commit.gpgsign=false", *a], check=True, capture_output=True)
    g("init", "-q"); g("add", "."); g("commit", "-qm", "c")
    return r


def _failing_git(monkeypatch, failing_cmd):
    real = wp.git

    def failing(args):
        if args[0] == failing_cmd:
            raise RuntimeError("boom")
        return real(args)
    monkeypatch.setattr(wp, "git", failing)


@pytestmark_git
def test_stamp_run_output_clean_code_edit_dirty_failure_unverified(tmp_path, monkeypatch):
    _git_env(monkeypatch)
    r = _repo(tmp_path)
    monkeypatch.setattr(wp, "REPO", str(r))
    assert not wp.repo_state()[1].endswith(("-dirty", "-unverified"))
    (r / "results").mkdir()
    (r / "results" / "S.tsv").write_text("out\n")      # untracked run output
    assert not wp.repo_state()[1].endswith("-dirty")
    (r / "bin" / "tool.py").write_text("x = 2\n")      # tracked code edit
    d, c = wp.repo_state()
    assert c.endswith("-dirty") and d.endswith("-dirty")
    _failing_git(monkeypatch, "status")
    d, c = wp.repo_state()
    assert c.endswith("-unverified") and d.endswith("-unverified") and "dirty" not in c


@pytestmark_git
def test_describe_failure_keeps_commit_and_no_git_is_one_string(tmp_path, monkeypatch):
    _git_env(monkeypatch)
    r = _repo(tmp_path)
    monkeypatch.setattr(wp, "REPO", str(r))
    full = wp.git(["rev-parse", "HEAD"])
    _failing_git(monkeypatch, "describe")
    d, c = wp.repo_state()
    assert c == full and d == full[:7]
    _git_env(monkeypatch)
    monkeypatch.setattr(wp, "REPO", str(tmp_path / "nothing"))
    assert wp.repo_state() == (wp.NR, wp.NR) == ("not reported", "not reported")


@pytestmark_git
def test_start_state_kept_and_end_difference_noted(tmp_path, monkeypatch):
    _git_env(monkeypatch)
    r = _repo(tmp_path)
    monkeypatch.setattr(wp, "REPO", str(r))
    start = ("v-start", "a" * 40)
    doc = wp.build("S", "/r.fa", {}, querier=_q, state=start, end_state=("v-end-dirty", "b" * 40 + "-dirty"))
    assert doc["svcaller_commit"] == "a" * 40 and doc["svcaller_commit_at_end"].endswith("-dirty")
    doc = wp.build("S", "/r.fa", {}, querier=_q, state=start, end_state=start)
    assert "svcaller_commit_at_end" not in doc


@pytestmark_git
def test_reannotate_path_uses_shared_stamp(tmp_path, monkeypatch):
    """reannotate_sv.sh calls write_provenance.repo_state(); a failed status is -unverified, never clean."""
    src = open(os.path.join(REPO, "bin", "reannotate_sv.sh")).read()
    assert "write_provenance.repo_state()" in src and "endswith(" not in src and "status --porcelain" not in src
    _git_env(monkeypatch)
    r = _repo(tmp_path)
    monkeypatch.setattr(wp, "REPO", str(r))
    _failing_git(monkeypatch, "status")
    assert wp.repo_state()[1].endswith("-unverified")
