"""Short same-strand pair filter for the Delly INV step (bin/inv_pair_filter.sh, modules/delly/inv_filter.nf).

Real samtools, small synthetic BAMs; the process itself is run under Nextflow when nextflow is installed. Asserted: the rate counts primary
pairs only, the filter removes every short same-strand record of any kind (primary, supplementary, secondary) and keeps duplicates,
MAPQ0 reads, and supplementary records of large events or with a mate elsewhere; a normal sample is measured, not flagged, its INV input is the input; measure-only modes
still hand the INV step a BAM (process level too); a samtools failure aborts; contigs named 2 or chr2 both work, neither aborts;
indexes of either kind; the insert cut-off is one value; provenance rejects another run's record; only INV reads the filter output.
"""
import json
import os
import re
import shutil
import stat
import subprocess
import sys

import pytest

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SCRIPT = os.path.join(REPO, "bin", "inv_pair_filter.sh")
sys.path.insert(0, os.path.join(REPO, "bin"))
needs = pytest.mark.skipif(shutil.which("samtools") is None, reason="samtools not on PATH")

SEQ, QUAL = "A" * 50, "I" * 50


def _make_bam(tmp_path, name, n_short=0, chrom="chr2", extra=False, tl_short=300, index="bai", n_contigs=0):
    """3000 proper FR pairs, n_short FF pairs (insert tl_short, MAPQ 60). extra=True adds, FF: 20 pairs with MAPQ 0, 20 duplicate-flagged
    pairs, 20 supplementary and 20 secondary records of insert 300, 20 supplementary records of insert 5000, 20 supplementary records
    whose mate is on another chromosome, 20 supplementary records with TLEN 0, 10 pairs of insert 800, 10 of 1200."""
    recs = []

    def rec(nm, p, mp, flag, tl, mq=60, rnext="="):
        recs.append((p, f"{nm}\t{flag}\t{chrom}\t{p}\t{mq}\t50M\t{rnext}\t{mp}\t{tl}\t{SEQ}\t{QUAL}"))

    def pair(nm, p, mp, f1, f2, tl, mq=60):
        rec(nm, p, mp, f1, tl, mq)
        rec(nm, mp, p, f2, -tl, mq)
    for i in range(3000):
        pair(f"n{i}", 1000 + i * 100, 1250 + i * 100, 99, 147, 300)
    for i in range(n_short):
        pair(f"s{i}", 400000 + i * 100, 400250 + i * 100, 65, 129, tl_short)
    if extra:
        for i in range(20):
            pair(f"q{i}", 500000 + i * 100, 500250 + i * 100, 65, 129, 300, mq=0)
            pair(f"d{i}", 520000 + i * 100, 520250 + i * 100, 65 + 1024, 129 + 1024, 300)
            rec(f"u{i}", 540000 + i * 100, 540250 + i * 100, 65 + 2048, 300)       # supplementary FF record
            rec(f"x{i}", 560000 + i * 100, 560250 + i * 100, 65 + 256, 300)        # secondary FF record
            rec(f"v{i}", 620000 + i * 100, 625000 + i * 100, 65 + 2048, 5000)      # supplementary FF record of a LARGE event: kept
            rec(f"w{i}", 640000 + i * 100, 100 + i, 65 + 2048, 0, rnext="chrOther")  # supplementary FF record, mate on another chromosome: kept
            rec(f"z{i}", 660000 + i * 100, 660250 + i * 100, 65 + 2048, 0)           # supplementary FF record with TLEN 0 (bwa style): kept
        for i in range(10):
            pair(f"m{i}", 580000 + i * 100, 580700 + i * 100, 65, 129, 800)
            pair(f"g{i}", 600000 + i * 100, 601100 + i * 100, 65, 129, 1200)
    sam = tmp_path / f"{name}.sam"
    sam.write_text(f"@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:{chrom}\tLN:1000000\n@SQ\tSN:chrOther\tLN:1000000\n" + "".join(f"@SQ\tSN:chrUn_alt{i}\tLN:1000\n" for i in range(n_contigs)) + "\n".join(r for _, r in sorted(recs)) + "\n")
    bam = tmp_path / f"{name}.bam"
    subprocess.run(["samtools", "view", "-b", "-o", str(bam), str(sam)], check=True)
    if index:
        subprocess.run(["samtools", "index"] + (["-c"] if index == "csi" else []) + [str(bam)], check=True)
    return bam


def _run(tmp_path, bam, thr, env_extra=None, path=None):
    out = tmp_path / "out"
    out.mkdir(exist_ok=True)
    env = dict(os.environ, INV_PAIR_FRAC="1", **(env_extra or {}))
    if path:
        env["PATH"] = path
    r = subprocess.run(["bash", SCRIPT, "S1", str(bam), "inv_input.bam", str(thr), "2"], cwd=out, env=env,
                       capture_output=True, text=True, timeout=120)
    return r, out


def _reads(bam):
    return int(subprocess.run(["samtools", "view", "-c", str(bam)], capture_output=True, text=True, check=True).stdout)


def _names(bam):
    t = subprocess.run(["samtools", "view", str(bam)], capture_output=True, text=True, check=True).stdout
    return [l.split("\t")[0] for l in t.splitlines()]


@needs
def test_normal_sample_is_measured_not_flagged_and_input_untouched(tmp_path):
    bam = _make_bam(tmp_path, "norm", n_short=3)
    r, out = _run(tmp_path, bam, 1000, {"INV_RUN_ID": "run-1"})
    assert r.returncode == 0, r.stderr
    j = json.load(open(out / "S1.inv_filter.json"))
    assert j["flagged"] is False and j["filtered"] is False and j["inversions_under_1kb_not_assessed"] is False
    assert 90 < j["rate_per_100k_pairs"] < 110 and j["threshold_per_100k_pairs"] == 1000
    assert j["run_id"] == "run-1" and j["input_bam"] == str(bam.resolve()) and j["generated_utc"].endswith("Z")
    assert os.path.islink(out / "inv_input.bam") and os.path.realpath(out / "inv_input.bam") == str(bam.resolve())
    assert os.path.exists(out / "inv_input.bam.bai")
    rows = (out / "S1.inv_filter.tsv").read_text().splitlines()
    assert rows[0].split("\t")[:5] == ["sample", "rate_per_100k_pairs", "threshold_per_100k_pairs", "filtered", "inversions_under_1kb_not_assessed"]
    assert rows[1].split("\t")[3:5] == ["no", "no"]


@needs
def test_filter_removes_the_short_records_of_any_kind_and_keeps_the_rest(tmp_path):
    bam = _make_bam(tmp_path, "aff", n_short=300, extra=True)
    r, out = _run(tmp_path, bam, 1000)
    assert r.returncode == 0, r.stderr
    j = json.load(open(out / "S1.inv_filter.json"))
    assert j["flagged"] is True and j["filtered"] is True and j["inversions_under_1kb_not_assessed"] is True
    assert "inversions under about 1 kb not assessed" in j["text"]
    assert not os.path.islink(out / "inv_input.bam") and os.path.exists(out / "inv_input.bam.bai")
    counted = j["measured_on"]["short_same_strand_records"]
    assert counted == 2 * (300 + 10)                                   # the RATE counts primary pairs only: 300 short + 10 of insert 800
    # the FILTER also drops the 20 supplementary and 20 secondary records of insert 300
    assert _reads(out / "inv_input.bam") == _reads(bam) - counted - 40
    kept = _names(out / "inv_input.bam")
    assert not [x for x in kept if re.fullmatch(r"(s|m|u|x)\d+", x)]                    # primary short, insert 800, supplementary, secondary: gone
    assert len([x for x in kept if re.fullmatch(r"g\d+", x)]) == 20                  # insert 1200: kept
    assert len([x for x in kept if re.fullmatch(r"q\d+", x)]) == 40                  # MAPQ0 pairs: kept
    assert len([x for x in kept if re.fullmatch(r"d\d+", x)]) == 40                  # duplicate-flagged pairs: kept
    assert len([x for x in kept if re.fullmatch(r"v\d+", x)]) == 20                  # supplementary record of a LARGE event (insert 5000): kept
    assert len([x for x in kept if re.fullmatch(r"w\d+", x)]) == 20                  # supplementary record, mate on another chromosome: kept
    assert len([x for x in kept if re.fullmatch(r"z\d+", x)]) == 20                  # supplementary record with TLEN 0: kept (never removed at TLEN 0)
    assert j["removed_records"] == {"primary": 620, "supplementary": 20, "secondary": 20, "total": 660}   # by type, in the record
    assert j["removed_records"]["primary"] == counted                  # one definition: the rate's count and the filter's primary removals are the same
    tsv = (out / "S1.inv_filter.tsv").read_text().splitlines()
    assert tsv[0].split("\t")[-3:] == ["removed_primary", "removed_supplementary", "removed_secondary"] and tsv[1].split("\t")[-3:] == ["620", "20", "20"]
    assert (out / "S1.inv_filter.tsv").read_text().splitlines()[1].split("\t")[3:5] == ["yes", "yes"]


@needs
def test_insert_cutoff_is_one_value_for_measure_and_filter(tmp_path):
    bam = _make_bam(tmp_path, "aff", n_short=300, tl_short=300)
    r, out = _run(tmp_path, bam, 1000, {"INV_PAIR_MAXINS": "200"})        # 300 > 200: neither counted nor removed
    j = json.load(open(out / "S1.inv_filter.json"))
    assert r.returncode == 0 and j["measured_on"]["max_insert"] == 200 and j["measured_on"]["short_same_strand_records"] == 0
    assert j["filtered"] is False and _reads(out / "inv_input.bam") == _reads(bam)
    shutil.rmtree(out)
    r, out = _run(tmp_path, bam, 1000, {"INV_PAIR_MAXINS": "300"})        # 300 <= 300: counted and removed, same number
    j = json.load(open(out / "S1.inv_filter.json"))
    assert j["measured_on"]["short_same_strand_records"] == 600 and j["filtered"] is True
    assert _reads(out / "inv_input.bam") == _reads(bam) - 600
    src = open(SCRIPT).read()
    assert len(re.findall(r"\b1000\b", re.sub(r"#.*", "", src))) == 1      # the one default; no second literal in the filter expression


@needs
@pytest.mark.parametrize("thr,env", [(0, None), (1000, {"INV_PAIR_MEASURE_ONLY": "1"})])
def test_measure_only_hands_the_input_on_and_never_filters(tmp_path, thr, env):
    bam = _make_bam(tmp_path, "aff", n_short=300)
    r, out = _run(tmp_path, bam, thr, env)
    assert r.returncode == 0, r.stderr
    j = json.load(open(out / "S1.inv_filter.json"))
    assert j["filtered"] is False and j["rate_per_100k_pairs"] > 5000
    assert os.path.islink(out / "inv_input.bam") and os.path.exists(out / "inv_input.bam.bai")     # the INV step still gets a BAM
    assert _reads(out / "inv_input.bam") == _reads(bam)


@needs
@pytest.mark.skipif(shutil.which("nextflow") is None or shutil.which("java") is None, reason="nextflow/java not available")
@pytest.mark.parametrize("thr,link", [(0, "link"), (1000, "file")])
def test_process_emits_a_bam_in_every_mode_under_nextflow(tmp_path, thr, link):
    """The process declares inv_input.bam as an output, so measure-only mode must write one (it did not, and failed SV_CALLING)."""
    bam = _make_bam(tmp_path, "aff", n_short=300)
    env = dict(os.environ, PATH=os.path.join(REPO, "bin") + os.pathsep + os.environ["PATH"], INV_PAIR_FRAC="1",
               NXF_OFFLINE="true", NXF_ANSI_LOG="false")
    r = subprocess.run(["nextflow", "run", os.path.join(REPO, "tests", "fixtures", "inv_filter_proc.nf"), "--bam", str(bam), "--idx", ".bai",
                        "--outdir", str(tmp_path / "pub"), "--inv_pair_threshold", str(thr), "-work-dir", str(tmp_path / "work")],
                       cwd=tmp_path, env=env, capture_output=True, text=True, timeout=300)
    assert r.returncode == 0, r.stdout + r.stderr
    assert f"OUT S1.inv_input.bam S1.inv_input.bam.bai" in r.stdout
    assert os.path.exists(tmp_path / "pub" / "S1" / "S1.inv_filter.tsv") and os.path.exists(tmp_path / "pub" / "S1" / "S1.inv_filter.json")
    assert not list((tmp_path / "pub").rglob("*.bam"))                              # the BAM is never published


@needs
def test_samtools_failure_mid_stream_aborts(tmp_path):
    bam = _make_bam(tmp_path, "norm", n_short=3)
    real = shutil.which("samtools")
    fake = tmp_path / "fakebin"
    fake.mkdir()
    (fake / "samtools").write_text(
        f'#!/bin/bash\nif [ "$2" = -H ]; then exec {real} "$@"; fi\n'
        'echo -e "r1\\t99\\tchr2\\t1000\\t60\\t50M\\t=\\t1250\\t300\\tAAAA\\tIIII"\necho partial >&2\nexit 1\n')
    (fake / "samtools").chmod(0o755)
    r, out = _run(tmp_path, bam, 1000, path=f"{fake}{os.pathsep}{os.environ['PATH']}")
    assert r.returncode != 0 and not (out / "S1.inv_filter.json").exists()


@needs
def test_region_comes_from_the_header(tmp_path):
    bam = _make_bam(tmp_path, "nochr", n_short=3, chrom="2")
    r, out = _run(tmp_path, bam, 1000)
    assert r.returncode == 0, r.stderr
    assert json.load(open(out / "S1.inv_filter.json"))["measured_on"]["region"] == "2"
    bad = _make_bam(tmp_path, "weird", n_short=3, chrom="contigX")
    shutil.rmtree(out)
    r, out = _run(tmp_path, bad, 1000)
    assert r.returncode == 3 and "neither contig chr2 nor 2" in r.stderr and not (out / "S1.inv_filter.json").exists()


@needs
def test_region_lookup_survives_a_header_with_thousands_of_contigs(tmp_path):
    """Real hg38 BAMs carry 3,366 contigs; `grep -q` on that list closed the pipe early and pipefail aborted every real sample."""
    bam = _make_bam(tmp_path, "alts", n_short=3, n_contigs=6000)
    r, out = _run(tmp_path, bam, 1000)
    assert r.returncode == 0, r.stderr
    assert json.load(open(out / "S1.inv_filter.json"))["measured_on"]["region"] == "chr2"


@needs
def test_index_handling_is_loud_and_covers_csi(tmp_path):
    csi = _make_bam(tmp_path, "csi", n_short=3, index="csi")
    r, out = _run(tmp_path, csi, 1000)
    assert r.returncode == 0, r.stderr
    assert os.path.exists(out / "inv_input.bam.csi") and not os.path.exists(out / "inv_input.bam.bai")
    shutil.rmtree(out)
    none = _make_bam(tmp_path, "noidx", n_short=3, index=None)
    # no index beside the input: region view fails loud (samtools needs one), not hidden
    r, out = _run(tmp_path, none, 1000)
    assert r.returncode != 0 and not (out / "S1.inv_filter.json").exists()
    assert "|| true" not in re.sub(r"#.*", "", open(SCRIPT).read()) and "2>/dev/null" not in open(SCRIPT).read()


def test_one_geometry_definition_serves_rate_and_filter():
    """The rate and the filter are built from the same two shell variables, so they cannot drift apart."""
    src = re.sub(r"(?m)^\s*#.*$", "", open(SCRIPT).read())
    assert src.count("flag.reverse && flag.mreverse") == 1 and src.count("tlen>=1") == 1 and src.count("ELIG=") == 1
    assert src.count("$GEO") >= 2 and src.count("$ELIG") >= 3


def test_provenance_takes_only_this_runs_record(tmp_path):
    import write_provenance as wp
    d = tmp_path / "S1"
    d.mkdir()
    rec = {"sample": "S1", "run_id": "run-1", "filtered": True, "rate_per_100k_pairs": 3898.0}
    (d / "S1.inv_filter.json").write_text(json.dumps(rec))
    q = lambda i, c: "1"
    def prov(run_id, sample="S1"):
        return json.load(open(wp.write(str(tmp_path), sample, "/r.fa", {}, querier=q, state=("v", "c"), run_id=run_id)))
    assert prov("run-1")["inv_filter"]["rate_per_100k_pairs"] == 3898.0
    assert prov("run-2")["inv_filter"]["status"].startswith("not run") and "another run" in prov("run-2")["inv_filter"]["status"]
    assert prov("run-1", "S2")["inv_filter"]["status"].startswith("not run: no record")          # no record at all
    assert prov(None)["inv_filter"]["filtered"] is True                                              # manual use: any record
    assert "inv_filter" not in prov(None, "S3")


def test_only_inv_reads_the_filter_output():
    src = open(os.path.join(REPO, "subworkflows", "sv_calling.nf")).read()
    assert re.search(r"INV_PAIR_FILTER\(\s*ch_validated_bam\s*\)", src)
    assert re.search(r"Channel\.from\(\['BND', 'DEL', 'INS', 'DUP'\]\)", src)                    # the four others: full BAM
    assert re.search(r"INV_PAIR_FILTER\.out\.bam\.map \{ meta, bam, bai -> \[meta, bam, bai, 'INV',", src)
    assert "'INV'" not in src.split("Channel.from(['BND', 'DEL', 'INS', 'DUP'])")[1].split("INV_PAIR_FILTER.out.bam")[0]
    assert "--run-id" in open(os.path.join(REPO, "main.nf")).read()
