#!/usr/bin/env python3
"""Exercise QL-DM end-to-end in all three bulk modes; synthetic routing, not calibration."""
import csv
import math
import pathlib
import subprocess
import sys
import tempfile

command = sys.argv[1:]
if not command:
    sys.exit("Usage: check_ql_modes.py java -jar target/APAURA.jar (or native executable)")
root = pathlib.Path(__file__).resolve().parents[2]

def rows(path):
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))

def run(mode, sheet, out, test=None):
    args = [mode, "--samples", str(sheet), "--gtf", str(root / "examples/mini.gtf"),
            "--control", "control", "--case", "treated", "--cluster-distance", "0",
            "--min-gene-reads", "10", "--min-site-reads", "5", "--min-pau", ".01",
            "--out", str(out)]
    if mode == "run-3seq":
        args.extend(["--protocol", "pas-seq"])
    if test:
        args.extend(["--gene-test", test])
    p = subprocess.run(command + args, cwd=root, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    assert p.returncode == 0, p.stdout
    return p.stdout

with tempfile.TemporaryDirectory(prefix="apaura-ql-") as temp:
    temp = pathlib.Path(temp)
    for nc, nt in ((1, 1), (1, 3), (2, 2), (2, 3), (3, 3)):
        base = temp / f"{nc}v{nt}"
        base.mkdir()
        sam_sheet = ["sample\tcondition\tbam"]
        bed_sheet = ["sample\tcondition\tisoquant_dir"]
        for condition, counts in (("control", [8, 10, 9][:nc]), ("treated", [32, 30, 31][:nt]), ("unselected", [20, 20])):
            for i, prox in enumerate(counts, 1):
                sample = condition + str(i)
                sam = ["@HD\tVN:1.6\tSO:coordinate", "@SQ\tSN:chr1\tLN:2000"]
                bed = []
                k = 0
                for end, count in ((700, prox), (900, 40 - prox)):
                    for _ in range(count):
                        k += 1
                        sam.append(f"r{k}\t0\tchr1\t{end-49}\t60\t50M\t*\t0\t0\t" + "A"*50 + "\t" + "I"*50)
                        bed.append(f"chr1\t{end-50}\t{end}\tr{k}\t0\t+")
                sam_path = base / f"{sample}.sam"
                sam_path.write_text("\n".join(sam) + "\n")
                directory = base / sample
                directory.mkdir()
                (directory / "OUT.corrected_reads.bed").write_text("\n".join(bed) + "\n")
                sam_sheet.append(f"{sample}\t{condition}\t{sam_path.name}")
                bed_sheet.append(f"{sample}\t{condition}\t{directory.name}")
        sam_path = base / "sam.tsv"
        bed_path = base / "bed.tsv"
        sam_path.write_text("\n".join(sam_sheet) + "\n")
        bed_path.write_text("\n".join(bed_sheet) + "\n")
        previous = None
        for mode in ("run-direct", "run-isoquant", "run-3seq"):
            sheet = bed_path if mode == "run-isoquant" else sam_path
            out = base / mode
            baseline = base / (mode + "-default")
            log = run(mode, sheet, out, "ql-dm")
            default_log = run(mode, sheet, baseline)
            selected = "ql-dm" if min(nc, nt) >= 2 else "permutation"
            default_info = (baseline / "run_info.txt").read_text().splitlines()
            assert f"gene_test={selected}" in default_info
            assert "gene_test_requested=auto" in default_info
            assert f"n_control_samples={nc}" in default_info
            assert f"n_case_samples={nt}" in default_info
            perm = base / (mode + "-perm")
            run(mode, sheet, perm, "permutation")
            expected = out if selected == "ql-dm" else perm
            for name in ("apa.tsv", "apa_events.tsv", "apa_sites.tsv", "details/pas_counts.tsv"):
                assert (expected / name).read_bytes() == (baseline / name).read_bytes()
            assert (out / "details/pas_counts.tsv").read_bytes() == (perm / "details/pas_counts.tsv").read_bytes()
            info = (out / "run_info.txt").read_text()
            assert "gene_test=ql-dm" in info and "gene_test_requested=ql-dm" in info
            diagnostics = "three_seq_ql.tsv" if mode == "run-3seq" else "gene_ql.tsv"
            assert f"gene_test_diagnostics=details/{diagnostics}" in info
            if min(nc, nt) == 2:
                assert "fewer than three samples" in log
            assert (out / "details/pas_counts.tsv").read_bytes() == (baseline / "details/pas_counts.tsv").read_bytes()
            g = rows(out / "apa.tsv")[0]
            d = rows(out / "details" / diagnostics)[0]
            assert g["gene_id"] == d["gene_id"] == "GENE1"
            assert int(d["n_control_evaluable"]) == nc and int(d["n_case_evaluable"]) == nt
            if min(nc, nt) < 2:
                assert "fewer than two biological samples" in default_log
                assert d["status"] == "insufficient_replicate_support"
                assert g["pvalue"] == g["fdr"] == "NA"
                assert rows(baseline / "apa.tsv")[0]["pvalue"] == "NA"
                assert rows(baseline / "details/gene_permutation.tsv")[0]["status"] == "insufficient_biological_replicates"
            else:
                assert d["status"] == "ok"
                assert 0 <= float(g["pvalue"]) <= float(g["fdr"]) <= 1
                assert math.isclose(float(g["pvalue"]), float(d["pvalue"]), rel_tol=1e-8)
                assert math.isclose(float(g["fdr"]), float(d["fdr"]), rel_tol=1e-8)
            assert g["apa_direction"] == "shortening" and float(g["effect_size"]) > .5
            expected_label = "not_tested" if g["fdr"] == "NA" else ("TUTR" if float(g["fdr"]) <= .05 else "none")
            assert g["changed_mechanisms"] == g["primary_mechanism"] == expected_label, g
            for name in ("apa_events.tsv", "apa_sites.tsv"):
                assert all(r["pvalue"] == r["fdr"] == "NA" for r in rows(out / name))
            canonical = rows(out / "apa.tsv")
            if previous is not None:
                assert canonical == previous, (nc, nt, mode, canonical, previous)
            previous = canonical
        print(f"PASS: {nc}v{nt} auto={selected}, explicit overrides, cross-mode parity, unchanged PAS counts, no canonical site/mechanism p/q inference; observed labels")
