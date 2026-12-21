#!/usr/bin/env python3
""" Compares the reports the Rust AVS (avs_rs) makes with the Perl AVS's.

  compare_reports.py --avs-dir DIR [-j JOBS] [--keep DIR] [--suspicious] file.str ...

DIR is a checkout of the Perl AVS, which is in the main branch of this repository (git worktree add DIR main).
Each file is a copy of an entry as avs_rs.entry_text() makes it (the Perl reads it; the Rust is given what
read_avs_input() reads from it). The Perl is run with PERL_HASH_SEED=0. The full reports must
be the same but for the order of the residues in "HN Overlap" lines, which Perl takes from its hashes; the anomalous
reports, when there's an anomalous residue, the same. With --suspicious the STAR report is the one with the anomalous
and the suspicious residues (-anomalous -suspicious -star-output), and it is compared for every file. Reports with the same lines in another order are counted apart:
residues whose names sort the same (5CM10 and 1GL1, or LE16 and Y16) are in the order of Perl's hash. For each file the result is printed with how long each took;
with --keep, the reports that differ are saved there. The exit status is 1 if any differ. """

import argparse
import difflib
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
import time
from concurrent.futures import ProcessPoolExecutor

import avs_rs

# Perl walks hashes in a random order each run, so without a fixed seed AVS lists some things in another order each time
AVS_ENV = dict(os.environ, PERL_HASH_SEED="0", PERL_PERTURB_KEYS="0")

def avs_entry_id(name):
    """ The entry ID AVS takes from the file name it's given: the first number in it. """
    return re.sub(r"^[^0-9]*([0-9]*).*$", r"\1", name)


FLAGS = ["-nitrogen", "-fmean", "-aromatic", "-std"]
OVERLAP = re.compile(r"^(\tHN Overlap>>\t )(.*)$", re.M)


SUSPICIOUS = False


def perl_reports(avs_dir: str, path: str):
    """ The Perl's full report, its anomalous report (or None if it wasn't run) and how long it took. """
    script = os.path.join(avs_dir, "validate_assignments_31.pl")
    name = os.path.basename(path)
    with tempfile.TemporaryDirectory(prefix="avs-compare-") as work:
        shutil.copy(path, os.path.join(work, name))
        start = time.monotonic()
        full = subprocess.run([script, *FLAGS, name], cwd=work, env=AVS_ENV, capture_output=True).stdout
        anomalous = None
        if SUSPICIOUS:
            anomalous = subprocess.run([script, *FLAGS, "-anomalous", "-suspicious", "-star-output", name], cwd=work,
                                       env=AVS_ENV, capture_output=True).stdout
        elif b"Overall: Anomalous" in full:
            anomalous = subprocess.run([script, *FLAGS, "-anomalous", "-star-output", name], cwd=work, env=AVS_ENV,
                                       capture_output=True).stdout
        elapsed = time.monotonic() - start
        letter = subprocess.run([script, *FLAGS, "-anno_ltr", name], cwd=work, env=AVS_ENV, capture_output=True).stdout
        return full, anomalous, letter, elapsed


def rust_reports(path: str):
    start = time.monotonic()
    with open(path, encoding="utf-8", errors="surrogateescape") as source:
        text = source.read()
    statuses = ["Anomalous", "Suspicious"] if SUSPICIOUS else ["Anomalous"]
    full, anomalous = avs_rs.run(avs_entry_id(os.path.basename(path)), json.dumps(avs_rs.read_avs_input(text)), statuses)
    elapsed = time.monotonic() - start
    encode = lambda _: _.encode("utf-8", errors="surrogateescape")  # noqa: E731
    full = encode(full)
    # The Perl's letter is two blank lines when it has no rows; letter() gives "" then
    letter = encode(avs_rs.letter(avs_entry_id(os.path.basename(path)), text) or "\n\n")
    return full, encode(anomalous) if SUSPICIOUS or b"Overall: Anomalous" in full else None, letter, elapsed


def overlap_free(report: bytes) -> str:
    """ The report with the residues in each HN overlap line sorted. """
    return OVERLAP.sub(lambda m: m.group(1) + " ".join(sorted(m.group(2).split(" "))),
                       report.decode("utf-8", errors="surrogateescape"))


def compare(args):
    global SUSPICIOUS
    avs_dir, path, keep, SUSPICIOUS = args
    try:
        perl_full, perl_anomalous, perl_letter, perl_time = perl_reports(avs_dir, path)
        rust_full, rust_anomalous, rust_letter, rust_time = rust_reports(path)
    except Exception as error:
        return path, "error", f"{type(error).__name__}: {error}", 0, 0
    problems = []
    reordered = False
    if perl_full != rust_full:
        perl_text, rust_text = overlap_free(perl_full), overlap_free(rust_full)
        if sorted(perl_text.splitlines()) == sorted(rust_text.splitlines()) and perl_text != rust_text:
            reordered = True
        elif perl_text != rust_text:
            diff = difflib.unified_diff(perl_text.splitlines(), rust_text.splitlines(), "perl", "rust", lineterm="", n=1)
            problems.append("full report differs:\n" + "\n".join(list(diff)[:40]))
    if (perl_anomalous is None) != (rust_anomalous is None):
        problems.append("one made an anomalous report and the other didn't")
    elif perl_anomalous != rust_anomalous:
        if sorted(perl_anomalous.splitlines()) == sorted(rust_anomalous.splitlines()):
            reordered = True
        else:
            diff = difflib.unified_diff(perl_anomalous.decode(errors="replace").splitlines(),
                                        rust_anomalous.decode(errors="replace").splitlines(), "perl", "rust",
                                        lineterm="", n=1)
            problems.append("anomalous report differs:\n" + "\n".join(list(diff)[:40]))
    if perl_letter != rust_letter:
        if sorted(perl_letter.splitlines()) == sorted(rust_letter.splitlines()):
            reordered = True
        else:
            diff = difflib.unified_diff(perl_letter.decode(errors="replace").splitlines(),
                                        rust_letter.decode(errors="replace").splitlines(), "perl", "rust", lineterm="", n=1)
            problems.append("annotator letter differs:\n" + "\n".join(list(diff)[:40]))
    if (problems or reordered) and keep:
        base = os.path.join(keep, os.path.basename(path))
        for suffix, content in ((".perl.full", perl_full), (".rust.full", rust_full),
                                (".perl.anomalous", perl_anomalous), (".rust.anomalous", rust_anomalous),
                                (".perl.letter", perl_letter), (".rust.letter", rust_letter)):
            if content is not None:
                with open(base + suffix, "wb") as out:
                    out.write(content)
    if problems:
        result = "differs"
    elif reordered:
        # Residues whose names sort the same (5CM10, LE16 and Y16), which Perl leaves in the order of its hash
        result = "same lines, in another order"
    else:
        result = "same" if perl_full == rust_full else "same but for HN overlap order"
    return path, result, "\n".join(problems), perl_time, rust_time


def main() -> int:
    parser = argparse.ArgumentParser(description="Compare the Rust AVS's reports with the Perl's.")
    parser.add_argument("files", nargs="+")
    parser.add_argument("-j", "--jobs", type=int, default=os.cpu_count())
    parser.add_argument("--avs-dir", required=True,
                        help="where validate_assignments_31.pl is: a checkout of this repository's main branch")
    parser.add_argument("--suspicious", action="store_true",
                        help="compare the STAR report with the anomalous and suspicious residues")
    parser.add_argument("--keep", help="directory to save the reports that differ to")
    args = parser.parse_args()

    counts = {}
    perl_total = rust_total = 0.0
    with ProcessPoolExecutor(max_workers=args.jobs) as pool:
        for path, result, detail, perl_time, rust_time in pool.map(
                compare, [(os.path.abspath(args.avs_dir), _, args.keep, args.suspicious) for _ in args.files]):
            counts[result] = counts.get(result, 0) + 1
            perl_total += perl_time
            rust_total += rust_time
            print(f"{os.path.basename(path)}\t{result}\tperl {perl_time:.3f}s\trust {rust_time:.3f}s", flush=True)
            if detail:
                print("    " + detail.replace("\n", "\n    "), flush=True)
    print(f"\n{len(args.files)} entries: " + ", ".join(f"{n} {r}" for r, n in sorted(counts.items())), file=sys.stderr)
    print(f"perl {perl_total:.1f}s in all, rust {rust_total:.1f}s", file=sys.stderr)
    return 1 if counts.get("differs") or counts.get("error") else 0


if __name__ == "__main__":
    sys.exit(main())
