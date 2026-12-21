#!/usr/bin/env python3
""" Checks that avs_rs.read_avs_input() (python/avs_rs/input.py) reads AVS's input files as the Perl AVS's reader does.

  compare_input.py AVS_DIR file.str ...

Each file is a copy of an entry as avs_rs.entry_text() makes it. For each, what tools/dump_input.pl gets from Perl's
BMRB31Parsing is compared with what read_avs_input() gets; the differences are printed, and the exit status is 1 if
there are any. """

import json
import os
import subprocess
import sys

from avs_rs import AvsInputError, read_avs_input

DUMPER = os.path.join(os.path.dirname(os.path.realpath(__file__)), "dump_input.pl")


def python_view(path: str) -> dict:
    with open(path, encoding="utf-8", errors="surrogateescape") as source:
        read = read_avs_input(source.read())
    out = {}
    for entity in read["entities"]:
        rlist = {}
        for residue in entity["residues"]:
            shifts = None if residue["shifts"] is None else {atom: values for atom, values in residue["shifts"]}
            rlist[residue["key"]] = {"name": residue["name"], "aa": residue["aa"], "index": residue["index"],
                                     "shifts": shifts}
        out[entity["key"]] = {"entity_id": entity["entity_id"], "polymer_class": entity["polymer_class"],
                              "sequence": entity["sequence"],
                              "name_array": [_["key"] for _ in entity["residues"] if _["listed"]]
                              if entity["has_name_array"] else None,
                              "rlist": rlist}
    return out


def main() -> int:
    avs_dir, paths = sys.argv[1], sys.argv[2:]
    failed = 0
    for path in paths:
        perl = subprocess.run(["perl", DUMPER, avs_dir, path], capture_output=True)
        try:
            ours = python_view(path)
        except AvsInputError as error:
            ours = f"error: {error}"
        if perl.returncode != 0:
            theirs = "error: " + perl.stderr.decode(errors="replace").strip().splitlines()[-1]
        else:
            theirs = json.loads(perl.stdout.decode("utf-8", errors="surrogateescape"))
        if ours == theirs or (isinstance(ours, str) and isinstance(theirs, str)):
            continue
        failed += 1
        print(f"{path}: differs")
        if isinstance(ours, str) or isinstance(theirs, str):
            print(f"  perl: {theirs if isinstance(theirs, str) else 'read'}; python: "
                  f"{ours if isinstance(ours, str) else 'read'}")
            continue
        for key in sorted(set(ours) | set(theirs)):
            a, b = theirs.get(key), ours.get(key)
            if a == b:
                continue
            if a is None or b is None:
                print(f"  entity {key!r}: perl {'has' if a else 'lacks'} it, python {'has' if b else 'lacks'} it")
                continue
            for field in ("entity_id", "polymer_class", "sequence", "name_array"):
                if a[field] != b[field]:
                    print(f"  entity {key!r} {field}: perl {str(a[field])[:200]} python {str(b[field])[:200]}")
            for name in sorted(set(a["rlist"]) | set(b["rlist"])):
                if a["rlist"].get(name) != b["rlist"].get(name):
                    print(f"  entity {key!r} residue {name!r}: perl {str(a['rlist'].get(name))[:300]} "
                          f"python {str(b['rlist'].get(name))[:300]}")
    print(f"{len(paths) - failed} of {len(paths)} read the same", file=sys.stderr)
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
