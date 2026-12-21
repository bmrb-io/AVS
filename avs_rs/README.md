# avs_rs

A Rust port of BMRB's AVS (`validate_assignments_31.pl`, at the top of this repository) that makes the two reports
the release makes, `AVS_full.txt` and `AVS_anomalous.str`, in one pass. It's a Python package, used by:

- annotation_scripts (`libraries/annotation/avs.py`), for the release's reports (`Release.make_avs_reports()`) and
  `repair_avs_reports.py`;
- the BMRB API, for `/entry/$entry_id/validate`.

It was written in annotation_scripts (as `avs_rs/` and `bin/libraries/annotation/avs_input.py`) and moved here, to
this `rust` branch, so that both get it from one place.

## Using it

    import avs_rs
    text = avs_rs.entry_text(entry)                      # the copy of a pynmrstar Entry that AVS reads
    full, star = avs_rs.reports(entry_id, text)          # the full report, and the STAR report of anomalous residues
    full, star = avs_rs.reports(entry_id, text, ("Anomalous", "Suspicious"))

The third argument chooses the residues in the STAR report by their overall status: the Perl's `-anomalous`,
`-suspicious`, or both, with `-star-output`. `avs_rs.run(entry_id, json, statuses)` and `avs_rs.read_avs_input(text)`
are the two steps `reports()` takes. The package doesn't need pynmrstar itself; `entry_text()` works on the Entry it's
given.

Most entries take about the same time either way (tens of milliseconds), but for entries with many carbon shifts per
residue the Perl tries every way of giving them to each amino acid's carbons (up to 10! × 11 for a tryptophan) and
takes from seconds to minutes; this solves that as an assignment problem, and takes milliseconds.

## Building

It needs cargo. Into a virtualenv, from a checkout of this branch:

    pip install /path/to/avs/avs_rs

or straight from the repository:

    pip install "avs_rs @ git+https://github.com/bmrb-io/AVS.git@rust#subdirectory=avs_rs"

or, while working on it, `maturin develop --release` here with the virtualenv active. Rebuild it after changing the
Rust. `cargo test --no-default-features` runs the tests without Python.

## How it reads entries

The Perl reads the copy of the entry `entry_text()` makes with its own line-by-line STAR reader
(`BMRB31Parsing.pm`), whose quirks decide what's in the reports: it understands only double quotes, so a single-quoted
name with spaces in it is split; it ignores a loop that's missing a column it requires; it names residues by Comp_ID
and number, so a shift whose Comp_ID isn't its entity's goes to a residue that's never reported. So
`python/avs_rs/input.py` reads the same text (which pynmrstar writes) the way that reader does, and the Rust works on
what it reads.

## How its reports differ from the Perl's

They're the same but for what the Perl takes from the order of its hashes, which is random unless `PERL_HASH_SEED`
is fixed (as annotation_scripts' `run_avs()` does for the Perl), and then depends on the build of perl:

- the residues in an `HN Overlap>>` line are in the order of the entities and their sequences;
- atoms whose names sort the same (H1, H2, H3, HN, HXT) are in the entry's order, as are residues whose names aren't
  letters then a number (5CM10, 1GL1), which all sort as 0;
- chi-square terms are added up in a fixed order, which could change the last bit of a sum, but chisqrprob() rounds
  what it makes of the sum to five significant digits.

## Checking it against the Perl

- `tools/compare_reports.py` runs both on copies of entries made by `entry_text()` and compares the reports
  (HN overlap lines as sets); with `--suspicious`, the STAR report with the anomalous and the suspicious residues;
- `tools/compare_input.py` compares what `python/avs_rs/input.py` reads with what `BMRB31Parsing.pm` reads
  (`tools/dump_input.pl`);
- `src/tables.json` is AVS's statistics and shift order rules, taken out of `validate_assignments_31.pl` by
  `tools/dump_tables.pl`; rerun it if those change;
- `tests/chisq_perl.txt` is `Statistics::Distributions::chisqrprob()`'s output for a range of values, which the port
  of it is tested against.
