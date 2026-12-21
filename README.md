# AVS

BMRB's version of AVS, the Assignment Validation Software of Hunter Moseley and Gaetano Montelione (Moseley, Sahota
and Montelione, *J. Biomol. NMR* 28, 341–355, 2004). AVS checks the chemical shift assignments of a protein, residue
by residue, against chemical shift statistics, and reports the residues whose assignments look wrong.

This branch has `avs_rs`, a port of the Perl AVS to Rust, packaged for Python. It is what BMRB runs:

- annotation_scripts, for the AVS reports made when an entry is released;
- the BMRB API, for `/entry/$entry_id/validate`.

The Perl it was ported from (`validate_assignments_31.pl`, with BMRB's changes for NMR-STAR 3.1 and STAR output) is
kept for reference in the `main` branch. The port makes the same reports (see "Differences from the Perl").

## What AVS checks

AVS reads the entities of an entry and its assigned chemical shifts, and reports on each residue of each polypeptide
entity. Only the 20 standard amino acids are supported; any other residue is reported as unsupported. For each
residue it makes three checks, each with a status, and an overall status from them.

**Typing.** Do the carbon shifts look like those of this amino acid? For each of the 20 amino acids, the residue's
CA and side-chain carbon shifts are compared with that amino acid's mean and variance for each carbon, as a
chi-square, giving a probability; amino acids that are not in any of the entry's sequences get none. Normalized and
sorted, these are the residue's PRTL (probable residue type list). The residue's own amino acid is scored with the
shifts on the atoms they are assigned to, and the others with the shifts given to whichever of their carbons fits
best.

- *Consistent*: the residue's amino acid is among those that make up the first 0.999 of the PRTL.
- *Suspicious*: it is only when its own shifts may also be moved to the carbons they fit best, that is, the shifts
  fit the amino acid but not the atoms they are assigned to.
- *Mistyped*: neither.
- *Indeterminable*: the residue has no such carbon shifts.

**Each shift** (reported for 1H, 13C and 15N separately; a nucleus has the worst status of its shifts).

- *Anomalous*: outside the smallest and largest values in the statistics for that atom of that amino acid.
- *Suspicious*: within them, but with a probability under 0.001 (chi-square, one degree of freedom).
- *Duplicate*: the atom has more than one value (see "Limits").
- *Unknown*: there are no statistics for the atom.
- *Consistent* otherwise.

**Shift relative order (SRO).** For each amino acid there are rules of the form "atom 1 has a larger shift than
atom 2", each with the fraction of assignments in the statistics that keep it. A residue that breaks a rule kept at
least 0.99 of the time is *Suspicious*.

**Overall**, the first of these that applies: *Mistyped* (typing is); *Anomalous* (a shift is); *Suspicious* (typing,
a shift or the shift order is); *Clerical* (a shift is unknown or duplicate); *Consistent*; *Indeterminable*.

It also lists, for each residue, the residues whose amide H and N shifts are nearly the same as its own
("HN Overlap"), which is information, not a status.

The statistics and the rules are those built into the Perl (`avs_rs/src/tables.json`, taken from it by
`avs_rs/tools/dump_tables.pl`).

## Reports

- The **full report** (`AVS_full.txt` in a release) is text: for every residue its statuses, PRTL, shifts beside the
  expected ones, and the rules it breaks; then counts of each status and a summary of the problems.
- The **STAR report** (`AVS_anomalous.str` in a release) is an NMR-STAR `AVS_report` saveframe with only the residues
  whose overall status was asked for: Anomalous by default, or Anomalous and Suspicious. It has three loops, all of
  the category `_AVS_analysis`: the residues and their statuses (a residue that breaks several shift order rules has
  a further row for each), their shifts, and their PRTLs. Unsupported residues are always in it.
- The **annotator letter** is a text table of every shift that is anomalous, suspicious or duplicate, whatever its
  residue's overall status, with the expected shift and its standard deviation, and columns for the author to mark
  each as verified, to delete or to replace. Annotators send it to the author of a deposition. Its "Mol ID" column
  is always 1.

## Limits

These are AVS's own. `reports()` and `letter()` keep them, so that what they make is what the Perl makes;
`entry_reports()` is the way round them.

- Shifts are filed by entity, residue and atom, whatever assigned chemical shift list and whatever chain
  (`Entity_assembly_ID`) they are from, and only the first value of each atom is checked; the atom is marked
  Duplicate. So for an entry with more than one shift list, or more than one chain of an entity, the report is of the
  first list or chain, with atoms from the others where the first has none. `entry_reports()` runs AVS on each
  chain of each list on its own.
- The STAR report writes 1 as every residue's `Entity_assembly_ID` and `Assembly_ID`. `entry_reports()` writes the
  chain's `Entity_assembly_ID`.
- A Mistyped residue is in the full report but never in the STAR report, which can only be asked for Anomalous and
  Suspicious residues, nor in the letter unless one of its shifts is flagged. `entry_reports()` puts them in both.

## Using it

For the reports BMRB sends to authors and keeps with a released entry:

    import avs_rs
    reports = avs_rs.entry_reports(entry)                # a pynmrstar Entry
    reports.full, reports.star, reports.letter, reports.reported

`entry_reports()` runs AVS on each chain of each assigned chemical shift list, on a copy of the entry with only that
chain's shifts in that list. What it makes differs from the Perl's reports in these ways:

- with more than one chain or list, the full report is a full report for each, under a heading naming the list and
  the chain, and the letter's rows are under the same headings (with one chain in one list the full report is the
  same as `reports()` makes);
- the STAR report has each chain's `Entity_assembly_ID`, a last column `Assigned_chem_shift_list_ID`, and the
  residues that are Mistyped or Anomalous overall (or the statuses given as the second argument, which may include
  Suspicious); `reported` says whether there are any;
- the letter has each chain's ID in its "Mol ID" column, and after the table of shifts a table of the Mistyped
  residues, with the carbon shifts that were tested and the residue types they fit best.

An entity with no shifts in any list is not reported on. The functions below make the reports as the Perl does, for
the entry as a whole, and are what the port is checked against the Perl with:

    import avs_rs
    text = avs_rs.entry_text(entry)                      # the copy of a pynmrstar Entry that AVS reads
    full, star = avs_rs.reports(entry_id, text)          # the full report, and the STAR report of anomalous residues
    full, star = avs_rs.reports(entry_id, text, ("Anomalous", "Suspicious"))
    letter = avs_rs.letter(entry_id, text)               # the annotator letter, or "" if it has no shifts

`entry_text()` makes a copy of the entry with only its assembly, entity and assigned chemical shift saveframes. The
third argument of `reports()` chooses the residues of the STAR report by overall status. Both functions raise
`avs_rs.AvsInputError` if the entry can't be read, and `ValueError` if AVS fails on it. The package doesn't need
pynmrstar itself: `entry_text()` works on the Entry it's given.

## Installing

Building it needs cargo. Into a virtualenv:

    pip install "avs_rs @ git+https://github.com/bmrb-io/AVS.git@rust#subdirectory=avs_rs"

or from a checkout, `pip install /path/to/avs/avs_rs`. While working on it, `maturin develop --release` in `avs_rs/`
with the virtualenv active; rebuild after changing the Rust. `cargo test --no-default-features` runs the Rust tests
without Python.

## How it's put together

    avs_rs/
      python/avs_rs/__init__.py   entry_text(), reports()
      python/avs_rs/input.py      reads the entry text as the Perl's STAR reader does
      src/avs.rs                  the checks and the two reports
      src/tables.rs, tables.json  the statistics and shift order rules
      src/chisq.rs                the chi-square probability (Perl's Statistics::Distributions)
      src/perl.rs                 numbers read and printed as Perl does
      src/lib.rs                  the Python module
      tools/, tests/              for checking it against the Perl

`reports()` takes two steps. `input.py` reads the text into the entities, residues and shifts AVS works on, and the
Rust (`run()`) makes both reports from that in one pass.

The reading is done in Python because the Perl's reader (`BMRB31Parsing.pm`) goes line by line, and its quirks decide
what is in the reports: it understands only double quotes, so a single-quoted name with spaces in it is split; it
ignores a loop that lacks a column it requires; it names residues by Comp_ID and number, so a shift whose Comp_ID
isn't its entity's goes to a residue that's never reported. `input.py` reads the same text the same way. It is also
why AVS is given a reduced copy of the entry: that reader fails on much that is valid STAR.

Typing is where the Perl spends its time. For each amino acid it tries every way of giving the residue's carbon
shifts to the amino acid's carbons (up to 10! × 11 for a tryptophan) and keeps the most probable. The most probable
is the one with the smallest chi-square, which is an assignment problem, and the port solves it with the Hungarian
algorithm. Most entries take tens of milliseconds either way; entries with many carbon shifts per residue take the
Perl from seconds to minutes, and the port milliseconds.

## Differences from the Perl

The reports are the same but for what the Perl takes from the order of its hashes, which is random unless
`PERL_HASH_SEED` is fixed, and then depends on the build of perl:

- the residues in an `HN Overlap>>` line are in the order of the entities and their sequences;
- atoms whose names sort the same (H1, H2, H3, HN, HXT) are in the entry's order, as are residues whose names aren't
  letters then a number (5CM10, 1GL1), which all sort as 0;
- chi-square terms are added up in a fixed order, which could change the last bit of a sum, but the probability made
  from the sum is rounded to five significant digits.

## Checking it against the Perl

The tools need a checkout of the Perl, from the `main` branch: `git worktree add ../avs-perl main`.

- `tools/compare_reports.py --avs-dir ../avs-perl file.str ...` runs both on copies of entries made by
  `entry_text()` and compares the reports (HN overlap lines as sets) and the annotator letter; with `--suspicious`,
  the STAR report with the anomalous and the suspicious residues.
- `tools/compare_input.py ../avs-perl file.str ...` compares what `input.py` reads with what `BMRB31Parsing.pm`
  reads (`tools/dump_input.pl`).
- `tools/dump_tables.pl` rewrites `src/tables.json` from `validate_assignments_31.pl`; rerun it if the statistics or
  rules there change.
- `tests/chisq_perl.txt` is `Statistics::Distributions::chisqrprob()`'s output for a range of values, which the port
  of it is tested against.
