""" BMRB's AVS (validate_assignments_31.pl) in Rust, with the reader that gives it what the Perl's reader takes from
an entry.

    import avs_rs
    full, star = avs_rs.reports(entry_id, text)                                   # the release's two reports
    full, star = avs_rs.reports(entry_id, text, ("Anomalous", "Suspicious"))      # -anomalous -suspicious

text is the entry as pynmrstar writes it, with only its assembly, entity and assigned chemical shift saveframes:
entry_text(entry) makes it from a pynmrstar Entry. (The Perl's reader goes line by line, and the reader here reads
what it would.) """

import json
from typing import Iterable, List, NamedTuple, Optional, Tuple

from ._avs_rs import TABLES_SOURCE, run
from ._avs_rs import letter as _letter
from ._avs_rs import run_entry as _run_entry
from .input import AvsInputError, read_avs_input

__all__ = ["AVS_CATEGORIES", "AvsInputError", "EntryReports", "TABLES_SOURCE", "entry_reports", "entry_text", "letter",
           "read_avs_input", "reports", "run"]

# The saveframes AVS's checks use: its residues and their shifts come from the entity and assigned chemical shift
# saveframes (it reads peak lists, coupling constants and secondary structure too, but doesn't use them). The Perl's
# STAR reader goes line by line, and fails on much that is valid STAR: NEF saveframes (whose tags are lowercase),
# saveframes whose first tag isn't Sf_category, and multi-line values with lines that look like the start of a
# saveframe. So AVS is given a copy of the entry with only these saveframes, written by pynmrstar.
AVS_CATEGORIES = ("assembly", "entity", "assigned_chemical_shifts")


def entry_text(entry) -> str:
    """ The text of the copy of a pynmrstar Entry that AVS reads: the entry as pynmrstar writes it, with only the
    saveframes AVS uses. It sorts the tags of those saveframes in the entry given. """
    reduced = type(entry).from_scratch(entry.entry_id)
    for saveframe in entry:
        if saveframe.category in AVS_CATEGORIES:
            # AVS needs Sf_category and then Sf_framecode first, as the dictionary orders them
            saveframe.sort_tags()
            reduced.add_saveframe(saveframe)
    return reduced.format(skip_empty_loops=True, show_comments=False)


def reports(entry_id: str, text: str, star_statuses: Optional[Iterable[str]] = None) -> Tuple[str, str]:
    """ The full report and the STAR report on the entry in text. The STAR report has the residues whose overall
    status is one of star_statuses ("Anomalous", "Suspicious"; default: the anomalous ones, as the release's
    AVS_anomalous.str). Raises AvsInputError if the Perl AVS would have died reading the entry, ValueError if AVS
    fails on it. """
    statuses = None if star_statuses is None else list(star_statuses)
    return run(entry_id, json.dumps(read_avs_input(text)), statuses)


def letter(entry_id: str, text: str) -> str:
    """ The annotator letter on the entry in text (the Perl's -anno_ltr): the table of the shifts AVS finds anomalous,
    suspicious or duplicate, for the author to verify, or "" if there are none. Raises as reports() does. """
    made = _letter(entry_id, json.dumps(read_avs_input(text)))
    return made if made.strip("\n") else ""


class EntryReports(NamedTuple):
    """ What entry_reports() makes. """
    full: str  # the full report
    star: str  # the STAR report, of the residues with the overall statuses asked for
    letter: str  # the annotator letter, or "" if it has nothing to list
    reported: bool  # whether any residue has one of those statuses (if not, the STAR report has no such residue)


def _chain_runs(entry) -> List[dict]:
    """ A copy of the entry for each chain of each assigned chemical shift list, with only that chain's shifts in that
    list, its entity and the assembly: [{"chain_id", "list_id", "list_name", "entry"}], in the entry's order. """
    saveframes = list(entry)
    runs = []
    position = 0
    for saveframe in saveframes:
        for loop in saveframe.loops:
            if loop.category.lower() != "_atom_chem_shift":
                continue
            position += 1
            tags = [tag.lower() for tag in loop.tags]
            if "entity_id" not in tags:
                continue
            entity_column = tags.index("entity_id")
            chain_column = tags.index("entity_assembly_id") if "entity_assembly_id" in tags else None
            chains = {}
            for row in loop.data:
                chains.setdefault((row[chain_column] if chain_column is not None else ".", row[entity_column]), []).append(row)
            list_id = (saveframe.get_tag("ID") or [None])[0]
            for (chain_id, entity_id), rows in chains.items():
                reduced = type(entry).from_scratch(entry.entry_id)
                entities = [other for other in saveframes if other.category == "entity"]
                own = [other for other in entities if (other.get_tag("ID") or [None])[0] == entity_id]
                for other in saveframes:
                    if other.category == "assembly" or other in (own or entities):
                        reduced.add_saveframe(other)
                shifts = type(saveframe).from_scratch(saveframe.name, saveframe.tag_prefix)
                shifts.add_tags([[tag[0], tag[1]] for tag in saveframe.tags])
                chain_loop = type(loop).from_scratch(loop.category)
                chain_loop.add_tag(loop.tags)
                chain_loop.data = [list(row) for row in rows]
                shifts.add_loop(chain_loop)
                reduced.add_saveframe(shifts)
                runs.append({"chain_id": str(chain_id), "list_id": str(list_id if list_id not in (None, ".", "?", "") else position),
                             "list_name": saveframe.name, "entry": reduced})
    return runs


def entry_reports(entry, star_statuses: Iterable[str] = ("Mistyped", "Anomalous")) -> EntryReports:
    """ The reports on a pynmrstar Entry, from a run of AVS on each chain of each assigned chemical shift list.

    AVS files shifts by entity, residue and atom, so reports() on a whole entry checks only the first value of each
    atom: the first shift list, or the first chain of an entity, with atoms from the others where the first has none.
    Here each chain of each list is checked on its own. With more than one, the full report has a report for each
    under a heading, and the letter's rows are under headings too. The STAR report has each chain's Entity_assembly_ID
    (reports() writes 1), an Assigned_chem_shift_list_ID column, and the residues whose overall status is one of
    star_statuses: "Mistyped" (which reports() can't give), "Anomalous", "Suspicious". The letter also has a table
    of the mistyped residues and their carbon shifts.

    An entry with no assigned chemical shifts is run as a whole, as chain 1 of list 1, which reports its residues
    with nothing to check. Raises as reports() does. """
    runs = _chain_runs(entry)
    if not runs:
        runs = [{"chain_id": "1", "list_id": "1", "list_name": "none", "entry": entry}]
    for run in runs:
        run["input"] = read_avs_input(entry_text(run.pop("entry")))
    full, star, letter_text, reported = _run_entry(entry.entry_id, json.dumps(runs), list(star_statuses))
    return EntryReports(full, star, letter_text if letter_text.strip("\n") else "", reported)
