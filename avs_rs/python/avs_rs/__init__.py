""" BMRB's AVS (validate_assignments_31.pl) in Rust, with the reader that gives it what the Perl's reader takes from
an entry.

    import avs_rs
    full, star = avs_rs.reports(entry_id, text)                                   # the release's two reports
    full, star = avs_rs.reports(entry_id, text, ("Anomalous", "Suspicious"))      # -anomalous -suspicious

text is the entry as pynmrstar writes it, with only its assembly, entity and assigned chemical shift saveframes:
entry_text(entry) makes it from a pynmrstar Entry. (The Perl's reader goes line by line, and the reader here reads
what it would.) """

import json
from typing import Iterable, Optional, Tuple

from ._avs_rs import TABLES_SOURCE, run
from ._avs_rs import letter as _letter
from .input import AvsInputError, read_avs_input

__all__ = ["AVS_CATEGORIES", "AvsInputError", "TABLES_SOURCE", "entry_text", "letter", "read_avs_input", "reports",
           "run"]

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
