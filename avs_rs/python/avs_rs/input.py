""" What the Perl AVS (validate_assignments_31.pl) reads from an entry, for the Rust AVS to work on.

AVS reads the copy of the entry avs_rs.entry_text() makes (written by pynmrstar, with only the assembly, entity and
assigned chemical shift saveframes) with its own line-by-line STAR reader, BMRB31Parsing.pm. That reader has quirks
that decide what ends up in the reports: it splits loop rows on whitespace and understands only double quotes, it
recognizes a loop only if every column it requires is there, a residue is named by its Comp_ID (converted to one
letter for the 20 amino acids) and number, so a shift whose Comp_ID isn't the entity's goes to a residue of its own
that's never reported, and so on. So that the Rust AVS reports exactly what the Perl one does, this reads the same
text the same way: it's a port of the parts of BMRB31Parsing.pm (read_raw_frames, process_frame,
process_create_single_field_section, loop_contains, process_create_loop_section and update_entity) that the entity and
assigned chemical shift saveframes go through.
"""

import re
from typing import Dict, List, Optional

AA_3TO1 = {"ala": "A", "arg": "R", "asn": "N", "asp": "D", "cys": "C", "gln": "Q", "glu": "E", "gly": "G",
           "his": "H", "ile": "I", "leu": "L", "lys": "K", "met": "M", "phe": "F", "pro": "P", "ser": "S",
           "thr": "T", "trp": "W", "tyr": "Y", "val": "V"}
AA_3TO1.update({_.lower(): _ for _ in AA_3TO1.values()})

NULL = ("", ".", "?")

# Perl's \s, for byte strings: ASCII whitespace, vertical tab included
WS = " \t\n\r\f\v"

# The loops AVS reads, as BMRB31Parsing.pm describes them: each tag, whether the loop must have it, and whether it's
# converted to a one-letter code
ENTITY_LOOP = {"_Entity_comp_index.ID": True, "_Entity_comp_index.Comp_ID": True,
               "_Entity_comp_index.Author_seq_code": False, "_Entity_comp_index.Entity_ID": False}
SHIFT_LOOP = {"_Atom_chem_shift.Entity_ID": True, "_Atom_chem_shift.Atom_ID": True, "_Atom_chem_shift.ID": True,
              "_Atom_chem_shift.Comp_index_ID": True, "_Atom_chem_shift.Comp_ID": False,
              "_Atom_chem_shift.Auth_seq_ID": False, "_Atom_chem_shift.Atom_type": True,
              "_Atom_chem_shift.Val": True, "_Atom_chem_shift.Val_err": False,
              "_Atom_chem_shift.Ambiguity_code": True, "_Atom_chem_shift.Assigned_chem_shift_list_ID": True}
AMBIGUITY_LOOP = {"_Ambiguous_atom_chem_shift.Ambiguous_shift_set_ID": True,
                  "_Ambiguous_atom_chem_shift.Atom_chem_shift_ID": True,
                  "_Ambiguous_atom_chem_shift.Assigned_chem_shift_list_ID": True}
ASSEMBLY_LOOP = {"_Entity_assembly.Entity_ID": True, "_Entity_assembly.Entity_assembly_name": True,
                 "_Entity_assembly.Entity_label": False, "_Entity_assembly.Assembly_ID": True}
ENTITY_FIELDS = ["_Entity.ID", "_Entity.Name", "_Entity.Type", "_Entity.Polymer_type",
                 "_Entity.Polymer_seq_one_letter_code", "_Entity.Number_of_monomers",
                 "_Entity.Ambiguous_conformational_states", "_Entity.Ambiguous_chem_comp_sites", "_Entity.Nstd_monomer",
                 "_Entity.Nstd_chirality", "_Entity.Nstd_linkage", "_Entity.Paramagnetic", "_Entity.Thiol_state"]
ASSEMBLY_FIELDS = ["_Assembly.ID", "_Assembly.Name", "_Assembly.Number_of_components"]


class AvsInputError(ValueError):
    """ The Perl AVS would have died reading the entry. """


def convert_aa3to1(value: Optional[str]) -> Optional[str]:
    if value is None:
        return None
    return AA_3TO1.get(value.lower(), value)


def _numeric_part(name: str) -> float:
    """ The number update_entity() sorts residue names by: the digits after the letters, or 0 if the name isn't
    letters then digits. """
    match = re.match(r"^[a-zA-Z]+(-?\d+)$", name, re.A)
    return int(match.group(1)) if match else 0


def _blank(line: str) -> bool:
    return line.strip(WS) == ""


def _comment(line: str) -> bool:
    return line.lstrip(WS).startswith("#")


def read_raw_frames(text: str) -> List[dict]:
    """ The saveframes in the text: their category and lines, as read_raw_frames() reads them. """
    lines = text.split("\n")
    frames = []
    i = 0

    def next_content():
        nonlocal i
        while i < len(lines) and (_blank(lines[i]) or _comment(lines[i])):
            i += 1
        line = lines[i] if i < len(lines) else ""
        i += 1
        return line

    while i < len(lines):
        line = lines[i]
        i += 1
        if not re.match(r"^[" + WS + r"]*save_", line):
            continue
        category = re.search(r"(\S+Sf_category)[" + WS + r"]+(\S+)", next_content(), re.A)
        if not category:
            raise AvsInputError("Null _Sf_category")
        if not re.search(r"(\S+Sf_framecode)[" + WS + r"]+(\S+)", next_content(), re.A):
            raise AvsInputError("Null _Sf_framecode")
        frame_lines = []
        while i < len(lines):
            line = lines[i]
            i += 1
            if re.match(r"^[" + WS + r"]*save_", line):
                break
            frame_lines.append(line)
        frames.append({"type": category.group(2), "text": frame_lines})
    return frames


def loop_columns(lines: List[str], start: int, fields: Dict[str, bool]) -> Optional[Dict[str, int]]:
    """ loop_contains(): the loop's tags and their columns, if the loop has every tag the description requires. """
    columns = {}
    required = 0
    x = 0
    while start < len(lines) and not _blank(lines[start]):
        if _comment(lines[start]):
            start += 1
            continue
        match = re.match(r"^[" + WS + r"]*([A-Za-z0-9_.]+)", lines[start])
        name = match.group(1) if match else None
        if name is not None:
            known = [_ for _ in fields if re.match("^" + _ + "$", name, re.I | re.A)]
            if known:
                name = known[0]
                required += fields[name]
        columns[name] = x
        x += 1
        start += 1
    if required != sum(fields.values()):
        return None
    return columns


def tokenize(line: str) -> List[str]:
    """ How process_create_loop_section() splits a loop row: on whitespace, keeping what's in double quotes together. """
    tokens = [""]
    dquote = False
    for char in line:
        space = char in WS
        if (char == '"' and dquote) or (space and not dquote and tokens[-1]):
            tokens.append("")
            dquote = False
        elif char == '"' and not dquote:
            dquote = True
        elif (space and dquote) or not space:
            tokens[-1] += char
    return tokens


def loop_rows(lines: List[str], x: int, columns: Dict[str, int]):
    """ Yields the rows of the loop whose loop_ is on line x, as process_create_loop_section() reads them, with the
    line the loop ends on (before its stop_ line is passed) given as the last item. """
    x += 1 + len(columns)
    while x < len(lines):
        line = lines[x]
        if re.match(r"^[" + WS + r"]*stop_", line):
            x += 1
            break
        if not (_comment(line) or _blank(line)):
            tokens = tokenize(line)
            if len(tokens) >= len(columns):
                yield tokens
        x += 1
    yield x - 1


def _token(tokens: List[str], columns: Dict[str, int], tag: str) -> Optional[str]:
    """ $tokens[$$column_elements{$tag}]: a tag the loop doesn't have is column 0, and a column past the end of the
    row is undef. """
    index = columns.get(tag, 0)
    return tokens[index] if index < len(tokens) else None


def _convert_tokens(tokens: List[str], columns: Dict[str, int], tag: str):
    """ Converts the loop's Comp_ID column to one letter, as the reader's "conversion" does. """
    if tag in columns and columns[tag] < len(tokens) and tokens[columns[tag]] not in NULL:
        tokens[columns[tag]] = convert_aa3to1(tokens[columns[tag]])


def _field_patterns(fields: List[str]):
    """ The patterns process_frame() picks out a single-value tag's line by: the tag (a Perl regular expression, so
    the dot matches anything) and whitespace. """
    return [re.compile(r"^[" + WS + r"]*" + _ + "[" + WS + "]+", re.I | re.A) for _ in fields]


FIELD_PATTERNS = {"entity": _field_patterns(ENTITY_FIELDS), "assembly": _field_patterns(ASSEMBLY_FIELDS)}


def _single_field(line: str, lines: List[str], x: int, fields: List[str]):
    """ process_create_single_field_section(): the tag the line is for, its value, and the line it ended on. """
    name = None
    for field in fields:
        if re.match(r"^[" + WS + r"]*" + field, line, re.I | re.A):
            name = field
    lead = r"^[" + WS + r"]*" + name + r"[" + WS + r"]*"
    for pattern in (lead + r'"(.*)"', lead + r"'(.*)'", lead + r"(\S+)"):
        match = re.match(pattern, line, re.I | re.A)
        if match:
            return name, match.group(1), x
    if re.match(lead + "$", line, re.I | re.A) and x + 1 < len(lines) and lines[x + 1].startswith(";"):
        x += 2
        value = []
        while x < len(lines) and not lines[x].startswith(";"):
            value.append(lines[x])
            x += 1
        return name, value, x
    return name, None, x


def _process_frame(lines: List[str], fields: Optional[List[str]], patterns, loops, data: dict, on_field=None) -> dict:
    """ process_frame(): goes through a saveframe's lines as the reader does. A line with one of the single-value
    tags in fields is given, with its value, to on_field, which returns what the rest of the frame is read into; a
    loop is given to the handler of the first of the loops (pairs of a loop description and its handler) it has every
    required tag of, with its columns, rows and what the frame is being read into. Anything else is passed over. """
    x = 0
    while x < len(lines):
        line = lines[x]
        if fields and any(_.match(line) for _ in patterns):
            name, value, x = _single_field(line, lines, x, fields)
            data = on_field(name, value, data)
        elif re.match(r"^[" + WS + r"]*loop_", line):
            for description, handler in loops:
                columns = loop_columns(lines, x + 1, description)
                if columns is not None:
                    *rows, x = loop_rows(lines, x, columns)
                    handler(columns, rows, data)
                    break
        x += 1
    return data


def _process_assembly(frame: dict, entity_list: dict):
    """ The assembly's _Entity_assembly loop files an entity under each row's Entity_ID, and gives it that ID. """
    def entity_loop(columns, rows, _):
        for tokens in rows:
            entity_id = _token(tokens, columns, "_Entity_assembly.Entity_ID")
            entity = entity_list.setdefault(entity_id if entity_id is not None else "", {})
            if entity_id is not None and entity_id not in NULL:
                entity["entity_id"] = entity_id

    _process_frame(frame["text"], ASSEMBLY_FIELDS, FIELD_PATTERNS["assembly"], [(ASSEMBLY_LOOP, entity_loop)], {},
                   lambda name, value, data: data)


def _process_entity(frame: dict, entity_list: dict) -> dict:
    def field(name, value, data):
        if name == "_Entity.ID":
            key = value if value is not None else ""
            if key in entity_list:
                return entity_list[key]
            entity_list[key] = data
            data["entity_id"] = value
        elif value is not None and value not in NULL:
            data[name] = value if isinstance(value, str) else "ARRAY"
        return data

    def sequence_loop(columns, rows, data):
        for tokens in rows:
            _convert_tokens(tokens, columns, "_Entity_comp_index.Comp_ID")
            comp_id = _token(tokens, columns, "_Entity_comp_index.Comp_ID")
            number = _token(tokens, columns, "_Entity_comp_index.ID")
            name = (comp_id or "") + (number or "")
            residue = data.setdefault("rlist", {}).setdefault(name, {})
            if "_Entity_comp_index.ID" in columns and number is not None and number not in NULL:
                residue["index"] = number
            if "_Entity_comp_index.Comp_ID" in columns and comp_id is not None and comp_id not in NULL:
                residue["aa"] = comp_id
            residue["name"] = name

    data = _process_frame(frame["text"], ENTITY_FIELDS, FIELD_PATTERNS["entity"], [(ENTITY_LOOP, sequence_loop)],
                          {}, field)
    if "_Entity.Polymer_type" in data:
        data["polymer_class"] = data["_Entity.Polymer_type"]
    return data


def _process_shifts(frame: dict, entity_list: dict):
    def shift_loop(columns, rows, _):
        for tokens in rows:
            _convert_tokens(tokens, columns, "_Atom_chem_shift.Comp_ID")
            entity_id = _token(tokens, columns, "_Atom_chem_shift.Entity_ID")
            residue_name = ((_token(tokens, columns, "_Atom_chem_shift.Comp_ID") or "") +
                            (_token(tokens, columns, "_Atom_chem_shift.Comp_index_ID") or ""))
            atom = _token(tokens, columns, "_Atom_chem_shift.Atom_ID")
            entity = entity_list.setdefault(entity_id if entity_id is not None else "", {})
            residue = entity.setdefault("rlist", {}).setdefault(residue_name, {})
            shift = residue.setdefault("shifts", {}).setdefault(atom if atom is not None else "", [])
            value = _token(tokens, columns, "_Atom_chem_shift.Val")
            if "_Atom_chem_shift.Val" in columns and value is not None and value not in NULL:
                shift.append(value)

    _process_frame(frame["text"], None, None, [(SHIFT_LOOP, shift_loop), (AMBIGUITY_LOOP, lambda *_: None)], {})


def _update_entity(entity: dict):
    """ update_entity(): the residues in order of their number. Names that aren't letters then a number (5CM10, a
    nonstandard residue whose code starts with a digit) all sort as 0; Perl leaves them in the order of its hash,
    and this in the entry's. """
    rlist = entity.setdefault("rlist", {})
    entity["name_array"] = sorted(rlist, key=_numeric_part)
    entity["sequence"] = "".join(convert_aa3to1(rlist[_].get("aa")) or "" for _ in entity["name_array"])
    if not entity["name_array"]:
        # Looking up the first residue's author_index autovivifies a residue named ""
        rlist.setdefault("", {})


def read_avs_input(text: str) -> dict:
    """ What AVS reads from the text of the entry avs_rs.entry_text() makes: the entities, in the order the reader
    makes them, each with its ID (None for one only the shifts name), polymer type, residues (the ones in its
    name_array first, in that order, then the rest) and sequence (None if it has none), each residue with its name
    (as AVS names it in the report), the name field the reader gave it (None for one only the shifts name), Comp_ID,
    number, whether it's in name_array and its shifts (atom name and values, in the order they're read). """
    entity_list = {}
    for frame in read_raw_frames(text):
        if frame["type"] == "assembly":
            _process_assembly(frame, entity_list)
        elif frame["type"] == "entity":
            data = _process_entity(frame, entity_list)
            # process_entity_frame() updates the entity filed under the frame's _Entity.ID ("" if it had none), if
            # there is one: a frame without an _Entity.ID isn't filed, and so updates nothing unless something else
            # is filed under ""
            key = data.get("entity_id")
            key = key if key is not None else ""
            if frame["text"] and key in entity_list:
                _update_entity(entity_list[key])
        elif frame["type"] == "assigned_chemical_shifts":
            _process_shifts(frame, entity_list)

    entities = []
    for entity_key, entity in entity_list.items():
        rlist = entity.get("rlist", {})
        listed = entity.get("name_array")
        in_name_array = set(listed or [])
        residues = []
        for key in (listed or []) + [_ for _ in rlist if _ not in in_name_array]:
            residue = rlist.get(key, {})
            residues.append({"key": key, "name": residue.get("name"), "aa": residue.get("aa"),
                             "index": residue.get("index"), "listed": key in in_name_array,
                             "shifts": list(residue["shifts"].items()) if "shifts" in residue else None})
        entities.append({"key": entity_key, "entity_id": entity.get("entity_id"),
                         "polymer_class": entity.get("polymer_class"), "sequence": entity.get("sequence"),
                         "has_name_array": listed is not None, "residues": residues})
    return {"entities": entities}
