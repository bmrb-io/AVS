//! validate_assignments_31.pl, for the two reports the release makes: the full report (-nitrogen -fmean -aromatic
//! -std) and the anomalous report (-anomalous -star-output, which implies the same options), made in one pass.
//!
//! It works on what the Perl reader takes from the entry (python/avs_rs/input.py), and gives the same
//! reports, but for two things that Perl takes from the order of its hashes, which is random unless PERL_HASH_SEED is
//! fixed, and depends on the build of perl when it is:
//!
//! - the residues in an "HN Overlap" line are listed as Perl lists them, but going through the residues in the order
//!   of the entities and their sequences, rather than the hashes';
//! - atoms whose names give them the same place in the shift order (H1, H2, H3, HN and HXT all do) are listed in the
//!   order the entry has them.
//!
//! Sums of chi-square terms are also added up in a fixed order rather than the hashes', which can change their last
//! bit, but chisqrprob() rounds what it makes of them to five significant digits.
//!
//! Typing is where the Perl spends its time: for each amino acid it tries every way of giving the residue's carbon
//! shifts to the amino acid's carbons, and keeps the best chisqrprob(). chisqrprob() never rises as the chi-square
//! rises (it drops where its approximation changes, at a square root of 1.9), so the best is the one for the smallest
//! chi-square, which is an assignment problem: this solves it with the Hungarian algorithm.

use crate::chisq::chisqrprob;
use crate::perl::{fmt, fmt_e, fmt_f, num, pow};
use crate::tables::{tables, Rule, Tables};
use serde::Deserialize;
use std::cmp::Ordering;
use std::collections::{HashMap, HashSet};
use std::fmt::Write;

const AMINO_ACIDS: [&str; 20] = ["A", "C", "D", "E", "F", "G", "H", "I", "K", "L", "M", "N", "P", "Q", "R", "S", "T", "V", "W", "Y"];
const CARBON_TYPES: [&str; 14] = ["CA", "CB", "CG", "CG1", "CG2", "CD", "CD1", "CD2", "CE", "CE1", "CZ", "CZ2", "CZ3", "CH2"];
/// @nuclei_alist, with -nitrogen
const NUCLEI: [&str; 3] = ["C", "H", "N"];
/// @nuclei_alist_bmrb, the order of the STAR output's columns
const NUCLEI_STAR: [&str; 3] = ["H", "C", "N"];
const TYPE_SUM_CHECK: f64 = 0.999;
const MIN_SHIFT_PROB: f64 = 0.001;
const MIN_RULE_CONSISTENCY: f64 = 0.99;
const H_TOLERANCE: f64 = 0.04;

#[derive(Deserialize, Debug)]
pub struct Input {
    pub entities: Vec<EntityIn>,
}

#[derive(Deserialize, Debug)]
pub struct EntityIn {
    pub entity_id: Option<String>,
    pub polymer_class: Option<String>,
    pub sequence: Option<String>,
    pub has_name_array: bool,
    pub residues: Vec<ResidueIn>,
}

#[derive(Deserialize, Debug)]
pub struct ResidueIn {
    /// The residue's key in the entity's rlist, which AVS names it by
    pub key: String,
    /// Its name field, which the HN overlap lines name it by
    pub name: Option<String>,
    pub aa: Option<String>,
    pub index: Option<String>,
    /// Whether it's in the entity's name_array, which AVS reports the residues of
    pub listed: bool,
    pub shifts: Option<Vec<(String, Vec<String>)>>,
}

pub struct Reports {
    pub full: String,
    pub anomalous: String,
    /// The Perl's -anno_ltr output: the table of anomalous, suspicious and duplicate shifts that annotators send to
    /// the author
    pub letter: String,
}

/// What a run on part of an entry is of: one chain's shifts in one assigned chemical shift list.
#[derive(Deserialize, Debug)]
pub struct Scope {
    /// The chain's Entity_assembly_ID, written in the STAR report and the letter in place of the Perl's 1
    pub chain_id: String,
    /// The shift list's ID, written in the STAR report's Assigned_chem_shift_list_ID
    pub list_id: String,
    /// The shift list's saveframe name
    pub list_name: String,
}

/// One run of run_entry(): what AVS reads from a copy of the entry with only the shifts of the scope.
#[derive(Deserialize, Debug)]
pub struct ScopedInput {
    #[serde(flatten)]
    pub scope: Scope,
    pub input: Input,
}

/// The reports on an entry as a whole, from a run on each chain of each shift list.
pub struct EntryReports {
    pub full: String,
    pub star: String,
    pub letter: String,
    /// Whether any residue has one of the overall statuses the STAR report was asked for
    pub reported: bool,
}

/// What a run makes, before it's put into reports.
struct Parts {
    full: String,
    star_residues: String,
    star_shifts: String,
    star_prtl: String,
    letter_rows: String,
    mistyped_rows: String,
    reported: bool,
}

/// A row of the annotator letter's table for a shift whose comment is (A), (S) or (D), as the Perl lays it out:
/// its padding goes by the lengths of the values, for those lengths it was written for.
fn letter_row(mol: &str, index: &str, comp_id: &str, atom: &str, value: &str, code: &str, mean: &str, std: &str) -> String {
    let spaces = |count: usize| " ".repeat(count);
    let ws1 = match index.len() { 2 => 6, 3 => 5, 4 => 3, _ => 7 };
    let ws3 = match atom.len() { 2 => 6, 4 => 4, 1 => 7, _ => 5 };
    let before_code = match value.len() { 6 => 4, 4 => 6, 3 => 7, 5 => 5, 7 => 3, 8 => 2, _ => 4 };
    let std_info = format!("{} ", std);
    let expected = if mean.is_empty() {
        format!("     .         {}", std_info)
    } else {
        match mean.len() {
            5 => format!("     {}     {}", mean, std_info),
            6 => format!("    {}    {}", mean, std_info),
            length @ (1..=4 | 7 | 8) => format!("     {}{}{}", mean, spaces(10 - length), std_info),
            // The Perl has no case for a longer mean, and leaves the expected shift and its deviation out
            _ => String::new(),
        }
    };
    let ws4 = match std_info.len() { 3 => 5, 5 => 3, 6 => 2, 2 => 6, 1 => 7, _ => 4 };
    format!(
        " {:<4}{}{}{}     {}{}{}{}{}{}{} ?       ? \n",
        mol, index, spaces(ws1), comp_id, atom, spaces(ws3), value, spaces(before_code), code, expected, spaces(ws4)
    )
}

fn first(values: &[String]) -> &str {
    values.first().map(String::as_str).unwrap_or("")
}

fn convert_aa1to3(aa: &str) -> String {
    const NAMES: [(&str, &str, &str); 20] = [
        ("A", "ALA", "Ala"), ("R", "ARG", "Arg"), ("N", "ASN", "Asn"), ("D", "ASP", "Asp"), ("C", "CYS", "Cys"),
        ("Q", "GLN", "Gln"), ("E", "GLU", "Glu"), ("G", "GLY", "Gly"), ("H", "HIS", "His"), ("I", "ILE", "Ile"),
        ("L", "LEU", "Leu"), ("K", "LYS", "Lys"), ("M", "MET", "Met"), ("F", "PHE", "Phe"), ("P", "PRO", "Pro"),
        ("S", "SER", "Ser"), ("T", "THR", "Thr"), ("W", "TRP", "Trp"), ("Y", "TYR", "Tyr"), ("V", "VAL", "Val"),
    ];
    let upper = aa.to_uppercase();
    NAMES
        .iter()
        .find(|(one, three, _)| upper == *one || upper == *three)
        .map(|(_, _, name)| name.to_string())
        .unwrap_or_else(|| aa.to_string())
}

/// star_residue()'s Comp_ID: three letters, in capitals, quoted if STAR can't take it as it is.
fn star_comp_id(aa: &str) -> String {
    let comp_id = convert_aa1to3(aa).to_uppercase();
    let lower = comp_id.to_lowercase();
    let reserved = ["data_", "save_", "loop_", "stop_", "global_"].iter().any(|prefix| lower.starts_with(prefix));
    if comp_id.is_empty()
        || comp_id.bytes().any(|c| matches!(c, b' ' | b'\t' | b'\n' | b'\r' | b'\x0b' | b'\x0c'))
        || comp_id.starts_with(['_', '$', '#', '\'', '"', ';', '[', ']'])
        || reserved
    {
        if comp_id.contains('\'') {
            return format!("\"{}\"", comp_id);
        }
        return format!("'{}'", comp_id);
    }
    comp_id
}

/// Where an atom goes in the shift order: AVS sorts atom names by the number Perl makes of the place of their second
/// letter in "", A, B, G, D, E, Z, H (8 for none, down to 1 for H; nothing for any other letter) followed by
/// 1 / (1 + the number in the rest of the name), largest first.
fn order_key(atom: &str) -> f64 {
    let bytes = atom.as_bytes();
    // substr($atom, 1, 1) is "" (or undef, which looks up the same) when there's no second character
    let place = match bytes.get(1) {
        None => "8",
        Some(b'A') => "7",
        Some(b'B') => "6",
        Some(b'G') => "5",
        Some(b'D') => "4",
        Some(b'E') => "3",
        Some(b'Z') => "2",
        Some(b'H') => "1",
        Some(_) => "",
    };
    let rest = String::from_utf8_lossy(bytes.get(2..).unwrap_or(&[]));
    num(&format!("{}{}", place, fmt(1.0 / (1.0 + num(&rest)))))
}

/// The atoms in shift order, largest key first; atoms with the same key keep their order.
fn shift_order<'a>(atoms: impl Iterator<Item = &'a str>) -> Vec<&'a str> {
    let mut keyed: Vec<(f64, &str)> = atoms.map(|atom| (order_key(atom), atom)).collect();
    keyed.sort_by(|a, b| b.0.partial_cmp(&a.0).unwrap_or(Ordering::Equal));
    keyed.into_iter().map(|(_, atom)| atom).collect()
}

/// The smallest total cost of giving each row a different column (there must be no more rows than columns), and
/// the column each row gets: the Hungarian algorithm.
fn assign(cost: &[Vec<f64>]) -> Vec<usize> {
    let rows = cost.len();
    let columns = cost.first().map_or(0, Vec::len);
    debug_assert!(rows <= columns);
    // A cost that isn't a number (from a shift that isn't one) is taken to be the largest there is, so the
    // algorithm always ends
    let at = |row: usize, column: usize| {
        let value = cost[row - 1][column - 1];
        if value.is_nan() { f64::MAX } else { value }
    };
    let mut u = vec![0.0; rows + 1];
    let mut v = vec![0.0; columns + 1];
    let mut owner = vec![0usize; columns + 1];
    let mut way = vec![0usize; columns + 1];
    for row in 1..=rows {
        owner[0] = row;
        let mut j0 = 0;
        let mut min_v = vec![f64::INFINITY; columns + 1];
        let mut used = vec![false; columns + 1];
        loop {
            used[j0] = true;
            let i0 = owner[j0];
            let mut delta = f64::INFINITY;
            let mut j1 = 0;
            for j in 1..=columns {
                if !used[j] {
                    let current = at(i0, j) - u[i0] - v[j];
                    if current < min_v[j] {
                        min_v[j] = current;
                        way[j] = j0;
                    }
                    if min_v[j] < delta || j1 == 0 {
                        delta = min_v[j];
                        j1 = j;
                    }
                }
            }
            for j in 0..=columns {
                if used[j] {
                    u[owner[j]] += delta;
                    v[j] -= delta;
                } else {
                    min_v[j] -= delta;
                }
            }
            j0 = j1;
            if owner[j0] == 0 {
                break;
            }
        }
        loop {
            let j1 = way[j0];
            owner[j0] = owner[j1];
            j0 = j1;
            if j0 == 0 {
                break;
            }
        }
    }
    let mut assigned = vec![0; rows];
    for j in 1..=columns {
        if owner[j] != 0 {
            assigned[owner[j] - 1] = j - 1;
        }
    }
    assigned
}

struct Typing<'a> {
    tables: &'a Tables,
    /// The letters in the entry's sequences, which deltaPrior() gives a prior of 1 (and the rest 0)
    present: &'a HashSet<char>,
}

impl Typing<'_> {
    fn prior(&self, aa: &str) -> f64 {
        if aa.chars().next().is_some_and(|letter| self.present.contains(&letter)) { 1.0 } else { 0.0 }
    }

    /// bayesianProbabilityByChiSquare(): the shifts taken as the atoms they're assigned to.
    fn by_chi_square(&self, aa: &str, shifts: &[(&str, f64)]) -> f64 {
        let mut test = 0.0;
        let mut freedom = 0;
        for (atom, value) in shifts {
            if let Some(stat) = self.tables.stat(aa, atom) {
                if stat.count != 0.0 {
                    freedom += 1;
                    test += pow(value - stat.mean.value, 2.0) / stat.variance;
                }
            }
        }
        if freedom == 0 {
            return 0.0;
        }
        chisqrprob(freedom, test).value * self.prior(aa)
    }

    /// allBayesianProbCombinations(): the best of the shifts given to any of the amino acid's carbons.
    fn all_combinations(&self, aa: &str, shifts: &[(&str, f64)]) -> f64 {
        let prior = self.prior(aa);
        if prior == 0.0 {
            return 0.0;
        }
        let types = &self.tables.type_lists[aa];
        let stats: Vec<_> = types.iter().map(|atom| self.tables.stat(aa, atom).expect("a typing carbon has statistics")).collect();
        let cost = |t: usize, s: usize| pow(shifts[s].1 - stats[t].mean.value, 2.0) / stats[t].variance;
        // (type, shift) pairs: each shift gets its own type if there are no more shifts than types, and each type its
        // own shift if there are
        let mut pairs: Vec<(usize, usize)> = if shifts.len() <= types.len() {
            let matrix: Vec<Vec<f64>> = (0..shifts.len()).map(|s| (0..types.len()).map(|t| cost(t, s)).collect()).collect();
            assign(&matrix).into_iter().enumerate().map(|(s, t)| (t, s)).collect()
        } else {
            let matrix: Vec<Vec<f64>> = (0..types.len()).map(|t| (0..shifts.len()).map(|s| cost(t, s)).collect()).collect();
            assign(&matrix).into_iter().enumerate().collect()
        };
        pairs.sort();
        let test: f64 = pairs.iter().fold(0.0, |sum, &(t, s)| sum + cost(t, s));
        chisqrprob(pairs.len() as u32, test).value * prior
    }

    /// createPRTL(): each amino acid's probability, normalized, largest first. Regime 0 (all_combinations false)
    /// takes the shifts as their own atoms for the residue's own amino acid; regime 4 doesn't.
    fn prtl(&self, shifts: &[(&str, f64)], actual: &str, all_combinations: bool) -> Vec<(&'static str, f64)> {
        let mut list: Vec<(&'static str, f64)> = Vec::with_capacity(20);
        let mut total = 0.0;
        for aa in AMINO_ACIDS {
            let p = if aa == actual && !all_combinations {
                self.by_chi_square(aa, shifts)
            } else {
                self.all_combinations(aa, shifts)
            };
            list.push((aa, p));
            total += p;
        }
        if total > 0.0 {
            for entry in &mut list {
                entry.1 /= total;
            }
        }
        list.sort_by(|a, b| b.1.partial_cmp(&a.1).unwrap_or(Ordering::Equal));
        list
    }
}

/// Whether the amino acid is among those that make up the first 0.999 of the PRTL.
fn typed_as(prtl: &[(&str, f64)], aa: &str) -> bool {
    let mut sum = 0.0;
    prtl.iter().any(|(typed, p)| {
        let within = sum <= TYPE_SUM_CHECK;
        sum += p;
        within && *typed == aa
    })
}

#[derive(Default)]
struct Counts(HashMap<String, i64>);

impl Counts {
    fn add(&mut self, key: &str) {
        *self.0.entry(key.to_string()).or_default() += 1;
    }
    fn get(&self, key: &str) -> i64 {
        self.0.get(key).copied().unwrap_or(0)
    }
}

/// Makes the full and anomalous reports on what AVS reads from entry entry_id.
/// The release's two reports: the STAR report has the residues that are anomalous overall.
pub fn run(entry_id: &str, input: &Input) -> Reports {
    run_with(entry_id, input, &["Anomalous"])
}

/// As run(), with the STAR report holding the residues whose overall status is one of star_statuses: the Perl's
/// -anomalous ("Anomalous"), -suspicious ("Suspicious") and -notconsistent (both) with -star-output. Residues
/// AVS doesn't support are in it whatever is asked for, as in the Perl's.
pub fn run_with(entry_id: &str, input: &Input, star_statuses: &[&str]) -> Reports {
    let parts = analyse(entry_id, input, star_statuses, None);
    Reports {
        full: parts.full,
        anomalous: star_report(entry_id, &parts.star_residues, &parts.star_shifts, &parts.star_prtl, false),
        letter: letter(&parts.letter_rows, ""),
    }
}

/// The reports on an entry from a run on each chain of each assigned chemical shift list (AVS files shifts by entity,
/// residue and atom, so in one run it checks only the first value it's given for an atom). They differ from run()'s:
/// the STAR report has each chain's Entity_assembly_ID and an Assigned_chem_shift_list_ID column, and can be asked
/// for Mistyped residues, which the Perl never puts in it; the letter has each chain's ID, and a table of the
/// mistyped residues; and with more than one run, each has its own full report under a heading, and its rows of the
/// letter under one.
pub fn run_entry(entry_id: &str, runs: &[ScopedInput], star_statuses: &[&str]) -> EntryReports {
    let mut full = String::new();
    let (mut residues, mut shifts, mut prtl) = (String::new(), String::new(), String::new());
    let (mut letter_rows, mut mistyped_rows) = (String::new(), String::new());
    let mut reported = false;
    let several = runs.len() > 1;
    for run in runs {
        let parts = analyse(entry_id, &run.input, star_statuses, Some(&run.scope));
        let heading = format!("Assigned chemical shift list {} ({}), chain {}", run.scope.list_id, run.scope.list_name, run.scope.chain_id);
        if several {
            write!(full, "\n===========================================================================\n{}\n===========================================================================\n", heading).unwrap();
        }
        full.push_str(&parts.full);
        residues.push_str(&parts.star_residues);
        shifts.push_str(&parts.star_shifts);
        prtl.push_str(&parts.star_prtl);
        for (rows, part) in [(&mut letter_rows, &parts.letter_rows), (&mut mistyped_rows, &parts.mistyped_rows)] {
            if !part.is_empty() {
                if several {
                    write!(rows, "{}{}:\n", if rows.is_empty() { "" } else { "\n" }, heading).unwrap();
                }
                rows.push_str(part);
            }
        }
        reported |= parts.reported;
    }
    EntryReports { full, star: star_report(entry_id, &residues, &shifts, &prtl, true), letter: letter(&letter_rows, &mistyped_rows), reported }
}

fn analyse(entry_id: &str, input: &Input, star_statuses: &[&str], scope: Option<&Scope>) -> Parts {
    let chain = scope.map_or("1", |scope| scope.chain_id.as_str());
    // The last column of the STAR report's rows, in run_entry()'s
    let list_column = scope.map_or(String::new(), |scope| format!("{} ", scope.list_id));
    let mut mistyped_rows = String::new();
    let mut reported = false;
    let tables = tables();
    let type_precision = ((-1.0 * (1.0f64 - TYPE_SUM_CHECK).ln()) / 10f64.ln()).trunc() as i32;
    let scale = 10f64.powi(type_precision);

    let present: HashSet<char> = input.entities.iter().filter_map(|entity| entity.sequence.as_deref()).flat_map(str::chars).collect();
    let typing = Typing { tables, present: &present };

    let mut entities: Vec<&EntityIn> = input.entities.iter().collect();
    entities.sort_by(|a, b| {
        num(a.entity_id.as_deref().unwrap_or("")).partial_cmp(&num(b.entity_id.as_deref().unwrap_or(""))).unwrap_or(Ordering::Equal)
    });

    // HN overlaps: residues whose H and N shifts are both within the tolerance of another's
    let mut overlaps: HashMap<*const ResidueIn, Vec<String>> = HashMap::new();
    {
        let distance2_test = H_TOLERANCE * H_TOLERANCE * 8.0;
        let mut amides = Vec::new();
        for entity in &entities {
            for residue in &entity.residues {
                let Some(shifts) = &residue.shifts else { continue };
                let h = shifts.iter().find(|(atom, _)| atom == "H");
                let n = shifts.iter().find(|(atom, _)| atom == "N");
                if let (Some(h), Some(n)) = (h, n) {
                    let label = format!("{}.{}", entity.entity_id.as_deref().unwrap_or(""), residue.name.as_deref().unwrap_or(""));
                    amides.push((residue as *const ResidueIn, num(first(&h.1)), num(first(&n.1)), label));
                }
            }
        }
        for (r1, h1, n1, label1) in &amides {
            for (r2, h2, n2, label2) in &amides {
                if r1 == r2 {
                    continue;
                }
                if pow(h1 - h2, 2.0) + pow(n1 - n2, 2.0) <= distance2_test {
                    overlaps.entry(*r1).or_default().push(label2.clone());
                    overlaps.entry(*r2).or_default().push(label1.clone());
                }
            }
        }
    }

    let mut full = String::new();
    full.push_str("\nAssignment Validation Software (AVS)\n");
    full.push_str("(c) Hunter Moseley and Gaetano Montelione, 2004\n");
    full.push_str("\n\n");

    let mut star_residues = String::new();
    let mut star_shifts = String::new();
    let mut star_prtl = String::new();
    let mut letter_rows = String::new();
    let mut error_summary = String::new();
    let mut typing_counts = Counts::default();
    let mut shift_counts = Counts::default();
    let mut overall_counts = Counts::default();
    let mut rule_counts = Counts::default();

    for entity in &entities {
        if !entity.has_name_array {
            continue;
        }
        let entity_id = entity.entity_id.as_deref().unwrap_or("");
        for residue in entity.residues.iter().filter(|residue| residue.listed) {
            // Every residue is reported, shifts or none: the script's first look for each residue's carbon shifts
            // (exists $$residue{"shifts"}{$atom}) gives one without any an empty list of them
            let shifts: &[(String, Vec<String>)] = residue.shifts.as_deref().unwrap_or(&[]);
            let full_name = format!("{}.{}", entity_id, residue.key);
            let aa = residue.aa.as_deref().unwrap_or("");
            let index = residue.index.as_deref().unwrap_or("");
            let comp_id = star_comp_id(aa);
            let polypeptide = entity.polymer_class.as_deref().is_some_and(|class| class.contains("polypeptide"));

            if !polypeptide || !AMINO_ACIDS.contains(&aa) {
                if !index.is_empty() {
                    writeln!(star_residues, "1 {} {} {} {} UNSUPPORTED . . . . . . . {} 1{}", chain, entity_id, index, comp_id, entry_id, if scope.is_some() { format!(" {}", list_column) } else { String::new() }).unwrap();
                }
                write!(full, "{} Overall Status: Residue type {} not supported.\n\n\n\n", full_name, aa).unwrap();
                continue;
            }

            // Typing
            let typing_shifts: Vec<(&str, f64)> = CARBON_TYPES
                .iter()
                .filter_map(|atom| shifts.iter().find(|(name, _)| name == atom).map(|(_, values)| (*atom, num(first(values)))))
                .collect();
            let (typing_status, prtl) = if typing_shifts.is_empty() {
                ("Indeterminable", Vec::new())
            } else {
                let prtl = typing.prtl(&typing_shifts, aa, false);
                let status = if typed_as(&prtl, aa) {
                    "Consistent"
                } else if typed_as(&typing.prtl(&typing_shifts, aa, true), aa) {
                    "Suspicious"
                } else {
                    "Mistyped"
                };
                (status, prtl)
            };
            typing_counts.add(typing_status);

            // Each shift against the statistics for its atom
            let mut flags: HashSet<String> = HashSet::new();
            let mut comments: HashMap<&str, &str> = HashMap::new();
            for (atom, values) in shifts {
                let nucleus = atom.get(0..1).unwrap_or("");
                let category = match tables.stat(aa, atom) {
                    Some(stat) => {
                        let value = num(first(values));
                        if value < stat.min || value > stat.max {
                            comments.insert(atom, "(A)");
                            "Anomalous"
                        } else if chisqrprob(1, pow(stat.mean.value - value, 2.0) / stat.variance).value < MIN_SHIFT_PROB {
                            comments.insert(atom, "(S)");
                            "Suspicious"
                        } else if values.len() > 1 {
                            comments.insert(atom, "(D)");
                            "Duplicate"
                        } else {
                            "Consistent"
                        }
                    }
                    None => {
                        comments.insert(atom, "(U)");
                        "Unknown"
                    }
                };
                flags.insert(format!("{}_{}", nucleus, category));
                shift_counts.add(&format!("{}_{}", nucleus, category));
            }
            let status_of = |nucleus: &str| -> &'static str {
                for category in ["Anomalous", "Suspicious", "Unknown", "Duplicate", "Consistent"] {
                    if flags.contains(&format!("{}_{}", nucleus, category)) {
                        return category;
                    }
                }
                "Indeterminable"
            };
            let statuses: Vec<&str> = NUCLEI.iter().map(|nucleus| status_of(nucleus)).collect();

            // Shift order rules
            let value_of = |atom: &str| shifts.iter().find(|(name, _)| name == atom).map(|(_, values)| num(first(values)));
            let breaks: Vec<&Rule> = tables
                .rules
                .get(aa)
                .map(|rules| {
                    rules
                        .iter()
                        .filter(|rule| {
                            rule.consistency.value >= MIN_RULE_CONSISTENCY
                                && matches!((value_of(&rule.shift1), value_of(&rule.shift2)), (Some(a), Some(b)) if a < b)
                        })
                        .collect()
                })
                .unwrap_or_default();
            let rule_status = if breaks.is_empty() { "Consistent" } else { "Suspicious" };
            rule_counts.add(rule_status);

            let overall = if typing_status == "Mistyped" {
                "Mistyped"
            } else if statuses.contains(&"Anomalous") {
                "Anomalous"
            } else if typing_status == "Suspicious" || statuses.contains(&"Suspicious") || rule_status == "Suspicious" {
                "Suspicious"
            } else if statuses.contains(&"Unknown") || statuses.contains(&"Duplicate") {
                "Clerical"
            } else if typing_status == "Consistent" || statuses.contains(&"Consistent") || rule_status == "Consistent" {
                "Consistent"
            } else {
                "Indeterminable"
            };
            overall_counts.add(overall);

            let truncated = |p: f64| (p * scale).trunc() / scale;
            let sorted_shifts = |nucleus: &str| shift_order(shifts.iter().map(|(atom, _)| atom.as_str()).filter(|atom| atom.starts_with(nucleus)));
            let shift_values = |atom: &str| shifts.iter().find(|(name, _)| name == atom).map(|(_, values)| values.as_slice()).unwrap_or(&[]);
            let chi_square_of = |atom: &str| {
                let stat = tables.stat(aa, atom).expect("only atoms with statistics are tested");
                chisqrprob(1, pow(stat.mean.value - num(first(shift_values(atom))), 2.0) / stat.variance)
            };

            // The full report
            write!(full, "{}\tOverall: {} \tTyping: {}", full_name, overall, typing_status).unwrap();
            write!(full, " \tSRO: {}", rule_status).unwrap();
            for (nucleus, status) in NUCLEI.iter().zip(&statuses) {
                write!(full, " \t{} Shifts: {}", nucleus, status).unwrap();
            }
            full.push_str("\n\n");
            if !prtl.is_empty() {
                full.push_str("\tPRTL>>\t");
                for (typed, p) in &prtl {
                    let value = truncated(*p);
                    if value > 0.0 {
                        write!(full, "{} {}   ", typed, fmt(value)).unwrap();
                    }
                }
                full.push('\n');
            }
            full.push('\n');
            if let Some(overlap) = overlaps.get(&(residue as *const ResidueIn)) {
                write!(full, "\tHN Overlap>>\t {}\n\n", overlap.join(" ")).unwrap();
            }
            if typing_status != "Consistent" && typing_status != "Indeterminable" {
                writeln!(error_summary, "{}\tTyping: {}", full_name, typing_status).unwrap();
            }
            for nucleus in NUCLEI {
                let atoms = sorted_shifts(nucleus);
                if atoms.is_empty() {
                    continue;
                }
                write!(full, "\t{} Shift Assignments>>", nucleus).unwrap();
                for (x, atom) in atoms.iter().enumerate() {
                    if x > 0 && x % 6 == 0 {
                        full.push_str("\n\t\t\t");
                    }
                    let comment = comments.get(atom).copied().unwrap_or("");
                    let value = first(shift_values(atom));
                    write!(full, " \t{} :: {}{}\t", atom, value, comment).unwrap();
                    if !comment.is_empty() {
                        let extra = if comment != "(U)" {
                            let stat = tables.stat(aa, atom).unwrap();
                            format!(
                                ",\t Expected = {}, Std = {}, ChiSquare = {}",
                                fmt_f(stat.mean.value, 5, 2),
                                fmt_f(stat.variance.sqrt(), 5, 4),
                                fmt_e(chi_square_of(atom).value, 6, 4)
                            )
                        } else {
                            String::new()
                        };
                        writeln!(error_summary, "{}\t{} = {}{}{}", full_name, atom, value, comment, extra).unwrap();
                    }
                }
                full.push('\n');
                // -fmean: the means are always printed
                write!(full, "\tAve {} Shift Values>>", nucleus).unwrap();
                let invisible = tables.invisible.get(aa);
                let all_atoms = ave_atoms(tables, aa);
                let mean_atoms = shift_order(
                    all_atoms.iter().map(String::as_str).filter(|atom| atom.starts_with(nucleus) && !invisible.is_some_and(|hidden| hidden.contains(*atom))),
                );
                for (x, atom) in mean_atoms.iter().enumerate() {
                    if x > 0 && x % 6 == 0 {
                        full.push_str("\n\t\t\t");
                    }
                    let stat = tables.stat(aa, atom).unwrap();
                    write!(full, " \t{} :: {}({})", atom, stat.mean.text, fmt(stat.variance.sqrt())).unwrap();
                }
                full.push('\n');
                full.push('\n');
            }
            if !breaks.is_empty() {
                full.push_str("\tSRO Rule Breaks>> ");
                for (count, rule) in breaks.iter().enumerate() {
                    if (count + 1) % 5 == 0 {
                        full.push_str("\n\t\t");
                    }
                    write!(full, " \t({} > {} : {})", rule.shift1, rule.shift2, fmt_f(rule.consistency.value, 5, 4)).unwrap();
                    writeln!(error_summary, "{}\tSRO Rule Break>>  {} > {} : {}", full_name, rule.shift1, rule.shift2, rule.consistency.text).unwrap();
                }
                full.push('\n');
            }
            full.push_str("\n\n");

            // The annotator letter has the anomalous, suspicious and duplicate shifts of every residue
            for nucleus in NUCLEI {
                for atom in sorted_shifts(nucleus) {
                    let code = comments.get(atom).copied().unwrap_or("").trim_matches(|c| c == '(' || c == ')');
                    if !["A", "S", "D"].contains(&code) {
                        continue;
                    }
                    let stat = tables.stat(aa, atom).expect("a shift with one of these comments has statistics");
                    letter_rows.push_str(&letter_row(chain, index, &comp_id, atom, first(shift_values(atom)), code, &stat.mean.text, &fmt(stat.variance.sqrt())));
                }
            }

            // The letter's table of mistyped residues: the carbon shifts typing went by, and what they fit
            if overall == "Mistyped" {
                let carbons: Vec<String> = typing_shifts.iter().map(|(atom, _)| format!("{} {}", atom, first(shift_values(atom)))).collect();
                let fits: Vec<String> = prtl
                    .iter()
                    .map(|(typed, p)| (typed, truncated(*p)))
                    .filter(|(_, value)| *value > 0.0)
                    .take(3)
                    .map(|(typed, value)| format!("{} {}", convert_aa1to3(typed).to_uppercase(), fmt(value)))
                    .collect();
                writeln!(mistyped_rows, " {:<4}{:<8}{:<8}{}", chain, index, comp_id, carbons.join(", ")).unwrap();
                writeln!(mistyped_rows, "                     fit: {}", if fits.is_empty() { "no residue type in the sequence".to_string() } else { fits.join(", ") }).unwrap();
            }

            // The STAR report has only the residues with the overall statuses asked for
            if !star_statuses.contains(&overall) {
                continue;
            }
            reported = true;
            let start = format!(" 1 {} {} {} {} ", chain, entity_id, index, comp_id);
            let end = format!(" {} 1 {}", entry_id, list_column);
            let mut row = format!("{}{} {} {} ", start, overall, typing_status, rule_status);
            for nucleus in NUCLEI_STAR {
                write!(row, "{} ", statuses[NUCLEI.iter().position(|other| *other == nucleus).unwrap()]).unwrap();
            }
            if breaks.is_empty() {
                write!(star_residues, "{} . . {}\n", row, end).unwrap();
            } else {
                for (x, rule) in breaks.iter().enumerate() {
                    if x > 0 {
                        row = format!("{}. . . . . . ", start);
                    }
                    write!(star_residues, "{} \"{} > {}\" {} {}\n", row, rule.shift1, rule.shift2, fmt_f(rule.consistency.value, 5, 4), end).unwrap();
                }
            }
            for nucleus in NUCLEI {
                for atom in sorted_shifts(nucleus) {
                    let comment = comments.get(atom).copied().unwrap_or("");
                    let typing_code = if comment.is_empty() {
                        " . ".to_string()
                    } else {
                        format!(" {} ", comment.trim_matches(|c| c == '(' || c == ')'))
                    };
                    let stat = tables.stat(aa, atom);
                    let std_info = format!("{} ", fmt(stat.map_or(0.0f64, |stat| stat.variance).sqrt()));
                    let expected = match stat {
                        Some(stat) => format!("{} {} ", stat.mean.text, std_info),
                        None => format!(". {} ", std_info),
                    };
                    let chi_square = if comment != "(U)" { format!("{} ", fmt_e(chi_square_of(atom).value, 6, 4)) } else { ".".to_string() };
                    write!(star_shifts, "{}{} {}{}{}{}{}\n", start, atom, first(shift_values(atom)), typing_code, expected, chi_square, end).unwrap();
                }
            }
            for (typed, p) in &prtl {
                let value = truncated(*p);
                if value > 0.0 {
                    write!(star_prtl, "{}{} {} {}\n", start, convert_aa1to3(typed).to_uppercase(), fmt(value), end).unwrap();
                }
            }
        }
    }

    // The full report's summary
    full.push_str("\n\n");
    full.push_str("###########################################################################\n\n");
    full.push_str("Overall Results:\n\n\t");
    for category in ["Consistent", "Clerical", "Suspicious", "Anomalous", "Mistyped", "Indeterminable"] {
        write!(full, "      #{}: {:>3}", category, overall_counts.get(category)).unwrap();
    }
    full.push('\n');
    full.push_str("\n\n");
    full.push_str("Typing Results:\n\n\t");
    for category in ["Consistent", "Suspicious", "Mistyped", "Indeterminable"] {
        write!(full, "      #{}: {:>3}", category, typing_counts.get(category)).unwrap();
    }
    full.push('\n');
    full.push_str("\n\n");
    full.push_str("Shift Relative Order (SRO) Results:\n\n\t");
    for category in ["Consistent", "Suspicious"] {
        write!(full, "      #{}: {:>3}", category, rule_counts.get(category)).unwrap();
    }
    full.push('\n');
    for nucleus in NUCLEI {
        full.push_str("\n\n");
        write!(full, "{} Shift Results:\n\n\t", nucleus).unwrap();
        for category in ["Consistent", "Duplicate", "Unknown", "Suspicious", "Anomalous"] {
            write!(full, "      #{}:{:>4}", category, shift_counts.get(&format!("{}_{}", nucleus, category))).unwrap();
        }
        full.push('\n');
    }
    if !error_summary.is_empty() {
        full.push_str("\n\n\nError Summary:\n\n");
        full.push_str(&error_summary);
    }

    Parts { full, star_residues, star_shifts, star_prtl, letter_rows, mistyped_rows, reported }
}

/// The atoms an amino acid has statistics for, in a fixed order (shift_order() then sorts them).
fn ave_atoms(tables: &Tables, aa: &str) -> Vec<String> {
    let mut atoms: Vec<String> = tables.stats.get(aa).map(|atoms| atoms.keys().cloned().collect()).unwrap_or_default();
    atoms.sort();
    atoms
}

/// The annotator letter: empty but for two blank lines when no shift is anomalous, suspicious or duplicate.
fn letter(rows: &str, mistyped_rows: &str) -> String {
    let mut out = String::from("\n\n");
    if !rows.is_empty() {
        out.push_str(&shift_letter(rows));
    }
    if !mistyped_rows.is_empty() {
        out.push_str(concat!(
            "Residue Type Assignments:\n\n",
            "The carbon chemical shifts assigned to the following residues are not \n",
            "consistent with their residue type, whichever of the residue's carbons each \n",
            "shift is given to, by the same software.  This can mean that the shifts \n",
            "belong to another residue.  For each residue the table lists the carbon \n",
            "shifts that were tested and, on the line below, the residue types of the \n",
            "sequence that they fit best, with the probability of each.  Please verify \n",
            "these assignments.\n\n",
            "Mol  Res.    Res.    Carbon chemical shifts\n",
            "ID   #       Type\n",
            "-----------------------------------------------------------------------------\n",
        ));
        out.push_str(mistyped_rows);
        out.push('\n');
    }
    if !rows.is_empty() || !mistyped_rows.is_empty() {
        out.push_str("\nThe full report is available from this URL:\n\n");
    }
    out
}

fn shift_letter(rows: &str) -> String {
    let mut out = String::new();
    out.push_str("Anomalous Chemical Shift Assignments:\n\n");
    out.push_str(concat!(
        "The assigned chemical shifts in the following table have been reported as \n",
        "anomalous, suspicious, or duplicate (A, S or D respectively, in the Error Msg. \n",
        "column) by the software currently employed by BMRB to check for chemical shift \n",
        "outliers [Moseley, et al., J. Biomol. NMR 28, 341-355 (2004)].  Please verify \n",
        "these assignments by replacing the question marks in the 'Code' column of the \n",
        "table with the appropriate code.  The codes to use are: V = verified, \n",
        "D = delete, and R = replace.  Where R is indicated, please supply the revised \n",
        "chemical shift value in the Replace C.S. column of the table.  If there are a \n",
        "large number of revised chemical shifts, it may be more convenient to edit the \n",
        "full NMR-STAR file.  Please inform the annotator in charge of the entry of your \n",
        "modifications.\n\n",
        "                                                               Author Verify\n",
        "Mol  Res.    Res.    Atom    Observed  Error Expected  Std.    Code    Replace\n",
        "ID   #       Type    ID      C.S.      Msg.  C.S.      Dev.            C.S.\n",
        "-----------------------------------------------------------------------------\n",
    ));
    out.push_str(rows);
    out
}

fn star_report(entry_id: &str, residues: &str, shifts: &str, prtl: &str, list_column: bool) -> String {
    let last_tags = if list_column { "    _AVS_analysis.AVS_report_ID\n    _AVS_analysis.Assigned_chem_shift_list_ID\n\n" } else { "    _AVS_analysis.AVS_report_ID\n\n" };
    let mut out = String::new();
    out.push_str("\n\n");
    write!(out, "data_AVS_bmrb_pdb_report_{}\n\n", entry_id).unwrap();
    out.push_str("save_AVS_chem_shift_analysis\n");
    out.push_str("    _AVS_report.Sf_category          AVS_report\n");
    out.push_str("    _AVS_report.Sf_framecode         AVS_chem_shift_analysis\n");
    writeln!(out, "    _AVS_report.Entry_ID             {}", entry_id).unwrap();
    out.push_str("    _AVS_report.ID                   1\n");
    out.push_str("    _AVS_report.Software_ID          1\n");
    out.push_str("    _AVS_report.Software_label       $AVS\n\n");
    if !residues.is_empty() {
        out.push_str("loop_\n");
        for tag in [
            "Assembly_ID", "Entity_assembly_ID", "Entity_ID", "Comp_index_ID", "Comp_ID", "Comp_overall_assignment_score",
            "Comp_typing_score", "Comp_SRO_score", "Comp_1H_shifts_analysis_status", "Comp_13C_shifts_analysis_status",
            "Comp_15N_shifts_analysis_status", "SRO_rule_break", "SRO_rule_break_probability", "Entry_ID",
        ] {
            writeln!(out, "    _AVS_analysis.{}", tag).unwrap();
        }
        out.push_str(last_tags);
        out.push_str(residues);
        out.push_str("\nstop_\n\n");
    }
    if !shifts.is_empty() {
        out.push_str("loop_\n");
        for tag in [
            "Assembly_ID", "Entity_assembly_ID", "Entity_ID", "Comp_index_ID", "Comp_ID", "Atom_ID", "Observed_chem_shift",
            "Observed_chem_shift_typing", "Stat_chem_shift_expected", "Stat_chem_shift_std", "Stat_chem_shift_chi_sqr", "Entry_ID",
        ] {
            writeln!(out, "    _AVS_analysis.{}", tag).unwrap();
        }
        out.push_str(last_tags);
        out.push_str(shifts);
        out.push_str("\nstop_\n\n");
    }
    if !prtl.is_empty() {
        out.push_str("loop_\n");
        for tag in ["Assembly_ID", "Entity_assembly_ID", "Entity_ID", "Comp_index_ID", "Comp_ID", "PRTL_comp_type", "PRTL_probability_score", "Entry_ID"] {
            writeln!(out, "    _AVS_analysis.{}", tag).unwrap();
        }
        out.push_str(last_tags);
        out.push_str(prtl);
        out.push_str("\nstop_\n\n");
    }
    out.push_str("\nsave_\n\n");
    out.push_str("save_AVS\n");
    out.push_str("_Software.Sf_category          software\n");
    out.push_str("_Software.Sf_framecode         AVS\n");
    writeln!(out, "_Software.Entry_ID             {}", entry_id).unwrap();
    out.push_str("_Software.ID                   1\n");
    out.push_str("_Software.Name                \"AutoPeak - validate_assignments\"\n");
    out.push_str("_Software.Version              2011-12-10\n");
    out.push_str("_Software.Details             \n");
    out.push_str(";\nOriginal version modified by BMRB to export results in a BMRB STAR format. Changed status \"Misassigned\" to \"Anomalous\"\n;\n\n");
    out.push_str("  loop_\n");
    out.push_str("     _Vendor.Name\n");
    out.push_str("     _Vendor.Address\n");
    out.push_str("     _Vendor.Electronic_address\n");
    out.push_str("     _Vendor.Entry_ID\n");
    out.push_str("     _Vendor.Software_ID\n\n");
    out.push_str("  \"Hunter Moseley\"\n");
    out.push_str("\n;\nCenter for Advanced Biotechnology and Medicine\n");
    out.push_str("Rutgers University\n679 Hoes Lane, Piscataway NJ 08854-5638\n;\n\n");
    out.push_str("  hunter@cabm.rutgers.edu\n");
    write!(out, "  {}   1 \n\n", entry_id).unwrap();
    out.push_str("  stop_\n\n");
    out.push_str("  loop_\n");
    out.push_str("    _Task.Task\n");
    out.push_str("    _Task.Entry_ID\n");
    out.push_str("    _Task.Software_ID\n\n");
    write!(out, "  \"validate protein chemical shift assignments\"  {}   1 \n\n", entry_id).unwrap();
    out.push_str("  stop_\n\n");
    out.push_str("  loop_\n");
    out.push_str("    _Software_citation.Citation_ID\n");
    out.push_str("    _Software_citation.Citation_label\n");
    out.push_str("    _Software_citation.Entry_ID\n");
    out.push_str("    _Software_citation.Software_ID\n\n");
    write!(out, "  2  $AVS_citation  {}   1 \n\n", entry_id).unwrap();
    out.push_str("  stop_\n\n");
    out.push_str("save_\n\n");
    out.push_str("save_AVS_citation\n");
    out.push_str("  _Citation.Sf_category       citation\n");
    out.push_str("  _Citation.Sf_framecode      AVS_citation\n");
    writeln!(out, "  _Citation.Entry_ID          {}", entry_id).unwrap();
    out.push_str("  _Citation.ID                2\n");
    out.push_str("  _Citation.Class             citation\n");
    out.push_str("  _Citation.PubMed_ID         14872126\n");
    out.push_str("  _Citation.Full_citation\n");
    out.push_str(";\nMoseley HN, Sahota G, Montelione GT., Assignment validation software suite \nfor the evaluation and presentation of protein resonance assignment data.\nJ Biomol NMR. 28, 341-55 (2004)\n;\n\n");
    out.push_str("  _Citation.Status           published\n");
    out.push_str("  _Citation.Type             journal\n\n");
    out.push_str("save_\n");
    out
}
