//! The statistics and shift order rules built into AVS, as tools/dump_tables.pl took them out of
//! validate_assignments_31.pl (src/tables.json).

use serde::Deserialize;
use std::collections::{HashMap, HashSet};
use std::sync::OnceLock;

/// A number from AVS's tables: how Perl prints it, and its value.
#[derive(Clone, Debug)]
pub struct Num {
    pub text: String,
    pub value: f64,
}

impl<'de> Deserialize<'de> for Num {
    fn deserialize<D: serde::Deserializer<'de>>(deserializer: D) -> Result<Self, D::Error> {
        let (text, value): (String, String) = Deserialize::deserialize(deserializer)?;
        let value = value.parse::<f64>().map_err(serde::de::Error::custom)?;
        Ok(Num { text, value })
    }
}

#[derive(Deserialize, Debug)]
pub struct Rule {
    pub shift1: String,
    pub shift2: String,
    pub consistency: Num,
}

type ByAtom = HashMap<String, HashMap<String, Num>>;

#[derive(Deserialize, Debug)]
struct Raw {
    mean_count: ByAtom,
    mean: ByAtom,
    variance: ByAtom,
    min: ByAtom,
    max: ByAtom,
    restricted_type_lists: HashMap<String, Vec<String>>,
    invisible: HashMap<String, Vec<String>>,
    rules: HashMap<String, Vec<Rule>>,
}

/// An atom's statistics for an amino acid.
#[derive(Debug)]
pub struct Stat {
    pub mean: Num,
    pub variance: f64,
    pub count: f64,
    pub min: f64,
    pub max: f64,
}

#[derive(Debug)]
pub struct Tables {
    /// Amino acid (one letter) to atom name to its statistics
    pub stats: HashMap<String, HashMap<String, Stat>>,
    /// Amino acid to the carbons typing tries the residue's carbon shifts as
    pub type_lists: HashMap<String, Vec<String>>,
    /// Amino acid to the atoms left out of the "Ave" lines
    pub invisible: HashMap<String, HashSet<String>>,
    pub rules: HashMap<String, Vec<Rule>>,
}

impl Tables {
    pub fn stat(&self, aa: &str, atom: &str) -> Option<&Stat> {
        self.stats.get(aa).and_then(|atoms| atoms.get(atom))
    }
}

pub fn tables() -> &'static Tables {
    static TABLES: OnceLock<Tables> = OnceLock::new();
    TABLES.get_or_init(|| {
        let raw: Raw = serde_json::from_str(include_str!("tables.json")).expect("src/tables.json is valid");
        let mut stats: HashMap<String, HashMap<String, Stat>> = HashMap::new();
        for (aa, atoms) in &raw.mean {
            for (atom, mean) in atoms {
                let get = |table: &ByAtom| table[aa][atom].value;
                stats.entry(aa.clone()).or_default().insert(
                    atom.clone(),
                    Stat {
                        mean: mean.clone(),
                        variance: get(&raw.variance),
                        count: get(&raw.mean_count),
                        min: get(&raw.min),
                        max: get(&raw.max),
                    },
                );
            }
        }
        Tables {
            stats,
            type_lists: raw.restricted_type_lists,
            invisible: raw.invisible.into_iter().map(|(aa, atoms)| (aa, atoms.into_iter().collect())).collect(),
            rules: raw.rules,
        }
    })
}
