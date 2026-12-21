//! A port of BMRB's AVS (validate_assignments_31.pl) that makes the two reports the release makes, the full report
//! and the anomalous report, in one pass, much faster. See avs.rs for how it differs from the Perl.
//!
//! From Python (the avs_rs package, python/avs_rs, wraps this module):
//!
//! ```text
//! import avs_rs
//! full, anomalous = avs_rs.run(entry_id, json.dumps(avs_rs.read_avs_input(text)))
//! ```

pub mod avs;
pub mod chisq;
pub mod perl;
pub mod tables;

/// Makes the reports from the JSON of what the Perl AVS reads from the entry: the full report, and the anomalous
/// report (which AVS only keeps if the full report has an anomalous residue).
pub fn run_json(entry_id: &str, input_json: &str) -> Result<(String, String), String> {
    run_json_with(entry_id, input_json, &["Anomalous"])
}

/// As run_json(), with the STAR report holding the residues whose overall status is one of star_statuses
/// ("Anomalous", "Suspicious").
pub fn run_json_with(entry_id: &str, input_json: &str, star_statuses: &[&str]) -> Result<(String, String), String> {
    check_statuses(star_statuses, &["Anomalous", "Suspicious"])?;
    let input: avs::Input = serde_json::from_str(input_json).map_err(|error| format!("bad AVS input: {}", error))?;
    let reports = avs::run_with(entry_id, &input, star_statuses);
    Ok((reports.full, reports.anomalous))
}

fn check_statuses(star_statuses: &[&str], allowed: &[&str]) -> Result<(), String> {
    match star_statuses.iter().find(|status| !allowed.contains(status)) {
        Some(unknown) => Err(format!("unknown overall status {:?}: it's one of {}", unknown, allowed.join(", "))),
        None => Ok(()),
    }
}

/// The reports on an entry from a run on each chain of each shift list (avs::run_entry()), from the JSON of the runs:
/// a list of {"chain_id", "list_id", "list_name", "input"}. Gives the full report, the STAR report, the annotator
/// letter, and whether any residue has one of star_statuses ("Mistyped", "Anomalous", "Suspicious").
pub fn entry_json(entry_id: &str, runs_json: &str, star_statuses: &[&str]) -> Result<(String, String, String, bool), String> {
    check_statuses(star_statuses, &["Mistyped", "Anomalous", "Suspicious"])?;
    let runs: Vec<avs::ScopedInput> = serde_json::from_str(runs_json).map_err(|error| format!("bad AVS input: {}", error))?;
    let reports = avs::run_entry(entry_id, &runs, star_statuses);
    Ok((reports.full, reports.star, reports.letter, reports.reported))
}

/// The annotator letter (the Perl's -anno_ltr), from the same JSON.
pub fn letter_json(entry_id: &str, input_json: &str) -> Result<String, String> {
    let input: avs::Input = serde_json::from_str(input_json).map_err(|error| format!("bad AVS input: {}", error))?;
    Ok(avs::run(entry_id, &input).letter)
}

#[cfg(feature = "python")]
mod python {
    use pyo3::exceptions::PyValueError;
    use pyo3::prelude::*;

    /// run(entry_id, input_json, star_statuses=("Anomalous",)) -> (full_report, star_report)
    #[pyfunction]
    #[pyo3(signature = (entry_id, input_json, star_statuses=None))]
    fn run(py: Python<'_>, entry_id: &str, input_json: &str, star_statuses: Option<Vec<String>>) -> PyResult<(String, String)> {
        let statuses = star_statuses.unwrap_or_else(|| vec!["Anomalous".to_string()]);
        py.allow_threads(|| {
            let statuses: Vec<&str> = statuses.iter().map(String::as_str).collect();
            super::run_json_with(entry_id, input_json, &statuses)
        })
        .map_err(PyValueError::new_err)
    }

    /// letter(entry_id, input_json) -> the annotator letter
    #[pyfunction]
    fn letter(py: Python<'_>, entry_id: &str, input_json: &str) -> PyResult<String> {
        py.allow_threads(|| super::letter_json(entry_id, input_json)).map_err(PyValueError::new_err)
    }

    /// run_entry(entry_id, runs_json, star_statuses) -> (full_report, star_report, letter, reported)
    #[pyfunction]
    fn run_entry(py: Python<'_>, entry_id: &str, runs_json: &str, star_statuses: Vec<String>) -> PyResult<(String, String, String, bool)> {
        py.allow_threads(|| {
            let statuses: Vec<&str> = star_statuses.iter().map(String::as_str).collect();
            super::entry_json(entry_id, runs_json, &statuses)
        })
        .map_err(PyValueError::new_err)
    }

    #[pymodule]
    fn _avs_rs(module: &Bound<'_, PyModule>) -> PyResult<()> {
        module.add_function(wrap_pyfunction!(run, module)?)?;
        module.add_function(wrap_pyfunction!(letter, module)?)?;
        module.add_function(wrap_pyfunction!(run_entry, module)?)?;
        module.add("TABLES_SOURCE", "validate_assignments_31.pl")?;
        Ok(())
    }
}
