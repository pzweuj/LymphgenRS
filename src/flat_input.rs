use crate::predict::{ArmEvent, CohortInput, FlatEvent, SampleAnnotation};
use anyhow::{bail, Context, Result};
use std::collections::HashSet;
use std::fs;
use std::path::Path;

fn strip_quotes(s: &str) -> &str {
    s.trim().trim_matches('"').trim_matches('\'')
}

pub fn load_flat_cohort(
    sample_annot_path: &Path,
    mut_flat_path: &Path,
    mut_genelist_path: &Path,
    copy_flat_path: Option<&Path>,
    cgh_genelist_path: Option<&Path>,
    arm_file_path: Option<&Path>,
) -> Result<CohortInput> {
    // 1. Sample annotation
    let annot_text = fs::read_to_string(sample_annot_path)
        .with_context(|| format!("Reading {}", sample_annot_path.display()))?;
    let mut samples = Vec::new();
    for (idx, line) in annot_text.lines().enumerate() {
        if idx == 0 || line.trim().is_empty() {
            continue;
        }
        let cols: Vec<&str> = line.split('\t').collect();
        if cols.len() < 4 {
            bail!(
                "Sample annotation line {} has {} columns (expected 4)",
                idx + 1,
                cols.len()
            );
        }
        let sample_name = strip_quotes(cols[0]).to_string();
        let has_cgh = strip_quotes(cols[1]) == "1";
        let parse_opt_bin = |s: &str| -> Option<bool> {
            let t = strip_quotes(s);
            if t.eq_ignore_ascii_case("NA") || t.eq_ignore_ascii_case("none") || t.is_empty() {
                None
            } else {
                Some(t == "1")
            }
        };
        samples.push(SampleAnnotation {
            sample_name,
            has_cgh,
            bcl2_translocation: parse_opt_bin(cols[2]),
            bcl6_translocation: parse_opt_bin(cols[3]),
            myc_translocation: cols.get(4).and_then(|c| parse_opt_bin(c)),
        });
    }

    // 2. Mutation gene list
    let mut mut_genelist = HashSet::new();
    let mut_gl_text = fs::read_to_string(mut_genelist_path)
        .with_context(|| format!("Reading {}", mut_genelist_path.display()))?;
    for (idx, line) in mut_gl_text.lines().enumerate() {
        let t = strip_quotes(line.split('\t').next().unwrap_or(""));
        if t.is_empty() {
            continue;
        }
        if idx == 0 && t.parse::<i32>().is_err() {
            continue; // header
        }
        if let Ok(id) = t.parse::<i32>() {
            mut_genelist.insert(id);
        }
    }

    // 3. Mutation flat file
    let mut flat_events = Vec::new();
    let mut_flat_text = fs::read_to_string(mut_flat_path)
        .with_context(|| format!("Reading {}", mut_flat_path.display()))?;
    for (idx, line) in mut_flat_text.lines().enumerate() {
        if idx == 0 || line.trim().is_empty() {
            continue;
        }
        let cols: Vec<&str> = line.split('\t').collect();
        if cols.len() < 3 {
            continue;
        }
        let sample_name = strip_quotes(cols[0]).to_string();
        let entrez_id: i32 = strip_quotes(cols[1])
            .parse()
            .with_context(|| format!("Invalid Entrez ID on line {}", idx + 1))?;
        let event_type = strip_quotes(cols[2]).to_string();
        let location = if cols.len() >= 4 {
            let l = strip_quotes(cols[3]);
            if l.is_empty() || l.eq_ignore_ascii_case("NA") {
                Some(-1)
            } else {
                l.parse::<i64>().ok().or(Some(-1))
            }
        } else {
            None
        };
        flat_events.push(FlatEvent {
            sample_name,
            entrez_id,
            event_type,
            location,
        });
    }

    // 4. Optional Copy flat file
    if let Some(p) = copy_flat_path {
        let txt = fs::read_to_string(p).with_context(|| format!("Reading {}", p.display()))?;
        for (idx, line) in txt.lines().enumerate() {
            if idx == 0 || line.trim().is_empty() {
                continue;
            }
            let cols: Vec<&str> = line.split('\t').collect();
            if cols.len() < 3 {
                continue;
            }
            let sample_name = strip_quotes(cols[0]).to_string();
            let entrez_id: i32 = strip_quotes(cols[1])
                .parse()
                .with_context(|| format!("Invalid Copy Entrez ID on line {}", idx + 1))?;
            let event_type = strip_quotes(cols[2]).to_ascii_uppercase();
            flat_events.push(FlatEvent {
                sample_name,
                entrez_id,
                event_type,
                location: Some(-1),
            });
        }
    }

    // 5. Optional CGH gene list
    let mut cgh_genelist = HashSet::new();
    if let Some(p) = cgh_genelist_path {
        let txt = fs::read_to_string(p).with_context(|| format!("Reading {}", p.display()))?;
        for (idx, line) in txt.lines().enumerate() {
            let t = strip_quotes(line.split('\t').next().unwrap_or(""));
            if t.is_empty() {
                continue;
            }
            if idx == 0 && t.parse::<i32>().is_err() {
                continue;
            }
            if let Ok(id) = t.parse::<i32>() {
                cgh_genelist.insert(id);
            }
        }
    }

    // 6. Optional Arm file
    let mut arm_events = Vec::new();
    let has_arm_file = arm_file_path.is_some();
    if let Some(p) = arm_file_path {
        let txt = fs::read_to_string(p).with_context(|| format!("Reading {}", p.display()))?;
        for (idx, line) in txt.lines().enumerate() {
            if idx == 0 || line.trim().is_empty() {
                continue;
            }
            let cols: Vec<&str> = line.split('\t').collect();
            if cols.len() < 3 {
                continue;
            }
            arm_events.push(ArmEvent {
                sample_name: strip_quotes(cols[0]).to_string(),
                arm: strip_quotes(cols[1]).to_string(),
                event_type: strip_quotes(cols[2]).to_ascii_uppercase(),
            });
        }
    }

    Ok(CohortInput {
        samples,
        flat_events,
        arm_events,
        mut_genelist,
        cgh_genelist,
        has_arm_file,
    })
}
