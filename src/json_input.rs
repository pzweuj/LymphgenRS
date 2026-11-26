use crate::model::{CghClass, LymphGenVersion};
use crate::predict::{
    run_predict9, ArmEvent, CohortInput, CohortResult, CompareRow, FlatEvent, PredictConfig,
    SampleAnnotation, SamplePrediction,
};
use crate::reference::ReferenceData;
use anyhow::{bail, Context, Result};
use serde_json::{Map, Value};
use std::collections::{BTreeMap, HashSet};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum PanelMode {
    /// Only keys with non-null values (0 or 1) in the JSON are considered tested.
    Json,
    /// Treat unlisted reference genes as tested wild-type (0), like WES/full array.
    Full,
}

#[derive(Debug, Clone)]
pub struct JsonPredictOptions {
    pub version: LymphGenVersion,
    pub panel_mode: PanelMode,
    /// None = auto-detect from CNV keys present in JSON
    pub cgh_class_override: Option<CghClass>,
    pub test_subtypes: [bool; 6],
    pub compute_compare: bool,
}

impl Default for JsonPredictOptions {
    fn default() -> Self {
        Self {
            version: LymphGenVersion::V2,
            panel_mode: PanelMode::Json,
            cgh_class_override: None,
            test_subtypes: [true; 6],
            compute_compare: true,
        }
    }
}

/// Parsed tri-state value from JSON: Some(true) = 1, Some(false) = 0, None = null/"none"/"NA".
fn parse_tristate(val: &Value, key: &str) -> Result<Option<bool>> {
    match val {
        Value::Null => Ok(None),
        Value::Bool(b) => Ok(Some(*b)),
        Value::Number(n) => {
            if let Some(i) = n.as_i64() {
                match i {
                    0 => Ok(Some(false)),
                    1 => Ok(Some(true)),
                    _ => bail!("Key '{}' has invalid integer value {} (expected 0 or 1)", key, i),
                }
            } else if let Some(f) = n.as_f64() {
                if (f - 0.0).abs() < 1e-12 {
                    Ok(Some(false))
                } else if (f - 1.0).abs() < 1e-12 {
                    Ok(Some(true))
                } else {
                    bail!("Key '{}' has invalid numeric value {} (expected 0 or 1)", key, f)
                }
            } else {
                bail!("Key '{}' has unsupported numeric value", key)
            }
        }
        Value::String(s) => {
            let t = s.trim();
            if t.is_empty()
                || t.eq_ignore_ascii_case("none")
                || t.eq_ignore_ascii_case("null")
                || t.eq_ignore_ascii_case("na")
                || t.eq_ignore_ascii_case("n/a")
            {
                Ok(None)
            } else if t == "1" || t.eq_ignore_ascii_case("true") || t.eq_ignore_ascii_case("yes") {
                Ok(Some(true))
            } else if t == "0" || t.eq_ignore_ascii_case("false") || t.eq_ignore_ascii_case("no") {
                Ok(Some(false))
            } else {
                bail!(
                    "Key '{}' has unrecognized string value '{}' (expected 0, 1, null, or \"none\")",
                    key,
                    s
                )
            }
        }
        _ => bail!(
            "Key '{}' has invalid JSON value type (expected 0, 1, null, or \"none\")",
            key
        ),
    }
}

enum ParsedKey {
    Bcl2Fusion,
    Bcl6Fusion,
    MycFusion,
    Myd88L265p,
    Myd88Other,
    Myd88Combined,
    GeneMut { entrez_id: i32, mut_type: &'static str },
    GeneCnv { entrez_id: i32, cnv_type: &'static str },
    ArmCnv { arm: String, cnv_type: &'static str },
    Unknown(String),
}

fn normalize_arm_name(s: &str) -> Option<String> {
    let t = s.trim();
    if t.is_empty() {
        return None;
    }
    let upper = t.to_ascii_uppercase();
    // Check "<chr>CHROM"
    if let Some(prefix) = upper.strip_suffix("CHROM") {
        let chr = parse_chrom_num(prefix)?;
        return Some(format!("{}Chrom", chr));
    }
    // Check "<chr>P" or "<chr>Q"
    if let Some(prefix) = upper.strip_suffix('P') {
        let chr = parse_chrom_num(prefix)?;
        return Some(format!("{}p", chr));
    }
    if let Some(prefix) = upper.strip_suffix('Q') {
        let chr = parse_chrom_num(prefix)?;
        return Some(format!("{}q", chr));
    }
    None
}

fn parse_chrom_num(s: &str) -> Option<u8> {
    match s {
        "X" => Some(23),
        "Y" => Some(24),
        _ => {
            let n: u8 = s.parse().ok()?;
            if (1..=24).contains(&n) {
                Some(n)
            } else {
                None
            }
        }
    }
}

fn arm_chrom_num(norm_arm: &str) -> Option<u8> {
    let digits: String = norm_arm.chars().take_while(|c| c.is_ascii_digit()).collect();
    digits.parse::<u8>().ok()
}

fn resolve_entrez(rf: &ReferenceData, raw: &str) -> Option<i32> {
    let up = raw.trim().to_ascii_uppercase();
    if let Ok(id) = up.parse::<i32>() {
        if id > 0 {
            return Some(id);
        }
    }
    rf.symbol_to_entrez.get(&up).copied()
}

fn split_suffix(key: &str) -> Option<(&str, &str)> {
    for sep in ['_', ':', '.', '-'] {
        if let Some(pos) = key.rfind(sep) {
            let left = &key[..pos];
            let right = &key[pos + 1..];
            if !left.is_empty() && !right.is_empty() {
                return Some((left, right));
            }
        }
    }
    None
}

fn parse_feature_key(rf: &ReferenceData, raw_key: &str) -> ParsedKey {
    let k = raw_key.trim();
    let up = k.to_ascii_uppercase();
    let compact: String = up
        .chars()
        .filter(|c| !matches!(c, '_' | '-' | '.' | ':' | ' '))
        .collect();

    // 1. BCL2 / BCL6 / MYC translocations (FISH)
    match compact.as_str() {
        "BCL2" | "BCL2FUSION" | "BCL2TRANS" | "BCL2TRANSLOCATION" | "BCL2FISH" => {
            return ParsedKey::Bcl2Fusion;
        }
        "BCL6" | "BCL6FUSION" | "BCL6TRANS" | "BCL6TRANSLOCATION" | "BCL6FISH" => {
            return ParsedKey::Bcl6Fusion;
        }
        "MYC" | "MYCFUSION" | "MYCTRANS" | "MYCTRANSLOCATION" | "MYCFISH" => {
            return ParsedKey::MycFusion;
        }
        // 2. MYD88 two loci
        "MYD88L265P" | "MYD88P265" | "MYD88265" => {
            return ParsedKey::Myd88L265p;
        }
        "MYD88OTHER" | "MYD88NONL265P" | "MYD88NON265" => {
            return ParsedKey::Myd88Other;
        }
        "MYD88" => {
            return ParsedKey::Myd88Combined;
        }
        _ => {}
    }

    // 3. Arm shorthand like "1q+", "17p-"
    if let Some(prefix) = k.strip_suffix('+') {
        if let Some(arm) = normalize_arm_name(prefix) {
            return ParsedKey::ArmCnv {
                arm,
                cnv_type: "GAIN",
            };
        }
    }
    if let Some(prefix) = k.strip_suffix('-') {
        if let Some(arm) = normalize_arm_name(prefix) {
            return ParsedKey::ArmCnv {
                arm,
                cnv_type: "HETLOSS",
            };
        }
    }

    // 4. Typed suffixes: _AMP, _GAIN, _HETLOSS, _HOMDEL, _LOSS, _DEL, _TRUNC, _SYNON, _MUT
    if let Some((left, right)) = split_suffix(k) {
        let r_up = right.to_ascii_uppercase();
        let cnv_type = match r_up.as_str() {
            "AMP" | "AMPLIFICATION" => Some("AMP"),
            "GAIN" => Some("GAIN"),
            "HETLOSS" | "LOSS" | "DEL" | "DELETION" => Some("HETLOSS"),
            "HOMDEL" => Some("HOMDEL"),
            _ => None,
        };
        if let Some(ct) = cnv_type {
            if let Some(arm) = normalize_arm_name(left) {
                return ParsedKey::ArmCnv { arm, cnv_type: ct };
            }
            if let Some(eid) = resolve_entrez(rf, left) {
                return ParsedKey::GeneCnv {
                    entrez_id: eid,
                    cnv_type: ct,
                };
            }
        }
        let mut_type = match r_up.as_str() {
            "TRUNC" | "TRUNCATING" => Some("TRUNC"),
            "SYNON" | "SYNONYMOUS" => Some("Synon"),
            "MUT" | "MUTATION" => Some("MUTATION"),
            _ => None,
        };
        if let Some(mt) = mut_type {
            if let Some(eid) = resolve_entrez(rf, left) {
                return ParsedKey::GeneMut {
                    entrez_id: eid,
                    mut_type: mt,
                };
            }
        }
    }

    // 5. Plain gene symbol or Entrez ID -> somatic mutation
    if let Some(eid) = resolve_entrez(rf, k) {
        return ParsedKey::GeneMut {
            entrez_id: eid,
            mut_type: "MUTATION",
        };
    }

    ParsedKey::Unknown(k.to_string())
}

struct ParsedSample {
    name: String,
    bcl2_fusion: Option<bool>,
    bcl6_fusion: Option<bool>,
    myc_fusion: Option<bool>,
    has_l265p_key: bool,
    has_trunc_key: bool,
    has_cgh_any: bool,
    has_arm_any: bool,
    saw_amp_homdel: bool,
    saw_gain_hetloss: bool,
    mut_genes: Vec<i32>,
    cgh_genes: Vec<i32>,
    flat_events: Vec<FlatEvent>,
    arm_events: Vec<ArmEvent>,
    unknown_keys: Vec<String>,
}

fn parse_single_sample_map(
    rf: &ReferenceData,
    name: String,
    map: &Map<String, Value>,
) -> Result<ParsedSample> {
    let mut bcl2_fusion = None;
    let mut bcl6_fusion = None;
    let mut myc_fusion = None;
    let mut has_l265p_key = false;
    let mut has_trunc_key = false;
    let mut has_cgh_any = false;
    let mut has_arm_any = false;
    let mut saw_amp_homdel = false;
    let mut saw_gain_hetloss = false;
    let mut mut_genes_set: HashSet<i32> = HashSet::new();
    let mut cgh_genes_set: HashSet<i32> = HashSet::new();
    let mut flat_events = Vec::new();
    let mut arm_events = Vec::new();
    let mut unknown_keys = Vec::new();

    for (k, v) in map {
        if k.eq_ignore_ascii_case("sample") || k.eq_ignore_ascii_case("sample_name") {
            continue;
        }
        let state = parse_tristate(v, k)?;
        let Some(is_pos) = state else {
            // null / "none" / "NA" -> no information; omit from tested gene lists & leave fusion as NA
            continue;
        };

        match parse_feature_key(rf, k) {
            ParsedKey::Bcl2Fusion => {
                bcl2_fusion = Some(is_pos);
            }
            ParsedKey::Bcl6Fusion => {
                bcl6_fusion = Some(is_pos);
            }
            ParsedKey::MycFusion => {
                myc_fusion = Some(is_pos);
            }
            ParsedKey::Myd88L265p => {
                has_l265p_key = true;
                mut_genes_set.insert(1000000004);
                mut_genes_set.insert(4615);
                if is_pos {
                    flat_events.push(FlatEvent {
                        sample_name: name.clone(),
                        entrez_id: 1000000004,
                        event_type: "MUTATION".into(),
                        location: None,
                    });
                }
            }
            ParsedKey::Myd88Other => {
                has_l265p_key = true;
                mut_genes_set.insert(1000000005);
                mut_genes_set.insert(4615);
                if is_pos {
                    flat_events.push(FlatEvent {
                        sample_name: name.clone(),
                        entrez_id: 1000000005,
                        event_type: "MUTATION".into(),
                        location: None,
                    });
                }
            }
            ParsedKey::Myd88Combined => {
                mut_genes_set.insert(4615);
                if is_pos {
                    flat_events.push(FlatEvent {
                        sample_name: name.clone(),
                        entrez_id: 4615,
                        event_type: "MUTATION".into(),
                        location: None,
                    });
                }
            }
            ParsedKey::GeneMut {
                entrez_id,
                mut_type,
            } => {
                if mut_type == "TRUNC" {
                    has_trunc_key = true;
                }
                mut_genes_set.insert(entrez_id);
                if is_pos {
                    flat_events.push(FlatEvent {
                        sample_name: name.clone(),
                        entrez_id,
                        event_type: mut_type.into(),
                        location: None,
                    });
                }
            }
            ParsedKey::GeneCnv {
                entrez_id,
                cnv_type,
            } => {
                has_cgh_any = true;
                if matches!(cnv_type, "AMP" | "HOMDEL") {
                    saw_amp_homdel = true;
                } else {
                    saw_gain_hetloss = true;
                }
                cgh_genes_set.insert(entrez_id);
                if is_pos {
                    flat_events.push(FlatEvent {
                        sample_name: name.clone(),
                        entrez_id,
                        event_type: cnv_type.into(),
                        location: None,
                    });
                }
            }
            ParsedKey::ArmCnv { arm, cnv_type } => {
                has_cgh_any = true;
                has_arm_any = true;
                if matches!(cnv_type, "AMP" | "HOMDEL") {
                    saw_amp_homdel = true;
                } else {
                    saw_gain_hetloss = true;
                }
                // Register negative chromosome ID (-1..-24) in cgh_genelist so tested arms
                // are enabled in Stage 2 (A53) dynamic modeling.
                if let Some(chr) = arm_chrom_num(&arm) {
                    cgh_genes_set.insert(-(chr as i32));
                }
                if is_pos {
                    arm_events.push(ArmEvent {
                        sample_name: name.clone(),
                        arm,
                        event_type: cnv_type.into(),
                    });
                }
            }
            ParsedKey::Unknown(uk) => {
                unknown_keys.push(uk);
            }
        }
    }

    let mut mut_genes: Vec<i32> = mut_genes_set.into_iter().collect();
    mut_genes.sort_unstable();
    let mut cgh_genes: Vec<i32> = cgh_genes_set.into_iter().collect();
    cgh_genes.sort_unstable();

    Ok(ParsedSample {
        name,
        bcl2_fusion,
        bcl6_fusion,
        myc_fusion,
        has_l265p_key,
        has_trunc_key,
        has_cgh_any,
        has_arm_any,
        saw_amp_homdel,
        saw_gain_hetloss,
        mut_genes,
        cgh_genes,
        flat_events,
        arm_events,
        unknown_keys,
    })
}

/// Extract sample maps from flexible JSON layouts:
/// 1. Single sample object: `{ "MYD88_L265P": 1, "CD79B": 1, "BCL2": null }`
/// 2. Multi-sample map: `{ "Sample1": { ... }, "Sample2": { ... } }`
/// 3. Sample array: `[ { "sample": "S1", "features": { ... } } ]` or `[ { "sample": "S1", "TP53": 1 } ]`
fn extract_sample_maps(root: &Value) -> Result<Vec<(String, &Map<String, Value>)>> {
    match root {
        Value::Object(obj) => {
            if obj.is_empty() {
                bail!("Input JSON object is empty");
            }
            let any_obj_val = obj.values().any(|v| v.is_object());
            let all_obj_val = obj.values().all(|v| v.is_object());
            if all_obj_val {
                let mut out = Vec::with_capacity(obj.len());
                for (k, v) in obj {
                    out.push((k.clone(), v.as_object().unwrap()));
                }
                Ok(out)
            } else if !any_obj_val {
                let name = obj
                    .get("sample")
                    .or_else(|| obj.get("sample_name"))
                    .and_then(|v| v.as_str())
                    .unwrap_or("Sample1")
                    .to_string();
                Ok(vec![(name, obj)])
            } else {
                bail!(
                    "Ambiguous JSON structure: mix of scalar values and nested sample objects at top level"
                );
            }
        }
        Value::Array(arr) => {
            if arr.is_empty() {
                bail!("Input JSON array is empty");
            }
            let mut out = Vec::with_capacity(arr.len());
            for (idx, item) in arr.iter().enumerate() {
                let obj = item
                    .as_object()
                    .with_context(|| format!("Array element {} is not a JSON object", idx))?;
                let name = obj
                    .get("sample")
                    .or_else(|| obj.get("sample_name"))
                    .and_then(|v| v.as_str())
                    .map(|s| s.to_string())
                    .unwrap_or_else(|| format!("Sample{}", idx + 1));
                if let Some(Value::Object(feats)) = obj.get("features") {
                    out.push((name, feats));
                } else {
                    out.push((name, obj));
                }
            }
            Ok(out)
        }
        _ => bail!("Top-level JSON must be an object or an array of sample objects"),
    }
}

/// Predict DLBCL genetic subtypes directly from a JSON string.
pub fn predict_from_json_str(
    rf: &ReferenceData,
    json_str: &str,
    opts: &JsonPredictOptions,
) -> Result<CohortResult> {
    let root: Value = serde_json::from_str(json_str).context("Failed to parse input JSON")?;
    let sample_maps = extract_sample_maps(&root)?;

    let mut parsed_samples = Vec::with_capacity(sample_maps.len());
    for (name, map) in sample_maps {
        parsed_samples.push(parse_single_sample_map(rf, name, map)?);
    }

    let mut all_warnings: Vec<String> = Vec::new();
    let mut unknown_all: HashSet<String> = HashSet::new();
    for ps in &parsed_samples {
        for uk in &ps.unknown_keys {
            unknown_all.insert(uk.clone());
        }
    }
    if !unknown_all.is_empty() {
        let mut sorted: Vec<String> = unknown_all.into_iter().collect();
        sorted.sort();
        let preview: Vec<String> = sorted.into_iter().take(10).collect();
        all_warnings.push(format!(
            "Unrecognized gene/feature keys ignored: {}",
            preview.join(", ")
        ));
    }

    // All reference positive gene IDs (for PanelMode::Full)
    let all_ref_genes: Vec<i32> = if opts.panel_mode == PanelMode::Full {
        let mut s: HashSet<i32> = rf
            .uber
            .iter()
            .filter(|u| u.entrez_id > 0)
            .map(|u| u.entrez_id)
            .collect();
        s.insert(1000000004);
        s.insert(1000000005);
        let mut v: Vec<i32> = s.into_iter().collect();
        v.sort_unstable();
        v
    } else {
        Vec::new()
    };

    // Group samples into identical feature-availability batches so per-sample null keys
    // get their own exact dynamically refit model.
    #[derive(PartialEq, Eq, PartialOrd, Ord)]
    struct BatchKey {
        mut_genes: Vec<i32>,
        cgh_genes: Vec<i32>,
        has_arm: bool,
        has_l265p: bool,
        has_trunc: bool,
        cgh_class_code: u8,
    }

    let mut batches: BTreeMap<BatchKey, Vec<usize>> = BTreeMap::new();
    for (idx, ps) in parsed_samples.iter().enumerate() {
        let cgh_class = if let Some(ov) = opts.cgh_class_override {
            ov
        } else if !ps.has_cgh_any {
            CghClass::None
        } else if ps.saw_amp_homdel && ps.saw_gain_hetloss {
            CghClass::Full
        } else if ps.saw_amp_homdel {
            CghClass::HomdelAmpOnly
        } else {
            CghClass::HetlossGainOnly
        };

        let mut_genes = if opts.panel_mode == PanelMode::Full {
            all_ref_genes.clone()
        } else {
            ps.mut_genes.clone()
        };
        let cgh_genes = if cgh_class == CghClass::None {
            Vec::new()
        } else if opts.panel_mode == PanelMode::Full {
            all_ref_genes.clone()
        } else {
            ps.cgh_genes.clone()
        };

        let key = BatchKey {
            mut_genes,
            cgh_genes,
            has_arm: ps.has_arm_any && cgh_class != CghClass::None,
            has_l265p: ps.has_l265p_key || opts.panel_mode == PanelMode::Full,
            has_trunc: ps.has_trunc_key,
            cgh_class_code: cgh_class as u8,
        };
        batches.entry(key).or_default().push(idx);
    }

    let mut ordered_preds: Vec<Option<SamplePrediction>> = vec![None; parsed_samples.len()];
    let mut all_compare: Vec<CompareRow> = Vec::new();
    let mut included_mask = [false; 6];

    for (bkey, indices) in batches {
        let cgh_class = match bkey.cgh_class_code {
            0 => CghClass::Full,
            1 => CghClass::None,
            2 => CghClass::HomdelAmpOnly,
            3 => CghClass::HetlossGainOnly,
            _ => CghClass::None,
        };
        let mut samples = Vec::with_capacity(indices.len());
        let mut flat_events = Vec::new();
        let mut arm_events = Vec::new();
        for &i in &indices {
            let ps = &parsed_samples[i];
            samples.push(SampleAnnotation {
                sample_name: ps.name.clone(),
                has_cgh: ps.has_cgh_any && cgh_class != CghClass::None,
                bcl2_translocation: ps.bcl2_fusion,
                bcl6_translocation: ps.bcl6_fusion,
                myc_translocation: ps.myc_fusion,
            });
            flat_events.extend(ps.flat_events.iter().cloned());
            arm_events.extend(ps.arm_events.iter().cloned());
        }

        let cohort = CohortInput {
            samples,
            flat_events,
            arm_events,
            mut_genelist: bkey.mut_genes.into_iter().collect(),
            cgh_genelist: bkey.cgh_genes.into_iter().collect(),
            has_arm_file: bkey.has_arm,
        };
        let cfg = PredictConfig {
            version: opts.version,
            cgh_class,
            has_trunc: bkey.has_trunc,
            has_l265p: bkey.has_l265p,
            test_subtypes: opts.test_subtypes,
            compute_compare: opts.compute_compare,
            archival_coord_quirks: false,
        };

        let res = run_predict9(rf, &cohort, &cfg);
        for (j, st) in crate::reference::SUBTYPES.iter().enumerate() {
            if res.included_subtypes.iter().any(|s| s == *st) {
                included_mask[j] = true;
            }
        }
        for (local_i, pred) in res.predictions.into_iter().enumerate() {
            ordered_preds[indices[local_i]] = Some(pred);
        }
        all_compare.extend(res.compare);
        for w in res.warnings {
            if !all_warnings.contains(&w) {
                all_warnings.push(w);
            }
        }
    }

    let included_subtypes: Vec<String> = crate::reference::SUBTYPES
        .iter()
        .enumerate()
        .filter(|(j, _)| included_mask[*j])
        .map(|(_, s)| (*s).to_string())
        .collect();

    Ok(CohortResult {
        version: match opts.version {
            LymphGenVersion::V1 => "1.0".into(),
            LymphGenVersion::V2 => "2.0".into(),
        },
        included_subtypes,
        predictions: ordered_preds.into_iter().map(|p| p.unwrap()).collect(),
        compare: all_compare,
        warnings: all_warnings,
    })
}
