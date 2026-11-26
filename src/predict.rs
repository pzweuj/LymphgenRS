use crate::model::{build_model9, CghClass, LymphGenVersion, ModelBuildOptions, SubModel, DEFAULT_FORCE_CGH};
use crate::reference::{ReferenceData, MODEL_NAMES, SUBTYPES};
use serde::Serialize;
use std::collections::{BTreeSet, HashMap, HashSet};

pub const DEFAULT_MINCOUNT: [usize; 6] = [2, 2, 2, 1, 2, 2];

#[derive(Debug, Clone)]
pub struct SampleAnnotation {
    pub sample_name: String,
    pub has_cgh: bool,
    pub bcl2_translocation: Option<bool>,
    pub bcl6_translocation: Option<bool>,
    pub myc_translocation: Option<bool>,
}

#[derive(Debug, Clone)]
pub struct FlatEvent {
    pub sample_name: String,
    pub entrez_id: i32,
    pub event_type: String,
    pub location: Option<i64>,
}

#[derive(Debug, Clone)]
pub struct ArmEvent {
    pub sample_name: String,
    pub arm: String,
    pub event_type: String,
}

#[derive(Debug, Clone)]
pub struct PredictConfig {
    pub version: LymphGenVersion,
    pub cgh_class: CghClass,
    pub has_trunc: bool,
    pub has_l265p: bool,
    /// Enabled subtypes mask in order [BN2, EZB, MCD, N1, ST2, A53]
    pub test_subtypes: [bool; 6],
    pub compute_compare: bool,
    /// Use archival Model9.R coordinate quirks (false = corrected NCI portal coordinates)
    pub archival_coord_quirks: bool,
}

impl Default for PredictConfig {
    fn default() -> Self {
        Self {
            version: LymphGenVersion::V2,
            cgh_class: CghClass::Full,
            has_trunc: true,
            has_l265p: true,
            test_subtypes: [true; 6],
            compute_compare: true,
            archival_coord_quirks: false,
        }
    }
}

#[derive(Debug, Clone)]
pub struct CohortInput {
    pub samples: Vec<SampleAnnotation>,
    pub flat_events: Vec<FlatEvent>,
    pub arm_events: Vec<ArmEvent>,
    pub mut_genelist: HashSet<i32>,
    pub cgh_genelist: HashSet<i32>,
    pub has_arm_file: bool,
}

#[derive(Debug, Clone, Serialize)]
pub struct SamplePrediction {
    pub sample_name: String,
    pub copy_number: String,
    pub bcl2_translocation: String,
    pub bcl6_translocation: String,
    pub myc_translocation: String,
    pub model_used: String,
    /// Truncated 2-decimal confidence per subtype (matches NCI Result.txt), None if excluded/NA
    pub confidence: [Option<f64>; 6],
    /// Full-precision probability per subtype, None if excluded/NA
    pub probability: [Option<f64>; 6],
    /// Positive feature count per subtype
    pub feature_count: [Option<usize>; 6],
    pub subtype_prediction: String,
}

#[derive(Debug, Clone, Serialize)]
pub struct CompareRow {
    pub model: String,
    pub subtype: String,
    pub true_neg: usize,
    pub false_neg: usize,
    pub false_pos: usize,
    pub true_pos: usize,
    pub sensitivity: f64,
    pub specificity: f64,
    pub precision: f64,
}

#[derive(Debug, Clone, Serialize)]
pub struct CohortResult {
    pub version: String,
    pub included_subtypes: Vec<String>,
    pub predictions: Vec<SamplePrediction>,
    pub compare: Vec<CompareRow>,
    pub warnings: Vec<String>,
}

/// Exact port of `Predict9` in `Model9.R` (with LymphGen 2.0 support).
pub fn run_predict9(rf: &ReferenceData, input: &CohortInput, cfg: &PredictConfig) -> CohortResult {
    let mut warnings = Vec::new();
    let mut samples = input.samples.clone();
    let mut cgh_class = cfg.cgh_class;
    let mut test_subtypes = cfg.test_subtypes;
    let mut mut_genelist = input.mut_genelist.clone();
    let cgh_genelist = input.cgh_genelist.clone();

    if cfg.has_trunc
        && !input
            .flat_events
            .iter()
            .any(|e| e.event_type == "TRUNC")
    {
        warnings.push("Truncations indicated as available but not included in Flat file".into());
    }

    if cgh_class == CghClass::None {
        for s in &mut samples {
            s.has_cgh = false;
        }
        test_subtypes[5] = false; // A53
    }

    if !samples.iter().any(|s| s.has_cgh) && !input.has_arm_file {
        cgh_class = CghClass::None;
        test_subtypes[5] = false;
    }

    if !mut_genelist.contains(&4851) {
        test_subtypes[3] = false; // N1
        warnings.push("NOTCH1 mutations not available. Prediction will exclude N1 subtype".into());
    }

    // Filter flat events (domain filters + NOTCH1/2 TRUNC + MYD88 L265P)
    let mut filtered: Vec<FlatEvent> = Vec::with_capacity(input.flat_events.len());
    let mut any_l265p_on_other = false;
    let mut any_l265p_on_myd88 = false;

    for ev in &input.flat_events {
        let mut ev = ev.clone();
        if cfg.has_trunc
            && (ev.entrez_id == 4853 || ev.entrez_id == 4851)
            && (ev.event_type == "Synon" || ev.event_type == "MUTATION")
        {
            continue;
        }

        if let Some(loc) = ev.location {
            if loc >= 0
                && !matches!(
                    ev.event_type.as_str(),
                    "AMP" | "HETLOSS" | "HOMDEL" | "GAIN"
                )
            {
                if ev.entrez_id == 4615 && loc == 38182641 {
                    ev.event_type = "L265P".into();
                }
                if ev.entrez_id == 4853 && loc > 120459150 {
                    continue;
                }
                if ev.entrez_id == 4851 && loc > 139391455 {
                    continue;
                }
                let ezh2_id = if cfg.archival_coord_quirks { 2416 } else { 2146 };
                if ev.entrez_id == ezh2_id && (loc > 148508764 || loc < 148506238) {
                    continue;
                }
                if ev.entrez_id == 974 {
                    if cfg.archival_coord_quirks {
                        if loc > 63007172 {
                            continue;
                        }
                    } else if ev.event_type == "TRUNC" {
                        if loc > 62007172 {
                            continue;
                        }
                    } else if loc > 62006800 {
                        continue;
                    }
                }
            }
        }

        if ev.event_type == "L265P" {
            if ev.entrez_id != 4615 && ev.entrez_id != 1000000004 {
                any_l265p_on_other = true;
            } else {
                any_l265p_on_myd88 = true;
                ev.entrez_id = 1000000004;
                ev.event_type = "MUTATION".into();
            }
        }
        filtered.push(ev);
    }

    if any_l265p_on_other {
        warnings.push("L265P indicated as type for non-MYD88 gene".into());
    }
    if any_l265p_on_myd88 {
        mut_genelist.insert(1000000004);
    }

    // Build sample index map
    let nsamp = samples.len();
    let mut samp_to_idx: HashMap<&str, usize> = HashMap::with_capacity(nsamp);
    for (i, s) in samples.iter().enumerate() {
        samp_to_idx.insert(s.sample_name.as_str(), i);
    }

    // Compute per-sample Model.index (1..=8)
    let mut model_index: Vec<usize> = Vec::with_capacity(nsamp);
    let mut modset_ordered: Vec<usize> = Vec::new();
    for s in &samples {
        let mi = (2 - usize::from(s.has_cgh))
            + 2 * usize::from(s.bcl2_translocation.is_none())
            + 4 * usize::from(s.bcl6_translocation.is_none());
        model_index.push(mi);
        if !modset_ordered.contains(&mi) {
            modset_ordered.push(mi);
        }
    }

    let mut modelcheck = modset_ordered.clone();
    if test_subtypes[5] {
        modelcheck.push(9);
    }

    // Map events -> per-sample Feature.Index set (1-based)
    let mut samp_features: Vec<HashSet<u32>> = vec![HashSet::new(); nsamp];
    let mut unknown_samples: BTreeSet<String> = BTreeSet::new();

    for ev in &filtered {
        let Some(&sidx) = samp_to_idx.get(ev.sample_name.as_str()) else {
            unknown_samples.insert(ev.sample_name.clone());
            continue;
        };
        if let Some(cats) = rf.index_flat.get(&ev.event_type) {
            for &cat in cats {
                if let Some(fidxs) = rf.entrez_cat_to_feat.get(&(ev.entrez_id, cat)) {
                    for &fid in fidxs {
                        samp_features[sidx].insert(fid);
                    }
                }
            }
        }
    }

    // Expand and map arm events
    if cgh_class != CghClass::None && input.has_arm_file && !input.arm_events.is_empty() {
        let expanded = expand_arms(&input.arm_events);
        for aev in expanded {
            let Some(&sidx) = samp_to_idx.get(aev.sample_name.as_str()) else {
                unknown_samples.insert(aev.sample_name.clone());
                continue;
            };
            if let Some(cats) = rf.index_flat.get(&aev.event_type) {
                let arm_upper = aev.arm.to_ascii_uppercase();
                for &cat in cats {
                    if let Some(fidxs) = rf.arm_cat_to_feat.get(&(arm_upper.clone(), cat)) {
                        for &fid in fidxs {
                            samp_features[sidx].insert(fid);
                        }
                    }
                }
            }
        }
    }

    if !unknown_samples.is_empty() {
        let list: Vec<String> = unknown_samples.into_iter().take(6).collect();
        warnings.push(format!(
            "Samples found in Flatfile but not in sample annotation file were excluded: {}",
            list.join(" ")
        ));
    }

    // Add BCL2 (Feature.Index 3534) and BCL6 (Feature.Index 3619) translocations
    for (sidx, s) in samples.iter().enumerate() {
        if s.bcl2_translocation == Some(true) {
            samp_features[sidx].insert(3534);
        }
        if s.bcl6_translocation == Some(true) {
            samp_features[sidx].insert(3619);
        }
    }

    // Build Model9 bundle
    let opts = ModelBuildOptions {
        version: cfg.version,
        cgh_class,
        has_trunc: cfg.has_trunc,
        has_l265p: cfg.has_l265p,
        mut_genelist: &mut_genelist,
        cgh_genelist: &cgh_genelist,
        has_arm_file: cgh_class != CghClass::None && input.has_arm_file,
        modelcheck: &modelcheck,
        force_cgh: &DEFAULT_FORCE_CGH,
    };
    let bundle = build_model9(rf, &opts);

    // Predict samples
    let mut outmod: Vec<[Option<f64>; 6]> = vec![[None; 6]; nsamp];
    let mut nmod: Vec<[Option<usize>; 6]> = vec![[None; 6]; nsamp];

    for &mi in &modset_ordered {
        let model = bundle.models[mi - 1]
            .as_ref()
            .expect("Requested Stage 1 submodel missing");
        let (pmat, nhit) = predict_samples_with_model(&samp_features, model, &DEFAULT_MINCOUNT[..5]);
        for sidx in 0..nsamp {
            if model_index[sidx] == mi {
                for j in 0..5 {
                    outmod[sidx][j] = Some(pmat[sidx][j]);
                    nmod[sidx][j] = Some(nhit[sidx][j]);
                }
            }
        }
    }

    if test_subtypes[5] {
        let checkset: Vec<usize> = (0..nsamp)
            .filter(|&s| matches!(model_index[s], 1 | 3 | 5 | 7))
            .collect();
        if !checkset.is_empty() {
            let model_a53 = bundle.models[8]
                .as_ref()
                .expect("Requested Stage 2 A53 submodel missing");
            let (pmat, nhit) =
                predict_samples_with_model(&samp_features, model_a53, &DEFAULT_MINCOUNT[5..6]);
            for &sidx in &checkset {
                outmod[sidx][5] = Some(pmat[sidx][0]);
                nmod[sidx][5] = Some(nhit[sidx][0]);
            }
        }
    }

    // Mask excluded subtypes
    for sidx in 0..nsamp {
        for j in 0..6 {
            if !test_subtypes[j] {
                outmod[sidx][j] = None;
                nmod[sidx][j] = None;
            }
        }
    }

    // Format per-sample predictions
    let mut predictions = Vec::with_capacity(nsamp);
    for (sidx, s) in samples.iter().enumerate() {
        let base_call = combine_res_row(&outmod[sidx]);
        let call = apply_ezb_myc_stratification(&base_call, s.myc_translocation);
        let mut conf = [None; 6];
        let mut prob = [None; 6];
        for j in 0..6 {
            if let Some(p) = outmod[sidx][j] {
                let ap = p.abs();
                prob[j] = Some(ap);
                conf[j] = Some((ap * 100.0).trunc() / 100.0);
            }
        }
        predictions.push(SamplePrediction {
            sample_name: s.sample_name.clone(),
            copy_number: if s.has_cgh {
                "Available".into()
            } else {
                "Not Available".into()
            },
            bcl2_translocation: match s.bcl2_translocation {
                Some(true) => "yes".into(),
                Some(false) => "no".into(),
                None => "Not Available".into(),
            },
            bcl6_translocation: match s.bcl6_translocation {
                Some(true) => "yes".into(),
                Some(false) => "no".into(),
                None => "Not Available".into(),
            },
            myc_translocation: match s.myc_translocation {
                Some(true) => "yes".into(),
                Some(false) => "no".into(),
                None => "Not Available".into(),
            },
            model_used: MODEL_NAMES[model_index[sidx] - 1].into(),
            confidence: conf,
            probability: prob,
            feature_count: nmod[sidx],
            subtype_prediction: call,
        });
    }

    // Performance comparison on 574 training samples
    let compare = if cfg.compute_compare {
        compute_compare_table(rf, &bundle, &modset_ordered, &test_subtypes)
    } else {
        Vec::new()
    };

    let included_subtypes: Vec<String> = (0..6)
        .filter(|&j| test_subtypes[j])
        .map(|j| SUBTYPES[j].to_string())
        .collect();

    CohortResult {
        version: match cfg.version {
            LymphGenVersion::V1 => "1.0".into(),
            LymphGenVersion::V2 => "2.0".into(),
        },
        included_subtypes,
        predictions,
        compare,
        warnings,
    }
}

/// Exact port of `predict.flatfile` in `Model9.R`.
fn predict_samples_with_model(
    samp_features: &[HashSet<u32>],
    model: &SubModel,
    mincount: &[usize],
) -> (Vec<Vec<f64>>, Vec<Vec<usize>>) {
    let nsamp = samp_features.len();
    let n1 = model.ntype;
    let mut mat = vec![vec![0.0f64; n1]; nsamp];
    let mut mcnt = vec![vec![0usize; n1]; nsamp];

    for entry in &model.entries {
        let j = entry.subtype_idx;
        let base_w = entry.weights[0];
        let depth = entry.feature_indices.len();

        for s in 0..nsamp {
            let mut cur = base_w;
            // Reverse order so lower index (higher priority, level 1) overwrites higher index
            for k in (1..=depth).rev() {
                let fid = entry.feature_indices[k - 1];
                if samp_features[s].contains(&fid) {
                    cur = entry.weights[k];
                }
            }
            mat[s][j] += cur;
            if cur > base_w {
                mcnt[s][j] += 1;
            }
        }
    }

    let mut outmat = vec![vec![0.0f64; n1]; nsamp];
    for s in 0..nsamp {
        for j in 0..n1 {
            let e = mat[s][j].exp();
            let mut p = e / (1.0 + e);
            if mcnt[s][j] < mincount[j] && p > 0.5 {
                p = -p;
            }
            outmat[s][j] = p;
        }
    }

    (outmat, mcnt)
}

/// Exact port of `Quick.check` + `combine.res` for one sample.
pub fn quick_check_row(probs: &[f64; 6]) -> [bool; 6] {
    let hit5 = probs.iter().filter(|&&p| p > 0.5).count();
    let mut res = [false; 6];
    for i in 0..6 {
        res[i] = probs[i] > 0.9 || (probs[i] > 0.5 && hit5 == 1);
    }
    res
}

fn combine_res_row(probs_opt: &[Option<f64>; 6]) -> String {
    let mut probs = [0.0f64; 6];
    for i in 0..6 {
        probs[i] = probs_opt[i].unwrap_or(0.0);
    }
    let flags = quick_check_row(&probs);
    let mut parts = Vec::new();
    for i in 0..6 {
        if flags[i] {
            parts.push(SUBTYPES[i]);
        }
    }
    if parts.is_empty() {
        "Other".into()
    } else {
        parts.join("/")
    }
}

/// Post-classification stratification of EZB into EZB-MYC+ / EZB-MYC- when MYC translocation status is known.
fn apply_ezb_myc_stratification(call: &str, myc: Option<bool>) -> String {
    let Some(is_myc_pos) = myc else {
        return call.to_string();
    };
    let ezb_label = if is_myc_pos { "EZB-MYC+" } else { "EZB-MYC-" };
    call.split('/')
        .map(|part| if part == "EZB" { ezb_label } else { part })
        .collect::<Vec<_>>()
        .join("/")
}

/// Exact port of `predict.samp` in `Model9.R` for a training sample `s_idx` in `model.entries[..].startdat`.
fn predict_training_sample(model: &SubModel, s_idx: usize) -> (Vec<f64>, Vec<usize>) {
    let n1 = model.ntype;
    let mut log_scr = vec![0.0f64; n1];
    let mut nhit = vec![0usize; n1];

    for entry in &model.entries {
        if let Some(lv) = entry.startdat[s_idx] {
            let j = entry.subtype_idx;
            log_scr[j] += entry.weights[lv as usize];
            if lv != 0 {
                nhit[j] += 1;
            }
        }
    }

    let scr: Vec<f64> = log_scr.into_iter().map(|v| v.exp()).collect();
    (scr, nhit)
}

fn compute_compare_table(
    rf: &ReferenceData,
    bundle: &crate::model::Model9Bundle,
    modset: &[usize],
    test_subtypes: &[bool; 6],
) -> Vec<CompareRow> {
    let mut try_a53 = vec![0.0f64; rf.nsamp];
    if test_subtypes[5] {
        if let Some(model_a53) = bundle.models[8].as_ref() {
            let mut cgh_idx = 0usize;
            for s in 0..rf.nsamp {
                if rf.has_cgh[s] {
                    let (scr, nhit) = predict_training_sample(model_a53, cgh_idx);
                    let mut val = scr[0];
                    if nhit[0] < DEFAULT_MINCOUNT[5] {
                        val = 0.0;
                    }
                    try_a53[s] = val;
                    cgh_idx += 1;
                }
            }
        }
    }

    let mut out_rows = Vec::new();
    for &j in modset {
        let mut outmat = vec![[0.0f64; 6]; rf.nsamp];
        let mut orig_mat = rf.original_pred.clone();
        for s in 0..rf.nsamp {
            for k in 0..6 {
                if !test_subtypes[k] {
                    orig_mat[s][k] = 0.0;
                }
            }
        }
        if j % 2 == 1 {
            for s in 0..rf.nsamp {
                outmat[s][5] = try_a53[s];
            }
        } else {
            for s in 0..rf.nsamp {
                orig_mat[s][5] = 0.0;
            }
        }

        for s in 0..rf.nsamp {
            let m_idx = if j % 2 == 1 && !rf.has_cgh[s] {
                j + 1
            } else {
                j
            };
            let model = bundle.models[m_idx - 1]
                .as_ref()
                .expect("Compare submodel missing");
            let (scr, nhit) = predict_training_sample(model, s);
            for k in 0..5 {
                let mut val = scr[k];
                if nhit[k] < DEFAULT_MINCOUNT[k] {
                    val = 0.0;
                }
                outmat[s][k] = val;
            }
        }

        // Convert odds -> probability: val / (1 + val)
        for s in 0..rf.nsamp {
            for k in 0..6 {
                outmat[s][k] = outmat[s][k] / (1.0 + outmat[s][k]);
            }
        }

        // checkMatch
        let mut col_has_orig = [false; 6];
        for s in 0..rf.nsamp {
            for k in 0..6 {
                if orig_mat[s][k] != 0.0 {
                    col_has_orig[k] = true;
                }
            }
        }

        let mut counts = [[0usize; 4]; 6]; // [tn, fn, fp, tp]
        for s in 0..rf.nsamp {
            let o_call = quick_check_row(&orig_mat[s]);
            let n_call = quick_check_row(&outmat[s]);
            for k in 0..6 {
                if k == 5 && !rf.has_cgh[s] {
                    continue;
                }
                let idx = (o_call[k] as usize) + 2 * (n_call[k] as usize);
                counts[k][idx] += 1;
            }
        }

        for k in 0..6 {
            if !col_has_orig[k] {
                continue;
            }
            let tn = counts[k][0];
            let fneg = counts[k][1];
            let fpos = counts[k][2];
            let tp = counts[k][3];
            let sensitivity = if fneg + tp > 0 {
                tp as f64 / (fneg + tp) as f64
            } else {
                f64::NAN
            };
            let specificity = if tn + fpos > 0 {
                tn as f64 / (tn + fpos) as f64
            } else {
                f64::NAN
            };
            let precision = if fpos + tp > 0 {
                tp as f64 / (fpos + tp) as f64
            } else {
                f64::NAN
            };
            out_rows.push(CompareRow {
                model: MODEL_NAMES[j - 1].into(),
                subtype: SUBTYPES[k].into(),
                true_neg: tn,
                false_neg: fneg,
                false_pos: fpos,
                true_pos: tp,
                sensitivity,
                specificity,
                precision,
            });
        }
    }

    out_rows
}

/// Exact port of `expand.arm` in `Model9.R`.
pub fn expand_arms(arms: &[ArmEvent]) -> Vec<ArmEvent> {
    let mut normalized: Vec<ArmEvent> = Vec::with_capacity(arms.len());
    for a in arms {
        let mut arm = a.arm.trim().to_string();
        // Normalize X->23, Y->24, chrom->Chrom
        if arm.starts_with('X') || arm.starts_with('x') {
            arm = format!("23{}", &arm[1..]);
        } else if arm.starts_with('Y') || arm.starts_with('y') {
            arm = format!("24{}", &arm[1..]);
        }
        if let Some(prefix) = arm.strip_suffix("chrom") {
            arm = format!("{}Chrom", prefix);
        } else if let Some(prefix) = arm.strip_suffix("CHROM") {
            arm = format!("{}Chrom", prefix);
        }
        normalized.push(ArmEvent {
            sample_name: a.sample_name.clone(),
            arm,
            event_type: a.event_type.to_ascii_uppercase(),
        });
    }

    let mut out = normalized.clone();
    // Map (sample, type) -> set of arms
    let mut p_set: HashSet<(String, String, u8)> = HashSet::new();
    let mut q_set: HashSet<(String, String, u8)> = HashSet::new();

    for a in &normalized {
        for chr in 1u8..=24 {
            let chrom_tag = format!("{}Chrom", chr);
            let p_tag = format!("{}p", chr);
            let q_tag = format!("{}q", chr);
            if a.arm.eq_ignore_ascii_case(&chrom_tag) {
                out.push(ArmEvent {
                    sample_name: a.sample_name.clone(),
                    arm: p_tag,
                    event_type: a.event_type.clone(),
                });
                out.push(ArmEvent {
                    sample_name: a.sample_name.clone(),
                    arm: q_tag,
                    event_type: a.event_type.clone(),
                });
            } else if a.arm.eq_ignore_ascii_case(&p_tag) {
                p_set.insert((a.sample_name.clone(), a.event_type.clone(), chr));
            } else if a.arm.eq_ignore_ascii_case(&q_tag) {
                q_set.insert((a.sample_name.clone(), a.event_type.clone(), chr));
            }
        }
    }

    for (samp, typ, chr) in q_set {
        if p_set.contains(&(samp.clone(), typ.clone(), chr)) {
            out.push(ArmEvent {
                sample_name: samp,
                arm: format!("{}Chrom", chr),
                event_type: typ,
            });
        }
    }

    out
}
