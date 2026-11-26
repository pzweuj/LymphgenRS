use crate::reference::{BitSet574, ReferenceData};
use crate::stats::{lab_fish_row, FishRow};
use std::collections::HashSet;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum LymphGenVersion {
    V1,
    V2,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CghClass {
    /// 0: Full copy number (AMP, GAIN, HETLOSS, HOMDEL)
    Full = 0,
    /// 1: No copy number
    None = 1,
    /// 2: HOMDEL and AMP only
    HomdelAmpOnly = 2,
    /// 3: HETLOSS and GAIN only
    HetlossGainOnly = 3,
}

pub const DEFAULT_FORCE_CGH: [i32; 5] = [6689, 5966, 1029, 4853, 7874];

/// One gene entry inside a trained Bayesian submodel.
#[derive(Debug, Clone)]
pub struct GeneModelEntry {
    /// 0-based subtype index within this SubModel (0..5 for Stage 1, 0 for Stage 2 A53)
    pub subtype_idx: usize,
    /// 1-based Feature.Index list for hierarchical levels 1, 2, ... (empty if dummy row)
    pub feature_indices: Vec<u32>,
    /// Bayesian log-likelihood weights: weights[0] = wild-type (level 0), weights[k] = level k
    pub weights: Vec<f64>,
    /// Training cohort hierarchical calls (len = nsamp in this stage)
    pub startdat: Vec<Option<u8>>,
}

/// A trained Naive Bayes model covering `ntype` subtypes (5 for Stage 1, 1 for Stage 2 A53).
#[derive(Debug, Clone)]
pub struct SubModel {
    pub ntype: usize,
    pub max_depth: usize,
    pub entries: Vec<GeneModelEntry>,
}

/// The 9-slot model bundle (indices 0..8 for Stage 1 models 1..8, index 8 for Stage 2 A53).
#[derive(Debug, Clone)]
pub struct Model9Bundle {
    pub models: [Option<SubModel>; 9],
}

#[derive(Debug, Clone)]
pub struct ModelBuildOptions<'a> {
    pub version: LymphGenVersion,
    pub cgh_class: CghClass,
    pub has_trunc: bool,
    pub has_l265p: bool,
    pub mut_genelist: &'a HashSet<i32>,
    pub cgh_genelist: &'a HashSet<i32>,
    pub has_arm_file: bool,
    pub modelcheck: &'a [usize], // 1-based indices in 1..=9
    pub force_cgh: &'a [i32],
}

/// Precomputed full-training-set eligible `gene_order`s per subtype for LymphGen 2.0.
struct FullEligibleCache {
    stage1: [HashSet<i32>; 5],
    stage2: HashSet<i32>,
}

fn compute_full_eligible(rf: &ReferenceData, has_l265p: bool) -> FullEligibleCache {
    let custom_drop = vec![false; rf.nfeat];

    // Stage 1 full feature set
    let keep_s1 = get_featureset(
        rf,
        0,
        false,
        false,
        &custom_drop,
        &DEFAULT_FORCE_CGH,
        1,
        has_l265p,
    );
    let mut stage1: [HashSet<i32>; 5] = Default::default();
    let sample_mask_all = rf.all_mask;
    for st in 0..5 {
        let mut lab_mask = BitSet574::empty();
        for s in 0..rf.nsamp {
            if rf.labels[s] as usize == st {
                lab_mask.set(s);
            }
        }
        let keepset: Vec<usize> = (0..rf.nfeat).filter(|&r| keep_s1[st][r]).collect();
        let sum_lab = lab_mask.count_ones() as f64;
        let minnum = 4.0f64.max(sum_lab / 10.0 - 1.0);
        let hier = get_hier(
            rf,
            &sample_mask_all,
            &lab_mask,
            &keepset,
            0.001,
            0.05,
            minnum,
            st != 0,
            0.2,
            None,
        );
        for item in &hier {
            if let Some(&first_fidx) = item.feature_indices.first() {
                if first_fidx > 0 {
                    stage1[st].insert(rf.uber[(first_fidx - 1) as usize].gene_order);
                }
            }
        }
    }

    // Stage 2 (A53) full feature set
    let keep_s2 = get_featureset(
        rf,
        0,
        false,
        false,
        &custom_drop,
        &DEFAULT_FORCE_CGH,
        2,
        has_l265p,
    );
    let mut sample_mask_cgh = BitSet574::empty();
    let mut lab_mask_a53 = BitSet574::empty();
    for s in 0..rf.nsamp {
        if rf.has_cgh[s] {
            sample_mask_cgh.set(s);
            if rf.labels[s] == 5 {
                lab_mask_a53.set(s);
            }
        }
    }
    let keepset_s2: Vec<usize> = (0..rf.nfeat).filter(|&r| keep_s2[0][r]).collect();
    let sum_lab_a53 = lab_mask_a53.count_ones() as f64;
    let minnum_a53 = 4.0f64.max(sum_lab_a53 / 10.0 - 1.0);
    let hier_s2 = get_hier(
        rf,
        &sample_mask_cgh,
        &lab_mask_a53,
        &keepset_s2,
        0.001,
        0.05,
        minnum_a53,
        false,
        0.2,
        None,
    );
    let mut stage2 = HashSet::new();
    for item in &hier_s2 {
        if let Some(&first_fidx) = item.feature_indices.first() {
            if first_fidx > 0 {
                stage2.insert(rf.uber[(first_fidx - 1) as usize].gene_order);
            }
        }
    }

    FullEligibleCache { stage1, stage2 }
}

/// Exact port of `Model9` in `Model9.R`, extended with LymphGen 2.0 feature eligibility.
pub fn build_model9(rf: &ReferenceData, opts: &ModelBuildOptions<'_>) -> Model9Bundle {
    let mut custom_drop = vec![true; rf.nfeat];
    for (r, u) in rf.uber.iter().enumerate() {
        let in_mut = opts.mut_genelist.contains(&u.entrez_id);
        let in_cgh = opts.cgh_genelist.contains(&u.entrez_id);
        if in_mut && (u.nosub_index == 5 || u.nosub_index == 9) {
            custom_drop[r] = false;
        }
        if in_cgh && (1..=4).contains(&u.nosub_index) {
            custom_drop[r] = false;
        }
        if in_mut && in_cgh {
            custom_drop[r] = false;
        }
        if !opts.has_arm_file && u.entrez_id < 0 {
            custom_drop[r] = true;
        }
        if !opts.has_trunc && matches!(u.nosub_index, 5..=8 | 13) {
            custom_drop[r] = true;
        }
    }

    let eligible_cache = if opts.version == LymphGenVersion::V2 {
        Some(compute_full_eligible(rf, opts.has_l265p))
    } else {
        None
    };
    let s1_elig: Option<&[HashSet<i32>; 5]> = eligible_cache.as_ref().map(|c| &c.stage1);
    let s2_elig: Option<&HashSet<i32>> = eligible_cache.as_ref().map(|c| &c.stage2);

    let has_any = |ids: &[usize]| ids.iter().any(|id| opts.modelcheck.contains(id));
    let cgh_def = opts.cgh_class as u8;

    let mut models: [Option<SubModel>; 9] = Default::default();

    // 1: Full
    if has_any(&[1]) {
        let km = get_featureset(
            rf,
            cgh_def,
            false,
            false,
            &custom_drop,
            opts.force_cgh,
            1,
            opts.has_l265p,
        );
        models[0] = Some(get_model_stage1(rf, &km, s1_elig));
    }
    // 2: NoCGH (built if 1 or 2 is in modelcheck, because 1 needs 2 for non-CGH training samples during Compare)
    if has_any(&[1, 2]) {
        let km = get_featureset(
            rf,
            1,
            false,
            false,
            &custom_drop,
            opts.force_cgh,
            1,
            opts.has_l265p,
        );
        models[1] = Some(get_model_stage1(rf, &km, s1_elig));
    }
    // 3: NoBCL2Fus
    if has_any(&[3]) {
        let km = get_featureset(
            rf,
            cgh_def,
            true,
            false,
            &custom_drop,
            opts.force_cgh,
            1,
            opts.has_l265p,
        );
        models[2] = Some(get_model_stage1(rf, &km, s1_elig));
    }
    // 4: NoBCL2CGH
    if has_any(&[3, 4]) {
        let km = get_featureset(
            rf,
            1,
            true,
            false,
            &custom_drop,
            opts.force_cgh,
            1,
            opts.has_l265p,
        );
        models[3] = Some(get_model_stage1(rf, &km, s1_elig));
    }
    // 5: NoBCL6Fus
    if has_any(&[5]) {
        let km = get_featureset(
            rf,
            cgh_def,
            false,
            true,
            &custom_drop,
            opts.force_cgh,
            1,
            opts.has_l265p,
        );
        models[4] = Some(get_model_stage1(rf, &km, s1_elig));
    }
    // 6: NoBCL6CGH
    if has_any(&[5, 6]) {
        let km = get_featureset(
            rf,
            1,
            false,
            true,
            &custom_drop,
            opts.force_cgh,
            1,
            opts.has_l265p,
        );
        models[5] = Some(get_model_stage1(rf, &km, s1_elig));
    }
    // 7: NoFus
    if has_any(&[7]) {
        let km = get_featureset(
            rf,
            cgh_def,
            true,
            true,
            &custom_drop,
            opts.force_cgh,
            1,
            opts.has_l265p,
        );
        models[6] = Some(get_model_stage1(rf, &km, s1_elig));
    }
    // 8: NoFusCGH
    if has_any(&[7, 8]) {
        let km = get_featureset(
            rf,
            1,
            true,
            true,
            &custom_drop,
            opts.force_cgh,
            1,
            opts.has_l265p,
        );
        models[7] = Some(get_model_stage1(rf, &km, s1_elig));
    }
    // 9: A53 (Stage 2)
    if has_any(&[9]) {
        let km = get_featureset(
            rf,
            cgh_def,
            false,
            false,
            &custom_drop,
            opts.force_cgh,
            2,
            opts.has_l265p,
        );
        models[8] = Some(get_model_stage2_a53(rf, &km[0], s2_elig));
    }

    Model9Bundle { models }
}

/// Exact port of `Get.Featureset` in `Model9.R`.
#[allow(clippy::too_many_arguments)]
fn get_featureset(
    rf: &ReferenceData,
    drop_cgh: u8,
    drop_bcl2_fus: bool,
    drop_bcl6_fus: bool,
    custom_drop: &[bool],
    force_cgh: &[i32],
    stage: u8,
    has_l265p: bool,
) -> Vec<Vec<bool>> {
    let n = rf.nfeat;
    let mut useset: Vec<bool> = (0..n)
        .map(|r| rf.uber[r].full_cat_index != 0 && !custom_drop[r])
        .collect();

    if !force_cgh.is_empty() && drop_cgh == 0 {
        for &fg in force_cgh {
            if let Some(idx) = (0..n).find(|&r| rf.uber[r].entrez_id == fg && useset[r]) {
                let chrom = rf.uber[idx].chrom;
                let gstart = rf.uber[idx].gene_start;
                let gstop = rf.uber[idx].gene_stop;
                if gstart >= 0 && gstop >= 0 {
                    for r in 0..n {
                        let u = &rf.uber[r];
                        if u.uses_cgh && u.chrom == chrom && u.gene_start >= 0 && u.gene_stop >= 0 {
                            if u.gene_start < gstop + 1_000_000 && u.gene_stop > gstart - 1_000_000
                            {
                                useset[r] = false;
                            }
                        }
                    }
                    for r in 0..n {
                        let u = &rf.uber[r];
                        if u.uses_cgh && u.entrez_id == fg && u.full_cat_index != 0 && !custom_drop[r]
                        {
                            useset[r] = true;
                        }
                    }
                }
            }
        }
    }

    for r in 0..n {
        if !useset[r] {
            continue;
        }
        let u = &rf.uber[r];
        let ntot = rf.row_ones[r].count_ones();
        if ntot < 4 {
            useset[r] = false;
            continue;
        }
        let nmut = if u.mut_feat > 0 {
            rf.row_ones[(u.mut_feat - 1) as usize].count_ones()
        } else {
            0
        };
        let ncg = if u.cgh_feat > 0 {
            rf.row_ones[(u.cgh_feat - 1) as usize].count_ones()
        } else {
            0
        };
        let mn = nmut.min(ncg);
        let mx = nmut.max(ncg);
        if mn > 0 {
            if ((ntot - mx) as f64) < (4.0f64).min(ntot as f64 / 4.0) {
                useset[r] = false;
                continue;
            }
            if (nmut as f64) < (ntot as f64) / 2.0 {
                useset[r] = false;
                continue;
            }
        }
        if has_l265p && u.gene_order == 3013 {
            // Exclude MYD88 straight when L265P is separated
            useset[r] = false;
            continue;
        }
        if !has_l265p && (u.gene_order == 19871 || u.gene_order == 19872) {
            // Exclude MYD88L265P / MYD88Other when L265P status is not available
            useset[r] = false;
            continue;
        }
        if u.entrez_id < 0 {
            useset[r] = false;
        }
    }

    let mut keep_mat: Vec<Vec<bool>> = if stage == 1 {
        let mut col = useset;
        for (r, u) in rf.uber.iter().enumerate() {
            if matches!(
                u.full_cat_index,
                3 | 4 | 13 | 14 | 113 | 114 | 213 | 214 | 313 | 314
            ) {
                col[r] = false;
            }
        }
        if !drop_bcl6_fus {
            col[3618] = true; // Feature.Index 3619: BCL6 fusion
            for r in 3619..=3652 {
                col[r] = false;
            }
        }
        if !drop_bcl2_fus {
            col[3533] = true; // Feature.Index 3534: BCL2 fusion
            for r in 3534..=3567 {
                col[r] = false;
            }
        }
        vec![col.clone(), col.clone(), col.clone(), col.clone(), col]
    } else {
        let mut col = useset;
        for (r, u) in rf.uber.iter().enumerate() {
            if u.entrez_id < 0 {
                col[r] = true;
            }
            if u.chrom == 17 && u.uses_cgh {
                col[r] = false;
            }
            if u.entrez_id == 7157 {
                col[r] = true;
            }
            if custom_drop[r] {
                col[r] = false;
            }
        }
        vec![col]
    };

    if drop_cgh > 0 {
        for col in &mut keep_mat {
            match drop_cgh {
                1 => {
                    for (r, u) in rf.uber.iter().enumerate() {
                        if u.uses_cgh {
                            col[r] = false;
                        }
                    }
                }
                2 => {
                    for (r, u) in rf.uber.iter().enumerate() {
                        if matches!(
                            u.full_cat_index,
                            3 | 4
                                | 8
                                | 12
                                | 13
                                | 14
                                | 108
                                | 112
                                | 113
                                | 114
                                | 213
                                | 214
                                | 308
                                | 313
                                | 314
                        ) {
                            col[r] = false;
                        }
                    }
                }
                3 => {
                    for (r, u) in rf.uber.iter().enumerate() {
                        if matches!(
                            u.full_cat_index,
                            1 | 2
                                | 6
                                | 7
                                | 10
                                | 11
                                | 106
                                | 107
                                | 110
                                | 111
                                | 210
                                | 211
                                | 310
                                | 311
                        ) {
                            col[r] = false;
                        }
                    }
                }
                _ => {}
            }
        }
    }

    keep_mat
}

struct HierEntry {
    feature_indices: Vec<u32>,
    calls: Vec<Option<u8>>, // length = rf.nsamp
}

fn get_model_stage1(
    rf: &ReferenceData,
    keep_mat: &[Vec<bool>],
    v2_eligible: Option<&[HashSet<i32>; 5]>,
) -> SubModel {
    let mut lab_masks = [BitSet574::empty(); 5];
    for s in 0..rf.nsamp {
        let l = rf.labels[s] as usize;
        if l < 5 {
            lab_masks[l].set(s);
        }
    }
    let sample_mask = rf.all_mask;
    let mut raw_entries: Vec<(usize, HierEntry)> = Vec::new();

    for st in 0..5 {
        let keepset: Vec<usize> = (0..rf.nfeat).filter(|&r| keep_mat[st][r]).collect();
        let sum_lab = lab_masks[st].count_ones() as f64;
        let minnum = 4.0f64.max(sum_lab / 10.0 - 1.0);
        let elig = v2_eligible.map(|arr| &arr[st]);
        let hier = get_hier(
            rf,
            &sample_mask,
            &lab_masks[st],
            &keepset,
            0.001,
            0.05,
            minnum,
            st != 0,
            0.2,
            elig,
        );
        for h in hier {
            raw_entries.push((st, h));
        }
    }

    let sample_indices: Vec<usize> = (0..rf.nsamp).collect();
    finalize_submodel(5, &sample_indices, &lab_masks, raw_entries, 1.0)
}

fn get_model_stage2_a53(
    rf: &ReferenceData,
    keep_col: &[bool],
    v2_eligible: Option<&HashSet<i32>>,
) -> SubModel {
    let mut sample_mask = BitSet574::empty();
    let mut lab_mask = BitSet574::empty();
    let mut sample_indices = Vec::new();
    for s in 0..rf.nsamp {
        if rf.has_cgh[s] {
            sample_mask.set(s);
            sample_indices.push(s);
            if rf.labels[s] == 5 {
                lab_mask.set(s);
            }
        }
    }
    let keepset: Vec<usize> = (0..rf.nfeat).filter(|&r| keep_col[r]).collect();
    let sum_lab = lab_mask.count_ones() as f64;
    let minnum = 4.0f64.max(sum_lab / 10.0 - 1.0);
    let hier = get_hier(
        rf,
        &sample_mask,
        &lab_mask,
        &keepset,
        0.001,
        0.05,
        minnum,
        false,
        0.2,
        v2_eligible,
    );
    let raw_entries: Vec<(usize, HierEntry)> = hier.into_iter().map(|h| (0, h)).collect();
    let lab_masks = [lab_mask];
    finalize_submodel(1, &sample_indices, &lab_masks, raw_entries, 1.0)
}

fn finalize_submodel(
    ntype: usize,
    sample_indices: &[usize],
    lab_masks: &[BitSet574],
    raw_entries: Vec<(usize, HierEntry)>,
    sd_adjust: f64,
) -> SubModel {
    let mut max_depth = 0usize;
    for (_, h) in &raw_entries {
        for &s in sample_indices {
            if let Some(v) = h.calls[s] {
                if (v as usize) > max_depth {
                    max_depth = v as usize;
                }
            }
        }
    }

    let nlevels = max_depth + 1;
    let mut entries = Vec::with_capacity(raw_entries.len());

    for (st, h) in raw_entries {
        let mut n1 = vec![0.0f64; nlevels];
        let mut n2 = vec![0.0f64; nlevels];
        let lm = &lab_masks[st];

        let mut startdat = Vec::with_capacity(sample_indices.len());
        for &s in sample_indices {
            let c = h.calls[s];
            startdat.push(c);
            if let Some(lv) = c {
                let lvu = lv as usize;
                if lm.get(s) {
                    n1[lvu] += 1.0;
                } else {
                    n2[lvu] += 1.0;
                }
            }
        }

        // 0.25 smoothing matching Model9.R lines 847-851
        for j in 0..nlevels {
            if n1[j] == 0.0 && n2[j] > 0.0 {
                n1[j] = 0.25;
            } else if n2[j] == 0.0 && n1[j] > 0.0 {
                n2[j] = 0.25;
            }
        }

        let sum1: f64 = n1.iter().sum();
        let sum2: f64 = n2.iter().sum();

        let mut weights = vec![0.0f64; nlevels];
        for j in 0..nlevels {
            if n1[j] + n2[j] == 0.0 {
                weights[j] = 0.0;
            } else {
                let raw = (n1[j] / n2[j]).ln() - (sum1 / sum2).ln();
                let q1 = 1.0 - n1[j] / sum1;
                let q2 = 1.0 - n2[j] / sum2;
                let adjst = (q1 / n1[j] + q2 / n2[j]).sqrt();
                weights[j] = if raw > 0.0 {
                    (raw - sd_adjust * adjst).max(0.0001)
                } else if raw < 0.0 {
                    (raw + sd_adjust * adjst).min(-0.0001)
                } else {
                    0.0
                };
            }
        }

        entries.push(GeneModelEntry {
            subtype_idx: st,
            feature_indices: h.feature_indices,
            weights,
            startdat,
        });
    }

    SubModel {
        ntype,
        max_depth,
        entries,
    }
}

/// Exact port of `getHier` in `Model9.R`, with LymphGen 2.0 gene eligibility support.
#[allow(clippy::too_many_arguments)]
fn get_hier(
    rf: &ReferenceData,
    sample_mask: &BitSet574,
    lab_mask: &BitSet574,
    keepset: &[usize],
    p1: f64,
    pvcut2: f64,
    minnum: f64,
    droplossgain: bool,
    minprev: f64,
    v2_eligible: Option<&HashSet<i32>>,
) -> Vec<HierEntry> {
    let lab0_mask = sample_mask.and_not(lab_mask);

    struct Cand {
        row0: usize,
        fish: FishRow,
        ntot_in_sample_mask: u32,
    }

    let mut cands: Vec<Cand> = Vec::with_capacity(keepset.len());
    for &row0 in keepset {
        let fish = lab_fish_row(&rf.row_ones[row0], rf.row_na(row0), &lab0_mask, lab_mask);
        let ntot_in_sample_mask = rf.row_ones[row0].count_and(sample_mask);
        cands.push(Cand {
            row0,
            fish,
            ntot_in_sample_mask,
        });
    }

    // Stable sort by Fisher p-value ascending (matches R order())
    cands.sort_by(|a, b| a.fish.pval.total_cmp(&b.fish.pval));
    let cand_rows: Vec<usize> = cands.iter().map(|c| c.row0).collect();

    let mut stillin: Vec<bool> = cands
        .iter()
        .map(|c| {
            if (c.ntot_in_sample_mask as f64) <= minnum {
                return false;
            }
            if c.fish.prev1 < c.fish.prev0 {
                return false;
            }
            true
        })
        .collect();

    let mut out: Vec<HierEntry> = Vec::new();
    let mut run = 0usize;
    let runn = 190usize;

    while run < runn {
        // Find next best candidate
        let best_pos = (0..cands.len()).find(|&idx| {
            if !stillin[idx] {
                return false;
            }
            let pv = cands[idx].fish.pval;
            if pv < p1 {
                return true;
            }
            if let Some(elig) = v2_eligible {
                if pv < pvcut2 && elig.contains(&rf.uber[cands[idx].row0].gene_order) {
                    return true;
                }
            }
            false
        });

        let Some(ubbest) = best_pos else {
            break;
        };
        run += 1;

        let target_go = rf.uber[cands[ubbest].row0].gene_order;
        let set_indices: Vec<usize> = (0..cands.len())
            .filter(|&k| stillin[k] && rf.uber[cands[k].row0].gene_order == target_go)
            .collect();

        let in_v2_elig = v2_eligible.is_some_and(|e| e.contains(&target_go));
        let passes_gene = if in_v2_elig {
            set_indices
                .iter()
                .any(|&k| cands[k].fish.pval < pvcut2 && cands[k].fish.prev1 > cands[k].fish.prev0)
        } else {
            set_indices
                .iter()
                .any(|&k| cands[k].fish.pval < p1 && cands[k].fish.prev1 > minprev)
        };

        if passes_gene {
            if set_indices.len() > 1 {
                let cur_rows: Vec<usize> = set_indices.iter().map(|&k| cands[k].row0).collect();
                if let Some((fidxs, calls, has_cgh)) = grab_hier(
                    rf,
                    &cur_rows,
                    sample_mask,
                    lab_mask,
                    pvcut2,
                    minnum,
                    droplossgain,
                ) {
                    if !fidxs.is_empty() {
                        out.push(HierEntry {
                            feature_indices: fidxs,
                            calls,
                        });
                        if has_cgh {
                            suppress_nearby_cgh_rows(
                                rf,
                                &cand_rows,
                                &mut stillin,
                                cands[set_indices[0]].row0,
                            );
                        }
                    }
                }
            } else {
                let row0 = cands[set_indices[0]].row0;
                let u = &rf.uber[row0];
                if !matches!(u.full_cat_index, 3 | 4) || !droplossgain {
                    let calls: Vec<Option<u8>> =
                        (0..rf.nsamp).map(|s| rf.cell_val(row0, s)).collect();
                    out.push(HierEntry {
                        feature_indices: vec![u.feature_index],
                        calls,
                    });
                    if matches!(u.nosub_index, 1..=4 | 6..=8 | 10..=14) {
                        suppress_nearby_cgh_rows(rf, &cand_rows, &mut stillin, row0);
                    }
                }
            }
        }

        for &k in &set_indices {
            stillin[k] = false;
        }
    }

    // Pad to at least 2 entries with dummy 0 rows (matches Model9.R lines 966-975)
    while out.len() < 2 {
        out.push(HierEntry {
            feature_indices: vec![],
            calls: vec![Some(0); rf.nsamp],
        });
    }

    out
}

fn suppress_nearby_cgh_rows(
    rf: &ReferenceData,
    row0s: &[usize],
    stillin: &mut [bool],
    anchor_row0: usize,
) {
    let cur = &rf.uber[anchor_row0];
    if cur.gene_start < 0 || cur.gene_stop < 0 {
        return;
    }
    let chrom = cur.chrom;
    let gstart = cur.gene_start;
    let gstop = cur.gene_stop;
    for (k, &r0) in row0s.iter().enumerate() {
        if !stillin[k] {
            continue;
        }
        let u = &rf.uber[r0];
        if u.chrom == chrom
            && u.gene_start >= 0
            && u.gene_stop >= 0
            && u.gene_start < gstop + 15_000_000
            && u.gene_stop > gstart - 15_000_000
            && matches!(u.nosub_index, 1..=4 | 6..=8 | 10..=14)
        {
            stillin[k] = false;
        }
    }
}

struct SubOut {
    fidxs: Vec<u32>,
    calls: Vec<Option<u8>>, // length = rf.nsamp
}

/// Exact port of `grabHier` in `Model9.R`.
fn grab_hier(
    rf: &ReferenceData,
    input_rows: &[usize],
    sample_mask: &BitSet574,
    lab_mask: &BitSet574,
    pvcut2: f64,
    minnum: f64,
    droplossgain: bool,
) -> Option<(Vec<u32>, Vec<Option<u8>>, bool)> {
    // Deduplicate by nosub_index (keeping first = most statistically significant)
    let mut seen_nosub = [false; 256];
    let mut cur_rows: Vec<usize> = Vec::new();
    for &r0 in input_rows {
        let ns = rf.uber[r0].nosub_index as usize;
        if !seen_nosub[ns] {
            seen_nosub[ns] = true;
            cur_rows.push(r0);
        }
    }

    let lab0_mask = sample_mask.and_not(lab_mask);
    let stx: Vec<(FishRow, f64, u32)> = cur_rows
        .iter()
        .map(|&r0| {
            let f = lab_fish_row(&rf.row_ones[r0], rf.row_na(r0), &lab0_mask, lab_mask);
            let cv = f.comboval();
            let n_nz = rf.row_ones[r0].count_and(sample_mask);
            (f, cv, n_nz)
        })
        .collect();

    let pv: Vec<bool> = stx
        .iter()
        .map(|(f, _, n_nz)| f.pval < pvcut2 && (*n_nz as f64) > minnum)
        .collect();

    let mut upset: Vec<usize> = Vec::new();
    let mut dnset: Vec<usize> = Vec::new();
    let mut mutset: Vec<usize> = Vec::new();
    let mut cmpset: Vec<usize> = Vec::new();

    for (i, &r0) in cur_rows.iter().enumerate() {
        if !pv[i] {
            continue;
        }
        match rf.uber[r0].nosub_index {
            1 | 3 => upset.push(i),
            2 | 4 => dnset.push(i),
            5 | 9 => mutset.push(i),
            6..=8 | 10..=14 => cmpset.push(i),
            _ => {}
        }
    }

    let mut cgset: Vec<usize> = if !upset.is_empty() && !dnset.is_empty() {
        let min_up = upset
            .iter()
            .map(|&i| stx[i].0.pval)
            .fold(f64::INFINITY, f64::min);
        let min_dn = dnset
            .iter()
            .map(|&i| stx[i].0.pval)
            .fold(f64::INFINITY, f64::min);
        if min_up < min_dn {
            upset
        } else {
            dnset
        }
    } else if !upset.is_empty() {
        upset
    } else {
        dnset
    };

    let mut use_bestcomp = false;
    let mut has_cgh = false;
    let mut out_opt: Option<SubOut> = None;

    // Case 1: both CGH and Mutation subfeatures pass
    if !cgset.is_empty() && !mutset.is_empty() {
        let mut mut_idx = mutset.clone();
        mut_idx.sort_by(|&a, &b| rf.uber[cur_rows[b]].nosub_index.cmp(&rf.uber[cur_rows[a]].nosub_index));
        let mut cg_idx = cgset.clone();
        cg_idx.sort_by(|&a, &b| rf.uber[cur_rows[b]].nosub_index.cmp(&rf.uber[cur_rows[a]].nosub_index));

        let max_mut_eff = mut_idx
            .iter()
            .map(|&i| stx[i].1.abs())
            .fold(0.0f64, f64::max);
        let max_cg_eff = cg_idx
            .iter()
            .map(|&i| stx[i].1.abs())
            .fold(0.0f64, f64::max);

        let mut_rows: Vec<usize> = mut_idx.iter().map(|&i| cur_rows[i]).collect();
        let cg_rows: Vec<usize> = cg_idx.iter().map(|&i| cur_rows[i]).collect();

        let mut useboth = true;
        if max_mut_eff >= max_cg_eff {
            let out1 = submake(rf, &mut_rows, sample_mask, lab_mask, pvcut2, minnum);
            let mut setx = BitSet574::empty();
            for s in 0..rf.nsamp {
                if out1.calls[s].is_none() || out1.calls[s] == Some(0) {
                    setx.set(s);
                }
            }
            let sub_x = sample_mask.and(&setx);
            let lab1_x = lab_mask.and(&sub_x);
            let lab0_x = sub_x.and_not(&lab1_x);
            let any_pvy = cg_rows.iter().any(|&r0| {
                let f = lab_fish_row(&rf.row_ones[r0], rf.row_na(r0), &lab0_x, &lab1_x);
                let cnt = rf.row_ones[r0].count_and(&sub_x);
                f.pval < pvcut2 && (cnt as f64) > minnum
            });
            if any_pvy {
                let out2 = submake(rf, &cg_rows, &sub_x, &lab1_x, pvcut2, minnum);
                out_opt = Some(combsub(out1, out2, &setx, rf.nsamp));
                has_cgh = true;
            } else {
                useboth = false;
                cgset.clear();
            }
        } else {
            let out1 = submake(rf, &cg_rows, sample_mask, lab_mask, pvcut2, minnum);
            let mut setx = BitSet574::empty();
            for s in 0..rf.nsamp {
                if out1.calls[s].is_none() || out1.calls[s] == Some(0) {
                    setx.set(s);
                }
            }
            let sub_x = sample_mask.and(&setx);
            let lab1_x = lab_mask.and(&sub_x);
            let lab0_x = sub_x.and_not(&lab1_x);
            let any_pvy = mut_rows.iter().any(|&r0| {
                let f = lab_fish_row(&rf.row_ones[r0], rf.row_na(r0), &lab0_x, &lab1_x);
                let cnt = rf.row_ones[r0].count_and(&sub_x);
                f.pval < pvcut2 && (cnt as f64) > minnum
            });
            if any_pvy {
                let out2 = submake(rf, &mut_rows, &sub_x, &lab1_x, pvcut2, minnum);
                out_opt = Some(combsub(out1, out2, &setx, rf.nsamp));
                has_cgh = true;
            } else {
                useboth = false;
                mutset.clear();
            }
        }
        let _ = useboth;
    }

    // Case 2: neither mut nor cg passes
    if mutset.is_empty() && cgset.is_empty() {
        use_bestcomp = true;
    }

    // Case 3: only CGH passes
    if mutset.is_empty() && !cgset.is_empty() {
        has_cgh = true;
        let min_cg_p = cgset
            .iter()
            .map(|&i| stx[i].0.pval)
            .fold(f64::INFINITY, f64::min);
        let min_cmp_p = cmpset
            .iter()
            .map(|&i| stx[i].0.pval)
            .fold(f64::INFINITY, f64::min);
        let cg_rows: Vec<usize> = cgset.iter().map(|&i| cur_rows[i]).collect();

        if !cmpset.is_empty() && min_cmp_p < min_cg_p {
            let out1 = submake(rf, &cg_rows, sample_mask, lab_mask, pvcut2, minnum);
            if out1.fidxs.len() > 1 {
                let mut setx = BitSet574::empty();
                for s in 0..rf.nsamp {
                    if out1.calls[s].is_none() || out1.calls[s] != Some(1) {
                        setx.set(s);
                    }
                }
                let sety: Vec<usize> = cmpset
                    .iter()
                    .copied()
                    .filter(|&i| matches!(rf.uber[cur_rows[i]].nosub_index, 8 | 12 | 13 | 14))
                    .collect();
                if !sety.is_empty() {
                    let sub_x = sample_mask.and(&setx);
                    let lab1_x = lab_mask.and(&sub_x);
                    let lab0_x = sub_x.and_not(&lab1_x);
                    let best_i = *sety
                        .iter()
                        .min_by(|&&a, &&b| {
                            let fa = lab_fish_row(
                                &rf.row_ones[cur_rows[a]],
                                rf.row_na(cur_rows[a]),
                                &lab0_x,
                                &lab1_x,
                            );
                            let fb = lab_fish_row(
                                &rf.row_ones[cur_rows[b]],
                                rf.row_na(cur_rows[b]),
                                &lab0_x,
                                &lab1_x,
                            );
                            fa.pval.total_cmp(&fb.pval)
                        })
                        .unwrap();
                    let best_row0 = cur_rows[best_i];
                    let mut calls = vec![None; rf.nsamp];
                    for s in 0..rf.nsamp {
                        if let Some(v) = out1.calls[s] {
                            calls[s] = Some(if v == 1 { 1 } else { 0 });
                        }
                        if setx.get(s) && rf.cell_val(best_row0, s) == Some(1) {
                            calls[s] = Some(2);
                        }
                    }
                    out_opt = Some(SubOut {
                        fidxs: vec![out1.fidxs[0], rf.uber[best_row0].feature_index],
                        calls,
                    });
                } else {
                    use_bestcomp = true;
                }
            } else {
                use_bestcomp = true;
            }
        } else {
            out_opt = Some(submake(rf, &cg_rows, sample_mask, lab_mask, pvcut2, minnum));
            has_cgh = true;
        }
    }

    // Case 4: only Mutation passes
    if cgset.is_empty() && !mutset.is_empty() {
        let min_mut_p = mutset
            .iter()
            .map(|&i| stx[i].0.pval)
            .fold(f64::INFINITY, f64::min);
        let min_cmp_p = cmpset
            .iter()
            .map(|&i| stx[i].0.pval)
            .fold(f64::INFINITY, f64::min);
        let mut_rows: Vec<usize> = mutset.iter().map(|&i| cur_rows[i]).collect();

        if !cmpset.is_empty() && min_cmp_p < min_mut_p {
            let out1 = submake(rf, &mut_rows, sample_mask, lab_mask, pvcut2, minnum);
            if out1.fidxs.len() > 1 {
                let mut setx = BitSet574::empty();
                for s in 0..rf.nsamp {
                    if out1.calls[s].is_none() || out1.calls[s] != Some(1) {
                        setx.set(s);
                    }
                }
                let sety: Vec<usize> = cmpset
                    .iter()
                    .copied()
                    .filter(|&i| matches!(rf.uber[cur_rows[i]].nosub_index, 10 | 11 | 12 | 14))
                    .collect();
                if !sety.is_empty() {
                    let sub_x = sample_mask.and(&setx);
                    let lab1_x = lab_mask.and(&sub_x);
                    let lab0_x = sub_x.and_not(&lab1_x);
                    let best_i = *sety
                        .iter()
                        .min_by(|&&a, &&b| {
                            let fa = lab_fish_row(
                                &rf.row_ones[cur_rows[a]],
                                rf.row_na(cur_rows[a]),
                                &lab0_x,
                                &lab1_x,
                            );
                            let fb = lab_fish_row(
                                &rf.row_ones[cur_rows[b]],
                                rf.row_na(cur_rows[b]),
                                &lab0_x,
                                &lab1_x,
                            );
                            fa.pval.total_cmp(&fb.pval)
                        })
                        .unwrap();
                    let best_row0 = cur_rows[best_i];
                    let mut calls = vec![None; rf.nsamp];
                    for s in 0..rf.nsamp {
                        if let Some(v) = out1.calls[s] {
                            calls[s] = Some(if v == 1 { 1 } else { 0 });
                        }
                        if setx.get(s) && rf.cell_val(best_row0, s) == Some(1) {
                            calls[s] = Some(2);
                        }
                    }
                    out_opt = Some(SubOut {
                        fidxs: vec![out1.fidxs[0], rf.uber[best_row0].feature_index],
                        calls,
                    });
                    has_cgh = true;
                } else {
                    use_bestcomp = true;
                }
            } else {
                use_bestcomp = true;
            }
        } else {
            out_opt = Some(submake(rf, &mut_rows, sample_mask, lab_mask, pvcut2, minnum));
            has_cgh = false;
        }
    }

    if use_bestcomp {
        if cmpset.is_empty() {
            return None;
        }
        let best_i = *cmpset
            .iter()
            .min_by(|&&a, &&b| stx[a].0.pval.total_cmp(&stx[b].0.pval))
            .unwrap();
        let best_row0 = cur_rows[best_i];
        let calls: Vec<Option<u8>> = (0..rf.nsamp).map(|s| rf.cell_val(best_row0, s)).collect();
        out_opt = Some(SubOut {
            fidxs: vec![rf.uber[best_row0].feature_index],
            calls,
        });
        has_cgh = true;
    }

    let mut out = out_opt?;

    // Drop single-copy gains/losses if droplossgain && no mutation/comp included (Model9.R lines 1164-1168)
    let has_mut_or_comp = out
        .fidxs
        .iter()
        .any(|&fid| matches!(rf.uber[(fid - 1) as usize].nosub_index, 5..=14));
    if droplossgain && !has_mut_or_comp {
        out.fidxs
            .retain(|&fid| !matches!(rf.uber[(fid - 1) as usize].nosub_index, 3 | 4));
        for c in &mut out.calls {
            if *c == Some(2) {
                *c = Some(0);
            }
        }
    }

    Some((out.fidxs, out.calls, has_cgh))
}

/// Exact port of `submake` in `Model9.R`.
fn submake(
    rf: &ReferenceData,
    rows: &[usize],
    sample_mask: &BitSet574,
    lab_mask: &BitSet574,
    pvcut2: f64,
    minnum: f64,
) -> SubOut {
    if rows.len() == 2 {
        let mut ord_rows = [rows[0], rows[1]];
        if rf.uber[ord_rows[0]].nosub_index > rf.uber[ord_rows[1]].nosub_index {
            ord_rows.swap(0, 1);
        }
        let lab0_mask = sample_mask.and_not(lab_mask);
        let f0 = lab_fish_row(
            &rf.row_ones[ord_rows[0]],
            rf.row_na(ord_rows[0]),
            &lab0_mask,
            lab_mask,
        );
        let f1 = lab_fish_row(
            &rf.row_ones[ord_rows[1]],
            rf.row_na(ord_rows[1]),
            &lab0_mask,
            lab_mask,
        );
        let eff0 = f0.comboval().abs();
        let eff1 = f1.comboval().abs();
        let sum0 = rf.row_ones[ord_rows[0]].count_and(sample_mask);

        if eff0 > eff1 + 0.00001 && f0.pval < pvcut2 && (sum0 as f64) > minnum {
            let mut set_rem = BitSet574::empty();
            for s in 0..rf.nsamp {
                if sample_mask.get(s) && rf.cell_val(ord_rows[0], s) == Some(0) {
                    set_rem.set(s);
                }
            }
            let lab1_rem = lab_mask.and(&set_rem);
            let lab0_rem = set_rem.and_not(&lab1_rem);
            let fy = lab_fish_row(
                &rf.row_ones[ord_rows[1]],
                rf.row_na(ord_rows[1]),
                &lab0_rem,
                &lab1_rem,
            );
            let sum_rem = rf.row_ones[ord_rows[1]].count_and(&set_rem);
            if fy.pval < pvcut2 && (sum_rem as f64) > minnum {
                let mut calls = vec![None; rf.nsamp];
                for s in 0..rf.nsamp {
                    calls[s] = rf.cell_val(ord_rows[0], s);
                    if set_rem.get(s) && rf.cell_val(ord_rows[1], s) == Some(1) {
                        calls[s] = Some(2);
                    }
                }
                return SubOut {
                    fidxs: vec![
                        rf.uber[ord_rows[0]].feature_index,
                        rf.uber[ord_rows[1]].feature_index,
                    ],
                    calls,
                };
            }
        }
        // Cannot split: choose most statistically significant
        let best_r = if f0.pval <= f1.pval {
            ord_rows[0]
        } else {
            ord_rows[1]
        };
        let calls: Vec<Option<u8>> = (0..rf.nsamp).map(|s| rf.cell_val(best_r, s)).collect();
        SubOut {
            fidxs: vec![rf.uber[best_r].feature_index],
            calls,
        }
    } else {
        let r0 = rows[0];
        let calls: Vec<Option<u8>> = (0..rf.nsamp).map(|s| rf.cell_val(r0, s)).collect();
        SubOut {
            fidxs: vec![rf.uber[r0].feature_index],
            calls,
        }
    }
}

/// Exact port of `combsub` in `Model9.R`.
fn combsub(out1: SubOut, out2: SubOut, setx: &BitSet574, nsamp: usize) -> SubOut {
    let mut mat = out1.calls;
    let n = mat.iter().filter_map(|&v| v).max().unwrap_or(0);
    for s in 0..nsamp {
        if setx.get(s) {
            if let Some(v) = out2.calls[s] {
                if v > 0 {
                    mat[s] = Some(v + n);
                }
            }
        }
    }
    let mut fidxs = out1.fidxs;
    fidxs.extend(out2.fidxs);
    SubOut { fidxs, calls: mat }
}

