use lymphgen_rs::json_input::{predict_from_json_str, JsonPredictOptions, PanelMode};
use lymphgen_rs::model::{CghClass, LymphGenVersion};
use lymphgen_rs::reference::ReferenceData;

#[test]
fn test_embedded_reference_loads() {
    let rf = ReferenceData::global();
    assert_eq!(rf.nsamp, 574);
    assert_eq!(rf.nfeat, 163_427);
    assert_eq!(rf.symbol_to_entrez.get("TP53"), Some(&7157));
    assert_eq!(rf.symbol_to_entrez.get("NOTCH1"), Some(&4851));
    assert_eq!(rf.symbol_to_entrez.get("EZH2"), Some(&2146));
    assert_eq!(rf.symbol_to_entrez.get("CD79B"), Some(&974));
    assert_eq!(rf.symbol_to_entrez.get("MYD88L265P"), Some(&1000000004));
    assert_eq!(rf.symbol_to_entrez.get("MYD88OTHER"), Some(&1000000005));
}

#[test]
fn test_json_single_sample_mcd_with_null_bcl2() {
    let rf = ReferenceData::global();
    let input = r#"{
        "MYD88_L265P": 1,
        "MYD88_Other": 0,
        "CD79B": 1,
        "PIM1": 1,
        "PRDM1": 1,
        "ETV6": 1,
        "TBL1XR1": 1,
        "BTG1": 1,
        "NOTCH1": 0,
        "NOTCH2": 0,
        "EZH2": 0,
        "CREBBP": 0,
        "SGK1": 0,
        "TET2": 0,
        "TP53": 0,
        "BCL2": null,
        "BCL6": 0
    }"#;

    let opts = JsonPredictOptions {
        version: LymphGenVersion::V2,
        panel_mode: PanelMode::Json,
        cgh_class_override: None,
        test_subtypes: [true; 6],
        compute_compare: false,
    };
    let res = predict_from_json_str(rf, input, &opts).unwrap();
    assert_eq!(res.predictions.len(), 1);
    let p = &res.predictions[0];
    assert_eq!(p.subtype_prediction, "MCD");
    assert_eq!(p.bcl2_translocation, "Not Available");
    assert_eq!(p.bcl6_translocation, "no");
    assert_eq!(p.copy_number, "Not Available");
    assert_eq!(p.model_used, "NoBCL2CGH");
    assert!(p.probability[2].unwrap() > 0.9);
}

#[test]
fn test_json_multi_sample_all_six_subtypes() {
    let rf = ReferenceData::global();
    let json_str = include_str!("../examples/multi_sample.json");
    let opts = JsonPredictOptions {
        version: LymphGenVersion::V2,
        panel_mode: PanelMode::Json,
        cgh_class_override: None,
        test_subtypes: [true; 6],
        compute_compare: false,
    };
    let res = predict_from_json_str(rf, json_str, &opts).unwrap();
    assert_eq!(res.predictions.len(), 6);

    let by_name = |name: &str| {
        res.predictions
            .iter()
            .find(|p| p.sample_name == name)
            .unwrap()
    };

    assert_eq!(by_name("MCD_case").subtype_prediction, "MCD");
    assert_eq!(by_name("EZB_case").subtype_prediction, "EZB");
    assert_eq!(by_name("BN2_case").subtype_prediction, "BN2");
    assert_eq!(by_name("N1_case").subtype_prediction, "N1");
    assert_eq!(by_name("ST2_case").subtype_prediction, "ST2");
    assert_eq!(by_name("A53_case").subtype_prediction, "A53");
}

#[test]
fn test_json_none_string_and_null_handling() {
    let rf = ReferenceData::global();
    let input = r#"{
        "MYD88_L265P": 0,
        "MYD88_Other": 0,
        "NOTCH1": 1,
        "BCL2": "none",
        "BCL6": null,
        "TP53": "NA"
    }"#;
    let opts = JsonPredictOptions {
        version: LymphGenVersion::V2,
        panel_mode: PanelMode::Json,
        cgh_class_override: Some(CghClass::None),
        test_subtypes: [true; 6],
        compute_compare: false,
    };
    let res = predict_from_json_str(rf, input, &opts).unwrap();
    let p = &res.predictions[0];
    assert_eq!(p.model_used, "NoFusCGH");
    assert_eq!(p.bcl2_translocation, "Not Available");
    assert_eq!(p.bcl6_translocation, "Not Available");
    assert_eq!(p.subtype_prediction, "N1");
}

#[test]
fn test_v2_vs_v1_complete_data_identical() {
    // On genuinely complete data (full WES + full CGH + fusions + TRUNC + L265P),
    // LymphGen 2.0 must be numerically identical to LymphGen 1.0.
    use lymphgen_rs::predict::{run_predict9, CohortInput, FlatEvent, PredictConfig, SampleAnnotation};
    use std::collections::HashSet;

    let rf = ReferenceData::global();
    let all_genes: HashSet<i32> = rf.uber.iter().map(|u| u.entrez_id).collect();
    let cohort = CohortInput {
        samples: vec![SampleAnnotation {
            sample_name: "Complete1".into(),
            has_cgh: true,
            bcl2_translocation: Some(false),
            bcl6_translocation: Some(false),
            myc_translocation: None,
        }],
        flat_events: vec![
            FlatEvent {
                sample_name: "Complete1".into(),
                entrez_id: 4615,
                event_type: "L265P".into(),
                location: None,
            },
            FlatEvent {
                sample_name: "Complete1".into(),
                entrez_id: 974,
                event_type: "TRUNC".into(),
                location: None,
            },
            FlatEvent {
                sample_name: "Complete1".into(),
                entrez_id: 5292,
                event_type: "MUTATION".into(),
                location: None,
            },
        ],
        arm_events: vec![],
        mut_genelist: all_genes.clone(),
        cgh_genelist: all_genes,
        has_arm_file: true,
    };

    let cfg_v1 = PredictConfig {
        version: LymphGenVersion::V1,
        cgh_class: CghClass::Full,
        has_trunc: true,
        has_l265p: true,
        test_subtypes: [true; 6],
        compute_compare: false,
        archival_coord_quirks: false,
    };
    let mut cfg_v2 = cfg_v1.clone();
    cfg_v2.version = LymphGenVersion::V2;

    let r1 = run_predict9(rf, &cohort, &cfg_v1);
    let r2 = run_predict9(rf, &cohort, &cfg_v2);
    assert_eq!(
        r1.predictions[0].subtype_prediction,
        r2.predictions[0].subtype_prediction
    );
    for j in 0..6 {
        let p1 = r1.predictions[0].probability[j].unwrap();
        let p2 = r2.predictions[0].probability[j].unwrap();
        assert!(
            (p1 - p2).abs() < 1e-12,
            "Mismatch on subtype {} between v1 ({}) and v2 ({})",
            j,
            p1,
            p2
        );
    }
}

#[test]
fn test_v2_improves_incomplete_data_recall() {
    // When copy-number and TRUNC info are missing (mutation-only JSON with full gene panel),
    // LymphGen 2.0 retains additional p<0.05 subfeatures from full-model p<0.001 genes (e.g. IRF4 in MCD).
    let rf = ReferenceData::global();
    let input = r#"{
        "MYD88_L265P": 1,
        "MYD88_Other": 0,
        "IRF4": 1,
        "BCL2": null,
        "BCL6": null
    }"#;
    let opts_v1 = JsonPredictOptions {
        version: LymphGenVersion::V1,
        panel_mode: PanelMode::Full,
        cgh_class_override: Some(CghClass::None),
        test_subtypes: [true; 6],
        compute_compare: false,
    };
    let mut opts_v2 = opts_v1.clone();
    opts_v2.version = LymphGenVersion::V2;

    let r1 = predict_from_json_str(rf, input, &opts_v1).unwrap();
    let r2 = predict_from_json_str(rf, input, &opts_v2).unwrap();
    // In v1 without CGH, IRF4 is dropped from MCD (only MYD88_L265P hits -> count=1).
    // In v2, IRF4 MUTATION (p=0.024 < 0.05) is retained -> count=2 and higher MCD probability!
    assert_eq!(r1.predictions[0].feature_count[2], Some(1));
    assert_eq!(r2.predictions[0].feature_count[2], Some(2));
    assert!(r2.predictions[0].probability[2].unwrap() > r1.predictions[0].probability[2].unwrap());

    // On a focused panel (PanelMode::Json), retaining IRF4 flips Other (count=1) -> MCD (count=2)!
    let mut opts_v1_panel = opts_v1;
    opts_v1_panel.panel_mode = PanelMode::Json;
    let mut opts_v2_panel = opts_v2;
    opts_v2_panel.panel_mode = PanelMode::Json;
    let rp1 = predict_from_json_str(rf, input, &opts_v1_panel).unwrap();
    let rp2 = predict_from_json_str(rf, input, &opts_v2_panel).unwrap();
    assert_eq!(rp1.predictions[0].feature_count[2], Some(1));
    assert_eq!(rp1.predictions[0].subtype_prediction, "Other");
    assert_eq!(rp2.predictions[0].feature_count[2], Some(2));
    assert_eq!(rp2.predictions[0].subtype_prediction, "MCD");
}

#[test]
fn test_ezb_myc_stratification() {
    let rf = ReferenceData::global();
    let input = r#"{
        "EZB_pos": {
            "MYD88_L265P": 0, "MYD88_Other": 0, "CD79B": 0,
            "EZH2": 1, "CREBBP": 1, "KMT2D": 1, "TNFRSF14": 1, "IRF8": 1,
            "NOTCH1": 0, "NOTCH2": 0, "SGK1": 0, "TET2": 0, "TP53": 0,
            "BCL2": 1, "BCL6": 0, "MYC": 1
        },
        "EZB_neg": {
            "MYD88_L265P": 0, "MYD88_Other": 0, "CD79B": 0,
            "EZH2": 1, "CREBBP": 1, "KMT2D": 1, "TNFRSF14": 1, "IRF8": 1,
            "NOTCH1": 0, "NOTCH2": 0, "SGK1": 0, "TET2": 0, "TP53": 0,
            "BCL2": 1, "BCL6": 0, "MYC": 0
        },
        "EZB_null": {
            "MYD88_L265P": 0, "MYD88_Other": 0, "CD79B": 0,
            "EZH2": 1, "CREBBP": 1, "KMT2D": 1, "TNFRSF14": 1, "IRF8": 1,
            "NOTCH1": 0, "NOTCH2": 0, "SGK1": 0, "TET2": 0, "TP53": 0,
            "BCL2": 1, "BCL6": 0, "MYC": null
        },
        "MCD_with_myc": {
            "MYD88_L265P": 1, "MYD88_Other": 0, "CD79B": 1, "PIM1": 1, "ETV6": 1, "PRDM1": 1,
            "NOTCH1": 0, "NOTCH2": 0, "EZH2": 0, "CREBBP": 0, "SGK1": 0, "TET2": 0, "TP53": 0,
            "BCL2": 0, "BCL6": 0, "MYC": 1
        },
        "Composite_EZB_ST2_myc_pos": {
            "MYD88_L265P": 0, "MYD88_Other": 0, "CD79B": 0, "NOTCH1": 0, "NOTCH2": 0, "TP53": 0,
            "EZH2": 1, "CREBBP": 1, "KMT2D": 1, "TNFRSF14": 1, "IRF8": 1,
            "SGK1": 1, "TET2": 1, "SOCS1": 1, "DUSP2": 1, "JUNB": 1, "ZFP36L1": 1, "P2RY8": 1,
            "BCL2": 1, "BCL6": 0, "MYC": 1
        }
    }"#;

    let opts = JsonPredictOptions {
        version: LymphGenVersion::V2,
        panel_mode: PanelMode::Json,
        cgh_class_override: None,
        test_subtypes: [true; 6],
        compute_compare: false,
    };
    let res = predict_from_json_str(rf, input, &opts).unwrap();
    let by_name = |n: &str| res.predictions.iter().find(|p| p.sample_name == n).unwrap();

    assert_eq!(by_name("EZB_pos").subtype_prediction, "EZB-MYC+");
    assert_eq!(by_name("EZB_pos").myc_translocation, "yes");

    assert_eq!(by_name("EZB_neg").subtype_prediction, "EZB-MYC-");
    assert_eq!(by_name("EZB_neg").myc_translocation, "no");

    assert_eq!(by_name("EZB_null").subtype_prediction, "EZB");
    assert_eq!(by_name("EZB_null").myc_translocation, "Not Available");

    // Non-EZB subtypes remain unchanged even if MYC is positive
    assert_eq!(by_name("MCD_with_myc").subtype_prediction, "MCD");
    assert_eq!(by_name("MCD_with_myc").myc_translocation, "yes");

    // Composite subtype replaces EZB component with EZB-MYC+
    assert_eq!(
        by_name("Composite_EZB_ST2_myc_pos").subtype_prediction,
        "EZB-MYC+/ST2"
    );
}
