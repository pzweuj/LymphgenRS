use anyhow::{bail, Context, Result};
use clap::{Parser, Subcommand, ValueEnum};
use lymphgen_rs::flat_input::load_flat_cohort;
use lymphgen_rs::json_input::{predict_from_json_str, JsonPredictOptions, PanelMode};
use lymphgen_rs::model::{CghClass, LymphGenVersion};
use lymphgen_rs::predict::{run_predict9, CohortResult, PredictConfig};
use lymphgen_rs::reference::{ReferenceData, SUBTYPES};
use std::collections::BTreeSet;
use std::fs;
use std::io::{self, Read};
use std::path::PathBuf;

#[derive(Parser)]
#[command(
    name = "lymphgen-rs",
    version,
    about = "Rust implementation of the NCI LymphGen 2.0 DLBCL genetic subtype classifier"
)]
struct Cli {
    #[command(subcommand)]
    command: Commands,
}

#[derive(Copy, Clone, ValueEnum)]
enum VersionArg {
    #[value(name = "2.0", alias = "2")]
    V2,
    #[value(name = "1.0", alias = "1")]
    V1,
}

impl From<VersionArg> for LymphGenVersion {
    fn from(v: VersionArg) -> Self {
        match v {
            VersionArg::V2 => LymphGenVersion::V2,
            VersionArg::V1 => LymphGenVersion::V1,
        }
    }
}

#[derive(Copy, Clone, ValueEnum)]
enum PanelArg {
    /// Only non-null keys in the JSON are treated as tested genes (default)
    Json,
    /// Unlisted reference genes are treated as tested wild-type (0)
    Full,
}

impl From<PanelArg> for PanelMode {
    fn from(p: PanelArg) -> Self {
        match p {
            PanelArg::Json => PanelMode::Json,
            PanelArg::Full => PanelMode::Full,
        }
    }
}

#[derive(Copy, Clone, ValueEnum)]
enum CghClassArg {
    Auto,
    Full,
    None,
    HomdelAmp,
    HetlossGain,
}

#[derive(Copy, Clone, ValueEnum)]
enum FormatArg {
    Json,
    Tsv,
}

#[derive(Subcommand)]
enum Commands {
    /// Predict DLBCL genetic subtypes from JSON mutation/translocation/CNV input
    Predict {
        /// Path to input JSON file (use '-' to read from stdin)
        input: PathBuf,

        /// LymphGen algorithm version
        #[arg(long = "algo-version", value_enum, default_value_t = VersionArg::V2)]
        algo_version: VersionArg,

        /// How unlisted genes are treated: 'json' (only non-null keys tested) or 'full' (WES background)
        #[arg(long, value_enum, default_value_t = PanelArg::Json)]
        panel: PanelArg,

        /// Copy number platform sensitivity mode
        #[arg(long, value_enum, default_value_t = CghClassArg::Auto)]
        cgh_class: CghClassArg,

        /// Comma-separated subtypes to consider (default: BN2,EZB,MCD,N1,ST2,A53)
        #[arg(long, default_value = "BN2,EZB,MCD,N1,ST2,A53")]
        subtypes: String,

        /// Skip computing 574-sample reference performance comparison (faster)
        #[arg(long)]
        no_compare: bool,

        /// Output format
        #[arg(short, long, value_enum, default_value_t = FormatArg::Json)]
        format: FormatArg,

        /// Write output to file instead of stdout
        #[arg(short, long)]
        output: Option<PathBuf>,
    },

    /// Run using official NCI LymphGen flat-file inputs
    Flat {
        #[arg(long)]
        sample_annot: PathBuf,
        #[arg(long)]
        mut_flat: PathBuf,
        #[arg(long)]
        mut_genes: PathBuf,
        #[arg(long)]
        copy_flat: Option<PathBuf>,
        #[arg(long)]
        cgh_genes: Option<PathBuf>,
        #[arg(long)]
        arm_file: Option<PathBuf>,

        #[arg(long = "algo-version", value_enum, default_value_t = VersionArg::V2)]
        algo_version: VersionArg,

        #[arg(long, value_enum, default_value_t = CghClassArg::Full)]
        cgh_class: CghClassArg,

        #[arg(long, default_value_t = true)]
        has_trunc: bool,

        #[arg(long, default_value_t = true)]
        has_l265p: bool,

        #[arg(long, default_value = "BN2,EZB,MCD,N1,ST2,A53")]
        subtypes: String,

        #[arg(long)]
        no_compare: bool,

        #[arg(short, long, value_enum, default_value_t = FormatArg::Tsv)]
        format: FormatArg,

        #[arg(short, long)]
        output: Option<PathBuf>,
    },

    /// List key LymphGen reference genes, MYD88 loci, translocations, and chromosome arms
    ListGenes,
}

fn parse_subtypes(s: &str) -> Result<[bool; 6]> {
    let mut mask = [false; 6];
    for part in s.split(',') {
        let p = part.trim().to_ascii_uppercase();
        if p.is_empty() {
            continue;
        }
        let idx = match p.as_str() {
            "BN2" => 0,
            "EZB" => 1,
            "MCD" => 2,
            "N1" => 3,
            "ST2" | "SDT" => 4,
            "A53" => 5,
            _ => bail!("Unknown subtype '{}'. Expected one of BN2,EZB,MCD,N1,ST2,A53", p),
        };
        mask[idx] = true;
    }
    Ok(mask)
}

fn format_tsv(res: &CohortResult) -> String {
    let inc_idx: Vec<usize> = SUBTYPES
        .iter()
        .enumerate()
        .filter(|(_, st)| res.included_subtypes.iter().any(|s| s == *st))
        .map(|(i, _)| i)
        .collect();
    let show_myc = res
        .predictions
        .iter()
        .any(|p| p.myc_translocation != "Not Available");

    let mut out = String::new();
    let mut hdr = vec![
        "Sample.Name".to_string(),
        "Copy.Number".to_string(),
        "BCL2.Translocation".to_string(),
        "BCL6.Translocation".to_string(),
    ];
    if show_myc {
        hdr.push("MYC.Translocation".to_string());
    }
    hdr.push("Model.Used".to_string());
    for &i in &inc_idx {
        hdr.push(format!("Confidence.{}", SUBTYPES[i]));
    }
    for &i in &inc_idx {
        hdr.push(format!("{}.Feature.Count", SUBTYPES[i]));
    }
    hdr.push("Subtype.Prediction".to_string());
    out.push_str(&hdr.join("\t"));
    out.push('\n');

    for p in &res.predictions {
        let mut row = vec![
            p.sample_name.clone(),
            p.copy_number.clone(),
            p.bcl2_translocation.clone(),
            p.bcl6_translocation.clone(),
        ];
        if show_myc {
            row.push(p.myc_translocation.clone());
        }
        row.push(p.model_used.clone());
        for &i in &inc_idx {
            match p.confidence[i] {
                Some(v) => {
                    if (v - 0.0).abs() < 1e-9 {
                        row.push("0".into());
                    } else {
                        row.push(format!("{:.2}", v).trim_end_matches('0').trim_end_matches('.').to_string());
                    }
                }
                None => row.push(String::new()),
            }
        }
        for &i in &inc_idx {
            match p.feature_count[i] {
                Some(c) => row.push(c.to_string()),
                None => row.push(String::new()),
            }
        }
        row.push(p.subtype_prediction.clone());
        out.push_str(&row.join("\t"));
        out.push('\n');
    }
    out
}

fn write_output(content: &str, output: Option<&PathBuf>) -> Result<()> {
    if let Some(path) = output {
        fs::write(path, content).with_context(|| format!("Writing {}", path.display()))?;
    } else {
        print!("{}", content);
    }
    Ok(())
}

fn main() -> Result<()> {
    let cli = Cli::parse();
    let rf = ReferenceData::global();

    match cli.command {
        Commands::Predict {
            input,
            algo_version,
            panel,
            cgh_class,
            subtypes,
            no_compare,
            format,
            output,
        } => {
            let json_str = if input.to_string_lossy() == "-" {
                let mut buf = String::new();
                io::stdin().read_to_string(&mut buf)?;
                buf
            } else {
                fs::read_to_string(&input)
                    .with_context(|| format!("Reading {}", input.display()))?
            };

            let cgh_override = match cgh_class {
                CghClassArg::Auto => None,
                CghClassArg::Full => Some(CghClass::Full),
                CghClassArg::None => Some(CghClass::None),
                CghClassArg::HomdelAmp => Some(CghClass::HomdelAmpOnly),
                CghClassArg::HetlossGain => Some(CghClass::HetlossGainOnly),
            };

            let opts = JsonPredictOptions {
                version: algo_version.into(),
                panel_mode: panel.into(),
                cgh_class_override: cgh_override,
                test_subtypes: parse_subtypes(&subtypes)?,
                compute_compare: !no_compare,
            };

            let res = predict_from_json_str(rf, &json_str, &opts)?;
            let rendered = match format {
                FormatArg::Json => serde_json::to_string_pretty(&res)? + "\n",
                FormatArg::Tsv => format_tsv(&res),
            };
            write_output(&rendered, output.as_ref())?;
        }
        Commands::Flat {
            sample_annot,
            mut_flat,
            mut_genes,
            copy_flat,
            cgh_genes,
            arm_file,
            algo_version,
            cgh_class,
            has_trunc,
            has_l265p,
            subtypes,
            no_compare,
            format,
            output,
        } => {
            let cohort = load_flat_cohort(
                &sample_annot,
                &mut_flat,
                &mut_genes,
                copy_flat.as_deref(),
                cgh_genes.as_deref(),
                arm_file.as_deref(),
            )?;
            let cgh = match cgh_class {
                CghClassArg::Auto | CghClassArg::Full => CghClass::Full,
                CghClassArg::None => CghClass::None,
                CghClassArg::HomdelAmp => CghClass::HomdelAmpOnly,
                CghClassArg::HetlossGain => CghClass::HetlossGainOnly,
            };
            let cfg = PredictConfig {
                version: algo_version.into(),
                cgh_class: cgh,
                has_trunc,
                has_l265p,
                test_subtypes: parse_subtypes(&subtypes)?,
                compute_compare: !no_compare,
                archival_coord_quirks: false,
            };
            let res = run_predict9(rf, &cohort, &cfg);
            let rendered = match format {
                FormatArg::Json => serde_json::to_string_pretty(&res)? + "\n",
                FormatArg::Tsv => format_tsv(&res),
            };
            write_output(&rendered, output.as_ref())?;
        }
        Commands::ListGenes => {
            println!("Special keys:");
            println!("  BCL2          -> BCL2 translocation (FISH): 1 / 0 / null");
            println!("  BCL6          -> BCL6 translocation (FISH): 1 / 0 / null");
            println!("  MYC           -> MYC translocation (FISH): 1 / 0 / null (stratifies EZB -> EZB-MYC+ / EZB-MYC-)");
            println!("  MYD88_L265P   -> MYD88 L265P hotspot mutation (Entrez 1000000004)");
            println!("  MYD88_Other   -> MYD88 non-L265P mutation (Entrez 1000000005)");
            println!();
            println!("CNV key format (values 1 / 0 / null):");
            println!("  <GENE>_AMP, <GENE>_GAIN, <GENE>_HETLOSS, <GENE>_HOMDEL");
            println!("  <ARM>_AMP, <ARM>_GAIN, <ARM>_HETLOSS, <ARM>_HOMDEL (e.g. 17p_HETLOSS, 1q_GAIN, 3chrom_GAIN)");
            println!();
            let arms: BTreeSet<&str> = rf
                .uber
                .iter()
                .filter(|u| u.entrez_id < 0)
                .map(|u| rf.symbols[u.sym_id as usize].as_str())
                .collect();
            println!("Supported chromosome arms ({}):", arms.len());
            println!("  {}", arms.into_iter().collect::<Vec<_>>().join(", "));
            println!();
            println!("Total reference genes indexed: {}", rf.symbol_to_entrez.len());
        }
    }

    Ok(())
}
