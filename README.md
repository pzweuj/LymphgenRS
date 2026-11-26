# LymphgenRS

**English** | [简体中文](README.zh-CN.md)

A fast, self-contained Rust implementation of the **NCI LymphGen 2.0** probabilistic DLBCL genetic subtype classifier.

---

## Overview

LymphgenRS implements the **LymphGen 2.0** algorithm (Wright et al., *Cancer Cell* 2020) to classify Diffuse Large B-Cell Lymphoma (DLBCL) samples into genetic subtypes: **BN2**, **EZB** (with optional **`EZB-MYC+` / `EZB-MYC-`** stratification), **MCD**, **N1**, **ST2**, **A53**, composite subtypes (e.g., `MCD/A53`, `EZB-MYC+/ST2`), or `Other`.

### Key Features

- **Full LymphGen 2.0 Dynamic Modeling**: Dynamically refits hierarchical Naive Bayes models on the 574-sample NCI reference cohort (163,427 features) conditioned on each sample's available genomic data. Supports both `--algo-version 2.0` (default) and `--algo-version 1.0`, achieving **100% character-for-character parity** with the official NCI `Result.txt` on the reference example dataset.
- **Single-Binary Deployment**: The ~200 MB NCI training cohort is losslessly compressed into [`data/lymphgen_ref.bin.gz`](data/lymphgen_ref.bin.gz) (~3.4 MB) and embedded directly into the executable at compile time via `include_bytes!`. No external data files are required at runtime.
- **Bitset-Accelerated Speed**: Represents the 574-sample training matrix as 576-bit (`[u64; 9]`) bitsets with hardware `popcnt` instructions for exact 2×2 Fisher's exact tests and dynamic refitting, completing predictions in tens to hundreds of milliseconds.
- **Simple JSON Input & EZB-MYC Stratification**: Accepts single-sample or multi-sample JSON (`0` / `1` / `null` / `"none"`), supports separate `MYD88_L265P` and `MYD88_Other` keys, FISH translocations (`BCL2`, `BCL6`, `MYC`), focal and arm-level CNVs, and post-classification `EZB-MYC+` / `EZB-MYC-` stratification.

---

## JSON Input Specification

Each sample is represented as a JSON object mapping gene/feature keys to tri-state values:

| Value | Meaning |
| --- | --- |
| `1` (or `true`) | Mutated / alteration present (included in the tested feature set) |
| `0` (or `false`) | Wild-type / negative (included in the tested feature set) |
| `null` / `"none"` / `"NA"` | Missing / not tested (excluded from the tested feature set; `NA` for FISH translocations) |

### Key Naming Conventions

| Category | Key Examples | Description |
| --- | --- | --- |
| Somatic Mutations | `"TP53": 1`, `"CD79B": 1`, `"NOTCH1": 0` | Gene Symbol or NCBI Entrez ID |
| MYD88 Two Loci | `"MYD88_L265P": 1`, `"MYD88_Other": 0` | Also accepts `MYD88L265P` / `MYD88Other` |
| FISH Translocations | `"BCL2": 1`, `"BCL6": null`, `"MYC": 1` | `BCL2` / `BCL6` enter LymphGen directly; when prediction includes `EZB`, `"MYC": 1` → `EZB-MYC+`, `"MYC": 0` → `EZB-MYC-`, `null` → `EZB` |
| Focal Gene CNV | `"TP53_HETLOSS": 1`, `"CDKN2A_HOMDEL": 1`, `"REL_AMP": 0`, `"BCL2_GAIN": 0` | Suffixes: `_AMP`, `_GAIN`, `_HETLOSS` (`_LOSS`/`_DEL`), `_HOMDEL` |
| Arm-Level CNV | `"17p_HETLOSS": 1`, `"6q_HETLOSS": 1`, `"1q_GAIN": 1`, `"3chrom_GAIN": 1` | Arms `1p..22q`, `Xp..Yq`, `1chrom..24chrom` (shorthand `1q+` / `17p-` also accepted) |

> **Note on `EZB-MYC+` / `EZB-MYC-`**: In Wright et al. (2020), `EZB-MYC+` was originally defined using the RNA-based DHITsig expression signature. In DNA + FISH workflows, `MYC` translocation status is applied strictly as a post-classification stratification on `EZB` calls without altering the underlying 6-subtype Bayesian probabilities.

### Single-Sample Example ([`examples/single_sample.json`](examples/single_sample.json))

```json
{
  "MYD88_L265P": 1,
  "MYD88_Other": 0,
  "CD79B": 1,
  "PIM1": 1,
  "PRDM1": 1,
  "NOTCH1": 0,
  "EZH2": 0,
  "BCL2": null,
  "BCL6": 0,
  "MYC": null
}
```

### Multi-Sample Example ([`examples/multi_sample.json`](examples/multi_sample.json))

```json
{
  "Sample1": { "MYD88_L265P": 1, "MYD88_Other": 0, "CD79B": 1, "BCL2": 0, "BCL6": 0 },
  "Sample2": { "EZH2": 1, "CREBBP": 1, "KMT2D": 1, "BCL2": 1, "BCL6": 0, "MYC": 1 }
}
```

---

## Installation & Usage

### Build from Source

```bash
cargo build --release
```

Pre-built binaries for Linux (`x86_64`), Windows (`x86_64`), and macOS (`arm64` / `x86_64`) are published automatically on GitHub Releases when pushing a `vX.Y.Z` commit message or tag.

### CLI Usage

```bash
# Predict from JSON (default: LymphGen 2.0, JSON output)
./target/release/lymphgen-rs predict examples/single_sample.json

# Multi-sample prediction in TSV format, skipping 574-sample Compare benchmark
./target/release/lymphgen-rs predict examples/multi_sample.json --format tsv --no-compare

# Sparse positive-only JSON (treat unlisted reference genes as WES wild-type 0)
./target/release/lymphgen-rs predict positive_only.json --panel full

# Read JSON from stdin
cat examples/single_sample.json | ./target/release/lymphgen-rs predict -

# Official NCI 6-file flat format
./target/release/lymphgen-rs flat \
  --sample-annot Sample.annot.txt \
  --mut-flat "Mutation flat.txt" \
  --mut-genes mut.genelist.txt \
  --copy-flat "Copy flat.txt" \
  --cgh-genes CGH.genelist.txt \
  --arm-file Arm.file.txt

# Inspect supported special keys & chromosome arms
./target/release/lymphgen-rs list-genes
```

### Rust Library Usage

```rust
use lymphgen_rs::{predict_from_json_str, JsonPredictOptions, ReferenceData};

fn main() -> anyhow::Result<()> {
    let rf = ReferenceData::global();
    let json = r#"{"MYD88_L265P": 1, "MYD88_Other": 0, "CD79B": 1, "PIM1": 1, "BCL2": null, "BCL6": 0}"#;
    let result = predict_from_json_str(rf, json, &JsonPredictOptions::default())?;
    println!("Prediction: {}", result.predictions[0].subtype_prediction);
    Ok(())
}
```

---

## Rebuilding Reference Data

[`data/lymphgen_ref.bin.gz`](data/lymphgen_ref.bin.gz) is losslessly packed from the archival NCI `wrightge/LymphGen` reference dataset using [`tools/pack_reference.py`](tools/pack_reference.py):

```bash
python tools/pack_reference.py <path-to-Lymphgen-for-R> data/lymphgen_ref.bin.gz
```

---

## Automated Releases (GitHub Actions)

[`.github/workflows/release.yml`](.github/workflows/release.yml) automatically builds and publishes GitHub Releases when:
- Pushing a commit to `main` / `master` whose subject starts with `vX.Y.Z` (e.g., `git commit -m "v0.0.1"` or `git commit -m "v0.1.0: add MYC stratification"`), **or**
- Pushing a version tag matching `vX.Y.Z` (e.g., `git tag v0.0.1 && git push origin v0.0.1`).

Release artifacts include `x86_64-unknown-linux-gnu`, `x86_64-pc-windows-msvc`, `aarch64-apple-darwin`, `x86_64-apple-darwin` archives and `SHA256SUMS.txt`.

---

## Citation & License

- **Algorithm Reference**:
  Wright GW, Huang DW, Phelan JD, et al. *A Probabilistic Classification Tool for Genetic Subtypes of Diffuse Large B Cell Lymphoma with Therapeutic Implications.* **Cancer Cell**. 2020;37(4):551-568.e14.
- **License**:
  Licensed under the **BSD 3-Clause License** — see [`LICENSE`](LICENSE) for full terms. Redistributions in source or binary form must retain the copyright and attribution notice, and neither the name of the copyright holder nor the names of contributors may be used to endorse or promote derived products without specific prior written permission.
