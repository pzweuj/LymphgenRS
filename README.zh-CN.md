# LymphgenRS

[English](README.md) | **简体中文**

基于 Rust 实现的高性能、单文件可执行的 **NCI LymphGen 2.0** 弥漫大 B 细胞淋巴瘤（DLBCL）分子遗传亚型概率分类器。

---

## 项目简介

LymphgenRS 完整实现了 Wright et al.（*Cancer Cell* 2020）提出的 **LymphGen 2.0** 算法，可将 DLBCL 样本分类为以下分子遗传亚型：**BN2**、**EZB**（支持 **`EZB-MYC+` / `EZB-MYC-`** 二次分层）、**MCD**、**N1**、**ST2**、**A53**、复合亚型（如 `MCD/A53`、`EZB-MYC+/ST2`）以及 `Other`。

### 核心特性

- **完整 LymphGen 2.0 动态建模**：基于 574 例 NCI 官方参考队列（163,427 个特征），根据每个样本实际可用的基因组数据动态重训练朴素贝叶斯层级模型。默认使用 `--algo-version 2.0`（同时兼容 `--algo-version 1.0`），在 NCI 官方示例数据集上与官方 `Result.txt` **100% 逐字符一致**。
- **单文件零外部依赖**：将原始约 200 MB 的官方训练矩阵无损压缩为 [`data/lymphgen_ref.bin.gz`](data/lymphgen_ref.bin.gz)（约 3.4 MB），在编译期通过 `include_bytes!` 嵌入二进制，运行时开箱即用、无需额外数据文件。
- **位图硬件加速**：使用 576-bit (`[u64; 9]`) 位图和硬件 `popcnt` 指令加速 2×2 Fisher 精确检验与动态建模，单次预测耗时仅数十～百毫秒级。
- **简洁 JSON 输入与 EZB-MYC 分层**：支持单样本与多样本 JSON（`0` / `1` / `null` / `"none"`），支持 `MYD88_L265P` 和 `MYD88_Other` 双位点独立 key、`BCL2`/`BCL6`/`MYC` FISH 易位、局灶基因与染色体臂 CNV，以及 `EZB` 亚型的 `EZB-MYC+` / `EZB-MYC-` 后处理分层。

---

## JSON 输入规范

每个样本为一个 JSON 对象，键为基因/特征名，值为三态编码：

| 取值 | 含义 |
| --- | --- |
| `1`（或 `true`） | 存在突变 / 易位 / CNV 改变（纳入已检测特征集合） |
| `0`（或 `false`） | 野生型 / 阴性（纳入已检测特征集合） |
| `null` / `"none"` / `"NA"` | 无信息 / 未检测（排除出检测集合；易位按 `NA` 动态切换子模型） |

### 键名约定

| 类别 | Key 示例 | 说明 |
| --- | --- | --- |
| 普通基因突变 | `"TP53": 1`, `"CD79B": 1`, `"NOTCH1": 0` | Gene Symbol 或 NCBI Entrez ID |
| MYD88 双位点 | `"MYD88_L265P": 1`, `"MYD88_Other": 0` | 也兼容 `MYD88L265P` / `MYD88Other` |
| FISH 易位 | `"BCL2": 1`, `"BCL6": null`, `"MYC": 1` | `BCL2`/`BCL6` 直接进入 LymphGen 模型；当预测结果含 `EZB` 时，`"MYC": 1` → `EZB-MYC+`，`"MYC": 0` → `EZB-MYC-`，`null` 保持 `EZB` |
| 局灶基因 CNV | `"TP53_HETLOSS": 1`, `"CDKN2A_HOMDEL": 1`, `"REL_AMP": 0`, `"BCL2_GAIN": 0` | 后缀支持 `_AMP`、`_GAIN`、`_HETLOSS`（`_LOSS`/`_DEL`）、`_HOMDEL` |
| 染色体臂 CNV | `"17p_HETLOSS": 1`, `"6q_HETLOSS": 1`, `"1q_GAIN": 1`, `"3chrom_GAIN": 1` | 支持 `1p..22q`、`Xp..Yq`、`1chrom..24chrom`（也支持 `1q+` / `17p-` 简写） |

> **关于 `EZB-MYC+` / `EZB-MYC-` 说明**：在 Wright et al.（2020）原文中，`EZB-MYC+` 最初基于转录组 DHITsig 表达谱特征定义；在纯 DNA + FISH 临床场景下，本工具将 `MYC` 易位状态作为 `EZB` 分型完成后的二次分层标注，不改变核心 6 亚型的贝叶斯后验概率。

### 单样本 JSON 示例（[`examples/single_sample.json`](examples/single_sample.json)）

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

### 多样本 JSON 示例（[`examples/multi_sample.json`](examples/multi_sample.json)）

```json
{
  "Sample1": { "MYD88_L265P": 1, "MYD88_Other": 0, "CD79B": 1, "BCL2": 0, "BCL6": 0 },
  "Sample2": { "EZH2": 1, "CREBBP": 1, "KMT2D": 1, "BCL2": 1, "BCL6": 0, "MYC": 1 }
}
```

---

## 编译与使用

### 从源码编译

```bash
cargo build --release
```

推送符合 `vX.Y.Z` 格式（如 `v0.0.1`）的 commit 或 tag 后，GitHub Actions 也会自动编译 Linux（`x86_64`）、Windows（`x86_64`）与 macOS（`arm64` / `x86_64`）预编译包并推送至 GitHub Releases。

### 命令行用法

```bash
# JSON 模式预测（默认 LymphGen 2.0，输出 JSON）
./target/release/lymphgen-rs predict examples/single_sample.json

# 多样本预测，输出 TSV（跳过 574 例参考集对比评估以获得最快速度）
./target/release/lymphgen-rs predict examples/multi_sample.json --format tsv --no-compare

# 若 JSON 仅列出阳性突变（稀疏输入），使用 --panel full 将未列出基因视为全外显子野生型 0
./target/release/lymphgen-rs predict positive_only.json --panel full

# 从标准输入读取 JSON
cat examples/single_sample.json | ./target/release/lymphgen-rs predict -

# 兼容 NCI 官方 6 文件 Flat 格式
./target/release/lymphgen-rs flat \
  --sample-annot Sample.annot.txt \
  --mut-flat "Mutation flat.txt" \
  --mut-genes mut.genelist.txt \
  --copy-flat "Copy flat.txt" \
  --cgh-genes CGH.genelist.txt \
  --arm-file Arm.file.txt

# 查看支持的特殊 key 与染色体臂列表
./target/release/lymphgen-rs list-genes
```

### 作为 Rust 库调用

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

## 重新打包参考数据

[`data/lymphgen_ref.bin.gz`](data/lymphgen_ref.bin.gz) 由 [`tools/pack_reference.py`](tools/pack_reference.py) 从官方 NCI `wrightge/LymphGen` 存档数据无损生成：

```bash
python tools/pack_reference.py <path-to-Lymphgen-for-R> data/lymphgen_ref.bin.gz
```

---

## GitHub Actions 自动发布

[`.github/workflows/release.yml`](.github/workflows/release.yml) 支持以下任一方式触发多平台自动构建与 Release 发布：
- 向 `main` / `master` 推送标题以 `vX.Y.Z` 开头的 commit（例如 `git commit -m "v0.0.1"` 或 `git commit -m "v0.1.0: 新增 MYC 分层"`）；或
- 推送 `vX.Y.Z` 格式的 tag（例如 `git tag v0.0.1 && git push origin v0.0.1`）。

自动产出的安装包覆盖 `x86_64-unknown-linux-gnu`、`x86_64-pc-windows-msvc`、`aarch64-apple-darwin`、`x86_64-apple-darwin` 及 `SHA256SUMS.txt`。

---

## 文献引用与开源许可

- **算法文献**：
  Wright GW, Huang DW, Phelan JD, et al. *A Probabilistic Classification Tool for Genetic Subtypes of Diffuse Large B Cell Lymphoma with Therapeutic Implications.* **Cancer Cell**. 2020;37(4):551-568.e14.
- **开源许可**：
  本项目采用 **BSD 3-Clause License**（三条款 BSD 许可，详见 [`LICENSE`](LICENSE)）。源码及二进制再分发均必须保留原始版权与署名声明，且未经事先书面许可，不得使用版权持有人或贡献者名义为衍生产品进行推广或背书。
