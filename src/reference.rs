use anyhow::{bail, Context, Result};
use flate2::read::GzDecoder;
use std::collections::HashMap;
use std::io::Read;
use std::sync::OnceLock;

/// Compressed NCI LymphGen 574-sample reference dataset embedded at compile time.
static EMBEDDED_REF_GZ: &[u8] = include_bytes!("../data/lymphgen_ref.bin.gz");

pub const NUM_WORDS: usize = 9; // 9 * 64 = 576 >= 574 samples

pub const SUBTYPES: [&str; 6] = ["BN2", "EZB", "MCD", "N1", "ST2", "A53"];
pub const MODEL_NAMES: [&str; 8] = [
    "Full",
    "NOCGH",
    "NoBCL2Fus",
    "NoBCL2CGH",
    "NoBCL6Fus",
    "NoBCL6CGH",
    "NoFus",
    "NoFusCGH",
];

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct BitSet574 {
    pub words: [u64; NUM_WORDS],
}

impl BitSet574 {
    #[inline]
    pub const fn empty() -> Self {
        Self {
            words: [0u64; NUM_WORDS],
        }
    }

    #[inline]
    pub fn set(&mut self, idx: usize) {
        self.words[idx >> 6] |= 1u64 << (idx & 63);
    }

    #[inline]
    pub fn get(&self, idx: usize) -> bool {
        ((self.words[idx >> 6] >> (idx & 63)) & 1) != 0
    }

    #[inline]
    pub fn all_samples(nsamp: usize) -> Self {
        let mut bs = Self::empty();
        for i in 0..nsamp {
            bs.set(i);
        }
        bs
    }

    #[inline]
    pub fn count_ones(&self) -> u32 {
        let mut s = 0u32;
        for w in self.words {
            s += w.count_ones();
        }
        s
    }

    #[inline]
    pub fn and(&self, other: &Self) -> Self {
        let mut out = [0u64; NUM_WORDS];
        for i in 0..NUM_WORDS {
            out[i] = self.words[i] & other.words[i];
        }
        Self { words: out }
    }

    #[inline]
    pub fn and_not(&self, other: &Self) -> Self {
        let mut out = [0u64; NUM_WORDS];
        for i in 0..NUM_WORDS {
            out[i] = self.words[i] & !other.words[i];
        }
        Self { words: out }
    }

    #[inline]
    pub fn count_and(&self, other: &Self) -> u32 {
        let mut s = 0u32;
        for i in 0..NUM_WORDS {
            s += (self.words[i] & other.words[i]).count_ones();
        }
        s
    }

    #[inline]
    pub fn count_and_not(&self, other: &Self) -> u32 {
        let mut s = 0u32;
        for i in 0..NUM_WORDS {
            s += (self.words[i] & !other.words[i]).count_ones();
        }
        s
    }
}

#[derive(Debug, Clone)]
pub struct UberRow {
    /// 1-based Feature.Index (equals Vec index + 1)
    pub feature_index: u32,
    pub sym_id: u32,
    pub entrez_id: i32,
    pub ftype_id: u8,
    pub gene_order: i32,
    pub full_cat_index: u16,
    pub chrom: u8,
    pub gene_start: i32,
    pub gene_stop: i32,
    pub uses_cgh: bool,
    pub uses_wes: bool,
    /// 1-based feature index of the paired CGH feature (0 if NA)
    pub cgh_feat: u32,
    /// 1-based feature index of the paired Mutation feature (0 if NA)
    pub mut_feat: u32,
    pub nosub_index: u8,
}

#[derive(Debug)]
pub struct ReferenceData {
    pub nsamp: usize,
    pub nfeat: usize,
    pub has_cgh: Vec<bool>,
    /// 0=BN2, 1=EZB, 2=MCD, 3=N1, 4=ST2, 5=A53, 6=Other
    pub labels: Vec<u8>,
    /// Row-major nsamp x 6 original probabilities for performance comparison
    pub original_pred: Vec<[f64; 6]>,
    /// Type string (e.g. "MUTATION", "TRUNC", "AMP") -> list of Full.Cat.index values
    pub index_flat: HashMap<String, Vec<u16>>,
    pub symbols: Vec<String>,
    pub ftypes: Vec<String>,
    /// Uppercase Gene Symbol -> Entrez ID (for standard genes and special MYD88L265P/MYD88Other)
    pub symbol_to_entrez: HashMap<String, i32>,
    /// (entrez_id, full_cat_index) -> list of 1-based feature_indices
    pub entrez_cat_to_feat: HashMap<(i32, u16), Vec<u32>>,
    /// (arm_symbol_upper, full_cat_index) -> list of 1-based feature_indices
    pub arm_cat_to_feat: HashMap<(String, u16), Vec<u32>>,
    pub uber: Vec<UberRow>,
    /// Distinct NA masks (bit i = 1 iff sample i is NA)
    pub na_patterns: Vec<BitSet574>,
    /// Per-feature NA pattern id
    pub row_na_pat: Vec<u16>,
    /// Per-feature ones bitset (bit i = 1 iff sample i == 1; NA bits are 0)
    pub row_ones: Vec<BitSet574>,
    /// Cached all-samples mask
    pub all_mask: BitSet574,
}

impl ReferenceData {
    pub fn global() -> &'static ReferenceData {
        static INSTANCE: OnceLock<ReferenceData> = OnceLock::new();
        INSTANCE.get_or_init(|| {
            Self::from_embedded_gz().expect("Failed to load embedded LymphGen reference data")
        })
    }

    pub fn from_embedded_gz() -> Result<Self> {
        let mut decoder = GzDecoder::new(EMBEDDED_REF_GZ);
        let mut buf = Vec::with_capacity(11 * 1024 * 1024);
        decoder
            .read_to_end(&mut buf)
            .context("Failed to gunzip embedded reference data")?;
        Self::parse_binary(&buf)
    }

    fn parse_binary(buf: &[u8]) -> Result<Self> {
        let mut cur = 0usize;
        let read_bytes = |cur: &mut usize, n: usize| -> Result<&[u8]> {
            if *cur + n > buf.len() {
                bail!("Unexpected EOF in reference binary at offset {}", *cur);
            }
            let s = &buf[*cur..*cur + n];
            *cur += n;
            Ok(s)
        };
        let read_u8 = |cur: &mut usize| -> Result<u8> { Ok(read_bytes(cur, 1)?[0]) };
        let read_u16 = |cur: &mut usize| -> Result<u16> {
            Ok(u16::from_le_bytes(read_bytes(cur, 2)?.try_into().unwrap()))
        };
        let read_u32 = |cur: &mut usize| -> Result<u32> {
            Ok(u32::from_le_bytes(read_bytes(cur, 4)?.try_into().unwrap()))
        };
        let read_i32 = |cur: &mut usize| -> Result<i32> {
            Ok(i32::from_le_bytes(read_bytes(cur, 4)?.try_into().unwrap()))
        };
        let read_u64 = |cur: &mut usize| -> Result<u64> {
            Ok(u64::from_le_bytes(read_bytes(cur, 8)?.try_into().unwrap()))
        };
        let read_f64 = |cur: &mut usize| -> Result<f64> {
            Ok(f64::from_le_bytes(read_bytes(cur, 8)?.try_into().unwrap()))
        };

        let magic = read_bytes(&mut cur, 4)?;
        if magic != b"LGRF" {
            bail!("Invalid reference magic header");
        }
        let version = read_u32(&mut cur)?;
        if version != 1 {
            bail!("Unsupported reference binary version {}", version);
        }
        let nsamp = read_u32(&mut cur)? as usize;
        let nfeat = read_u32(&mut cur)? as usize;

        let has_cgh: Vec<bool> = read_bytes(&mut cur, nsamp)?
            .iter()
            .map(|&b| b != 0)
            .collect();
        let labels: Vec<u8> = read_bytes(&mut cur, nsamp)?.to_vec();

        let mut original_pred = Vec::with_capacity(nsamp);
        for _ in 0..nsamp {
            let mut arr = [0.0f64; 6];
            for v in &mut arr {
                *v = read_f64(&mut cur)?;
            }
            original_pred.push(arr);
        }

        let n_index = read_u32(&mut cur)? as usize;
        let mut index_flat: HashMap<String, Vec<u16>> = HashMap::new();
        for _ in 0..n_index {
            let cat_idx = read_u16(&mut cur)?;
            let tlen = read_u8(&mut cur)? as usize;
            let tstr = std::str::from_utf8(read_bytes(&mut cur, tlen)?)?.to_string();
            index_flat.entry(tstr).or_default().push(cat_idx);
        }

        let n_syms = read_u32(&mut cur)? as usize;
        let mut symbols = Vec::with_capacity(n_syms);
        for _ in 0..n_syms {
            let slen = read_u16(&mut cur)? as usize;
            let s = std::str::from_utf8(read_bytes(&mut cur, slen)?)?.to_string();
            symbols.push(s);
        }

        let n_ftypes = read_u32(&mut cur)? as usize;
        let mut ftypes = Vec::with_capacity(n_ftypes);
        for _ in 0..n_ftypes {
            let flen = read_u16(&mut cur)? as usize;
            let s = std::str::from_utf8(read_bytes(&mut cur, flen)?)?.to_string();
            ftypes.push(s);
        }

        let mut uber = Vec::with_capacity(nfeat);
        let mut symbol_to_entrez: HashMap<String, i32> = HashMap::with_capacity(n_syms);
        let mut entrez_cat_to_feat: HashMap<(i32, u16), Vec<u32>> = HashMap::with_capacity(nfeat);
        let mut arm_cat_to_feat: HashMap<(String, u16), Vec<u32>> = HashMap::new();

        for i in 0..nfeat {
            let sym_id = read_u32(&mut cur)?;
            let entrez_id = read_i32(&mut cur)?;
            let ftype_id = read_u8(&mut cur)?;
            let gene_order = read_i32(&mut cur)?;
            let full_cat_index = read_u16(&mut cur)?;
            let chrom = read_u8(&mut cur)?;
            let gene_start = read_i32(&mut cur)?;
            let gene_stop = read_i32(&mut cur)?;
            let uses_cgh = read_u8(&mut cur)? != 0;
            let uses_wes = read_u8(&mut cur)? != 0;
            let cgh_feat = read_u32(&mut cur)?;
            let mut_feat = read_u32(&mut cur)?;
            let nosub_index = read_u8(&mut cur)?;

            let feature_index = (i + 1) as u32;
            let sym = &symbols[sym_id as usize];
            if entrez_id > 0 && full_cat_index != 0 {
                symbol_to_entrez
                    .entry(sym.to_ascii_uppercase())
                    .or_insert(entrez_id);
            }
            if entrez_id > 0 {
                entrez_cat_to_feat
                    .entry((entrez_id, full_cat_index))
                    .or_default()
                    .push(feature_index);
            } else {
                arm_cat_to_feat
                    .entry((sym.to_ascii_uppercase(), full_cat_index))
                    .or_default()
                    .push(feature_index);
            }

            uber.push(UberRow {
                feature_index,
                sym_id,
                entrez_id,
                ftype_id,
                gene_order,
                full_cat_index,
                chrom,
                gene_start,
                gene_stop,
                uses_cgh,
                uses_wes,
                cgh_feat,
                mut_feat,
                nosub_index,
            });
        }

        let n_na_pat = read_u32(&mut cur)? as usize;
        let mut na_patterns = Vec::with_capacity(n_na_pat);
        for _ in 0..n_na_pat {
            let mut words = [0u64; NUM_WORDS];
            for w in &mut words {
                *w = read_u64(&mut cur)?;
            }
            na_patterns.push(BitSet574 { words });
        }

        let mut row_na_pat = Vec::with_capacity(nfeat);
        let mut row_ones = Vec::with_capacity(nfeat);
        for _ in 0..nfeat {
            let pat_id = read_u16(&mut cur)?;
            let n_ones = read_u16(&mut cur)? as usize;
            let mut bs = BitSet574::empty();
            for _ in 0..n_ones {
                let sidx = read_u16(&mut cur)? as usize;
                bs.set(sidx);
            }
            row_na_pat.push(pat_id);
            row_ones.push(bs);
        }

        let all_mask = BitSet574::all_samples(nsamp);

        Ok(Self {
            nsamp,
            nfeat,
            has_cgh,
            labels,
            original_pred,
            index_flat,
            symbols,
            ftypes,
            symbol_to_entrez,
            entrez_cat_to_feat,
            arm_cat_to_feat,
            uber,
            na_patterns,
            row_na_pat,
            row_ones,
            all_mask,
        })
    }

    #[inline]
    pub fn row_na(&self, row0: usize) -> &BitSet574 {
        &self.na_patterns[self.row_na_pat[row0] as usize]
    }

    #[inline]
    pub fn row_valid(&self, row0: usize) -> BitSet574 {
        self.all_mask.and_not(self.row_na(row0))
    }

    #[inline]
    pub fn cell_val(&self, row0: usize, samp: usize) -> Option<u8> {
        if self.row_na(row0).get(samp) {
            None
        } else if self.row_ones[row0].get(samp) {
            Some(1)
        } else {
            Some(0)
        }
    }

    #[inline]
    pub fn symbol(&self, row0: usize) -> &str {
        &self.symbols[self.uber[row0].sym_id as usize]
    }

    #[inline]
    pub fn ftype(&self, row0: usize) -> &str {
        &self.ftypes[self.uber[row0].ftype_id as usize]
    }
}
