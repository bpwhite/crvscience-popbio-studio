// Copyright (C) 2026 CRV Science Network (https://crvscience.com)
//
// This program is free software: you can redistribute it and/or modify
// it under the terms of the GNU General Public License as published by
// the Free Software Foundation, either version 3 of the License, or
// (at your option) any later version.
//
// This program is distributed in the hope that it will be useful,
// but WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
// GNU General Public License for more details.
//
// You should have received a copy of the GNU General Public License
// along with this program.  If not, see <https://gnu.org>.

use std::collections::BTreeMap;

use serde::{Deserialize, Serialize};

/// Single aligned DNA sequence record with optional population/deme assignment.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct AlignedSequence {
    pub id: String,
    pub population: String,
    pub sequence: String,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum GapHandling {
    CompleteDeletion,
    PairwiseDeletion,
}

impl GapHandling {
    pub fn label(&self) -> &'static str {
        match self {
            Self::CompleteDeletion => "Complete Deletion (exclude any column with '-' or 'N')",
            Self::PairwiseDeletion => "Pairwise Deletion (compare shared ACGT sites per pair)",
        }
    }
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct PolymorphicSite {
    pub alignment_col_1based: usize,
    pub alleles: Vec<(char, usize)>,
    pub minor_allele_freq: f64,
    pub is_singleton: bool,
    pub is_parsimony_informative: bool,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct PairwisePopDivergence {
    pub pop_a: String,
    pub pop_b: String,
    pub pi_within_a: f64,
    pub pi_within_b: f64,
    pub d_xy: f64,
    pub d_a: f64,
    pub hudson_fst: f64,
    pub effective_nm: f64,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct LdPairStat {
    pub site_a_1based: usize,
    pub site_b_1based: usize,
    pub distance_bp: usize,
    pub r_squared: f64,
    pub d_prime_abs: f64,
}

/// Comprehensive population genetics summary computed from an empirical sequence alignment.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct PopGenSummary {
    pub dataset_name: String,
    pub num_sequences: usize,
    pub alignment_length: usize,
    pub effective_sites: usize,
    pub segregating_sites_s: usize,
    pub parsimony_informative_sites: usize,
    pub singleton_sites_eta1: usize,
    pub total_mutations_eta: usize,
    pub num_haplotypes_k: usize,
    pub haplotype_diversity_hd: f64,
    pub mean_pairwise_diffs_k: f64,
    pub nucleotide_diversity_pi: f64,
    pub watterson_theta_per_locus: f64,
    pub watterson_theta_per_site: f64,
    pub tajimas_d: Option<f64>,
    pub tajimas_d_pval_normal: Option<f64>,
    pub tajimas_d_pval_beta: Option<f64>,
    pub fu_li_d_star: Option<f64>,
    pub fu_li_f_star: Option<f64>,
    #[serde(default)]
    pub fus_fs: Option<f64>,
    #[serde(default)]
    pub amova_phi_st: Option<f64>,
    #[serde(default)]
    pub amova_pct_among: Option<f64>,
    #[serde(default)]
    pub amova_pct_within: Option<f64>,
    pub mismatch_histogram: Vec<(usize, usize)>,
    pub harpending_raggedness: f64,
    #[serde(default)]
    pub ramos_onsins_r2: Option<f64>,
    #[serde(default)]
    pub folded_sfs: Vec<(usize, usize)>,
    pub gc_content_pct: f64,
    pub polymorphic_sites: Vec<PolymorphicSite>,
    pub pop_divergences: Vec<PairwisePopDivergence>,
    pub ld_pairs: Vec<LdPairStat>,
    #[serde(default)]
    pub ld_recombination_digest: LdRecombinationDigest,
}

/// Linkage Disequilibrium & Four-Gamete Recombination Summary Digest
/// (Kelly's `Z_nS` (1997), mean `|D'|`, Hudson & Kaplan (1985) minimum recombination events `R_m`,
/// Wall's `B` & `Q` (1999) congruence statistics, and OLS `r^2` distance-decay slope).
#[derive(Debug, Clone, Default, Serialize, Deserialize)]
pub struct LdRecombinationDigest {
    pub dataset_name: String,
    pub num_sequences: usize,
    pub biallelic_informative_sites: usize,
    pub ld_pair_count: usize,
    pub kelly_zns: Option<f64>,
    pub mean_d_prime_abs: Option<f64>,
    pub max_r_squared: Option<f64>,
    pub hudson_kaplan_rm: usize,
    pub incompatible_four_gamete_pairs: usize,
    pub four_gamete_fraction: f64,
    pub walls_b: Option<f64>,
    pub walls_q: Option<f64>,
    pub r2_decay_slope_per_bp: Option<f64>,
}

/// Reproducible multi-metric population genetics & neutrality summary digest
/// (`Watterson's theta`, `Tajima's D`, `Fu & Li D*/F*`, `Fu's Fs`, `Ramos-Onsins & Rozas R_2`, `AMOVA Phi_ST`, and `Harpending r`).
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct PopGenSummaryDigest {
    pub dataset_name: String,
    pub num_sequences: usize,
    pub alignment_length: usize,
    pub effective_sites: usize,
    pub segregating_sites_s: usize,
    pub total_mutations_eta: usize,
    pub singleton_sites_eta1: usize,
    pub num_haplotypes_k: usize,
    pub haplotype_diversity_hd: f64,
    pub nucleotide_diversity_pi: f64,
    pub watterson_theta_per_locus: f64,
    pub watterson_theta_per_site: f64,
    pub tajimas_d: Option<f64>,
    pub tajimas_d_pval_normal: Option<f64>,
    pub tajimas_d_pval_beta: Option<f64>,
    pub fu_li_d_star: Option<f64>,
    pub fu_li_f_star: Option<f64>,
    #[serde(default)]
    pub fus_fs: Option<f64>,
    #[serde(default)]
    pub ramos_onsins_r2: Option<f64>,
    #[serde(default)]
    pub amova_phi_st: Option<f64>,
    #[serde(default)]
    pub amova_pct_among: Option<f64>,
    #[serde(default)]
    pub amova_pct_within: Option<f64>,
    pub harpending_raggedness: f64,
    pub mean_hudson_fst: Option<f64>,
    pub gc_content_pct: f64,
    pub neutrality_classification: String,
}

fn csv_escape_popgen(raw: &str) -> String {
    if raw.contains(',') || raw.contains('"') || raw.contains('\n') || raw.contains('\r') {
        format!("\"{}\"", raw.replace('"', "\"\""))
    } else {
        raw.to_string()
    }
}

fn fmt_opt_f64_csv_pg(v: Option<f64>, decimals: usize) -> String {
    match v {
        Some(x) if x.is_finite() => format!("{x:.decimals$}"),
        _ => String::new(),
    }
}

impl PopGenSummary {
    /// Serialize this alignment's LD & recombination digest to pretty JSON.
    pub fn to_ld_digest_json(&self) -> Result<String, String> {
        serde_json::to_string_pretty(&self.ld_recombination_digest)
            .map_err(|e| format!("Failed to serialize LD recombination digest JSON: {e}"))
    }

    /// Serialize this alignment's LD & recombination digest to a single-row CSV with header.
    pub fn to_ld_digest_csv(&self) -> String {
        export_ld_digests_csv(std::slice::from_ref(&self.ld_recombination_digest))
    }

    /// Build a compact reproducible multi-metric `PopGenSummaryDigest`.
    pub fn to_digest(&self) -> PopGenSummaryDigest {
        let mean_hudson_fst = if self.pop_divergences.is_empty() {
            None
        } else {
            let sum: f64 = self.pop_divergences.iter().map(|d| d.hudson_fst).sum();
            Some(sum / (self.pop_divergences.len() as f64))
        };
        let neutrality_classification = match (self.tajimas_d, self.fu_li_d_star, self.fus_fs) {
            (Some(td), _, _) if td <= -1.5 => "Negative Tajima's D (Expansion / Purifying Sweep)".to_string(),
            (Some(td), _, _) if td >= 1.5 => "Positive Tajima's D (Balancing / Bottleneck / Structure)".to_string(),
            (_, _, Some(fs)) if fs <= -3.0 => "Negative Fu's Fs (Demographic Expansion / Excess Haplotypes)".to_string(),
            (Some(_), Some(fl), _) if fl <= -1.5 => "Excess Singletons (Fu & Li D* < -1.5)".to_string(),
            (Some(_), _, _) => "Near-Neutral Equilibrium".to_string(),
            (None, _, _) => "Insufficient Polymorphism / Sample Size".to_string(),
        };
        PopGenSummaryDigest {
            dataset_name: self.dataset_name.clone(),
            num_sequences: self.num_sequences,
            alignment_length: self.alignment_length,
            effective_sites: self.effective_sites,
            segregating_sites_s: self.segregating_sites_s,
            total_mutations_eta: self.total_mutations_eta,
            singleton_sites_eta1: self.singleton_sites_eta1,
            num_haplotypes_k: self.num_haplotypes_k,
            haplotype_diversity_hd: self.haplotype_diversity_hd,
            nucleotide_diversity_pi: self.nucleotide_diversity_pi,
            watterson_theta_per_locus: self.watterson_theta_per_locus,
            watterson_theta_per_site: self.watterson_theta_per_site,
            tajimas_d: self.tajimas_d,
            tajimas_d_pval_normal: self.tajimas_d_pval_normal,
            tajimas_d_pval_beta: self.tajimas_d_pval_beta,
            fu_li_d_star: self.fu_li_d_star,
            fu_li_f_star: self.fu_li_f_star,
            fus_fs: self.fus_fs,
            ramos_onsins_r2: self.ramos_onsins_r2,
            amova_phi_st: self.amova_phi_st,
            amova_pct_among: self.amova_pct_among,
            amova_pct_within: self.amova_pct_within,
            harpending_raggedness: self.harpending_raggedness,
            mean_hudson_fst,
            gc_content_pct: self.gc_content_pct,
            neutrality_classification,
        }
    }

    /// Export this summary's PopGen digest as deterministic pretty RFC 8259 JSON.
    pub fn to_digest_json(&self) -> Result<String, String> {
        serde_json::to_string_pretty(&self.to_digest())
            .map_err(|e| format!("Failed to serialize PopGen digest JSON: {e}"))
    }

    /// Export this summary's PopGen digest as an RFC 4180 CSV table.
    pub fn to_digest_csv(&self) -> String {
        export_popgen_digests_csv(&[self.to_digest()])
    }
}

/// Export one or more `PopGenSummaryDigest` rows to RFC 4180 CSV.
pub fn export_popgen_digests_csv(digests: &[PopGenSummaryDigest]) -> String {
    let mut out = String::from(
        "dataset_name,num_sequences,alignment_length,effective_sites,segregating_sites_s,total_mutations_eta,singleton_sites_eta1,num_haplotypes_k,haplotype_diversity_hd,nucleotide_diversity_pi,watterson_theta_per_locus,watterson_theta_per_site,tajimas_d,tajimas_d_pval_normal,tajimas_d_pval_beta,fu_li_d_star,fu_li_f_star,fus_fs,ramos_onsins_r2,amova_phi_st,amova_pct_among,amova_pct_within,harpending_raggedness,mean_hudson_fst,gc_content_pct,neutrality_classification\n",
    );
    for d in digests {
        out.push_str(&format!(
            "{},{},{},{},{},{},{},{},{:.6},{:.6},{:.6},{:.6},{},{},{},{},{},{},{},{},{},{},{:.6},{},{:.2},{}\n",
            csv_escape_popgen(&d.dataset_name),
            d.num_sequences,
            d.alignment_length,
            d.effective_sites,
            d.segregating_sites_s,
            d.total_mutations_eta,
            d.singleton_sites_eta1,
            d.num_haplotypes_k,
            d.haplotype_diversity_hd,
            d.nucleotide_diversity_pi,
            d.watterson_theta_per_locus,
            d.watterson_theta_per_site,
            fmt_opt_f64_csv_pg(d.tajimas_d, 6),
            fmt_opt_f64_csv_pg(d.tajimas_d_pval_normal, 6),
            fmt_opt_f64_csv_pg(d.tajimas_d_pval_beta, 6),
            fmt_opt_f64_csv_pg(d.fu_li_d_star, 6),
            fmt_opt_f64_csv_pg(d.fu_li_f_star, 6),
            fmt_opt_f64_csv_pg(d.fus_fs, 6),
            fmt_opt_f64_csv_pg(d.ramos_onsins_r2, 6),
            fmt_opt_f64_csv_pg(d.amova_phi_st, 6),
            fmt_opt_f64_csv_pg(d.amova_pct_among, 3),
            fmt_opt_f64_csv_pg(d.amova_pct_within, 3),
            d.harpending_raggedness,
            fmt_opt_f64_csv_pg(d.mean_hudson_fst, 6),
            d.gc_content_pct,
            csv_escape_popgen(&d.neutrality_classification),
        ));
    }
    out
}

/// Export one or more `LdRecombinationDigest` rows to RFC 4180 CSV.
pub fn export_ld_digests_csv(digests: &[LdRecombinationDigest]) -> String {
    let mut out = String::from(
        "dataset_name,num_sequences,biallelic_informative_sites,ld_pair_count,kelly_zns,mean_d_prime_abs,max_r_squared,hudson_kaplan_rm,incompatible_four_gamete_pairs,four_gamete_fraction,walls_b,walls_q,r2_decay_slope_per_bp\n",
    );
    for d in digests {
        out.push_str(&format!(
            "{},{},{},{},{},{},{},{},{},{:.6},{},{},{}\n",
            csv_escape_popgen(&d.dataset_name),
            d.num_sequences,
            d.biallelic_informative_sites,
            d.ld_pair_count,
            fmt_opt_f64_csv_pg(d.kelly_zns, 6),
            fmt_opt_f64_csv_pg(d.mean_d_prime_abs, 6),
            fmt_opt_f64_csv_pg(d.max_r_squared, 6),
            d.hudson_kaplan_rm,
            d.incompatible_four_gamete_pairs,
            d.four_gamete_fraction,
            fmt_opt_f64_csv_pg(d.walls_b, 6),
            fmt_opt_f64_csv_pg(d.walls_q, 6),
            fmt_opt_f64_csv_pg(d.r2_decay_slope_per_bp, 8),
        ));
    }
    out
}

/// Export one or more `LdRecombinationDigest` rows to pretty RFC 8259 JSON.
pub fn export_ld_digests_json(digests: &[LdRecombinationDigest]) -> Result<String, String> {
    serde_json::to_string_pretty(digests)
        .map_err(|e| format!("Failed to serialize LD recombination digest array JSON: {e}"))
}

/// Compute comparative `LdRecombinationDigest` rows across all 4 built-in benchmark alignments.
pub fn compute_builtin_ld_digests(
    gap_handling: GapHandling,
) -> Result<Vec<LdRecombinationDigest>, String> {
    let mut out = Vec::new();
    for (title, raw) in builtin_alignment_presets() {
        let seqs = parse_sequence_alignment(raw)?;
        let summary = analyze_alignment(title, &seqs, gap_handling)?;
        out.push(summary.ld_recombination_digest);
    }
    Ok(out)
}

/// Compute Kelly's `Z_nS`, Hudson & Kaplan (1985) minimum recombination events `R_m`,
/// Wall's `B` & `Q` (1999) congruence statistics, and OLS `r^2` distance-decay slope.
fn compute_ld_recombination_digest(
    dataset_name: &str,
    bytes: &[&[u8]],
    polymorphic_sites: &[PolymorphicSite],
    ld_pairs: &[LdPairStat],
) -> LdRecombinationDigest {
    let biallelic_sites: Vec<&PolymorphicSite> = polymorphic_sites
        .iter()
        .filter(|p| p.alleles.len() == 2 && p.is_parsimony_informative)
        .take(64)
        .collect();
    let s_bi = biallelic_sites.len();
    let ld_pair_count = ld_pairs.len();

    let (kelly_zns, mean_d_prime_abs, max_r_squared, r2_decay_slope_per_bp) =
        if ld_pair_count > 0 {
            let pf = ld_pair_count as f64;
            let sum_r2: f64 = ld_pairs.iter().map(|p| p.r_squared).sum();
            let sum_dp: f64 = ld_pairs.iter().map(|p| p.d_prime_abs).sum();
            let max_r2 = ld_pairs
                .iter()
                .map(|p| p.r_squared)
                .fold(0.0_f64, f64::max);
            let mean_x = ld_pairs.iter().map(|p| p.distance_bp as f64).sum::<f64>() / pf;
            let mean_y = sum_r2 / pf;
            let mut cov = 0.0;
            let mut var_x = 0.0;
            for p in ld_pairs {
                let dx = (p.distance_bp as f64) - mean_x;
                cov += dx * (p.r_squared - mean_y);
                var_x += dx * dx;
            }
            let slope = if var_x > 1e-12 {
                Some(cov / var_x)
            } else {
                None
            };
            (Some(mean_y), Some(sum_dp / pf), Some(max_r2), slope)
        } else {
            (None, None, None, None)
        };

    // Hudson & Kaplan (1985) four-gamete test across all biallelic parsimony-informative pairs.
    let mut incompatible_intervals: Vec<(usize, usize)> = Vec::new();
    let total_bi_pairs = if s_bi >= 2 { s_bi * (s_bi - 1) / 2 } else { 0 };
    for i in 0..s_bi {
        let ca = biallelic_sites[i].alignment_col_1based - 1;
        let maj_a = biallelic_sites[i].alleles[0].0 as u8;
        for j in (i + 1)..s_bi {
            let cb = biallelic_sites[j].alignment_col_1based - 1;
            let maj_b = biallelic_sites[j].alleles[0].0 as u8;
            let mut gamete_mask = 0u8;
            for row in bytes {
                if is_valid_base(row[ca]) && is_valid_base(row[cb]) {
                    let bit_a = u8::from(row[ca] != maj_a);
                    let bit_b = u8::from(row[cb] != maj_b);
                    gamete_mask |= 1u8 << ((bit_a << 1) | bit_b);
                    if gamete_mask == 0b1111 {
                        break;
                    }
                }
            }
            if gamete_mask == 0b1111 {
                incompatible_intervals.push((i, j));
            }
        }
    }
    let incompatible_four_gamete_pairs = incompatible_intervals.len();
    let four_gamete_fraction = if total_bi_pairs > 0 {
        (incompatible_four_gamete_pairs as f64) / (total_bi_pairs as f64)
    } else {
        0.0
    };
    // Exact minimum number of recombination intervals R_m via greedy right-endpoint scheduling
    incompatible_intervals.sort_by(|a, b| a.1.cmp(&b.1).then_with(|| a.0.cmp(&b.0)));
    let mut hudson_kaplan_rm = 0usize;
    let mut last_right: Option<usize> = None;
    for &(left, right) in &incompatible_intervals {
        if last_right.is_none_or(|prev_r| left >= prev_r) {
            hudson_kaplan_rm += 1;
            last_right = Some(right);
        }
    }

    // Wall's (1999) B and Q congruence statistics across adjacent biallelic informative sites
    let (walls_b, walls_q) = if s_bi >= 2 {
        let denom = (s_bi - 1) as f64;
        let mut b_prime = 0usize;
        let mut in_congruent_pair = vec![false; s_bi];
        for i in 0..(s_bi - 1) {
            let ca = biallelic_sites[i].alignment_col_1based - 1;
            let cb = biallelic_sites[i + 1].alignment_col_1based - 1;
            let maj_a = biallelic_sites[i].alleles[0].0 as u8;
            let maj_b = biallelic_sites[i + 1].alleles[0].0 as u8;
            let mut gamete_mask = 0u8;
            for row in bytes {
                if is_valid_base(row[ca]) && is_valid_base(row[cb]) {
                    let bit_a = u8::from(row[ca] != maj_a);
                    let bit_b = u8::from(row[cb] != maj_b);
                    gamete_mask |= 1u8 << ((bit_a << 1) | bit_b);
                }
            }
            if gamete_mask.count_ones() <= 2 {
                b_prime += 1;
                in_congruent_pair[i] = true;
                in_congruent_pair[i + 1] = true;
            }
        }
        // Count distinct canonical partitions A among sites participating in >= 1 congruent adjacent pair
        let mut distinct_partitions: std::collections::BTreeSet<Vec<u8>> =
            std::collections::BTreeSet::new();
        for (idx, &flag) in in_congruent_pair.iter().enumerate() {
            if !flag {
                continue;
            }
            let c = biallelic_sites[idx].alignment_col_1based - 1;
            let maj = biallelic_sites[idx].alleles[0].0 as u8;
            let mut pat: Vec<u8> = bytes
                .iter()
                .map(|row| {
                    if !is_valid_base(row[c]) {
                        2u8
                    } else {
                        u8::from(row[c] != maj)
                    }
                })
                .collect();
            if let Some(&first_valid) = pat.iter().find(|&&v| v <= 1) {
                if first_valid == 1 {
                    for v in &mut pat {
                        if *v <= 1 {
                            *v = 1 - *v;
                        }
                    }
                }
            }
            distinct_partitions.insert(pat);
        }
        let wb = (b_prime as f64) / denom;
        let wq = ((b_prime + distinct_partitions.len()) as f64) / (s_bi as f64);
        (Some(wb.clamp(0.0, 1.0)), Some(wq.clamp(0.0, 1.0)))
    } else {
        (None, None)
    };

    LdRecombinationDigest {
        dataset_name: dataset_name.to_string(),
        num_sequences: bytes.len(),
        biallelic_informative_sites: s_bi,
        ld_pair_count,
        kelly_zns,
        mean_d_prime_abs,
        max_r_squared,
        hudson_kaplan_rm,
        incompatible_four_gamete_pairs,
        four_gamete_fraction,
        walls_b,
        walls_q,
        r2_decay_slope_per_bp,
    }
}

/// Export one or more `PopGenSummaryDigest` rows to pretty RFC 8259 JSON.
pub fn export_popgen_digests_json(digests: &[PopGenSummaryDigest]) -> Result<String, String> {
    serde_json::to_string_pretty(digests)
        .map_err(|e| format!("Failed to serialize PopGen digest array JSON: {e}"))
}

/// Compute comparative `PopGenSummaryDigest` rows across all 4 built-in benchmark alignments.
pub fn compute_builtin_popgen_digests(
    gap_handling: GapHandling,
) -> Result<Vec<PopGenSummaryDigest>, String> {
    let mut out = Vec::new();
    for (title, raw) in builtin_alignment_presets() {
        let seqs = parse_sequence_alignment(raw)?;
        let summary = analyze_alignment(title, &seqs, gap_handling)?;
        out.push(summary.to_digest());
    }
    Ok(out)
}

/// Parse multi-FASTA, relaxed PHYLIP, or simple NEXUS DNA alignments automatically.
/// Population tags can be supplied in headers as `>Sample1|IsleRoyale`, `>Sample1 [Pop=North]`,
/// or inferred from prefix before `_`.
pub fn parse_sequence_alignment(raw_text: &str) -> Result<Vec<AlignedSequence>, String> {
    let trimmed = raw_text.trim().trim_start_matches('\u{feff}').trim();
    if trimmed.is_empty() {
        return Err("Alignment text is empty.".to_string());
    }

    let raw_records = if trimmed.starts_with('>') {
        parse_fasta(trimmed)?
    } else if trimmed
        .get(..6)
        .is_some_and(|p| p.eq_ignore_ascii_case("#NEXUS"))
    {
        parse_nexus(trimmed)?
    } else {
        parse_phylip(trimmed)?
    };

    if raw_records.len() < 2 {
        return Err("At least 2 aligned DNA sequences are required.".to_string());
    }

    let expected_len = raw_records[0].sequence.len();
    if expected_len == 0 {
        return Err("Sequences have length 0.".to_string());
    }
    for rec in &raw_records {
        if rec.sequence.len() != expected_len {
            return Err(format!(
                "Unaligned sequence length mismatch: '{}' has {} bp vs expected {} bp.",
                rec.id,
                rec.sequence.len(),
                expected_len
            ));
        }
    }
    Ok(raw_records)
}

fn extract_id_and_pop(header: &str) -> (String, String) {
    let h = header.trim();
    if let Some((left, right)) = h.split_once('|') {
        let pop = right
            .trim()
            .strip_prefix("Pop=")
            .or_else(|| right.trim().strip_prefix("pop="))
            .unwrap_or(right.trim());
        return (
            left.trim().to_string(),
            if pop.is_empty() {
                "Default".to_string()
            } else {
                pop.to_string()
            },
        );
    }
    if let Some((_, rest)) = h.split_once("Pop=") {
        let pop: String = rest
            .chars()
            .take_while(|c| c.is_alphanumeric() || *c == '_' || *c == '-')
            .collect();
        let id = h.split_whitespace().next().unwrap_or("Seq").to_string();
        if !pop.is_empty() {
            return (id, pop);
        }
    }
    let id = h.split_whitespace().next().unwrap_or("Seq").to_string();
    let pop = id
        .split_once('_')
        .map(|(prefix, _)| prefix.to_string())
        .unwrap_or_else(|| "Deme1".to_string());
    (id, pop)
}

fn sanitize_dna(raw: &str) -> String {
    raw.chars()
        .filter(|c| !c.is_whitespace())
        .map(|c| {
            let u = c.to_ascii_uppercase();
            match u {
                'U' => 'T',
                'A' | 'C' | 'G' | 'T' | '-' | 'N' => u,
                '.' | '?' => 'N',
                _ => 'N',
            }
        })
        .collect()
}

fn parse_fasta(text: &str) -> Result<Vec<AlignedSequence>, String> {
    let mut out = Vec::new();
    let mut cur_header: Option<String> = None;
    let mut cur_seq = String::new();

    for line in text.lines() {
        let t = line.trim();
        if t.is_empty() || t.starts_with(';') {
            continue;
        }
        if let Some(rest) = t.strip_prefix('>') {
            if let Some(h) = cur_header.take() {
                let (id, pop) = extract_id_and_pop(&h);
                out.push(AlignedSequence {
                    id,
                    population: pop,
                    sequence: sanitize_dna(&cur_seq),
                });
                cur_seq.clear();
            }
            cur_header = Some(rest.to_string());
        } else {
            cur_seq.push_str(t);
        }
    }
    if let Some(h) = cur_header {
        let (id, pop) = extract_id_and_pop(&h);
        out.push(AlignedSequence {
            id,
            population: pop,
            sequence: sanitize_dna(&cur_seq),
        });
    }
    Ok(out)
}

fn parse_phylip(text: &str) -> Result<Vec<AlignedSequence>, String> {
    let mut lines = text.lines().map(str::trim).filter(|l| !l.is_empty());
    let header = lines
        .next()
        .ok_or_else(|| "Missing PHYLIP header line.".to_string())?;
    let mut parts = header.split_whitespace();
    let n_tax: usize = parts
        .next()
        .ok_or_else(|| "Invalid PHYLIP taxa count.".to_string())?
        .parse()
        .map_err(|_| "Invalid PHYLIP integer taxa count.".to_string())?;
    let n_sites: usize = parts
        .next()
        .ok_or_else(|| "Invalid PHYLIP site count.".to_string())?
        .parse()
        .map_err(|_| "Invalid PHYLIP integer site count.".to_string())?;

    if n_tax < 2 {
        return Err("PHYLIP taxa count must be at least 2.".to_string());
    }
    if n_sites == 0 {
        return Err("PHYLIP site count must be at least 1.".to_string());
    }

    let mut out: Vec<AlignedSequence> = Vec::with_capacity(n_tax.min(4096));
    for (idx, line) in lines.enumerate() {
        if idx < n_tax {
            let mut ws = line.split_whitespace();
            let name = ws
                .next()
                .ok_or_else(|| "Empty PHYLIP taxon row.".to_string())?;
            let seq_part: String = ws.collect();
            let (id, pop) = extract_id_and_pop(name);
            out.push(AlignedSequence {
                id,
                population: pop,
                sequence: sanitize_dna(&seq_part),
            });
        } else {
            // Interleaved continuation block
            let target = idx % n_tax;
            out[target].sequence.push_str(&sanitize_dna(line));
        }
    }
    Ok(out)
}

fn parse_nexus(text: &str) -> Result<Vec<AlignedSequence>, String> {
    let mut in_matrix = false;
    let mut concat: BTreeMap<String, (usize, String)> = BTreeMap::new();
    let mut order = 0usize;

    for line in text.lines() {
        let t = line.trim();
        if t.is_empty() || t.starts_with('[') {
            continue;
        }
        let upper = t.to_ascii_uppercase();
        if upper.starts_with("MATRIX") {
            in_matrix = true;
            continue;
        }
        if in_matrix {
            if t.starts_with(';') || upper.starts_with("END;") || upper == "END" {
                break;
            }
            let clean = t.trim_end_matches(';');
            let mut ws = clean.split_whitespace();
            if let Some(name) = ws.next() {
                let seq_chunk: String = ws.collect();
                let entry = concat.entry(name.to_string()).or_insert_with(|| {
                    let o = order;
                    order += 1;
                    (o, String::new())
                });
                entry.1.push_str(&sanitize_dna(&seq_chunk));
            }
        }
    }
    let mut ordered: Vec<(usize, String, String)> = concat
        .into_iter()
        .map(|(k, (o, s))| (o, k, s))
        .collect();
    ordered.sort_by_key(|x| x.0);
    Ok(ordered
        .into_iter()
        .map(|(_, name, seq)| {
            let (id, pop) = extract_id_and_pop(&name);
            AlignedSequence {
                id,
                population: pop,
                sequence: seq,
            }
        })
        .collect())
}

#[inline]
pub fn is_valid_base(b: u8) -> bool {
    matches!(b, b'A' | b'C' | b'G' | b'T')
}

/// Standard normal two-tailed p-value via Abramowitz & Stegun erfc approximation.
fn normal_two_tailed_pvalue(z: f64) -> f64 {
    let x = z.abs() / std::f64::consts::SQRT_2;
    let t = 1.0 / (1.0 + 0.3275911 * x);
    let poly = t
        * (0.254829592
            + t * (-0.284496736 + t * (1.421413741 + t * (-1.453152027 + t * 1.061405429))));
    let erfc_approx = poly * (-x * x).exp();
    erfc_approx.clamp(0.0, 1.0)
}

/// Tajima (1989) rescaled Beta distribution two-tailed p-value via numerical Simpson integration.
fn tajima_beta_two_tailed_pvalue(d_val: f64, n: usize) -> Option<f64> {
    if n < 4 || !d_val.is_finite() {
        return None;
    }
    let nf = n as f64;
    let a1: f64 = (1..n).map(|i| 1.0 / (i as f64)).sum();
    let a2: f64 = (1..n).map(|i| 1.0 / ((i * i) as f64)).sum();
    // Tajima (1989) Eqs. 41-47 theoretical D_min and D_max bounds
    let d_min = (2.0 / nf - 1.0 / a1)
        / (((nf + 1.0) / (3.0 * (nf - 1.0)) - 1.0 / a1) / a1).max(1e-9).sqrt();
    let d_max = ((nf + 1.0) / (2.0 * nf) - 1.0 / a1)
        / ((a2 / (a1 * a1) - 2.0 / (nf * a1) + (nf + 1.0) / (nf * (nf - 1.0) * a1)).max(1e-9).sqrt())
            .max(0.8);
    if d_max <= d_min {
        return None;
    }
    let alpha = -(1.0 + d_min * d_max) * d_max / (d_max - d_min);
    let beta = (1.0 + d_min * d_max) * d_min / (d_max - d_min);
    if alpha <= 0.5 || beta <= 0.5 {
        return Some(normal_two_tailed_pvalue(d_val));
    }
    let x_obs = ((d_val - d_min) / (d_max - d_min)).clamp(0.0001, 0.9999);
    // Numerical integration of x^(alpha-1) * (1 - x)^(beta-1) over 400 bins
    let steps = 400usize;
    let mut total_mass = 0.0;
    let mut cdf_obs = 0.0;
    for i in 0..steps {
        let u = (i as f64 + 0.5) / (steps as f64);
        let dens = ((alpha - 1.0) * u.ln() + (beta - 1.0) * (1.0 - u).ln()).exp();
        total_mass += dens;
        if u <= x_obs {
            cdf_obs += dens;
        }
    }
    if total_mass <= 0.0 {
        return Some(normal_two_tailed_pvalue(d_val));
    }
    let cdf = (cdf_obs / total_mass).clamp(0.0, 1.0);
    Some((2.0 * cdf.min(1.0 - cdf)).clamp(0.0, 1.0))
}

fn log_add_exp(a: f64, b: f64) -> f64 {
    if a == f64::NEG_INFINITY {
        return b;
    }
    if b == f64::NEG_INFINITY {
        return a;
    }
    let (hi, lo) = if a >= b { (a, b) } else { (b, a) };
    hi + (lo - hi).exp().ln_1p()
}

/// Fu (1997) `F_S` neutrality / demographic expansion statistic computed in log-space
/// using unsigned Stirling numbers of the first kind `|S_n^(k)|` and Ewens sampling formula.
pub fn compute_fus_fs(n: usize, k_obs: usize, theta_pi_mean_diffs: f64) -> Option<f64> {
    if n < 2 || k_obs < 2 || k_obs > n || !theta_pi_mean_diffs.is_finite() || theta_pi_mean_diffs <= 1e-12 {
        return None;
    }
    // Unsigned Stirling numbers of the first kind in log-space:
    // c(m, k) = (m - 1) * c(m - 1, k) + c(m - 1, k - 1), c(1, 1) = 1.
    let mut ln_s = vec![f64::NEG_INFINITY; n + 1];
    ln_s[1] = 0.0;
    for m in 2..=n {
        let mf = (m - 1) as f64;
        let ln_m1 = mf.ln();
        for k in (1..=m).rev() {
            let term_stay = if ln_s[k].is_finite() {
                ln_m1 + ln_s[k]
            } else {
                f64::NEG_INFINITY
            };
            let term_up = ln_s[k - 1];
            ln_s[k] = log_add_exp(term_stay, term_up);
        }
    }

    let ln_theta = theta_pi_mean_diffs.ln();
    let mut ln_s_prime = f64::NEG_INFINITY; // sum_{k = k_obs..=n} |S_n^(k)| * theta^k
    let mut ln_one_minus = f64::NEG_INFINITY; // sum_{k = 1..k_obs} |S_n^(k)| * theta^k
    for k in 1..=n {
        let term = ln_s[k] + (k as f64) * ln_theta;
        if k >= k_obs {
            ln_s_prime = log_add_exp(ln_s_prime, term);
        } else {
            ln_one_minus = log_add_exp(ln_one_minus, term);
        }
    }
    if !ln_s_prime.is_finite() || !ln_one_minus.is_finite() {
        return None;
    }
    let fs = ln_s_prime - ln_one_minus;
    if fs.is_finite() {
        Some(fs)
    } else {
        None
    }
}

/// Excoffier, Smouse & Quattro (1992) 1-level AMOVA molecular variance partition:
/// returns `(phi_st, pct_among_demes, pct_within_demes)` when >= 2 demes and `N > P`.
fn compute_amova_phi_st(
    pop_groups: &BTreeMap<String, Vec<usize>>,
    bytes: &[&[u8]],
    complete_cols: &[usize],
    gap_mode: GapHandling,
) -> Option<(f64, f64, f64)> {
    let p_count = pop_groups.len();
    let n_total: usize = pop_groups.values().map(Vec::len).sum();
    if p_count < 2 || n_total <= p_count {
        return None;
    }
    let l_total = bytes.first().map(|r| r.len()).unwrap_or(0);
    if l_total == 0 {
        return None;
    }

    let pair_diffs = |i: usize, j: usize| -> f64 {
        let mut diffs = 0usize;
        match gap_mode {
            GapHandling::CompleteDeletion => {
                for &c in complete_cols {
                    if bytes[i][c] != bytes[j][c] {
                        diffs += 1;
                    }
                }
            }
            GapHandling::PairwiseDeletion => {
                for c in 0..l_total {
                    let bi = bytes[i][c];
                    let bj = bytes[j][c];
                    if is_valid_base(bi) && is_valid_base(bj) && bi != bj {
                        diffs += 1;
                    }
                }
            }
        }
        diffs as f64
    };

    let mut sum_all = 0.0;
    for i in 0..n_total {
        for j in (i + 1)..n_total {
            sum_all += pair_diffs(i, j);
        }
    }
    let ss_total = sum_all / (n_total as f64);

    let mut ss_within = 0.0;
    let mut sum_n_sq = 0.0;
    for idxs in pop_groups.values() {
        let np = idxs.len();
        sum_n_sq += (np * np) as f64;
        if np >= 2 {
            let mut sum_p = 0.0;
            for a in 0..np {
                for b in (a + 1)..np {
                    sum_p += pair_diffs(idxs[a], idxs[b]);
                }
            }
            ss_within += sum_p / (np as f64);
        }
    }
    let ss_among = (ss_total - ss_within).max(0.0);
    let df_among = (p_count - 1) as f64;
    let df_within = (n_total - p_count) as f64;
    let ms_among = ss_among / df_among;
    let ms_within = ss_within / df_within;
    let nf = n_total as f64;
    let n_c = ((nf - sum_n_sq / nf) / df_among).max(1e-9);

    let sigma2_within = ms_within.max(0.0);
    let sigma2_among = ((ms_among - ms_within) / n_c).max(0.0);
    let sigma2_total = sigma2_among + sigma2_within;
    let phi_st = if sigma2_total > 1e-12 {
        (sigma2_among / sigma2_total).clamp(0.0, 1.0)
    } else {
        0.0
    };
    let pct_among = 100.0 * phi_st;
    let pct_within = 100.0 * (1.0 - phi_st);
    Some((phi_st, pct_among, pct_within))
}

/// Compute comprehensive population genetic summary statistics on an aligned DNA dataset.
pub fn analyze_alignment(
    dataset_name: &str,
    sequences: &[AlignedSequence],
    gap_mode: GapHandling,
) -> Result<PopGenSummary, String> {
    let n = sequences.len();
    if n < 2 {
        return Err("Need at least 2 aligned sequences.".to_string());
    }
    let l_total = sequences[0].sequence.len();
    if l_total == 0 {
        return Err("Aligned sequence length is zero.".to_string());
    }
    let bytes: Vec<&[u8]> = sequences.iter().map(|s| s.sequence.as_bytes()).collect();

    // GC content across all unambiguous ACGT bases
    let mut gc_count = 0usize;
    let mut acgt_count = 0usize;
    for row in &bytes {
        for &b in row.iter() {
            if is_valid_base(b) {
                acgt_count += 1;
                if b == b'G' || b == b'C' {
                    gc_count += 1;
                }
            }
        }
    }
    let gc_content_pct = if acgt_count > 0 {
        100.0 * (gc_count as f64) / (acgt_count as f64)
    } else {
        0.0
    };

    // Determine retained site columns & polymorphic site metadata
    let mut complete_cols = Vec::with_capacity(l_total);
    let mut polymorphic_sites = Vec::new();
    let mut segregating_s = 0usize;
    let mut parsimony_inf = 0usize;
    let mut singletons_eta1 = 0usize;
    let mut total_mutations_eta = 0usize;
    let mut seq_singleton_u = vec![0usize; n];
    let mut folded_sfs_map: BTreeMap<usize, usize> = BTreeMap::new();

    for col in 0..l_total {
        let mut has_missing = false;
        let mut counts = [0usize; 4]; // A, C, G, T
        for row in &bytes {
            match row[col] {
                b'A' => counts[0] += 1,
                b'C' => counts[1] += 1,
                b'G' => counts[2] += 1,
                b'T' => counts[3] += 1,
                _ => has_missing = true,
            }
        }
        if !has_missing {
            complete_cols.push(col);
        }
        if gap_mode == GapHandling::CompleteDeletion && has_missing {
            continue;
        }
        let valid_n: usize = counts.iter().sum();
        if valid_n < 2 {
            continue;
        }
        let mut alleles: Vec<(char, usize)> = [('A', counts[0]), ('C', counts[1]), ('G', counts[2]), ('T', counts[3])]
            .into_iter()
            .filter(|&(_, c)| c > 0)
            .collect();
        alleles.sort_by(|a, b| b.1.cmp(&a.1));

        if alleles.len() >= 2 {
            segregating_s += 1;
            total_mutations_eta += alleles.len() - 1;
            let minor_count = alleles.last().map(|x| x.1).unwrap_or(0);
            let max_folded_bin = (valid_n / 2).max(1);
            let folded_bin = minor_count.clamp(1, max_folded_bin);
            *folded_sfs_map.entry(folded_bin).or_insert(0) += 1;
            let second_count = alleles.get(1).map(|x| x.1).unwrap_or(0);
            let singleton_alleles = alleles.iter().filter(|&&(_, c)| c == 1).count();
            let is_sing = singleton_alleles > 0;
            let col_eta1 = if valid_n == 2 {
                usize::from(is_sing)
            } else {
                singleton_alleles.min(alleles.len() - 1)
            };
            let is_pars = second_count >= 2;
            singletons_eta1 += col_eta1;
            if is_pars {
                parsimony_inf += 1;
            }
            if is_sing && valid_n >= 4 && alleles[0].1 >= 2 {
                for (seq_idx, row) in bytes.iter().enumerate() {
                    let b = row[col];
                    let base_count = match b {
                        b'A' => counts[0],
                        b'C' => counts[1],
                        b'G' => counts[2],
                        b'T' => counts[3],
                        _ => 0,
                    };
                    if base_count == 1 {
                        seq_singleton_u[seq_idx] += 1;
                    }
                }
            }
            polymorphic_sites.push(PolymorphicSite {
                alignment_col_1based: col + 1,
                alleles,
                minor_allele_freq: (minor_count as f64) / (valid_n as f64),
                is_singleton: is_sing,
                is_parsimony_informative: is_pars,
            });
        }
    }

    let effective_sites = match gap_mode {
        GapHandling::CompleteDeletion => complete_cols.len(),
        GapHandling::PairwiseDeletion => l_total,
    };

    // Collapse unique haplotypes across complete columns (or full alignment replacing gaps consistently)
    let mut hap_counts: BTreeMap<Vec<u8>, usize> = BTreeMap::new();
    for row in &bytes {
        let key: Vec<u8> = if !complete_cols.is_empty() {
            complete_cols.iter().map(|&c| row[c]).collect()
        } else {
            row.to_vec()
        };
        *hap_counts.entry(key).or_insert(0) += 1;
    }
    let num_haplotypes_k = hap_counts.len();
    let nf = n as f64;
    let sum_p2: f64 = hap_counts
        .values()
        .map(|&c| {
            let p = (c as f64) / nf;
            p * p
        })
        .sum();
    let haplotype_diversity_hd = (nf / (nf - 1.0)) * (1.0 - sum_p2);

    // Pairwise differences, nucleotide diversity pi, and mismatch distribution
    let n_pairs = n * (n - 1) / 2;
    let mut sum_diffs = 0.0;
    let mut sum_pi_pair = 0.0;
    let mut diff_hist_map: BTreeMap<usize, usize> = BTreeMap::new();

    for i in 0..n {
        for j in (i + 1)..n {
            let mut diffs = 0usize;
            let mut compared = 0usize;
            match gap_mode {
                GapHandling::CompleteDeletion => {
                    for &c in &complete_cols {
                        compared += 1;
                        if bytes[i][c] != bytes[j][c] {
                            diffs += 1;
                        }
                    }
                }
                GapHandling::PairwiseDeletion => {
                    for c in 0..l_total {
                        let bi = bytes[i][c];
                        let bj = bytes[j][c];
                        if is_valid_base(bi) && is_valid_base(bj) {
                            compared += 1;
                            if bi != bj {
                                diffs += 1;
                            }
                        }
                    }
                }
            }
            sum_diffs += diffs as f64;
            if compared > 0 {
                sum_pi_pair += (diffs as f64) / (compared as f64);
            }
            *diff_hist_map.entry(diffs).or_insert(0) += 1;
        }
    }

    let mean_pairwise_diffs_k = sum_diffs / (n_pairs as f64);
    let nucleotide_diversity_pi = sum_pi_pair / (n_pairs as f64);

    // Harpending's (1994) mismatch raggedness index r = sum_{i=1}^{d_max+1} (x_i - x_{i-1})^2
    let max_d = diff_hist_map.keys().copied().max().unwrap_or(0);
    let mut mismatch_histogram = Vec::with_capacity(max_d + 1);
    let mut prev_freq = 0.0;
    let mut raggedness = 0.0;
    for d in 0..=max_d {
        let count = diff_hist_map.get(&d).copied().unwrap_or(0);
        mismatch_histogram.push((d, count));
        let freq = (count as f64) / (n_pairs as f64);
        if d >= 1 {
            let delta = freq - prev_freq;
            raggedness += delta * delta;
        }
        prev_freq = freq;
    }
    raggedness += prev_freq * prev_freq;

    // Watterson's theta & Tajima's D (1989)
    let a1: f64 = (1..n).map(|i| 1.0 / (i as f64)).sum();
    let a2: f64 = (1..n).map(|i| 1.0 / ((i * i) as f64)).sum();
    let s_f = segregating_s as f64;
    let theta_w_locus = if a1 > 0.0 { s_f / a1 } else { 0.0 };
    let theta_w_site = if effective_sites > 0 {
        theta_w_locus / (effective_sites as f64)
    } else {
        0.0
    };

    let (tajimas_d, tajimas_d_pval_normal, tajimas_d_pval_beta) = if n >= 4 && segregating_s > 0 {
        let b1 = (nf + 1.0) / (3.0 * (nf - 1.0));
        let b2 = (2.0 * (nf * nf + nf + 3.0)) / (9.0 * nf * (nf - 1.0));
        let c1 = b1 - 1.0 / a1;
        let c2 = b2 - (nf + 2.0) / (a1 * nf) + a2 / (a1 * a1);
        let e1 = c1 / a1;
        let e2 = c2 / (a1 * a1 + a2);
        let var_d = (e1 * s_f + e2 * s_f * (s_f - 1.0)).max(1e-12);
        let d_val = (mean_pairwise_diffs_k - theta_w_locus) / var_d.sqrt();
        (
            Some(d_val),
            Some(normal_two_tailed_pvalue(d_val)),
            tajima_beta_two_tailed_pvalue(d_val, n),
        )
    } else {
        (None, None, None)
    };

    // Fu & Li's (1993) / Simonsen et al. (1995) D* and F* (unrooted intraspecific singleton neutrality tests)
    let (fu_li_d_star, fu_li_f_star) = if n >= 4 && total_mutations_eta > 0 {
        let a_n_plus_1 = a1 + 1.0 / nf;
        let c_n = if n == 2 {
            1.0
        } else {
            2.0 * (nf * a1 - 2.0 * (nf - 1.0)) / ((nf - 1.0) * (nf - 2.0))
        };
        let d_n = c_n
            + (nf - 2.0) / ((nf - 1.0) * (nf - 1.0))
            + (2.0 / (nf - 1.0)) * (1.5 - (2.0 * a_n_plus_1 - 3.0) / (nf - 2.0) - 1.0 / nf);
        let v_d_star = (((nf / (nf - 1.0)).powi(2)) * a2
            + a1 * a1 * d_n
            - 2.0 * nf * a1 * (a1 + 1.0) / ((nf - 1.0) * (nf - 1.0)))
            / (a1 * a1 + a2);
        let u_d_star = (nf / (nf - 1.0)) * (a1 - nf / (nf - 1.0)) - v_d_star;

        let eta = total_mutations_eta as f64;
        let eta_s = singletons_eta1 as f64;
        let denom_d = (u_d_star * eta + v_d_star * eta * eta).max(1e-12).sqrt();
        let d_star = ((nf / (nf - 1.0)) * eta - a1 * eta_s) / denom_d;

        // Exact Simonsen, Churchill & Aquadro (1995) / Fu (1995) variance coefficients for unrooted F*
        let a_theta_f = (nf + 1.0) / (3.0 * (nf - 1.0)) + (nf - 5.0) / nf;
        let b_theta2_f = ((nf - 1.0) / nf).powi(2) * d_n
            + (2.0 * (nf * nf + nf + 3.0)) / (9.0 * nf * (nf - 1.0))
            - (2.0 * (4.0 * a1 + 2.0 - nf)) / (nf * nf);
        let v_f_star = b_theta2_f / (a1 * a1 + a2);
        let u_f_star = (a_theta_f / a1) - v_f_star;
        let denom_f = (u_f_star * eta + v_f_star * eta * eta).max(1e-12).sqrt();
        let f_star = (mean_pairwise_diffs_k - ((nf - 1.0) / nf) * eta_s) / denom_f;
        (Some(d_star), Some(f_star))
    } else {
        (None, None)
    };

    let fus_fs = compute_fus_fs(n, num_haplotypes_k, mean_pairwise_diffs_k);
    // Ramos-Onsins & Rozas (2002) Eq. 5: R_2 = sqrt((1/n) * sum_i (U_i - k_hat/2)^2) / S
    let ramos_onsins_r2 = if n >= 4 && segregating_s > 0 {
        let half_k = 0.5 * mean_pairwise_diffs_k;
        let mean_sq_dev = seq_singleton_u
            .iter()
            .map(|&u| {
                let d = (u as f64) - half_k;
                d * d
            })
            .sum::<f64>()
            / nf;
        Some((mean_sq_dev.sqrt() / s_f).max(0.0))
    } else {
        None
    };
    let max_folded_bin = (n / 2).max(1);
    let folded_sfs: Vec<(usize, usize)> = if segregating_s > 0 {
        (1..=max_folded_bin)
            .map(|c| (c, folded_sfs_map.get(&c).copied().unwrap_or(0)))
            .collect()
    } else {
        Vec::new()
    };

    // Multi-population Hudson (1992) F_ST, D_XY, D_a, and Nm
    let mut pop_groups: BTreeMap<String, Vec<usize>> = BTreeMap::new();
    for (idx, seq) in sequences.iter().enumerate() {
        pop_groups.entry(seq.population.clone()).or_default().push(idx);
    }
    let amova_res = compute_amova_phi_st(&pop_groups, &bytes, &complete_cols, gap_mode);
    let (amova_phi_st, amova_pct_among, amova_pct_within) = match amova_res {
        Some((phi, pa, pw)) => (Some(phi), Some(pa), Some(pw)),
        None => (None, None, None),
    };
    let pop_names: Vec<String> = pop_groups.keys().cloned().collect();
    let mut pop_divergences = Vec::new();

    let pair_site_pi = |i: usize, j: usize| -> f64 {
        let mut diffs = 0usize;
        let mut comp = 0usize;
        for c in 0..l_total {
            let bi = bytes[i][c];
            let bj = bytes[j][c];
            if is_valid_base(bi) && is_valid_base(bj) {
                comp += 1;
                if bi != bj {
                    diffs += 1;
                }
            }
        }
        if comp > 0 {
            (diffs as f64) / (comp as f64)
        } else {
            0.0
        }
    };

    let within_pi = |idxs: &[usize]| -> f64 {
        if idxs.len() < 2 {
            return 0.0;
        }
        let mut s = 0.0;
        let mut cnt = 0usize;
        for a in 0..idxs.len() {
            for b in (a + 1)..idxs.len() {
                s += pair_site_pi(idxs[a], idxs[b]);
                cnt += 1;
            }
        }
        s / (cnt.max(1) as f64)
    };

    for a in 0..pop_names.len() {
        for b in (a + 1)..pop_names.len() {
            let idxs_a = &pop_groups[&pop_names[a]];
            let idxs_b = &pop_groups[&pop_names[b]];
            let pi_a = within_pi(idxs_a);
            let pi_b = within_pi(idxs_b);
            let mut sum_xy = 0.0;
            let mut cnt_xy = 0usize;
            for &ia in idxs_a {
                for &ib in idxs_b {
                    sum_xy += pair_site_pi(ia, ib);
                    cnt_xy += 1;
                }
            }
            let d_xy = sum_xy / (cnt_xy.max(1) as f64);
            let pi_within = 0.5 * (pi_a + pi_b);
            let d_a = (d_xy - pi_within).max(0.0);
            // Hudson, Slatkin & Maddison (1992) Eq. 3: F_ST = 1 - H_w / H_b = (D_XY - pi_within) / D_XY
            let fst = if d_xy > 1e-9 {
                ((d_xy - pi_within) / d_xy).clamp(0.0, 1.0)
            } else {
                0.0
            };
            let nm = if fst > 1e-4 && fst < 0.9999 {
                (1.0 - fst) / (4.0 * fst)
            } else if fst <= 1e-4 {
                999.9
            } else {
                0.0
            };
            pop_divergences.push(PairwisePopDivergence {
                pop_a: pop_names[a].clone(),
                pop_b: pop_names[b].clone(),
                pi_within_a: pi_a,
                pi_within_b: pi_b,
                d_xy,
                d_a,
                hudson_fst: fst,
                effective_nm: nm,
            });
        }
    }

    // Linkage disequilibrium r^2 & |D'| across up to first 24 biallelic non-singleton sites
    let informative_cols: Vec<&PolymorphicSite> = polymorphic_sites
        .iter()
        .filter(|p| p.alleles.len() == 2 && p.is_parsimony_informative)
        .take(24)
        .collect();
    let mut ld_pairs = Vec::new();
    for i in 0..informative_cols.len() {
        for j in (i + 1)..informative_cols.len() {
            let ca = informative_cols[i].alignment_col_1based - 1;
            let cb = informative_cols[j].alignment_col_1based - 1;
            let maj_a = informative_cols[i].alleles[0].0 as u8;
            let maj_b = informative_cols[j].alleles[0].0 as u8;

            let mut valid = 0usize;
            let mut n_a = 0usize;
            let mut n_b = 0usize;
            let mut n_ab = 0usize;
            for row in &bytes {
                if is_valid_base(row[ca]) && is_valid_base(row[cb]) {
                    valid += 1;
                    let ia = row[ca] == maj_a;
                    let ib = row[cb] == maj_b;
                    if ia {
                        n_a += 1;
                    }
                    if ib {
                        n_b += 1;
                    }
                    if ia && ib {
                        n_ab += 1;
                    }
                }
            }
            if valid >= 4 {
                let vf = valid as f64;
                let pa = n_a as f64 / vf;
                let pb = n_b as f64 / vf;
                let pab = n_ab as f64 / vf;
                let d_ld = pab - pa * pb;
                let denom = pa * (1.0 - pa) * pb * (1.0 - pb);
                let r2 = if denom > 1e-9 {
                    ((d_ld * d_ld) / denom).clamp(0.0, 1.0)
                } else {
                    0.0
                };
                let d_max = if d_ld >= 0.0 {
                    (pa * (1.0 - pb)).min((1.0 - pa) * pb)
                } else {
                    (pa * pb).min((1.0 - pa) * (1.0 - pb))
                };
                let d_prime = if d_max > 1e-9 {
                    (d_ld.abs() / d_max).clamp(0.0, 1.0)
                } else {
                    0.0
                };
                ld_pairs.push(LdPairStat {
                    site_a_1based: ca + 1,
                    site_b_1based: cb + 1,
                    distance_bp: cb.saturating_sub(ca),
                    r_squared: r2,
                    d_prime_abs: d_prime,
                });
            }
        }
    }

    let ld_recombination_digest =
        compute_ld_recombination_digest(dataset_name, &bytes, &polymorphic_sites, &ld_pairs);

    Ok(PopGenSummary {
        dataset_name: dataset_name.to_string(),
        num_sequences: n,
        alignment_length: l_total,
        effective_sites,
        segregating_sites_s: segregating_s,
        parsimony_informative_sites: parsimony_inf,
        singleton_sites_eta1: singletons_eta1,
        total_mutations_eta,
        num_haplotypes_k,
        haplotype_diversity_hd,
        mean_pairwise_diffs_k,
        nucleotide_diversity_pi,
        watterson_theta_per_locus: theta_w_locus,
        watterson_theta_per_site: theta_w_site,
        tajimas_d,
        tajimas_d_pval_normal,
        tajimas_d_pval_beta,
        fu_li_d_star,
        fu_li_f_star,
        fus_fs,
        amova_phi_st,
        amova_pct_among,
        amova_pct_within,
        mismatch_histogram,
        harpending_raggedness: raggedness,
        ramos_onsins_r2,
        folded_sfs,
        gc_content_pct,
        polymorphic_sites,
        pop_divergences,
        ld_pairs,
        ld_recombination_digest,
    })
}

/// Built-in benchmark DNA alignments spanning Vertebrate mtDNA, Invertebrate COI island clades,
/// and Microbial rpoB experimental evolution so users can test PopGen & Haplotype Networks immediately.
pub fn builtin_alignment_presets() -> [(&'static str, &'static str); 4] {
    [
        (
            "Canis lupus mtDNA Control Region (Isle Royale vs. Mainland Superior)",
            ">IR01|IsleRoyale\nATGCCGTAACCTGATCGGATCCGTAACCTAGGCTTAGCCATGACCGTTAGGCCTAACGTT\n\
             >IR02|IsleRoyale\nATGCCGTAACCTGATCGGATCCGTAACCTAGGCTTAGCCATGACCGTTAGGCCTAACGTT\n\
             >IR03|IsleRoyale\nATGCCGTAACCTGATCGGATCCGTAACCTAGGCTTAGCCATGACCGTTAGGCCTAACGTT\n\
             >IR04|IsleRoyale\nATGCCGTAACCTGATCGGATCCGTAACCTAGGCTTAGCCATGACCGCTAGGCCTAACGTT\n\
             >IR05|IsleRoyale\nATGCCGTAACCTGATCGGATCCGTAACCTAGGCTTAGCCATGACCGCTAGGCCTAACGTT\n\
             >MN01|MainlandMN\nATGCCGTAACCTGATCGGATTCGTAACCTAGGCTTAGCCATGACCGCTAGGCCTAACGTT\n\
             >MN02|MainlandMN\nATGCCGTAACCTGATCGGATTCGTAACCTAGGCTTAGCCATGACCGCTAGGCCTAACGCT\n\
             >MN03|MainlandMN\nATGCCGTAACCTGATCGGATTCGTAACCTAGGCTTAGCCATGACCGCTAGGCCTAACGCT\n\
             >MN04|MainlandMN\nATGCCGTAACCTGATCGGATTCGTAACCTAGGCTCAGCCATGACCGCTAGGCCTAACGCT\n\
             >ON01|OntarioNorth\nATGCCGCAACCTGATCGGATTCGTAACCTAGGCTCAGCCATGACCGCTAGGCCTAACGCT\n\
             >ON02|OntarioNorth\nATGCCGCAACCTGATCGGATTCGTAACCTAGGCTCAGCCATGACCGCTAGGCCCAACGCT\n\
             >ON03|OntarioNorth\nATGCCGCAACCTGATCGGATTCGTAACCTAGGCTCAGCCATGACCGCTAGGCCCAACGCT\n\
             >ON04|OntarioNorth\nATGCCGCAACCTGATCGGATTCGTAACCTAGGCTCAGCCATGACCGCTAGGCCCAACGTT\n\
             >ON05|OntarioNorth\nATGCCGCAACCTGATCGGATCCGTAACCTAGGCTCAGCCATGACCGTTAGGCCCAACGTT",
        ),
        (
            "Tribolium castaneum COI Archipelago Structured Demes (3 Islands)",
            ">North01|NorthIsland\nGGAACCTTATATTTTATTTTTGGAGCATGAGCAGGAATAGTAGGAACTTCTTTAAGACTT\n\
             >North02|NorthIsland\nGGAACCTTATATTTTATTTTTGGAGCATGAGCAGGAATAGTAGGAACTTCTTTAAGACTT\n\
             >North03|NorthIsland\nGGAACCTTATATTTTATTTTTGGAGCATGAGCAGGAATAGTAGGAACTTCTTTAAGACTC\n\
             >North04|NorthIsland\nGGAACCTTATATTTTATTTTTGGAGCATGGGCAGGAATAGTAGGAACTTCTTTAAGACTC\n\
             >Central01|CentralAtoll\nGGAACCTTATATTTTATTTTTGGAGCATGGGCAGGAATAGTAGGAACTTCTTTAAGACTC\n\
             >Central02|CentralAtoll\nGGAACCTTATATTTTATTTTTGGAGCATGGGCAGGAATAGTGGGAACTTCTTTAAGACTC\n\
             >Central03|CentralAtoll\nGGAACCTTATATTTTATTTTTGGAGCATGGGCAGGAATAGTGGGAACTTCTTTAAGACTC\n\
             >Central04|CentralAtoll\nGGAACCTTATATTTTATTTTTGGAGCATGGGCAGGAATAGTGGGAACCTCTTTAAGACTC\n\
             >South01|SouthReef\nGGAACCTTATACTTTATTTTTGGAGCATGGGCAGGAATAGTGGGAACCTCTTTAAGACTC\n\
             >South02|SouthReef\nGGAACCTTATACTTTATTTTTGGAGCATGGGCAGGAATAGTGGGAACCTCTTTAAGTCTC\n\
             >South03|SouthReef\nGGAACCTTATACTTTATTTTTGGAGCATGGGCAGGAATAGTGGGAACCTCTTTAAGTCTC\n\
             >South04|SouthReef\nGGAACCTTATACTTTATTTTTGGAGCATGGGCAGGAATAGTGGGAACCTCTTTAAGTCTC\n\
             >South05|SouthReef\nGGAACCTTATACTTTATTTTTGGAGCATGAGCAGGAATAGTGGGAACCTCTTTAAGTCTT",
        ),
        (
            "Escherichia coli rpoB Star-Phylogeny Selective Sweep Sample",
            ">Clone01|ChemostatA\nCGTACGTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTA\n\
             >Clone02|ChemostatA\nCGTACGTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTA\n\
             >Clone03|ChemostatA\nCGTACGTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTA\n\
             >Clone04|ChemostatA\nCGTACGTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTA\n\
             >Clone05|ChemostatA\nCGTACGTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTA\n\
             >Clone06|ChemostatA\nCGTACGTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTG\n\
             >Clone07|ChemostatB\nCGTACGTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTA\n\
             >Clone08|ChemostatB\nCGTACGTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGTTA\n\
             >Clone09|ChemostatB\nCGTACGTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTGGCTA\n\
             >Clone10|ChemostatB\nCGTACGTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTCGCTAGCTA\n\
             >Clone11|ChemostatB\nCGTACGTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTTGCTAGCTAGCTA\n\
             >Clone12|ChemostatB\nCGTACGTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCAAGCTAGCTAGCTA",
        ),
        (
            "Chromosomal 180 bp Locus: Selective Sweep (bp 1-60) & Balancing F_ST Peak (bp 121-180)",
            ">Sample01|ValleyNorth\nATGAGTACGTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCCGTAACCTAGGCTTAGCCATGACCGTTAGGCCTAACGTTATGCCGTAACCTGATCGGATGGAACCTTATATTTTATTTTTGGAGCATGAGCAGGAATAGTAGGAACTTCTTTAAGACTT\n\
             >Sample02|ValleyNorth\nATGCGTACCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCCGTAACCTAGGCTTAGCCATGACCGTTAGGCCTAACGTTATGCCGTAACCTGATCGGATGGAACCTTATATTTTATTTTTGGAGCATGAGCAGGAATAGTAGGAACTTCTTTAAGACTT\n\
             >Sample03|ValleyNorth\nATGCGTACGTAGCCAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCCGTAACCTAGGCTGAGCCATGACCGTTAGGCCTAACGTTATGCCGTAACCTGATCGGATGGAACCTTATATTTTATTTTTGGAGCATGAGCAGGAATAGTAGGAACTTCTTTAAGACTT\n\
             >Sample04|ValleyNorth\nATGCGTACGTAGCTAGCTCGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCCGTAACCTAGGCTGAGCCATGACCGTTAGGCCTAACGTTATGCCGTAACCTGATCGGATGGAACCTTATATTTTATTTTTGGAGCATGAGCAGGAATAGTAGGAACTTCTTTAAGACTT\n\
             >Sample05|ValleyNorth\nATGCGTACGTAGCTAGCTAGCTACCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCCGTAACCTAGGCTGAGCCATGACCGTTAGGCCTAACGTTATGCCGTAACCTGATCGGATGGAACCTTATATTTTATTTTTGGAGCATGAGCAGGAATAGTAGGAACTTCTTTAAGACTT\n\
             >Sample06|ValleyNorth\nATGCGTACGTAGCTAGCTAGCTAGCTAGATAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCCGTAACCTAGGCTTAGCCATGACCGTTAGGCCTAACGTTATGCCGTAACCTGATCGGATGGAACCTTATATTTTATTTTTGGAGCATGAGCAGGAATAGTAGGAACTTCTTTAAGACTT\n\
             >Sample07|RidgeSouth\nATGCGTACGTAGCTAGCTAGCTAGCTAGCTAGCCAGCTAGCTAGCTAGCTAGCTAGCTAGCCGTAACCTAGGCTTAGCCATGACCGTTAGGCCTAACGTTATGCCGTAACCTGATCGGATGGAAGCTTATCTTTTACTTTTGCAGCATCAGCAGCAATAGCAGGAAGTTCTTCAAGAGTT\n\
             >Sample08|RidgeSouth\nATGCGTACGTAGCTAGCTAGCTAGCTAGCTAGCTAGCTCGCTAGCTAGCTAGCTAGCTAGCCGTAACCTAGGCTTAGCCATGACCGTTAGGCCTAACGATATGCCGTAACCTGATCGGATGGAAGCTTATCTTTTACTTTTGCAGCATCAGCAGCAATAGCAGGAAGTTCTTCAAGAGTT\n\
             >Sample09|RidgeSouth\nATGCGTACGTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTACCTAGCTAGCTAGCTAGCCGTAACCTAGGCTTAGCCATGACCGTTAGGCCTAACGATATGCCGTAACCTGATCGGATGGAAGCTTATCTTTTACTTTTGCAGCATCAGCAGCAATAGCAGGAAGTTCTTCAAGAGTT\n\
             >Sample10|RidgeSouth\nATGCGTACGTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGATAGCTAGCTAGCCGTAACCTAGGCTTAGCCATGACCGTTAGGCCTAACGTTATGCCGTAACCTGATCGGATGGAAGCTTATCTTTTACTTTTGCAGCATCAGCAGCAATAGCAGGAAGTTCTTCAAGAGTT\n\
             >Sample11|RidgeSouth\nATGCGTACGTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCCGTAACCTAGGCTTAGCCATGACCGTTAGGCCTAACGTTATGCCGTAACCTGATCGGATGGAAGCTTATCTTTTACTTTTGCAGCATCAGCAGCAATAGCAGGAAGTTCTTCAAGAGTT\n\
             >Sample12|RidgeSouth\nATGCGTACGTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCCGTAACCTAGGCTTAGCCATGACCGTTAGGCCTAACGTTATGCCGTAACCTGATCGGATGGAAGCTTATCTTTTACTTTTGCAGCATCAGCAGCAATAGCAGGAAGTTCTTCAAGAGTT",
        ),
    ]
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parse_sequence_alignment_strips_utf8_bom_across_formats() {
        let bom_fasta = "\u{feff}>S1|PopA\nACGTACGT\n>S2|PopB\nACGTACGA\n";
        let fasta_seqs = parse_sequence_alignment(bom_fasta).expect("BOM-prefixed FASTA");
        assert_eq!(fasta_seqs.len(), 2);
        assert_eq!(fasta_seqs[0].id, "S1");
        assert_eq!(fasta_seqs[0].population, "PopA");
        let summary =
            analyze_alignment("bom_fasta", &fasta_seqs, GapHandling::CompleteDeletion)
                .expect("analyze BOM FASTA");
        assert_eq!(summary.segregating_sites_s, 1);

        let bom_phylip = "\u{feff}2 8\nS1_PopA   ACGTACGT\nS2_PopB   ACGTACGA\n";
        let phylip_seqs = parse_sequence_alignment(bom_phylip).expect("BOM-prefixed PHYLIP");
        assert_eq!(phylip_seqs.len(), 2);
        assert_eq!(phylip_seqs[1].sequence, "ACGTACGA");
    }

    #[test]
    fn parse_sequence_alignment_rejects_multibyte_utf8_and_degenerate_phylip_without_panicking() {
        assert!(parse_sequence_alignment("aaa\u{1f9ec}AAAA\n").is_err());
        assert!(parse_sequence_alignment("\u{1f9ec}\u{1f9ec}\nACGT\n").is_err());

        let zero_tax = parse_sequence_alignment("0 4\nS1 ACGT\n")
            .expect_err("0-taxa PHYLIP should return Err");
        assert!(zero_tax.contains("at least 2"), "unexpected err: {zero_tax}");

        let one_tax = parse_sequence_alignment("1 4\nS1 ACGT\n")
            .expect_err("1-taxon PHYLIP should return Err");
        assert!(one_tax.contains("at least 2"), "unexpected err: {one_tax}");

        let zero_sites = parse_sequence_alignment("2 0\nS1 ACGT\nS2 ACGT\n")
            .expect_err("0-site PHYLIP should return Err");
        assert!(
            zero_sites.contains("at least 1"),
            "unexpected err: {zero_sites}"
        );
    }

    #[test]
    fn popgen_summary_digest_json_and_csv_exports_reproducible_metrics() {
        let digests =
            compute_builtin_popgen_digests(GapHandling::PairwiseDeletion).expect("builtin digests");
        assert_eq!(digests.len(), 4);
        for d in &digests {
            assert!(d.watterson_theta_per_site >= 0.0);
            assert!(d.harpending_raggedness >= 0.0);
            assert!(d.tajimas_d.is_some());
            assert!(d.fu_li_d_star.is_some());
            assert!(d.fu_li_f_star.is_some());
        }

        let json = export_popgen_digests_json(&digests).expect("json");
        let parsed: serde_json::Value = serde_json::from_str(&json).expect("valid JSON");
        assert_eq!(parsed.as_array().map(|a| a.len()), Some(4));

        let csv = export_popgen_digests_csv(&digests);
        assert_eq!(csv.lines().count(), 5);
        assert!(csv.contains("watterson_theta_per_site"));
        assert!(csv.contains("harpending_raggedness"));

        // Edge case: identical pair (n=2, S=0) yields None for Tajima/Fu&Li and r=1.0
        let identical = parse_sequence_alignment(">A\nACGTACGT\n>B\nACGTACGT\n").expect("seqs");
        let sum = analyze_alignment("Identical \"Pair\"", &identical, GapHandling::CompleteDeletion)
            .expect("summary");
        let single_json = sum.to_digest_json().expect("single json");
        assert!(single_json.contains("\"harpending_raggedness\": 1.0"));
        let single_csv = sum.to_digest_csv();
        assert_eq!(single_csv.lines().count(), 2);
        assert!(single_csv.contains("\"Identical \"\"Pair\"\"\""));
    }

    #[test]
    fn fus_fs_and_amova_phi_st_match_exact_analytical_benchmarks() {
        // Exact analytical Ewens probability for n = 3, k_obs = 3, theta = 1.0:
        // S' = 1 / (1 * 2 * 3) = 1/6, 1 - S' = 5/6 => Fs = ln(1/5) = -ln(5)
        let fs_exact = compute_fus_fs(3, 3, 1.0).expect("Fu's Fs defined for n=3, k=3");
        assert!(
            (fs_exact - (-5.0_f64.ln())).abs() < 1e-12,
            "expected -ln(5), got {fs_exact}"
        );
        assert!(compute_fus_fs(3, 1, 1.0).is_none());

        let digests =
            compute_builtin_popgen_digests(GapHandling::PairwiseDeletion).expect("builtin digests");
        // Preset 2 (E. coli rpoB star phylogeny): negative Fu's Fs indicating excess rare haplotypes
        let ecoli = &digests[2];
        assert!(
            ecoli.fus_fs.is_some_and(|fs| fs < -1.0),
            "expected negative Fu's Fs on star phylogeny, got {:?}",
            ecoli.fus_fs
        );
        // Preset 1 (Tribolium 3-island archipelago): strong among-island AMOVA Phi_ST
        let tribolium = &digests[1];
        assert!(
            tribolium.amova_phi_st.is_some_and(|p| p > 0.35 && p <= 1.0),
            "expected substantial AMOVA Phi_ST on 3-island Tribolium, got {:?}",
            tribolium.amova_phi_st
        );
        if let (Some(pa), Some(pw)) = (tribolium.amova_pct_among, tribolium.amova_pct_within) {
            assert!((pa + pw - 100.0).abs() < 1e-6);
        }
    }

    #[test]
    fn ramos_onsins_r2_and_folded_sfs_match_analytical_cases() {
        // Case 1: Ideal star phylogeny (n=4, S=4, each tip carries 1 unique singleton -> k_hat=2.0, U=[1,1,1,1] -> R_2=0.0)
        let star = parse_sequence_alignment(
            ">S1|A\nCAAA\n>S2|A\nACAA\n>S3|A\nAACA\n>S4|A\nAAAC\n",
        )
        .expect("parse star");
        let star_sum = analyze_alignment("star", &star, GapHandling::CompleteDeletion).expect("star sum");
        let r2_star = star_sum.ramos_onsins_r2.expect("star R_2");
        assert!(r2_star.abs() < 1e-12, "expected R_2 == 0.0, got {r2_star}");
        assert_eq!(star_sum.folded_sfs, vec![(1, 4), (2, 0)]);

        // Case 2: Asymmetric divergence (3x AAAA + 1x AATT -> n=4, S=2, k_hat=1.0, U=[0,0,0,2] -> R_2 = sqrt(0.75)/2)
        let asym = parse_sequence_alignment(
            ">S1|A\nAAAA\n>S2|A\nAAAA\n>S3|A\nAAAA\n>S4|B\nAATT\n",
        )
        .expect("parse asym");
        let asym_sum = analyze_alignment("asym", &asym, GapHandling::CompleteDeletion).expect("asym sum");
        let r2_asym = asym_sum.ramos_onsins_r2.expect("asym R_2");
        let expected_r2 = 0.75_f64.sqrt() / 2.0;
        assert!(
            (r2_asym - expected_r2).abs() < 1e-12,
            "expected R_2 == {expected_r2}, got {r2_asym}"
        );
        assert_eq!(asym_sum.folded_sfs.iter().map(|(_, c)| *c).sum::<usize>(), asym_sum.segregating_sites_s);
    }

    #[test]
    fn ld_recombination_digest_matches_kelly_zns_hudson_kaplan_rm_and_walls_bq() {
        // Case 1: Complete linkage / no recombination (4 sequences, 4 perfectly linked biallelic sites)
        let linked = parse_sequence_alignment(
            ">S1|A\nAAAA\n>S2|A\nAAAA\n>S3|B\nCCCC\n>S4|B\nCCCC\n",
        )
        .expect("parse linked");
        let linked_sum = analyze_alignment("linked", &linked, GapHandling::CompleteDeletion)
            .expect("linked sum");
        let d_link = &linked_sum.ld_recombination_digest;
        assert_eq!(d_link.biallelic_informative_sites, 4);
        assert_eq!(d_link.hudson_kaplan_rm, 0);
        assert_eq!(d_link.incompatible_four_gamete_pairs, 0);
        assert!((d_link.kelly_zns.expect("Z_nS") - 1.0).abs() < 1e-12);
        assert!((d_link.walls_b.expect("Wall B") - 1.0).abs() < 1e-12);
        assert!((d_link.walls_q.expect("Wall Q") - 1.0).abs() < 1e-12);

        // Case 2: Exact four-gamete recombination between sites (1,2) and (3,4)
        let recomb = parse_sequence_alignment(
            ">S1|A\nAAAA\n>S2|A\nAAAA\n>S3|A\nAACC\n>S4|A\nAACC\n>S5|B\nCCAA\n>S6|B\nCCAA\n>S7|B\nCCCC\n>S8|B\nCCCC\n",
        )
        .expect("parse recomb");
        let recomb_sum = analyze_alignment("recomb", &recomb, GapHandling::CompleteDeletion)
            .expect("recomb sum");
        let d_rec = &recomb_sum.ld_recombination_digest;
        assert_eq!(d_rec.hudson_kaplan_rm, 1);
        assert_eq!(d_rec.incompatible_four_gamete_pairs, 4);
        assert!(d_rec.kelly_zns.expect("Z_nS") < 0.5);

        // Built-in presets JSON & CSV exports
        let builtin = compute_builtin_ld_digests(GapHandling::PairwiseDeletion).expect("builtin ld");
        assert_eq!(builtin.len(), 4);
        let json = export_ld_digests_json(&builtin).expect("ld json");
        let parsed: serde_json::Value = serde_json::from_str(&json).expect("valid ld json");
        assert_eq!(parsed.as_array().map(|a| a.len()), Some(4));
        let csv = export_ld_digests_csv(&builtin);
        assert_eq!(csv.lines().count(), 5);
        assert!(csv.contains("kelly_zns,mean_d_prime_abs,max_r_squared,hudson_kaplan_rm"));
    }
}
