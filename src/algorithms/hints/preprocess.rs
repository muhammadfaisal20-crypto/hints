//! 预处理模块
//!
//! 包含预处理相关的辅助函数

use ark_bls12_381::Bls12_381;
use ark_ec::{CurveGroup, VariableBaseMSM};
use ark_poly::Polynomial;
use ark_serialize::CanonicalSerialize;

use crate::core::kzg::UniversalParams;
use crate::core::types::*;
use crate::core::utils;
use ark_ff::Zero;

/// 预处理Q1贡献
///
/// 将来自各方的Q1贡献聚合成最终的Q1承诺向量
pub fn preprocess_q1_contributions(q1_contributions: &[Vec<G1>]) -> Vec<G1> {
    // q1_contributions is a list of per-party vectors (outer length = parties)
    // where each inner vec holds per-index G1 contributions (length = polynomial size).
    // We aggregate vertically: output[j] = sum_i q1_contributions[i][j].
    let num_parties = q1_contributions.len();
    if num_parties == 0 {
        return Vec::new();
    }

    // number of columns is determined by the first row; be robust if rows differ
    let num_indices = q1_contributions[0].len();
    let mut q1_coms: Vec<G1> = Vec::with_capacity(num_indices);

    for j in 0..num_indices {
        // start from the group identity (affine default)
        let mut sum = G1::default();
        for i in 0..num_parties {
            if let Some(row) = q1_contributions.get(i) {
                if let Some(elem) = row.get(j) {
                    sum = (sum + *elem).into();
                }
            }
        }
        q1_coms.push(sum);
    }

    q1_coms
}

/// 过滤并聚合元素
///
/// 根据位图过滤元素并将活跃元素聚合
pub fn filter_and_add(params: &UniversalParams<Bls12_381>, elements: &[G1], bitmap: &[F]) -> G1 {
    let mut com = get_zero_poly_com_g1(params);
    let len = std::cmp::min(bitmap.len(), elements.len());
    for i in 0..len {
        if bitmap[i] == F::from(1) {
            com = (com + elements[i]).into();
        }
    }
    com
}

/// 聚合所有G2元素
///
/// 将G2元素向量中的所有元素相加
pub fn add_all_g2(params: &UniversalParams<Bls12_381>, elements: &[G2]) -> G2 {
    let mut com = get_zero_poly_com_g2(params);
    for element in elements {
        com = (com + element).into();
    }
    com
}

/// 计算聚合公钥
///
/// 根据位图和拉格朗日多项式计算聚合公钥
pub fn compute_apk(pp: &ProverPreprocessing, bitmap: &[F], cache: &Cache, r: &F) -> G1 {
    // Build exponent vector (L_i(r) * bitmap[i]) using helper
    let exponents = build_apk_exponents(pp, bitmap, cache, r);

    // Diagnostic: ensure lengths match and print brief summaries
    assert_eq!(
        pp.pks.len(),
        exponents.len(),
        "pp.pks and exps length mismatch in compute_apk"
    );
    // eprintln!(
    //     "DEBUG compute_apk: pks.len={} exps.len={} first_exp={:?} last_exp={:?}",
    //     pp.pks.len(),
    //     exponents.len(),
    //     exponents.first(),
    //     exponents.last()
    // );

    // Print element-wise mapping between public keys and exponents to detect
    // ordering/length mismatches during aggregation. Show a short hex-like
    // fingerprint for each affine point to keep output readable.
    for i in 0..pp.pks.len() {
        // Serialize a short fingerprint of the G1 affine to help compare ordering
        let mut buf = Vec::new();
        if let Ok(()) = pp.pks[i].serialize_compressed(&mut buf) {
            // take first 8 bytes as a small fingerprint
            let fp = if buf.len() >= 8 {
                &buf[..8]
            } else {
                &buf[..buf.len()]
            };
            // eprintln!(
            //     "DEBUG compute_apk: idx={} pk_fp={:02x?} exp={:?}",
            //     i, fp, exponents[i]
            // );
        } else {
            // eprintln!(
            //     "DEBUG compute_apk: idx={} pk_fp=<serfail> exp={:?}",
            //     i, exponents[i]
            // );
        }
    }

    <<Bls12_381 as ark_ec::pairing::Pairing>::G1 as VariableBaseMSM>::msm(
        &pp.pks[..],
        &exponents[..],
    )
    .unwrap()
    .into_affine()
}

// Build the exponent vector used when computing apk (L_i(0) values for active indices)
pub fn build_apk_exponents(pp: &ProverPreprocessing, bitmap: &[F], cache: &Cache, r: &F) -> Vec<F> {
    let mut exps: Vec<F> = Vec::with_capacity(pp.pks.len());
    // println!("DEBUG build_apk_exponents: pp.pks.len = {}", pp.pks.len());
    for i in 0..pp.pks.len() {
        // Try to use cached lagrange polynomial; if missing or degenerate
        // (e.g. zero/placeholder used in tests), fall back to computing
        // L_i(x) on-demand to avoid returning all-zero exponents.
        let lir = if i < cache.lagrange_polynomials.len() {
            let poly = &cache.lagrange_polynomials[i];
            // If the cached polynomial looks degenerate (constant zero or degree 0),
            // compute the true lagrange polynomial for this index.
            if poly.coeffs.len() <= 1 && poly.coeffs.iter().all(|c| c.is_zero()) {
                utils::lagrange_poly(pp.n.get(), i).evaluate(r)
            } else {
                poly.evaluate(r)
            }
        } else {
            utils::lagrange_poly(pp.n.get(), i).evaluate(r)
        };
        // concise debug per few indices to reduce noise
        if i < 3 || i + 3 >= pp.pks.len() {
            // println!("DEBUG build_apk_exponents: i={} L_i(r)={:?}", i, lir);
        } else if i == 3 {
            // println!("DEBUG build_apk_exponents: ... (skipping middle indices) ...");
        }
        let bit = if i < bitmap.len() {
            bitmap[i]
        } else {
            F::from(0u128)
        };
        exps.push(lir * bit);
    }
    exps
}

/// 获取零多项式在G1上的承诺
fn get_zero_poly_com_g1(params: &UniversalParams<Bls12_381>) -> G1 {
    let zero_poly = crate::core::utils::compute_constant_poly(&F::from(0));
    Kzg::commit_g1(params, &zero_poly).unwrap()
}

/// 获取零多项式在G2上的承诺
fn get_zero_poly_com_g2(params: &UniversalParams<Bls12_381>) -> G2 {
    let zero_poly = crate::core::utils::compute_constant_poly(&F::from(0));
    Kzg::commit_g2(params, &zero_poly).unwrap()
}
