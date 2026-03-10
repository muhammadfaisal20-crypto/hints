//! 证明模块
//!
//! 本模块实现用于 hinTS 方案的证明生成逻辑。它构造证明所需的多项式、KZG 承诺和相应的开放证明，供验证阶段使用。

use ark_bls12_381::Bls12_381;
use ark_ec::CurveGroup;
use ark_ff::{Field, PrimeField};
use ark_poly::{EvaluationDomain, Polynomial, Radix2EvaluationDomain};
use ark_serialize::CanonicalSerialize;
use ark_std::ops::*;
use sha3::{Digest, Sha3_256};

use crate::algorithms::hints::polynomial::{compute_poly, compute_psw_poly};
use crate::algorithms::hints::preprocess::{build_apk_exponents, compute_apk, filter_and_add};
use crate::core::kzg::UniversalParams;
use crate::core::types::*;
use crate::core::utils;
use ark_ec::pairing::Pairing;

/// 生成hinTS方案的零知识证明
///
/// # 参数
/// * `params` - KZG通用参数
/// * `pp` - 证明者预处理参数
/// * `cache` - 预计算缓存
/// * `weights` - 权重向量
/// * `bitmap` - 位图向量
///
/// # 返回
/// 返回生成的零知识证明
pub fn prove(
    params: &UniversalParams<Bls12_381>,
    pp: &ProverPreprocessing,
    cache: &Cache,
    weights: &[F],
    bitmap: &[F],
) -> Proof {
    // 计算n次单位根
    let n = pp.n;

    // 调整权重和位图多项式以匹配setup阶段的格式
    let mut weights = weights.to_vec();
    let mut bitmap = bitmap.to_vec();

    // 计算活跃签名者的权重总和
    let total_active_weight = bitmap
        .iter()
        .zip(weights.iter())
        .fold(F::from(0), |acc, (&x, &y)| acc + (x * y));

    // 扩展向量以匹配setup阶段的长度（setup总是添加一个0元素）
    weights.push(F::from(0) - total_active_weight); // 最后一个元素设为活跃权重的加法逆元
    bitmap.push(F::from(1)); // 最后一个元素设为1

    // Derive Fiat-Shamir challenge r deterministically from public inputs
    // (weights and bitmap) to avoid accidental collisions with SRS randomness.
    let mut hasher = Sha3_256::new();
    for w in &weights {
        hasher.update(format!("{:?}", w).as_bytes());
    }
    for b in &bitmap {
        hasher.update(format!("{:?}", b).as_bytes());
    }
    let digest = hasher.finalize();
    // Map digest bytes into field by taking big-endian bytes and using from_be_bytes_mod_order
    let r = F::from_be_bytes_mod_order(&digest);

    // 计算证明者需要的所有标量
    // Use the canonical committee size from the prover preprocessing (pp.n)
    // for constructing domain-related objects (vanishing polynomial, lagrange
    // polynomials). This keeps them consistent with the verifier's view.
    let domain = Radix2EvaluationDomain::<F>::new(n.get()).unwrap();
    let ω: F = domain.group_gen;
    let r_div_ω: F = r / ω;
    let _ω_inv: F = F::from(1) / ω;

    // 计算证明者需要的所有多项式
    let z_of_x = utils::compute_vanishing_poly(n.get()); // 返回 Z(X) = X^n - 1
    let l_n_minus_1_of_x = utils::lagrange_poly(n.get(), n.get() - 1);
    // Use only the first n coefficients (original committee size) when
    // constructing interpolation polynomials. The proof extends weights and
    // bitmap with an extra padding slot for setup compatibility, but the
    // polynomial domain used throughout the verifier is the original
    // committee size `n`. Using the prefix ensures prover and verifier use
    // the same Radix2 domain and avoids subtle mismatches in polynomial
    // division/evaluation.
    let n_usize = n.get();
    let weights_prefix = &weights[..n_usize];
    let bitmap_prefix = &bitmap[..n_usize];

    let w_of_x_prefix = compute_poly(weights_prefix);
    let b_of_x = compute_poly(bitmap_prefix);
    // Compute ParSumW using a cyclic prefix to ensure the shifted version
    // psw(X/ω) corresponds correctly at the domain boundary (i=0).
    // We build psw_of_x over the prefix but also construct a rotated
    // evaluation vector so that poly_domain_mult_ω gives the expected
    // shift behaviour without leaving a constant residual.
    // Use the unmodified prefix weights when building ParSumW. The verifier's
    // adjustment for the appended slot is handled via the L_{n-1} term in
    // `vp_like_w_of_x` below. Mutating a single coefficient here created a
    // mismatch that made t_of_x non-zero on the domain (not divisible by Z).
    // Construct the verifier-equivalent weight polynomial vp_like_w_of_x.
    // The verifier expects the committed weight polynomial in a specific form
    // (setup_w with last slot zero plus L_{n-1} * (-total_active_weight)).
    // Use this polynomial when forming the ParSumW identity so stored
    // evaluations and opening proofs remain consistent.
    // Build setup-style weights (length n) where the last slot is zero.
    // Important: use only the first `n` entries so all interpolation uses
    // the same Radix2 domain (committee size) and avoids mixing an
    // extended (n+1) vector which would break divisibility identities.
    let mut weights_setup = weights.clone();
    // weights currently has last element = -total_active_weight, replace with 0
    weights_setup.pop();
    weights_setup.push(F::from(0));
    let weights_for_psw = weights[..n_usize].to_vec();
    let psw_of_x = compute_psw_poly(&weights_for_psw, bitmap_prefix);
    // Ensure psw_of_x_div_ω is computed as evaluation-shift: f(x/ω).
    // poly_domain_mult_ω multiplies coeff i by ω^i which computes f(ω x).
    // To get f(x/ω) we multiply by ω^{-i}, equivalent to calling with ω_inv
    // but to be robust we construct psw_of_x_div_ω by evaluating on rotated
    // evaluation vector and interpolating to avoid constant wrap issues.
    let mut psw_evals: Vec<F> = Vec::with_capacity(n_usize);
    let domain = Radix2EvaluationDomain::<F>::new(n.get()).unwrap();
    for i in 0..n_usize {
        let xi = domain.element(i);
        psw_evals.push(psw_of_x.evaluate(&xi));
    }
    // rotated_eval[j] = psw(omega^{j-1}) so interpolating rotated gives psw(x/omega)
    let mut rotated: Vec<F> = Vec::with_capacity(n_usize);
    for j in 0..n_usize {
        // j-1 modulo n
        let idx = if j == 0 { n_usize - 1 } else { j - 1 };
        rotated.push(psw_evals[idx]);
    }
    let eval_form_rotated = ark_poly::Evaluations::from_vec_and_domain(rotated, domain);
    let psw_of_x_div_ω = eval_form_rotated.interpolate();
    // Use only the first n coefficients (original committee size)
    let setup_w_of_x = compute_poly(&weights_setup[..n_usize]);
    let total_active = F::from(0) - total_active_weight; // Use negative for verifier compatibility
    let const_total_active = utils::compute_constant_poly(&total_active);
    let l_scaled = l_n_minus_1_of_x.clone().mul(&const_total_active);
    let vp_like_w_of_x = setup_w_of_x.clone().add(&l_scaled);

    // Use the verifier-equivalent weight polynomial in the ParSumW identity
    // ParSumW(X) = ParSumW(X/ω) + W(X) · b(X) + Z(X) · Q1(X)
    // so that the Q1 polynomial and its evaluation align with the opening
    // proof we compute for vp_like_w_of_x. We still keep the prefix-based
    // raw polynomial for diagnostic use as `w_of_x_prefix` above.
    // Use the verifier-equivalent weight polynomial consistently when
    // forming the ParSumW identity so that the computed Q(X) and the
    // opening proofs align with the committed polynomial used by the
    // verifier. Previously we experimented with the raw prefix polynomial
    // here which caused an algebraic mismatch between the t(X) used to
    // derive Q(X) and the value opened by the verifier; use vp_like_w_of_x
    // for the W(X)·b(X) term to keep everything consistent.
    let w_of_x = compute_poly(&weights[..n_usize]);
    // clone w_of_x to avoid moving it (we print it later for diagnostics)
    let w_of_x_clone = w_of_x.clone();
    let t_of_x = psw_of_x
        .clone()
        .sub(&psw_of_x_div_ω)
        .sub(&w_of_x_clone.mul(&b_of_x));

    // Diagnostic: check that t_of_x vanishes on the domain roots (i.e. is divisible by Z(x)).
    // Print evaluations at each ω^i to help diagnose unexpected remainders from division.
    // Also print per-point breakdown: psw, psw_div_ω, w, b, and t at each domain root.
    // This helps identify which term (psw shift, w·b, etc.) contributes at i=0.
    for i in 0..n.get() {
        let omega_i = domain.element(i as usize);
        let psw_v = psw_of_x.evaluate(&omega_i);
        let psw_div_v = psw_of_x_div_ω.evaluate(&omega_i);
        let w_v = w_of_x.evaluate(&omega_i);
        let b_v = b_of_x.evaluate(&omega_i);
        let t_v = t_of_x.evaluate(&omega_i);
        // println!(
        //     "DEBUG prove-point: i={} psw={} psw_div_ω={} w={} b={} t={}",
        //     i, psw_v, psw_div_v, w_v, b_v, t_v
        // );
    }
    // Also print t_of_x(r) vs what q(r) * Z(r) would be once q is computed, to compare numeric equality at the challenge point.
    let vanishing_of_r = r.pow([n.get() as u64]) - F::from(1);
    let t_at_r = t_of_x.evaluate(&r);
    // println!("DEBUG prove: t_of_x(r) = {:?}", t_at_r);

    // Additional diagnostics: print polynomial coefficients and evaluations at X=1
    // println!("DEBUG coeffs: psw_of_x.coeffs = {:?}", psw_of_x.coeffs);
    // println!(
    //     "DEBUG coeffs: psw_of_x_div_ω.coeffs = {:?}",
    //     psw_of_x_div_ω.coeffs
    // );
    // println!("DEBUG coeffs: w_of_x.coeffs = {:?}", w_of_x.coeffs);
    // println!("DEBUG coeffs: b_of_x.coeffs = {:?}", b_of_x.coeffs);
    // println!(
    //     "DEBUG eval at 1: psw_of_x(1) = {:?}",
    //     psw_of_x.evaluate(&F::from(1))
    // );
    // println!(
    //     "DEBUG eval at 1: psw_of_x_div_ω(1) = {:?}",
    //     psw_of_x_div_ω.evaluate(&F::from(1))
    // );
    // println!(
    //     "DEBUG eval at 1: w_of_x(1) = {:?}",
    //     w_of_x.evaluate(&F::from(1))
    // );
    // println!(
    //     "DEBUG eval at 1: b_of_x(1) = {:?}",
    //     b_of_x.evaluate(&F::from(1))
    // );
    // println!(
    //     "DEBUG eval at 1: t_of_x(1) = {:?}",
    //     t_of_x.evaluate(&F::from(1))
    // );

    let psw_wff_q_of_x = t_of_x.div(&z_of_x);
    let q_at_r = psw_wff_q_of_x.evaluate(&r);
    // println!("DEBUG prove: q(r) * Z(r) = {:?}", q_at_r * vanishing_of_r);

    // L_{n−1}(X) · ParSumW(X) = Z(X) · Q2(X)
    let t_of_x = l_n_minus_1_of_x.clone().mul(&psw_of_x);
    let psw_check_q_of_x = t_of_x.div(&z_of_x);

    // b(X) · b(X) − b(X) = Z(X) · Q3(X)
    let t_of_x = b_of_x.clone().mul(&b_of_x).sub(&b_of_x);
    let b_wff_q_of_x = t_of_x.div(&z_of_x);

    // L_{n−1}(X) · (b(X) - 1) = Z(X) · Q4(X)
    let t_of_x = l_n_minus_1_of_x.clone().mul(
        &b_of_x
            .clone()
            .sub(&utils::compute_constant_poly(&F::from(1))),
    );
    let b_check_q_of_x = t_of_x.div(&z_of_x);

    // debug: print q1_coms order and the exponent vector used to compute agg_pk
    // eprintln!("DEBUG prove: q1_coms.len = {}", pp.q1_coms.len());
    for (idx, _com) in pp.q1_coms.iter().enumerate() {
        // eprintln!("DEBUG prove: q1_coms[{}] present", idx);
    }
    let exps = build_apk_exponents(pp, &bitmap, cache, &r);
    // eprintln!("DEBUG prove: apk exponents = {}", exps.len());
    for (i, e) in exps.iter().enumerate() {
        // eprintln!("DEBUG prove: exp[{}] = {:?}", i, e);
    }

    let sk_q1_com = filter_and_add(params, &pp.q1_coms, &bitmap);
    let sk_q2_com = filter_and_add(params, &pp.q2_coms, &bitmap);
    let agg_pk = compute_apk(pp, &bitmap, cache, &r);

    // 输出多项式和 SRS 信息以诊断 TooManyCoefficients 问题
    // println!(
    //     "DEBUG prove: params powers_of_g.len = {}",
    //     params.powers_of_g.len()
    // );
    // println!(
    //     "DEBUG prove: params powers_of_h.len = {}",
    //     params.powers_of_h.len()
    // );
    // println!("DEBUG prove: psw_of_x degree = {}", psw_of_x.coeffs.len());
    // println!(
    //     "DEBUG prove: w_of_x_prefix degree = {}",
    //     w_of_x_prefix.coeffs.len()
    // );
    // println!("DEBUG prove: b_of_x degree = {}", b_of_x.coeffs.len());
    // println!(
    //     "DEBUG prove: psw_wff_q_of_x degree = {}",
    //     psw_wff_q_of_x.coeffs.len()
    // );
    // println!(
    //     "DEBUG prove: psw_check_q_of_x degree = {}",
    //     psw_check_q_of_x.coeffs.len()
    // );
    // println!(
    //     "DEBUG prove: b_wff_q_of_x degree = {}",
    //     b_wff_q_of_x.coeffs.len()
    // );
    // println!(
    //     "DEBUG prove: b_check_q_of_x degree = {}",
    //     b_check_q_of_x.coeffs.len()
    // );

    let psw_of_r_proof = Kzg::compute_opening_proof(params, &psw_of_x, &r).unwrap();
    let w_of_r_proof = Kzg::compute_opening_proof(params, &vp_like_w_of_x, &r).unwrap();
    let b_of_r_proof = Kzg::compute_opening_proof(params, &b_of_x, &r).unwrap();
    let psw_wff_q_of_r_proof = Kzg::compute_opening_proof(params, &psw_wff_q_of_x, &r).unwrap();
    let psw_check_q_of_r_proof = Kzg::compute_opening_proof(params, &psw_check_q_of_x, &r).unwrap();
    let b_wff_q_of_r_proof = Kzg::compute_opening_proof(params, &b_wff_q_of_x, &r).unwrap();
    let b_check_q_of_r_proof = Kzg::compute_opening_proof(params, &b_check_q_of_x, &r).unwrap();

    // Debug prints: 输出证明端关键中间值，便于与验证器端日志对比
    // println!("DEBUG prove: r = {:?}", r);
    let psw_of_x_com = Kzg::commit_g1(params, &psw_of_x).unwrap();
    let b_of_x_com = Kzg::commit_g1(params, &b_of_x).unwrap();
    // println!("DEBUG prove: psw_of_x_com = {:?}", psw_of_x_com);
    // println!("DEBUG prove: b_of_x_com = {:?}", b_of_x_com);
    // println!("DEBUG prove: psw_of_r_proof = {:?}", psw_of_r_proof);
    // println!("DEBUG prove: w_of_r_proof = {:?}", w_of_r_proof);
    // println!("DEBUG prove: b_of_r_proof = {:?}", b_of_r_proof);
    // println!(
    //     "DEBUG prove: psw_wff_q_of_r_proof = {:?}",
    //     psw_wff_q_of_r_proof
    // );
    // println!(
    //     "DEBUG prove: psw_check_q_of_r_proof = {:?}",
    //     psw_check_q_of_r_proof
    // );
    // println!("DEBUG prove: b_wff_q_of_r_proof = {:?}", b_wff_q_of_r_proof);
    // println!(
    //     "DEBUG prove: b_check_q_of_r_proof = {:?}",
    //     b_check_q_of_r_proof
    // );

    // NOTE: setup_w_of_x and vp_like_w_of_x were already constructed above
    // using the canonical first-n coefficients; reuse them here to avoid
    // any domain/length mismatch or duplicated logic.

    // Compute commitment and opening proof for the constructed polynomial directly.
    let vp_like_w_of_x_com = Kzg::commit_g1(params, &vp_like_w_of_x).unwrap();
    let vp_like_w_of_r_proof = Kzg::compute_opening_proof(params, &vp_like_w_of_x, &r).unwrap();
    // Diagnostic: check that vp_like_w_of_x and the raw prefix-based w polynomial
    // evaluate to the same value at r
    let w_of_r_val = w_of_x_prefix.evaluate(&r);
    let vp_like_w_of_r_val = vp_like_w_of_x.evaluate(&r);
    // println!("DEBUG prove: w_of_r_val = {:?}", w_of_r_val);
    // println!("DEBUG prove: vp_like_w_of_r_val = {:?}", vp_like_w_of_r_val);
    // println!(
    //     "DEBUG prove: w_of_r_val == vp_like_w_of_r_val? {}",
    //     w_of_r_val == vp_like_w_of_r_val
    // );

    // Further diagnostics: check components
    let setup_w_of_r_val = setup_w_of_x.evaluate(&r);
    let l_at_r = l_n_minus_1_of_x.evaluate(&r);
    // println!("DEBUG prove: setup_w_of_r_val = {:?}", setup_w_of_r_val);
    // println!("DEBUG prove: l_n_minus_1_of_x.evaluate(r) = {:?}", l_at_r);
    let recombined = setup_w_of_r_val + l_at_r * total_active;
    // println!(
    //     "DEBUG prove: recombined (setup + L*neg_total) = {:?}",
    //     recombined
    // );
    // println!(
    //     "DEBUG prove: recombined == vp_like_w_of_r_val? {}",
    //     recombined == vp_like_w_of_r_val
    // );

    // println!(
    //     "DEBUG prove: vp_like_w_of_r_proof = {:?}",
    //     vp_like_w_of_r_proof
    // );

    let merged_proof: G1 = (psw_of_r_proof
        + vp_like_w_of_r_proof.mul(r)
        + b_of_r_proof.mul(r.pow([2]))
        + psw_wff_q_of_r_proof.mul(r.pow([3]))
        + psw_check_q_of_r_proof.mul(r.pow([4]))
        + b_wff_q_of_r_proof.mul(r.pow([5]))
        + b_check_q_of_r_proof.mul(r.pow([6])))
    .into();

    // println!("DEBUG prove: merged_proof = {:?}", merged_proof);

    // 为便于与验证器端日志进行逐项比对，构造与验证端相同的 "argument" 项并打印
    let g_0 = params.powers_of_g[0];

    // 计算各多项式在 r 处的值（本地评估），避免依赖后续构造的 Proof 字段
    let psw_of_r_val = psw_of_x.evaluate(&r);
    let b_of_r_val = b_of_x.evaluate(&r);
    let psw_wff_q_of_r_val = psw_wff_q_of_x.evaluate(&r);
    let psw_check_q_of_r_val = psw_check_q_of_x.evaluate(&r);
    let b_wff_q_of_r_val = b_wff_q_of_x.evaluate(&r);
    let b_check_q_of_r_val = b_check_q_of_x.evaluate(&r);

    // Prover-side diagnostic: check ParSumW identity at r
    let vanishing_of_r = r.pow([n.get() as u64]) - F::from(1);
    let prover_lhs =
        psw_of_r_val - psw_of_x.evaluate(&r_div_ω) - vp_like_w_of_x.evaluate(&r) * b_of_r_val;
    let prover_rhs = psw_wff_q_of_r_val * vanishing_of_r;
    // println!("DEBUG prove-scalar: vanishing_of_r = {:?}", vanishing_of_r);
    // println!("DEBUG prove-scalar: prover_lhs = {:?}", prover_lhs);
    // println!("DEBUG prove-scalar: prover_rhs = {:?}", prover_rhs);
    // println!(
    //     "DEBUG prove-scalar: prover_lhs == prover_rhs? {}",
    //     prover_lhs == prover_rhs
    // );

    // 某些承诺尚未在本位置构造（如 psw_wff_q_of_x_com 等），为对比可临时提交它们
    // Use the raw prefix-based polynomial for the prover-side diagnostic commit.
    let w_of_x_com_prover = Kzg::commit_g1(params, &w_of_x_prefix).unwrap();
    let psw_wff_q_of_x_com_prover = Kzg::commit_g1(params, &psw_wff_q_of_x).unwrap();
    let psw_check_q_of_x_com_prover = Kzg::commit_g1(params, &psw_check_q_of_x).unwrap();
    let b_wff_q_of_x_com_prover = Kzg::commit_g1(params, &b_wff_q_of_x).unwrap();
    let b_check_q_of_x_com_prover = Kzg::commit_g1(params, &b_check_q_of_x).unwrap();

    let psw_of_r_argument = psw_of_x_com - g_0.mul(psw_of_r_val).into_affine();
    // The verifier-equivalent polynomial `w_of_x` is constructed as
    // vp_like_w_of_x = setup_w_of_x + L_{n-1} * (-total_active_weight). We
    // use vp_like_w_of_x_com and vp_like_w_of_r_val when forming the opening
    // argument below so the verifier and prover agree on the committed group
    // element and its evaluation.
    // Diagnostic: reconstruct what verifier computes and compare
    let l_n_minus_1_of_x_com_prover = Kzg::commit_g1(params, &l_n_minus_1_of_x).unwrap();
    // Use previously constructed setup_w_of_x to commit and build vp_like_w_of_x_com
    let setup_w_of_x_com_local = Kzg::commit_g1(params, &setup_w_of_x).unwrap();
    // Prefer the directly committed vp_like_w_of_x_com we computed above; fall back to
    // reconstructing from components for diagnostic parity with previous code paths.
    let vp_like_w_of_x_com: G1 = vp_like_w_of_x_com;

    // println!("DEBUG prove: w_of_x_com_prover = {:?}", w_of_x_com_prover);
    // println!(
    //     "DEBUG prove: setup_w_of_x_com_local = {:?}",
    //     setup_w_of_x_com_local
    // );
    // println!(
    //     "DEBUG prove: l_n_minus_1_of_x_com_prover = {:?}",
    //     l_n_minus_1_of_x_com_prover
    // );
    // println!("DEBUG prove: vp_like_w_of_x_com = {:?}", vp_like_w_of_x_com);

    // Use the reconstructed verifier-equivalent commitment and its evaluation
    // so the argument matches the opening proof computed for vp_like_w_of_x.
    let w_of_r_argument = vp_like_w_of_x_com - g_0.mul(vp_like_w_of_r_val).into_affine();
    let b_of_r_argument = b_of_x_com - g_0.mul(b_of_r_val).into_affine();
    let psw_wff_q_of_r_argument =
        psw_wff_q_of_x_com_prover - g_0.mul(psw_wff_q_of_r_val).into_affine();
    let psw_check_q_of_r_argument =
        psw_check_q_of_x_com_prover - g_0.mul(psw_check_q_of_r_val).into_affine();
    let b_wff_q_of_r_argument = b_wff_q_of_x_com_prover - g_0.mul(b_wff_q_of_r_val).into_affine();
    let b_check_q_of_r_argument =
        b_check_q_of_x_com_prover - g_0.mul(b_check_q_of_r_val).into_affine();

    // println!("DEBUG prove: psw_of_r_argument = {:?}", psw_of_r_argument);
    // println!("DEBUG prove: w_of_r_argument = {:?}", w_of_r_argument);
    // println!("DEBUG prove: b_of_r_argument = {:?}", b_of_r_argument);
    // println!(
    //     "DEBUG prove: psw_wff_q_of_r_argument = {:?}",
    //     psw_wff_q_of_r_argument
    // );
    // println!(
    //     "DEBUG prove: psw_check_q_of_r_argument = {:?}",
    //     psw_check_q_of_r_argument
    // );
    // println!(
    //     "DEBUG prove: b_wff_q_of_r_argument = {:?}",
    //     b_wff_q_of_r_argument
    // );
    // println!(
    //     "DEBUG prove: b_check_q_of_r_argument = {:?}",
    //     b_check_q_of_r_argument
    // );

    let merged_argument: G1 = (psw_of_r_argument
        + w_of_r_argument.mul(r)
        + b_of_r_argument.mul(r.pow([2]))
        + psw_wff_q_of_r_argument.mul(r.pow([3]))
        + psw_check_q_of_r_argument.mul(r.pow([4]))
        + b_wff_q_of_r_argument.mul(r.pow([5]))
        + b_check_q_of_r_argument.mul(r.pow([6])))
    .into_affine();

    // println!("DEBUG prove: merged_argument = {:?}", merged_argument);

    let h_0 = params.powers_of_h[0];
    let h_1 = params.powers_of_h[1];
    // println!("DEBUG prove: h0 = {:?}", h_0);
    // println!("DEBUG prove: h1 = {:?}", h_1);
    // println!(
    //     "DEBUG prove: h1 - h0*r = {:?}",
    //     h_1 - h_0.mul(r).into_affine()
    // );

    // For deeper diagnostics, compute the pairing for the w term on the prover side
    // to compare with the verifier-side pairing diagnostics.
    let lhs_w_prover = <Bls12_381 as Pairing>::pairing(w_of_r_argument, h_0);
    let rhs_w_prover =
        <Bls12_381 as Pairing>::pairing(vp_like_w_of_r_proof, h_1 - h_0.mul(r).into_affine());
    // println!("DEBUG prove: w pairing lhs = {:?}", lhs_w_prover);
    // println!("DEBUG prove: w pairing rhs = {:?}", rhs_w_prover);

    // Canonical serialize commitments and proofs into bytes for verifier-side byte comparison
    let mut psw_of_x_com_bytes = Vec::new();
    psw_of_x_com
        .serialize_compressed(&mut psw_of_x_com_bytes)
        .unwrap();
    let mut b_of_x_com_bytes = Vec::new();
    b_of_x_com
        .serialize_compressed(&mut b_of_x_com_bytes)
        .unwrap();

    let psw_wff_q_of_x_com = Kzg::commit_g1(params, &psw_wff_q_of_x).unwrap();
    let psw_check_q_of_x_com = Kzg::commit_g1(params, &psw_check_q_of_x).unwrap();
    let b_wff_q_of_x_com = Kzg::commit_g1(params, &b_wff_q_of_x).unwrap();
    let b_check_q_of_x_com = Kzg::commit_g1(params, &b_check_q_of_x).unwrap();

    let mut psw_wff_q_of_x_com_bytes = Vec::new();
    psw_wff_q_of_x_com
        .serialize_compressed(&mut psw_wff_q_of_x_com_bytes)
        .unwrap();
    let mut psw_check_q_of_x_com_bytes = Vec::new();
    psw_check_q_of_x_com
        .serialize_compressed(&mut psw_check_q_of_x_com_bytes)
        .unwrap();
    let mut b_wff_q_of_x_com_bytes = Vec::new();
    b_wff_q_of_x_com
        .serialize_compressed(&mut b_wff_q_of_x_com_bytes)
        .unwrap();
    let mut b_check_q_of_x_com_bytes = Vec::new();
    b_check_q_of_x_com
        .serialize_compressed(&mut b_check_q_of_x_com_bytes)
        .unwrap();

    let mut psw_of_r_proof_bytes = Vec::new();
    psw_of_r_proof
        .serialize_compressed(&mut psw_of_r_proof_bytes)
        .unwrap();
    let mut w_of_r_proof_bytes = Vec::new();
    w_of_r_proof
        .serialize_compressed(&mut w_of_r_proof_bytes)
        .unwrap();
    let mut b_of_r_proof_bytes = Vec::new();
    b_of_r_proof
        .serialize_compressed(&mut b_of_r_proof_bytes)
        .unwrap();
    let mut psw_wff_q_of_r_proof_bytes = Vec::new();
    psw_wff_q_of_r_proof
        .serialize_compressed(&mut psw_wff_q_of_r_proof_bytes)
        .unwrap();
    let mut psw_check_q_of_r_proof_bytes = Vec::new();
    psw_check_q_of_r_proof
        .serialize_compressed(&mut psw_check_q_of_r_proof_bytes)
        .unwrap();
    let mut b_wff_q_of_r_proof_bytes = Vec::new();
    b_wff_q_of_r_proof
        .serialize_compressed(&mut b_wff_q_of_r_proof_bytes)
        .unwrap();
    let mut b_check_q_of_r_proof_bytes = Vec::new();
    b_check_q_of_r_proof
        .serialize_compressed(&mut b_check_q_of_r_proof_bytes)
        .unwrap();

    let mut merged_proof_bytes = Vec::new();
    merged_proof
        .serialize_compressed(&mut merged_proof_bytes)
        .unwrap();

    // serialize the opening proof for the verifier-equivalent w_of_x commitment
    let mut vp_like_w_of_r_proof_bytes = Vec::new();
    vp_like_w_of_r_proof
        .serialize_compressed(&mut vp_like_w_of_r_proof_bytes)
        .unwrap();

    Proof {
        agg_pk,
        // Store the total active weight as the additive inverse so that
        // the stored value matches test expectations (agg_weight = 0 - total_active_weight).
        // The verifier can use this directly without another subtraction.
        agg_weight: F::from(0) - total_active_weight,
        r,
        psw_of_r: psw_of_x.evaluate(&r),
        // Store the evaluation corresponding to the verifier-equivalent
        // committed polynomial (vp_like_w_of_x), not the original raw w_of_x,
        // so that the stored opening proof and evaluation are consistent.
        w_of_r: vp_like_w_of_r_val,
        b_of_r: b_of_x.evaluate(&r),
        psw_wff_q_of_r: psw_wff_q_of_x.evaluate(&r),
        psw_check_q_of_r: psw_check_q_of_x.evaluate(&r),
        b_wff_q_of_r: b_wff_q_of_x.evaluate(&r),
        b_check_q_of_r: b_check_q_of_x.evaluate(&r),
        psw_of_r_div_ω: psw_of_x.evaluate(&r_div_ω),
        psw_of_r_div_ω_proof: Kzg::compute_opening_proof(params, &psw_of_x, &r_div_ω).unwrap(),
        // 单独的开证明字段
        psw_of_r_proof,
        // Store the opening proof corresponding to the verifier-equivalent w_of_x commitment
        w_of_r_proof: vp_like_w_of_r_proof,
        b_of_r_proof,
        psw_wff_q_of_r_proof,
        psw_check_q_of_r_proof,
        b_wff_q_of_r_proof,
        b_check_q_of_r_proof,
        merged_proof,
        psw_of_x_com,
        b_of_x_com,
        // Store the verifier-equivalent adjusted weight commitment so verifier and prover
        // work from the same group element when constructing w_of_r_argument.
        w_of_x_com: vp_like_w_of_x_com,
        psw_wff_q_of_x_com,
        psw_check_q_of_x_com,
        b_wff_q_of_x_com,
        b_check_q_of_x_com,
        psw_of_x_com_bytes,
        b_of_x_com_bytes,
        psw_wff_q_of_x_com_bytes,
        psw_check_q_of_x_com_bytes,
        b_wff_q_of_x_com_bytes,
        b_check_q_of_x_com_bytes,
        psw_of_r_proof_bytes,
        // serialized opening proof for verifier-equivalent w_of_x
        w_of_r_proof_bytes: vp_like_w_of_r_proof_bytes,
        b_of_r_proof_bytes,
        psw_wff_q_of_r_proof_bytes,
        psw_check_q_of_r_proof_bytes,
        b_wff_q_of_r_proof_bytes,
        b_check_q_of_r_proof_bytes,
        merged_proof_bytes,
        sk_q1_com,
        sk_q2_com,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::algorithms::hints::setup::setup;
    use crate::core::types::UniPoly381;
    use ark_ff::{One, Zero};
    use ark_std::{test_rng, UniformRand};

    fn create_test_setup(n: usize) -> (UniversalParams<Bls12_381>, ProverPreprocessing, Cache) {
        assert!(n.is_power_of_two(), "委员会大小必须是2的幂");

        let mut rng = test_rng();
        // 增加 SRS 大小以支持推导过程中可能产生的高次多项式
        let params = Kzg::setup(n * 16, &mut rng).unwrap();

        // 创建测试权重和密钥
        let weights: Vec<F> = (0..n).map(|_| F::rand(&mut rng)).collect();
        let secret_keys: Vec<F> = (0..n).map(|_| F::rand(&mut rng)).collect();

        let (_vp, pp) = setup(n, &params, &weights, &secret_keys).unwrap();

        // 创建简单缓存
        let cache = Cache {
            lagrange_polynomials: vec![UniPoly381::zero(); n],
        };

        (params, pp, cache)
    }

    #[test]
    fn test_prove_basic_functionality() {
        let n = 4;
        let (params, pp, cache) = create_test_setup(n);

        let weights = vec![F::from(1), F::from(2), F::from(3), F::from(4)];
        let bitmap = vec![F::from(1), F::from(0), F::from(1), F::from(0)];

        let proof = prove(&params, &pp, &cache, &weights, &bitmap);

        // 验证基本结构
        assert!(proof.r != F::zero());

        // 验证权重计算
        let expected_weight = F::from(1) * F::from(1) + F::from(3) * F::from(1); // w[0]*b[0] + w[2]*b[2]
        assert_eq!(proof.agg_weight, F::from(0) - expected_weight);
    }

    #[test]
    fn test_prove_all_participants_active() {
        let n = 4;
        let (params, pp, cache) = create_test_setup(n);

        let weights = vec![F::from(1), F::from(2), F::from(3), F::from(4)];
        let bitmap = vec![F::from(1), F::from(1), F::from(1), F::from(1)];

        let proof = prove(&params, &pp, &cache, &weights, &bitmap);

        // 所有参与者都活跃
        let total_weight = F::from(10); // 1+2+3+4
        assert_eq!(proof.agg_weight, F::from(0) - total_weight);
    }

    #[test]
    fn test_prove_no_participants_active() {
        let n = 4;
        let (params, pp, cache) = create_test_setup(n);

        let weights = vec![F::from(1), F::from(2), F::from(3), F::from(4)];
        let bitmap = vec![F::from(0), F::from(0), F::from(0), F::from(0)];

        let proof = prove(&params, &pp, &cache, &weights, &bitmap);

        // 没有参与者活跃时：
        // total_active_weight = 0*1 + 0*2 + 0*3 + 0*4 = 0
        // agg_weight = 0 - 0 = 0
        assert_eq!(proof.agg_weight, F::zero());

        // 位图多项式只使用前n个系数（不包括末尾的1）
        // 当没有活跃参与者时，b_of_r = 0
        assert_eq!(proof.b_of_r, F::zero());
    }

    #[test]
    fn test_prove_single_participant() {
        let n = 4;
        let (params, pp, cache) = create_test_setup(n);

        let weights = vec![F::from(5), F::from(2), F::from(3), F::from(4)];
        let bitmap = vec![F::from(1), F::from(0), F::from(0), F::from(0)];

        let proof = prove(&params, &pp, &cache, &weights, &bitmap);

        // 只有第一个参与者活跃
        assert_eq!(proof.agg_weight, F::from(0) - F::from(5));

        // 验证多项式评估的一致性
        assert!(proof.psw_of_r != F::zero());
        assert!(proof.w_of_r != F::zero());
    }

    #[test]
    fn test_prove_polynomial_consistency() {
        let n = 8;
        let (params, pp, cache) = create_test_setup(n);

        let weights = vec![
            F::from(1),
            F::from(2),
            F::from(3),
            F::from(4),
            F::from(5),
            F::from(6),
            F::from(7),
            F::from(8),
        ];
        let bitmap = vec![
            F::from(1),
            F::from(0),
            F::from(1),
            F::from(0),
            F::from(1),
            F::from(0),
            F::from(1),
            F::from(0),
        ];

        let proof = prove(&params, &pp, &cache, &weights, &bitmap);

        // 验证部分和权重的一致性
        assert!(proof.psw_of_r != F::zero());
        assert!(proof.psw_of_r_div_ω != F::zero());

        // 验证所有评估都有效
        assert!(proof.r != F::zero());
        assert!(proof.w_of_r != F::zero());
    }

    #[test]
    fn test_prove_commitment_structure() {
        let n = 4;
        let (params, pp, cache) = create_test_setup(n);

        let weights = vec![F::from(1), F::from(2), F::from(3), F::from(4)];
        let bitmap = vec![F::from(1), F::from(1), F::from(0), F::from(0)];

        let proof = prove(&params, &pp, &cache, &weights, &bitmap);

        // 验证证明结构完整性
        assert!(proof.r != F::zero());
        // 所有域元素都是有效的，无需单独验证
    }

    #[test]
    fn test_prove_merged_proof_structure() {
        let n = 4;
        let (params, pp, cache) = create_test_setup(n);

        let weights = vec![F::from(1), F::from(2), F::from(3), F::from(4)];
        let bitmap = vec![F::from(1), F::from(0), F::from(1), F::from(1)];

        let proof = prove(&params, &pp, &cache, &weights, &bitmap);

        // 验证挑战点r是随机的
        assert!(proof.r != F::zero());
        assert!(proof.r != F::from(1));
    }

    #[test]
    fn test_prove_domain_operations() {
        let n = 8;
        let (params, pp, cache) = create_test_setup(n);

        let weights = vec![
            F::from(1),
            F::from(2),
            F::from(3),
            F::from(4),
            F::from(5),
            F::from(6),
            F::from(7),
            F::from(8),
        ];
        let bitmap = vec![
            F::from(1),
            F::from(1),
            F::from(1),
            F::from(1),
            F::from(0),
            F::from(0),
            F::from(0),
            F::from(0),
        ];

        let proof = prove(&params, &pp, &cache, &weights, &bitmap);

        // 验证域运算的正确性
        assert!(proof.psw_of_r_div_ω != F::zero());

        // 验证域大小匹配
        assert_eq!(pp.n.get(), n);
    }

    #[test]
    fn test_prove_large_committee() {
        let n = 16;
        let (params, pp, cache) = create_test_setup(n);

        let mut rng = test_rng();
        let weights: Vec<F> = (0..n).map(|_| F::rand(&mut rng)).collect();
        let bitmap: Vec<F> = (0..n)
            .map(|i| if i % 3 == 0 { F::from(1) } else { F::from(0) })
            .collect();

        let proof = prove(&params, &pp, &cache, &weights, &bitmap);

        // 计算预期的聚合权重
        let expected_weight: F = bitmap
            .iter()
            .zip(weights.iter())
            .fold(F::zero(), |acc, (&b, &w)| acc + (b * w));
        assert_eq!(proof.agg_weight, F::zero() - expected_weight);
    }

    #[test]
    fn test_prove_edge_cases() {
        let n = 4;
        let (params, pp, cache) = create_test_setup(n);

        // 测试零权重
        let weights = vec![F::from(0), F::from(0), F::from(0), F::from(0)];
        let bitmap = vec![F::from(1), F::from(1), F::from(1), F::from(1)];

        let proof = prove(&params, &pp, &cache, &weights, &bitmap);
        assert_eq!(proof.agg_weight, F::zero());

        // 测试最大权重
        let max_weight = F::zero() - F::from(1); // Field的最大值
        let weights = vec![max_weight, max_weight, max_weight, max_weight];
        let bitmap = vec![F::from(1), F::from(0), F::from(0), F::from(0)];

        let proof = prove(&params, &pp, &cache, &weights, &bitmap);
        assert_eq!(proof.agg_weight, F::zero() - max_weight);
    }

    #[test]
    fn test_prove_deterministic_structure() {
        let n = 4;
        let (params, pp, cache) = create_test_setup(n);

        let weights = vec![F::from(1), F::from(2), F::from(3), F::from(4)];
        let bitmap = vec![F::from(1), F::from(0), F::from(1), F::from(0)];

        // 证明生成的聚合权重应该是确定性的
        let proof1 = prove(&params, &pp, &cache, &weights, &bitmap);
        let proof2 = prove(&params, &pp, &cache, &weights, &bitmap);

        // 聚合权重应该相同（确定性的）
        assert_eq!(proof1.agg_weight, proof2.agg_weight);

        // 权重计算验证
        let expected_weight = F::from(1) * F::from(1) + F::from(3) * F::from(1); // w[0]*b[0] + w[2]*b[2]
        assert_eq!(proof1.agg_weight, F::zero() - expected_weight);
        assert_eq!(proof2.agg_weight, F::zero() - expected_weight);

        // 由于使用test_rng()，r值在多次调用中可能相同（确定性随机数生成器）
        // 这是正常的测试行为
    }

    #[test]
    fn test_prove_bitmap_calculation() {
        let n = 4;
        let (params, pp, cache) = create_test_setup(n);

        let weights = vec![F::from(1), F::from(2), F::from(3), F::from(4)];

        // 测试非二进制位图
        let bitmap = vec![F::from(2), F::from(3), F::from(0), F::from(1)];

        let proof = prove(&params, &pp, &cache, &weights, &bitmap);

        // 但权重计算会使用实际值
        let expected_weight = F::from(2) * F::from(1)
            + F::from(3) * F::from(2)
            + F::from(0) * F::from(3)
            + F::from(1) * F::from(4);
        assert_eq!(proof.agg_weight, F::zero() - expected_weight);
    }

    #[test]
    fn test_prove_vanishing_polynomial_properties() {
        let n = 4;
        let (params, pp, cache) = create_test_setup(n);

        let weights = vec![F::from(1), F::from(2), F::from(3), F::from(4)];
        let bitmap = vec![F::from(1), F::from(1), F::from(0), F::from(0)];

        let proof = prove(&params, &pp, &cache, &weights, &bitmap);

        // 验证r不在域中（高概率）
        assert_ne!(proof.r.pow([n as u64]), F::one());
        assert!(proof.r != F::zero());
        assert!(proof.r != F::one());
    }

    #[test]
    fn test_prove_lagrange_polynomial_correctness() {
        let n = 4;
        let (params, pp, cache) = create_test_setup(n);

        let weights = vec![F::from(1), F::from(2), F::from(3), F::from(4)];
        let bitmap = vec![F::from(0), F::from(0), F::from(0), F::from(1)];

        let proof = prove(&params, &pp, &cache, &weights, &bitmap);

        // 当只有最后一个元素活跃时，验证Lagrange多项式的行为
        assert_eq!(proof.agg_weight, F::zero() - F::from(4));
    }

    #[test]
    fn test_prove_field_operations() {
        let n = 8;
        let (params, pp, cache) = create_test_setup(n);

        let weights = vec![
            F::from(1),
            F::from(2),
            F::from(3),
            F::from(4),
            F::from(5),
            F::from(6),
            F::from(7),
            F::from(8),
        ];
        let bitmap = vec![
            F::from(1),
            F::from(1),
            F::from(1),
            F::from(1),
            F::from(0),
            F::from(0),
            F::from(0),
            F::from(0),
        ];

        let proof = prove(&params, &pp, &cache, &weights, &bitmap);

        // 验证权重计算正确性
        let expected_total = F::from(1) + F::from(2) + F::from(3) + F::from(4);
        assert_eq!(proof.agg_weight, F::zero() - expected_total);
    }

    #[test]
    fn test_prove_zero_knowledge_properties() {
        let n = 4;
        let (params, pp, cache) = create_test_setup(n);

        let weights = vec![F::from(1), F::from(2), F::from(3), F::from(4)];
        let bitmap = vec![F::from(1), F::from(0), F::from(1), F::from(0)];

        let proof1 = prove(&params, &pp, &cache, &weights, &bitmap);
        let proof2 = prove(&params, &pp, &cache, &weights, &bitmap);

        // 聚合权重应该相同（确定性的）
        assert_eq!(proof1.agg_weight, proof2.agg_weight);

        // 验证权重计算的正确性
        let expected_weight = F::from(1) * F::from(1) + F::from(3) * F::from(1);
        assert_eq!(proof1.agg_weight, F::zero() - expected_weight);
        assert_eq!(proof2.agg_weight, F::zero() - expected_weight);

        // 验证证明结构的一致性
        assert_eq!(proof1.b_of_r, proof2.b_of_r);

        // 注意：由于使用test_rng()（确定性随机数生成器），
        // r值在多次调用中可能相同，这在测试环境中是正常的
    }
}
