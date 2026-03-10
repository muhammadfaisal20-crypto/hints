//! 验证模块
//!
//! 包含hinTS方案的证明验证功能

use ark_bls12_381::Bls12_381;
use ark_ec::{pairing::Pairing, CurveGroup};
use ark_ff::Field;
use ark_poly::{EvaluationDomain, Radix2EvaluationDomain};
use ark_std::ops::*;
use std::ops::Mul;

use crate::core::types::*;

/// 验证KZG开放证明
///
/// 验证多项式在指定点的求值是否正确
fn verify_opening(
    vp: &VerifierPreprocessing,
    commitment: &G1,
    point: &F,
    evaluation: &F,
    opening_proof: &G1,
) {
    let eval_com: G1 = vp.g_0.mul(evaluation).into();
    let point_com: G2 = vp.h_0.mul(point).into();

    let lhs = <Bls12_381 as Pairing>::pairing(*commitment - eval_com, vp.h_0);
    let rhs = <Bls12_381 as Pairing>::pairing(*opening_proof, vp.h_1 - point_com);
    assert_eq!(lhs, rhs);
}

/// 验证所有多项式开放证明
///
/// 批量验证证明中包含的所有多项式开放证明
fn verify_openings(vp: &VerifierPreprocessing, π: &Proof) {
    // 调整w_of_x_com
    let adjustment = F::from(0) - π.agg_weight;
    let adjustment_com = vp.l_n_minus_1_of_x_com.mul(adjustment);
    let w_of_x_com: G1 = (vp.w_of_x_com + adjustment_com).into();

    let psw_of_r_argument = π.psw_of_x_com - vp.g_0.mul(π.psw_of_r).into_affine();
    let w_of_r_argument = w_of_x_com - vp.g_0.mul(π.w_of_r).into_affine();
    let b_of_r_argument = π.b_of_x_com - vp.g_0.mul(π.b_of_r).into_affine();
    let psw_wff_q_of_r_argument = π.psw_wff_q_of_x_com - vp.g_0.mul(π.psw_wff_q_of_r).into_affine();
    let psw_check_q_of_r_argument =
        π.psw_check_q_of_x_com - vp.g_0.mul(π.psw_check_q_of_r).into_affine();
    let b_wff_q_of_r_argument = π.b_wff_q_of_x_com - vp.g_0.mul(π.b_wff_q_of_r).into_affine();
    let b_check_q_of_r_argument = π.b_check_q_of_x_com - vp.g_0.mul(π.b_check_q_of_r).into_affine();

    let merged_argument: G1 = (psw_of_r_argument
        + w_of_r_argument.mul(π.r)
        + b_of_r_argument.mul(π.r.pow([2]))
        + psw_wff_q_of_r_argument.mul(π.r.pow([3]))
        + psw_check_q_of_r_argument.mul(π.r.pow([4]))
        + b_wff_q_of_r_argument.mul(π.r.pow([5]))
        + b_check_q_of_r_argument.mul(π.r.pow([6])))
    .into_affine();

    let lhs = <Bls12_381 as Pairing>::pairing(merged_argument, vp.h_0);
    let rhs =
        <Bls12_381 as Pairing>::pairing(π.merged_proof, vp.h_1 - vp.h_0.mul(π.r).into_affine());
    assert_eq!(lhs, rhs);

    let domain = Radix2EvaluationDomain::<F>::new(vp.n.get()).unwrap();
    let ω: F = domain.group_gen;
    let r_div_ω: F = π.r / ω;
    verify_opening(
        vp,
        &π.psw_of_x_com,
        &r_div_ω,
        &π.psw_of_r_div_ω,
        &π.psw_of_r_div_ω_proof,
    );
}

/// 验证hinTS方案的零知识证明
///
/// # 参数
/// * p - 验证者预处理参数
/// * π - 要验证的证明
///
/// # Panics
/// 如果验证失败则panic
pub fn verify(vp: &VerifierPreprocessing, π: &Proof) {
    let domain = Radix2EvaluationDomain::<F>::new(vp.n.get()).unwrap();
    let ω: F = domain.group_gen;

    verify_openings(vp, π);

    let n: u64 = vp.n.get() as u64;
    let vanishing_of_r: F = π.r.pow([n]) - F::from(1);

    // 使用关系式 L_i(x) = Z_V(x) / ( Z_V'(x) (x - ω^i) ) 计算 L_i(r)
    // 其中 Z_V'(x)^-1 = x / N，N = |V|
    let ω_pow_n_minus_1 = ω.pow([n - 1]);
    let l_n_minus_1_of_r = vanishing_of_r / (F::from(n) * (π.r - ω_pow_n_minus_1));

    // 断言秘密部分的多项式恒等式
    let lhs = <Bls12_381 as Pairing>::pairing(π.b_of_x_com, vp.sk_of_x_com);
    let x1 = <Bls12_381 as Pairing>::pairing(π.sk_q1_com, vp.vanishing_com);
    let x2 = <Bls12_381 as Pairing>::pairing(π.sk_q2_com, vp.x_monomial_com);
    let x3 = <Bls12_381 as Pairing>::pairing(π.agg_pk, vp.h_0);
    let rhs = x1.add(x2).add(x3);
    assert_eq!(lhs, rhs);

    // 断言公共部分的检查

    // ParSumW(r) − ParSumW(r/ω) − W(r) · b(r) = Q(r) · (r^n − 1)
    let lhs = π.psw_of_r - π.psw_of_r_div_ω - π.w_of_r * π.b_of_r;
    let rhs = π.psw_wff_q_of_r * vanishing_of_r;
    assert_eq!(lhs, rhs);

    // Ln−1(X) · ParSumW(X) = Z(X) · Q2(X)
    let lhs = l_n_minus_1_of_r * π.psw_of_r;
    let rhs = vanishing_of_r * π.psw_check_q_of_r;
    assert_eq!(lhs, rhs);

    // b(r) * b(r) - b(r) = Q(r) · (r^n − 1)
    let lhs = π.b_of_r * π.b_of_r - π.b_of_r;
    let rhs = π.b_wff_q_of_r * vanishing_of_r;
    assert_eq!(lhs, rhs);

    // Ln−1(X) · (b(X) − 1) = Z(X) · Q4(X)
    let lhs = l_n_minus_1_of_r * (π.b_of_r - F::from(1));
    let rhs = vanishing_of_r * π.b_check_q_of_r;
    assert_eq!(lhs, rhs);
}

/// 用于基准测试的非断言验证版本
pub fn verify_safe(vp: &VerifierPreprocessing, π: &Proof) -> bool {
    let domain = Radix2EvaluationDomain::<F>::new(vp.n.get()).unwrap();
    let ω: F = domain.group_gen;

    if !verify_openings_safe(vp, π) {
        return false;
    }

    let n: u64 = vp.n.get() as u64;
    let vanishing_of_r: F = π.r.pow([n]) - F::from(1);

    // 使用关系式 L_i(x) = Z_V(x) / ( Z_V'(x) (x - ω^i) ) 计算 L_i(r)
    // 其中 Z_V'(x)^-1 = x / N，N = |V|
    let ω_pow_n_minus_1 = ω.pow([n - 1]);
    let l_n_minus_1_of_r = vanishing_of_r / (F::from(n) * (π.r - ω_pow_n_minus_1));

    // 检查秘密部分的多项式恒等式
    let lhs = <Bls12_381 as Pairing>::pairing(π.b_of_x_com, vp.sk_of_x_com);
    let x1 = <Bls12_381 as Pairing>::pairing(π.sk_q1_com, vp.vanishing_com);
    let x2 = <Bls12_381 as Pairing>::pairing(π.sk_q2_com, vp.x_monomial_com);
    let x3 = <Bls12_381 as Pairing>::pairing(π.agg_pk, vp.h_0);
    // Multiply inner target-field elements for comparison
    let mut rhs_inner = x1.0;
    rhs_inner *= x2.0;
    rhs_inner *= x3.0;
    if lhs.0 != rhs_inner {
        return false;
    }

    // 检查公共部分

    // ParSumW(r) − ParSumW(r/ω) − W(r) · b(r) = Q(r) · (r^n − 1)
    let lhs = π.psw_of_r - π.psw_of_r_div_ω - π.w_of_r * π.b_of_r;
    let rhs = π.psw_wff_q_of_r * vanishing_of_r;
    if lhs != rhs {
        return false;
    }

    // Ln−1(X) · ParSumW(X) = Z(X) · Q2(X)
    let lhs = l_n_minus_1_of_r * π.psw_of_r;
    let rhs = vanishing_of_r * π.psw_check_q_of_r;
    if lhs != rhs {
        return false;
    }

    // b(r) * b(r) - b(r) = Q(r) · (r^n − 1)
    let lhs = π.b_of_r * π.b_of_r - π.b_of_r;
    let rhs = π.b_wff_q_of_r * vanishing_of_r;
    if lhs != rhs {
        return false;
    }

    // Ln−1(X) · (b(X) − 1) = Z(X) · Q4(X)
    let lhs = l_n_minus_1_of_r * (π.b_of_r - F::from(1));
    let rhs = vanishing_of_r * π.b_check_q_of_r;
    if lhs != rhs {
        return false;
    }

    true
}

/// 安全版本的开放验证（用于基准测试）
fn verify_opening_safe(
    vp: &VerifierPreprocessing,
    commitment: &G1,
    point: &F,
    evaluation: &F,
    opening_proof: &G1,
) -> bool {
    let eval_com: G1 = vp.g_0.mul(evaluation).into();
    let point_com: G2 = vp.h_0.mul(point).into();

    let lhs = <Bls12_381 as Pairing>::pairing(*commitment - eval_com, vp.h_0);
    let rhs = <Bls12_381 as Pairing>::pairing(*opening_proof, vp.h_1 - point_com);
    lhs.0 == rhs.0
}

/// 安全版本的开放验证（用于基准测试）
fn verify_openings_safe(vp: &VerifierPreprocessing, π: &Proof) -> bool {
    // 调整w_of_x_com
    let adjustment = F::from(0) - π.agg_weight;
    let adjustment_com = vp.l_n_minus_1_of_x_com.mul(adjustment);
    let w_of_x_com: G1 = (vp.w_of_x_com + adjustment_com).into();

    let psw_of_r_argument = π.psw_of_x_com - vp.g_0.mul(π.psw_of_r).into_affine();
    let w_of_r_argument = w_of_x_com - vp.g_0.mul(π.w_of_r).into_affine();
    let b_of_r_argument = π.b_of_x_com - vp.g_0.mul(π.b_of_r).into_affine();
    let psw_wff_q_of_r_argument = π.psw_wff_q_of_x_com - vp.g_0.mul(π.psw_wff_q_of_r).into_affine();
    let psw_check_q_of_r_argument =
        π.psw_check_q_of_x_com - vp.g_0.mul(π.psw_check_q_of_r).into_affine();
    let b_wff_q_of_r_argument = π.b_wff_q_of_x_com - vp.g_0.mul(π.b_wff_q_of_r).into_affine();
    let b_check_q_of_r_argument = π.b_check_q_of_x_com - vp.g_0.mul(π.b_check_q_of_r).into_affine();

    let merged_argument: G1 = (psw_of_r_argument
        + w_of_r_argument.mul(π.r)
        + b_of_r_argument.mul(π.r.pow([2]))
        + psw_wff_q_of_r_argument.mul(π.r.pow([3]))
        + psw_check_q_of_r_argument.mul(π.r.pow([4]))
        + b_wff_q_of_r_argument.mul(π.r.pow([5]))
        + b_check_q_of_r_argument.mul(π.r.pow([6])))
    .into_affine();

    let lhs = <Bls12_381 as Pairing>::pairing(merged_argument, vp.h_0);
    let rhs =
        <Bls12_381 as Pairing>::pairing(π.merged_proof, vp.h_1 - vp.h_0.mul(π.r).into_affine());
    // Compare the inner target-field elements rather than PairingOutput wrapper
    if lhs.0 != rhs.0 {
        return false;
    }

    let domain = Radix2EvaluationDomain::<F>::new(vp.n.get()).unwrap();
    let ω: F = domain.group_gen;
    let r_div_ω: F = π.r / ω;
    verify_opening_safe(
        vp,
        &π.psw_of_x_com,
        &r_div_ω,
        &π.psw_of_r_div_ω,
        &π.psw_of_r_div_ω_proof,
    )
}
