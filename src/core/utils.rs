#![allow(dead_code)]

use ark_ff::{Field, Zero /* FftField */};
use ark_poly::{
    univariate::DensePolynomial, DenseUVPolynomial, EvaluationDomain, Evaluations, Polynomial,
    Radix2EvaluationDomain,
};
//use ark_std::{UniformRand, test_rng, ops::*};
type F = ark_bls12_381::Fr;

//returns t(X) = X^n - 1
pub fn compute_vanishing_poly(n: usize) -> DensePolynomial<F> {
    let mut coeffs = vec![];
    for i in 0..n + 1 {
        if i == 0 {
            coeffs.push(F::from(0) - F::from(1)); // -1
        } else if i == n {
            coeffs.push(F::from(1)); // X^n
        } else {
            coeffs.push(F::from(0));
        }
    }
    DensePolynomial { coeffs }
}

// 1 at omega^i and 0 elsewhere on domain {omega^i}_{i \in [n]}
pub fn lagrange_poly(n: usize, i: usize) -> DensePolynomial<F> {
    // Ensure n is a power of two because we rely on Radix2EvaluationDomain
    if !n.is_power_of_two() {
        panic!("lagrange_poly: n must be a power of two, got {}", n);
    }
    let mut evals = vec![];
    for j in 0..n {
        let l_of_x: u64 = if i == j { 1 } else { 0 };
        evals.push(F::from(l_of_x));
    }

    //powers of nth root of unity
    let domain = Radix2EvaluationDomain::<F>::new(n).unwrap();
    let eval_form = Evaluations::from_vec_and_domain(evals, domain);
    //interpolated polynomial over the n points
    eval_form.interpolate()
}

/// 通用的Lagrange基多项式计算，不要求n是2的幂次方
/// L_i(x) = ∏_{j=0, j≠i}^{n} (x - j) / ∏_{j=0, j≠i}^{n} (i - j)
/// 用于FS-STS，支持任意委员会大小，i的范围是0到n
pub fn lagrange_poly_general(n: usize, i: usize) -> DensePolynomial<F> {
    if i > n {
        panic!(
            "lagrange_poly_general: i must be less than or equal to n, got i={}, n={}",
            i, n
        );
    }

    // 计算分子：∏_{j≠i} (x - j)，其中j的范围是0到n
    let mut numerator_coeffs = vec![F::from(1)]; // 常数项1
    for j in 0..=n {
        if j == i {
            continue;
        }
        // 乘以 (x - j)
        let j_f = F::from(j as u64);
        // 当前多项式乘以 (x - j)
        let mut new_coeffs = vec![F::from(0); numerator_coeffs.len() + 1];
        for (k, &coeff) in numerator_coeffs.iter().enumerate() {
            // coeff * x^k * (x - j) = coeff * x^{k+1} - coeff * j * x^k
            new_coeffs[k + 1] += coeff; // x^{k+1} 项
            new_coeffs[k] -= coeff * j_f; // x^k 项
        }
        numerator_coeffs = new_coeffs;
    }

    // 计算分母：∏_{j≠i} (i - j)，其中j的范围是0到n
    let mut denominator = F::from(1);
    for j in 0..=n {
        if j == i {
            continue;
        }
        let j_f = F::from(j as u64);
        let i_f = F::from(i as u64);
        denominator *= i_f - j_f;
    }

    // 除以分母
    let denominator_inv = denominator.inverse().unwrap();
    for coeff in numerator_coeffs.iter_mut() {
        *coeff *= denominator_inv;
    }

    DensePolynomial {
        coeffs: numerator_coeffs,
    }
}

// returns t(X) = X
pub fn compute_x_monomial() -> DensePolynomial<F> {
    let coeffs = vec![F::from(0), F::from(1)]; // 0 + X
    DensePolynomial { coeffs }
}

// returns t(X) = c
pub fn compute_constant_poly(c: &F) -> DensePolynomial<F> {
    let coeffs = vec![*c]; // c
    DensePolynomial { coeffs }
}

//computes f(ωx)
pub fn poly_domain_mult_ω(f: &DensePolynomial<F>, ω: &F) -> DensePolynomial<F> {
    let mut new_poly = f.clone();
    // Safely iterate over coefficients; if there are no coefficients this will be a no-op.
    for i in 1..new_poly.coeffs.len() {
        // we don't touch the zeroth coefficient
        let ω_pow_i: F = ω.pow([i as u64]);
        new_poly.coeffs[i] *= ω_pow_i;
    }
    new_poly
}

//computes c . f(x), for some constnt c
pub fn poly_eval_mult_c(f: &DensePolynomial<F>, c: &F) -> DensePolynomial<F> {
    let mut new_poly = f.clone();
    // Multiply each coefficient by c. Use iterator to avoid indexing into an empty vector.
    for coeff in new_poly.coeffs.iter_mut() {
        *coeff *= *c;
    }
    new_poly
}

/// 多项式长除法：f(x) = q(x) * d(x) + r(x)
/// 返回 (商多项式, 余数多项式)
pub fn polynomial_division(
    f: &DensePolynomial<F>,
    d: &DensePolynomial<F>,
) -> (DensePolynomial<F>, DensePolynomial<F>) {
    if d.coeffs.is_empty() || d.coeffs.iter().all(|c| c.is_zero()) {
        panic!("Division by zero polynomial");
    }

    let mut quotient_coeffs = Vec::new();
    let mut remainder = f.clone();

    let deg_f = f.degree();
    let deg_d = d.degree();

    // 如果被除式的度数小于除式的度数，直接返回余数为f，商为0
    if deg_f < deg_d {
        return (
            DensePolynomial::from_coefficients_vec(vec![F::zero()]),
            f.clone(),
        );
    }

    while remainder.degree() >= deg_d {
        let deg_remainder = remainder.degree();
        let deg_diff = deg_remainder - deg_d;

        // 计算商的当前项系数
        let leading_coeff_ratio =
            remainder.coeffs[deg_remainder] * d.coeffs[deg_d].inverse().unwrap();

        // 构造商的当前项：leading_coeff_ratio * x^deg_diff
        let mut quotient_term_coeffs = vec![F::zero(); deg_diff + 1];
        quotient_term_coeffs[deg_diff] = leading_coeff_ratio;
        let quotient_term = DensePolynomial::from_coefficients_vec(quotient_term_coeffs);

        // 将商项添加到商多项式
        if quotient_coeffs.len() <= deg_diff {
            quotient_coeffs.resize(deg_diff + 1, F::zero());
        }
        quotient_coeffs[deg_diff] = leading_coeff_ratio;

        // 计算 d(x) * quotient_term，并从余数中减去
        let product = d * &quotient_term;
        remainder = &remainder - &product;
    }

    let quotient = DensePolynomial::from_coefficients_vec(quotient_coeffs);
    (quotient, remainder)
}
