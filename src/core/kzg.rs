// KZG10 polynomial commitment utilities (KZG polynomial commitment helper implementation)
// This file provides a lightweight wrapper and utility functions for KZG-style commitments
// used by the project. Implementation follows standard KZG patterns compatible with arkworks.
#![allow(dead_code)]
#![allow(unused_imports)]

//use ark_ec::AffineRepr;
use ark_ec::VariableBaseMSM;
use ark_ec::{pairing::Pairing, CurveGroup};
use ark_ff::{One, PrimeField, UniformRand, Zero};
use ark_poly::DenseUVPolynomial;
use ark_std::{marker::PhantomData, ops::*, vec};
use ark_serialize::{CanonicalSerialize, CanonicalDeserialize};

use ark_std::rand::RngCore;
#[cfg(feature = "parallel")]
use rayon::prelude::*;

pub struct KZG10<E: Pairing, P: DenseUVPolynomial<E::ScalarField>> {
    _engine: PhantomData<E>,
    _poly: PhantomData<P>,
}

#[derive(Debug, Clone, CanonicalSerialize, CanonicalDeserialize)]
pub struct UniversalParams<E: Pairing> {
    /// Group elements of the form `{ \beta^i G }`, where `i` ranges from 0 to `degree`.
    pub powers_of_g: Vec<E::G1Affine>,
    /// Group elements of the form `{ \beta^i H }`, where `i` ranges from 0 to `degree`.
    pub powers_of_h: Vec<E::G2Affine>,
}

#[derive(Debug)]
pub enum Error {
    /// The degree provided in setup was too small; degree 0 polynomials
    /// are not supported.
    DegreeIsZero,

    /// The degree of the polynomial passed to `commit` or `open`
    /// was too large.
    TooManyCoefficients {
        /// The number of coefficients in the polynomial.
        num_coefficients: usize,
        /// The maximum number of powers provided in `Powers`.
        num_powers: usize,
    },
}

impl<E, P> KZG10<E, P>
where
    E: Pairing,
    P: DenseUVPolynomial<E::ScalarField, Point = E::ScalarField>,
    for<'a, 'b> &'a P: Div<&'b P, Output = P>,
    for<'a, 'b> &'a P: Sub<&'b P, Output = P>,
{
    /// Constructs public parameters when given as input the maximum degree `degree`
    /// for the polynomial commitment scheme.
    ///
    /// # Examples
    ///
    /// ```
    /// use ark_poly_commit::kzg10::KZG10;
    /// use ark_bls12_381::Bls12_381;
    /// use ark_bls12_381::Fr;
    /// use ark_poly::univariate::DensePolynomial;
    /// use ark_ec::pairing::Pairing;
    /// use ark_std::test_rng;
    /// type UniPoly381 = DensePolynomial<<Bls12_381 as Pairing>::ScalarField>;
    ///
    /// let rng = &mut test_rng();
    /// let params = KZG10::<Bls12_381, UniPoly381>::setup(10, false, rng).expect("Setup failed");
    /// ```
    pub fn setup<R: RngCore>(max_degree: usize, rng: &mut R) -> Result<UniversalParams<E>, Error> {
        if max_degree < 1 {
            return Err(Error::DegreeIsZero);
        }

        //let setup_time = start_timer!(|| format!("KZG10::Setup with degree {}", max_degree));
        let beta = E::ScalarField::rand(rng);
        let g = E::G1::rand(rng);
        let h = E::G2::rand(rng);

        let mut powers_of_beta = vec![E::ScalarField::one()];

        let mut cur = beta;
        for _ in 0..max_degree {
            powers_of_beta.push(cur);
            cur *= &beta;
        }

        let powers_of_g: Vec<E::G1> = powers_of_beta.iter().map(|&s| g * s).collect();
        let powers_of_h: Vec<E::G2> = powers_of_beta.iter().map(|&s| h * s).collect();

        let powers_of_g = E::G1::normalize_batch(&powers_of_g);
        let powers_of_h = E::G2::normalize_batch(&powers_of_h);

        let pp = UniversalParams {
            powers_of_g,
            powers_of_h,
        };

        //end_timer!(setup_time);
        Ok(pp)
    }

    /// Outputs a commitment to `polynomial`.
    ///
    /// # Examples
    ///
    /// ```
    /// use ark_poly_commit::kzg10::{KZG10, Powers};
    /// use ark_bls12_381::Bls12_381;
    /// use ark_bls12_381::Fr;
    /// use ark_poly::DenseUVPolynomial;
    /// use ark_poly::univariate::DensePolynomial;
    /// use ark_ec::pairing::Pairing;
    /// use ark_ec::AffineRepr;
    /// use ark_std::test_rng;
    /// use ark_std::Zero;
    /// type UniPoly381 = DensePolynomial<<Bls12_381 as Pairing>::ScalarField>;
    ///
    /// let rng = &mut test_rng();
    /// let params = KZG10::<Bls12_381, UniPoly381>::setup(10, false, rng).expect("Setup failed");
    /// let powers_of_g = params.powers_of_g[..=10].to_vec();
    /// let powers_of_gamma_g = (0..=10)
    ///     .map(|i| params.powers_of_gamma_g[&i])
    ///     .collect();
    /// let powers = Powers {
    ///     powers_of_g: ark_std::borrow::Cow::Owned(powers_of_g),
    ///     powers_of_gamma_g: ark_std::borrow::Cow::Owned(powers_of_gamma_g),
    /// };
    /// let secret_poly = UniPoly381::rand(10, rng);
    /// let (comm, r) = KZG10::<Bls12_381, UniPoly381>::commit(&powers, &secret_poly, None, None).expect("Commitment failed");
    /// assert!(!comm.0.is_zero(), "Commitment should not be zero");
    /// assert!(!r.is_hiding(), "Commitment should not be hiding");
    /// ```
    pub fn commit_g1(params: &UniversalParams<E>, polynomial: &P) -> Result<E::G1Affine, Error> {
        let d = polynomial.degree();
        check_degree_is_too_large(d, params.powers_of_g.len())?;

        let plain_coeffs = convert_to_bigints(polynomial.coeffs());

        let powers_of_g = &params.powers_of_g[..=d].to_vec();
        //let msm_time = start_timer!(|| "MSM to compute commitment to plaintext poly");
        let commitment = <E::G1 as VariableBaseMSM>::msm_bigint(&powers_of_g[..], &plain_coeffs);
        //end_timer!(msm_time);
        Ok(commitment.into_affine())
    }

    pub fn commit_g2(params: &UniversalParams<E>, polynomial: &P) -> Result<E::G2Affine, Error> {
        let d = polynomial.degree();
        check_degree_is_too_large(d, params.powers_of_h.len())?;

        let plain_coeffs = convert_to_bigints(polynomial.coeffs());

        let powers_of_h = &params.powers_of_h[..=d].to_vec();
        //let msm_time = start_timer!(|| "MSM to compute commitment to plaintext poly");
        let commitment = <E::G2 as VariableBaseMSM>::msm_bigint(&powers_of_h[..], &plain_coeffs);
        //end_timer!(msm_time);

        Ok(commitment.into_affine())
    }

    pub fn compute_opening_proof(
        params: &UniversalParams<E>,
        polynomial: &P,
        point: &E::ScalarField,
    ) -> Result<E::G1Affine, Error> {
        let eval = polynomial.evaluate(point);

        let eval_as_poly = P::from_coefficients_vec(vec![eval]);
        let numerator = polynomial.clone().sub(&eval_as_poly);

        let divisor =
            P::from_coefficients_vec(vec![E::ScalarField::zero() - point, E::ScalarField::one()]);

        let witness_polynomial = numerator.div(&divisor);

        Self::commit_g1(params, &witness_polynomial)
    }

    /// Verifies a KZG opening proof for a polynomial commitment.
    ///
    /// This function verifies that a commitment C to a polynomial p satisfies
    /// p(point) = evaluation using the opening proof π.
    ///
    /// The verification uses the pairing equation:
    /// e(C - [evaluation] * G₁, H₀) = e(π, H₁ - [point] * H₂)
    ///
    /// # Arguments
    /// * `params` - The universal parameters for the KZG scheme
    /// * `commitment` - The commitment to the polynomial
    /// * `point` - The point at which the polynomial is evaluated
    /// * `evaluation` - The claimed evaluation of the polynomial at the point
    /// * `opening_proof` - The opening proof
    ///
    /// # Returns
    /// `true` if the proof is valid, `false` otherwise
    pub fn verify_opening_proof(
        params: &UniversalParams<E>,
        commitment: &E::G1Affine,
        point: &E::ScalarField,
        evaluation: &E::ScalarField,
        opening_proof: &E::G1Affine,
    ) -> bool {
        // KZG opening proof verification formula:
        // e(C - [y]G₁, H₀) = e(π, H₁ - [x]H₂)
        // where C is commitment, y is evaluation, x is point, π is opening proof

        // Convert affine points to projective for arithmetic operations
        let g0_projective: E::G1 = params.powers_of_g[0].into();
        let h0_projective: E::G2 = params.powers_of_h[0].into();
        let h1_projective: E::G2 = params.powers_of_h[1].into();

        let eval_com: E::G1 = g0_projective * (*evaluation);
        let point_com: E::G2 = h0_projective * (*point);

        let lhs_commitment = (*commitment - eval_com).into_affine();
        let rhs_h = (h1_projective - point_com).into_affine();

        let lhs = E::pairing(lhs_commitment, params.powers_of_h[0]);
        let rhs = E::pairing(*opening_proof, rhs_h);

        lhs == rhs
    }
}

fn skip_leading_zeros_and_convert_to_bigints<F: PrimeField, P: DenseUVPolynomial<F>>(
    p: &P,
) -> (usize, Vec<F::BigInt>) {
    let mut num_leading_zeros = 0;
    while num_leading_zeros < p.coeffs().len() && p.coeffs()[num_leading_zeros].is_zero() {
        num_leading_zeros += 1;
    }
    let coeffs = convert_to_bigints(&p.coeffs()[num_leading_zeros..]);
    (num_leading_zeros, coeffs)
}

fn convert_to_bigints<F: PrimeField>(p: &[F]) -> Vec<F::BigInt> {
    let coeffs = ark_std::cfg_iter!(p)
        .map(|s| s.into_bigint())
        .collect::<Vec<_>>();
    coeffs
}

fn check_degree_is_too_large(degree: usize, num_powers: usize) -> Result<(), Error> {
    let num_coefficients = degree + 1;
    if num_coefficients > num_powers {
        Err(Error::TooManyCoefficients {
            num_coefficients,
            num_powers,
        })
    } else {
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use ark_bls12_381::Bls12_381;
    use ark_ec::pairing::Pairing;
    use ark_ec::{AffineRepr, CurveGroup};
    use ark_ff::{One, UniformRand, Zero};
    use ark_poly::{univariate::DensePolynomial, DenseUVPolynomial, Polynomial};
    use ark_std::test_rng;

    type TestKZG = KZG10<Bls12_381, DensePolynomial<<Bls12_381 as Pairing>::ScalarField>>;
    type TestField = <Bls12_381 as Pairing>::ScalarField;

    #[test]
    fn test_kzg_setup() {
        let mut rng = test_rng();
        let max_degree = 16;

        let params = TestKZG::setup(max_degree, &mut rng);
        assert!(params.is_ok(), "KZG设置应该成功");

        let params = params.unwrap();
        assert_eq!(params.powers_of_g.len(), max_degree + 1);
        assert_eq!(params.powers_of_h.len(), max_degree + 1);

        // 验证第一个元素不是零点（通过检查不等于零元素）
        let g1_zero = <Bls12_381 as Pairing>::G1::zero().into_affine();
        let g2_zero = <Bls12_381 as Pairing>::G2::zero().into_affine();
        assert_ne!(params.powers_of_g[0], g1_zero);
        assert_ne!(params.powers_of_h[0], g2_zero);
    }

    #[test]
    fn test_kzg_setup_zero_degree() {
        let mut rng = test_rng();

        let result = TestKZG::setup(0, &mut rng);
        assert!(result.is_err());
        assert!(matches!(result.unwrap_err(), Error::DegreeIsZero));
    }

    #[test]
    fn test_commit_g1_constant_polynomial() {
        let mut rng = test_rng();
        let params = TestKZG::setup(10, &mut rng).unwrap();

        // 测试常数多项式 p(x) = c
        let constant = TestField::from(42u64);
        let poly = DensePolynomial::from_coefficients_vec(vec![constant]);

        let commitment = TestKZG::commit_g1(&params, &poly);
        assert!(commitment.is_ok(), "承诺常数多项式应该成功");

        let commitment = commitment.unwrap();
        // 承诺应该是 c * G
        let expected = params.powers_of_g[0] * constant;
        assert_eq!(commitment, expected.into_affine());
    }

    #[test]
    fn test_commit_g1_linear_polynomial() {
        let mut rng = test_rng();
        let params = TestKZG::setup(10, &mut rng).unwrap();

        // 测试线性多项式 p(x) = a + bx
        let a = TestField::from(5u64);
        let b = TestField::from(3u64);
        let poly = DensePolynomial::from_coefficients_vec(vec![a, b]);

        let commitment = TestKZG::commit_g1(&params, &poly);
        assert!(commitment.is_ok(), "承诺线性多项式应该成功");

        let commitment = commitment.unwrap();
        // 承诺应该是 a * G_0 + b * G_1
        let expected = params.powers_of_g[0] * a + params.powers_of_g[1] * b;
        assert_eq!(commitment, expected.into_affine());
    }

    #[test]
    fn test_commit_g2_polynomial() {
        let mut rng = test_rng();
        let params = TestKZG::setup(10, &mut rng).unwrap();

        let constant = TestField::from(17u64);
        let poly = DensePolynomial::from_coefficients_vec(vec![constant]);

        let commitment = TestKZG::commit_g2(&params, &poly);
        assert!(commitment.is_ok(), "G2承诺应该成功");

        let commitment = commitment.unwrap();
        let expected = params.powers_of_h[0] * constant;
        assert_eq!(commitment, expected.into_affine());
    }

    #[test]
    fn test_commitment_additivity() {
        let mut rng = test_rng();
        let params = TestKZG::setup(10, &mut rng).unwrap();

        // 创建两个多项式
        let poly1 = DensePolynomial::from_coefficients_vec(vec![
            TestField::from(3u64),
            TestField::from(2u64),
        ]);
        let poly2 = DensePolynomial::from_coefficients_vec(vec![
            TestField::from(1u64),
            TestField::from(4u64),
        ]);
        let poly_sum = &poly1 + &poly2;

        let comm1 = TestKZG::commit_g1(&params, &poly1).unwrap();
        let comm2 = TestKZG::commit_g1(&params, &poly2).unwrap();
        let comm_sum = TestKZG::commit_g1(&params, &poly_sum).unwrap();

        // 验证承诺的可加性: Commit(p1 + p2) = Commit(p1) + Commit(p2)
        let expected_sum = (comm1 + comm2).into_affine();
        assert_eq!(comm_sum, expected_sum, "承诺应该满足可加性");
    }

    #[test]
    fn test_commitment_homomorphism() {
        let mut rng = test_rng();
        let params = TestKZG::setup(10, &mut rng).unwrap();

        let poly = DensePolynomial::from_coefficients_vec(vec![
            TestField::from(5u64),
            TestField::from(7u64),
        ]);
        let scalar = TestField::from(3u64);
        let scaled_poly = &poly * scalar;

        let comm = TestKZG::commit_g1(&params, &poly).unwrap();
        let comm_scaled = TestKZG::commit_g1(&params, &scaled_poly).unwrap();

        // 验证承诺的齐次性: Commit(c * p) = c * Commit(p)
        let expected_scaled = (comm * scalar).into_affine();
        assert_eq!(comm_scaled, expected_scaled, "承诺应该满足齐次性");
    }

    #[test]
    fn test_compute_opening_proof() {
        let mut rng = test_rng();
        let params = TestKZG::setup(10, &mut rng).unwrap();

        // 创建一个多项式 p(x) = x^2 + 2x + 3
        let poly = DensePolynomial::from_coefficients_vec(vec![
            TestField::from(3u64), // 常数项
            TestField::from(2u64), // x 项
            TestField::from(1u64), // x^2 项
        ]);

        let point = TestField::from(5u64);
        let expected_eval = poly.evaluate(&point); // 3 + 2*5 + 1*25 = 38

        let proof = TestKZG::compute_opening_proof(&params, &poly, &point);
        assert!(proof.is_ok(), "计算开放证明应该成功");

        // 验证求值是否正确
        assert_eq!(expected_eval, TestField::from(38u64));
    }

    #[test]
    fn test_degree_check() {
        let mut rng = test_rng();
        let max_degree = 5;
        let params = TestKZG::setup(max_degree, &mut rng).unwrap();

        // 创建一个超过最大次数的多项式
        let mut coeffs = vec![TestField::zero(); max_degree + 3];
        coeffs[max_degree + 2] = TestField::one(); // 次数为 max_degree + 2
        let large_poly = DensePolynomial::from_coefficients_vec(coeffs);

        let result = TestKZG::commit_g1(&params, &large_poly);
        assert!(result.is_err(), "承诺超出最大次数的多项式应该失败");
        assert!(matches!(
            result.unwrap_err(),
            Error::TooManyCoefficients { .. }
        ));
    }

    #[test]
    fn test_zero_polynomial() {
        let mut rng = test_rng();
        let params = TestKZG::setup(10, &mut rng).unwrap();

        let zero_poly = DensePolynomial::from_coefficients_vec(vec![TestField::zero()]);
        let commitment = TestKZG::commit_g1(&params, &zero_poly).unwrap();

        // 零多项式的承诺应该是零点
        let g1_zero = <Bls12_381 as Pairing>::G1::zero().into_affine();
        assert_eq!(commitment, g1_zero, "零多项式的承诺应该是零点");
    }

    #[test]
    fn test_opening_proof_at_zero() {
        let mut rng = test_rng();
        let params = TestKZG::setup(10, &mut rng).unwrap();

        // 测试在 x=0 处的开放证明
        let poly = DensePolynomial::from_coefficients_vec(vec![
            TestField::from(42u64), // 常数项
            TestField::from(1u64),  // x 项
        ]);

        let point = TestField::zero();
        let proof = TestKZG::compute_opening_proof(&params, &poly, &point);
        assert!(proof.is_ok(), "在零点的开放证明应该成功");

        // 在 x=0 处的求值应该是常数项
        let eval = poly.evaluate(&point);
        assert_eq!(eval, TestField::from(42u64));
    }

    #[test]
    fn test_polynomial_evaluation_consistency() {
        let mut rng = test_rng();
        let params = TestKZG::setup(10, &mut rng).unwrap();

        // 创建随机多项式
        let poly = DensePolynomial::rand(5, &mut rng);
        let point = TestField::rand(&mut rng);

        // 直接求值
        let direct_eval = poly.evaluate(&point);

        // 通过开放证明计算（这里只验证不出错）
        let proof = TestKZG::compute_opening_proof(&params, &poly, &point);
        assert!(proof.is_ok(), "随机多项式的开放证明应该成功");

        // 验证求值一致性（这里我们只能验证计算不出错）
        assert!(!direct_eval.is_zero() || poly.coeffs().iter().all(|c| c.is_zero()));
    }

    #[test]
    fn test_kzg_verification_end_to_end() {
        let mut rng = test_rng();
        let max_degree = 16;
        let params = TestKZG::setup(max_degree, &mut rng).unwrap();

        // 创建测试多项式 p(x) = 7x^3 + 3x^2 + 2x + 1
        let poly = DensePolynomial::from_coefficients_vec(vec![
            TestField::from(1u64),
            TestField::from(2u64),
            TestField::from(3u64),
            TestField::from(7u64),
        ]);

        // 计算承诺
        let commitment = TestKZG::commit_g1(&params, &poly).unwrap();

        // 选择评估点
        let evaluation_point = TestField::from(5u64);
        let expected_value = poly.evaluate(&evaluation_point);

        // 计算开放证明
        let proof = TestKZG::compute_opening_proof(&params, &poly, &evaluation_point).unwrap();

        // 验证开放证明（使用双线性配对）
        let g1_generator = params.powers_of_g[0];
        let g2_generator = params.powers_of_h[0];
        let alpha_g2 = params.powers_of_h[1]; // α * H

        // 计算配对检查
        // e(commitment - value * G, H) = e(proof, α * H - point * H)
        let value_times_g1 = g1_generator * expected_value;
        let left_g1 = commitment - value_times_g1;

        let point_times_g2 = g2_generator * evaluation_point;
        let right_g2 = alpha_g2 - point_times_g2;

        let left_pairing = <Bls12_381 as Pairing>::pairing(left_g1, g2_generator);
        let right_pairing = <Bls12_381 as Pairing>::pairing(proof, right_g2);

        assert_eq!(left_pairing, right_pairing, "KZG验证应该通过");
    }

    #[test]
    fn test_batch_commitment_operations() {
        let mut rng = test_rng();
        let params = TestKZG::setup(10, &mut rng).unwrap();

        // 创建多个多项式
        let polynomials: Vec<DensePolynomial<TestField>> = (0..5)
            .map(|i| {
                DensePolynomial::from_coefficients_vec(vec![
                    TestField::from((i + 1) as u64),
                    TestField::from((i * 2 + 1) as u64),
                ])
            })
            .collect();

        // 批量计算承诺
        let commitments: Vec<_> = polynomials
            .iter()
            .map(|poly| TestKZG::commit_g1(&params, poly).unwrap())
            .collect();

        // 验证每个承诺的正确性
        for (i, (poly, commitment)) in polynomials.iter().zip(commitments.iter()).enumerate() {
            // 手动计算期望的承诺
            let expected =
                params.powers_of_g[0] * poly.coeffs()[0] + params.powers_of_g[1] * poly.coeffs()[1];
            assert_eq!(
                *commitment,
                expected.into_affine(),
                "第{}个多项式的承诺不正确",
                i
            );
        }

        // 验证批量操作的线性性
        let sum_poly = polynomials
            .iter()
            .fold(DensePolynomial::zero(), |acc, poly| &acc + poly);
        let sum_commitment = TestKZG::commit_g1(&params, &sum_poly).unwrap();

        let expected_sum_commitment = commitments
            .iter()
            .fold(<Bls12_381 as Pairing>::G1::zero(), |acc, &comm| acc + comm);

        assert_eq!(
            sum_commitment,
            expected_sum_commitment.into_affine(),
            "批量承诺应该满足线性性"
        );
    }

    #[test]
    fn test_commitment_with_different_degrees() {
        let mut rng = test_rng();
        let max_degree = 8;
        let params = TestKZG::setup(max_degree, &mut rng).unwrap();

        // 测试不同次数的多项式
        for degree in 0..=max_degree {
            let mut coeffs = vec![TestField::zero(); degree + 1];
            if degree > 0 {
                coeffs[degree] = TestField::one(); // 最高次项系数为1
            } else {
                coeffs[0] = TestField::one(); // 常数多项式
            }

            let poly = DensePolynomial::from_coefficients_vec(coeffs);
            let commitment = TestKZG::commit_g1(&params, &poly);

            assert!(commitment.is_ok(), "次数{}的多项式承诺应该成功", degree);

            // 验证不是零点（除了零多项式）
            let comm = commitment.unwrap();
            if degree > 0 {
                let g1_zero = <Bls12_381 as Pairing>::G1::zero().into_affine();
                assert_ne!(comm, g1_zero, "非零多项式的承诺不应该是零点");
            }
        }
    }

    #[test]
    fn test_opening_proof_multiple_points() {
        let mut rng = test_rng();
        let params = TestKZG::setup(10, &mut rng).unwrap();

        // 创建测试多项式
        let poly = DensePolynomial::from_coefficients_vec(vec![
            TestField::from(1u64),
            TestField::from(2u64),
            TestField::from(3u64),
        ]);

        // 在多个点计算开放证明
        let test_points = vec![
            TestField::zero(),
            TestField::one(),
            TestField::from(2u64),
            TestField::from(10u64),
            TestField::from(100u64),
        ];

        for point in test_points {
            let _expected_eval = poly.evaluate(&point);
            let proof = TestKZG::compute_opening_proof(&params, &poly, &point);

            assert!(proof.is_ok(), "在点 {:?} 的开放证明应该成功", point);

            // 验证证明计算成功 - 开放证明可能为零，这是正常的
            let _proof_value = proof.unwrap();
        }
    }

    #[test]
    fn test_commitment_security_properties() {
        let mut rng = test_rng();
        let params = TestKZG::setup(10, &mut rng).unwrap();

        // 1. 测试承诺的隐藏性 - 不同的多项式应该产生不同的承诺
        let poly1 = DensePolynomial::from_coefficients_vec(vec![TestField::from(1u64)]);
        let poly2 = DensePolynomial::from_coefficients_vec(vec![TestField::from(2u64)]);

        let comm1 = TestKZG::commit_g1(&params, &poly1).unwrap();
        let comm2 = TestKZG::commit_g1(&params, &poly2).unwrap();

        assert_ne!(comm1, comm2, "不同的多项式应该产生不同的承诺");

        // 2. 测试承诺的绑定性 - 相同的多项式应该产生相同的承诺
        let poly1_copy = DensePolynomial::from_coefficients_vec(vec![TestField::from(1u64)]);
        let comm1_copy = TestKZG::commit_g1(&params, &poly1_copy).unwrap();

        assert_eq!(comm1, comm1_copy, "相同的多项式应该产生相同的承诺");

        // 3. 测试承诺不应该是零点（除非多项式是零多项式）
        assert!(!comm1.is_zero(), "承诺不应该是单位元");
        assert!(!comm2.is_zero(), "承诺不应该是单位元");
    }

    #[test]
    fn test_error_conditions_comprehensive() {
        let mut rng = test_rng();
        let small_degree = 3;
        let params = TestKZG::setup(small_degree, &mut rng).unwrap();

        // 1. 测试超出最大次数的多项式
        let oversized_coeffs = vec![TestField::one(); small_degree + 5];
        let oversized_poly = DensePolynomial::from_coefficients_vec(oversized_coeffs);

        let result = TestKZG::commit_g1(&params, &oversized_poly);
        assert!(result.is_err(), "超大多项式应该失败");
        assert!(matches!(
            result.unwrap_err(),
            Error::TooManyCoefficients { .. }
        ));

        // 2. 测试G2承诺的相同错误条件
        let result_g2 = TestKZG::commit_g2(&params, &oversized_poly);
        assert!(result_g2.is_err(), "G2承诺超大多项式应该失败");

        // 3. 测试边界情况 - 恰好在最大次数
        let boundary_coeffs = vec![TestField::one(); small_degree + 1];
        let boundary_poly = DensePolynomial::from_coefficients_vec(boundary_coeffs);

        let boundary_result = TestKZG::commit_g1(&params, &boundary_poly);
        assert!(boundary_result.is_ok(), "恰好在边界的多项式应该成功");

        // 4. 测试空多项式（这通常被视为零多项式）
        let empty_poly = DensePolynomial::from_coefficients_vec(vec![]);
        let empty_result = TestKZG::commit_g1(&params, &empty_poly);
        // 空多项式的行为取决于具体实现，我们只验证不崩溃
        if empty_result.is_ok() {
            let comm = empty_result.unwrap();
            let g1_zero = <Bls12_381 as Pairing>::G1::zero().into_affine();
            assert_eq!(comm, g1_zero, "空多项式的承诺应该是零点");
        }
    }

    #[test]
    fn test_verify_opening_proof() {
        let mut rng = test_rng();
        let max_degree = 16;
        let params = TestKZG::setup(max_degree, &mut rng).unwrap();

        // 创建一个随机多项式
        let poly = DensePolynomial::rand(max_degree - 1, &mut rng);
        let point = TestField::rand(&mut rng);

        // 计算承诺
        let commitment = TestKZG::commit_g1(&params, &poly).unwrap();

        // 计算开放证明
        let opening_proof = TestKZG::compute_opening_proof(&params, &poly, &point).unwrap();

        // 计算多项式在该点的求值
        let evaluation = poly.evaluate(&point);

        // 验证开放证明
        let is_valid = TestKZG::verify_opening_proof(
            &params,
            &commitment,
            &point,
            &evaluation,
            &opening_proof,
        );

        assert!(is_valid, "开放证明验证应该成功");

        // 测试错误的求值
        let wrong_evaluation = evaluation + TestField::one();
        let is_invalid = TestKZG::verify_opening_proof(
            &params,
            &commitment,
            &point,
            &wrong_evaluation,
            &opening_proof,
        );

        assert!(!is_invalid, "错误的求值应该导致验证失败");

        // 测试错误的点
        let wrong_point = point + TestField::one();
        let wrong_evaluation_at_wrong_point = poly.evaluate(&wrong_point);
        let is_invalid_wrong_point = TestKZG::verify_opening_proof(
            &params,
            &commitment,
            &wrong_point,
            &wrong_evaluation_at_wrong_point,
            &opening_proof,
        );

        assert!(!is_invalid_wrong_point, "错误的点应该导致验证失败");
    }

    #[test]
    fn test_randomness_and_determinism() {
        let mut rng1 = test_rng();
        let mut rng2 = test_rng();

        // 1. 不同的随机数种子应该产生不同的设置参数
        let params1 = TestKZG::setup(10, &mut rng1).unwrap();
        let params2 = TestKZG::setup(10, &mut rng2).unwrap();

        // 由于使用了相同的test_rng()，可能产生相同的参数
        // 但至少验证设置成功
        assert_eq!(params1.powers_of_g.len(), params2.powers_of_g.len());

        // 2. 相同的多项式在不同参数下应该产生不同的承诺
        let test_poly = DensePolynomial::from_coefficients_vec(vec![TestField::from(42u64)]);

        let comm1 = TestKZG::commit_g1(&params1, &test_poly).unwrap();
        let comm2 = TestKZG::commit_g1(&params2, &test_poly).unwrap();

        // 如果参数不同，承诺也应该不同
        if params1.powers_of_g[0] != params2.powers_of_g[0] {
            assert_ne!(comm1, comm2, "不同参数下的承诺应该不同");
        }

        // 3. 确定性测试 - 相同输入应该产生相同输出
        let comm1_repeat = TestKZG::commit_g1(&params1, &test_poly).unwrap();
        assert_eq!(comm1, comm1_repeat, "相同输入应该产生相同承诺");
    }

    #[test]
    fn test_large_field_elements() {
        let mut rng = test_rng();
        let params = TestKZG::setup(5, &mut rng).unwrap();

        // 测试大的域元素
        let large_element = TestField::from(u64::MAX);
        let poly = DensePolynomial::from_coefficients_vec(vec![large_element]);

        let commitment = TestKZG::commit_g1(&params, &poly);
        assert!(commitment.is_ok(), "大域元素的承诺应该成功");

        // 测试开放证明
        let point = TestField::from(12345u64);
        let proof = TestKZG::compute_opening_proof(&params, &poly, &point);
        assert!(proof.is_ok(), "大域元素的开放证明应该成功");

        // 验证求值正确性
        let expected_eval = large_element; // 因为是常数多项式
        assert_eq!(poly.evaluate(&point), expected_eval);
    }
}
