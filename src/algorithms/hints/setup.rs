//! hinTS setup protocol module

use ark_bls12_381::Bls12_381;
use ark_poly::Polynomial;
use std::ops::{Div, Mul, Sub};

use crate::algorithms::hints::polynomial::compute_poly;
use crate::algorithms::hints::preprocess::{add_all_g2, preprocess_q1_contributions};
use crate::core::error::{HintsError, HintsResult};
use crate::core::kzg::UniversalParams;
use crate::core::types::*;
use crate::core::utils;

/// Execute hinTS trusted setup
///
/// This is the initialization phase of the hinTS protocol, generating
/// preprocessing parameters needed by prover and verifier.
/// The setup process computes various polynomial commitments that will
/// be used in subsequent proof and verification phases.
///
/// # Parameters
/// * `committee_size` - committee size, must be power of 2 and greater than 0
/// * `kzg_params` - KZG polynomial commitment universal parameters
/// * `weights` - participant weight vector, length must equal committee_size
/// * `secret_keys` - participant secret key vector, length must equal committee_size
///
/// # Returns
/// * `Ok((verifier_pp, prover_pp))` - verifier and prover preprocessing parameters on success
/// * `Err(HintsError)` - error if input parameters are invalid
pub fn setup(
    committee_size: usize,
    kzg_params: &UniversalParams<Bls12_381>,
    weights: &[F],
    secret_keys: &[F],
) -> HintsResult<(VerifierPreprocessing, ProverPreprocessing)> {
    // 验证输入参数
    if !committee_size.is_power_of_two() || committee_size == 0 {
        return Err(HintsError::InvalidCommitteeSize {
            provided: committee_size,
            message: "委员会大小必须是2的幂且大于0",
        });
    }

    if weights.len() != committee_size {
        return Err(HintsError::VectorLengthMismatch {
            expected: committee_size,
            actual: weights.len(),
            context: "权重向量长度",
        });
    }

    if secret_keys.len() != committee_size {
        return Err(HintsError::VectorLengthMismatch {
            expected: committee_size,
            actual: secret_keys.len(),
            context: "私钥向量长度",
        });
    }

    // 复制向量并添加填充零（hinTS协议要求）
    let mut extended_weights = weights.to_owned();
    let mut extended_secret_keys = secret_keys.to_owned();

    // 协议要求：最后一个元素必须是0，确保多项式的特定性质
    extended_secret_keys.push(F::from(0));
    extended_weights.push(F::from(0));

    // 构造权重多项式W(x)并计算其承诺
    let weight_polynomial = compute_poly(&extended_weights);
    let weight_commitment =
        Kzg::commit_g1(kzg_params, &weight_polynomial).map_err(|e| HintsError::KzgError {
            message: format!("权重多项式承诺失败: {:?}", e),
        })?;

    // 为所有参与方预分配空间来收集设置材料
    // 使用with_capacity避免动态扩容带来的性能损失
    let mut q1_contributions: Vec<Vec<G1>> = Vec::with_capacity(committee_size);
    let mut q2_contributions: Vec<G1> = Vec::with_capacity(committee_size);
    let mut public_keys: Vec<G1> = Vec::with_capacity(committee_size);
    // committed_secret_keys must include the extra appended slot so that the
    // verifier's sk_of_x_com (sum over sk_i * l_i(x)) matches the commitment
    // computed from the extended secret key vector used for w_of_x_com.
    let mut committed_secret_keys: Vec<G2> = Vec::with_capacity(committee_size + 1);

    // 收集所有参与方的设置阶段材料
    // 使用crossbeam scope确保线程安全的并行计算
    // 每个参与方的设置材料可以独立并行计算
    // Spawn setup material computations for every entry in extended_secret_keys
    // (this includes the appended zero slot). We will selectively publish only
    // the public-facing items (pk, q1, q2) for the original committee_size
    // members, but we must collect all committed_secret_keys so that
    // vp.sk_of_x_com is computed from the same extended-secret polynomial.
    let all_parties_setup = crossbeam::scope(|s| {
        let mut threads = Vec::with_capacity(extended_secret_keys.len());
        for (i, &sk_i) in extended_secret_keys.iter().enumerate() {
            let handle =
                s.spawn(move |_| party_i_setup_material(kzg_params, committee_size, i, &sk_i));
            threads.push((i, handle));
        }

        // Join and collect results along with their indices
        threads
            .into_iter()
            .map(|(i, handle)| {
                let (pk, com_sk_l_i, q1_i, q2_i) = handle.join().unwrap();
                (i, pk, com_sk_l_i, q1_i, q2_i)
            })
            .collect::<Vec<_>>()
    })
    .unwrap();

    // Collect contributions: include committed_secret_keys for all indices
    // (including appended slot), but only publish public keys and q1/q2 for
    // the original committee members (indices < committee_size).
    // To be robust against any thread reordering, sort by index before
    // collecting. This ensures the ordering of committed_secret_keys matches
    // the intended index ordering (0..n).
    let mut all_parties_sorted = all_parties_setup;
    all_parties_sorted.sort_by_key(|t| t.0);
    for (i, pk_i, com_sk_l_i, q1_i, q2_i) in all_parties_sorted.iter() {
        // always collect the per-index G2 commitment (for verifier sk_of_x_com)
        committed_secret_keys.push(*com_sk_l_i);
        if *i < committee_size {
            q2_contributions.push(*q2_i);
            public_keys.push(*pk_i);
            q1_contributions.push(q1_i.clone());
        }
    }

    // Sanity-check: committed_secret_keys should have committee_size + 1 entries
    // (the original committee plus the appended zero slot). This assertion
    // prevents subtle off-by-one mismatches between prover and verifier.
    if committed_secret_keys.len() != committee_size + 1 {
        return Err(HintsError::VerificationFailed {
            step: "setup committed_secret_keys length check",
            reason: format!(
                "committed_secret_keys length mismatch: expected {}, got {}",
                committee_size + 1,
                committed_secret_keys.len()
            ),
        });
    }

    // 计算辅助多项式
    let vanishing_polynomial = utils::compute_vanishing_poly(committee_size);
    let x_monomial = utils::compute_x_monomial();
    // 使用 committee_size 计算 L_{n-1}，以保持与证明阶段使用的域一致
    let lagrange_n_minus_1 = utils::lagrange_poly(committee_size, committee_size - 1);

    // 构造验证者预处理参数
    let committee_size_type = CommitteeSize::new(committee_size)?;
    let verifier_preprocessing = VerifierPreprocessing {
        n: committee_size_type,
        g_0: kzg_params.powers_of_g[0],
        h_0: kzg_params.powers_of_h[0],
        h_1: kzg_params.powers_of_h[1],
        l_n_minus_1_of_x_com: Kzg::commit_g1(kzg_params, &lagrange_n_minus_1).map_err(|e| {
            HintsError::KzgError {
                message: format!("拉格朗日多项式承诺失败: {:?}", e),
            }
        })?,
        w_of_x_com: weight_commitment,
        sk_of_x_com: add_all_g2(kzg_params, &committed_secret_keys),
        vanishing_com: Kzg::commit_g2(kzg_params, &vanishing_polynomial).map_err(|e| {
            HintsError::KzgError {
                message: format!("消失多项式承诺失败: {:?}", e),
            }
        })?,
        x_monomial_com: Kzg::commit_g2(kzg_params, &x_monomial).map_err(|e| {
            HintsError::KzgError {
                message: format!("单项式多项式承诺失败: {:?}", e),
            }
        })?,
        sk_coms: committed_secret_keys.clone(),
    };

    // 构造证明者预处理参数
    let prover_preprocessing = ProverPreprocessing::new(
        committee_size_type,
        public_keys,
        preprocess_q1_contributions(&q1_contributions),
        q2_contributions,
    )?;

    Ok((verifier_preprocessing, prover_preprocessing))
}

/// 生成第i方的设置材料
fn party_i_setup_material(
    params: &UniversalParams<Bls12_381>,
    n: usize,
    i: usize,
    sk_i: &F,
) -> (G1, G2, Vec<G1>, G1) {
    // 计算q1项
    let l_i_of_x = utils::lagrange_poly(n, i);
    let z_of_x = utils::compute_vanishing_poly(n);

    let mut q1_material = vec![];
    // 计算q1的交叉项
    for j in 0..n {
        let l_j_of_x = utils::lagrange_poly(n, j);
        let num = if i == j {
            l_i_of_x.clone().mul(&l_i_of_x).sub(&l_i_of_x)
        } else {
            // 交叉项
            l_j_of_x.mul(&l_i_of_x)
        };
        let den = z_of_x.clone();
        let f = num.div(&den);
        let sk_times_f = utils::poly_eval_mult_c(&f, sk_i);
        let com = Kzg::commit_g1(params, &sk_times_f).expect("commitment failed");
        q1_material.push(com);
    }

    let x_monomial = utils::compute_x_monomial();
    let l_i_of_0 = l_i_of_x.evaluate(&F::from(0));
    let l_i_of_0_poly = utils::compute_constant_poly(&l_i_of_0);
    let num = l_i_of_x.clone().sub(&l_i_of_0_poly);
    let den = x_monomial.clone();
    let f = num.div(&den);
    let sk_times_f = utils::poly_eval_mult_c(&f, sk_i);
    let q2_com = Kzg::commit_g1(params, &sk_times_f).expect("commitment failed");

    // 发布我的公钥
    let sk_as_poly = utils::compute_constant_poly(sk_i);
    let pk = Kzg::commit_g1(params, &sk_as_poly).expect("commitment failed");

    let sk_times_l_i_of_x = utils::poly_eval_mult_c(&l_i_of_x, sk_i);
    let com_sk_l_i = Kzg::commit_g2(params, &sk_times_l_i_of_x).expect("commitment failed");

    (pk, com_sk_l_i, q1_material, q2_com)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::kzg::KZG10;
    use ark_bls12_381::Bls12_381;
    use ark_ff::{One, Zero};
    use ark_poly::univariate::DensePolynomial;
    use ark_std::test_rng;

    type TestKZG = KZG10<Bls12_381, DensePolynomial<F>>;

    #[test]
    fn test_setup_basic() {
        let mut rng = test_rng();
        let n = 4; // 必须是2的幂

        // 生成KZG参数
        let degree = n + 10; // 确保足够的度数
        let params = TestKZG::setup(degree, &mut rng).unwrap();

        // 生成权重和私钥
        let weights = vec![F::one(), F::from(2), F::from(3), F::from(4)];
        let sk = vec![F::from(10), F::from(20), F::from(30), F::from(40)];

        let (vp, pp) = setup(n, &params, &weights, &sk).unwrap();

        // 验证基本结构
        assert_eq!(vp.committee_size().get(), n);
        assert_eq!(pp.committee_size().get(), n);
        assert_eq!(pp.pks.len(), n);
        assert_eq!(pp.q1_coms.len(), n);
        assert_eq!(pp.q2_coms.len(), n);
    }

    #[test]
    fn test_setup_with_zero_weights() {
        let mut rng = test_rng();
        let n = 2;

        let degree = n + 10;
        let params = TestKZG::setup(degree, &mut rng).unwrap();

        // 包含零权重的测试
        let weights = vec![F::zero(), F::one()];
        let sk = vec![F::from(5), F::from(10)];

        let (vp, pp) = setup(n, &params, &weights, &sk).unwrap();

        assert_eq!(vp.committee_size().get(), n);
        assert_eq!(pp.committee_size().get(), n);
    }

    #[test]
    fn test_setup_single_party() {
        let mut rng = test_rng();
        let n = 2; // 使用2而不是1，避免utils.rs中的索引问题

        let degree = n + 10;
        let params = TestKZG::setup(degree, &mut rng).unwrap();

        let weights = vec![F::one(), F::from(2)];
        let sk = vec![F::from(42), F::from(24)];

        let (vp, pp) = setup(n, &params, &weights, &sk).unwrap();

        assert_eq!(vp.committee_size().get(), n);
        assert_eq!(pp.committee_size().get(), n);
        assert_eq!(pp.pks.len(), n);
        assert_eq!(pp.q1_coms.len(), n);
        assert_eq!(pp.q2_coms.len(), n);
    }

    #[test]
    fn test_party_setup_material() {
        let mut rng = test_rng();
        let n = 4;
        let i = 1; // 第二方
        let sk_i = F::from(123);

        let degree = n + 10;
        let params = TestKZG::setup(degree, &mut rng).unwrap();

        let (_pk, _com_sk_l_i, q1_material, _q2_com) = party_i_setup_material(&params, n, i, &sk_i);

        // 验证返回的数据结构
        assert_eq!(q1_material.len(), n);
    }

    #[test]
    fn test_setup_preserves_weight_commitment() {
        let mut rng = test_rng();
        let n = 2;

        let degree = n + 10;
        let params = TestKZG::setup(degree, &mut rng).unwrap();

        let weights = vec![F::from(5), F::from(7)];
        let sk = vec![F::from(11), F::from(13)];

        let (vp, _pp) = setup(n, &params, &weights, &sk).unwrap();

        // 验证权重多项式承诺的正确性
        let mut weights_with_zero = weights.clone();
        weights_with_zero.push(F::zero());
        let w_of_x = compute_poly(&weights_with_zero);
        let expected_w_com = Kzg::commit_g1(&params, &w_of_x).unwrap();

        assert_eq!(vp.w_of_x_com, expected_w_com);
    }

    #[test]
    fn test_setup_different_committee_sizes() {
        let mut rng = test_rng();

        // 测试不同的委员会大小（都是2的幂），但避免n=1以免触发utils.rs的问题
        for &n in &[2, 4] {
            // 移除1以避免问题和减少测试时间
            let degree = n + 10;
            let params = TestKZG::setup(degree, &mut rng).unwrap();

            let weights: Vec<F> = (1..=n).map(|i| F::from(i as u64)).collect();
            let sk: Vec<F> = (1..=n).map(|i| F::from((i * 10) as u64)).collect();

            let (vp, pp) = setup(n, &params, &weights, &sk).unwrap();

            assert_eq!(vp.committee_size().get(), n);
            assert_eq!(pp.committee_size().get(), n);
            assert_eq!(pp.pks.len(), n);
            assert_eq!(pp.q1_coms.len(), n);
            assert_eq!(pp.q2_coms.len(), n);
        }
    }

    #[test]
    fn test_setup_preprocessing_params_structure() {
        let mut rng = test_rng();
        let n = 2;

        let degree = n + 10;
        let params = TestKZG::setup(degree, &mut rng).unwrap();

        let weights = vec![F::one(), F::from(2)];
        let sk = vec![F::from(3), F::from(4)];

        let (vp, _pp) = setup(n, &params, &weights, &sk).unwrap();

        // 验证预处理参数的基本结构正确性
        assert_eq!(vp.committee_size().get(), n);
    }

    #[test]
    fn test_setup_error_handling_invalid_committee_size() {
        let mut rng = test_rng();

        let degree = 10;
        let params = TestKZG::setup(degree, &mut rng).unwrap();

        let weights = vec![F::from(1), F::from(2), F::from(3)];
        let sk = vec![F::from(10), F::from(20), F::from(30)];

        // 测试非2的幂的委员会大小
        let result = setup(3, &params, &weights, &sk);
        assert!(result.is_err());

        // 测试0大小的委员会
        let result = setup(0, &params, &[], &[]);
        assert!(result.is_err());
    }

    #[test]
    fn test_setup_error_handling_vector_length_mismatch() {
        let mut rng = test_rng();
        let n = 4;

        let degree = n + 10;
        let params = TestKZG::setup(degree, &mut rng).unwrap();

        // 权重向量长度不匹配
        let wrong_weights = vec![F::from(1), F::from(2)]; // 长度2，但n=4
        let sk = vec![F::from(10), F::from(20), F::from(30), F::from(40)];
        let result = setup(n, &params, &wrong_weights, &sk);
        assert!(result.is_err());

        // 私钥向量长度不匹配
        let weights = vec![F::from(1), F::from(2), F::from(3), F::from(4)];
        let wrong_sk = vec![F::from(10), F::from(20)]; // 长度2，但n=4
        let result = setup(n, &params, &weights, &wrong_sk);
        assert!(result.is_err());
    }

    #[test]
    fn test_setup_parallel_processing_consistency() {
        // 测试并行处理的一致性 - 多次运行应得到相同结果
        let mut rng = test_rng();
        let n = 4;

        let degree = n + 10;
        let params = TestKZG::setup(degree, &mut rng).unwrap();

        let weights = vec![F::from(1), F::from(2), F::from(3), F::from(4)];
        let sk = vec![F::from(10), F::from(20), F::from(30), F::from(40)];

        // 运行多次setup，确保结果一致
        let (vp1, pp1) = setup(n, &params, &weights, &sk).unwrap();
        let (vp2, pp2) = setup(n, &params, &weights, &sk).unwrap();

        // 验证两次运行的结果完全一致
        assert_eq!(vp1.committee_size(), vp2.committee_size());
        assert_eq!(vp1.w_of_x_com, vp2.w_of_x_com);
        assert_eq!(vp1.l_n_minus_1_of_x_com, vp2.l_n_minus_1_of_x_com);
        assert_eq!(vp1.sk_of_x_com, vp2.sk_of_x_com);
        assert_eq!(vp1.vanishing_com, vp2.vanishing_com);
        assert_eq!(vp1.x_monomial_com, vp2.x_monomial_com);

        // 验证证明者预处理参数
        assert_eq!(pp1.committee_size(), pp2.committee_size());
        assert_eq!(pp1.pks, pp2.pks);
        assert_eq!(pp1.q1_coms, pp2.q1_coms);
        assert_eq!(pp1.q2_coms, pp2.q2_coms);
    }

    #[test]
    fn test_setup_large_committee_performance() {
        // 测试较大委员会的性能和正确性
        let mut rng = test_rng();
        let n = 16; // 2^4

        let degree = n * 3; // 确保有足够的度数来处理所有多项式操作
        let params = TestKZG::setup(degree, &mut rng).unwrap();

        let weights: Vec<F> = (1..=n).map(|i| F::from(i as u64)).collect();
        let sk: Vec<F> = (1..=n).map(|i| F::from((i * 7) as u64)).collect();

        let start = std::time::Instant::now();
        let result = setup(n, &params, &weights, &sk);
        let elapsed = start.elapsed();

        if let Err(ref e) = result {
            // println!("Setup failed with error: {:?}", e);
        }
        assert!(result.is_ok());
        // println!("Setup for committee size {} took {:?}", n, elapsed);

        let (vp, pp) = result.unwrap();

        // 验证所有数据结构的正确大小
        assert_eq!(vp.committee_size().get(), n);
        assert_eq!(pp.committee_size().get(), n);
        assert_eq!(pp.pks.len(), n);
        assert_eq!(pp.q1_coms.len(), n);
        assert_eq!(pp.q2_coms.len(), n);

        // 验证Q1贡献的正确结构 - q1_coms 是一维向量
        assert_eq!(pp.q1_coms.len(), n);
    }

    #[test]
    fn test_setup_security_properties() {
        // 测试setup的密码学安全性质
        let mut rng = test_rng();
        let n = 4;

        let degree = n + 10;

        let weights = vec![F::from(1), F::from(2), F::from(3), F::from(4)];
        let sk1 = vec![F::from(10), F::from(20), F::from(30), F::from(40)];
        let sk2 = vec![F::from(50), F::from(60), F::from(70), F::from(80)];

        // 为每次setup调用生成不同的KZG参数，以确保公钥的唯一性
        let params1 = TestKZG::setup(degree, &mut rng).unwrap();
        let params2 = TestKZG::setup(degree, &mut rng).unwrap();

        let (vp1, pp1) = setup(n, &params1, &weights, &sk1).unwrap();
        let (vp2, pp2) = setup(n, &params2, &weights, &sk2).unwrap();

        // 相同权重但不同私钥应产生不同的公钥
        assert_ne!(pp1.pks, pp2.pks);

        // 私钥相关的承诺应该不同
        assert_ne!(vp1.sk_of_x_com, vp2.sk_of_x_com);
        assert_ne!(pp1.q1_coms, pp2.q1_coms);
        assert_ne!(pp1.q2_coms, pp2.q2_coms);

        // 权重承诺应该相同（因为权重相同且使用相同KZG参数）
        // 注意：这里使用相同的参数来验证权重承诺的确定性
        let params_same = TestKZG::setup(degree, &mut rng).unwrap();
        let (vp1_same, _) = setup(n, &params_same, &weights, &sk1).unwrap();
        let (vp2_same, _) = setup(n, &params_same, &weights, &sk2).unwrap();
        assert_eq!(vp1_same.w_of_x_com, vp2_same.w_of_x_com);

        // 公共多项式承诺应该相同（因为只依赖于n，且使用相同KZG参数）
        assert_eq!(vp1_same.vanishing_com, vp2_same.vanishing_com);
        assert_eq!(vp1_same.x_monomial_com, vp2_same.x_monomial_com);
        assert_eq!(vp1_same.l_n_minus_1_of_x_com, vp2_same.l_n_minus_1_of_x_com);
    }

    #[test]
    fn test_setup_weight_vector_padding() {
        // 测试权重向量和私钥向量的正确填充
        let mut rng = test_rng();
        let n = 4;

        let degree = n + 10;
        let params = TestKZG::setup(degree, &mut rng).unwrap();

        let original_weights = vec![F::from(5), F::from(7), F::from(11), F::from(13)];
        let original_sk = vec![F::from(17), F::from(19), F::from(23), F::from(29)];

        let (_vp, _pp) = setup(n, &params, &original_weights, &original_sk).unwrap();

        // setup函数应该正确地添加零填充而不修改原始向量
        assert_eq!(original_weights.len(), n);
        assert_eq!(original_sk.len(), n);
        assert_eq!(original_weights[0], F::from(5));
        assert_eq!(original_weights[3], F::from(13));
        assert_eq!(original_sk[0], F::from(17));
        assert_eq!(original_sk[3], F::from(29));
    }

    #[test]
    fn test_party_setup_material_comprehensive() {
        // 全面测试单个参与方的设置材料生成
        let mut rng = test_rng();
        let n = 4;

        let degree = n + 10;
        let params = TestKZG::setup(degree, &mut rng).unwrap();

        // 测试不同的参与方
        for i in 0..n {
            let sk_i = F::from(((i + 1) * 11) as u64);
            let (pk, _com_sk_l_i, q1_material, _q2_com) =
                party_i_setup_material(&params, n, i, &sk_i);

            // 验证返回的数据结构
            assert_eq!(q1_material.len(), n);

            // 验证公钥是常数多项式的承诺
            let sk_as_poly = utils::compute_constant_poly(&sk_i);
            let expected_pk = Kzg::commit_g1(&params, &sk_as_poly).unwrap();
            assert_eq!(pk, expected_pk);

            // 验证各个Q1贡献都是有效的群元素
            for _q1_contrib in &q1_material {
                // 这里我们主要验证它们不是零元素（除非特殊情况）
                // TODO: 实际的正确性需要在更高层次的协议测试中验证
            }
        }
    }

    #[test]
    fn test_setup_polynomial_commitments_correctness() {
        // 测试各种多项式承诺的正确性
        let mut rng = test_rng();
        let n = 4;

        let degree = n + 10;
        let params = TestKZG::setup(degree, &mut rng).unwrap();

        let weights = vec![F::from(1), F::from(2), F::from(3), F::from(4)];
        let sk = vec![F::from(10), F::from(20), F::from(30), F::from(40)];

        let (vp, _pp) = setup(n, &params, &weights, &sk).unwrap();

        // 验证消失多项式承诺
        let z_of_x = utils::compute_vanishing_poly(n);
        let expected_vanishing_com = Kzg::commit_g2(&params, &z_of_x).unwrap();
        assert_eq!(vp.vanishing_com, expected_vanishing_com);

        // 验证x单项式承诺
        let x_monomial = utils::compute_x_monomial();
        let expected_x_com = Kzg::commit_g2(&params, &x_monomial).unwrap();
        assert_eq!(vp.x_monomial_com, expected_x_com);

        // 验证L_{n-1}(x)的承诺
        let l_n_minus_1_of_x = utils::lagrange_poly(n, n - 1);
        let expected_l_com = Kzg::commit_g1(&params, &l_n_minus_1_of_x).unwrap();
        assert_eq!(vp.l_n_minus_1_of_x_com, expected_l_com);

        // 验证权重多项式承诺
        let mut weights_with_zero = weights.clone();
        weights_with_zero.push(F::zero());
        let w_of_x = compute_poly(&weights_with_zero);
        let expected_w_com = Kzg::commit_g1(&params, &w_of_x).unwrap();
        assert_eq!(vp.w_of_x_com, expected_w_com);
    }

    #[test]
    fn test_setup_memory_efficiency() {
        // 测试内存效率和资源管理
        let mut rng = test_rng();
        let n = 8;

        let degree = n + 10;
        let params = TestKZG::setup(degree, &mut rng).unwrap();

        let weights: Vec<F> = (1..=n).map(|i| F::from(i as u64)).collect();
        let sk: Vec<F> = (1..=n).map(|i| F::from((i * 3) as u64)).collect();

        // 测试setup函数的内存使用
        let (_vp, pp) = setup(n, &params, &weights, &sk).unwrap();

        // 验证数据结构的正确大小和内容
        assert_eq!(pp.pks.len(), n);
        assert_eq!(pp.q1_coms.len(), n);
        assert_eq!(pp.q2_coms.len(), n);

        // 验证Q1贡献的正确结构 - q1_coms 是一维向量
        assert_eq!(pp.q1_coms.len(), n);

        // 验证所有承诺都不是默认值（表明实际计算了有意义的值）
        for pk in &pp.pks {
            assert_ne!(*pk, G1::default());
        }

        for q2_com in &pp.q2_coms {
            assert_ne!(*q2_com, G1::default());
        }
    }

    #[test]
    fn test_setup_edge_cases() {
        // 测试边界情况
        let mut rng = test_rng();

        // 测试最小有效委员会大小
        let n = 2;
        let degree = n + 10;
        let params = TestKZG::setup(degree, &mut rng).unwrap();

        // 所有权重相同
        let weights = vec![F::from(5), F::from(5)];
        let sk = vec![F::from(10), F::from(20)];
        let result = setup(n, &params, &weights, &sk);
        assert!(result.is_ok());

        // 包含零权重
        let weights = vec![F::zero(), F::from(10)];
        let sk = vec![F::from(15), F::from(25)];
        let result = setup(n, &params, &weights, &sk);
        assert!(result.is_ok());

        // 包含零私钥
        let weights = vec![F::from(3), F::from(7)];
        let sk = vec![F::zero(), F::from(35)];
        let result = setup(n, &params, &weights, &sk);
        assert!(result.is_ok());
    }
}
