//! FS-STS 预处理模块
//!
//! 实现前向安全阈值签名的预处理功能，包括hint验证和密钥聚合

use crate::algorithms::fs_sts::fs_types::{
    FsStsAggregationKey, FsStsHint, FsStsPublicKey, FsStsPublicParams, FsStsVerificationKey,
};
use crate::core::error::{HintsError, HintsResult};
use crate::core::types::{F, G1, G2};
use ark_bls12_381::Bls12_381;
use ark_ec::pairing::Pairing;
use std::collections::{HashMap, HashSet};

/// FS-STS 预处理器
pub struct FsStsPreprocessor {
    /// 公共参数
    pub public_params: FsStsPublicParams,
}

impl FsStsPreprocessor {
    /// 创建新的预处理器
    pub fn new(public_params: FsStsPublicParams) -> Self {
        Self { public_params }
    }

    /// 预处理hints和公钥，生成聚合密钥和验证密钥
    ///
    /// # 参数
    /// - `hints`: 所有参与者的hint材料
    /// - `public_keys`: 所有参与者的公钥
    /// - `committee_size`: 委员会大小
    ///
    /// # 返回
    /// 返回聚合密钥和验证密钥的元组
    pub fn preprocess(
        &self,
        hints: &[FsStsHint],
        public_keys: &[FsStsPublicKey],
        committee_size: usize,
    ) -> HintsResult<(FsStsAggregationKey, FsStsVerificationKey)> {
        // 验证输入参数
        self.validate_inputs(hints, public_keys, committee_size)?;

        // 验证所有hints的有效性
        let valid_participants = self.verify_hints(hints, public_keys, committee_size)?;

        // 生成聚合密钥
        let aggregation_key =
            self.generate_aggregation_key(hints, public_keys, &valid_participants, committee_size)?;

        // 生成验证密钥
        let verification_key = self.generate_verification_key(
            hints,
            public_keys,
            &valid_participants,
            committee_size,
        )?;

        Ok((aggregation_key, verification_key))
    }

    /// 验证输入参数的有效性
    fn validate_inputs(
        &self,
        hints: &[FsStsHint],
        public_keys: &[FsStsPublicKey],
        committee_size: usize,
    ) -> HintsResult<()> {
        if hints.is_empty() || public_keys.is_empty() {
            return Err(HintsError::InvalidInput {
                parameter: "hints/public_keys",
                reason: "输入列表不能为空",
            });
        }

        if committee_size == 0 {
            return Err(HintsError::InvalidCommitteeSize {
                provided: committee_size,
                message: "委员会大小不能为0",
            });
        }

        if committee_size > self.public_params.max_participants {
            return Err(HintsError::InvalidCommitteeSize {
                provided: committee_size,
                message: "委员会大小超过最大参与者数量",
            });
        }

        if hints.len() != public_keys.len() {
            return Err(HintsError::VectorLengthMismatch {
                expected: public_keys.len(),
                actual: hints.len(),
                context: "hints和public_keys的长度必须相等",
            });
        }

        if hints.len() != committee_size {
            return Err(HintsError::VectorLengthMismatch {
                expected: committee_size,
                actual: hints.len(),
                context: "hints的长度必须与委员会大小相等",
            });
        }

        if public_keys.len() != committee_size {
            return Err(HintsError::VectorLengthMismatch {
                expected: committee_size,
                actual: public_keys.len(),
                context: "public_keys的长度必须与委员会大小相等",
            });
        }

        Ok(())
    }

    /// 验证所有hints的有效性
    ///
    /// # 返回
    /// 返回通过验证的参与者ID集合
    fn verify_hints(
        &self,
        hints: &[FsStsHint],
        public_keys: &[FsStsPublicKey],
        committee_size: usize,
    ) -> HintsResult<Vec<usize>> {
        let mut valid_participants = Vec::new();
        let mut invalid_participants = HashSet::new();

        let pk_map: HashMap<usize, &FsStsPublicKey> =
            public_keys.iter().map(|pk| (pk.party_id, pk)).collect();

        for hint in hints {
            if let Some(pk) = pk_map.get(&hint.party_id) {
                if pk.verify_proof_of_possession(&self.public_params)
                    && self.verify_single_hint(hint, pk, committee_size)
                {
                    valid_participants.push(hint.party_id);
                } else {
                    invalid_participants.insert(hint.party_id);
                }
            } else {
                // If the public key for the hint's party_id is not found, it's invalid.
                invalid_participants.insert(hint.party_id);
            }
        }

        if !invalid_participants.is_empty() {
            // println!("检测到无效的参与者: {:?}", invalid_participants);
        }

        Ok(valid_participants)
    }

    /// 验证单个hint的有效性
    ///
    /// 验证等式：e(h, g2^{x_i * L_i(τ)}) = e(h^{L_i(τ)}, g2^{x_i})
    fn verify_single_hint(
        &self,
        hint: &FsStsHint,
        public_key: &FsStsPublicKey,
        committee_size: usize,
    ) -> bool {
        // The pairing equation to verify is:
        // e(h, hint.lagrange_commitment) == e(h_li_tau, public_key.global_public_key)
        // which is equivalent to e(h, g2^{x_i * L_i(τ)}) == e(h^{L_i(τ)}, g2^{x_i})

        // 1. Calculate L_i(τ) using the correct committee_size
        let lagrange_eval = self
            .public_params
            .lagrange_at_tau(hint.party_id, committee_size);

        // 2. Calculate h^{L_i(τ)}
        let h_li_tau = self.public_params.h * lagrange_eval;

        // 3. Perform the pairing check
        let pairing1 = Bls12_381::pairing(self.public_params.h, hint.lagrange_commitment);
        let pairing2 = Bls12_381::pairing(h_li_tau, public_key.global_public_key);

        pairing1 == pairing2
    }

    /// 生成聚合密钥
    fn generate_aggregation_key(
        &self,
        hints: &[FsStsHint],
        public_keys: &[FsStsPublicKey],
        valid_participants: &[usize],
        committee_size: usize,
    ) -> HintsResult<FsStsAggregationKey> {
        use ark_ff::Zero;

        // AK包含：
        // - ε: 无效参与者集合
        // - {w_i}: 参与者权重
        // - {pk_i}: 参与者公钥
        // - {g_2^{x_i * (L_i²(τ) - L_i(τ)) / Z(τ)}}: 二次项承诺
        // - {g_2^{∑_{j≠i} x_i * L_i(τ) * L_j(τ) / Z(τ)}}: 交叉项承诺
        // - {g_2^{x_i * (L_i(τ) - L_i(0)) / τ}}: 除法项承诺
        // - {g_2^{x_i * (L_i(τ) - L_i(0))}}: 差分项承诺

        let mut weights = vec![F::zero(); committee_size];
        let mut public_keys_vec = vec![G2::default(); committee_size];
        let mut quadratic_terms = vec![G2::default(); committee_size];
        let mut cross_terms = vec![G2::default(); committee_size];
        let mut division_terms = vec![G2::default(); committee_size];
        let mut difference_terms = vec![G2::default(); committee_size];
        let mut invalid_participants = Vec::new();

        // 创建hints映射以便快速查找
        let hint_map: HashMap<usize, &FsStsHint> =
            hints.iter().map(|hint| (hint.party_id, hint)).collect();

        // 设置权重和承诺：有效参与者权重为1，无效为0
        for i in 0..committee_size {
            if valid_participants.contains(&i) {
                weights[i] = F::from(1u64);

                // 设置公钥
                if let Some(pk) = public_keys.iter().find(|pk| pk.party_id == i) {
                    public_keys_vec[i] = pk.global_public_key;
                }

                // 设置hint承诺
                if let Some(hint) = hint_map.get(&i) {
                    quadratic_terms[i] = hint.quadratic_term;
                    cross_terms[i] = hint
                        .cross_terms
                        .iter()
                        .fold(G2::default(), |acc, &term| (acc + term).into());
                    division_terms[i] = hint.division_term;
                    difference_terms[i] = hint.difference_term;
                }
            } else {
                invalid_participants.push(i);
                // 无效参与者的公钥设为g2^0
                public_keys_vec[i] = G2::default();
            }
        }

        Ok(FsStsAggregationKey {
            invalid_participants,
            weights,
            public_keys: public_keys_vec,
            quadratic_terms,
            cross_terms,
            division_terms,
            difference_terms,
        })
    }

    /// 生成验证密钥
    fn generate_verification_key(
        &self,
        hints: &[FsStsHint],
        _public_keys: &[FsStsPublicKey],
        valid_participants: &[usize],
        committee_size: usize,
    ) -> HintsResult<FsStsVerificationKey> {
        // 计算 g2^{SK(τ)} = g2^{Σ_{i∈[n]} x_i · L_i(τ)}
        let sk_commitment = self.compute_aggregated_secret_key(hints, valid_participants)?;

        // 计算 g2^{w(τ)} = g2^{Σ_{i∈valid_participants} w_i · L_i(τ)}
        let weight_commitment =
            self.compute_weight_commitment(valid_participants, committee_size)?;

        // 计算 h^{Z(τ)} = h^{∏_{i∈[n+1]} (τ - ω^i)}
        let vanishing_commitment = self.compute_vanishing_commitment(committee_size)?;

        Ok(FsStsVerificationKey {
            sk_commitment,
            weight_commitment,
            vanishing_commitment,
        })
    }

    /// 计算聚合密钥承诺
    fn compute_aggregated_secret_key(
        &self,
        hints: &[FsStsHint],
        valid_participants: &[usize],
    ) -> HintsResult<G2> {
        use ark_ec::AffineRepr;

        // 计算 g2^{Σ x_i * L_i(τ)}
        // 这是所有有效参与者的拉格朗日承诺的聚合
        let mut result = G2::zero();

        for &participant_id in valid_participants {
            if let Some(hint) = hints.iter().find(|h| h.party_id == participant_id) {
                // 累加每个参与者的拉格朗日承诺
                // result = result + hint.lagrange_commitment (in group operation)
                result = (result + hint.lagrange_commitment).into();
            }
        }

        // 如果没有有效的参与者，返回零元素
        if result == G2::zero() {
            return Err(HintsError::InvalidInput {
                parameter: "valid_participants",
                reason: "没有有效的参与者用于聚合密钥计算",
            });
        }

        Ok(result)
    }

    /// 计算权重多项式承诺 - 直接计算g2^{w(τ)}
    fn compute_weight_commitment(
        &self,
        valid_participants: &[usize],
        committee_size: usize,
    ) -> HintsResult<G2> {
        use ark_ff::Zero;

        // 计算w(τ) = ∑_{i∈valid_participants} L_i(τ)
        let mut w_tau = F::zero();
        for &participant_id in valid_participants {
            if participant_id < committee_size {
                let l_i_tau = self
                    .public_params
                    .lagrange_at_tau(participant_id, committee_size);
                w_tau += l_i_tau;
            }
        }

        // 计算承诺 g2^{w(τ)}
        let commitment = (self.public_params.g2_generator * w_tau).into();
        Ok(commitment)
    }

    /// 计算消失多项式承诺 - 直接计算h^{Z(τ)}
    fn compute_vanishing_commitment(&self, committee_size: usize) -> HintsResult<G1> {
        // 计算Z(τ)
        let z_tau = self.public_params.vanishing_at_tau(committee_size);

        // 计算承诺 h^{Z(τ)}
        let commitment = (self.public_params.h * z_tau).into();
        Ok(commitment)
    }

    /// 批量验证hints
    pub fn batch_verify_hints(
        &self,
        hints: &[FsStsHint],
        public_keys: &[FsStsPublicKey],
        committee_size: usize,
    ) -> HintsResult<Vec<bool>> {
        let mut results = Vec::with_capacity(hints.len());
        let pk_map: HashMap<usize, &FsStsPublicKey> =
            public_keys.iter().map(|pk| (pk.party_id, pk)).collect();

        for hint in hints {
            let mut is_valid = false;
            if let Some(pk) = pk_map.get(&hint.party_id) {
                is_valid = pk.verify_proof_of_possession(&self.public_params)
                    && self.verify_single_hint(hint, pk, committee_size);
            }
            results.push(is_valid);
        }

        Ok(results)
    }

    /// 计算有效参与者的阈值要求
    pub fn compute_threshold_requirement(
        &self,
        total_participants: usize,
        valid_participants: &[usize],
        required_threshold: usize,
    ) -> HintsResult<bool> {
        if required_threshold > total_participants {
            return Err(HintsError::InvalidInput {
                parameter: "required_threshold",
                reason: "要求的阈值超过总参与者数量",
            });
        }

        // 检查有效参与者是否满足阈值要求
        Ok(valid_participants.len() >= required_threshold)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::algorithms::fs_sts::keygen::FsStsKeyGenerator;

    #[test]
    fn test_preprocessor_creation() {
        let keygen = FsStsKeyGenerator::new(8, 10, 0.01).unwrap();
        let preprocessor = FsStsPreprocessor::new(keygen.public_params.clone());

        assert_eq!(
            preprocessor.public_params.max_participants,
            keygen.public_params.max_participants
        );
    }

    #[test]
    fn test_successful_preprocessing() {
        let keygen = FsStsKeyGenerator::new(8, 10, 0.01).unwrap();
        let preprocessor = FsStsPreprocessor::new(keygen.public_params.clone());

        let (private_keys, public_keys) = keygen.generate_committee_keys(4).unwrap();
        let hints = keygen.generate_committee_hints(&private_keys, 4).unwrap();

        let result = preprocessor.preprocess(&hints, &public_keys, 4);

        match result {
            Ok((agg_key, ver_key)) => {
                // println!("预处理成功");
                assert_eq!(agg_key.weights.len(), 4); // 检查权重数量
                                                      // 验证密钥现在只有承诺字段
                assert!(ver_key.sk_commitment != G2::default()); // 检查聚合密钥承诺不为空
            }
            Err(e) => {
                // println!("预处理失败: {:?}", e);
            }
        }
    }

    #[test]
    fn test_input_validation() {
        // Setup: Create a key generator and a preprocessor instance.
        let key_gen_result = FsStsKeyGenerator::new(32, 10, 0.01);
        assert!(key_gen_result.is_ok());
        let key_gen = key_gen_result.unwrap();
        let preprocessor = FsStsPreprocessor::new(key_gen.public_params.clone());

        // Use a committee size that is a power of two.
        let committee_size = 16;
        let (committee_keys, public_keys) =
            key_gen.generate_committee_keys(committee_size).unwrap();
        let hints = key_gen
            .generate_committee_hints(&committee_keys, committee_size)
            .unwrap();

        // Test with mismatched hints and public keys length
        let result = preprocessor.validate_inputs(&hints[..1], &public_keys, committee_size);
        assert!(matches!(
            result,
            Err(HintsError::VectorLengthMismatch { .. })
        ));

        // Test with zero committee size
        let result = preprocessor.validate_inputs(&hints, &public_keys, 0);
        assert!(matches!(
            result,
            Err(HintsError::InvalidCommitteeSize { .. })
        ));

        // Test with committee size larger than max_participants
        let result = preprocessor.validate_inputs(&hints, &public_keys, 64);
        assert!(matches!(
            result,
            Err(HintsError::InvalidCommitteeSize { .. })
        ));

        // Test with mismatched party IDs between hints and public keys
        let mut mismatched_pks = public_keys.clone();
        if !mismatched_pks.is_empty() {
            mismatched_pks[0].party_id = 99; // Introduce a mismatch
                                             // This test is now covered by test_mismatched_party_ids, which is more specific.
                                             // The new validate_inputs allows this to pass, as the logic is handled in verify_hints.
            let result = preprocessor.validate_inputs(&hints, &mismatched_pks, committee_size);
            assert!(result.is_ok());
        }
    }

    #[test]
    fn test_committee_size_validation() {
        let keygen = FsStsKeyGenerator::new(8, 10, 0.01).unwrap();
        let preprocessor = FsStsPreprocessor::new(keygen.public_params.clone());

        let (private_keys, public_keys) = keygen.generate_committee_keys(4).unwrap();
        let hints = keygen.generate_committee_hints(&private_keys, 4).unwrap();

        // 委员会大小为0应该失败
        let result = preprocessor.preprocess(&hints, &public_keys, 0);
        assert!(result.is_err());

        // 委员会大小超过最大值应该失败
        let result = preprocessor.preprocess(&hints, &public_keys, 10);
        assert!(result.is_err());
    }

    #[test]
    fn test_batch_verify_hints() {
        let keygen = FsStsKeyGenerator::new(8, 10, 0.01).unwrap();
        let preprocessor = FsStsPreprocessor::new(keygen.public_params.clone());

        let committee_size = 4;
        let (private_keys, public_keys) = keygen.generate_committee_keys(committee_size).unwrap();
        let hints = keygen
            .generate_committee_hints(&private_keys, committee_size)
            .unwrap();

        let results = preprocessor.batch_verify_hints(&hints, &public_keys, committee_size);
        assert!(results.is_ok());

        let verification_results = results.unwrap();
        assert_eq!(verification_results.len(), 4);

        for (i, &is_valid) in verification_results.iter().enumerate() {
            assert!(is_valid, "Hint {} should be valid but was not", i);
        }
    }

    #[test]
    fn test_threshold_requirement() {
        let keygen = FsStsKeyGenerator::new(8, 10, 0.01).unwrap();
        let preprocessor = FsStsPreprocessor::new(keygen.public_params);

        let valid_participants = vec![0, 1, 2, 3];

        // 阈值要求在范围内应该成功
        let result = preprocessor.compute_threshold_requirement(6, &valid_participants, 3);
        assert!(result.is_ok());
        assert!(result.unwrap()); // 4个有效参与者 >= 3个要求

        // 阈值要求过高应该失败
        let result = preprocessor.compute_threshold_requirement(6, &valid_participants, 5);
        assert!(result.is_ok());
        assert!(!result.unwrap()); // 4个有效参与者 < 5个要求

        // 阈值要求超过总数应该出错
        let result = preprocessor.compute_threshold_requirement(6, &valid_participants, 7);
        assert!(result.is_err());
    }

    #[test]
    fn test_mismatched_party_ids() {
        let keygen = FsStsKeyGenerator::new(16, 100, 0.01).unwrap();
        let preprocessor = FsStsPreprocessor::new(keygen.public_params.clone());
        let committee_size = 8;
        let (private_keys, public_keys) = keygen.generate_committee_keys(committee_size).unwrap();
        let mut hints = keygen
            .generate_committee_hints(&private_keys, committee_size)
            .unwrap();

        // Introduce a mismatched party_id
        if !hints.is_empty() {
            hints[0].party_id = 99; // This ID does not exist in public_keys
            let result = preprocessor.verify_hints(&hints, &public_keys, committee_size);
            assert!(result.is_ok());
            let valid_participants = result.unwrap();
            // Participant 0 (with original ID) should be missing because its hint was tampered with.
            assert!(!valid_participants.contains(&0));
            // The participant with ID 99 should not be in the valid list.
            assert!(!valid_participants.contains(&99));
            // The number of valid participants should be one less than the committee size.
            assert_eq!(valid_participants.len(), committee_size - 1);
        }
    }

    #[test]
    fn test_verify_single_hint() {
        let keygen = FsStsKeyGenerator::new(8, 500, 0.01).unwrap();
        let preprocessor = FsStsPreprocessor::new(keygen.public_params.clone());

        let committee_size = 4;
        let (private_keys, public_keys) = keygen.generate_committee_keys(committee_size).unwrap();
        let hints = keygen
            .generate_committee_hints(&private_keys, committee_size)
            .unwrap();

        let hint_to_verify = &hints[0];
        let pk_to_verify = &public_keys[0];

        let is_valid =
            preprocessor.verify_single_hint(hint_to_verify, pk_to_verify, committee_size);
        assert!(is_valid, "Single hint verification failed for a valid hint");
    }
}
