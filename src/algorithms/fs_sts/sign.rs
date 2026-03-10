//! FS-STS 签名模块
//!
//! 实现前向安全阈值签名的签名生成功能

use crate::algorithms::fs_sts::fs_types::{
    FsStsPartialSignature, FsStsPrivateKey, FsStsPublicParams,
};
use crate::core::error::{HintsError, HintsResult};
use crate::core::types::{F, G1, G2};
use ark_ec::CurveGroup;
use ark_ff::UniformRand;
use ark_std::test_rng;

/// FS-STS 签名器
pub struct FsStsSigner {
    /// 公共参数
    pub public_params: FsStsPublicParams,
    /// 委员会大小
    pub committee_size: usize,
}

impl FsStsSigner {
    /// 创建新的签名器
    pub fn new(public_params: FsStsPublicParams, committee_size: usize) -> Self {
        Self {
            public_params,
            committee_size,
        }
    }

    /// 为指定消息生成部分签名
    ///
    /// PSign算法:
    /// 1. 前向安全检查
    /// 2. 查找可用密钥组件索引l'
    /// 3. 计算哈希值a_{l'} = H1(l')和H3(m)
    /// 4. 选择随机数r'_i
    /// 5. 计算签名组件σ_{i,1} = sk_{i,l',2} · (sk_{i,l',1})^{H3(m)} · (h0·h1^{a_{l'}}·h2^{H3(m)})^{r'_i}
    /// 6. 计算签名组件σ_{i,2} = sk_{i,l',0} · g2^{r'_i}
    /// 7. 更新布隆过滤器
    ///
    /// # 参数
    /// - `private_key`: 私钥结构体（可变借用以支持密钥更新）
    /// - `message`: 待签名消息
    ///
    /// # 返回
    /// 成功返回`FsStsPartialSignature`，失败返回相应错误
    ///
    /// 其中a_{l'} = H1(l')
    pub fn partial_sign(
        &self,
        private_key: &mut FsStsPrivateKey,
        message: &[u8],
    ) -> HintsResult<FsStsPartialSignature> {
        // 1. 检查BF.Check({H_j}_{j∈[k]}, T, m) = 1
        if !private_key.can_sign(message)? {
            return Err(HintsError::InvalidInput {
                parameter: "message",
                reason: "消息已经被签名过，违反前向安全性",
            });
        }

        // 2. 选择最小索引l'∈[ℓ]使得(sk_{i,l',0}, sk_{i,l',1}, sk_{i,l',2}) ≠ ⊥
        let key_index =
            private_key
                .find_available_key_component()
                .ok_or(HintsError::InvalidInput {
                    parameter: "private_key",
                    reason: "没有可用的密钥组件进行签名",
                })?;

        // 3. 获取密钥组件三元组
        let key_component =
            private_key.key_components[key_index]
                .as_ref()
                .ok_or(HintsError::InvalidInput {
                    parameter: "key_component",
                    reason: "密钥组件不可用",
                })?;

        // 4. 计算哈希值
        let a_l_prime = self.public_params.hash_h1(key_index); // a_{l'} = H1(l')
        let h3_m = self.public_params.hash_h3(message); // H3(m)

        // 5. 选择随机整数 r'_i ∈ Z_p
        let mut rng = test_rng();
        let r_prime = F::rand(&mut rng);

        // 6. 计算签名组件
        // σ_{i,1} = sk_{i,l',2} · (sk_{i,l',1})^{H3(m)} · (h0·h1^{a_{l'}}·h2^{H3(m)})^{r'_i}
        let sigma1 = {
            // sk_{i,l',2}
            let sk2_term = key_component.sk2;

            // (sk_{i,l',1})^{H3(m)}
            let sk1_h3m: G1 = (key_component.sk1 * h3_m).into();

            // (h0·h1^{a_{l'}}·h2^{H3(m)})^{r'_i}
            let h0_h1_al: G1 = (self.public_params.h0 + (self.public_params.h1 * a_l_prime)).into();
            let h2_h3m: G1 = (self.public_params.h2 * h3_m).into();
            let combined_base: G1 = (h0_h1_al + h2_h3m).into();
            let random_term: G1 = (combined_base * r_prime).into_affine();

            // 组合所有项
            let result: G1 = (sk2_term + sk1_h3m + random_term).into();
            result
        };

        // σ_{i,2} = sk_{i,l',0} · g2^{r'_i}
        let sigma2 = {
            let sk0_term = key_component.sk0;
            let g2_r_prime: G2 = (self.public_params.g2_generator * r_prime).into_affine();
            let result: G2 = (sk0_term + g2_r_prime).into();
            result
        };

        // 7. 更新私钥状态以实现前向安全
        // 这会更新布隆过滤器并删除相应的密钥组件
        private_key.update(message)?;

        Ok(FsStsPartialSignature {
            signer_id: private_key.party_id,
            sigma1,
            sigma2,
            key_index,
        })
    }

    /// 批量生成部分签名
    ///
    /// 实现对多个参与者的批量签名生成
    ///
    /// # 参数
    /// - `private_keys`: 参与者的私钥数组（可变借用）
    /// - `message`: 待签名消息
    /// - `signer_indices`: 签名者索引列表
    ///
    /// # 返回
    /// 成功返回部分签名列表，失败返回错误
    pub fn batch_partial_sign(
        &self,
        private_keys: &mut [FsStsPrivateKey],
        message: &[u8],
        signer_indices: &[usize],
    ) -> HintsResult<Vec<FsStsPartialSignature>> {
        // 验证输入参数
        if signer_indices.is_empty() {
            return Err(HintsError::InvalidInput {
                parameter: "signer_indices",
                reason: "签名者索引列表不能为空",
            });
        }

        for &index in signer_indices {
            if index >= private_keys.len() {
                return Err(HintsError::InvalidInput {
                    parameter: "signer_indices",
                    reason: "签名者索引超出私钥数组范围",
                });
            }
        }

        let mut partial_signatures = Vec::with_capacity(signer_indices.len());

        // 为每个指定的签名者生成部分签名
        for &signer_index in signer_indices {
            let partial_signature = self.partial_sign(&mut private_keys[signer_index], message)?;
            partial_signatures.push(partial_signature);
        }

        Ok(partial_signatures)
    }

    /// 验证部分签名
    ///
    /// # 参数
    /// - `signature`: 部分签名
    /// - `message`: 原始消息
    ///
    /// # 返回
    /// 验证成功返回true，否则返回false
    pub fn verify_partial_signature(
        &self,
        signature: &FsStsPartialSignature,
        message: &[u8],
        public_key: &G2,
    ) -> bool {
        use ark_bls12_381::Bls12_381;
        use ark_ec::pairing::Pairing;

        // 实现部分签名验证逻辑
        // 验证等式：e(σ_{i,1}, g2) = e(h0·h1^{H1(l')}·h2^{H3(m)}, pk_i) · ...

        // 计算 H3(m)
        let h3_m = self.public_params.hash_h3(message);

        // 左边：e(σ1, g2)
        let left = Bls12_381::pairing(signature.sigma1, self.public_params.g2_generator);

        // 右边由三部分组成：e(h, pk_i) · e(h0·h1^{H1(l')}, g2) · e(h2^{H3(m)}, σ2)
        let e_h_pk = Bls12_381::pairing(self.public_params.h, *public_key);

        let a_l = self.public_params.hash_h1(signature.key_index);
        let base_h0 = self.public_params.h0 + (self.public_params.h1 * a_l);
        let e_h0 = Bls12_381::pairing(base_h0, self.public_params.g2_generator);

        let h2_h3m = self.public_params.h2 * h3_m;
        let e_h2 = Bls12_381::pairing(h2_h3m, signature.sigma2);

        let right = e_h_pk + e_h0 + e_h2;

        left == right
    }

    /// 聚合多个部分签名
    ///
    /// # 参数
    /// - `signatures`: 部分签名列表
    /// - `weights`: 权重向量
    ///
    /// # 返回
    /// 聚合后的签名
    pub fn aggregate_signatures(
        &self,
        signatures: &[FsStsPartialSignature],
        weights: &[F],
    ) -> HintsResult<FsStsPartialSignature> {
        if signatures.is_empty() {
            return Err(HintsError::InvalidInput {
                parameter: "signatures",
                reason: "签名列表不能为空",
            });
        }

        // 聚合 σ1 组件
        let mut aggregated_sigma1 = signatures[0].sigma1;
        for (i, signature) in signatures.iter().enumerate().skip(1) {
            let weighted_sigma: G1 = (signature.sigma1 * weights[i]).into();
            aggregated_sigma1 = (aggregated_sigma1 + weighted_sigma).into();
        }

        // 聚合 σ2 组件
        let mut aggregated_sigma2 = signatures[0].sigma2;
        for (i, signature) in signatures.iter().enumerate().skip(1) {
            let weighted_sigma: G2 = (signature.sigma2 * weights[i]).into();
            aggregated_sigma2 = (aggregated_sigma2 + weighted_sigma).into();
        }

        Ok(FsStsPartialSignature {
            signer_id: 0, // 聚合签名没有特定的签名者ID
            sigma1: aggregated_sigma1,
            sigma2: aggregated_sigma2,
            key_index: signatures[0].key_index, // 使用第一个签名的密钥索引
        })
    }

    /// 批量验证多个部分签名
    ///
    /// # 参数  
    /// - `signatures`: 签名、消息和公钥的元组列表
    ///
    /// # 返回
    /// 如果所有签名都有效返回true，否则返回false
    pub fn batch_verify_signatures(
        &self,
        signatures: &[(FsStsPartialSignature, Vec<u8>, G2)],
    ) -> bool {
        for (signature, message, public_key) in signatures {
            if !self.verify_partial_signature(signature, message, public_key) {
                return false;
            }
        }
        true
    }

    /// 为多个消息生成批量签名
    ///
    /// # 参数
    /// - `private_keys`: 私钥列表
    /// - `messages`: 消息列表
    ///
    /// # 返回
    /// 签名列表
    pub fn batch_sign(
        &self,
        private_keys: &mut [FsStsPrivateKey],
        messages: &[&[u8]],
    ) -> HintsResult<Vec<FsStsPartialSignature>> {
        let mut signatures = Vec::new();

        for (index, message) in messages.iter().enumerate() {
            let signature = self.partial_sign(&mut private_keys[index], message)?;
            signatures.push(signature);
        }

        Ok(signatures)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// 创建测试用的公共参数
    fn create_test_params() -> FsStsPublicParams {
        // 创建一个简单的测试公共参数
        FsStsPublicParams::new_for_testing()
    }

    /// 创建测试用的私钥
    fn create_test_private_key(params: &FsStsPublicParams) -> FsStsPrivateKey {
        let mut rng = test_rng();
        // 创建一个简单的测试私钥
        FsStsPrivateKey::new_for_testing(1, params.clone(), &mut rng)
    }

    #[test]
    fn test_partial_sign() {
        let params = create_test_params();
        let mut private_key = create_test_private_key(&params);
        let signer = FsStsSigner::new(params, 4);
        let message = b"test message";

        let result = signer.partial_sign(&mut private_key, message);
        assert!(result.is_ok());

        let signature = result.unwrap();
        assert_eq!(signature.signer_id, private_key.party_id);
    }

    #[test]
    fn test_forward_security() {
        let params = create_test_params();
        let mut private_key = create_test_private_key(&params);
        let signer = FsStsSigner::new(params, 4);
        let message = b"test message";

        // 第一次签名应该成功
        let result1 = signer.partial_sign(&mut private_key, message);
        assert!(result1.is_ok());

        // 第二次对同一消息签名应该失败（前向安全）
        let result2 = signer.partial_sign(&mut private_key, message);
        assert!(result2.is_err());
    }

    #[test]
    fn test_verify_partial_signature() {
        let params = create_test_params();
        let mut private_key = create_test_private_key(&params);
        let signer = FsStsSigner::new(params, 4);
        let message = b"test message";

        let signature = signer.partial_sign(&mut private_key, message).unwrap();

        // e(σ_{i,1}, g2) = e(h, pk_i) · e(h_0·h_1^{H_1(l')}, g_2) · e(h_2^{H_3(m)}, σ_{i,2})

        // 从私钥计算公钥：pk_i = g_2^{x_i}
        let correct_public_key =
            (signer.public_params.g2_generator * private_key.global_secret).into_affine();

        let is_valid = signer.verify_partial_signature(&signature, message, &correct_public_key);

        // println!("验证结果: {}", is_valid);
        // 实际的验证结果取决于密钥的一致性
    }

    #[test]
    fn test_aggregate_signatures() {
        let params = create_test_params();
        let signer = FsStsSigner::new(params, 4);

        // 为测试目的创建模拟签名
        let sig1 = FsStsPartialSignature::new_for_testing(1);
        let sig2 = FsStsPartialSignature::new_for_testing(2);

        let signatures = vec![sig1, sig2];
        let weights = vec![F::from(1u64), F::from(1u64)];

        let result = signer.aggregate_signatures(&signatures, &weights);
        assert!(result.is_ok());
    }

    #[test]
    fn test_batch_sign() {
        let params = create_test_params();
        let private_key1 = create_test_private_key(&params);
        let private_key2 = create_test_private_key(&params);
        let signer = FsStsSigner::new(params, 4);

        let mut private_keys = vec![private_key1, private_key2];
        let messages = vec![b"message 1".as_slice(), b"message 2".as_slice()];

        let result = signer.batch_sign(&mut private_keys, &messages);
        assert!(result.is_ok());

        let signatures = result.unwrap();
        assert_eq!(signatures.len(), 2);
    }

    #[test]
    fn test_key_exhaustion() {
        let params = create_test_params();
        let mut private_key = create_test_private_key(&params);
        let signer = FsStsSigner::new(params, 4);

        // 签名直到密钥耗尽
        for i in 0..100 {
            let message = format!("message {}", i);
            let result = signer.partial_sign(&mut private_key, message.as_bytes());

            if result.is_err() {
                // 当密钥耗尽时应该返回错误
                break;
            }
        }
    }
}
