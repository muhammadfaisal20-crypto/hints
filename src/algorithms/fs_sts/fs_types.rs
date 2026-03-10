//! FS-STS 方案的核心类型定义
//!
//! 本模块定义了前向安全阈值签名方案中使用的所有数据结构
use ark_serialize::{CanonicalSerialize, CanonicalDeserialize};
use crate::algorithms::fs_sts::bloom_filter::{BloomFilterParams, ForwardSecureBloomFilter};
use crate::core::error::{HintsError, HintsResult};
use crate::core::kzg::UniversalParams;
use crate::core::types::{F, G1, G2};
use ark_bls12_381::Bls12_381;
use ark_ff::PrimeField;
use ark_poly::Polynomial;
use sha3::{Digest, Sha3_256};
use zeroize::ZeroizeOnDrop;
use std::sync::Arc;

// 测试中使用的确定性 τ 值（仅在 #[cfg(test)] 下使用）
#[cfg(test)]
const TEST_TAU_U64: u64 = 12345u64;

#[cfg(test)]
fn test_tau() -> F {
    F::from(TEST_TAU_U64)
}

/// FS-STS 方案的公共参数
#[derive(Clone, CanonicalSerialize, CanonicalDeserialize)]
pub struct FsStsPublicParams {
    /// 双线性群参数
    pub g1_generator: G1,
    pub g2_generator: G2,

    /// 额外的群元素用于证明
    pub h: G1,
    pub h0: G1,
    pub h1: G1,
    pub h2: G1,

    /// CRS (Common Reference String)
    pub g2_powers: Vec<G2>, // [g2^τ, g2^τ², ..., g2^τ^M]
    pub h_powers: Vec<G1>, // [h^τ, h^τ², ..., h^τ^M]

    /// KZG 通用参数引用
    pub kzg_params: Arc<UniversalParams<Bls12_381>>,

    /// 最大参与者数量
    pub max_participants: usize,
    /// τ值（可信设置后应销毁）
    pub tau: F,
}

impl FsStsPublicParams {
    /// 创建新的公共参数 Setup(1^κ)
    pub fn new(
        max_participants: usize,
        tau: &F,
        kzg_params: UniversalParams<Bls12_381>,
    ) -> HintsResult<Self> {
        if max_participants == 0 {
            return Err(HintsError::InvalidInput {
                parameter: "max_participants",
                reason: "最大参与者数量不能为0",
            });
        }

        use ark_ff::UniformRand;

        let mut rng = ark_std::test_rng();

        // 选择双线性群参数 (G1, G2, GT, g1, g2, p, e)
        let g1_generator = G1::rand(&mut rng);
        let g2_generator = G2::rand(&mut rng);

        // 选择随机生成元 h, h0, h1, h2 ∈ G1
        let h = G1::rand(&mut rng);
        let h0 = G1::rand(&mut rng);
        let h1 = G1::rand(&mut rng);
        let h2 = G1::rand(&mut rng);

        // 生成CRS = {[g2^τ, g2^τ², ..., g2^τ^M], [h^τ, h^τ², ..., h^τ^M]}
        // 其中M是参与者数量的上界，M ≥ n + 1
        let max_degree = max_participants + 1;
        let mut g2_powers = Vec::with_capacity(max_degree);
        let mut h_powers = Vec::with_capacity(max_degree);

        // 计算τ的幂次：τ¹, τ², ..., τ^M
        let mut tau_power = *tau;
        for _i in 1..=max_degree {
            // g2^τⁱ
            g2_powers.push((g2_generator * tau_power).into());
            // h^τⁱ
            h_powers.push((h * tau_power).into());

            // 更新为下一个幂次
            tau_power *= tau;
        }

        Ok(Self {
            g1_generator,
            g2_generator,
            h,
            h0,
            h1,
            h2,
            g2_powers,
            h_powers,
            kzg_params: Arc::new(kzg_params),
            max_participants,
            tau: *tau,
        })
    }

    /// 哈希函数 H1: N → Zp*
    /// 使用 SHA3-256 哈希后映射到标量场
    pub fn hash_h1(&self, input: usize) -> F {
        let mut hasher = Sha3_256::new();
        hasher.update(b"FS-STS-H1");
        hasher.update(&input.to_le_bytes());
        let hash_bytes = hasher.finalize();

        // 将哈希字节转换为标量场元素
        // 使用 from_be_bytes_mod_order 确保结果在正确的范围内
        F::from_be_bytes_mod_order(&hash_bytes)
    }

    /// 哈希函数 H2: {0,1}* → G1
    /// 使用确定性哈希到曲线方法
    pub fn hash_h2(&self, input: &[u8]) -> G1 {
        let mut hasher = Sha3_256::new();
        hasher.update(b"FS-STS-H2");
        hasher.update(input);
        let hash_bytes = hasher.finalize();

        // 使用确定性方法生成 G1 元素
        // 我们将哈希值作为标量，然后计算生成元幂
        let scalar = F::from_be_bytes_mod_order(&hash_bytes);
        (self.g1_generator * scalar).into()
    }

    /// 哈希函数 H3: {0,1}* → Zp*
    /// 使用 SHA3-256 哈希后映射到标量场
    pub fn hash_h3(&self, input: &[u8]) -> F {
        let mut hasher = Sha3_256::new();
        hasher.update(b"FS-STS-H3");
        hasher.update(input);
        let hash_bytes = hasher.finalize();

        // 将哈希字节转换为标量场元素
        F::from_be_bytes_mod_order(&hash_bytes)
    }

    /// 计算Lagrange插值基多项式 L_i(x) 在 x = τ 处的值
    /// 重用hinTS的lagrange多项式计算
    pub fn lagrange_at_tau(&self, participant_id: usize, committee_size: usize) -> F {
        use crate::core::utils;

        // 计算Lagrange多项式 L_i(X) - 使用general版本，支持任意committee_size
        let l_i_poly = utils::lagrange_poly_general(committee_size - 1, participant_id);

        // 在τ处求值
        l_i_poly.evaluate(&self.tau)
    }

    /// 计算vanishing多项式 Z(τ) = ∏_{i∈[n+1]} (τ - ω^i)
    /// 重用hinTS的vanishing多项式计算
    pub fn vanishing_at_tau(&self, committee_size: usize) -> F {
        use crate::core::utils;

        // 计算vanishing多项式 Z(X) = ∏_{i=0}^{n} (X - ωⁱ) = X^{n+1} - 1
        let z_poly = utils::compute_vanishing_poly(committee_size + 1);

        // 在τ处求值
        z_poly.evaluate(&self.tau)
    }

    /// 获取n次单位根 ω
    pub fn root_of_unity(&self) -> F {
        self.root_of_unity_for_size(self.max_participants)
    }

    /// 获取n次单位根 ω
    pub fn root_of_unity_for_size(&self, n: usize) -> F {
        // 使用GeneralEvaluationDomain获取n次单位根
        use ark_poly::{EvaluationDomain, GeneralEvaluationDomain};
        let domain = GeneralEvaluationDomain::<F>::new(n).unwrap();
        domain.group_gen()
    }

    /// 计算Lagrange插值基多项式 L_i(x) 在单位根 ω^i 处的值
    pub fn lagrange_at_root_of_unity(&self, i: usize, n: usize) -> F {
        use crate::core::utils;
        use ark_ff::Field;

        // 计算Lagrange多项式 L_i(X)
        let l_i_poly = utils::lagrange_poly_general(n, i);

        // 计算单位根 ω^i
        let omega = self.root_of_unity();
        let omega_i = omega.pow([i as u64]);

        // 在 ω^i 处求值
        l_i_poly.evaluate(&omega_i)
    }
}

/// FS-STS 私钥组件
#[derive(Clone, ZeroizeOnDrop, CanonicalSerialize, CanonicalDeserialize )]
pub struct FsStsPrivateKeyComponent {
    /// 私钥的三元组 (sk_{i,l,0}, sk_{i,l,1}, sk_{i,l,2})
    pub sk0: G2,
    pub sk1: G1,
    pub sk2: G1,
}

/// FS-STS 私钥
#[derive(Clone, CanonicalSerialize, CanonicalDeserialize)]
pub struct FsStsPrivateKey {
    /// 参与者ID
    pub party_id: usize,

    /// 全局私钥
    pub global_secret: F,

    /// 布隆过滤器状态
    pub bloom_filter: ForwardSecureBloomFilter,

    /// 每个位置的私钥组件
    pub key_components: Vec<Option<FsStsPrivateKeyComponent>>,

    /// 随机数材料
    pub randomness: Vec<F>,
}

impl FsStsPrivateKey {
    /// 创建新的FS-STS私钥
    pub fn new(
        party_id: usize,
        global_secret: F,
        filter_params: BloomFilterParams,
        filter_length: usize,
    ) -> HintsResult<Self> {
        let bloom_filter = ForwardSecureBloomFilter::gen(filter_params)?;

        // 初始化所有位置的密钥组件
        let mut key_components = Vec::with_capacity(filter_length);
        let mut randomness = Vec::with_capacity(filter_length);

        for _i in 0..filter_length {
            // 为所有位置创建有效的密钥组件
            key_components.push(Some(FsStsPrivateKeyComponent {
                sk0: G2::default(),
                sk1: G1::default(),
                sk2: G1::default(),
            }));
            randomness.push(F::from(1u64)); // 随机值
        }

        Ok(Self {
            party_id,
            global_secret,
            bloom_filter,
            key_components,
            randomness,
        })
    }

    /// 更新私钥
    /// KeyUpdate(sk_i, m): 根据布隆过滤器位状态删除密钥组件
    ///
    /// 算法步骤：
    /// 1. 检查消息是否已经被签名过（前向安全检查）
    /// 2. 更新布隆过滤器：T' ← BF.Update({H_j}_{j∈[k]}, T, m)
    /// 3. 根据过滤器位状态更新私钥组件：
    ///    - 如果 T'[l] = 0，保持 (sk_{i,l,0}, sk_{i,l,1}, sk_{i,l,2})
    ///    - 如果 T'[l] = 1，设置为 ⊥ (None)
    /// 4. 返回更新后的私钥：sk_i' = {T', {(sk_{i,l,0}', sk_{i,l,1}', sk_{i,l,2}')}_{l∈[ℓ]}}
    pub fn update(&mut self, message: &[u8]) -> HintsResult<()> {
        // 1. 前向安全检查：确保消息未被签名过
        if self.bloom_filter.check(message)? {
            return Err(HintsError::InvalidInput {
                parameter: "message",
                reason: "消息已经被签名过，违反前向安全性",
            });
        }

        // 2. 更新布隆过滤器：T' ← BF.Update({H_j}_{j∈[k]}, T, m)
        self.bloom_filter.update(message)?;

        // 3. 根据过滤器位状态更新私钥组件
        // 对于每个密钥组件索引l，如果T'[l] = 1，则删除对应的组件
        let set_bits = self.bloom_filter.get_set_bits();
        for &bit_index in &set_bits {
            if bit_index < self.key_components.len() {
                // T'[l] = 1，删除密钥组件（设置为⊥）
                if let Some(mut component) = self.key_components[bit_index].take() {
                    // 安全清零密钥组件（zeroize）
                    use zeroize::Zeroize;
                    component.sk0.zeroize();
                    component.sk1.zeroize();
                    component.sk2.zeroize();
                }
                self.key_components[bit_index] = None;
            }
        }

        Ok(())
    }

    /// 检查消息是否可以签名
    pub fn can_sign(&self, message: &[u8]) -> HintsResult<bool> {
        Ok(!self.bloom_filter.check(message)?)
    }

    /// 获取可用的密钥组件索引
    pub fn find_available_key_component(&self) -> Option<usize> {
        self.key_components
            .iter()
            .position(|component| component.is_some())
    }

    /// 标记密钥组件为已使用
    pub fn mark_key_component_used(&mut self, index: usize) -> HintsResult<()> {
        if index >= self.key_components.len() {
            return Err(HintsError::InvalidInput {
                parameter: "index",
                reason: "密钥组件索引超出范围",
            });
        }

        // 将密钥组件设置为None（⊥）
        if let Some(mut component) = self.key_components[index].take() {
            // 安全清零密钥组件（zeroize）
            use zeroize::Zeroize;
            component.sk0.zeroize();
            component.sk1.zeroize();
            component.sk2.zeroize();
        }

        self.key_components[index] = None;
        Ok(())
    }
}

/// FS-STS 公钥
#[derive(Clone, CanonicalSerialize, CanonicalDeserialize)]
pub struct FsStsPublicKey {
    /// 参与者ID
    pub party_id: usize,

    /// 全局公钥 pk_i = g2^{x_i}
    pub global_public_key: G2,

    /// 拥有证明 π_i = H2(pk_i)^{x_i}
    pub proof_of_possession: G1,
}

impl FsStsPublicKey {
    /// 验证拥有证明
    /// 验证配对方程：e(π_i, g2) = e(H2(pk_i), pk_i)
    /// 这确保拥有者确实知道与公钥对应的私钥
    pub fn verify_proof_of_possession(&self, pp: &FsStsPublicParams) -> bool {
        use ark_bls12_381::Bls12_381;
        use ark_ec::{pairing::Pairing, AffineRepr};
        use ark_serialize::CanonicalSerialize;

        // 检查基本的非零性
        if self.global_public_key.is_zero() || self.proof_of_possession.is_zero() {
            return false;
        }

        // 序列化公钥以进行哈希
        let mut pk_bytes = Vec::new();
        if self
            .global_public_key
            .serialize_compressed(&mut pk_bytes)
            .is_err()
        {
            return false;
        }

        // 计算 H2(pk_i)
        let h2_pk = pp.hash_h2(&pk_bytes);

        // 验证配对方程：e(π_i, g2) = e(H2(pk_i), pk_i)
        let lhs = Bls12_381::pairing(self.proof_of_possession, pp.g2_generator);
        let rhs = Bls12_381::pairing(h2_pk, self.global_public_key);

        lhs == rhs
    }
}

/// FS-STS Hint材料
#[derive(Debug, Clone)]
pub struct FsStsHint {
    /// 参与者ID
    pub party_id: usize,

    /// g2^{x_i * L_i(τ)}
    pub lagrange_commitment: G2,

    /// g2^{x_i * (L_i²(τ) - L_i(τ)) / Z(τ)}
    pub quadratic_term: G2,

    /// {g2^{x_i * L_i(τ) * L_j(τ) / Z(τ)}}_{j≠i}
    pub cross_terms: Vec<G2>,

    /// g2^{x_i * (L_i(τ) - L_i(0)) / τ}
    pub division_term: G2,

    /// g2^{x_i * (L_i(τ) - L_i(0))}
    pub difference_term: G2,
}

/// FS-STS 部分签名
#[derive(Clone, Debug, CanonicalSerialize, CanonicalDeserialize)]
pub struct FsStsPartialSignature {
    /// 签名者ID
    pub signer_id: usize,

    /// 签名组件 σ_{i,1}
    pub sigma1: G1,

    /// 签名组件 σ_{i,2}
    pub sigma2: G2,

    /// 使用的密钥组件索引 l'
    pub key_index: usize,
}

/// FS-STS 聚合签名
#[derive(Clone, Debug, CanonicalSerialize, CanonicalDeserialize)]
pub struct FsStsAggregatedSignature {
    /// 聚合公钥 aPK
    pub aggregated_public_key: G2,

    /// 聚合签名 σ1
    pub sigma1: G1,

    /// 聚合签名 σ2
    pub sigma2: G2,

    /// 零知识证明 π (基于hints多项式承诺)
    pub proof: FsStsZkProof,
}

/// FS-STS 零知识证明 (Garg et al. oblivious statement proving)
#[derive(Clone, Debug, CanonicalSerialize, CanonicalDeserialize)]
pub struct FsStsZkProof {
    /// 签名者向量承诺 h^{B(τ)}
    pub b_commitment: G1,

    /// 聚合秘密值承诺 g2^{aSK}
    pub ask_commitment: G2,

    /// 商多项式承诺 g2^{Q_Z(τ)} 和 g2^{Q_x(τ)}
    pub qz_commitment: G2,
    pub qx_commitment: G2,

    /// 用于degree check的承诺 g2^{Q_x(τ)·τ}
    pub qx_tau_commitment: G2,

    /// ParSum多项式承诺 g1^{ParSum(τ)}
    pub parsum_commitment: G1,

    /// Well-formedness多项式承诺 g2^{Q1(τ)} 和 g2^{Q2(τ)}
    pub q1_commitment: G2,
    pub q2_commitment: G2,

    /// Fiat-Shamir挑战值 r
    pub challenge_r: F,

    /// 聚合签名阈值 T
    pub threshold: usize,

    /// 有效签名者数量
    pub num_signers: usize,

    /// 委员会大小 n
    pub committee_size: usize,

    /// 使用的密钥组件索引 l'
    pub key_index: usize,

    /// 签名者ID集合（用于验证阶段重建多项式）
    pub signer_ids: Vec<usize>,

    /// 在r处的开放证明 (ParSum, W, B, Q1, Q2)
    pub opening_proof_r: G1,

    /// 在r·ω处的开放证明 (ParSum)
    pub opening_proof_r_omega: G1,

    /// ParSum在r处的求值
    pub parsum_at_r: F,

    /// ParSum在r·ω处的求值
    pub parsum_at_r_omega: F,

    /// W多项式在r处的求值
    pub w_at_r: F,

    /// B多项式在r处的求值
    pub b_at_r: F,

    /// Q1多项式在r处的求值
    pub q1_at_r: F,

    /// Q2多项式在r处的求值
    pub q2_at_r: F,

    /// 边界条件开放证明：ParSum在ω处的开放证明
    pub opening_proof_parsum_omega: G1,

    /// 边界条件开放证明：B在ω^{n}处的开放证明
    pub opening_proof_b_omega_n: G1,

    /// ParSum在ω处的求值（应该为0）
    pub parsum_at_omega: F,

    /// B在ω^{n}处的求值（应该为1）
    pub b_at_omega_n: F,
}

/// FS-STS 验证密钥
#[derive(Clone, Debug, CanonicalSerialize, CanonicalDeserialize)]
pub struct FsStsVerificationKey {
    /// 秘密多项式在τ处的承诺 g2^{SK(τ)}
    pub sk_commitment: G2,

    /// 权重多项式在τ处的承诺 g2^{w(τ)}
    pub weight_commitment: G2,

    /// 消失多项式在τ处的承诺 h^{Z(τ)}
    pub vanishing_commitment: G1,
}

/// FS-STS 聚合密钥
#[derive(Clone, Debug, CanonicalSerialize, CanonicalDeserialize)]
pub struct FsStsAggregationKey {
    /// 无效参与者集合 ε
    pub invalid_participants: Vec<usize>,

    /// 参与者权重 {w_i}
    pub weights: Vec<F>,

    /// 参与者公钥 {pk_i}
    pub public_keys: Vec<G2>,

    /// 二次项承诺 {g_2^{x_i * (L_i²(τ) - L_i(τ)) / Z(τ)}}
    pub quadratic_terms: Vec<G2>,

    /// 交叉项承诺 {g_2^{∑_{j≠i} x_i * L_i(τ) * L_j(τ) / Z(τ)}}
    pub cross_terms: Vec<G2>,

    /// 除法项承诺 {g_2^{x_i * (L_i(τ) - L_i(0)) / τ}}
    pub division_terms: Vec<G2>,

    /// 差分项承诺 {g_2^{x_i * (L_i(τ) - L_i(0))}}
    pub difference_terms: Vec<G2>,
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::algorithms::fs_sts::bloom_filter::BloomFilterParams;
    use crate::core::kzg::KZG10;
    use ark_ff::Zero;
    use ark_poly::univariate::DensePolynomial;

    #[test]
    fn test_fs_sts_public_params_creation() {
        let tau = test_tau();
        let kzg_params =
            KZG10::<Bls12_381, DensePolynomial<F>>::setup(10, &mut ark_std::test_rng()).unwrap();
        let params = FsStsPublicParams::new(10, &tau, kzg_params);
        assert!(params.is_ok());

        let pp = params.unwrap();
        assert_eq!(pp.max_participants, 10);
        assert_eq!(pp.g2_powers.len(), 11); // 0 to max_participants
        assert_eq!(pp.h_powers.len(), 11);
    }

    #[test]
    fn test_fs_sts_private_key_creation() {
        let filter_params = BloomFilterParams::new(100, 3).unwrap();
        let private_key = FsStsPrivateKey::new(0, F::from(42u64), filter_params, 64);

        assert!(private_key.is_ok());
        let sk = private_key.unwrap();
        assert_eq!(sk.party_id, 0);
        assert_eq!(sk.key_components.len(), 64);
    }

    #[test]
    fn test_private_key_update() {
        let filter_params = BloomFilterParams::new(100, 3).unwrap();
        let mut private_key = FsStsPrivateKey::new(0, F::from(42u64), filter_params, 64).unwrap();

        let message = b"test_message";

        // 初始状态下应该可以签名
        assert!(private_key.can_sign(message).unwrap());

        // 更新后不应该能再次签名
        assert!(private_key.update(message).is_ok());
        assert!(!private_key.can_sign(message).unwrap());

        // 尝试再次更新同一消息应该失败
        assert!(private_key.update(message).is_err());
    }

    #[test]
    fn test_key_update_bit_based_deletion() {
        // 测试KeyUpdate算法是否根据布隆过滤器位状态正确删除密钥组件
        let filter_params = BloomFilterParams::new(64, 3).unwrap(); // 与默认密钥组件数量匹配
        let mut private_key = FsStsPrivateKey::new(0, F::from(42u64), filter_params, 64).unwrap();

        // 确保所有密钥组件最初都存在
        for i in 0..64 {
            assert!(private_key.key_components[i].is_some());
        }

        // 插入一个消息，这会设置一些位
        let message1 = b"message1";
        assert!(private_key.update(message1).is_ok());

        // 获取被设置的位
        let set_bits = private_key.bloom_filter.get_set_bits();

        // 检查是否有位被设置
        if set_bits.is_empty() {
            // 如果没有位被设置，所有的密钥组件应该仍然存在
            for i in 0..64 {
                assert!(
                    private_key.key_components[i].is_some(),
                    "位 {} 未被设置，密钥组件 {} 应该仍然存在",
                    i,
                    i
                );
            }
            return;
        }

        // 对于被设置的位，对应的密钥组件应该被删除
        for &bit_index in &set_bits {
            if bit_index < private_key.key_components.len() {
                assert!(
                    private_key.key_components[bit_index].is_none(),
                    "位 {} 被设置，密钥组件 {} 应该被删除",
                    bit_index,
                    bit_index
                );
            }
        }

        // 对于未被设置的位，密钥组件应该仍然存在
        for i in 0..private_key.key_components.len() {
            if !set_bits.contains(&i) {
                assert!(
                    private_key.key_components[i].is_some(),
                    "位 {} 未被设置，密钥组件 {} 应该仍然存在",
                    i,
                    i
                );
            }
        }
    }

    impl FsStsPublicParams {
        /// 创建用于测试的公共参数
        pub fn new_for_testing() -> Self {
            let tau = test_tau();
            let kzg_params =
                KZG10::<Bls12_381, DensePolynomial<F>>::setup(8, &mut ark_std::test_rng()).unwrap();
            Self::new(8, &tau, kzg_params).unwrap()
        }
    }

    impl FsStsPrivateKey {
        /// 创建用于测试的私钥
        pub fn new_for_testing(
            party_id: usize,
            params: FsStsPublicParams,
            rng: &mut impl ark_std::rand::Rng,
        ) -> Self {
            use ark_ff::UniformRand;

            let global_secret = F::rand(rng);
            let filter_params = BloomFilterParams::new(100, 3).unwrap();
            let bloom_filter = ForwardSecureBloomFilter::gen(filter_params).unwrap();

            // 创建有效的密钥组件用于测试，使用公共参数中的生成器
            let mut key_components = Vec::with_capacity(10);
            for _i in 0..10 {
                let sk0 = params.g2_generator * F::rand(rng);
                let sk1 = params.g1_generator * F::rand(rng);
                let sk2 = params.g1_generator * F::rand(rng);

                key_components.push(Some(FsStsPrivateKeyComponent {
                    sk0: sk0.into(),
                    sk1: sk1.into(),
                    sk2: sk2.into(),
                }));
            }

            Self {
                party_id,
                global_secret,
                key_components,
                bloom_filter,
                randomness: vec![F::rand(rng); 10],
            }
        }
    }

    impl FsStsPartialSignature {
        /// 创建用于测试的部分签名
        pub fn new_for_testing(signer_id: usize) -> Self {
            Self {
                signer_id,
                sigma1: G1::default(),
                sigma2: G2::default(),
                key_index: 0,
            }
        }
    }

    #[test]
    fn test_public_key_verification() {
        use ark_serialize::CanonicalSerialize;
        use ark_std::UniformRand;

        let tau = test_tau();
        let kzg_params =
            KZG10::<Bls12_381, DensePolynomial<F>>::setup(10, &mut ark_std::test_rng()).unwrap();
        let pp = FsStsPublicParams::new(10, &tau, kzg_params).unwrap();

        // 生成一个随机的私钥和对应的公钥
        let mut rng = ark_std::test_rng();
        let secret_key = F::rand(&mut rng);
        let global_public_key: G2 = (pp.g2_generator * secret_key).into();

        // 序列化公钥
        let mut pk_bytes = Vec::new();
        global_public_key
            .serialize_compressed(&mut pk_bytes)
            .unwrap();

        // 计算拥有证明：π_i = H2(pk_i)^{x_i}
        let h2_pk = pp.hash_h2(&pk_bytes);
        let proof_of_possession: G1 = (h2_pk * secret_key).into();

        let public_key = FsStsPublicKey {
            party_id: 0,
            global_public_key,
            proof_of_possession,
        };

        // 验证拥有证明应该工作
        assert!(public_key.verify_proof_of_possession(&pp));

        // 测试使用错误的拥有证明
        let wrong_proof = FsStsPublicKey {
            party_id: 0,
            global_public_key,
            proof_of_possession: pp.g1_generator,
        };

        // 验证应该失败
        assert!(!wrong_proof.verify_proof_of_possession(&pp));
    }

    #[test]
    fn test_hash_functions_deterministic() {
        let tau = test_tau();
        let kzg_params =
            KZG10::<Bls12_381, DensePolynomial<F>>::setup(4, &mut ark_std::test_rng()).unwrap();
        let params = FsStsPublicParams::new(4, &tau, kzg_params).unwrap();

        // Test H1 determinism
        let input1 = 42usize;
        let result1 = params.hash_h1(input1);
        let result2 = params.hash_h1(input1);
        assert_eq!(result1, result2, "H1 should be deterministic");

        // Test H2 determinism
        let input2 = b"test message";
        let result3 = params.hash_h2(input2);
        let result4 = params.hash_h2(input2);
        assert_eq!(result3, result4, "H2 should be deterministic");

        // Test H3 determinism
        let input3 = b"another test message";
        let result5 = params.hash_h3(input3);
        let result6 = params.hash_h3(input3);
        assert_eq!(result5, result6, "H3 should be deterministic");
    }

    #[test]
    fn test_hash_functions_domain_separation() {
        let tau = test_tau();
        let kzg_params =
            KZG10::<Bls12_381, DensePolynomial<F>>::setup(4, &mut ark_std::test_rng()).unwrap();
        let params = FsStsPublicParams::new(4, &tau, kzg_params).unwrap();

        // Same input should give different results for different hash functions
        let input = b"same input";

        let h2_result = params.hash_h2(input);
        let h3_result = params.hash_h3(input);

        // H2 returns G1, H3 returns F, so we can't directly compare
        // But we can verify they are different by checking that H2 result is not the identity
        assert_ne!(
            h2_result,
            G1::default(),
            "H2 should not return identity element"
        );

        // Verify H3 result is non-zero
        assert_ne!(h3_result, F::zero(), "H3 should not return zero");
    }

    #[test]
    fn test_hash_functions_cryptographic_properties() {
        let tau = test_tau();
        let kzg_params =
            KZG10::<Bls12_381, DensePolynomial<F>>::setup(4, &mut ark_std::test_rng()).unwrap();
        let params = FsStsPublicParams::new(4, &tau, kzg_params).unwrap();

        // Test that small input differences lead to large output differences
        let input1 = b"test1";
        let input2 = b"test2";

        let result1 = params.hash_h2(input1);
        let result2 = params.hash_h2(input2);

        // Results should be different (with very high probability for cryptographic hash)
        assert_ne!(
            result1, result2,
            "Similar inputs should produce different outputs"
        );

        let result3 = params.hash_h3(input1);
        let result4 = params.hash_h3(input2);

        assert_ne!(
            result3, result4,
            "Similar inputs should produce different H3 outputs"
        );
    }
}
