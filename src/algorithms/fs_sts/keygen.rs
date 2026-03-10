//! FS-STS 密钥生成模块
//!
//! 实现前向安全阈值签名的密钥生成功能

use crate::algorithms::fs_sts::bloom_filter::{BloomFilterParams, ForwardSecureBloomFilter};
use crate::algorithms::fs_sts::fs_types::{
    FsStsHint, FsStsPrivateKey, FsStsPrivateKeyComponent, FsStsPublicKey, FsStsPublicParams,
};
use crate::core::error::{HintsError, HintsResult};
use crate::core::kzg::KZG10;
use crate::core::types::{F, G2};
use ark_bls12_381::Bls12_381;
use ark_ff::UniformRand;
use ark_poly::univariate::DensePolynomial;
use ark_poly::Polynomial;
use ark_std::test_rng;
use ark_std::Zero;

/// 密钥生成器
pub struct FsStsKeyGenerator {
    /// 公共参数
    pub public_params: FsStsPublicParams,
    /// 布隆过滤器参数
    pub bloom_params: BloomFilterParams,
}

impl FsStsKeyGenerator {
    /// 创建新的密钥生成器
    pub fn new(
        max_participants: usize,
        expected_messages: usize,
        false_positive_rate: f64,
    ) -> HintsResult<Self> {
        let mut rng = test_rng();
        let tau = F::rand(&mut rng);

        let kzg_params =
            KZG10::<Bls12_381, DensePolynomial<F>>::setup(max_participants * 2, &mut rng).map_err(
                |_| HintsError::KzgError {
                    message: "Failed to setup KZG parameters".to_string(),
                },
            )?;
        let public_params = FsStsPublicParams::new(max_participants, &tau, kzg_params)?;
        let bloom_params =
            BloomFilterParams::optimal(expected_messages as u64, false_positive_rate)?;

        Ok(Self {
            public_params,
            bloom_params,
        })
    }

    /// 为单个参与者生成密钥对
    pub fn generate_keypair(
        &self,
        party_id: usize,
    ) -> HintsResult<(FsStsPrivateKey, FsStsPublicKey)> {
        // 使用party_id作为种子创建RNG，确保每个参与者有不同的密钥
        use ark_std::rand::SeedableRng;
        let mut seed = [0u8; 32];
        seed[0..8].copy_from_slice(&(party_id as u64).to_le_bytes());
        let mut rng = ark_std::rand::rngs::StdRng::from_seed(seed);
        let global_secret = F::rand(&mut rng);

        // 生成私钥
        let private_key = self.generate_private_key(party_id, global_secret, &mut rng)?;

        // 生成公钥
        let public_key = self.generate_public_key(party_id, global_secret)?;

        Ok((private_key, public_key))
    }

    /// 生成私钥
    /// 对每个l∈[ℓ]，选择随机数ri,l ∈ Zp，计算私钥三元组：
    /// sk_{i,l,0} = g2^{r_{i,l}}
    /// sk_{i,l,1} = h2^{r_{i,l}}
    /// sk_{i,l,2} = h^{x_i} · (h0·h1^{a_l})^{r_{i,l}}，其中a_l = H1(l)
    fn generate_private_key<R: ark_std::rand::Rng>(
        &self,
        party_id: usize,
        global_secret: F,
        rng: &mut R,
    ) -> HintsResult<FsStsPrivateKey> {
        let filter_length = self.bloom_params.l;
        let mut key_components = Vec::with_capacity(filter_length);
        let mut randomness = Vec::with_capacity(filter_length);

        // 初始化布隆过滤器
        let bloom_filter = ForwardSecureBloomFilter::gen(self.bloom_params.clone())?;

        // 为每个布隆过滤器位置l∈[ℓ]生成密钥组件三元组
        for l in 0..filter_length {
            // 选择随机数 r_{i,l} ∈ Zp
            let r_il = F::rand(rng);
            randomness.push(r_il);

            // 计算 a_l = H1(l)
            let a_l = self.public_params.hash_h1(l);

            // 计算密钥组件三元组：

            // sk_{i,l,0} = g2^{r_{i,l}}
            let sk0 = (self.public_params.g2_generator * r_il).into();

            // sk_{i,l,1} = h2^{r_{i,l}}
            let sk1 = (self.public_params.h2 * r_il).into();

            // sk_{i,l,2} = h^{x_i} · (h0 · h1^{a_l})^{r_{i,l}}
            let h_xi = self.public_params.h * global_secret;
            let h0_h1_al = self.public_params.h0 + (self.public_params.h1 * a_l);
            let h0_h1_al_r = h0_h1_al * r_il;
            let sk2 = (h_xi + h0_h1_al_r).into();

            key_components.push(Some(FsStsPrivateKeyComponent { sk0, sk1, sk2 }));
        }

        Ok(FsStsPrivateKey {
            party_id,
            global_secret,
            bloom_filter,
            key_components,
            randomness,
        })
    }

    /// 生成公钥
    /// 计算全局公钥 pk_i = g2^{x_i}
    /// 计算拥有证明 π_i = H2(pk_i)^{x_i}
    fn generate_public_key(
        &self,
        party_id: usize,
        global_secret: F,
    ) -> HintsResult<FsStsPublicKey> {
        // 全局公钥 pk_i = g2^{x_i}
        let global_public_key: G2 = (self.public_params.g2_generator * global_secret).into();

        // 拥有证明 π_i = H2(pk_i)^{x_i}
        // 1. 序列化公钥
        use ark_serialize::CanonicalSerialize;
        let mut pk_bytes = Vec::new();
        global_public_key
            .serialize_compressed(&mut pk_bytes)
            .map_err(|e| HintsError::SerializationError {
                message: e.to_string(),
            })?;

        // 2. 计算 H2(pk_i)
        let h2_pk = self.public_params.hash_h2(&pk_bytes);

        // 3. 计算 π_i = H2(pk_i)^{x_i}
        let proof_of_possession = (h2_pk * global_secret).into();

        Ok(FsStsPublicKey {
            party_id,
            global_public_key,
            proof_of_possession,
        })
    }

    /// HintGen(pp, x_i, n)算法生成hint材料
    /// 计算以下hint组件：
    /// 1. g2^{x_i * L_i(τ)}
    /// 2. g2^{x_i * (L_i²(τ) - L_i(τ)) / Z(τ)}
    /// 3. {g2^{x_i * L_i(τ) * L_j(τ) / Z(τ)}}_{j≠i}
    /// 4. g2^{x_i * (L_i(τ) - L_i(0)) / τ}
    /// 5. g2^{x_i * (L_i(τ) - L_i(0))}
    pub fn generate_hint(
        &self,
        party_id: usize,
        global_secret: F,
        committee_size: usize,
    ) -> HintsResult<FsStsHint> {
        if committee_size > self.public_params.max_participants {
            return Err(HintsError::InvalidInput {
                parameter: "committee_size",
                reason: "委员会大小超过最大参与者数量",
            });
        }

        // 计算Lagrange插值多项式 L_i(x) 在 x = τ 处的值
        let l_i_tau = self.public_params.lagrange_at_tau(party_id, committee_size);

        // 计算L_i(0) = δ_{i,0}（Kronecker delta）
        let l_i_0 = if party_id == 0 {
            F::from(1u64)
        } else {
            F::from(0u64)
        };

        // 计算vanishing多项式 Z(τ) = ∏_{j=0}^{n-1} (τ - ω^j)
        let z_tau = self.public_params.vanishing_at_tau(committee_size);
        if z_tau.is_zero() {
            return Err(HintsError::InvalidInput {
                parameter: "committee_size",
                reason: "Vanishing polynomial evaluated to zero, cannot divide.",
            });
        }

        // 1. g2^{x_i * L_i(τ)}
        let lagrange_commitment = {
            let exp = global_secret * l_i_tau;
            (self.public_params.g2_generator * exp).into()
        };

        // 2. g2^{x_i * (L_i²(τ) - L_i(τ)) / Z(τ)}
        let quadratic_term = {
            let numerator = global_secret * (l_i_tau * l_i_tau - l_i_tau);
            let exp = numerator / z_tau;
            (self.public_params.g2_generator * exp).into()
        };

        // 3. {g2^{x_i * L_i(τ) * L_j(τ) / Z(τ)}}_{j≠i}
        let mut cross_terms = Vec::with_capacity(committee_size - 1);
        for j in 0..committee_size {
            if j != party_id {
                let l_j_tau = self.public_params.lagrange_at_tau(j, committee_size);
                let exp = global_secret * l_i_tau * l_j_tau / z_tau;
                cross_terms.push((self.public_params.g2_generator * exp).into());
            }
        }

        // 4. g2^{x_i * (L_i(τ) - L_i(0)) / τ}
        let division_term = {
            let numerator = global_secret * (l_i_tau - l_i_0);
            let tau = self.public_params.tau;
            if tau.is_zero() {
                return Err(HintsError::InvalidInput {
                    parameter: "tau",
                    reason: "Tau is zero, cannot divide.",
                });
            }
            let exp = numerator / tau;
            (self.public_params.g2_generator * exp).into()
        };

        // 5. g2^{x_i * (L_i(τ) - L_i(0))}
        let difference_term = {
            let exp = global_secret * (l_i_tau - l_i_0);
            (self.public_params.g2_generator * exp).into()
        };

        Ok(FsStsHint {
            party_id,
            lagrange_commitment,
            quadratic_term,
            cross_terms,
            division_term,
            difference_term,
        })
    }

    /// 批量生成密钥对
    /// 生成一个全局私钥多项式，然后为每个参与者分配相应的私钥份额
    pub fn generate_committee_keys(
        &self,
        committee_size: usize,
    ) -> HintsResult<(Vec<FsStsPrivateKey>, Vec<FsStsPublicKey>)> {
        if committee_size > self.public_params.max_participants {
            return Err(HintsError::InvalidInput {
                parameter: "committee_size",
                reason: "委员会大小超过最大参与者数量",
            });
        }

        // 生成全局私钥多项式 SK(x) = ∑_{i=0}^{t-1} a_i * x^i，其中t是阈值
        // 这里我们使用committee_size作为多项式度数
        use ark_ff::UniformRand;
        let mut rng = test_rng();
        let mut sk_coeffs = Vec::with_capacity(committee_size);
        for _ in 0..committee_size {
            sk_coeffs.push(F::rand(&mut rng));
        }
        let sk_poly = DensePolynomial { coeffs: sk_coeffs };

        let mut private_keys = Vec::with_capacity(committee_size);
        let mut public_keys = Vec::with_capacity(committee_size);

        for party_id in 0..committee_size {
            // 计算私钥份额 x_i = SK(i)
            let global_secret = sk_poly.evaluate(&F::from(party_id as u64));

            // 生成私钥（使用固定的种子以确保确定性）
            let private_key = self.generate_private_key(party_id, global_secret, &mut rng)?;

            // 生成公钥
            let public_key = self.generate_public_key(party_id, global_secret)?;

            private_keys.push(private_key);
            public_keys.push(public_key);
        }

        Ok((private_keys, public_keys))
    }

    /// 批量生成hints
    pub fn generate_committee_hints(
        &self,
        private_keys: &[FsStsPrivateKey],
        committee_size: usize,
    ) -> HintsResult<Vec<FsStsHint>> {
        let mut hints = Vec::with_capacity(private_keys.len());

        for sk in private_keys {
            let hint = self.generate_hint(sk.party_id, sk.global_secret, committee_size)?;
            hints.push(hint);
        }

        Ok(hints)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_key_generator_creation() {
        let keygen = FsStsKeyGenerator::new(10, 1000, 0.01);
        assert!(keygen.is_ok());

        let kg = keygen.unwrap();
        assert_eq!(kg.public_params.max_participants, 10);
        assert_eq!(kg.bloom_params.expected_items, 1000);
    }

    #[test]
    fn test_single_keypair_generation() {
        let keygen = FsStsKeyGenerator::new(8, 500, 0.01).unwrap();
        let result = keygen.generate_keypair(0);

        assert!(result.is_ok());
        let (sk, pk) = result.unwrap();
        assert_eq!(sk.party_id, 0);
        assert_eq!(pk.party_id, 0);
    }

    #[test]
    fn test_committee_keys_generation() {
        let keygen = FsStsKeyGenerator::new(8, 500, 0.01).unwrap();
        let result = keygen.generate_committee_keys(4);

        assert!(result.is_ok());
        let (private_keys, public_keys) = result.unwrap();
        assert_eq!(private_keys.len(), 4);
        assert_eq!(public_keys.len(), 4);

        // 验证每个密钥对的party_id正确
        for (i, (sk, pk)) in private_keys.iter().zip(public_keys.iter()).enumerate() {
            assert_eq!(sk.party_id, i);
            assert_eq!(pk.party_id, i);
        }
    }

    #[test]
    fn test_hint_generation() {
        let keygen = FsStsKeyGenerator::new(8, 500, 0.01).unwrap();
        let (sk, _) = keygen.generate_keypair(0).unwrap();

        let hint = keygen.generate_hint(0, sk.global_secret, 4);
        assert!(hint.is_ok());

        let h = hint.unwrap();
        assert_eq!(h.party_id, 0);
        assert_eq!(h.cross_terms.len(), 3); // 4 - 1 = 3 cross terms
    }

    #[test]
    fn test_committee_hints_generation() {
        let keygen = FsStsKeyGenerator::new(8, 500, 0.01).unwrap();
        let (private_keys, _) = keygen.generate_committee_keys(4).unwrap();

        let hints = keygen.generate_committee_hints(&private_keys, 4);
        assert!(hints.is_ok());

        let h = hints.unwrap();
        assert_eq!(h.len(), 4);

        for (i, hint) in h.iter().enumerate() {
            assert_eq!(hint.party_id, i);
        }
    }

    #[test]
    fn test_invalid_committee_size() {
        let keygen = FsStsKeyGenerator::new(8, 500, 0.01).unwrap();

        // 尝试生成超过最大参与者数量的委员会
        let result = keygen.generate_committee_keys(10);
        assert!(result.is_err());
    }
}
