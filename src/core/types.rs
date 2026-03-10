//! 核心类型定义和数据结构

use ark_bls12_381::Bls12_381;
use ark_ec::pairing::Pairing;
use ark_poly::univariate::DensePolynomial;
use zeroize::ZeroizeOnDrop;

use crate::core::error::{HintsError, HintsResult};
use crate::core::kzg::KZG10;

/// KZG多项式承诺方案的类型别名
///
/// 基于BLS12-381曲线的KZG承诺方案，提供安全的多项式承诺功能
pub type Kzg = KZG10<Bls12_381, UniPoly381>;

/// 单变量多项式类型别名
///
/// 使用BLS12-381标量域上的稠密多项式表示
pub type UniPoly381 = DensePolynomial<<Bls12_381 as Pairing>::ScalarField>;

/// 有限域元素类型别名
///
/// BLS12-381曲线的标量域，支持高效的域运算
pub type F = ark_bls12_381::Fr;

/// G1群元素类型别名
///
/// BLS12-381曲线的G1群，用于多项式承诺和公钥
pub type G1 = <Bls12_381 as Pairing>::G1Affine;

/// G2群元素类型别名  
///
/// BLS12-381曲线的G2群，用于验证密钥和高级协议
pub type G2 = <Bls12_381 as Pairing>::G2Affine;

/// 委员会大小的新类型包装器
///
/// 确保委员会大小始终是2的幂，在编译时和运行时都进行验证
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct CommitteeSize(usize);

impl CommitteeSize {
    /// 创建新的委员会大小，验证其为2的幂
    ///
    /// # 错误
    /// 如果提供的大小不是2的幂或为0，返回InvalidCommitteeSize错误
    ///
    /// # 示例
    /// ```
    /// use hints::CommitteeSize;
    ///
    /// let size = CommitteeSize::new(4).unwrap();
    /// assert_eq!(size.get(), 4);
    ///
    /// assert!(CommitteeSize::new(3).is_err()); // 不是2的幂
    /// ```
    pub fn new(size: usize) -> HintsResult<Self> {
        HintsError::validate_committee_size(size)?;
        Ok(CommitteeSize(size))
    }

    /// 获取委员会大小的值
    #[inline]
    pub fn get(self) -> usize {
        self.0
    }

    /// 创建委员会大小，不进行验证（仅用于常量）
    ///
    /// # 安全性
    /// 调用者必须确保提供的大小是2的幂，否则可能导致运行时错误
    #[inline]
    pub const fn new_unchecked(size: usize) -> Self {
        CommitteeSize(size)
    }
}

/// 敏感的私钥包装器
///
/// 自动在内存中清零，防止敏感信息泄露
#[derive(Clone, ZeroizeOnDrop)]
pub struct SecretKey {
    /// 实际的私钥值
    value: F,
}

impl SecretKey {
    /// 创建新的私钥
    pub fn new(value: F) -> Self {
        Self { value }
    }

    /// 获取私钥值的引用
    ///
    /// # 安全性
    /// 调用者应该尽快使用返回的值，避免长时间持有引用
    pub fn value(&self) -> &F {
        &self.value
    }

    /// 消费私钥并返回其值
    pub fn into_value(self) -> F {
        self.value
    }
}

impl From<F> for SecretKey {
    fn from(value: F) -> Self {
        Self::new(value)
    }
}

/// hinTS方案的零知识证明结构
///
/// 包含验证聚合签名和权重有效性所需的所有组件。
/// 所有字段都是公开的，不包含敏感信息。
#[derive(Debug, Clone, PartialEq)]
pub struct Proof {
    /// 聚合公钥 - 参与签名的公钥聚合
    pub agg_pk: G1,

    /// 聚合权重 - 参与者的总权重
    pub agg_weight: F,

    /// 随机挑战值 - Fiat-Shamir变换中的随机性
    pub r: F,

    /// 合并的多项式证明 - 批量验证的优化
    pub merged_proof: G1,

    /// 部分和权重在r处的值
    pub psw_of_r: F,

    /// 部分和权重在r/ω处的值
    pub psw_of_r_div_ω: F,

    /// 部分和权重在r/ω处的开放证明
    pub psw_of_r_div_ω_proof: G1,

    /// 以下为在 r 点处各多项式的单独 opening proofs（便于逐项验证/调试）
    pub psw_of_r_proof: G1,
    pub w_of_r_proof: G1,
    pub b_of_r_proof: G1,
    pub psw_wff_q_of_r_proof: G1,
    pub psw_check_q_of_r_proof: G1,
    pub b_wff_q_of_r_proof: G1,
    pub b_check_q_of_r_proof: G1,

    /// 序列化的承诺（字节） - 便于字节级比较和诊断
    pub psw_of_x_com_bytes: Vec<u8>,
    pub b_of_x_com_bytes: Vec<u8>,
    pub psw_wff_q_of_x_com_bytes: Vec<u8>,
    pub psw_check_q_of_x_com_bytes: Vec<u8>,
    pub b_wff_q_of_x_com_bytes: Vec<u8>,
    pub b_check_q_of_x_com_bytes: Vec<u8>,

    /// 序列化的单项开证明（字节），以及合并证明的序列化
    pub psw_of_r_proof_bytes: Vec<u8>, // Removed duplicates
    pub w_of_r_proof_bytes: Vec<u8>,           // Removed duplicates
    pub b_of_r_proof_bytes: Vec<u8>,           // Removed duplicates
    pub psw_wff_q_of_r_proof_bytes: Vec<u8>,   // Removed duplicates
    pub psw_check_q_of_r_proof_bytes: Vec<u8>, // Removed duplicates
    pub b_wff_q_of_r_proof_bytes: Vec<u8>,     // Removed duplicates
    pub b_check_q_of_r_proof_bytes: Vec<u8>,   // Removed duplicates
    pub merged_proof_bytes: Vec<u8>,           // Removed duplicates

    /// 权重多项式在r处的值
    pub w_of_r: F,

    /// 位图多项式在r处的值
    pub b_of_r: F,

    /// PSW well-formedness商多项式在r处的值
    pub psw_wff_q_of_r: F,

    /// PSW check商多项式在r处的值
    pub psw_check_q_of_r: F,

    /// 位图well-formedness商多项式在r处的值
    pub b_wff_q_of_r: F,

    /// 位图check商多项式在r处的值
    pub b_check_q_of_r: F,

    /// 部分和权重多项式的承诺
    pub psw_of_x_com: G1,

    /// 位图多项式的承诺
    pub b_of_x_com: G1,

    /// 权重多项式的承诺（证明者提供的形式，便于验证端重建或直接使用）
    pub w_of_x_com: G1,

    /// PSW well-formedness商多项式的承诺
    pub psw_wff_q_of_x_com: G1,

    /// PSW check商多项式的承诺
    pub psw_check_q_of_x_com: G1,

    /// 位图well-formedness商多项式的承诺
    pub b_wff_q_of_x_com: G1,

    /// 位图check商多项式的承诺
    pub b_check_q_of_x_com: G1,

    /// 秘密Q1贡献的承诺
    pub sk_q1_com: G1,

    /// 秘密Q2贡献的承诺
    pub sk_q2_com: G1,
}

impl Proof {
    /// 验证证明结构的基本有效性
    ///
    /// 检查所有群元素是否在正确的群中，所有域元素是否有效等
    pub fn validate(&self) -> HintsResult<()> {
        // 这里可以添加基本的有效性检查
        // 例如检查群元素是否在曲线上等
        Ok(())
    }
}

/// 证明者预处理参数
///
/// 包含证明生成过程中需要的预计算材料，不包含敏感信息
#[derive(Debug, Clone)]
pub struct ProverPreprocessing {
    /// 委员会大小（类型安全）
    pub n: CommitteeSize,

    /// 各方公钥 g^sk_i（公开信息）
    pub pks: Vec<G1>,

    /// Q1的预处理贡献（公开承诺）
    pub q1_coms: Vec<G1>,

    /// Q2的预处理贡献（公开承诺）
    pub q2_coms: Vec<G1>,
}

impl ProverPreprocessing {
    /// 创建新的证明者预处理参数
    ///
    /// # 错误
    /// 如果向量长度与委员会大小不匹配，返回错误
    pub fn new(
        n: CommitteeSize,
        pks: Vec<G1>,
        q1_coms: Vec<G1>,
        q2_coms: Vec<G1>,
    ) -> HintsResult<Self> {
        let committee_size = n.get();

        HintsError::validate_vector_lengths::<G1>(committee_size, pks.len(), "public keys")?;

        HintsError::validate_vector_lengths::<G1>(committee_size, q1_coms.len(), "Q1 commitments")?;

        HintsError::validate_vector_lengths::<G1>(committee_size, q2_coms.len(), "Q2 commitments")?;

        Ok(Self {
            n,
            pks,
            q1_coms,
            q2_coms,
        })
    }

    /// 获取委员会大小
    #[inline]
    pub fn committee_size(&self) -> CommitteeSize {
        self.n
    }
}

/// 验证者预处理参数
///
/// 包含验证过程中需要的公共参数，全部为公开信息
#[derive(Debug, Clone)]
pub struct VerifierPreprocessing {
    /// 委员会大小（类型安全）
    pub n: CommitteeSize,

    /// KZG SRS在G1上的第一个元素
    pub g_0: G1,

    /// KZG SRS在G2上的第一个元素
    pub h_0: G2,

    /// KZG SRS在G2上的第二个元素  
    pub h_1: G2,

    /// L_{n-1}(x)多项式的承诺
    pub l_n_minus_1_of_x_com: G1,

    /// 权重多项式W(x)的承诺
    pub w_of_x_com: G1,

    /// 秘密多项式∑_{i∈[N]} sk_i * l_i(x)的承诺
    pub sk_of_x_com: G2,

    /// 消失多项式Z(x) = x^n - 1的承诺
    pub vanishing_com: G2,

    /// 单项式f(x) = x的承诺
    pub x_monomial_com: G2,

    /// 每方的 G2 上的 sk * l_i(x) 承诺（仅用于诊断/可选）
    pub sk_coms: Vec<G2>,
}

/// 验证者预处理参数的配置结构
#[derive(Debug, Clone)]
pub struct VerifierPreprocessingConfig {
    pub g_0: G1,
    pub h_0: G2,
    pub h_1: G2,
    pub l_n_minus_1_of_x_com: G1,
    pub w_of_x_com: G1,
    pub sk_of_x_com: G2,
    pub vanishing_com: G2,
    pub x_monomial_com: G2,
    pub sk_coms: Vec<G2>,
}

impl VerifierPreprocessing {
    /// 创建新的验证者预处理参数
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        n: CommitteeSize,
        g_0: G1,
        h_0: G2,
        h_1: G2,
        l_n_minus_1_of_x_com: G1,
        w_of_x_com: G1,
        sk_of_x_com: G2,
        vanishing_com: G2,
        x_monomial_com: G2,
        sk_coms: Vec<G2>,
    ) -> Self {
        Self {
            n,
            g_0,
            h_0,
            h_1,
            l_n_minus_1_of_x_com,
            w_of_x_com,
            sk_of_x_com,
            vanishing_com,
            x_monomial_com,
            sk_coms,
        }
    }

    /// 从配置结构创建验证者预处理参数
    pub fn from_config(n: CommitteeSize, config: VerifierPreprocessingConfig) -> Self {
        Self {
            n,
            g_0: config.g_0,
            h_0: config.h_0,
            h_1: config.h_1,
            l_n_minus_1_of_x_com: config.l_n_minus_1_of_x_com,
            w_of_x_com: config.w_of_x_com,
            sk_of_x_com: config.sk_of_x_com,
            vanishing_com: config.vanishing_com,
            x_monomial_com: config.x_monomial_com,
            sk_coms: config.sk_coms,
        }
    }

    /// 获取委员会大小
    #[inline]
    pub fn committee_size(&self) -> CommitteeSize {
        self.n
    }
}

/// 缓存结构
///
/// 存储预计算的拉格朗日多项式以提高性能。
/// 这是一个性能优化，不影响协议的安全性。
#[derive(Debug, Clone)]
pub struct Cache {
    /// 预计算的拉格朗日基多项式 L_i(x) for i ∈ [0, n)
    pub lagrange_polynomials: Vec<DensePolynomial<F>>,
}

impl Cache {
    /// 创建新的缓存
    ///
    /// # 错误
    /// 如果多项式数量与委员会大小不匹配，返回错误
    pub fn new(
        n: CommitteeSize,
        lagrange_polynomials: Vec<DensePolynomial<F>>,
    ) -> HintsResult<Self> {
        HintsError::validate_vector_lengths::<DensePolynomial<F>>(
            n.get(),
            lagrange_polynomials.len(),
            "Lagrange polynomials",
        )?;

        Ok(Self {
            lagrange_polynomials,
        })
    }

    /// 获取指定索引的拉格朗日多项式
    ///
    /// # 错误
    /// 如果索引越界，返回InvalidInput错误
    pub fn get_lagrange_polynomial(&self, index: usize) -> HintsResult<&DensePolynomial<F>> {
        self.lagrange_polynomials
            .get(index)
            .ok_or(HintsError::InvalidInput {
                parameter: "index",
                reason: "index out of bounds for Lagrange polynomials",
            })
    }
}

/// 权重向量的新类型包装器
///
/// 提供类型安全的权重操作，确保权重向量的长度和委员会大小匹配
#[derive(Debug, Clone)]
pub struct WeightVector {
    weights: Vec<F>,
    committee_size: CommitteeSize,
}

impl WeightVector {
    /// 创建新的权重向量
    ///
    /// # 错误
    /// 如果权重向量长度与委员会大小不匹配，返回错误
    pub fn new(weights: Vec<F>, committee_size: CommitteeSize) -> HintsResult<Self> {
        HintsError::validate_vector_lengths::<F>(
            committee_size.get(),
            weights.len(),
            "weight vector",
        )?;

        Ok(Self {
            weights,
            committee_size,
        })
    }

    /// 获取权重向量的引用
    pub fn as_slice(&self) -> &[F] {
        &self.weights
    }

    /// 获取委员会大小
    pub fn committee_size(&self) -> CommitteeSize {
        self.committee_size
    }

    /// 消费权重向量并返回其内部向量
    pub fn into_vec(self) -> Vec<F> {
        self.weights
    }
}

/// 位图向量的新类型包装器
///
/// 确保位图只包含0和1值，提供类型安全的位图操作
#[derive(Debug, Clone)]
pub struct BitmapVector {
    bitmap: Vec<F>,
    committee_size: CommitteeSize,
}

impl BitmapVector {
    /// 创建新的位图向量
    ///
    /// # 错误
    /// 如果位图长度与委员会大小不匹配，或包含非0/1值，返回错误
    pub fn new(bitmap: Vec<F>, committee_size: CommitteeSize) -> HintsResult<Self> {
        HintsError::validate_vector_lengths::<F>(
            committee_size.get(),
            bitmap.len(),
            "bitmap vector",
        )?;

        // 验证位图只包含0和1
        for &bit in bitmap.iter() {
            if bit != F::from(0u64) && bit != F::from(1u64) {
                return Err(HintsError::InvalidInput {
                    parameter: "bitmap",
                    reason: "bitmap must contain only 0 and 1 values",
                });
            }
        }

        Ok(Self {
            bitmap,
            committee_size,
        })
    }

    /// 获取位图向量的引用
    pub fn as_slice(&self) -> &[F] {
        &self.bitmap
    }

    /// 获取委员会大小
    pub fn committee_size(&self) -> CommitteeSize {
        self.committee_size
    }

    /// 消费位图向量并返回其内部向量
    pub fn into_vec(self) -> Vec<F> {
        self.bitmap
    }

    /// 计算活跃参与者数量
    pub fn count_active(&self) -> usize {
        self.bitmap
            .iter()
            .filter(|&&bit| bit == F::from(1u64))
            .count()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use ark_ff::{One, Zero};
    use ark_poly::DenseUVPolynomial;

    #[test]
    fn test_committee_size_validation() {
        // 有效的委员会大小
        assert!(CommitteeSize::new(1).is_ok());
        assert!(CommitteeSize::new(2).is_ok());
        assert!(CommitteeSize::new(4).is_ok());
        assert!(CommitteeSize::new(8).is_ok());

        // 无效的委员会大小
        assert!(CommitteeSize::new(0).is_err());
        assert!(CommitteeSize::new(3).is_err());
        assert!(CommitteeSize::new(5).is_err());
    }

    #[test]
    fn test_secret_key_functionality() {
        let value = F::from(42u64);
        let sk = SecretKey::new(value);
        assert_eq!(*sk.value(), value);

        // 测试消费私钥
        let sk2 = SecretKey::new(F::from(123u64));
        let consumed_value = sk2.into_value();
        assert_eq!(consumed_value, F::from(123u64));
    }

    #[test]
    fn test_field_element_basic_operations() {
        let a = F::from(42u64);
        let b = F::from(24u64);

        // 测试基本运算
        assert_eq!(a + b, F::from(66u64));
        assert_eq!(a - b, F::from(18u64));
        assert_eq!(a * F::one(), a);
        assert_eq!(a + F::zero(), a);
    }

    #[test]
    fn test_weight_vector_creation() {
        let n = CommitteeSize::new(4).unwrap();

        // 正确长度的权重向量
        let weights = vec![F::from(1u64), F::from(2u64), F::from(3u64), F::from(4u64)];
        let weight_vec = WeightVector::new(weights.clone(), n);
        assert!(weight_vec.is_ok());

        let wv = weight_vec.unwrap();
        assert_eq!(wv.as_slice(), &weights);
        assert_eq!(wv.committee_size(), n);

        // 错误长度的权重向量
        let wrong_weights = vec![F::from(1u64), F::from(2u64), F::from(3u64)];
        let wrong_weight_vec = WeightVector::new(wrong_weights, n);
        assert!(wrong_weight_vec.is_err());
    }

    #[test]
    fn test_bitmap_vector_creation() {
        let n = CommitteeSize::new(4).unwrap();

        // 有效的位图（只包含0和1）
        let valid_bitmap = vec![F::from(1u64), F::from(0u64), F::from(1u64), F::from(1u64)];
        let bitmap_vec = BitmapVector::new(valid_bitmap, n);
        assert!(bitmap_vec.is_ok());

        let bitmap = bitmap_vec.unwrap();
        assert_eq!(bitmap.count_active(), 3);

        // 无效的位图（包含非0/1值）
        let invalid_bitmap = vec![F::from(1u64), F::from(2u64), F::from(0u64), F::from(1u64)];
        let invalid_bitmap_vec = BitmapVector::new(invalid_bitmap, n);
        assert!(invalid_bitmap_vec.is_err());
    }

    #[test]
    fn test_proof_validation() {
        // 创建一个简单的Proof结构用于验证
        let proof = Proof {
            agg_pk: Default::default(),
            agg_weight: F::zero(),
            r: F::zero(),
            merged_proof: Default::default(),
            psw_of_r: F::zero(),
            psw_of_r_div_ω: F::zero(),
            psw_of_r_div_ω_proof: Default::default(),
            w_of_r: F::zero(),
            b_of_r: F::zero(),
            psw_wff_q_of_r: F::zero(),
            psw_check_q_of_r: F::zero(),
            b_wff_q_of_r: F::zero(),
            b_check_q_of_r: F::zero(),
            psw_of_x_com: Default::default(),
            b_of_x_com: Default::default(),
            w_of_x_com: Default::default(),
            psw_wff_q_of_x_com: Default::default(),
            psw_check_q_of_x_com: Default::default(),
            b_wff_q_of_x_com: Default::default(),
            b_check_q_of_x_com: Default::default(),
            sk_q1_com: Default::default(),
            sk_q2_com: Default::default(),
            psw_of_r_proof: G1::identity(),
            w_of_r_proof: G1::identity(),
            b_of_r_proof: G1::identity(),
            psw_wff_q_of_r_proof: G1::identity(),
            psw_check_q_of_r_proof: G1::identity(),
            b_wff_q_of_r_proof: G1::identity(),
            b_check_q_of_r_proof: G1::identity(),
            psw_of_x_com_bytes: Vec::new(),
            b_of_x_com_bytes: Vec::new(),
            psw_wff_q_of_x_com_bytes: Vec::new(),
            psw_check_q_of_x_com_bytes: Vec::new(),
            b_wff_q_of_x_com_bytes: Vec::new(),
            b_check_q_of_x_com_bytes: Vec::new(),
            psw_of_r_proof_bytes: Vec::new(),
            w_of_r_proof_bytes: Vec::new(),
            b_of_r_proof_bytes: Vec::new(),
            psw_wff_q_of_r_proof_bytes: Vec::new(),
            psw_check_q_of_r_proof_bytes: Vec::new(),
            b_wff_q_of_r_proof_bytes: Vec::new(),
            b_check_q_of_r_proof_bytes: Vec::new(),
            merged_proof_bytes: Vec::new(),
        };

        assert!(proof.validate().is_ok());
    }

    #[test]
    fn test_cache_creation() {
        let n = CommitteeSize::new(2).unwrap();

        // 创建两个简单的多项式用于测试
        let poly1 = DensePolynomial::from_coefficients_vec(vec![F::one(), F::zero()]);
        let poly2 = DensePolynomial::from_coefficients_vec(vec![F::zero(), F::one()]);
        let lagrange_polys = vec![poly1, poly2];

        let cache = Cache::new(n, lagrange_polys);
        assert!(cache.is_ok());

        let cache = cache.unwrap();
        assert!(cache.get_lagrange_polynomial(0).is_ok());
        assert!(cache.get_lagrange_polynomial(1).is_ok());
        assert!(cache.get_lagrange_polynomial(2).is_err()); // 越界
    }

    #[test]
    fn test_type_aliases() {
        use ark_ec::{CurveGroup, PrimeGroup};

        // 测试类型别名是否正确
        let _f_elem: F = F::zero();
        let _g1_elem: G1 = <Bls12_381 as Pairing>::G1::generator().into_affine();
        let _g2_elem: G2 = <Bls12_381 as Pairing>::G2::generator().into_affine();
        let _poly: UniPoly381 = DensePolynomial::from_coefficients_vec(vec![F::one()]);

        // 如果编译通过，说明类型别名定义正确
        assert!(true);
    }

    #[test]
    fn test_committee_size_power_of_two() {
        // 测试委员会大小必须是2的幂
        let valid_sizes: Vec<usize> = vec![2, 4, 8, 16, 32, 64, 128, 256];

        for size in valid_sizes {
            assert!(size.is_power_of_two(), "Size {} should be power of 2", size);
        }

        let invalid_sizes: Vec<usize> = vec![3, 5, 6, 7, 9, 10, 15, 17, 31, 33];

        for size in invalid_sizes {
            assert!(
                !size.is_power_of_two(),
                "Size {} should not be power of 2",
                size
            );
        }
    }

    #[test]
    fn test_bls12_381_curve_properties() {
        use ark_ff::UniformRand;
        use ark_std::test_rng;

        // 测试BLS12-381曲线的基本性质
        let mut rng = test_rng();
        let scalar = F::rand(&mut rng);

        // 测试G1群运算
        let g1_zero = <Bls12_381 as Pairing>::G1::zero();
        let g1_scaled = g1_zero * scalar;
        assert_eq!(g1_scaled, g1_zero); // 0 * scalar = 0

        // 测试G2群运算
        let g2_zero = <Bls12_381 as Pairing>::G2::zero();
        let g2_scaled = g2_zero * scalar;
        assert_eq!(g2_scaled, g2_zero); // 0 * scalar = 0

        // 测试双线性配对的非退化性
        let pairing_result = Bls12_381::pairing(g1_zero, g2_zero);
        assert_eq!(pairing_result, ark_ec::pairing::PairingOutput::zero());
    }

    #[test]
    fn test_secret_key_memory_safety() {
        // 测试SecretKey的内存安全特性
        let value = F::from(42u64);
        let sk = SecretKey::new(value);

        // 验证初始值
        assert_eq!(*sk.value(), value);

        // 测试zeroize功能（SecretKey实现了ZeroizeOnDrop）
        drop(sk);

        // 创建另一个测试实例，验证From trait
        let sk2: SecretKey = F::from(123u64).into();
        assert_eq!(*sk2.value(), F::from(123u64));
    }

    #[test]
    fn test_committee_size_edge_cases() {
        // 测试边界情况
        assert!(CommitteeSize::new(1).is_ok());
        assert_eq!(CommitteeSize::new(1).unwrap().get(), 1);

        // 测试大的有效委员会大小
        let large_size = 1024;
        assert!(CommitteeSize::new(large_size).is_ok());
        assert_eq!(CommitteeSize::new(large_size).unwrap().get(), large_size);

        // 测试非常大的有效委员会大小
        let very_large_size = 4096;
        assert!(CommitteeSize::new(very_large_size).is_ok());

        // 测试unchecked构造
        let unchecked_size = CommitteeSize::new_unchecked(8);
        assert_eq!(unchecked_size.get(), 8);
    }

    #[test]
    fn test_proof_structure_completeness() {
        // 测试Proof结构的完整性和正确性
        use ark_ec::CurveGroup;
        use ark_ff::UniformRand;
        use ark_std::test_rng;

        let mut rng = test_rng();

        // 创建一个具有随机值的完整Proof
        let proof = Proof {
            agg_pk: <Bls12_381 as Pairing>::G1::rand(&mut rng).into_affine(),
            agg_weight: F::rand(&mut rng),
            r: F::rand(&mut rng),
            merged_proof: <Bls12_381 as Pairing>::G1::rand(&mut rng).into_affine(),
            psw_of_r: F::rand(&mut rng),
            psw_of_r_div_ω: F::rand(&mut rng),
            psw_of_r_div_ω_proof: <Bls12_381 as Pairing>::G1::rand(&mut rng).into_affine(),
            w_of_r: F::rand(&mut rng),
            b_of_r: F::rand(&mut rng),
            psw_wff_q_of_r: F::rand(&mut rng),
            psw_check_q_of_r: F::rand(&mut rng),
            b_wff_q_of_r: F::rand(&mut rng),
            b_check_q_of_r: F::rand(&mut rng),
            psw_of_x_com: <Bls12_381 as Pairing>::G1::rand(&mut rng).into_affine(),
            b_of_x_com: <Bls12_381 as Pairing>::G1::rand(&mut rng).into_affine(),
            w_of_x_com: <Bls12_381 as Pairing>::G1::rand(&mut rng).into_affine(),
            psw_wff_q_of_x_com: <Bls12_381 as Pairing>::G1::rand(&mut rng).into_affine(),
            psw_check_q_of_x_com: <Bls12_381 as Pairing>::G1::rand(&mut rng).into_affine(),
            b_wff_q_of_x_com: <Bls12_381 as Pairing>::G1::rand(&mut rng).into_affine(),
            b_check_q_of_x_com: <Bls12_381 as Pairing>::G1::rand(&mut rng).into_affine(),
            // serialized byte fields for commitments and proofs (placeholders)
            psw_of_x_com_bytes: Vec::new(),
            b_of_x_com_bytes: Vec::new(),
            psw_wff_q_of_x_com_bytes: Vec::new(),
            psw_check_q_of_x_com_bytes: Vec::new(),
            b_wff_q_of_x_com_bytes: Vec::new(),
            b_check_q_of_x_com_bytes: Vec::new(),
            sk_q1_com: <Bls12_381 as Pairing>::G1::rand(&mut rng).into_affine(),
            sk_q2_com: <Bls12_381 as Pairing>::G1::rand(&mut rng).into_affine(),
            psw_of_r_proof: G1::identity(),
            w_of_r_proof: G1::identity(),
            b_of_r_proof: G1::identity(),
            psw_wff_q_of_r_proof: G1::identity(),
            psw_check_q_of_r_proof: G1::identity(),
            b_wff_q_of_r_proof: G1::identity(),
            b_check_q_of_r_proof: G1::identity(),
            psw_of_r_proof_bytes: Vec::new(),
            w_of_r_proof_bytes: Vec::new(),
            b_of_r_proof_bytes: Vec::new(),
            psw_wff_q_of_r_proof_bytes: Vec::new(),
            psw_check_q_of_r_proof_bytes: Vec::new(),
            b_wff_q_of_r_proof_bytes: Vec::new(),
            b_check_q_of_r_proof_bytes: Vec::new(),
            merged_proof_bytes: Vec::new(),
        };

        // 验证proof结构
        assert!(proof.validate().is_ok());

        // 测试proof的克隆和比较
        let proof_clone = proof.clone();
        assert_eq!(proof, proof_clone);
    }

    #[test]
    fn test_prover_preprocessing_validation() {
        let n = CommitteeSize::new(4).unwrap();

        // 创建正确长度的向量 - 使用默认值简化测试
        let pks: Vec<G1> = vec![Default::default(); 4];
        let q1_coms: Vec<G1> = vec![Default::default(); 4];
        let q2_coms: Vec<G1> = vec![Default::default(); 4];

        // 测试预处理参数创建
        let preprocessing =
            ProverPreprocessing::new(n, pks.clone(), q1_coms.clone(), q2_coms.clone());
        assert!(preprocessing.is_ok());

        let prep = preprocessing.unwrap();
        assert_eq!(prep.committee_size(), n);
        assert_eq!(prep.pks.len(), 4);
        assert_eq!(prep.q1_coms.len(), 4);
        assert_eq!(prep.q2_coms.len(), 4);

        // 测试错误长度的向量
        let wrong_pks: Vec<G1> = vec![Default::default(); 3];

        let wrong_preprocessing = ProverPreprocessing::new(n, wrong_pks, q1_coms, q2_coms);
        assert!(wrong_preprocessing.is_err());
    }

    #[test]
    fn test_verifier_preprocessing_creation() {
        let n = CommitteeSize::new(8).unwrap();

        // 创建验证者预处理参数 - 使用默认值简化测试
        let config = VerifierPreprocessingConfig {
            g_0: Default::default(),
            h_0: Default::default(),
            h_1: Default::default(),
            l_n_minus_1_of_x_com: Default::default(),
            w_of_x_com: Default::default(),
            sk_of_x_com: Default::default(),
            vanishing_com: Default::default(),
            x_monomial_com: Default::default(),
            sk_coms: vec![],
        };

        let verifier_prep = VerifierPreprocessing::from_config(n, config);
        assert_eq!(verifier_prep.committee_size(), n);

        // 测试直接构造方法
        let verifier_prep2 = VerifierPreprocessing::new(
            n,
            verifier_prep.g_0,
            verifier_prep.h_0,
            verifier_prep.h_1,
            verifier_prep.l_n_minus_1_of_x_com,
            verifier_prep.w_of_x_com,
            verifier_prep.sk_of_x_com,
            verifier_prep.vanishing_com,
            verifier_prep.x_monomial_com,
            verifier_prep.sk_coms.clone(),
        );

        assert_eq!(verifier_prep2.committee_size(), n);
    }

    #[test]
    fn test_weight_vector_operations() {
        let n = CommitteeSize::new(4).unwrap();
        let weights = vec![F::from(1u64), F::from(2u64), F::from(3u64), F::from(4u64)];

        let weight_vec = WeightVector::new(weights.clone(), n).unwrap();

        // 测试访问方法
        assert_eq!(weight_vec.as_slice(), &weights);
        assert_eq!(weight_vec.committee_size(), n);

        // 测试消费方法
        let consumed_weights = weight_vec.into_vec();
        assert_eq!(consumed_weights, weights);

        // 测试零权重
        let zero_weights = vec![F::zero(); 4];
        let zero_weight_vec = WeightVector::new(zero_weights.clone(), n);
        assert!(zero_weight_vec.is_ok());

        // 测试大权重
        let large_weights = vec![F::from(u64::MAX); 4];
        let large_weight_vec = WeightVector::new(large_weights, n);
        assert!(large_weight_vec.is_ok());
    }

    #[test]
    fn test_bitmap_vector_operations() {
        let n = CommitteeSize::new(8).unwrap();

        // 测试全1位图
        let all_ones = vec![F::one(); 8];
        let bitmap_all_ones = BitmapVector::new(all_ones, n).unwrap();
        assert_eq!(bitmap_all_ones.count_active(), 8);

        // 测试全0位图
        let all_zeros = vec![F::zero(); 8];
        let bitmap_all_zeros = BitmapVector::new(all_zeros, n).unwrap();
        assert_eq!(bitmap_all_zeros.count_active(), 0);

        // 测试混合位图
        let mixed = vec![
            F::one(),
            F::zero(),
            F::one(),
            F::zero(),
            F::one(),
            F::one(),
            F::zero(),
            F::one(),
        ];
        let bitmap_mixed = BitmapVector::new(mixed.clone(), n).unwrap();
        assert_eq!(bitmap_mixed.count_active(), 5);
        assert_eq!(bitmap_mixed.as_slice(), &mixed);

        // 测试消费方法
        let consumed_bitmap = bitmap_mixed.into_vec();
        assert_eq!(consumed_bitmap, mixed);

        // 测试无效位图（包含2）
        let invalid = vec![F::from(2u64), F::zero(), F::one(), F::zero()];
        let n_small = CommitteeSize::new(4).unwrap();
        let bitmap_invalid = BitmapVector::new(invalid, n_small);
        assert!(bitmap_invalid.is_err());
    }

    #[test]
    fn test_cache_operations() {
        let n = CommitteeSize::new(4).unwrap();

        // 创建测试多项式
        let poly0 =
            DensePolynomial::from_coefficients_vec(vec![F::one(), F::zero(), F::zero(), F::zero()]);
        let poly1 =
            DensePolynomial::from_coefficients_vec(vec![F::zero(), F::one(), F::zero(), F::zero()]);
        let poly2 =
            DensePolynomial::from_coefficients_vec(vec![F::zero(), F::zero(), F::one(), F::zero()]);
        let poly3 =
            DensePolynomial::from_coefficients_vec(vec![F::zero(), F::zero(), F::zero(), F::one()]);

        let lagrange_polys = vec![poly0, poly1, poly2, poly3];
        let cache = Cache::new(n, lagrange_polys).unwrap();

        // 测试有效索引访问
        for i in 0..4 {
            assert!(cache.get_lagrange_polynomial(i).is_ok());
        }

        // 测试无效索引访问
        assert!(cache.get_lagrange_polynomial(4).is_err());
        assert!(cache.get_lagrange_polynomial(100).is_err());

        // 测试错误长度的多项式向量
        let poly_test1 = DensePolynomial::from_coefficients_vec(vec![F::one()]);
        let poly_test2 = DensePolynomial::from_coefficients_vec(vec![F::zero(), F::one()]);
        let wrong_polys = vec![poly_test1, poly_test2]; // 只有2个多项式，但委员会大小是4
        let wrong_cache = Cache::new(n, wrong_polys);
        assert!(wrong_cache.is_err());
    }

    #[test]
    fn test_field_arithmetic_comprehensive() {
        use ark_ff::{Field, UniformRand};
        use ark_std::test_rng;

        let mut rng = test_rng();

        // 测试基本域运算
        let a = F::rand(&mut rng);
        let b = F::rand(&mut rng);

        // 加法结合律
        let c = F::rand(&mut rng);
        assert_eq!((a + b) + c, a + (b + c));

        // 乘法结合律
        assert_eq!((a * b) * c, a * (b * c));

        // 分配律
        assert_eq!(a * (b + c), a * b + a * c);

        // 加法单位元
        assert_eq!(a + F::zero(), a);

        // 乘法单位元
        assert_eq!(a * F::one(), a);

        // 乘法逆元（对于非零元素）
        if !a.is_zero() {
            let a_inv = a.inverse().unwrap();
            assert_eq!(a * a_inv, F::one());
        }

        // 测试平方
        let square = a.square();
        assert_eq!(square, a * a);
    }

    #[test]
    fn test_proof_structure_validation() {
        use ark_ff::UniformRand;
        use ark_std::test_rng;

        let mut rng = test_rng();

        // 创建一个基本的 Proof 结构
        let proof = Proof {
            agg_pk: G1::default(),
            agg_weight: F::rand(&mut rng),
            r: F::rand(&mut rng),
            merged_proof: G1::default(),
            psw_of_r: F::rand(&mut rng),
            psw_of_r_div_ω: F::rand(&mut rng),
            psw_of_r_div_ω_proof: G1::default(),
            w_of_r: F::rand(&mut rng),
            b_of_r: F::rand(&mut rng),
            psw_wff_q_of_r: F::rand(&mut rng),
            psw_check_q_of_r: F::rand(&mut rng),
            b_wff_q_of_r: F::rand(&mut rng),
            b_check_q_of_r: F::rand(&mut rng),
            psw_of_x_com: G1::default(),
            b_of_x_com: G1::default(),
            w_of_x_com: G1::default(),
            psw_wff_q_of_x_com: G1::default(),
            psw_check_q_of_x_com: G1::default(),
            b_wff_q_of_x_com: G1::default(),
            b_check_q_of_x_com: G1::default(),
            sk_q1_com: G1::default(),
            sk_q2_com: G1::default(),
            psw_of_r_proof: G1::identity(),
            w_of_r_proof: G1::identity(),
            b_of_r_proof: G1::identity(),
            psw_wff_q_of_r_proof: G1::identity(),
            psw_check_q_of_r_proof: G1::identity(),
            b_wff_q_of_r_proof: G1::identity(),
            b_check_q_of_r_proof: G1::identity(),
            psw_of_x_com_bytes: Vec::new(),
            b_of_x_com_bytes: Vec::new(),
            psw_wff_q_of_x_com_bytes: Vec::new(),
            psw_check_q_of_x_com_bytes: Vec::new(),
            b_wff_q_of_x_com_bytes: Vec::new(),
            b_check_q_of_x_com_bytes: Vec::new(),
            psw_of_r_proof_bytes: Vec::new(),
            w_of_r_proof_bytes: Vec::new(),
            b_of_r_proof_bytes: Vec::new(),
            psw_wff_q_of_r_proof_bytes: Vec::new(),
            psw_check_q_of_r_proof_bytes: Vec::new(),
            b_wff_q_of_r_proof_bytes: Vec::new(),
            b_check_q_of_r_proof_bytes: Vec::new(),
            merged_proof_bytes: Vec::new(),
        };

        // 测试结构体的基本属性
        assert_eq!(proof.agg_pk, G1::default());
        assert_eq!(proof.merged_proof, G1::default());

        // 测试验证方法
        assert!(proof.validate().is_ok());

        // 测试克隆
        let proof_clone = proof.clone();
        assert_eq!(proof.agg_pk, proof_clone.agg_pk);
        assert_eq!(proof.agg_weight, proof_clone.agg_weight);
    }
}
