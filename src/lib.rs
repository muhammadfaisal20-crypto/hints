//! hinTS: Weighted threshold signatures library
//!
//! Implements two cryptographic algorithms:
//! - hinTS: Weighted threshold signatures
//! - FS-STS: Forward-secure threshold signatures

pub mod algorithms;
pub mod core;

pub use core::error::*;
pub use core::kzg::*;
pub use core::types::*;
pub use core::utils::*;

pub use algorithms::fs_sts::{
    BloomFilterParams, ForwardSecureBloomFilter, FsStsAggregatedSignature, FsStsKeyGenerator,
    FsStsPartialSignature, FsStsPreprocessor, FsStsPrivateKey, FsStsPublicKey, FsStsPublicParams,
    FsStsSigner, FsStsVerifier,
};
pub use algorithms::hints::{
    polynomial::*, preprocess::*, prove, setup, verify_safe as hints_verify,
};

use ark_std::{rand::Rng, test_rng, UniformRand};

/// 生成随机权重向量
///
/// # 参数
/// * `n` - 权重向量的长度
///
/// # 返回
/// 返回长度为n的随机权重向量
pub fn sample_weights(n: usize) -> Vec<crate::core::types::F> {
    let mut rng = &mut test_rng();
    (0..n)
        .map(|_| crate::core::types::F::from(u64::rand(&mut rng)))
        .collect()
}

/// Generate random bitmap vector
///
/// # Parameters
/// * `n` - length of the bitmap vector
/// * `probability` - probability of being true
///
/// # Returns
/// Returns a random bitmap vector of length n
pub fn sample_bitmap(n: usize, probability: f64) -> Vec<crate::core::types::F> {
    let rng = &mut test_rng();
    let mut bitmap = vec![];
    for _i in 0..n {
        let bit = rng.gen_bool(probability);
        bitmap.push(crate::core::types::F::from(bit));
    }
    bitmap
}

/// Prepare Lagrange polynomial cache
///
/// # Parameters
/// * `n` - committee size
///
/// # Returns
/// Returns cache containing Lagrange polynomials
pub fn prepare_cache(n: usize) -> crate::core::types::Cache {
    let mut lagrange_polynomials = vec![];
    for i in 0..n {
        let l_i_of_x = crate::core::utils::lagrange_poly(n, i);
        lagrange_polynomials.push(l_i_of_x);
    }
    crate::core::types::Cache {
        lagrange_polynomials,
    }
}

/// Generate random secret key vector
///
/// # Parameters
/// * `num_parties` - number of parties
///
/// # Returns
/// Returns a random secret key vector of length num_parties
pub fn sample_secret_keys(num_parties: usize) -> Vec<crate::core::types::F> {
    let mut rng = test_rng();
    let mut keys = vec![];
    for _ in 0..num_parties {
        keys.push(crate::core::types::F::rand(&mut rng));
    }
    keys
}
