//! Cryptographic algorithm implementations
//!
//! Contains specific algorithm implementations as separate submodules.
//! All algorithms depend on the shared infrastructure from the core module.

pub mod fs_sts;
pub mod hints;

// 为了避免命名冲突，提供具体的模块重新导出而不是使用通配符
pub use fs_sts::{
    BloomFilterParams, ForwardSecureBloomFilter, FsStsAggregatedSignature, FsStsKeyGenerator,
    FsStsPartialSignature, FsStsPreprocessor, FsStsPrivateKey, FsStsPublicKey, FsStsPublicParams,
    FsStsSigner, FsStsVerifier,
};

pub use hints::{polynomial::*, preprocess::*, prove, setup, verify_safe as hints_verify};
