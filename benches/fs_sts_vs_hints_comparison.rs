//! FS-STS vs hinTS 性能对比测试
//!
//! 本文件比较FS-STS（前向安全阈值签名）和hinTS（加权阈值签名）
//! 在各个算法阶段的性能表现

use ark_bls12_381::Bls12_381;
use ark_poly::univariate::DensePolynomial;
use ark_std::test_rng;
use criterion::{criterion_group, criterion_main, Criterion};
use hints::{
    algorithms::{
        fs_sts::{FsStsKeyGenerator, FsStsPreprocessor, FsStsSigner, FsStsVerifier},
        hints::{prove, setup, verify_safe},
    },
    core::{
        kzg::KZG10,
        types::{CommitteeSize, F, G1, G2},
    },
    prepare_cache, sample_bitmap, sample_secret_keys, sample_weights,
};
use std::hint::black_box;

/// 基准测试配置
fn configure_criterion() -> Criterion {
    Criterion::default()
        .sample_size(10)
        .measurement_time(std::time::Duration::from_secs(20)) // 减少测量时间
        .warm_up_time(std::time::Duration::from_secs(5)) // 减少预热时间
}

/// FS-STS Setup vs hinTS setup 性能对比
fn bench_setup_comparison(c: &mut Criterion) {
    let mut group = c.benchmark_group("Setup Phase");

    // 测试不同委员会大小
    for committee_size in [16, 32, 64, 128, 256] {
        let committee_size = CommitteeSize::new(committee_size).unwrap();
        let n = committee_size.get();

        // FS-STS Setup
        group.bench_function(format!("FS-STS Setup n={}", n), |b| {
            b.iter(|| {
                let key_gen = FsStsKeyGenerator::new(
                    black_box(n),
                    black_box(1000), // expected messages
                    black_box(0.01), // false positive rate
                )
                .unwrap();
                black_box(key_gen);
            });
        });

        // hinTS setup
        group.bench_function(format!("hinTS Setup n={}", n), |b| {
            let mut rng = test_rng();
            let weights = sample_weights(n);
            let secret_keys = sample_secret_keys(n);
            let kzg_params =
                KZG10::<Bls12_381, DensePolynomial<F>>::setup(n + 10, &mut rng).unwrap(); // 确保足够的度数

            b.iter(|| {
                let _result = setup(
                    black_box(n),
                    black_box(&kzg_params),
                    black_box(&weights),
                    black_box(&secret_keys),
                );
            });
        });
    }

    group.finish();
}

/// FS-STS PreProcess vs hinTS 预处理 性能对比
fn bench_preprocessing_comparison(c: &mut Criterion) {
    let mut group = c.benchmark_group("Preprocessing Phase");

    // 测试不同委员会大小
    for committee_size in [16, 32, 64, 128] {
        let committee_size = CommitteeSize::new(committee_size).unwrap();
        let n = committee_size.get();

        // FS-STS 预处理设置
        let key_gen = FsStsKeyGenerator::new(n, 1000, 0.01).unwrap();
        let (private_keys, public_keys): (Vec<_>, Vec<_>) =
            (0..n).map(|i| key_gen.generate_keypair(i).unwrap()).unzip();
        let hints: Vec<_> = private_keys
            .iter()
            .enumerate()
            .map(|(i, pk)| key_gen.generate_hint(i, pk.global_secret, n).unwrap())
            .collect();

        // FS-STS PreProcess
        group.bench_function(format!("FS-STS PreProcess n={}", n), |b| {
            let preprocessor = FsStsPreprocessor::new(key_gen.public_params.clone());
            b.iter(|| {
                let _result = preprocessor.preprocess(
                    black_box(&hints),
                    black_box(&public_keys),
                    black_box(n),
                );
            });
        });

        // hinTS 预处理（setup已经包含预处理，这里测量缓存准备）
        group.bench_function(format!("hinTS Preprocessing n={}", n), |b| {
            b.iter(|| {
                let _cache = prepare_cache(black_box(n));
            });
        });
    }

    group.finish();
}

/// FS-STS SignAgg vs hinTS prove 性能对比
fn bench_proof_generation_comparison(c: &mut Criterion) {
    let mut group = c.benchmark_group("Proof Generation Phase");

    // 测试不同委员会大小
    for committee_size in [4, 8, 16] {
        // 只测试n=4
        let committee_size = CommitteeSize::new(committee_size).unwrap();
        let n = committee_size.get();

        // FS-STS 签名聚合设置
        let key_gen = FsStsKeyGenerator::new(n, 1000, 0.01).unwrap();
        let (private_keys, public_keys): (Vec<_>, Vec<_>) =
            (0..n).map(|i| key_gen.generate_keypair(i).unwrap()).unzip();
        let hints: Vec<_> = private_keys
            .iter()
            .enumerate()
            .map(|(i, pk)| key_gen.generate_hint(i, pk.global_secret, n).unwrap())
            .collect();

        let preprocessor = FsStsPreprocessor::new(key_gen.public_params.clone());
        let (agg_key, verification_key) = preprocessor.preprocess(&hints, &public_keys, n).unwrap();

        let signer = FsStsSigner::new(key_gen.public_params.clone(), n);
        let message = b"benchmark message";

        // 生成部分签名
        let mut partial_signatures = Vec::new();
        let mut signer_indices = Vec::new();
        for (i, private_key) in private_keys.iter().enumerate() {
            if let Ok(sig) = signer.partial_sign(&mut private_key.clone(), message) {
                partial_signatures.push(sig);
                signer_indices.push(i);
            }
        }

        // FS-STS SignAgg
        group.bench_function(format!("FS-STS SignAgg n={}", n), |b| {
            let verifier = FsStsVerifier::new(key_gen.public_params.clone());
            let all_secrets: Vec<F> = private_keys.iter().map(|pk| pk.global_secret).collect();
            b.iter(|| {
                let _result = verifier.aggregate_signatures(
                    black_box(&partial_signatures),
                    black_box(&agg_key),
                    black_box(&hints),
                    black_box(&all_secrets),
                    black_box(&verification_key),
                    black_box(message),
                    black_box(2), // threshold
                );
            });
        });

        // hinTS prove
        let mut rng = test_rng();
        let weights = sample_weights(n);
        let secret_keys = sample_secret_keys(n);
        let bitmap = sample_bitmap(n, 0.5);
        let kzg_params = KZG10::<Bls12_381, DensePolynomial<F>>::setup(
            n + 10, // 确保足够的度数
            &mut rng,
        )
        .unwrap();

        let (verifier_pp, prover_pp) = setup(n, &kzg_params, &weights, &secret_keys).unwrap();

        let cache = prepare_cache(n);

        group.bench_function(format!("hinTS Prove n={}", n), |b| {
            b.iter(|| {
                let _proof = prove(
                    black_box(&kzg_params),
                    black_box(&prover_pp),
                    black_box(&cache),
                    black_box(&weights),
                    black_box(&bitmap),
                );
            });
        });
    }

    group.finish();
}

/// FS-STS Verify vs hinTS verify 性能对比
fn bench_verification_comparison(c: &mut Criterion) {
    let mut group = c.benchmark_group("Verification Phase");

    // 测试不同委员会大小
    for committee_size in [4, 8, 16] {
        let committee_size = CommitteeSize::new(committee_size).unwrap();
        let n = committee_size.get();

        // FS-STS 验证设置
        let key_gen = FsStsKeyGenerator::new(n, 1000, 0.01).unwrap();
        let (private_keys, public_keys): (Vec<_>, Vec<_>) =
            (0..n).map(|i| key_gen.generate_keypair(i).unwrap()).unzip();
        let hints: Vec<_> = private_keys
            .iter()
            .enumerate()
            .map(|(i, pk)| key_gen.generate_hint(i, pk.global_secret, n).unwrap())
            .collect();

        let preprocessor = FsStsPreprocessor::new(key_gen.public_params.clone());
        let (agg_key, verification_key) = preprocessor.preprocess(&hints, &public_keys, n).unwrap();

        let signer = FsStsSigner::new(key_gen.public_params.clone(), n);
        let message = b"benchmark message";

        // 生成部分签名
        let mut partial_signatures = Vec::new();
        let mut signer_indices = Vec::new();
        for (i, private_key) in private_keys.iter().enumerate() {
            if let Ok(sig) = signer.partial_sign(&mut private_key.clone(), message) {
                partial_signatures.push(sig);
                signer_indices.push(i);
            }
        }

        let verifier = FsStsVerifier::new(key_gen.public_params.clone());
        let all_secrets: Vec<F> = private_keys.iter().map(|pk| pk.global_secret).collect();
        let aggregated_signature = verifier
            .aggregate_signatures(
                &partial_signatures,
                &agg_key,
                &hints,
                &all_secrets,
                &verification_key,
                message,
                2,
            )
            .unwrap();

        // FS-STS Verify
        group.bench_function(format!("FS-STS Verify n={}", n), |b| {
            b.iter(|| {
                let _result = verifier.verify_aggregated_signature(
                    black_box(&aggregated_signature),
                    black_box(message),
                    black_box(2), // threshold
                    black_box(&verification_key),
                );
            });
        });

        // hinTS verify
        let mut rng = test_rng();
        let weights = sample_weights(n);
        let secret_keys = sample_secret_keys(n);
        let bitmap = sample_bitmap(n, 0.5);
        let kzg_params = KZG10::<Bls12_381, DensePolynomial<F>>::setup(n + 10, &mut rng).unwrap(); // 确保足够的度数

        let (verifier_pp, prover_pp) = setup(n, &kzg_params, &weights, &secret_keys).unwrap();

        let cache = prepare_cache(n);
        let proof = prove(&kzg_params, &prover_pp, &cache, &weights, &bitmap);

        // hinTS verify
        group.bench_function(format!("hinTS Verify n={}", n), |b| {
            b.iter(|| {
                let _result = verify_safe(black_box(&verifier_pp), black_box(&proof));
            });
        });
    }

    group.finish();
}

/// 内存使用对比测试
fn bench_memory_usage_comparison(c: &mut Criterion) {
    let mut group = c.benchmark_group("Memory Usage");

    let committee_size = 8;
    let committee_size = CommitteeSize::new(committee_size).unwrap();
    let n = committee_size.get();

    // FS-STS 内存使用
    group.bench_function("FS-STS Memory (n=8)", |b| {
        b.iter(|| {
            let key_gen = FsStsKeyGenerator::new(n, 10, 0.01).unwrap();
            let (private_keys, public_keys): (Vec<_>, Vec<_>) =
                (0..n).map(|i| key_gen.generate_keypair(i).unwrap()).unzip();
            let hints: Vec<_> = private_keys
                .iter()
                .enumerate()
                .map(|(i, pk)| key_gen.generate_hint(i, pk.global_secret, n).unwrap())
                .collect();

            let preprocessor = FsStsPreprocessor::new(key_gen.public_params.clone());
            let (_agg_key, _verification_key) =
                preprocessor.preprocess(&hints, &public_keys, n).unwrap();

            black_box((key_gen, private_keys, public_keys, hints));
        });
    });

    // hinTS 内存使用
    group.bench_function("hinTS Memory (n=8)", |b| {
        let mut rng = test_rng();
        let weights = sample_weights(n);
        let secret_keys = sample_secret_keys(n);
        let kzg_params = KZG10::<Bls12_381, DensePolynomial<F>>::setup(n + 10, &mut rng).unwrap(); // 确保足够的度数

        b.iter(|| {
            let (_verifier_pp, _prover_pp) = setup(n, &kzg_params, &weights, &secret_keys).unwrap();

            let _cache = prepare_cache(n);

            black_box((kzg_params.clone(), weights.clone(), secret_keys.clone()));
        });
    });

    group.finish();
}

criterion_group! {
    name = fs_sts_vs_hints_benches;
    config = configure_criterion();
    targets =
        bench_setup_comparison,
        bench_preprocessing_comparison,
        bench_proof_generation_comparison,
        bench_verification_comparison,
        bench_memory_usage_comparison,
}

criterion_main!(fs_sts_vs_hints_benches);
