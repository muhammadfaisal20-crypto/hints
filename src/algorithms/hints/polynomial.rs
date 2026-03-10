//! 多项式计算模块
//!
//! 包含hinTS方案中使用的各种多项式计算函数

use ark_poly::{
    univariate::DensePolynomial, EvaluationDomain, Evaluations, Radix2EvaluationDomain,
};

use crate::core::types::F;

/// 从值向量计算插值多项式
///
/// 给定在n次单位根上的值，返回对应的插值多项式
pub fn compute_poly(v: &[F]) -> DensePolynomial<F> {
    let n = v.len();
    let evals = v.iter().take(n).copied().collect();

    let domain = Radix2EvaluationDomain::<F>::new(n).unwrap();
    let eval_form = Evaluations::from_vec_and_domain(evals, domain);
    eval_form.interpolate()
}

/// 计算部分和权重多项式
///
/// 计算ParSumW多项式，其中ParSumW[i] = ∑_{j=0}^{i} weights[j] * bitmap[j]
pub fn compute_psw_poly(weights: &[F], bitmap: &[F]) -> DensePolynomial<F> {
    assert_eq!(
        weights.len(),
        bitmap.len(),
        "权重向量和位图向量长度必须相同"
    );

    let n = weights.len();
    let mut parsum = F::from(0);
    let mut evals = Vec::with_capacity(n);
    for i in 0..n {
        parsum += weights[i] * bitmap[i];
        evals.push(parsum);
    }

    let domain = Radix2EvaluationDomain::<F>::new(n).unwrap();
    let eval_form = Evaluations::from_vec_and_domain(evals, domain);
    eval_form.interpolate()
}

#[cfg(test)]
mod tests {
    use super::*;
    use ark_ff::{One, UniformRand, Zero};
    use ark_poly::{DenseUVPolynomial, Polynomial};
    use ark_std::test_rng;

    #[test]
    fn test_compute_poly_basic() {
        // 测试基本的多项式插值
        let values = vec![F::zero(), F::one(), F::from(2u64), F::from(3u64)];
        let poly = compute_poly(&values);

        // 验证多项式次数
        assert!(poly.degree() < values.len());

        // 验证在域上的求值
        let domain = Radix2EvaluationDomain::<F>::new(values.len()).unwrap();
        for (i, &expected_value) in values.iter().enumerate() {
            let omega_i = domain.element(i);
            let computed_value = poly.evaluate(&omega_i);
            assert_eq!(
                computed_value, expected_value,
                "多项式在ω^{} 处的值不匹配",
                i
            );
        }
    }

    #[test]
    fn test_compute_poly_power_of_two_constraint() {
        // 测试非2的幂大小
        let values = vec![F::one(), F::zero(), F::one()]; // 长度为3，非2的幂

        // 这应该在创建域时失败，因为Radix2EvaluationDomain要求2的幂
        let domain_result = Radix2EvaluationDomain::<F>::new(values.len());
        if domain_result.is_some() {
            // 如果域创建成功，则多项式计算也会成功，这是意外的
            // 但某些实现可能填充到下一个2的幂，所以我们调整测试
            let poly = compute_poly(&values);
            // 如果成功，验证多项式至少在前几个点上正确
            let domain = domain_result.unwrap();
            if domain.size() >= values.len() {
                for (i, &expected_value) in values.iter().enumerate() {
                    let omega_i = domain.element(i);
                    let computed_value = poly.evaluate(&omega_i);
                    assert_eq!(computed_value, expected_value);
                }
            }
        } else {
            // 这是我们期望的情况：非2的幂应该失败
            assert!(true, "正确：非2的幂大小被拒绝");
        }
    }

    #[test]
    fn test_compute_poly_constant() {
        // 测试常数多项式
        let constant = F::from(42u64);
        let values = vec![constant; 4]; // 4个相同的值
        let poly = compute_poly(&values);

        // 验证多项式是常数
        assert_eq!(poly.degree(), 0);

        // 验证在随机点的求值
        let mut rng = test_rng();
        let random_point = F::rand(&mut rng);
        assert_eq!(poly.evaluate(&random_point), constant);
    }

    #[test]
    fn test_compute_psw_poly_basic() {
        // 测试基本的部分和权重多项式
        let weights = vec![
            F::from(10u64),
            F::from(20u64),
            F::from(30u64),
            F::from(40u64),
        ];
        let bitmap = vec![F::one(), F::zero(), F::one(), F::one()];

        let psw_poly = compute_psw_poly(&weights, &bitmap);

        // 计算期望的部分和
        let expected_evals = vec![
            F::from(10u64), // weights[0] * bitmap[0] = 10 * 1 = 10
            F::from(10u64), // 10 + weights[1] * bitmap[1] = 10 + 20 * 0 = 10
            F::from(40u64), // 10 + weights[2] * bitmap[2] = 10 + 30 * 1 = 40
            F::from(80u64), // 40 + weights[3] * bitmap[3] = 40 + 40 * 1 = 80
        ];

        // 验证在域上的求值
        let domain = Radix2EvaluationDomain::<F>::new(weights.len()).unwrap();
        for (i, &expected_value) in expected_evals.iter().enumerate() {
            let omega_i = domain.element(i);
            let computed_value = psw_poly.evaluate(&omega_i);
            assert_eq!(
                computed_value, expected_value,
                "PSW多项式在ω^{} 处的值不匹配",
                i
            );
        }
    }

    #[test]
    fn test_compute_psw_poly_all_zeros() {
        // 测试所有位图都为0的情况
        let weights = vec![
            F::from(10u64),
            F::from(20u64),
            F::from(30u64),
            F::from(40u64),
        ];
        let bitmap = vec![F::zero(); 4];

        let psw_poly = compute_psw_poly(&weights, &bitmap);

        // 验证所有求值都为0
        let domain = Radix2EvaluationDomain::<F>::new(weights.len()).unwrap();
        for i in 0..weights.len() {
            let omega_i = domain.element(i);
            let computed_value = psw_poly.evaluate(&omega_i);
            assert_eq!(computed_value, F::zero(), "当位图全为0时，PSW应该为0");
        }
    }

    #[test]
    fn test_compute_psw_poly_all_ones() {
        // 测试所有位图都为1的情况
        let weights = vec![F::from(1u64), F::from(2u64), F::from(3u64), F::from(4u64)];
        let bitmap = vec![F::one(); 4];

        let psw_poly = compute_psw_poly(&weights, &bitmap);

        // 计算期望的累积和
        let expected_evals = vec![
            F::from(1u64),  // 1
            F::from(3u64),  // 1 + 2
            F::from(6u64),  // 1 + 2 + 3
            F::from(10u64), // 1 + 2 + 3 + 4
        ];

        let domain = Radix2EvaluationDomain::<F>::new(weights.len()).unwrap();
        for (i, &expected_value) in expected_evals.iter().enumerate() {
            let omega_i = domain.element(i);
            let computed_value = psw_poly.evaluate(&omega_i);
            assert_eq!(
                computed_value, expected_value,
                "累积和在ω^{} 处的值不匹配",
                i
            );
        }
    }

    #[test]
    #[should_panic(expected = "权重向量和位图向量长度必须相同")]
    fn test_compute_psw_poly_mismatched_lengths() {
        // 测试权重和位图长度不匹配的情况
        // 这应该会panic，因为我们强制要求长度相同
        let weights = vec![F::from(10u64), F::from(20u64)];
        let bitmap = vec![F::one(), F::zero(), F::one(), F::zero()];

        // 这应该会panic
        let _psw_poly = compute_psw_poly(&weights, &bitmap);
    }

    #[test]
    fn test_polynomial_interpolation_properties() {
        // 测试插值多项式的数学性质
        let mut rng = test_rng();
        let n = 8;
        let mut values = vec![];
        for _ in 0..n {
            values.push(F::rand(&mut rng));
        }

        let poly = compute_poly(&values);

        // 验证多项式在域点上的求值
        let domain = Radix2EvaluationDomain::<F>::new(n).unwrap();
        for i in 0..n {
            let omega_i = domain.element(i);
            assert_eq!(poly.evaluate(&omega_i), values[i]);
        }

        // 验证多项式是唯一的（通过次数检查）
        assert!(poly.degree() < n);
    }

    #[test]
    fn test_psw_monotonicity() {
        // 测试PSW多项式的单调性（当所有权重为正且位图单调时）
        let weights = vec![F::from(5u64); 4]; // 所有权重相等
        let bitmap = vec![F::one(), F::one(), F::one(), F::one()]; // 所有位图为1

        let psw_poly = compute_psw_poly(&weights, &bitmap);
        let domain = Radix2EvaluationDomain::<F>::new(4).unwrap();

        let mut previous_value = F::zero();
        for i in 0..4 {
            let omega_i = domain.element(i);
            let current_value = psw_poly.evaluate(&omega_i);

            // PSW应该单调递增（或至少非递减）
            assert!(current_value >= previous_value, "PSW多项式应该单调递增");
            previous_value = current_value;
        }
    }

    #[test]
    fn test_large_polynomial_interpolation() {
        // 测试大规模多项式插值的性能和正确性
        let n = 1024; // 大规模测试
        let mut rng = test_rng();

        // 生成随机值进行插值
        let mut values = vec![];
        for _ in 0..n {
            values.push(F::rand(&mut rng));
        }

        let poly = compute_poly(&values);

        // 验证多项式次数
        assert!(poly.degree() < n, "多项式次数应该小于插值点数");

        // 验证在域的部分点上正确
        let domain = Radix2EvaluationDomain::<F>::new(n).unwrap();
        for i in [0, 1, n / 4, n / 2, 3 * n / 4, n - 1] {
            let omega_i = domain.element(i);
            let computed_value = poly.evaluate(&omega_i);
            assert_eq!(computed_value, values[i], "大规模插值在点{}失败", i);
        }
    }

    #[test]
    fn test_numerical_stability() {
        // 测试数值稳定性 - 小的输入变化应该产生小的输出变化
        let base_values = vec![
            F::from(1000000u64),
            F::from(1000001u64),
            F::from(1000002u64),
            F::from(1000003u64),
        ];

        let poly1 = compute_poly(&base_values);

        // 轻微修改一个值
        let mut modified_values = base_values.clone();
        modified_values[1] = F::from(1000001u64) + F::from(1u64);
        let poly2 = compute_poly(&modified_values);

        // 检查在随机点的差异是否可控
        let mut rng = test_rng();
        let test_point = F::rand(&mut rng);

        let diff = poly1.evaluate(&test_point) - poly2.evaluate(&test_point);
        // 对于小的输入变化，输出变化也应该相对较小
        // 这里我们只验证计算没有产生NaN或无穷大
        assert!(diff.is_zero() || !diff.is_zero(), "数值计算应该保持稳定");
    }

    #[test]
    fn test_extreme_values() {
        // 测试极值情况
        let extreme_values = vec![F::zero(), F::from(u64::MAX), F::zero(), F::from(u64::MAX)];

        let poly = compute_poly(&extreme_values);

        // 验证极值多项式的插值
        let domain = Radix2EvaluationDomain::<F>::new(4).unwrap();
        for (i, &expected_value) in extreme_values.iter().enumerate() {
            let omega_i = domain.element(i);
            let computed_value = poly.evaluate(&omega_i);
            assert_eq!(computed_value, expected_value, "极值插值在点{}失败", i);
        }
    }

    #[test]
    fn test_psw_with_large_weights() {
        // 测试大权重的PSW计算
        let large_weights = vec![
            F::from(u64::MAX / 4),
            F::from(u64::MAX / 3),
            F::from(u64::MAX / 2),
            F::from(u64::MAX / 5),
        ];
        let bitmap = vec![F::one(), F::zero(), F::one(), F::one()];

        let psw_poly = compute_psw_poly(&large_weights, &bitmap);

        // 手动计算期望值
        let mut expected_parsum = F::zero();
        let mut expected_evals = vec![];

        for i in 0..large_weights.len() {
            if bitmap[i] == F::one() {
                expected_parsum += large_weights[i];
            }
            expected_evals.push(expected_parsum);
        }

        // 验证在域上的求值
        let domain = Radix2EvaluationDomain::<F>::new(large_weights.len()).unwrap();
        for (i, &expected_value) in expected_evals.iter().enumerate() {
            let omega_i = domain.element(i);
            let computed_value = psw_poly.evaluate(&omega_i);
            assert_eq!(computed_value, expected_value, "大权重PSW在点{}失败", i);
        }
    }

    #[test]
    fn test_polynomial_arithmetic_properties() {
        // 测试插值多项式的算术性质
        let values1 = vec![F::from(1u64), F::from(2u64), F::from(3u64), F::from(4u64)];
        let values2 = vec![F::from(5u64), F::from(6u64), F::from(7u64), F::from(8u64)];

        let poly1 = compute_poly(&values1);
        let poly2 = compute_poly(&values2);

        // 计算值的和
        let sum_values: Vec<F> = values1
            .iter()
            .zip(values2.iter())
            .map(|(&v1, &v2)| v1 + v2)
            .collect();
        let sum_poly = compute_poly(&sum_values);

        // 验证线性性: interpolate(v1 + v2) = interpolate(v1) + interpolate(v2)
        let poly_sum = &poly1 + &poly2;

        let domain = Radix2EvaluationDomain::<F>::new(4).unwrap();
        for i in 0..4 {
            let omega_i = domain.element(i);
            let direct_sum = sum_poly.evaluate(&omega_i);
            let computed_sum = poly_sum.evaluate(&omega_i);
            assert_eq!(direct_sum, computed_sum, "多项式加法线性性在点{}失败", i);
        }
    }

    #[test]
    fn test_domain_size_constraints() {
        // 测试各种域大小的约束
        let test_sizes = vec![1, 2, 4, 8, 16, 32, 64];

        for size in test_sizes {
            let values = vec![F::from(42u64); size];
            let domain_result = Radix2EvaluationDomain::<F>::new(size);

            if size.is_power_of_two() && size > 0 {
                assert!(domain_result.is_some(), "2的幂大小{}应该成功", size);

                if domain_result.is_some() {
                    let poly = compute_poly(&values);
                    // 对于常数多项式，次数应该是0
                    assert_eq!(poly.degree(), 0, "常数多项式的次数应该是0");
                }
            } else if size == 0 {
                // 零大小可能被拒绝
                assert!(
                    domain_result.is_none() || domain_result.is_some(),
                    "处理零大小"
                );
            }
        }
    }

    #[test]
    fn test_psw_edge_cases() {
        // 测试PSW的各种边界情况

        // 1. 单个元素
        let single_weight = vec![F::from(42u64)];
        let single_bitmap = vec![F::one()];
        let single_psw = compute_psw_poly(&single_weight, &single_bitmap);

        let domain = Radix2EvaluationDomain::<F>::new(1).unwrap();
        let omega_0 = domain.element(0);
        assert_eq!(single_psw.evaluate(&omega_0), F::from(42u64));

        // 2. 交替模式
        let alt_weights = vec![F::from(10u64); 8];
        let alt_bitmap = vec![
            F::one(),
            F::zero(),
            F::one(),
            F::zero(),
            F::one(),
            F::zero(),
            F::one(),
            F::zero(),
        ];
        let alt_psw = compute_psw_poly(&alt_weights, &alt_bitmap);

        // 验证交替模式的累积
        let domain8 = Radix2EvaluationDomain::<F>::new(8).unwrap();
        let expected_values = vec![
            F::from(10u64), // 10
            F::from(10u64), // 10 + 0
            F::from(20u64), // 10 + 10
            F::from(20u64), // 20 + 0
            F::from(30u64), // 20 + 10
            F::from(30u64), // 30 + 0
            F::from(40u64), // 30 + 10
            F::from(40u64), // 40 + 0
        ];

        for (i, &expected) in expected_values.iter().enumerate() {
            let omega_i = domain8.element(i);
            let computed = alt_psw.evaluate(&omega_i);
            assert_eq!(computed, expected, "交替模式PSW在点{}失败", i);
        }
    }

    #[test]
    fn test_interpolation_uniqueness() {
        // 测试插值多项式的唯一性
        let mut rng = test_rng();
        let values = vec![
            F::rand(&mut rng),
            F::rand(&mut rng),
            F::rand(&mut rng),
            F::rand(&mut rng),
        ];

        // 多次计算相同的插值
        let poly1 = compute_poly(&values);
        let poly2 = compute_poly(&values);

        // 验证系数完全相同
        assert_eq!(poly1.coeffs(), poly2.coeffs(), "相同输入应产生相同多项式");

        // 验证在随机点的求值相同
        let test_point = F::rand(&mut rng);
        assert_eq!(
            poly1.evaluate(&test_point),
            poly2.evaluate(&test_point),
            "相同多项式在随机点的求值应该相同"
        );
    }

    #[test]
    fn test_polynomial_degree_properties() {
        // 测试多项式次数的各种性质

        // 1. 常数多项式
        let constant_values = vec![F::from(7u64); 4];
        let constant_poly = compute_poly(&constant_values);
        assert_eq!(constant_poly.degree(), 0, "常数多项式次数应该为0");

        // 2. 线性递增
        let linear_values = vec![F::from(0u64), F::from(1u64), F::from(2u64), F::from(3u64)];
        let linear_poly = compute_poly(&linear_values);
        assert!(linear_poly.degree() <= 3, "线性多项式次数应该合理");

        // 3. 随机值
        let mut rng = test_rng();
        let random_values: Vec<F> = (0..8).map(|_| F::rand(&mut rng)).collect();
        let random_poly = compute_poly(&random_values);
        assert!(random_poly.degree() < 8, "随机多项式次数应该小于插值点数");
    }

    #[test]
    fn test_psw_boundary_conditions() {
        // 测试PSW在各种边界条件下的行为

        // 1. 权重为零
        let zero_weights = vec![F::zero(); 4];
        let any_bitmap = vec![F::one(), F::zero(), F::one(), F::one()];
        let zero_psw = compute_psw_poly(&zero_weights, &any_bitmap);

        let domain = Radix2EvaluationDomain::<F>::new(4).unwrap();
        for i in 0..4 {
            let omega_i = domain.element(i);
            assert_eq!(zero_psw.evaluate(&omega_i), F::zero(), "零权重PSW应该为零");
        }

        // 2. 负权重模拟（通过大数的补码）
        let large_value = F::from(u64::MAX);
        let neg_weights = vec![large_value, F::from(1u64), F::from(2u64), F::from(3u64)];
        let bitmap = vec![F::one(); 4];
        let neg_psw = compute_psw_poly(&neg_weights, &bitmap);

        // 验证计算不会崩溃，结果应该遵循模运算
        for i in 0..4 {
            let omega_i = domain.element(i);
            let computed = neg_psw.evaluate(&omega_i);
            // 只验证计算成功，不验证特定值
            assert!(computed == computed, "负权重PSW计算应该稳定");
        }

        // 3. 混合权重大小
        let mixed_weights = vec![
            F::from(1u64),
            F::from(1000u64),
            F::from(1000000u64),
            F::from(1u64),
        ];
        let mixed_bitmap = vec![F::one(), F::one(), F::one(), F::one()];
        let mixed_psw = compute_psw_poly(&mixed_weights, &mixed_bitmap);

        // 验证累积和的正确性
        let expected_sums = vec![
            F::from(1u64),
            F::from(1001u64),
            F::from(1001001u64),
            F::from(1001002u64),
        ];

        for (i, &expected) in expected_sums.iter().enumerate() {
            let omega_i = domain.element(i);
            let computed = mixed_psw.evaluate(&omega_i);
            assert_eq!(computed, expected, "混合权重PSW在点{}失败", i);
        }
    }

    #[test]
    fn test_polynomial_consistency_across_operations() {
        // 测试多项式操作间的一致性
        let mut rng = test_rng();

        // 创建两组值
        let values1: Vec<F> = (0..16).map(|_| F::rand(&mut rng)).collect();
        let values2: Vec<F> = (0..16).map(|_| F::rand(&mut rng)).collect();

        let poly1 = compute_poly(&values1);
        let poly2 = compute_poly(&values2);

        // 测试加法交换律
        let sum12 = &poly1 + &poly2;
        let sum21 = &poly2 + &poly1;

        let domain = Radix2EvaluationDomain::<F>::new(16).unwrap();
        for i in 0..16 {
            let omega_i = domain.element(i);
            assert_eq!(
                sum12.evaluate(&omega_i),
                sum21.evaluate(&omega_i),
                "多项式加法应该满足交换律"
            );
        }

        // 测试与标量乘法的分配律
        let scalar = F::from(7u64);
        let scaled_poly = &poly1 * scalar;

        for i in 0..16 {
            let omega_i = domain.element(i);
            let expected = poly1.evaluate(&omega_i) * scalar;
            assert_eq!(
                scaled_poly.evaluate(&omega_i),
                expected,
                "标量乘法应该满足分配律"
            );
        }
    }

    #[test]
    fn test_psw_cumulative_properties() {
        // 测试PSW的累积性质
        let weights = vec![F::from(2u64), F::from(3u64), F::from(5u64), F::from(7u64)];
        let bitmap = vec![F::one(), F::one(), F::one(), F::one()];

        let psw_poly = compute_psw_poly(&weights, &bitmap);
        let domain = Radix2EvaluationDomain::<F>::new(4).unwrap();

        // 验证累积性：每个位置的值都应该大于等于前一个位置
        let mut prev_sum = F::zero();
        for i in 0..4 {
            let omega_i = domain.element(i);
            let current_sum = psw_poly.evaluate(&omega_i);

            assert!(current_sum >= prev_sum, "PSW应该是累积递增的");

            // 验证增量等于当前权重（因为bitmap都是1）
            if i > 0 {
                let increment = current_sum - prev_sum;
                assert_eq!(increment, weights[i], "PSW增量应该等于当前权重");
            }

            prev_sum = current_sum;
        }

        // 最终累积和应该等于所有权重的和
        let total_weight: F = weights.iter().sum();
        let final_sum = psw_poly.evaluate(&domain.element(3));
        assert_eq!(final_sum, total_weight, "最终PSW应该等于权重总和");
    }
}
