//! 错误处理模块

use core::fmt;
use std::error::Error as StdError;

/// hinTS方案的统一错误类型
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum HintsError {
    /// 委员会大小错误 - 必须是2的幂且大于0
    InvalidCommitteeSize {
        /// 提供的委员会大小
        provided: usize,
        /// 错误详情
        message: &'static str,
    },

    /// 向量长度不匹配错误
    VectorLengthMismatch {
        /// 期望的长度
        expected: usize,
        /// 实际获得的长度
        actual: usize,
        /// 上下文信息
        context: &'static str,
    },

    /// 多项式度数错误
    InvalidPolynomialDegree {
        /// 提供的度数
        degree: usize,
        /// 最大允许度数
        max_degree: usize,
    },

    /// KZG承诺方案错误
    KzgError {
        /// 错误消息
        message: String,
    },

    /// 数学运算错误（如除零、超出域范围等）
    MathematicalError {
        /// 错误描述
        description: &'static str,
    },

    /// 密码学验证失败
    VerificationFailed {
        /// 验证步骤
        step: &'static str,
        /// 失败原因
        reason: String,
    },

    /// 输入验证错误
    InvalidInput {
        /// 参数名称
        parameter: &'static str,
        /// 错误原因
        reason: &'static str,
    },

    /// 配置错误
    ConfigurationError {
        /// 配置项
        setting: &'static str,
        /// 错误描述
        description: &'static str,
    },

    /// 并行计算错误
    ParallelComputationError {
        /// 错误描述
        description: String,
    },

    /// 序列化/反序列化错误
    SerializationError {
        /// 错误消息
        message: String,
    },
}

impl fmt::Display for HintsError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            HintsError::InvalidCommitteeSize { provided, message } => {
                write!(
                    f,
                    "Invalid committee size {}: {} (must be a power of 2 and > 0)",
                    provided, message
                )
            }
            HintsError::VectorLengthMismatch {
                expected,
                actual,
                context,
            } => {
                write!(
                    f,
                    "Vector length mismatch in {}: expected {}, got {}",
                    context, expected, actual
                )
            }
            HintsError::InvalidPolynomialDegree { degree, max_degree } => {
                write!(
                    f,
                    "Polynomial degree {} exceeds maximum allowed degree {}",
                    degree, max_degree
                )
            }
            HintsError::KzgError { message } => {
                write!(f, "KZG commitment scheme error: {}", message)
            }
            HintsError::MathematicalError { description } => {
                write!(f, "Mathematical operation error: {}", description)
            }
            HintsError::VerificationFailed { step, reason } => {
                write!(f, "Verification failed at step '{}': {}", step, reason)
            }
            HintsError::InvalidInput { parameter, reason } => {
                write!(f, "Invalid input for parameter '{}': {}", parameter, reason)
            }
            HintsError::ConfigurationError {
                setting,
                description,
            } => {
                write!(f, "Configuration error for '{}': {}", setting, description)
            }
            HintsError::ParallelComputationError { description } => {
                write!(f, "Parallel computation error: {}", description)
            }
            HintsError::SerializationError { message } => {
                write!(f, "Serialization error: {}", message)
            }
        }
    }
}

impl StdError for HintsError {
    fn source(&self) -> Option<&(dyn StdError + 'static)> {
        // 大多数错误是叶子错误，没有底层原因
        None
    }
}

/// 用于hinTS操作的Result类型别名
pub type HintsResult<T> = Result<T, HintsError>;

/// 输入验证工具函数
impl HintsError {
    /// 验证委员会大小是否为2的幂
    pub fn validate_committee_size(n: usize) -> HintsResult<()> {
        if n == 0 {
            return Err(HintsError::InvalidCommitteeSize {
                provided: n,
                message: "Committee size cannot be zero",
            });
        }
        if !n.is_power_of_two() {
            return Err(HintsError::InvalidCommitteeSize {
                provided: n,
                message: "Committee size must be a power of two",
            });
        }
        Ok(())
    }

    /// 验证向量长度是否匹配
    pub fn validate_vector_lengths<T>(
        expected: usize,
        actual: usize,
        context: &'static str,
    ) -> HintsResult<()> {
        if expected != actual {
            return Err(HintsError::VectorLengthMismatch {
                expected,
                actual,
                context,
            });
        }
        Ok(())
    }

    /// 验证多项式度数是否合法
    pub fn validate_polynomial_degree(degree: usize, max_degree: usize) -> HintsResult<()> {
        if degree > max_degree {
            return Err(HintsError::InvalidPolynomialDegree { degree, max_degree });
        }
        Ok(())
    }

    /// 创建数学错误
    pub fn mathematical_error(description: &'static str) -> Self {
        HintsError::MathematicalError { description }
    }

    /// 创建验证失败错误
    pub fn verification_failed(step: &'static str, reason: String) -> Self {
        HintsError::VerificationFailed { step, reason }
    }

    /// 创建KZG错误
    pub fn kzg_error(message: String) -> Self {
        HintsError::KzgError { message }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_committee_size_validation() {
        // 有效的委员会大小
        assert!(HintsError::validate_committee_size(1).is_ok());
        assert!(HintsError::validate_committee_size(2).is_ok());
        assert!(HintsError::validate_committee_size(4).is_ok());
        assert!(HintsError::validate_committee_size(8).is_ok());

        // 无效的委员会大小
        assert!(HintsError::validate_committee_size(0).is_err());
        assert!(HintsError::validate_committee_size(3).is_err());
        assert!(HintsError::validate_committee_size(5).is_err());
        assert!(HintsError::validate_committee_size(6).is_err());
    }

    #[test]
    fn test_vector_length_validation() {
        // 匹配的长度
        assert!(HintsError::validate_vector_lengths::<i32>(5, 5, "test").is_ok());

        // 不匹配的长度
        assert!(HintsError::validate_vector_lengths::<i32>(5, 3, "test").is_err());
    }

    #[test]
    fn test_polynomial_degree_validation() {
        // 有效度数
        assert!(HintsError::validate_polynomial_degree(5, 10).is_ok());
        assert!(HintsError::validate_polynomial_degree(10, 10).is_ok());

        // 无效度数
        assert!(HintsError::validate_polynomial_degree(11, 10).is_err());
    }

    #[test]
    fn test_error_display() {
        let error = HintsError::InvalidCommitteeSize {
            provided: 3,
            message: "not a power of two",
        };
        let display = format!("{}", error);
        assert!(display.contains("Invalid committee size 3"));
        assert!(display.contains("power of 2"));
    }

    #[test]
    fn test_error_debug() {
        let error = HintsError::VectorLengthMismatch {
            expected: 5,
            actual: 3,
            context: "weights validation",
        };
        // println!("{:?}", error);
        // 确保Debug实现有效
    }
}
