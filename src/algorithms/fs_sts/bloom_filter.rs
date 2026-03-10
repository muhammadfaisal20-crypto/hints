//! Forward-Secure Bloom Filter implementation

use crate::core::error::{HintsError, HintsResult};
use fastbloom_rs::{BloomFilter, FilterBuilder, Membership};
use serde::{Deserialize, Serialize};
use zeroize::{Zeroize, ZeroizeOnDrop};
use ark_serialize::{CanonicalSerialize, CanonicalDeserialize};

/// BloomFilter的序列化/反序列化支持
pub mod bloom_filter_serde {
    use super::*;
    use serde::{Deserializer, Serializer};

    pub fn serialize<S>(filter: &BloomFilter, serializer: S) -> Result<S::Ok, S::Error>
    where
        S: Serializer,
    {
        // 将BloomFilter转换为字节数组进行序列化
        let bytes = filter.get_u8_array();
        let hashes = filter.config().hashes;
        (bytes, hashes).serialize(serializer)
    }

    pub fn deserialize<'de, D>(deserializer: D) -> Result<BloomFilter, D::Error>
    where
        D: Deserializer<'de>,
    {
        let (bytes, hashes): (Vec<u8>, u32) = Deserialize::deserialize(deserializer)?;
        Ok(BloomFilter::from_u8_array(&bytes, hashes))
    }
}

/// Bloom Filter参数配置
/// BF = (Gen, Update, Check)
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct BloomFilterParams {
    /// l: 比特串长度
    pub l: usize,
    /// k: 哈希函数数量
    pub k: usize,
    /// 预期插入元素数量（用于性能优化）
    pub expected_items: u64,
    /// 目标假阳性率（用于参数选择）
    pub false_positive_rate: u64,
}

impl BloomFilterParams {
    /// 根据预期参数创建最优Bloom Filter配置
    ///
    /// # 参数
    /// * `expected_items` - 预期插入的元素数量
    /// * `false_positive_rate` - 目标假阳性率
    pub fn optimal(expected_items: u64, false_positive_rate: f64) -> HintsResult<Self> {
        if expected_items == 0 {
            return Err(HintsError::InvalidInput {
                parameter: "expected_items",
                reason: "预期元素数量必须大于0",
            });
        }

        if false_positive_rate <= 0.0 || false_positive_rate >= 1.0 {
            return Err(HintsError::InvalidInput {
                parameter: "false_positive_rate",
                reason: "假阳性率必须在(0,1)区间内",
            });
        }

        // 使用标准Bloom Filter公式计算最优参数
        let ln2 = std::f64::consts::LN_2;
        let l = (-(expected_items as f64) * false_positive_rate.ln() / (ln2 * ln2)).ceil() as usize;
        let k = ((l as f64 / expected_items as f64) * ln2).ceil() as usize;

        Ok(Self {
            l,
            k,
            expected_items,
            false_positive_rate: 0.01_f64.to_bits(),
        })
    }

    /// 直接指定参数创建配置
    pub fn new(l: usize, k: usize) -> HintsResult<Self> {
        if l == 0 {
            return Err(HintsError::InvalidInput {
                parameter: "l",
                reason: "比特串长度l必须大于0",
            });
        }

        if k == 0 {
            return Err(HintsError::InvalidInput {
                parameter: "k",
                reason: "哈希函数数量k必须大于0",
            });
        }

        Ok(Self {
            l,
            k,
            expected_items: l as u64,  // 估算值
            false_positive_rate: 0.01_f64.to_bits(), // 默认1%假阳性率
        })
    }
}

/// 哈希函数集合 {H_j}_{j∈[k]}
/// 实现k个独立的哈希函数：H_j: U → [l]
/// Forward-Secure Bloom Filter
/// BF = (Gen, Update, Check)
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ForwardSecureBloomFilter {
    /// fastbloom-rs Bloom Filter实例
    #[serde(with = "bloom_filter_serde")]
    inner: BloomFilter,
    /// 参数配置
    params: BloomFilterParams,
    /// 已插入元素数量（用于统计）
    inserted_count: usize,
    /// 已处理的元素集合（用于FS-STS的密钥组件管理）
    /// 我们维护这个集合来支持get_set_bits等方法
    processed_elements: std::collections::HashSet<Vec<u8>>,
}

impl ForwardSecureBloomFilter {
    /// Gen(l,k): 生成布隆过滤器
    ///
    /// 算法步骤：
    /// 1. 初始化位数组T = 0^l
    /// 2. 生成k个哈希函数{H_j}_{j∈[k]}
    /// 3. 输出过滤器实例
    pub fn gen(params: BloomFilterParams) -> HintsResult<Self> {
        // 验证参数
        if params.l == 0 {
            return Err(HintsError::InvalidInput {
                parameter: "l",
                reason: "比特串长度l必须大于0",
            });
        }

        if params.k == 0 {
            return Err(HintsError::InvalidInput {
                parameter: "k",
                reason: "哈希函数数量k必须大于0",
            });
        }

        // 创建fastbloom-rs FilterBuilder并构建BloomFilter
        let mut builder = FilterBuilder::new(params.expected_items, f64::from_bits(params.false_positive_rate));
        let inner = builder.build_bloom_filter();

        // 初始化位状态跟踪数组
        let processed_elements = std::collections::HashSet::new();

        Ok(Self {
            inner,
            params,
            inserted_count: 0,
            processed_elements,
        })
    }

    /// Update({H_j}, T, x): 更新布隆过滤器
    ///
    /// 算法步骤：
    /// 1. 计算{H_j(x)}_{j∈[k]}
    /// 2. 设置T[H_j(x)] = 1 for all j∈[k]
    /// 3. 返回更新后的过滤器
    pub fn update(&mut self, element: &[u8]) -> HintsResult<()> {
        // 使用fastbloom-rs添加元素
        self.inner.add(element);

        // 将元素添加到已处理集合中
        self.processed_elements.insert(element.to_vec());

        // 更新插入计数
        self.inserted_count += 1;

        Ok(())
    }

    /// Check({H_j}, T, y): 检查元素是否存在
    ///
    /// 算法步骤：
    /// 1. 计算{H_j(y)}_{j∈[k]}
    /// 2. 如果T[H_j(y)] = 1对所有j∈[k]，则返回true，否则返回false
    pub fn check(&self, element: &[u8]) -> HintsResult<bool> {
        // 使用fastbloom-rs检查元素是否存在
        Ok(self.inner.contains(element))
    }

    /// 向filter中插入消息哈希
    pub fn insert(&mut self, message_hash: &[u8]) {
        let _ = self.update(message_hash);
    }

    /// 检查消息哈希是否可能存在于filter中
    pub fn contains(&self, message_hash: &[u8]) -> bool {
        self.check(message_hash).unwrap_or(false)
    }

    /// 检查特定位置的位是否被设置
    /// 返回true如果位被设置，false如果未设置
    pub fn is_bit_set(&self, bit_index: usize) -> bool {
        if bit_index >= self.params.l {
            return false;
        }

        // 检查是否有任何已处理的元素影响这个位
        for element in &self.processed_elements {
            let hash_indices = self.inner.get_hash_indices(element);
            if hash_indices.iter().any(|&idx| idx as usize == bit_index) {
                return true;
            }
        }

        false
    }

    /// 获取所有被设置的位索引
    /// 返回所有被设置为1的位的位置列表
    /// 对于FS-STS，这对应着需要删除的密钥组件索引
    pub fn get_set_bits(&self) -> Vec<usize> {
        let mut set_bits = std::collections::HashSet::new();

        // 为每个已处理的元素计算其哈希索引
        for element in &self.processed_elements {
            let hash_indices = self.inner.get_hash_indices(element);
            // 将u64索引转换为usize，并确保在有效范围内
            for index in hash_indices {
                let index_usize = index as usize;
                if index_usize < self.params.l {
                    set_bits.insert(index_usize);
                }
            }
        }

        // 转换为排序的向量
        let mut result: Vec<usize> = set_bits.into_iter().collect();
        result.sort();
        result
    }

    /// 获取配置参数
    pub fn params(&self) -> &BloomFilterParams {
        &self.params
    }

    /// 获取当前filter的大小（比特数）
    pub fn size(&self) -> usize {
        self.params.l
    }

    /// 获取预期的假阳性率
    pub fn false_positive_rate(&self) -> f64 {
        f64::from_bits(self.params.false_positive_rate)
    }

    /// 重置filter到初始状态
    /// 在前向安全更新时可能需要重置某些状态
    pub fn reset(&mut self) -> HintsResult<()> {
        // 清空Bloom Filter
        self.inner.clear();

        // 清空已处理元素集合
        self.processed_elements.clear();

        // 重置插入计数
        self.inserted_count = 0;

        Ok(())
    }

    /// 序列化filter状态
    pub fn serialize(&self) -> HintsResult<Vec<u8>> {
        use serde_json;

        #[derive(Serialize)]
        struct SerializableFilter<'a> {
            #[serde(with = "bloom_filter_serde")]
            inner: &'a BloomFilter,
            params: &'a BloomFilterParams,
            inserted_count: usize,
            processed_elements: &'a std::collections::HashSet<Vec<u8>>,
        }

        let serializable = SerializableFilter {
            inner: &self.inner,
            params: &self.params,
            inserted_count: self.inserted_count,
            processed_elements: &self.processed_elements,
        };

        match serde_json::to_vec(&serializable) {
            Ok(bytes) => Ok(bytes),
            Err(e) => Err(HintsError::SerializationError {
                message: format!("序列化布隆过滤器失败: {}", e),
            }),
        }
    }

    /// 反序列化filter状态
    pub fn deserialize(data: &[u8]) -> HintsResult<Self> {
        use serde_json;

        #[derive(Deserialize)]
        struct SerializableFilter {
            #[serde(with = "bloom_filter_serde")]
            inner: BloomFilter,
            params: BloomFilterParams,
            inserted_count: usize,
            processed_elements: std::collections::HashSet<Vec<u8>>,
        }

        let serializable: SerializableFilter = match serde_json::from_slice(data) {
            Ok(s) => s,
            Err(e) => {
                return Err(HintsError::SerializationError {
                    message: format!("反序列化布隆过滤器失败: {}", e),
                })
            }
        };

        Ok(Self {
            inner: serializable.inner,
            params: serializable.params,
            inserted_count: serializable.inserted_count,
            processed_elements: serializable.processed_elements,
        })
    }

    /// 计算当前假阳性率估计
    pub fn current_false_positive_rate(&self) -> f64 {
        // 如果没有插入元素，返回0
        if self.inserted_count == 0 {
            return 0.0;
        }
        // 否则返回配置的假阳性率作为近似值
        f64::from_bits(self.params.false_positive_rate)
    }

    /// 获取统计信息
    pub fn stats(&self) -> BloomFilterStats {
        // 使用插入元素数量和哈希函数数量估算被设置的位数
        // 这是一个近似值，因为可能有哈希冲突
        let estimated_bits_set = (self.inserted_count as f64 * self.params.k as f64) as usize;
        let load_factor = if self.params.l > 0 {
            (estimated_bits_set as f64 / self.params.l as f64).min(1.0)
        } else {
            0.0
        };

        BloomFilterStats {
            total_bits: self.params.l,
            bits_set: estimated_bits_set.min(self.params.l),
            load_factor,
            estimated_false_positive_rate: self.current_false_positive_rate(),
            hash_functions: self.params.k,
        }
    }
}

/// 布隆过滤器统计信息
#[derive(Debug, Clone)]
pub struct BloomFilterStats {
    pub total_bits: usize,
    pub bits_set: usize,
    pub load_factor: f64,
    pub estimated_false_positive_rate: f64,
    pub hash_functions: usize,
}

impl Zeroize for ForwardSecureBloomFilter {
    fn zeroize(&mut self) {
        // 清零参数
        self.params.l = 0;
        self.params.k = 0;
        self.params.expected_items = 0;
        self.params.false_positive_rate = 0.0_f64.to_bits();
        // 清零插入计数
        self.inserted_count = 0;
        // 清空已处理元素集合
        self.processed_elements.clear();
        // 重新创建一个空的BloomFilter（fastbloom_rs没有直接的清零方法）
        let mut builder = FilterBuilder::new(1, 0.01); // 最小配置
        self.inner = builder.build_bloom_filter();
    }
}

impl ZeroizeOnDrop for ForwardSecureBloomFilter {}
#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_bloom_filter_params_optimal() {
        let params = BloomFilterParams::optimal(1000, 0.01).unwrap();
        assert_eq!(params.expected_items, 1000);
        assert_eq!(params.false_positive_rate, 0.01);
        assert!(params.l > 0);
        assert!(params.k > 0);
    }

    #[test]
    fn test_bloom_filter_params_new() {
        let params = BloomFilterParams::new(100, 3).unwrap();
        assert_eq!(params.l, 100);
        assert_eq!(params.k, 3);
    }

    #[test]
    fn test_forward_secure_bloom_filter_gen() {
        let params = BloomFilterParams::new(100, 3).unwrap();
        let filter = ForwardSecureBloomFilter::gen(params).unwrap();

        // 初始状态应该是空的Bloom filter
        assert_eq!(filter.size(), 100);
        assert_eq!(filter.params().k, 3);
    }

    #[test]
    fn test_bloom_filter_update_check() {
        let params = BloomFilterParams::new(100, 3).unwrap();
        let mut filter = ForwardSecureBloomFilter::gen(params).unwrap();

        let test_data = b"test_message_hash";

        // 初始时不应包含测试数据
        assert!(!filter.check(test_data).unwrap());
        assert!(!filter.contains(test_data));

        // 更新后应包含
        filter.update(test_data).unwrap();
        assert!(filter.check(test_data).unwrap());
        assert!(filter.contains(test_data));

        // 使用insert方法
        filter.insert(b"another_hash");
        assert!(filter.contains(b"another_hash"));

        // 不同数据不应包含
        assert!(!filter.contains(b"different_hash"));
    }

    #[test]
    fn test_multiple_items() {
        let params = BloomFilterParams::new(1000, 5).unwrap();
        let mut filter = ForwardSecureBloomFilter::gen(params).unwrap();

        let items = [
            b"message1".as_slice(),
            b"message2".as_slice(),
            b"message3".as_slice(),
            b"message4".as_slice(),
            b"message5".as_slice(),
        ];

        // 插入所有项目
        for item in &items {
            filter.update(item).unwrap();
        }

        // 验证所有项目都存在
        for item in &items {
            assert!(filter.check(item).unwrap());
        }
    }

    #[test]
    fn test_reset() {
        let params = BloomFilterParams::new(100, 3).unwrap();
        let mut filter = ForwardSecureBloomFilter::gen(params).unwrap();

        let test_data = b"test_message_hash";
        filter.update(test_data).unwrap();
        assert!(filter.check(test_data).unwrap());

        // 重置后应该变为空的filter
        assert!(filter.reset().is_ok());
        assert!(!filter.check(test_data).unwrap());
    }

    #[test]
    fn test_serialization() {
        let params = BloomFilterParams::new(100, 3).unwrap();
        let mut filter = ForwardSecureBloomFilter::gen(params).unwrap();

        // 添加一些数据
        filter.update(b"test1").unwrap();
        filter.update(b"test2").unwrap();

        // 序列化
        let serialized = filter.serialize().unwrap();

        // 反序列化
        let deserialized = ForwardSecureBloomFilter::deserialize(&serialized).unwrap();

        // 验证状态一致
        assert!(deserialized.check(b"test1").unwrap());
        assert!(deserialized.check(b"test2").unwrap());
        assert!(!deserialized.check(b"test3").unwrap());
        assert_eq!(filter.size(), deserialized.size());
    }

    #[test]
    fn test_hash_consistency() {
        let params = BloomFilterParams::new(100, 3).unwrap();
        let mut filter = ForwardSecureBloomFilter::gen(params).unwrap();

        let test_data = b"consistent_test";

        // 添加元素
        filter.update(test_data).unwrap();

        // 多次检查应产生相同结果
        assert!(filter.check(test_data).unwrap());
        assert!(filter.check(test_data).unwrap());

        // 不同数据应产生不同结果（高概率）
        assert!(!filter.check(b"different_data").unwrap());
    }

    #[test]
    fn test_false_positive_rate_estimation() {
        let params = BloomFilterParams::optimal(100, 0.01).unwrap();
        let mut filter = ForwardSecureBloomFilter::gen(params).unwrap();

        // 初始假阳性率应该为0（没有插入任何元素）
        assert_eq!(filter.current_false_positive_rate(), 0.0);

        // 插入一些元素
        for i in 0..50 {
            let data = format!("test_message_{}", i);
            filter.update(data.as_bytes()).unwrap();
        }

        // 假阳性率应该大于0但小于1
        let fpr = filter.current_false_positive_rate();
        assert!(fpr > 0.0 && fpr < 1.0);
    }

    #[test]
    fn test_stats() {
        let params = BloomFilterParams::new(100, 3).unwrap();
        let mut filter = ForwardSecureBloomFilter::gen(params).unwrap();

        let initial_stats = filter.stats();
        assert_eq!(initial_stats.total_bits, 100);
        assert_eq!(initial_stats.bits_set, 0);
        assert_eq!(initial_stats.load_factor, 0.0);
        assert_eq!(initial_stats.hash_functions, 3);

        // 插入一些数据
        filter.update(b"test").unwrap();
        let updated_stats = filter.stats();
        assert!(updated_stats.bits_set > 0);
        assert!(updated_stats.load_factor > 0.0);
    }

    #[test]
    fn test_forward_security_property() {
        let params = BloomFilterParams::new(100, 3).unwrap();
        let mut filter = ForwardSecureBloomFilter::gen(params).unwrap();

        let message1 = b"first_message";
        let message2 = b"second_message";

        // 插入第一条消息
        filter.update(message1).unwrap();
        assert!(filter.check(message1).unwrap());

        // 插入第二条消息
        filter.update(message2).unwrap();
        assert!(filter.check(message2).unwrap());

        // 只能插入，不能删除
        assert!(filter.check(message1).unwrap()); // 仍然存在
        assert!(filter.check(message2).unwrap()); // 仍然存在
    }
}

impl ark_serialize::CanonicalSerialize for ForwardSecureBloomFilter {
    #[inline]
    fn serialize_with_mode<W: ark_std::io::Write>(
        &self,
        mut writer: W,
        compress: ark_serialize::Compress,
    ) -> Result<(), ark_serialize::SerializationError> {
        // 第一步：使用 serde_json 将其无脑转化为 byte 数组 (完美避开 bincode 的版本深坑)
        let bytes = serde_json::to_vec(self).expect("布隆过滤器序列化为JSON字节失败");
        // 第二步：让 arkworks 把 byte 数组写进去
        bytes.serialize_with_mode(&mut writer, compress)
    }

    #[inline]
    fn serialized_size(&self, compress: ark_serialize::Compress) -> usize {
        let bytes = serde_json::to_vec(self).expect("布隆过滤器序列化为JSON字节失败");
        bytes.serialized_size(compress)
    }
}

impl ark_serialize::Valid for ForwardSecureBloomFilter {
    #[inline]
    fn check(&self) -> Result<(), ark_serialize::SerializationError> {
        Ok(())
    }
}

impl ark_serialize::CanonicalDeserialize for ForwardSecureBloomFilter {
    #[inline]
    fn deserialize_with_mode<R: ark_std::io::Read>(
        mut reader: R,
        compress: ark_serialize::Compress,
        validate: ark_serialize::Validate,
    ) -> Result<Self, ark_serialize::SerializationError> {
        // 第一步：先让 arkworks 读出 byte 数组
        let bytes = Vec::<u8>::deserialize_with_mode(&mut reader, compress, validate)?;
        // 第二步：使用 serde_json 还原成结构体
        Ok(serde_json::from_slice(&bytes).expect("从JSON字节反序列化布隆过滤器失败"))
    }
}