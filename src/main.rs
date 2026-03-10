use std::env;
use std::fs::{self, File};
use ark_serialize::{CanonicalSerialize, CanonicalDeserialize};

use hints::algorithms::fs_sts::keygen::FsStsKeyGenerator;
use hints::algorithms::fs_sts::preprocess::FsStsPreprocessor; // 👈 引入预处理器以生成 vk
use hints::algorithms::fs_sts::sign::FsStsSigner;
use hints::algorithms::fs_sts::verify::FsStsVerifier; 
use hints::algorithms::fs_sts::fs_types::{
    FsStsPublicKey, FsStsPrivateKey, FsStsPartialSignature, FsStsPublicParams,
    FsStsVerificationKey, FsStsAggregatedSignature, FsStsAggregationKey
};
use hints::core::types::F;

fn save_to_file<T: CanonicalSerialize>(path: &str, item: &T) {
    let mut file = File::create(path).unwrap_or_else(|_| panic!("Failed to create {}", path));
    item.serialize_compressed(&mut file).expect("Serialization failed");
}

fn load_from_file<T: CanonicalDeserialize>(path: &str) -> T {
    let mut file = File::open(path).unwrap_or_else(|_| panic!("Failed to open {}", path));
    T::deserialize_compressed(&mut file).expect("Deserialization failed")
}

fn main() {
    let args: Vec<String> = env::args().collect();
    if args.len() < 2 { 
        println!("{{\"error\": \"请提供指令！\"}}");
        return; 
    }
    let command = &args[1];

    fs::create_dir_all("data").unwrap();

    match command.as_str() {
        // ================= 1. Setup (生成并持久化所有参数) =================
        "setup" => {
            // 兼容前端不传人数的情况，默认委员会大小为 5
            let committee_size: usize = if args.len() > 2 { args[2].parse().unwrap_or(5) } else { 5 };
            
            // 创世阶段：生成统一的公共参数
            let keygen = FsStsKeyGenerator::new(50, 1000, 0.01).unwrap();
            save_to_file("data/params.bin", &keygen.public_params); 
            
            // 生成节点公私钥
            let (private_keys, public_keys) = keygen.generate_committee_keys(committee_size).unwrap();

            // 🌟 核心修复：生成 Hints 并进行 Preprocess 预处理，以生成聚合验证必备的 vk.bin！
            let hints = keygen.generate_committee_hints(&private_keys, committee_size).unwrap();
            let preprocessor = FsStsPreprocessor::new(keygen.public_params.clone());
            let (ak, vk) = preprocessor.preprocess(&hints, &public_keys, committee_size).unwrap();
            
            // 存盘：把 vk 和 ak 保存下来供聚合与验证使用
            save_to_file("data/vk.bin", &vk);
            save_to_file("data/ak.bin", &ak);

            // 存盘：每个节点的公私钥
            for i in 0..committee_size {
                save_to_file(&format!("data/sk_{}.bin", i), &private_keys[i]);
                save_to_file(&format!("data/pk_{}.bin", i), &public_keys[i]);
            }

            // 🌟 核心修复：输出前端期待的新版 JSON 结构
            print!("{{\"status\": \"success\", \"keys\": {{\"committee_size\": {}, \"nodes\": [", committee_size);
            for i in 0..committee_size {
                let mut pk_bytes = Vec::new();
                public_keys[i].serialize_compressed(&mut pk_bytes).unwrap();
                let real_pk_hex = hex::encode(pk_bytes);
                let len = real_pk_hex.len();
                let display_hex = if len > 16 { &real_pk_hex[len - 16 .. len] } else { &real_pk_hex };

                print!("{{\"party_id\": {}, \"pk_hex\": \"{}\", \"sk_epoch\": 1}}", i, display_hex);
                if i < committee_size - 1 { print!(", "); }
            }
            println!("]}}}}");
        },

        // ================= 2. Sign (签发并触发前向安全更新) =================
        "sign" => {
            if args.len() < 3 { return; }
            let party_id: usize = args[2].parse().unwrap();
            
            let message = fs::read("data/message.txt").expect("无法读取 message.txt");

            let params: FsStsPublicParams = load_from_file("data/params.bin");
            let mut my_sk: FsStsPrivateKey = load_from_file(&format!("data/sk_{}.bin", party_id));
            let signer = FsStsSigner::new(params, 5); 

            match signer.partial_sign(&mut my_sk, &message) {
                Ok(signature) => {
                    save_to_file(&format!("data/sk_{}.bin", party_id), &my_sk);
                    save_to_file(&format!("data/sig_{}.bin", party_id), &signature);
                    
                    let mut sig_bytes = Vec::new();
                    signature.serialize_compressed(&mut sig_bytes).unwrap();
                    let hex_str = hex::encode(sig_bytes);
                    
                    println!("{{\"status\": \"success\", \"party_id\": {}, \"full_hex\": \"{}\", \"key_index\": {}}}", 
                             party_id, hex_str, signature.key_index);
                },
                Err(e) => println!("{{\"error\": \"签名底层异常: {:?}\"}}", e),
            }
        },

        // ================= 3. Aggregate =================
        "aggregate" => {
            let params: FsStsPublicParams = load_from_file("data/params.bin");
            let signer = FsStsSigner::new(params, 5); 

            let mut signatures = Vec::new();
            let mut weights = Vec::new();
            let mut participants = 0;

            for i in 0..50 {
                let path = format!("data/sig_{}.bin", i);
                if fs::metadata(&path).is_ok() {
                    let sig: FsStsPartialSignature = load_from_file(&path);
                    signatures.push(sig);
                    weights.push(F::from(1u64)); 
                    participants += 1;
                }
            }

            if participants < 3 {
                println!("{{\"error\": \"签名数量不足 {} 个\"}}", participants);
                return;
            }

            match signer.aggregate_signatures(&signatures, &weights) {
                Ok(agg_sig) => {
                    save_to_file("data/agg_sig.bin", &agg_sig);
                    
                    let mut agg_bytes = Vec::new();
                    agg_sig.serialize_compressed(&mut agg_bytes).unwrap();
                    let hex_str = hex::encode(agg_bytes);

                    println!("{{\"status\": \"success\", \"participants\": {}, \"full_agg_hex\": \"{}\"}}", 
                        participants, hex_str);
                },
                Err(e) => println!("{{\"error\": \"聚合失败: {:?}\"}}", e),
            }
        },

        // ================= 4. Verify Partial =================
        "verify" => {
            if args.len() < 3 { return; }
            let party_id: usize = args[2].parse().unwrap();
            
            let message = fs::read("data/message.txt").expect("无法读取 message.txt");
            let params: FsStsPublicParams = load_from_file("data/params.bin");
            
            if !fs::metadata(&format!("data/pk_{}.bin", party_id)).is_ok() || 
               !fs::metadata(&format!("data/sig_{}.bin", party_id)).is_ok() {
                println!("{{\"is_valid\": false, \"error\": \"未找到公钥或签名文件\"}}");
                return;
            }

            let pk: FsStsPublicKey = load_from_file(&format!("data/pk_{}.bin", party_id));
            let signature: FsStsPartialSignature = load_from_file(&format!("data/sig_{}.bin", party_id));

            let signer = FsStsSigner::new(params, 5);
            let is_valid = signer.verify_partial_signature(&signature, &message, &pk.global_public_key);
            println!("{{\"is_valid\": {}}}", if is_valid { "true" } else { "false" });
        },

        // ================= 5. Verify Aggregate =================
        "verify_agg" => {
            let message = fs::read("data/message.txt").expect("无法读取 message.txt");
            
            if !fs::metadata("data/params.bin").is_ok() || !fs::metadata("data/agg_sig.bin").is_ok() || !fs::metadata("data/vk.bin").is_ok() {
                println!("{{\"is_valid\": false, \"error\": \"缺少必要的文件 (请确保执行了初始化和聚合)\"}}");
                return;
            }

            let params: FsStsPublicParams = load_from_file("data/params.bin");
            let vk: FsStsVerificationKey = load_from_file("data/vk.bin");
            let agg_sig: FsStsAggregatedSignature = load_from_file("data/agg_sig.bin");
            
            let verifier = FsStsVerifier::new(params);
            let is_valid = verifier.verify_aggregated_signature(&agg_sig, &message, 5, &vk);
            
            println!("{{\"is_valid\": {}}}", if is_valid { "true" } else { "false" });
        },
        _ => println!("{{\"error\": \"未知指令！\"}}")
    }
}