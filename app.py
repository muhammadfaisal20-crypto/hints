import streamlit as st
import subprocess
import json
import os

# ================= 配置区 =================
RUST_CLI_PATH = "target/release/hints.exe" # Windows使用 .exe，Linux/Mac请改为 "./target/release/hints"

st.set_page_config(page_title="FS-STS 前向安全签名系统", layout="wide")

# ================= 辅助函数 =================
def save_message_to_file(msg_text):
    """将提案安全写入文件，去除两端空白，防止换行符导致Rust验证时Hash不匹配！"""
    os.makedirs("data", exist_ok=True)
    # 🌟 关键修复：使用 msg_text.strip()，避免回车符导致签名和验证的 Message 不一致
    with open("data/message.txt", "wb") as f:
        f.write(msg_text.strip().encode("utf-8"))

def clear_all_data():
    """彻底物理清理硬盘上的所有脏数据（签名 + 密钥）"""
    if not os.path.exists("data"):
        return
    for f in os.listdir("data"):
        if f.endswith(".bin") or f.endswith(".txt"):
            os.remove(os.path.join("data", f))

# ================= 状态管理 =================
if 'setup_info' not in st.session_state:
    st.session_state.setup_info = None
if 'signatures' not in st.session_state:
    st.session_state.signatures = {}
if 'agg_signature' not in st.session_state:
    st.session_state.agg_signature = None
if 'current_proposal' not in st.session_state:
    st.session_state.current_proposal = "请批准 2026 年 Q1 季度研发预算。"

# ================= UI 界面 =================
st.title("🛡️ 前向安全阈值签名 (FS-STS) 演示系统")

# ----------------- 模块 0: 系统初始化 (Setup) -----------------
st.header("⚙️ 0. 密码学系统初始化 (Setup)")
st.markdown("在进行任何签名之前，可信第三方(PKG)或分布式Dkg协议需要为全体节点生成前向安全私钥和全局公钥。")

if st.button("🚀 执行系统初始化 (生成公私钥)"):
    with st.spinner("正在生成椭圆曲线参数与节点密钥..."):
        # 清理旧数据并同步状态
        clear_all_data()
        st.session_state.signatures.clear()
        st.session_state.agg_signature = None
        
        try:
            # 调用 Rust 的 setup 命令 (请确保你的 main.rs 里有处理 "setup" 的逻辑)
            result = subprocess.run(
                [RUST_CLI_PATH, "setup"],
                capture_output=True, text=True, encoding="utf-8", check=True
            )
            try:
                output_data = json.loads(result.stdout.strip())
                if output_data.get("status") == "success":
                    st.session_state.setup_info = output_data
                    st.success("✅ 系统初始化成功！密钥对已分配并落盘。")
                else:
                    st.error(f"初始化失败: {output_data.get('error')}")
            except json.JSONDecodeError:
                st.error(f"解析 Rust 输出失败，可能是 CLI 未按 JSON 格式输出。\n原始输出: {result.stdout}")
        except Exception as e:
            st.error(f"调用 Rust 程序出错: {e}")

# 展示节点密钥情况
if st.session_state.setup_info:
    with st.expander("👁️ 查看各节点密钥分配详情", expanded=True):
        st.json(st.session_state.setup_info.get("keys", {}))


# ----------------- 模块 1: 提案管理 -----------------
st.header("📝 1. 提案管理")
proposal_text = st.text_area("输入提案内容 (Message)", value=st.session_state.current_proposal)

if proposal_text != st.session_state.current_proposal:
    st.warning("⚠️ 提案内容已变更！签名将基于新文本。")

# ----------------- 模块 2: 节点签名 -----------------
st.header("✍️ 2. 节点前向安全签名")
selected_party = st.number_input("选择签名节点 ID (例如 0 到 4)", min_value=0, max_value=4, value=0)

if st.button(f"🚀 节点 {selected_party} 执行签名"):
    if not st.session_state.setup_info:
        st.error("🚨 请先在 [模块 0] 中执行系统初始化！没有密钥无法签名。")
    else:
        # 同步文本到文件
        st.session_state.current_proposal = proposal_text
        save_message_to_file(proposal_text)
        
        with st.spinner(f"Node {selected_party} 正在进行椭圆曲线签名运算..."):
            try:
                result = subprocess.run(
                    [RUST_CLI_PATH, "sign", str(selected_party)],
                    capture_output=True, text=True, encoding="utf-8", check=True
                )
                try:
                    output_data = json.loads(result.stdout.strip())
                    if output_data.get("status") == "success":
                        st.session_state.signatures[selected_party] = output_data
                        st.success(f"节点 {selected_party} 签名成功！私钥 Epoch 已自动演进。")
                    else:
                        st.error(f"签名失败: {output_data.get('error')}")
                except json.JSONDecodeError:
                    st.error(f"无法解析输出: {result.stdout}")
            except Exception as e:
                st.error(f"调用异常: {e}")

# 完整展示签名情况
if st.session_state.signatures:
    st.subheader("📥 签名收集箱详情")
    for pid, sig in st.session_state.signatures.items():
        with st.expander(f"🔑 Node {pid} 签名数据完整视图", expanded=False):
            st.json(sig) # 🌟 完整打印 Rust 返回的签名 JSON 数据

# ----------------- 模块 3: 签名聚合 -----------------
st.header("🧩 3. 门限签名聚合")
if st.button("🔄 执行聚合运算"):
    # FS-STS 门限假设需要至少3个（或代码配置的阈值）
    if len(st.session_state.signatures) < 3:
        st.warning(f"⚠️ 当前收集了 {len(st.session_state.signatures)} 个签名，门限安全阈值建议至少需要 3 个！")
    
    with st.spinner("正在执行多方签名聚合运算..."):
        try:
            result = subprocess.run(
                [RUST_CLI_PATH, "aggregate"],
                capture_output=True, text=True, encoding="utf-8", check=True
            )
            try:
                output_data = json.loads(result.stdout.strip())
                if output_data.get("status") == "success":
                    st.session_state.agg_signature = output_data
                    st.success("🎉 聚合签名成功！")
                else:
                    st.error(f"聚合失败: {output_data.get('error')}")
            except json.JSONDecodeError:
                st.error(f"解析失败: {result.stdout}")
        except Exception as e:
            st.error(f"调用异常: {e}")

if st.session_state.agg_signature:
    with st.expander("🧩 聚合签名数据完整视图", expanded=True):
        st.json(st.session_state.agg_signature)

# ----------------- 模块 4: 签名验证 -----------------
st.header("🛡️ 4. 签名验证")

col1, col2 = st.columns(2)
with col1:
    verify_party_id = st.number_input("验证单一节点签名 (Node ID)", min_value=0, max_value=4, value=0, key="v_single")
    if st.button("🔍 验证该节点的部分签名"):
        save_message_to_file(proposal_text) # 必须保证文件里是最新的文本
        with st.spinner("验证中..."):
            try:
                result = subprocess.run(
                    [RUST_CLI_PATH, "verify", str(verify_party_id)],
                    capture_output=True, text=True, encoding="utf-8", check=True
                )
                try:
                    output_data = json.loads(result.stdout.strip())
                    if output_data.get("is_valid") == True:
                        st.success(f"✅ 节点 {verify_party_id} 验证 **通过**！")
                    else:
                        st.error(f"❌ 节点 {verify_party_id} 验证 **失败**！\n{output_data.get('error', '')}")
                except Exception:
                    st.error(f"解析异常: {result.stdout}")
            except Exception as e:
                st.error(f"执行异常: {e}")

with col2:
    st.write("验证最终的聚合体")
    if st.button("🔍 验证全局聚合签名"):
        save_message_to_file(proposal_text) # 必须保证文件里是最新的文本
        with st.spinner("执行配对密码学验证..."):
            try:
                result = subprocess.run(
                    [RUST_CLI_PATH, "verify_agg"],
                    capture_output=True, text=True, encoding="utf-8", check=True
                )
                try:
                    output_data = json.loads(result.stdout.strip())
                    if output_data.get("is_valid") == True:
                        st.success(f"🎉 聚合签名验证 **完美通过**！提案合法性确立。")
                        st.balloons()
                    else:
                        st.error(f"❌ 聚合签名验证 **失败**！\n原因: {output_data.get('error', '未知密码学错误')}")
                except Exception:
                    st.error(f"解析异常: {result.stdout}")
            except Exception as e:
                st.error(f"执行异常: {e}")