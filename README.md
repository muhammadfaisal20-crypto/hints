
# hinTS

## 目录结构（相关部分）

- `src/` - 项目源码
  - `core/` - 通用类型、KZG 实现、工具函数与错误类型
  - `algorithms/hints/` - hinTS 实现（setup / proof / verify / polynomial / preprocess）
  - `algorithms/fs_sts/` - FS-STS 实现

## 先决条件

- Rust 工具链（建议 stable 或 nightly >= 1.70）
- Cargo

## 本地构建

在仓库根目录运行：

```bash
cargo build --release
```

如果需要并行特性（例如在 setup 或大规模多项式运算中启用 Rayon）：

```bash
cargo build --release --features parallel
```

## 运行测试

运行所有单元与集成测试：

```bash
cargo test
```

运行特定测试（示例）：

```bash
cargo test --test practical_applications
```

## 基准与示例脚本

项目包含 `benches/` 与 `target/criterion` 下的基准结果与配置。要运行基准：

```bash
cargo bench
```

运行特定的示例或集成测试可以参考 `tests/` 目录中的 `practical_applications.rs` 与 `fs_sts_integration.rs`。

## 代码质量与静态分析

仓库中包含 Codacy MCP 指南（.github/instructions）。如果您的开发环境集成了 Codacy MCP，请按照项目配置在修改文件后运行相应的静态分析工具以检测新引入的问题。

常见命令：

```bash
# 本地运行 clippy
cargo clippy --all-targets --all-features -- -D warnings

# 运行 fmt
cargo fmt -- --check
```
