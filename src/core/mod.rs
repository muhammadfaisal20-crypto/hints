//! Core cryptographic infrastructure
//!
//! Shared components for hinTS and FS-STS algorithms including
//! type definitions, KZG polynomial commitments, error handling, and utilities.

pub mod error;
pub mod kzg;
pub mod types;
pub mod utils;

pub use error::*;
pub use kzg::*;
pub use types::*;
pub use utils::*;
