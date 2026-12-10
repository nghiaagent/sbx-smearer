//! Test oracle for sbx-smearer: rebuild raw SBX-D reads from consensus reads,
//! run them through real Demux 1.2, and compare its output with the smear.
//! See README.md.

pub mod bundle;
pub mod compare;
pub mod synth;
