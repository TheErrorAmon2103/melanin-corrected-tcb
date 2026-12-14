fn main() {
    let dir = std::env::var("CARGO_MANIFEST_DIR").unwrap();
    println!("cargo:rustc-link-search={dir}");
    println!("cargo:rerun-if-changed=link.x");
    // `target_feature = "f"` is not visible to cfg on stable Rust, so derive
    // "this core has an FPU" from the target's ISA string (riscv32imafc, riscv32imf, ...).
    println!("cargo::rustc-check-cfg=cfg(has_fpu)");
    let target = std::env::var("TARGET").unwrap_or_default();
    let isa = target.split('-').next().unwrap_or("");
    if isa.starts_with("riscv32") && isa[7..].contains('f') {
        println!("cargo:rustc-cfg=has_fpu");
    }
}
