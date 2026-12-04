use std::env;

fn main() {
    println!("cargo:rerun-if-changed=src/triangle.c");
    println!("cargo:rerun-if-changed=src/triangle.h");
    println!("cargo:rerun-if-changed=src/wrapper.c");

    let mut build = cc::Build::new();
    build
        .file("src/triangle.c")
        .file("src/wrapper.c")
        .include("src")
        // Optimisation level comes from the cargo profile (-O3 in release).
        .define("TRILIBRARY", None)
        .define("TRIANGLE_RS", None)
        .define("ANSI_DECLARATORS", None)
        .define("NO_TIMER", None)
        .define("REAL", "double")
        .warnings(false);

    // `LINUX` makes Triangle set the x87 FPU to double precision, which its
    // exact arithmetic needs on 32-bit x86. It is useless on SSE2 targets and
    // relies on glibc's <fpu_control.h>.
    let arch = env::var("CARGO_CFG_TARGET_ARCH").unwrap_or_default();
    let os = env::var("CARGO_CFG_TARGET_OS").unwrap_or_default();
    let target_env = env::var("CARGO_CFG_TARGET_ENV").unwrap_or_default();
    if arch == "x86" && os == "linux" && target_env == "gnu" {
        build.define("LINUX", None);
    }

    build.compile("triangle");
}
