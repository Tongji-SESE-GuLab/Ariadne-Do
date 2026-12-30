// Optional CUDA build. Plain "cargo build" needs neither a GPU nor a toolkit.
use std::{env, path::PathBuf, process::Command};
fn run(mut cmd: Command) {
    let ok = cmd
        .status()
        .unwrap_or_else(|e| panic!("could not launch {cmd:?}: {e}"));
    assert!(ok.success(), "failed {cmd:?}");
}
fn main() {
    println!("cargo:rerun-if-changed=build.rs");
    println!("cargo:rerun-if-env-changed=OPENBLAS_LIB_DIR");
    if env::var_os("CARGO_FEATURE_BLAS").is_some()
        && let Some(path) = env::var_os("OPENBLAS_LIB_DIR")
    {
        println!(
            "cargo:rustc-link-search=native={}",
            PathBuf::from(path).display()
        );
    }
    println!("cargo:rustc-check-cfg=cfg(ariadne_mvec)");
    if env::var_os("CARGO_FEATURE_LIBMVEC").is_some()
        && env::var("TARGET").is_ok_and(|s| s == "x86_64-unknown-linux-gnu")
    {
        println!("cargo:rerun-if-env-changed=CC");
        println!("cargo:rerun-if-changed=rust/joint/mvec.c");
        let out = PathBuf::from(env::var_os("OUT_DIR").unwrap());
        let mut c = Command::new(env::var_os("CC").unwrap_or_else(|| "cc".into()));
        c.args([
            "-O3",
            "-std=c11",
            "-mavx2",
            "-mfma",
            "-fPIC",
            "-c",
            "rust/joint/mvec.c",
            "-o",
        ])
        .arg(out.join("mvec.o"));
        run(c);
        let mut ar = Command::new("ar");
        ar.arg("crs")
            .arg(out.join("libariadne_mvec.a"))
            .arg(out.join("mvec.o"));
        run(ar);
        println!("cargo:rustc-link-search=native={}", out.display());
        println!("cargo:rustc-link-lib=static=ariadne_mvec");
        println!("cargo:rustc-link-lib=dylib=mvec");
        println!("cargo:rustc-cfg=ariadne_mvec");
    }
    if env::var_os("CARGO_FEATURE_CUDA").is_none() {
        return;
    }
    for k in [
        "CUDA_HOME",
        "NVCC",
        "CUDA_ARCH",
        "CUDA_INCLUDE_DIRS",
        "CUDA_LIB_DIRS",
        "CXX",
    ] {
        println!("cargo:rerun-if-env-changed={k}");
    }
    println!("cargo:rerun-if-changed=cuda/joint.cu");
    let out = PathBuf::from(env::var_os("OUT_DIR").unwrap());
    let cuda = PathBuf::from(env::var_os("CUDA_HOME").unwrap_or_else(|| "/usr/local/cuda".into()));
    let mut c = Command::new(env::var_os("NVCC").unwrap_or_else(|| {
        let f = cuda.join("bin/nvcc");
        if f.is_file() {
            f.into_os_string()
        } else {
            "nvcc".into()
        }
    }));
    let arch = env::var("CUDA_ARCH").unwrap_or_else(|_| "compute_80".into());
    c.args([
        "-O3",
        "--std=c++17",
        "-Xcompiler",
        "-fPIC",
        "-lineinfo",
        "-arch",
        &arch,
    ]);
    if let Some(cxx) = env::var_os("CXX") {
        c.arg("-ccbin").arg(cxx);
    }
    if let Some(inc) = env::var_os("CUDA_INCLUDE_DIRS") {
        for path in env::split_paths(&inc) {
            c.arg("-I").arg(path);
        }
    }
    c.arg("-c")
        .arg("cuda/joint.cu")
        .arg("-o")
        .arg(out.join("joint.o"));
    run(c);
    let mut ar = Command::new("ar");
    ar.arg("crs")
        .arg(out.join("libariadne_gpu.a"))
        .arg(out.join("joint.o"));
    run(ar);
    println!("cargo:rustc-link-search=native={}", out.display());
    if let Some(dirs) = env::var_os("CUDA_LIB_DIRS") {
        for path in env::split_paths(&dirs) {
            println!("cargo:rustc-link-search=native={}", path.display());
        }
    }
    for path in [
        "lib64",
        "lib",
        "targets/x86_64-linux/lib",
        "targets/sbsa-linux/lib",
    ] {
        println!(
            "cargo:rustc-link-search=native={}",
            cuda.join(path).display()
        );
    }
    println!("cargo:rustc-link-lib=static=ariadne_gpu");
    for lib in ["cusolver", "cublas", "cudart", "stdc++"] {
        println!("cargo:rustc-link-lib=dylib={lib}");
    }
}
