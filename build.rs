//! Link against the PIQP C library (`libpiqpc`) supplied via `PIQP_DIR` or system library paths.

fn main() {
    println!("cargo:rerun-if-env-changed=PIQP_DIR");
    if let Ok(dir) = std::env::var("PIQP_DIR") {
        let lib_dir = format!("{dir}/lib");
        println!("cargo:rustc-link-search=native={lib_dir}");
        #[cfg(unix)]
        println!("cargo:rustc-link-arg=-Wl,-rpath,{lib_dir}");
    }
    println!("cargo:rustc-link-lib=dylib=piqpc");
}
