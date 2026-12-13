fn main() {
    println!("cargo:rerun-if-changed=build.rs");
    // The name that programs look for the library by, which would else be where
    // it was built.
    let is = |name: &str, value: &str| std::env::var(name).as_deref() == Ok(value);
    if is("CARGO_CFG_TARGET_VENDOR", "apple") {
        println!("cargo:rustc-cdylib-link-arg=-Wl,-install_name,@rpath/libmerkat.dylib");
        // Room for the path that `make install` puts there.
        println!("cargo:rustc-cdylib-link-arg=-Wl,-headerpad_max_install_names");
    } else if is("CARGO_CFG_TARGET_FAMILY", "unix") {
        println!("cargo:rustc-cdylib-link-arg=-Wl,-soname,libmerkat.so");
    }
}
