// Forward R's package initialization hook to the extendr entry point in Rust.
void R_init_merkat_extendr(void *dll);

void R_init_merkat(void *dll) {
    R_init_merkat_extendr(dll);
}
