use std::path::Path;

pub fn run(output_dir: &Path) {
    let path = output_dir.join("e1e2_errors.csv");
    if path.exists() {
        println!("E2 -> {} (already computed by E1)", path.display());
    } else {
        crate::experiments::e1_area::run(output_dir);
    }
}
