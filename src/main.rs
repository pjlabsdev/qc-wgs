//! qc-wgs: Probenqualität aus WGS-Daten: Lesequalität, Abdeckung, Telomere, Fingerabdruck, Verunreinigung und Herkunft in einem Lauf.
//!
//! Grundgerüst. Die Verfahren entstehen zuerst in Genome 4 (pjlabsdev/Genome4)
//! und werden hierher ausgegliedert, sobald sie gegen ihr Original gemessen sind.

fn main() {
    let arg = std::env::args().nth(1);
    match arg.as_deref() {
        Some("--version") | Some("-V") => println!("qc-wgs {}", env!("CARGO_PKG_VERSION")),
        _ => {
            println!("qc-wgs {}: Probenqualität aus WGS-Daten: Lesequalität, Abdeckung, Telomere, Fingerabdruck, Verunreinigung und Herkunft in einem Lauf.", env!("CARGO_PKG_VERSION"));
            println!("Noch in Entwicklung, siehe README.");
        }
    }
}
