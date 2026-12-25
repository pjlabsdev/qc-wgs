//! Geschlechtschromosomen aus der Abdeckung von X und Y.
//!
//! Verglichen wird die übliche Abdeckung der Fächer, nicht die mittlere: Im Mittel zeigt Y auch bei
//! Frauen rund 9 % der Autosomen (GRCh38, Frauen des 1000 Genomes Project), weil
//! Wiederholungen und X-ähnliche Stücke von Y fremde Reads anziehen. Sie füllen wenige Fächer.

/// Übliche Abdeckung von X und Y im Verhältnis zu den Autosomen.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Ratios {
    pub x: f64,
    pub y: f64,
}

fn quantile(mut v: Vec<u64>, q: f64) -> f64 {
    if v.is_empty() {
        return 0.0;
    }
    let i = ((v.len() - 1) as f64 * q).round() as usize;
    *v.select_nth_unstable(i).1 as f64
}

/// Aus den Summen der Abdeckung je Fach. `None`, wenn die Autosomen keine Bezugsgröße geben: keine
/// Reads, oder nur Ausschnitte des Genoms (übliche Abdeckung unter der halben mittleren).
pub fn ratios<'a>(autosomes: impl Iterator<Item = &'a [u64]>, x: &[u64], y: &[u64]) -> Option<Ratios> {
    let all: Vec<u64> = autosomes.flatten().copied().collect();
    let mean = all.iter().sum::<u64>() as f64 / all.len().max(1) as f64;
    let usual = quantile(all, 0.5);
    if usual <= 0.0 || usual < 0.5 * mean {
        return None;
    }
    // Mehr als die Hälfte von Y ist in GRCh37 und GRCh38 unbekannte Sequenz (N); das obere Viertel
    // der Fächer liegt bei einem vorhandenen Y sicher im lesbaren Teil.
    Some(Ratios { x: quantile(x.to_vec(), 0.5) / usual, y: quantile(y.to_vec(), 0.75) / usual })
}

/// `XY`, `XX` oder `unklar`. Grenzen aus 2.504 Menschen mit bekanntem Geschlecht, je eine Datei auf
/// GRCh37 und GRCh38 (`qc-wgs-validate sex`): Männer liegen in 99 % bei X 0,48 bis 0,58 und
/// Y 0,43 bis 0,57, Frauen bei Y höchstens 0,05.
pub fn call(r: Ratios) -> &'static str {
    match (r.x, r.y) {
        (0.4..=0.65, 0.35..=0.65) => "XY",
        (0.85..=1.15, 0.0..=0.05) => "XX",
        _ => "unklar",
    }
}

/// Bis PR 7: aus den mittleren Abdeckungen, ohne Prüfung auf Ausschnitte (`QC_WGS_SEX=0`).
pub fn call_by_mean(x: f64, y: f64) -> &'static str {
    if x < 0.75 && y > 0.2 {
        "XY"
    } else if x > 0.8 && y < 0.05 {
        "XX"
    } else {
        "unklar"
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Y wie in GRCh38: Von 573 Fächern sind 260 lesbar, in 40 liegen auch bei Frauen Reads.
    fn y(depth: u64) -> Vec<u64> {
        (0..573).map(|i| if i < 40 { 60 + depth } else if i < 260 { depth } else { 0 }).collect()
    }

    fn sex(x: u64, y: &[u64]) -> &'static str {
        let auto = vec![100; 28_000];
        ratios([&auto[..]].into_iter(), &vec![x; 1560], y).map_or("unbekannt", call)
    }

    #[test]
    fn repeats_on_y_do_not_hide_a_woman() {
        assert_eq!(sex(97, &y(0)), "XX");
        assert_eq!(sex(50, &y(48)), "XY");
        // lost X, two X with Y, two Y, no reads on X or Y
        for (x, d) in [(50, 0), (98, 48), (50, 95), (0, 0), (0, 230)] {
            assert_eq!(sex(x, &y(d)), "unklar", "{x} {d}");
        }
    }

    /// Ein Ausschnitt des Genoms sagt nichts über das Geschlecht, auch wenn X und Y zufällig passen.
    #[test]
    fn parts_of_the_genome_give_no_sex() {
        let auto: Vec<u64> = (0..28_000).map(|i| if i % 50 == 0 { 100 } else { 0 }).collect();
        assert_eq!(ratios([&auto[..]].into_iter(), &[50; 1560], &y(48)), None);
        let panel: Vec<u64> = (0..28_000).map(|i| if i % 50 == 0 { 9000 } else { 10 }).collect();
        assert_eq!(ratios([&panel[..]].into_iter(), &[5; 1560], &y(5)), None);
        assert_eq!(ratios(std::iter::empty(), &[], &[]), None);
    }
}
