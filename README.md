# qc-wgs

Probenqualität aus WGS-Daten: Lesequalität, Abdeckung, Telomere, Fingerabdruck, Verunreinigung und Herkunft in einem Lauf.

Teil von PJ Labs: Jedes externe Werkzeug der Genom-Auswertung wird durch ein eigenes Tool ersetzt, komplett in Rust, schneller und genauer als das Original, gemessen an einer vom Original unabhängigen Wahrheit.

**Ersetzt:** FastQC, mosdepth, samtools stats/flagstat, TelSeq, Somalier, VerifyBamID2

## Stand

In Entwicklung. Die Verfahren entstehen zuerst in Genome 4 und werden hierher ausgegliedert, sobald sie gegen ihr Original gemessen sind.

## Plan

- Lesequalität je Zyklus wie FastQC (in Genome 4 fertig, byte-gleich zu FastQC 0.12.1)
- Abdeckung und Geschlecht wie mosdepth
- Telomerlänge wie TelSeq
- Proben-Fingerabdruck und Verwandtschaft wie Somalier
- Verunreinigung wie VerifyBamID2 (FREEMIX) und Herkunftsanteile

## Lizenz

MIT. Research use only.
