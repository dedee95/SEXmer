use sexmer_core::map::{ManhattanData, WindowPoint};
use sexmer_core::scan::{KmerCategory, ScanPlotData};
use sexmer_plot::{render_abundance_svg, render_manhattan_svg, render_sexplot_svg};
use std::fs::File;
use std::io::{BufRead, BufReader};
use std::path::Path;

/// Self-contained SVG rendering test that always runs in CI without external test data.
#[test]
fn test_render_synthetic_svgs() {
    let mut data = ScanPlotData::default();
    for i in 1..=200u32 {
        data.male_counts.push(i);
        data.female_counts.push(i);
        data.categories.push(KmerCategory::Neutral);
    }
    for i in 10..=60u32 {
        data.male_counts.push(0);
        data.female_counts.push(i);
        data.categories.push(KmerCategory::Fsk);
    }
    for i in 10..=25u32 {
        data.male_counts.push(i);
        data.female_counts.push(0);
        data.categories.push(KmerCategory::Msk);
    }
    data.male_counts.push(120);
    data.female_counts.push(15);
    data.categories.push(KmerCategory::Mbk);
    data.male_counts.push(15);
    data.female_counts.push(120);
    data.categories.push(KmerCategory::Fbk);

    let man = ManhattanData {
        chroms: vec![("Chr01".into(), 50_000), ("Chr02".into(), 50_000)],
        points: vec![
            WindowPoint { chr_idx: 0, start: 0, end: 10_000, value: 1.0 },
            WindowPoint { chr_idx: 0, start: 10_000, end: 20_000, value: 2.0 },
            WindowPoint { chr_idx: 1, start: 20_000, end: 30_000, value: 45.0 },
        ],
        y_label: "Kmer hits".into(),
    };

    let out_dir = std::env::temp_dir().join(format!("sexmer_synth_svg_{}", std::process::id()));
    std::fs::create_dir_all(&out_dir).unwrap();
    let sp = out_dir.join("synth.sexplot.svg");
    let ab = out_dir.join("synth.abundance.svg");
    let mn = out_dir.join("synth.manhattan.svg");

    render_sexplot_svg(&data, &sp).unwrap();
    render_abundance_svg(&data, &ab).unwrap();
    render_manhattan_svg(&man, &mn).unwrap();

    for p in [&sp, &ab, &mn] {
        let s = std::fs::read_to_string(p).unwrap();
        assert!(s.starts_with("<?xml") && s.contains("<svg") && s.contains("data:image/png;base64,"));
    }
    let _ = std::fs::remove_dir_all(&out_dir);
}

#[test]
fn test_render_real_amborella_scan_svgs() {
    let tsv = Path::new("../../test/Amborella_9M9F.kmers.tsv");
    if !tsv.exists() {
        return;
    }
    let f = File::open(tsv).unwrap();
    let r = BufReader::new(f);
    let mut data = ScanPlotData::default();
    for (idx, line) in r.lines().enumerate() {
        let l = line.unwrap();
        if idx == 0 || l.is_empty() {
            continue;
        }
        let mut parts = l.split('\t');
        let _kmer = parts.next();
        let mc: u32 = parts.next().unwrap().parse().unwrap();
        let fc: u32 = parts.next().unwrap().parse().unwrap();
        let cat = match parts.next().unwrap() {
            "MSK" => KmerCategory::Msk,
            "FSK" => KmerCategory::Fsk,
            "MBK" => KmerCategory::Mbk,
            "FBK" => KmerCategory::Fbk,
            _ => KmerCategory::Neutral,
        };
        data.male_counts.push(mc);
        data.female_counts.push(fc);
        data.categories.push(cat);
    }
    let out_dir = std::env::temp_dir().join(format!("sexmer_v2_plot_{}", std::process::id()));
    std::fs::create_dir_all(&out_dir).unwrap();
    let sp = out_dir.join("Amborella.sexplot.svg");
    let ab = out_dir.join("Amborella.abundance.svg");
    render_sexplot_svg(&data, &sp).unwrap();
    render_abundance_svg(&data, &ab).unwrap();
    assert!(sp.exists() && std::fs::metadata(&sp).unwrap().len() > 10_000);
    assert!(ab.exists() && std::fs::metadata(&ab).unwrap().len() > 10_000);
    let _ = std::fs::remove_dir_all(&out_dir);
}
