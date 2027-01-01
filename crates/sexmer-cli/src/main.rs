use sexmer_core::assign::{run_assign, AssignConfig, SexSystem};
use sexmer_core::count::{run_count, CountConfig};
use sexmer_core::log::{expand_tilde, parse_file_list, parse_mem_bytes, Logger};
use sexmer_core::map::{run_map, MapConfig, MapPreset};
use sexmer_core::reads::{run_reads, ReadsConfig};
use sexmer_core::scan::{run_scan, NormMode, ScanConfig};
use sexmer_plot::{render_abundance_svg, render_manhattan_svg, render_sexplot_svg};
use std::path::PathBuf;
use std::process;

const VERSION: &str = env!("CARGO_PKG_VERSION");

fn print_top_help() {
    println!(
        "\
SEXmer: A resource-efficient toolkit for sex determination region analysis using k-mers.

Usage: SEXmer <module> [options]

Modules:
  count     Count and filter canonical k-mers from raw WGS reads (.skd).
  scan      Identify sex-specific and sex-biased k-mers.
  reads     Extract reads containing sex-specific k-mers.
  map       Map sex-specific k-mers or extracted sex-specific reads.
  assign    Assign sex to unknown raw reads samples.

Use SEXmer <module> -h for detailed each module usage."
    );
}

fn print_count_help() {
    println!(
        "\
SEXmer count - Count and filter canonical k-mers from raw WGS reads (.skd).

Usage: SEXmer count <reads_1.fq.gz> [reads_2.fq.gz ...] -p <prefix> [OPTIONS]

Mandatory:
  <reads>                  Raw WGS short reads or long reads (.gz is accepted)
  -p, --prefix STR         Prefix used on generated files (<prefix>.kmers.skd)

Optionals:
  -k, --kmer INT           Specify k-mer size (1-63)                            [default: 21]
  --min-kmer INT           Minimum k-mer count to retain                        [default: 3]
  -g, --trigger STR        Keep canonical k-mers starting with prefix (e.g. AG) [default: off]
  --mem STR                Max RAM budget for sorting (e.g. 8G, 4096M)          [default: 8G]
  -t, --threads INT        CPU threads for analysis                             [default: 4]
  -o, --outdir DIR         Output directory                                     [default: .]
  --tmpdir DIR             Parent directory for temporary files                 [default: outdir]
  -h, --help               Show this help message and exit"
    );
}

fn print_scan_help() {
    println!(
        "\
SEXmer scan - Identify sex-specific (MSK/FSK) and sex-biased (MBK/FBK) k-mers.

Usage: SEXmer scan -m <male_files> -f <female_files> [OPTIONS]

Mandatory:
  -m, --male FILES         Male k-mer files (.skd; comma or @list)
  -f, --female FILES       Female k-mer files (.skd; comma or @list)

Optionals:
  -p, --prefix STR         Prefix used on generated files                       [default: SEXmer]
  -o, --outdir DIR         Output directory                                     [default: .]
  -t, --threads INT        CPU threads for analysis                             [default: 4]
  -c, --min-count INT      Minimum pooled k-mer count to retain                 [default: 10]
  -C, --max-count INT      Maximum pooled k-mer count within one sex            [default: 1000]
  --fold FLOAT             Fold-change cutoff for MBK/FBK                       [default: 5]
  --norm MODE              Bias normalization: sample, depth, or both           [default: sample]
  --min-prop FLOAT         Min fraction of same-sex samples containing k-mer    [default: 1.0]
  --max-cross FLOAT        Max fraction of opposite-sex samples allowed         [default: 0.0]
  --neutral INT            Maximum neutral k-mers to retain (0 = keep all)      [default: 10000]
  --seed INT               Random seed for neutral k-mer sampling               [default: 42]
  -h, --help               Show this help message and exit

Categories:
  MSK      Male-specific k-mer
  FSK      Female-specific k-mer
  MBK      Male-biased k-mer
  FBK      Female-biased k-mer
  neutral  K-mer without sex-specific or sex-biased signal"
    );
}

fn print_reads_help() {
    println!(
        "\
SEXmer reads - Extract reads containing sex-specific k-mers (MSK or FSK).

Usage: SEXmer reads <markers.fa> -r <reads> [OPTIONS]

Mandatory:
  <markers.fa>             Sex-specific k-mer FASTA, e.g. MSK.fa (.gz accepted)
  -r, --reads FILES        Raw WGS short or long reads (r1,r2 or long.fq.gz)

Optionals:
  -p, --prefix STR         Prefix used on generated files                       [default: SEXmer]
  -n, --min-hits INT       Minimum exact k-mer hits per read                    [default: 1]
  -k, --kmer INT           K-mer size (auto-detected from markers if omitted)   [default: auto]
  -t, --threads INT        CPU threads for analysis                             [default: 4]
  -o, --outdir DIR         Output directory                                     [default: .]
  -h, --help               Show this help message and exit"
    );
}

fn print_map_help() {
    println!(
        "\
SEXmer map - Map sex-specific k-mers or extracted sex-specific reads to a genome.

Usage: SEXmer map <genome.fa> <markers.fa> [OPTIONS]

Mandatory:
  <genome.fa>              Reference genome FASTA (.gz is accepted)
  <markers.fa>             Sex-specific k-mer FASTA, e.g. MSK.fa (.gz accepted)

Optionals:
  -p, --prefix STR         Prefix used on generated files                       [default: SEXmer]
  -k, --kmer INT           K-mer size (auto-detected from markers if omitted)   [default: auto]
  -w, --window INT         Sliding window size in bp (e.g. 1000000 for >3 Gb)   [default: 10000]
  -s, --step INT           Sliding step size in bp (e.g. 250000 for >3 Gb)      [default: 2500]
  -r, --reads FILES        Optional extracted reads for depth validation        [default: none]
  -x, --preset STR         Read mapping preset: auto, sr, hifi, or ont          [default: auto]
  -t, --threads INT        CPU threads for analysis                             [default: 4]
  -o, --outdir DIR         Output directory                                     [default: .]
  -h, --help               Show this help message and exit"
    );
}

fn print_assign_help() {
    println!(
        "\
SEXmer assign - Assign sex to unknown raw reads samples using MSK or FSK markers.

Usage: SEXmer assign [markers.fa] -i <kmer_files> --type <XY|ZW> [OPTIONS]

Mandatory:
  <markers.fa>             Sex-specific marker FASTA (optional if --sic builds markers)
  -i, --input FILES        Unknown sample k-mer files (.skd; comma or @list)
  --type STR               Sex chromosome system: XY or ZW

SIC mode:
  --sic                    Enable SEXmer Iterative Classifier
  -m, --male FILES         Known male k-mer files (required with --sic)
  -f, --female FILES       Known female k-mer files (required with --sic)

Optionals:
  -p, --prefix STR         Prefix used on generated files                       [default: SEXmer]
  -s, --sample STR         Sample names (comma-separated)                       [default: auto]
  -k, --kmer INT           K-mer size (auto-detected if omitted)                [default: auto]
  -t, --threads INT        CPU threads for analysis                             [default: 4]
  -o, --outdir DIR         Output directory                                     [default: .]
  -h, --help               Show this help message and exit"
    );
}

/// Normalize `--flag=value` into `["--flag", "value"]` for clean uniform argument parsing.
fn normalize_args(raw: &[String]) -> Vec<String> {
    let mut out = Vec::with_capacity(raw.len());
    for arg in raw {
        if arg.starts_with("--") {
            if let Some((k, v)) = arg.split_once('=') {
                out.push(k.to_string());
                out.push(v.to_string());
                continue;
            }
        }
        out.push(arg.clone());
    }
    out
}

fn next_val(args: &[String], i: &mut usize, flag: &str) -> Result<String, String> {
    if *i + 1 >= args.len() {
        return Err(format!("Missing value for option '{}'", flag));
    }
    *i += 1;
    Ok(args[*i].clone())
}

fn parse_usize_clean(raw: &str, flag: &str) -> Result<usize, String> {
    let cleaned = raw.replace('_', "");
    cleaned
        .parse::<usize>()
        .map_err(|_| format!("Invalid integer for '{}': '{}'", flag, raw))
}

fn parse_u64_clean(raw: &str, flag: &str) -> Result<u64, String> {
    let cleaned = raw.replace('_', "");
    cleaned
        .parse::<u64>()
        .map_err(|_| format!("Invalid integer for '{}': '{}'", flag, raw))
}

fn parse_u32_clean(raw: &str, flag: &str) -> Result<u32, String> {
    let cleaned = raw.replace('_', "");
    cleaned
        .parse::<u32>()
        .map_err(|_| format!("Invalid integer for '{}': '{}'", flag, raw))
}

fn cmd_count(raw_args: &[String]) -> Result<(), String> {
    let args = normalize_args(raw_args);
    if args.is_empty() || args.iter().any(|a| a == "-h" || a == "--help") {
        print_count_help();
        process::exit(0);
    }

    let mut reads = Vec::new();
    let mut prefix = String::new();
    let mut k = 21usize;
    let mut min_count = 3u32;
    let mut trigger: Option<String> = None;
    let mut mem_str = "8G".to_string();
    let mut threads = 4usize;
    let mut outdir = PathBuf::from(".");
    let mut tmpdir: Option<PathBuf> = None;

    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "-p" | "--prefix" => prefix = next_val(&args, &mut i, "--prefix")?,
            "-k" | "--kmer" | "--kmer-size" => {
                k = parse_usize_clean(&next_val(&args, &mut i, "--kmer")?, "--kmer")?;
            }
            "--min-kmer" => {
                min_count = parse_u32_clean(&next_val(&args, &mut i, "--min-kmer")?, "--min-kmer")?;
            }
            "-g" | "--trigger" | "--trigger-seq" => {
                trigger = Some(next_val(&args, &mut i, "--trigger")?);
            }
            "--mem" => mem_str = next_val(&args, &mut i, "--mem")?,
            "-t" | "--threads" => {
                threads = parse_usize_clean(&next_val(&args, &mut i, "--threads")?, "--threads")?;
            }
            "-o" | "--outdir" => outdir = expand_tilde(&next_val(&args, &mut i, "--outdir")?),
            "--tmpdir" => tmpdir = Some(expand_tilde(&next_val(&args, &mut i, "--tmpdir")?)),
            other if other.starts_with('-') => {
                return Err(format!("Unknown option for count: '{}'", other));
            }
            pos => {
                for p in parse_file_list(pos)? {
                    reads.push(p);
                }
            }
        }
        i += 1;
    }

    if prefix.is_empty() {
        return Err("-p/--prefix is required for SEXmer count".to_string());
    }
    if reads.is_empty() {
        return Err("At least one input read file is required for SEXmer count".to_string());
    }
    if threads == 0 {
        return Err("--threads must be >= 1".to_string());
    }

    let mem_bytes = parse_mem_bytes(&mem_str)?;
    let tmp = tmpdir.unwrap_or_else(|| outdir.clone());
    let logger = Logger::with_log_file(&outdir).map_err(|e| format!("Logger init failed: {}", e))?;

    let cfg = CountConfig {
        reads,
        prefix,
        outdir,
        tmpdir: tmp,
        k,
        min_count,
        trigger,
        mem_bytes,
        threads,
    };
    run_count(&cfg, &logger)?;
    Ok(())
}

fn cmd_scan(raw_args: &[String]) -> Result<(), String> {
    let args = normalize_args(raw_args);
    if args.is_empty() || args.iter().any(|a| a == "-h" || a == "--help") {
        print_scan_help();
        process::exit(0);
    }

    let mut male_spec = String::new();
    let mut female_spec = String::new();
    let mut prefix = "SEXmer".to_string();
    let mut outdir = PathBuf::from(".");
    let mut threads = 4usize;
    let mut min_count = 10u64;
    let mut max_count = 1000u64;
    let mut fold = 5.0f64;
    let mut norm = NormMode::Sample;
    let mut min_prop = 1.0f64;
    let mut max_cross = 0.0f64;
    let mut neutral_max = 10_000usize;
    let mut seed = 42u64;

    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "-m" | "--male" => male_spec = next_val(&args, &mut i, "--male")?,
            "-f" | "--female" => female_spec = next_val(&args, &mut i, "--female")?,
            "-p" | "--prefix" => prefix = next_val(&args, &mut i, "--prefix")?,
            "-o" | "--outdir" => outdir = expand_tilde(&next_val(&args, &mut i, "--outdir")?),
            "-t" | "--threads" => {
                threads = parse_usize_clean(&next_val(&args, &mut i, "--threads")?, "--threads")?;
            }
            "-c" | "--min-count" => {
                min_count = parse_u64_clean(&next_val(&args, &mut i, "--min-count")?, "--min-count")?;
            }
            "-C" | "--max-count" => {
                max_count = parse_u64_clean(&next_val(&args, &mut i, "--max-count")?, "--max-count")?;
            }
            "--fold" | "--fold-threshold" => {
                let raw = next_val(&args, &mut i, "--fold")?;
                fold = raw
                    .parse::<f64>()
                    .map_err(|_| format!("Invalid float for --fold: '{}'", raw))?;
            }
            "--norm" => norm = NormMode::parse(&next_val(&args, &mut i, "--norm")?)?,
            "--min-prop" => {
                let raw = next_val(&args, &mut i, "--min-prop")?;
                min_prop = raw
                    .parse::<f64>()
                    .map_err(|_| format!("Invalid float for --min-prop: '{}'", raw))?;
            }
            "--max-cross" => {
                let raw = next_val(&args, &mut i, "--max-cross")?;
                max_cross = raw
                    .parse::<f64>()
                    .map_err(|_| format!("Invalid float for --max-cross: '{}'", raw))?;
            }
            "--neutral" | "--neutral-max" => {
                neutral_max = parse_usize_clean(&next_val(&args, &mut i, "--neutral")?, "--neutral")?;
            }
            "--seed" => {
                seed = parse_u64_clean(&next_val(&args, &mut i, "--seed")?, "--seed")?;
            }
            other => {
                return Err(format!("Unknown option for scan: '{}'", other));
            }
        }
        i += 1;
    }

    if male_spec.is_empty() {
        return Err("-m/--male files not specified".to_string());
    }
    if female_spec.is_empty() {
        return Err("-f/--female files not specified".to_string());
    }
    let male_files = parse_file_list(&male_spec)?;
    let female_files = parse_file_list(&female_spec)?;
    let logger = Logger::with_log_file(&outdir).map_err(|e| format!("Logger init failed: {}", e))?;

    let cfg = ScanConfig {
        male_files,
        female_files,
        prefix: prefix.clone(),
        outdir: outdir.clone(),
        min_count,
        max_count,
        fold_threshold: fold,
        min_prop,
        max_cross,
        norm,
        neutral_max,
        seed,
        threads: threads.max(1),
    };
    let res = run_scan(&cfg, &logger)?;

    if res.plot_data.categories.is_empty() {
        logger.warn("No k-mers retained; skipping SVG visualization");
    } else {
        let sexplot_path = outdir.join(format!("{}.sexplot.svg", prefix));
        let abund_path = outdir.join(format!("{}.abundance.svg", prefix));
        logger.info("Rendering pure-Rust hybrid SVG figures (600 DPI raster points + vector axes)...");
        render_sexplot_svg(&res.plot_data, &sexplot_path)?;
        logger.output(&format!("Sex plot written to: {}", sexplot_path.display()));
        render_abundance_svg(&res.plot_data, &abund_path)?;
        logger.output(&format!("Abundance plot written to: {}", abund_path.display()));
    }
    Ok(())
}

fn cmd_reads(raw_args: &[String]) -> Result<(), String> {
    let args = normalize_args(raw_args);
    if args.is_empty() || args.iter().any(|a| a == "-h" || a == "--help") {
        print_reads_help();
        process::exit(0);
    }

    let mut pos = Vec::new();
    let mut reads_spec = String::new();
    let mut prefix = "SEXmer".to_string();
    let mut min_hits = 1usize;
    let mut k: Option<usize> = None;
    let mut threads = 4usize;
    let mut outdir = PathBuf::from(".");

    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "-r" | "--reads" => reads_spec = next_val(&args, &mut i, "--reads")?,
            "-p" | "--prefix" => prefix = next_val(&args, &mut i, "--prefix")?,
            "-n" | "--min-hits" | "--hit" => {
                min_hits = parse_usize_clean(&next_val(&args, &mut i, "--min-hits")?, "--min-hits")?;
            }
            "-k" | "--kmer" | "--kmer-size" => {
                k = Some(parse_usize_clean(&next_val(&args, &mut i, "--kmer")?, "--kmer")?);
            }
            "-t" | "--threads" => {
                threads = parse_usize_clean(&next_val(&args, &mut i, "--threads")?, "--threads")?;
            }
            "-o" | "--outdir" => outdir = expand_tilde(&next_val(&args, &mut i, "--outdir")?),
            other if other.starts_with('-') => {
                return Err(format!("Unknown option for reads: '{}'", other));
            }
            p => pos.push(expand_tilde(p)),
        }
        i += 1;
    }

    if pos.len() != 1 {
        return Err("Exactly one positional argument is required: <markers.fa>".to_string());
    }
    if reads_spec.is_empty() {
        return Err("-r/--reads is required".to_string());
    }
    if prefix.is_empty() {
        prefix = "SEXmer".to_string();
    }

    let reads = parse_file_list(&reads_spec)?;
    let logger = Logger::with_log_file(&outdir).map_err(|e| format!("Logger init failed: {}", e))?;

    let cfg = ReadsConfig {
        markers: pos.remove(0),
        reads,
        prefix,
        outdir,
        k,
        min_hits,
        threads: threads.max(1),
    };
    run_reads(&cfg, &logger)?;
    Ok(())
}

fn cmd_map(raw_args: &[String]) -> Result<(), String> {
    let args = normalize_args(raw_args);
    if args.is_empty() || args.iter().any(|a| a == "-h" || a == "--help") {
        print_map_help();
        process::exit(0);
    }

    let mut pos = Vec::new();
    let mut prefix = "SEXmer".to_string();
    let mut k: Option<usize> = None;
    let mut window = 10_000usize;
    let mut step = 2_500usize;
    let mut reads_spec = String::new();
    let mut preset = MapPreset::Auto;
    let mut threads = 4usize;
    let mut outdir = PathBuf::from(".");

    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "-p" | "--prefix" => prefix = next_val(&args, &mut i, "--prefix")?,
            "-k" | "--kmer" | "--kmer-size" => {
                k = Some(parse_usize_clean(&next_val(&args, &mut i, "--kmer")?, "--kmer")?);
            }
            "-w" | "--window" => {
                window = parse_usize_clean(&next_val(&args, &mut i, "--window")?, "--window")?;
            }
            "-s" | "--step" => {
                step = parse_usize_clean(&next_val(&args, &mut i, "--step")?, "--step")?;
            }
            "-r" | "--reads" => reads_spec = next_val(&args, &mut i, "--reads")?,
            "-x" | "--preset" | "--seq-type" => {
                preset = MapPreset::parse(&next_val(&args, &mut i, "--preset")?)?;
            }
            "-t" | "--threads" => {
                threads = parse_usize_clean(&next_val(&args, &mut i, "--threads")?, "--threads")?;
            }
            "-o" | "--outdir" => outdir = expand_tilde(&next_val(&args, &mut i, "--outdir")?),
            other if other.starts_with('-') => {
                return Err(format!("Unknown option for map: '{}'", other));
            }
            p => pos.push(expand_tilde(p)),
        }
        i += 1;
    }

    if pos.len() != 2 {
        return Err("Exactly two positional arguments are required: <genome.fa> <markers.fa>".to_string());
    }
    if prefix.is_empty() {
        prefix = "SEXmer".to_string();
    }

    let reads = if reads_spec.is_empty() {
        Vec::new()
    } else {
        parse_file_list(&reads_spec)?
    };
    let logger = Logger::with_log_file(&outdir).map_err(|e| format!("Logger init failed: {}", e))?;

    let genome = pos[0].clone();
    let markers = pos[1].clone();
    let cfg = MapConfig {
        genome,
        markers,
        prefix: prefix.clone(),
        outdir: outdir.clone(),
        k,
        window,
        step,
        reads,
        preset,
        threads: threads.max(1),
    };
    let res = run_map(&cfg, &logger)?;

    let kmer_svg = outdir.join(format!("{}.kmer.manhattan.svg", prefix));
    logger.info("Rendering 3U k-mer Manhattan SVG (600 DPI raster points + editable vector axes)...");
    render_manhattan_svg(&res.kmer_manhattan, &kmer_svg)?;
    logger.output(&format!("K-mer Manhattan plot written to: {}", kmer_svg.display()));

    if let Some(ref reads_man) = res.reads_manhattan {
        let reads_svg = outdir.join(format!("{}.reads.manhattan.svg", prefix));
        logger.info("Rendering 3U reads Manhattan SVG...");
        render_manhattan_svg(reads_man, &reads_svg)?;
        logger.output(&format!("Read Manhattan plot written to: {}", reads_svg.display()));
    }
    Ok(())
}

fn cmd_assign(raw_args: &[String]) -> Result<(), String> {
    let args = normalize_args(raw_args);
    if args.is_empty() || args.iter().any(|a| a == "-h" || a == "--help") {
        print_assign_help();
        process::exit(0);
    }

    let mut pos = Vec::new();
    let mut input_spec = String::new();
    let mut sample_spec: Option<String> = None;
    let mut male_spec = String::new();
    let mut female_spec = String::new();
    let mut type_str = String::new();
    let mut sic = false;
    let mut prefix = "SEXmer".to_string();
    let mut k: Option<usize> = None;
    let mut threads = 4usize;
    let mut outdir = PathBuf::from(".");

    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "-i" | "--input" => input_spec = next_val(&args, &mut i, "--input")?,
            "-s" | "--sample" | "--samples" => {
                sample_spec = Some(next_val(&args, &mut i, "--sample")?);
            }
            "-m" | "--male" => male_spec = next_val(&args, &mut i, "--male")?,
            "-f" | "--female" => female_spec = next_val(&args, &mut i, "--female")?,
            "--sic" => sic = true,
            "--type" => type_str = next_val(&args, &mut i, "--type")?,
            "-p" | "--prefix" => prefix = next_val(&args, &mut i, "--prefix")?,
            "-k" | "--kmer" | "--kmer-size" => {
                k = Some(parse_usize_clean(&next_val(&args, &mut i, "--kmer")?, "--kmer")?);
            }
            "-t" | "--threads" => {
                threads = parse_usize_clean(&next_val(&args, &mut i, "--threads")?, "--threads")?;
            }
            "-o" | "--outdir" => outdir = expand_tilde(&next_val(&args, &mut i, "--outdir")?),
            other if other.starts_with('-') => {
                return Err(format!("Unknown option for assign: '{}'", other));
            }
            p => pos.push(expand_tilde(p)),
        }
        i += 1;
    }

    if pos.len() > 1 {
        return Err("At most one positional marker FASTA file is allowed".to_string());
    }
    if input_spec.is_empty() {
        return Err("-i/--input k-mer files not specified".to_string());
    }
    if type_str.is_empty() {
        return Err("--type (XY or ZW) not specified".to_string());
    }

    let sex_system = SexSystem::parse(&type_str)?;
    let inputs = parse_file_list(&input_spec)?;
    let sample_names = sample_spec.map(|s| {
        s.split(',')
            .map(|x| x.trim().to_string())
            .filter(|x| !x.is_empty())
            .collect::<Vec<_>>()
    });
    let known_male = if male_spec.is_empty() {
        Vec::new()
    } else {
        parse_file_list(&male_spec)?
    };
    let known_female = if female_spec.is_empty() {
        Vec::new()
    } else {
        parse_file_list(&female_spec)?
    };

    let logger = Logger::with_log_file(&outdir).map_err(|e| format!("Logger init failed: {}", e))?;
    let cfg = AssignConfig {
        markers: pos.into_iter().next(),
        inputs,
        sample_names,
        sex_system,
        sic,
        known_male,
        known_female,
        prefix,
        outdir,
        k,
        threads: threads.max(1),
    };
    run_assign(&cfg, &logger)?;
    Ok(())
}

fn main() {
    let argv: Vec<String> = std::env::args().collect();
    if argv.len() <= 1 {
        print_top_help();
        process::exit(0);
    }

    let cmd = argv[1].as_str();
    let rest = &argv[2..];

    let res = match cmd {
        "-h" | "--help" => {
            print_top_help();
            process::exit(0);
        }
        "-v" | "--version" => {
            println!("SEXmer {}", VERSION);
            process::exit(0);
        }
        "count" => cmd_count(rest),
        "scan" => cmd_scan(rest),
        "reads" => cmd_reads(rest),
        "map" => cmd_map(rest),
        "assign" => cmd_assign(rest),
        other => {
            eprintln!("[ERROR] Unknown module or option: {}", other);
            print_top_help();
            process::exit(2);
        }
    };

    if let Err(msg) = res {
        eprintln!("[ERROR] {}", msg);
        process::exit(1);
    }
}
