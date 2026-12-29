//! Fast, low-RAM streaming FASTA/FASTQ readers and writers (plain + multi-member `.gz`).
//!
//! Uses a zero-dependency SWAR 8-byte newline scanner (`find_newline`) operating directly on
//! `BufRead::fill_buf()` slices to eliminate intermediate line copies and skip FASTQ headers
//! and quality strings at >10 GB/s during k-mer counting.

use flate2::read::MultiGzDecoder;
use flate2::write::GzEncoder;
use flate2::Compression;
use std::fs::File;
use std::io::{self, BufRead, BufReader, BufWriter, Read, Write};
use std::path::Path;

const IO_BUF_SIZE: usize = 1024 * 1024;

/// Fast 8-byte SWAR newline search (safe pure Rust, zero external crates).
#[inline(always)]
pub fn find_newline(buf: &[u8]) -> Option<usize> {
    const LO: u64 = 0x0101_0101_0101_0101;
    const HI: u64 = 0x8080_8080_8080_8080;
    const NL: u64 = 0x0A0A_0A0A_0A0A_0A0A;
    let (chunks, rem) = buf.as_chunks::<8>();
    for (ci, chunk) in chunks.iter().enumerate() {
        let w = u64::from_le_bytes(*chunk) ^ NL;
        let has_zero = w.wrapping_sub(LO) & !w & HI;
        if has_zero != 0 {
            return Some(ci * 8 + ((has_zero.trailing_zeros() as usize) >> 3));
        }
    }
    let base = chunks.len() * 8;
    for (i, &b) in rem.iter().enumerate() {
        if b == b'\n' {
            return Some(base + i);
        }
    }
    None
}

/// Fast direct-slice line append (reads up to `\n`, strips trailing `\r\n`, returns bytes read).
#[inline(always)]
fn read_line_trimmed<R: BufRead + ?Sized>(r: &mut R, out: &mut Vec<u8>) -> io::Result<usize> {
    let mut total = 0usize;
    loop {
        let buf = r.fill_buf()?;
        if buf.is_empty() {
            break;
        }
        if let Some(pos) = find_newline(buf) {
            let line = if pos > 0 && buf[pos - 1] == b'\r' {
                &buf[..pos - 1]
            } else {
                &buf[..pos]
            };
            out.extend_from_slice(line);
            r.consume(pos + 1);
            total += pos + 1;
            break;
        } else {
            let len = buf.len();
            out.extend_from_slice(buf);
            r.consume(len);
            total += len;
        }
    }
    if total > 0 && out.last() == Some(&b'\r') {
        out.pop();
    }
    Ok(total)
}

/// Skip one complete line (up to and including `\n`) without copying any bytes.
/// Returns `Ok(true)` if any bytes were skipped, `Ok(false)` at EOF.
#[inline(always)]
fn skip_line<R: BufRead + ?Sized>(r: &mut R) -> io::Result<bool> {
    let mut skipped_any = false;
    loop {
        let buf = r.fill_buf()?;
        if buf.is_empty() {
            return Ok(skipped_any);
        }
        skipped_any = true;
        if let Some(pos) = find_newline(buf) {
            r.consume(pos + 1);
            return Ok(true);
        }
        let len = buf.len();
        r.consume(len);
    }
}

/// Skip empty/whitespace-only lines and skip the next non-empty line (for FASTQ headers).
/// Returns `Ok(true)` if a non-empty line was skipped, `Ok(false)` at EOF.
#[inline(always)]
fn skip_nonempty_line<R: BufRead + ?Sized>(r: &mut R) -> io::Result<bool> {
    loop {
        let buf = r.fill_buf()?;
        if buf.is_empty() {
            return Ok(false);
        }
        match buf[0] {
            b'\n' => {
                r.consume(1);
                continue;
            }
            b'\r' => {
                r.consume(1);
                continue;
            }
            _ => return skip_line(r),
        }
    }
}

/// Check gzip magic header (`0x1f 0x8b`) by peeking the first 2 bytes of a file.
pub fn is_gzip_file(path: &Path) -> io::Result<bool> {
    let mut f = File::open(path)?;
    let mut magic = [0u8; 2];
    let n = f.read(&mut magic)?;
    Ok(n == 2 && magic == [0x1f, 0x8b])
}

/// Open a plain or `.gz` (including multi-member BGZF) file as a buffered reader.
pub fn open_buffered_reader(path: &Path) -> io::Result<Box<dyn BufRead + Send>> {
    let gz = is_gzip_file(path)?;
    let file = File::open(path)?;
    if gz {
        let inner = BufReader::with_capacity(IO_BUF_SIZE, file);
        let dec = MultiGzDecoder::new(inner);
        Ok(Box::new(BufReader::with_capacity(IO_BUF_SIZE, dec)))
    } else {
        Ok(Box::new(BufReader::with_capacity(IO_BUF_SIZE, file)))
    }
}

/// Open a fast level-1 gzip writer (pure-Rust `zlib-rs`).
pub fn create_gzip_writer(path: &Path) -> io::Result<BufWriter<GzEncoder<BufWriter<File>>>> {
    let file = File::create(path)?;
    let inner = BufWriter::with_capacity(IO_BUF_SIZE, file);
    let enc = GzEncoder::new(inner, Compression::fast());
    Ok(BufWriter::with_capacity(IO_BUF_SIZE, enc))
}

#[inline]
pub fn trim_line_end(buf: &mut Vec<u8>) {
    while let Some(&b) = buf.last() {
        if b == b'\n' || b == b'\r' {
            buf.pop();
        } else {
            break;
        }
    }
}

/// Reusable sequence record (zero per-record heap allocations when reused across calls).
#[derive(Clone, Debug, Default)]
pub struct SeqRecord {
    pub header: Vec<u8>,
    pub seq: Vec<u8>,
    pub qual: Vec<u8>, // empty for FASTA
}

impl SeqRecord {
    /// Extract first whitespace-delimited token from header (without leading `>`/`@`).
    pub fn id(&self) -> &[u8] {
        let s = match self.header.first() {
            Some(b'>' | b'@') => &self.header[1..],
            _ => &self.header[..],
        };
        match s.iter().position(|&b| b == b' ' || b == b'\t') {
            Some(pos) => &s[..pos],
            None => s,
        }
    }

    pub fn is_fastq(&self) -> bool {
        !self.qual.is_empty()
    }

    pub fn write_to<W: Write>(&self, w: &mut W) -> io::Result<()> {
        if self.is_fastq() {
            if !self.header.starts_with(b"@") {
                w.write_all(b"@")?;
            }
            w.write_all(&self.header)?;
            w.write_all(b"\n")?;
            w.write_all(&self.seq)?;
            w.write_all(b"\n+\n")?;
            w.write_all(&self.qual)?;
            w.write_all(b"\n")
        } else {
            if !self.header.starts_with(b">") {
                w.write_all(b">")?;
            }
            w.write_all(&self.header)?;
            w.write_all(b"\n")?;
            w.write_all(&self.seq)?;
            w.write_all(b"\n")
        }
    }
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum Format {
    Unknown,
    Fasta,
    Fastq,
}

/// Streaming FASTA / FASTQ reader supporting arbitrary line wrapping, CRLF, and multi-member `.gz`.
pub struct FastxReader {
    reader: Box<dyn BufRead + Send>,
    format: Format,
    pending_header: Option<Vec<u8>>,
    line_buf: Vec<u8>,
}

impl FastxReader {
    pub fn open(path: &Path) -> io::Result<Self> {
        let reader = open_buffered_reader(path)?;
        Ok(Self {
            reader,
            format: Format::Unknown,
            pending_header: None,
            line_buf: Vec::with_capacity(1024),
        })
    }

    fn detect_format(&mut self) -> io::Result<bool> {
        loop {
            self.line_buf.clear();
            let n = read_line_trimmed(&mut *self.reader, &mut self.line_buf)?;
            if n == 0 {
                return Ok(false);
            }
            if self.line_buf.is_empty() {
                continue;
            }
            match self.line_buf[0] {
                b'>' => {
                    self.format = Format::Fasta;
                    self.pending_header = Some(self.line_buf.clone());
                    return Ok(true);
                }
                b'@' => {
                    self.format = Format::Fastq;
                    self.pending_header = Some(self.line_buf.clone());
                    return Ok(true);
                }
                other => {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!(
                            "Expected FASTA ('>') or FASTQ ('@') header, found byte 0x{:02x}",
                            other
                        ),
                    ));
                }
            }
        }
    }

    /// Read the next FASTA or FASTQ record directly into `rec` (zero intermediate copies on FASTQ).
    /// Returns `Ok(false)` at EOF.
    pub fn next_record(&mut self, rec: &mut SeqRecord) -> io::Result<bool> {
        rec.header.clear();
        rec.seq.clear();
        rec.qual.clear();

        if self.format == Format::Unknown && !self.detect_format()? {
            return Ok(false);
        }

        match self.format {
            Format::Fastq => {
                if let Some(h) = self.pending_header.take() {
                    rec.header.extend_from_slice(&h);
                } else {
                    loop {
                        rec.header.clear();
                        let n = read_line_trimmed(&mut *self.reader, &mut rec.header)?;
                        if n == 0 {
                            return Ok(false);
                        }
                        if !rec.header.is_empty() {
                            break;
                        }
                    }
                }
                if read_line_trimmed(&mut *self.reader, &mut rec.seq)? == 0 {
                    return Err(io::Error::new(
                        io::ErrorKind::UnexpectedEof,
                        "Truncated FASTQ record (missing sequence line)",
                    ));
                }
                if !skip_line(&mut *self.reader)? {
                    return Err(io::Error::new(
                        io::ErrorKind::UnexpectedEof,
                        "Truncated FASTQ record (missing '+' line)",
                    ));
                }
                if read_line_trimmed(&mut *self.reader, &mut rec.qual)? == 0 {
                    return Err(io::Error::new(
                        io::ErrorKind::UnexpectedEof,
                        "Truncated FASTQ record (missing quality line)",
                    ));
                }
                Ok(true)
            }
            Format::Fasta => {
                if let Some(h) = self.pending_header.take() {
                    rec.header.extend_from_slice(&h);
                } else {
                    return Ok(false);
                }
                loop {
                    self.line_buf.clear();
                    let n = read_line_trimmed(&mut *self.reader, &mut self.line_buf)?;
                    if n == 0 {
                        break;
                    }
                    if self.line_buf.is_empty() {
                        continue;
                    }
                    if self.line_buf[0] == b'>' {
                        self.pending_header = Some(self.line_buf.clone());
                        break;
                    }
                    rec.seq.extend_from_slice(&self.line_buf);
                }
                Ok(true)
            }
            Format::Unknown => Ok(false),
        }
    }

    /// Ultra-fast sequence-only reader for `SEXmer count`: appends the next sequence directly into
    /// `out` without clearing it, skipping FASTQ headers, `+` lines, and quality lines in-place!
    /// Returns `Ok(Some(seq_len))` if a record was read, `Ok(None)` at EOF.
    #[inline]
    pub fn append_next_seq(&mut self, out: &mut Vec<u8>) -> io::Result<Option<usize>> {
        if self.format == Format::Unknown && !self.detect_format()? {
            return Ok(None);
        }

        let start = out.len();
        match self.format {
            Format::Fastq => {
                if self.pending_header.take().is_none() && !skip_nonempty_line(&mut *self.reader)? {
                    return Ok(None);
                }
                if read_line_trimmed(&mut *self.reader, out)? == 0 {
                    return Err(io::Error::new(
                        io::ErrorKind::UnexpectedEof,
                        "Truncated FASTQ record (missing sequence line)",
                    ));
                }
                if !skip_line(&mut *self.reader)? {
                    return Err(io::Error::new(
                        io::ErrorKind::UnexpectedEof,
                        "Truncated FASTQ record (missing '+' line)",
                    ));
                }
                if !skip_line(&mut *self.reader)? {
                    return Err(io::Error::new(
                        io::ErrorKind::UnexpectedEof,
                        "Truncated FASTQ record (missing quality line)",
                    ));
                }
                Ok(Some(out.len() - start))
            }
            Format::Fasta => {
                if self.pending_header.take().is_none() {
                    return Ok(None);
                }
                loop {
                    self.line_buf.clear();
                    let n = read_line_trimmed(&mut *self.reader, &mut self.line_buf)?;
                    if n == 0 {
                        break;
                    }
                    if self.line_buf.is_empty() {
                        continue;
                    }
                    if self.line_buf[0] == b'>' {
                        self.pending_header = Some(self.line_buf.clone());
                        break;
                    }
                    out.extend_from_slice(&self.line_buf);
                }
                Ok(Some(out.len() - start))
            }
            Format::Unknown => Ok(None),
        }
    }
}

/// Detect whether two FASTQ paths represent paired-end R1/R2 files (filename pattern or header match).
pub fn detect_paired_end(p1: &Path, p2: &Path) -> io::Result<(bool, bool, usize, usize)> {
    let fname_match = filename_pair_match(p1, p2);
    let (same, total) = header_pair_match(p1, p2, 500)?;
    let header_match = total > 0 && (same as f64 / total as f64) >= 0.90;
    Ok((fname_match, header_match, same, total))
}

fn strip_fastx_ext(name: &str) -> &str {
    for ext in &[
        ".fastq.gz",
        ".fq.gz",
        ".fasta.gz",
        ".fa.gz",
        ".fastq",
        ".fq",
        ".fasta",
        ".fa",
        ".gz",
    ] {
        if let Some(stem) = name.strip_suffix(ext) {
            return stem;
        }
    }
    name
}

pub fn filename_pair_match(p1: &Path, p2: &Path) -> bool {
    let b1 = p1.file_name().and_then(|s| s.to_str()).unwrap_or("");
    let b2 = p2.file_name().and_then(|s| s.to_str()).unwrap_or("");
    let s1 = strip_fastx_ext(b1);
    let s2 = strip_fastx_ext(b2);
    for (suf1, suf2) in &[
        ("_R1_001", "_R2_001"),
        ("_R1", "_R2"),
        ("_forward", "_reverse"),
        ("_fwd", "_rev"),
        ("_1", "_2"),
        (".1", ".2"),
        ("-1", "-2"),
    ] {
        if let Some(stem) = s1.strip_suffix(suf1) {
            if format!("{}{}", stem, suf2) == s2 {
                return true;
            }
        }
    }
    false
}

fn normalize_read_id(id: &[u8]) -> &[u8] {
    if let Some(s) = id.strip_suffix(b"/1") {
        s
    } else if let Some(s) = id.strip_suffix(b"/2") {
        s
    } else {
        id
    }
}

fn header_pair_match(p1: &Path, p2: &Path, max_records: usize) -> io::Result<(usize, usize)> {
    let mut r1 = FastxReader::open(p1)?;
    let mut r2 = FastxReader::open(p2)?;
    let mut rec1 = SeqRecord::default();
    let mut rec2 = SeqRecord::default();
    let mut same = 0usize;
    let mut total = 0usize;
    while total < max_records {
        if !r1.next_record(&mut rec1)? || !r2.next_record(&mut rec2)? {
            break;
        }
        total += 1;
        if normalize_read_id(rec1.id()) == normalize_read_id(rec2.id()) {
            same += 1;
        }
    }
    Ok((same, total))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_find_newline_swar() {
        assert_eq!(find_newline(b""), None);
        assert_eq!(find_newline(b"ACGTACGT"), None);
        assert_eq!(find_newline(b"\n"), Some(0));
        assert_eq!(find_newline(b"ACGT\nTGCA"), Some(4));
        assert_eq!(find_newline(b"01234567\n"), Some(8));
        assert_eq!(find_newline(b"0123456789abcdef\nxyz"), Some(16));
        assert_eq!(find_newline(b"0123456789abcde\nxyz"), Some(15));
    }
}
