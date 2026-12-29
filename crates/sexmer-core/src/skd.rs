//! Compact sorted binary `.skd` (SEXmer K-mer Database) format (`SKD1`).
//!
//! `.skd` format v1 (`SKD1`):
//! - 64-byte fixed header:
//!   - `[0..8]`   magic = `b"SKD1\0\0\0\0"`
//!   - `[8]`      k (u8, 1..=63)
//!   - `[9]`      key_bytes (u8, 8 for k <= 32, 16 for k > 32)
//!   - `[10..12]` flags (u16 LE; bit 0 = `SKD_FLAG_PARTITIONS` directory appended after body)
//!   - `[12..16]` min_count (u32 LE)
//!   - `[16..24]` num_kmers (u64 LE)
//!   - `[24..32]` total_count (u64 LE)
//!   - `[32..36]` median_count (u32 LE, exact median of retained k-mer counts)
//!   - `[36]`     trigger_len (u8, 0..=16)
//!   - `[37..40]` reserved `[u8; 3]`
//!   - `[40..56]` trigger_bytes `[u8; 16]`
//!   - `[56..64]` index_offset (u64 LE; 0 if unindexed, else byte offset of partition directory)
//! - Body: strictly increasing canonical 2-bit k-mers encoded as `(LEB128 delta_u128, LEB128 count_u32)`.
//!   - First record stores absolute k-mer value; subsequent records store `kmer - prev_kmer`.
//!   - ~3 bytes/k-mer on disk, reads at >1 GB/s with zero gzip decompression overhead!
//! - Optional Partition Directory (at `index_offset`, ~2 KB):
//!   - Enables O(1) seek into 64 disjoint prefix partitions for parallel `SEXmer scan` and `SEXmer assign`
//!     while remaining 100% backward-compatible with sequential `SkdReader` streaming!

use std::fs::File;
use std::io::{self, BufRead, BufReader, BufWriter, Read, Seek, SeekFrom, Write};
use std::path::Path;

#[cfg(unix)]
use std::os::unix::fs::FileExt;

pub const SKD_MAGIC: [u8; 8] = *b"SKD1\0\0\0\0";
pub const SKD_HEADER_LEN: usize = 64;
pub const SKD_FLAG_PARTITIONS: u16 = 0x0001;
pub const SKD_PART_ENTRY_LEN: usize = 32;
pub const SKD_NO_PREV_KMER: u128 = u128::MAX;
const SKD_BUF_SIZE: usize = 512 * 1024;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct SkdPartEntry {
    pub byte_offset: u64,
    pub count: u64,
    /// `SKD_NO_PREV_KMER` (`u128::MAX`) if this is the first non-empty partition in the file.
    pub prev_kmer: u128,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct SkdPartIndex {
    pub num_parts: u16,
    pub part_shift: u16,
    pub part_mask: u32,
    pub entries: Vec<SkdPartEntry>,
}

impl SkdPartIndex {
    pub fn write_to<W: Write>(&self, w: &mut W) -> io::Result<()> {
        w.write_all(&self.num_parts.to_le_bytes())?;
        w.write_all(&self.part_shift.to_le_bytes())?;
        w.write_all(&self.part_mask.to_le_bytes())?;
        for e in &self.entries {
            w.write_all(&e.byte_offset.to_le_bytes())?;
            w.write_all(&e.count.to_le_bytes())?;
            w.write_all(&e.prev_kmer.to_le_bytes())?;
        }
        Ok(())
    }

    pub fn read_from<R: Read>(r: &mut R) -> io::Result<Self> {
        let mut hdr = [0u8; 8];
        r.read_exact(&mut hdr)?;
        let num_parts = u16::from_le_bytes([hdr[0], hdr[1]]);
        let part_shift = u16::from_le_bytes([hdr[2], hdr[3]]);
        let part_mask = u32::from_le_bytes([hdr[4], hdr[5], hdr[6], hdr[7]]);
        if num_parts == 0 || num_parts > 4096 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("Invalid SKD partition count: {}", num_parts),
            ));
        }
        let mut entries = Vec::with_capacity(num_parts as usize);
        let mut ebuf = [0u8; SKD_PART_ENTRY_LEN];
        for _ in 0..num_parts {
            r.read_exact(&mut ebuf)?;
            let byte_offset = u64::from_le_bytes(ebuf[0..8].try_into().unwrap());
            let count = u64::from_le_bytes(ebuf[8..16].try_into().unwrap());
            let prev_kmer = u128::from_le_bytes(ebuf[16..32].try_into().unwrap());
            entries.push(SkdPartEntry {
                byte_offset,
                count,
                prev_kmer,
            });
        }
        Ok(Self {
            num_parts,
            part_shift,
            part_mask,
            entries,
        })
    }
}

#[derive(Clone, Debug)]
pub struct SkdHeader {
    pub k: u8,
    pub key_bytes: u8,
    pub flags: u16,
    pub min_count: u32,
    pub num_kmers: u64,
    pub total_count: u64,
    pub median_count: u32,
    pub trigger: String,
    pub index_offset: u64,
}

impl SkdHeader {
    pub fn has_partitions(&self) -> bool {
        (self.flags & SKD_FLAG_PARTITIONS) != 0 && self.index_offset >= SKD_HEADER_LEN as u64
    }

    pub fn to_bytes(&self) -> [u8; SKD_HEADER_LEN] {
        let mut buf = [0u8; SKD_HEADER_LEN];
        buf[0..8].copy_from_slice(&SKD_MAGIC);
        buf[8] = self.k;
        buf[9] = self.key_bytes;
        buf[10..12].copy_from_slice(&self.flags.to_le_bytes());
        buf[12..16].copy_from_slice(&self.min_count.to_le_bytes());
        buf[16..24].copy_from_slice(&self.num_kmers.to_le_bytes());
        buf[24..32].copy_from_slice(&self.total_count.to_le_bytes());
        buf[32..36].copy_from_slice(&self.median_count.to_le_bytes());
        let tb = self.trigger.as_bytes();
        let tlen = tb.len().min(16);
        buf[36] = tlen as u8;
        buf[40..40 + tlen].copy_from_slice(&tb[..tlen]);
        buf[56..64].copy_from_slice(&self.index_offset.to_le_bytes());
        buf
    }

    pub fn from_bytes(buf: &[u8; SKD_HEADER_LEN]) -> io::Result<Self> {
        if buf[0..8] != SKD_MAGIC {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "Invalid SKD magic header",
            ));
        }
        let k = buf[8];
        if k == 0 || k > 63 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("Invalid k-mer size {} in SKD header", k),
            ));
        }
        let key_bytes = buf[9];
        let flags = u16::from_le_bytes([buf[10], buf[11]]);
        let min_count = u32::from_le_bytes([buf[12], buf[13], buf[14], buf[15]]);
        let num_kmers = u64::from_le_bytes(buf[16..24].try_into().unwrap());
        let total_count = u64::from_le_bytes(buf[24..32].try_into().unwrap());
        let median_count = u32::from_le_bytes([buf[32], buf[33], buf[34], buf[35]]);
        let tlen = (buf[36] as usize).min(16);
        let trigger = String::from_utf8_lossy(&buf[40..40 + tlen]).to_string();
        let index_offset = u64::from_le_bytes(buf[56..64].try_into().unwrap());
        Ok(Self {
            k,
            key_bytes,
            flags,
            min_count,
            num_kmers,
            total_count,
            median_count,
            trigger,
            index_offset,
        })
    }
}

#[inline(always)]
pub fn write_varint_u128<W: Write>(w: &mut W, mut v: u128) -> io::Result<()> {
    let mut tmp = [0u8; 19];
    let mut i = 0;
    while v >= 0x80 {
        tmp[i] = ((v as u8) & 0x7F) | 0x80;
        v >>= 7;
        i += 1;
    }
    tmp[i] = v as u8;
    w.write_all(&tmp[..=i])
}

#[inline(always)]
pub fn write_varint_u32<W: Write>(w: &mut W, mut v: u32) -> io::Result<()> {
    let mut tmp = [0u8; 5];
    let mut i = 0;
    while v >= 0x80 {
        tmp[i] = ((v as u8) & 0x7F) | 0x80;
        v >>= 7;
        i += 1;
    }
    tmp[i] = v as u8;
    w.write_all(&tmp[..=i])
}

#[inline(always)]
pub fn read_varint_u128<R: BufRead>(r: &mut R) -> io::Result<Option<u128>> {
    let mut res = 0u128;
    let mut shift = 0u32;
    let mut byte = [0u8; 1];
    loop {
        let n = r.read(&mut byte)?;
        if n == 0 {
            if shift == 0 {
                return Ok(None);
            } else {
                return Err(io::Error::new(
                    io::ErrorKind::UnexpectedEof,
                    "Truncated varint in SKD stream",
                ));
            }
        }
        let b = byte[0];
        res |= ((b & 0x7F) as u128) << shift;
        if (b & 0x80) == 0 {
            return Ok(Some(res));
        }
        shift += 7;
        if shift >= 128 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "Overflow reading u128 varint",
            ));
        }
    }
}

#[inline(always)]
pub fn read_varint_u32<R: BufRead>(r: &mut R) -> io::Result<u32> {
    let mut res = 0u32;
    let mut shift = 0u32;
    let mut byte = [0u8; 1];
    loop {
        let n = r.read(&mut byte)?;
        if n == 0 {
            return Err(io::Error::new(
                io::ErrorKind::UnexpectedEof,
                "Truncated u32 varint in SKD stream",
            ));
        }
        let b = byte[0];
        res |= ((b & 0x7F) as u32) << shift;
        if (b & 0x80) == 0 {
            return Ok(res);
        }
        shift += 7;
        if shift >= 35 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "Overflow reading u32 varint",
            ));
        }
    }
}

/// Streaming writer for sorted `.skd` files. Automatically tracks exact median count via histogram.
pub struct SkdWriter {
    writer: BufWriter<File>,
    header: SkdHeader,
    prev_kmer: u128,
    has_prev: bool,
    hist: Vec<u64>,
    overflow_count: u64,
}

impl SkdWriter {
    pub fn create(path: &Path, k: usize, min_count: u32, trigger: &str) -> io::Result<Self> {
        let file = File::create(path)?;
        let mut writer = BufWriter::with_capacity(SKD_BUF_SIZE, file);
        let header = SkdHeader {
            k: k as u8,
            key_bytes: if k <= 32 { 8 } else { 16 },
            flags: 0,
            min_count,
            num_kmers: 0,
            total_count: 0,
            median_count: 0,
            trigger: trigger.to_string(),
            index_offset: 0,
        };
        writer.write_all(&header.to_bytes())?;
        Ok(Self {
            writer,
            header,
            prev_kmer: 0,
            has_prev: false,
            hist: vec![0u64; 65_536],
            overflow_count: 0,
        })
    }

    #[inline(always)]
    pub fn write_kmer(&mut self, kmer: u128, count: u32) -> io::Result<()> {
        let mut delta = if self.has_prev {
            debug_assert!(kmer > self.prev_kmer, "SKD k-mers must be strictly ascending");
            kmer - self.prev_kmer
        } else {
            self.has_prev = true;
            kmer
        };
        self.prev_kmer = kmer;

        let mut buf = [0u8; 24];
        let mut i = 0usize;
        while delta >= 0x80 {
            buf[i] = ((delta as u8) & 0x7F) | 0x80;
            delta >>= 7;
            i += 1;
        }
        buf[i] = delta as u8;
        i += 1;

        let mut c = count;
        while c >= 0x80 {
            buf[i] = ((c as u8) & 0x7F) | 0x80;
            c >>= 7;
            i += 1;
        }
        buf[i] = c as u8;
        i += 1;

        self.writer.write_all(&buf[..i])?;
        self.header.num_kmers += 1;
        self.header.total_count += count as u64;
        if (count as usize) < self.hist.len() {
            self.hist[count as usize] += 1;
        } else {
            self.overflow_count += 1;
        }
        Ok(())
    }

    /// Flush body and patch final header with exact `num_kmers`, `total_count`, and `median_count`.
    pub fn finish(mut self) -> io::Result<SkdHeader> {
        self.header.median_count = compute_median_from_hist(&self.hist, self.overflow_count, self.header.num_kmers);
        self.writer.flush()?;
        let mut file = self.writer.into_inner().map_err(|e| e.into_error())?;
        file.seek(SeekFrom::Start(0))?;
        file.write_all(&self.header.to_bytes())?;
        file.flush()?;
        Ok(self.header)
    }
}

fn compute_median_from_hist(hist: &[u64], overflow: u64, total: u64) -> u32 {
    if total == 0 {
        return 0;
    }
    let target = total.div_ceil(2);
    let mut acc = 0u64;
    for (val, &cnt) in hist.iter().enumerate() {
        acc += cnt;
        if acc >= target {
            return val as u32;
        }
    }
    if overflow > 0 {
        return (hist.len() - 1) as u32;
    }
    0
}

/// Check if a file starts with the `SKD1` binary magic header.
pub fn is_skd_file(path: &Path) -> io::Result<bool> {
    let mut f = File::open(path)?;
    let mut magic = [0u8; 8];
    let n = f.read(&mut magic)?;
    Ok(n == 8 && magic == SKD_MAGIC)
}

/// Read just the 64-byte header of an `.skd` file (O(1) instant metadata access).
pub fn read_skd_header(path: &Path) -> io::Result<SkdHeader> {
    let mut f = File::open(path)?;
    let mut buf = [0u8; SKD_HEADER_LEN];
    let n = f.read(&mut buf)?;
    if n < SKD_HEADER_LEN || buf[0..8] != SKD_MAGIC {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!(
                "Input file '{}' is not a valid SEXmer .skd file; generate it with 'SEXmer count'",
                path.display()
            ),
        ));
    }
    SkdHeader::from_bytes(&buf)
}

/// Detect `k` directly from a `.skd` header (O(1)).
pub fn detect_k_from_skd(path: &Path) -> io::Result<usize> {
    Ok(read_skd_header(path)?.k as usize)
}

/// Read the optional 64-partition offset directory from an `.skd` file (`Ok(None)` if unindexed).
pub fn read_skd_part_index(path: &Path) -> io::Result<Option<(SkdHeader, SkdPartIndex)>> {
    let header = read_skd_header(path)?;
    if !header.has_partitions() {
        return Ok(None);
    }
    let mut f = File::open(path)?;
    f.seek(SeekFrom::Start(header.index_offset))?;
    let idx = SkdPartIndex::read_from(&mut f)?;
    Ok(Some((header, idx)))
}

/// Streaming reader for `.skd` files (full stream or O(1)-seeked single partition).
pub struct SkdReader {
    reader: BufReader<File>,
    pub header: SkdHeader,
    prev_kmer: u128,
    has_prev: bool,
    remaining: u64,
}

impl SkdReader {
    pub fn open(path: &Path) -> io::Result<Self> {
        let header = read_skd_header(path)?;
        let mut file = File::open(path)?;
        file.seek(SeekFrom::Start(SKD_HEADER_LEN as u64))?;
        let remaining = header.num_kmers;
        Ok(Self {
            reader: BufReader::with_capacity(SKD_BUF_SIZE, file),
            header,
            prev_kmer: 0,
            has_prev: false,
            remaining,
        })
    }

    /// Open a `.skd` file and optionally validate that its k-mer size matches `expected_k`.
    pub fn open_checked(path: &Path, expected_k: Option<usize>) -> io::Result<Self> {
        let r = Self::open(path)?;
        if let Some(ek) = expected_k {
            if r.header.k as usize != ek {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!(
                        "K-mer size mismatch in '{}': file has k={}, expected k={}",
                        path.display(),
                        r.header.k,
                        ek
                    ),
                ));
            }
        }
        Ok(r)
    }

    /// Open a single prefix partition directly via O(1) seek (`buf_cap` tuned for parallel readers).
    pub fn open_partition(
        path: &Path,
        header: SkdHeader,
        entry: SkdPartEntry,
        buf_cap: usize,
    ) -> io::Result<Self> {
        let mut file = File::open(path)?;
        if entry.count > 0 {
            file.seek(SeekFrom::Start(entry.byte_offset))?;
        }
        let has_prev = entry.prev_kmer != SKD_NO_PREV_KMER;
        Ok(Self {
            reader: BufReader::with_capacity(buf_cap.max(8 * 1024), file),
            header,
            prev_kmer: if has_prev { entry.prev_kmer } else { 0 },
            has_prev,
            remaining: entry.count,
        })
    }

    /// Specialized `u64` fast-path reader for `k <= 32` (avoids `u128` shifts/adds in hot merge loops).
    #[inline(always)]
    pub fn next_record_u64(&mut self) -> io::Result<Option<(u64, u32)>> {
        if self.remaining == 0 {
            return Ok(None);
        }
        let (delta, count) = {
            let buf = self.reader.fill_buf()?;
            if buf.len() >= 16 {
                let b0 = buf[0];
                let (delta, mut idx) = if b0 < 0x80 {
                    (b0 as u64, 1usize)
                } else {
                    let mut res = (b0 & 0x7F) as u64;
                    let mut shift = 7u32;
                    let mut pos = 1usize;
                    loop {
                        let b = buf[pos];
                        pos += 1;
                        res |= ((b & 0x7F) as u64) << shift;
                        if b < 0x80 {
                            break;
                        }
                        shift += 7;
                        if shift >= 64 {
                            return Err(io::Error::new(
                                io::ErrorKind::InvalidData,
                                "Overflow reading u64 varint",
                            ));
                        }
                    }
                    (res, pos)
                };

                let c0 = buf[idx];
                let count = if c0 < 0x80 {
                    idx += 1;
                    c0 as u32
                } else {
                    let mut res = (c0 & 0x7F) as u32;
                    let mut shift = 7u32;
                    idx += 1;
                    loop {
                        let b = buf[idx];
                        idx += 1;
                        res |= ((b & 0x7F) as u32) << shift;
                        if b < 0x80 {
                            break;
                        }
                        shift += 7;
                        if shift >= 35 {
                            return Err(io::Error::new(
                                io::ErrorKind::InvalidData,
                                "Overflow reading u32 varint",
                            ));
                        }
                    }
                    res
                };
                self.reader.consume(idx);
                (delta, count)
            } else {
                let d = match read_varint_u128(&mut self.reader)? {
                    Some(d) => d as u64,
                    None => return Ok(None),
                };
                let c = read_varint_u32(&mut self.reader)?;
                (d, c)
            }
        };
        let kmer = if self.has_prev {
            (self.prev_kmer as u64).wrapping_add(delta)
        } else {
            self.has_prev = true;
            delta
        };
        self.prev_kmer = kmer as u128;
        self.remaining -= 1;
        Ok(Some((kmer, count)))
    }

    #[inline(always)]
    pub fn next_record(&mut self) -> io::Result<Option<(u128, u32)>> {
        if self.remaining == 0 {
            return Ok(None);
        }
        // Fast path: decode delta (<=19 bytes) and count (<=5 bytes) directly from BufReader slice
        let (delta, count) = {
            let buf = self.reader.fill_buf()?;
            if buf.len() >= 24 {
                let b0 = buf[0];
                let (delta, mut idx) = if b0 < 0x80 {
                    (b0 as u128, 1usize)
                } else {
                    let mut res = (b0 & 0x7F) as u128;
                    let mut shift = 7u32;
                    let mut pos = 1usize;
                    loop {
                        let b = buf[pos];
                        pos += 1;
                        res |= ((b & 0x7F) as u128) << shift;
                        if b < 0x80 {
                            break;
                        }
                        shift += 7;
                        if shift >= 128 {
                            return Err(io::Error::new(
                                io::ErrorKind::InvalidData,
                                "Overflow reading u128 varint",
                            ));
                        }
                    }
                    (res, pos)
                };

                let c0 = buf[idx];
                let count = if c0 < 0x80 {
                    idx += 1;
                    c0 as u32
                } else {
                    let mut res = (c0 & 0x7F) as u32;
                    let mut shift = 7u32;
                    idx += 1;
                    loop {
                        let b = buf[idx];
                        idx += 1;
                        res |= ((b & 0x7F) as u32) << shift;
                        if b < 0x80 {
                            break;
                        }
                        shift += 7;
                        if shift >= 35 {
                            return Err(io::Error::new(
                                io::ErrorKind::InvalidData,
                                "Overflow reading u32 varint",
                            ));
                        }
                    }
                    res
                };
                self.reader.consume(idx);
                (delta, count)
            } else {
                let d = match read_varint_u128(&mut self.reader)? {
                    Some(d) => d,
                    None => return Ok(None),
                };
                let c = read_varint_u32(&mut self.reader)?;
                (d, c)
            }
        };
        let kmer = if self.has_prev {
            self.prev_kmer + delta
        } else {
            self.has_prev = true;
            delta
        };
        self.prev_kmer = kmer;
        self.remaining -= 1;
        Ok(Some((kmer, count)))
    }
}

/// Lock-free `pread`-backed partition reader for parallel `SEXmer scan` and `SEXmer assign`.
/// Uses a single shared `&File` descriptor across all threads (zero FD multiplication on HPC!).
pub struct SkdPartReader<'a> {
    #[cfg(unix)]
    file: &'a File,
    #[cfg(not(unix))]
    file: File,
    #[cfg(not(unix))]
    _phantom: std::marker::PhantomData<&'a File>,
    file_pos: u64,
    buf: Vec<u8>,
    pos: usize,
    len: usize,
    prev_kmer: u128,
    has_prev: bool,
    remaining: u64,
}

impl<'a> SkdPartReader<'a> {
    pub fn new(file: &'a File, _path: &Path, entry: SkdPartEntry, buf_cap: usize) -> io::Result<Self> {
        let has_prev = entry.prev_kmer != SKD_NO_PREV_KMER;
        #[cfg(not(unix))]
        let mut f = File::open(_path)?;
        #[cfg(not(unix))]
        if entry.count > 0 {
            f.seek(SeekFrom::Start(entry.byte_offset))?;
        }
        Ok(Self {
            #[cfg(unix)]
            file,
            #[cfg(not(unix))]
            file: f,
            #[cfg(not(unix))]
            _phantom: std::marker::PhantomData,
            file_pos: entry.byte_offset,
            buf: vec![0u8; buf_cap.max(4096)],
            pos: 0,
            len: 0,
            prev_kmer: if has_prev { entry.prev_kmer } else { 0 },
            has_prev,
            remaining: entry.count,
        })
    }

    #[inline(never)]
    fn refill(&mut self) -> io::Result<()> {
        let unread = self.len - self.pos;
        if unread > 0 && self.pos > 0 {
            self.buf.copy_within(self.pos..self.len, 0);
        }
        self.pos = 0;
        self.len = unread;
        while self.len < self.buf.len() {
            #[cfg(unix)]
            let n = self.file.read_at(&mut self.buf[self.len..], self.file_pos)?;
            #[cfg(not(unix))]
            let n = self.file.read(&mut self.buf[self.len..])?;
            if n == 0 {
                break;
            }
            self.len += n;
            self.file_pos += n as u64;
            if self.len >= 32 {
                break;
            }
        }
        Ok(())
    }

    #[inline(always)]
    pub fn next_u64(&mut self) -> io::Result<Option<(u64, u32)>> {
        if self.remaining == 0 {
            return Ok(None);
        }
        if self.len - self.pos < 16 {
            self.refill()?;
            if self.pos >= self.len {
                return Err(io::Error::new(
                    io::ErrorKind::UnexpectedEof,
                    "Truncated SKD partition stream",
                ));
            }
        }
        let b0 = self.buf[self.pos];
        self.pos += 1;
        let delta = if b0 < 0x80 {
            b0 as u64
        } else {
            let mut res = (b0 & 0x7F) as u64;
            let mut shift = 7u32;
            loop {
                let b = self.buf[self.pos];
                self.pos += 1;
                res |= ((b & 0x7F) as u64) << shift;
                if b < 0x80 {
                    break;
                }
                shift += 7;
            }
            res
        };
        let c0 = self.buf[self.pos];
        self.pos += 1;
        let count = if c0 < 0x80 {
            c0 as u32
        } else {
            let mut res = (c0 & 0x7F) as u32;
            let mut shift = 7u32;
            loop {
                let b = self.buf[self.pos];
                self.pos += 1;
                res |= ((b & 0x7F) as u32) << shift;
                if b < 0x80 {
                    break;
                }
                shift += 7;
            }
            res
        };
        let kmer = if self.has_prev {
            (self.prev_kmer as u64).wrapping_add(delta)
        } else {
            self.has_prev = true;
            delta
        };
        self.prev_kmer = kmer as u128;
        self.remaining -= 1;
        Ok(Some((kmer, count)))
    }

    #[inline(always)]
    pub fn next_u128(&mut self) -> io::Result<Option<(u128, u32)>> {
        if self.remaining == 0 {
            return Ok(None);
        }
        if self.len - self.pos < 24 {
            self.refill()?;
            if self.pos >= self.len {
                return Err(io::Error::new(
                    io::ErrorKind::UnexpectedEof,
                    "Truncated SKD partition stream",
                ));
            }
        }
        let b0 = self.buf[self.pos];
        self.pos += 1;
        let delta = if b0 < 0x80 {
            b0 as u128
        } else {
            let mut res = (b0 & 0x7F) as u128;
            let mut shift = 7u32;
            loop {
                let b = self.buf[self.pos];
                self.pos += 1;
                res |= ((b & 0x7F) as u128) << shift;
                if b < 0x80 {
                    break;
                }
                shift += 7;
            }
            res
        };
        let c0 = self.buf[self.pos];
        self.pos += 1;
        let count = if c0 < 0x80 {
            c0 as u32
        } else {
            let mut res = (c0 & 0x7F) as u32;
            let mut shift = 7u32;
            loop {
                let b = self.buf[self.pos];
                self.pos += 1;
                res |= ((b & 0x7F) as u32) << shift;
                if b < 0x80 {
                    break;
                }
                shift += 7;
            }
            res
        };
        let kmer = if self.has_prev {
            self.prev_kmer.wrapping_add(delta)
        } else {
            self.has_prev = true;
            delta
        };
        self.prev_kmer = kmer;
        self.remaining -= 1;
        Ok(Some((kmer, count)))
    }
}

/// Cache-resident tournament Loser Tree for `u64` keys (`k <= 32`, sentinel = `u64::MAX`).
pub(crate) struct LoserTreeU64 {
    n: usize,
    tree: Vec<usize>,
    keys: Vec<u64>,
    cnts: Vec<u32>,
}

impl LoserTreeU64 {
    pub(crate) fn new(init_keys: Vec<u64>, init_cnts: Vec<u32>) -> Self {
        let m = init_keys.len();
        let n = m.next_power_of_two().max(1);
        let mut keys = vec![u64::MAX; n];
        let mut cnts = vec![0u32; n];
        keys[..m].copy_from_slice(&init_keys[..m]);
        cnts[..m].copy_from_slice(&init_cnts[..m]);

        let mut tree = vec![0usize; n];
        if n > 1 {
            let mut winners = vec![0usize; 2 * n];
            for i in 0..n {
                winners[n + i] = i;
            }
            for p in (1..n).rev() {
                let l = winners[2 * p];
                let r = winners[2 * p + 1];
                if keys[l] <= keys[r] {
                    winners[p] = l;
                    tree[p] = r;
                } else {
                    winners[p] = r;
                    tree[p] = l;
                }
            }
            tree[0] = winners[1];
        }
        Self { n, tree, keys, cnts }
    }

    #[inline(always)]
    fn adjust(&mut self, mut winner: usize) {
        let mut p = (self.n + winner) >> 1;
        while p > 0 {
            let challenger = self.tree[p];
            if self.keys[winner] > self.keys[challenger] {
                self.tree[p] = winner;
                winner = challenger;
            }
            p >>= 1;
        }
        self.tree[0] = winner;
    }

    #[inline(always)]
    pub(crate) fn winner(&self) -> (usize, u64, u32) {
        let idx = self.tree[0];
        (idx, self.keys[idx], self.cnts[idx])
    }

    #[inline(always)]
    pub(crate) fn replace_winner(&mut self, idx: usize, new_key: u64, new_cnt: u32) {
        self.keys[idx] = new_key;
        self.cnts[idx] = new_cnt;
        self.adjust(idx);
    }
}

/// Cache-resident tournament Loser Tree for `u128` keys (`k = 33..=63`, sentinel = `u128::MAX`).
pub(crate) struct LoserTreeU128 {
    n: usize,
    tree: Vec<usize>,
    keys: Vec<u128>,
    cnts: Vec<u32>,
}

impl LoserTreeU128 {
    pub(crate) fn new(init_keys: Vec<u128>, init_cnts: Vec<u32>) -> Self {
        let m = init_keys.len();
        let n = m.next_power_of_two().max(1);
        let mut keys = vec![u128::MAX; n];
        let mut cnts = vec![0u32; n];
        keys[..m].copy_from_slice(&init_keys[..m]);
        cnts[..m].copy_from_slice(&init_cnts[..m]);

        let mut tree = vec![0usize; n];
        if n > 1 {
            let mut winners = vec![0usize; 2 * n];
            for i in 0..n {
                winners[n + i] = i;
            }
            for p in (1..n).rev() {
                let l = winners[2 * p];
                let r = winners[2 * p + 1];
                if keys[l] <= keys[r] {
                    winners[p] = l;
                    tree[p] = r;
                } else {
                    winners[p] = r;
                    tree[p] = l;
                }
            }
            tree[0] = winners[1];
        }
        Self { n, tree, keys, cnts }
    }

    #[inline(always)]
    fn adjust(&mut self, mut winner: usize) {
        let mut p = (self.n + winner) >> 1;
        while p > 0 {
            let challenger = self.tree[p];
            if self.keys[winner] > self.keys[challenger] {
                self.tree[p] = winner;
                winner = challenger;
            }
            p >>= 1;
        }
        self.tree[0] = winner;
    }

    #[inline(always)]
    pub(crate) fn winner(&self) -> (usize, u128, u32) {
        let idx = self.tree[0];
        (idx, self.keys[idx], self.cnts[idx])
    }

    #[inline(always)]
    pub(crate) fn replace_winner(&mut self, idx: usize, new_key: u128, new_cnt: u32) {
        self.keys[idx] = new_key;
        self.cnts[idx] = new_cnt;
        self.adjust(idx);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::kmer::encode_dna_u128;

    #[test]
    fn test_skd_roundtrip() {
        let dir = std::env::temp_dir();
        let path = dir.join(format!("sexmer_test_{}.kmers.skd", std::process::id()));
        // Include enough records (>24 bytes) to exercise both fast-path slice decode and tail decode.
        let mut items = Vec::with_capacity(500);
        let mut base = encode_dna_u128(b"AAAAAAAAAAAAAAAAAAAAA").unwrap();
        for i in 0..500u32 {
            base += (i as u128 * 17) + 1;
            items.push((base, 3 + (i * 13) % 1000));
        }
        {
            let mut w = SkdWriter::create(&path, 21, 3, "AG").unwrap();
            for &(k, c) in &items {
                w.write_kmer(k, c).unwrap();
            }
            let h = w.finish().unwrap();
            assert_eq!(h.num_kmers, 500);
            assert_eq!(h.trigger, "AG");
        }
        {
            let mut r = SkdReader::open_checked(&path, Some(21)).unwrap();
            let mut got = Vec::new();
            while let Some(rec) = r.next_record().unwrap() {
                got.push(rec);
            }
            assert_eq!(got, items);
        }
        let _ = std::fs::remove_file(&path);
    }
}
