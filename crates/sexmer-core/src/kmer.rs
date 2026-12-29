//! 2-bit DNA encoding, fast canonical k-mer operations (k = 1..=63), and trigger-prefix matching.
//!
//! Encoding: `A = 0 (00)`, `C = 1 (01)`, `G = 2 (10)`, `T = 3 (11)`.
//! Because `A < C < G < T` maps to `0 < 1 < 2 < 3`, ascending unsigned integer order
//! is identical to ascending ASCII lexicographical order.

/// 256-entry lookup table mapping ASCII base to 2-bit code (0..=3), or `0xFF` for non-ACGT.
pub static BASE_TO_2BIT: [u8; 256] = {
    let mut lut = [0xFFu8; 256];
    lut[b'A' as usize] = 0;
    lut[b'a' as usize] = 0;
    lut[b'C' as usize] = 1;
    lut[b'c' as usize] = 1;
    lut[b'G' as usize] = 2;
    lut[b'g' as usize] = 2;
    lut[b'T' as usize] = 3;
    lut[b't' as usize] = 3;
    lut
};

/// 4-entry reverse LUT from 2-bit code to uppercase ASCII DNA base.
pub const BIT2_TO_BASE: [u8; 4] = *b"ACGT";

/// Precomputed byte-level reverse-complement LUT (reverses and complements 4 packed bases at once).
static REVCOMP_BYTE_LUT: [u8; 256] = {
    let mut lut = [0u8; 256];
    let mut b = 0usize;
    while b < 256 {
        let b0 = 3 - (b & 3);
        let b1 = 3 - ((b >> 2) & 3);
        let b2 = 3 - ((b >> 4) & 3);
        let b3 = 3 - ((b >> 6) & 3);
        lut[b] = ((b0 << 6) | (b1 << 4) | (b2 << 2) | b3) as u8;
        b += 1;
    }
    lut
};

/// Fast bitmask for a k-mer of length `k` (1..=32) stored in `u64`.
#[inline(always)]
pub const fn kmer_mask_u64(k: usize) -> u64 {
    if k >= 32 {
        u64::MAX
    } else {
        (1u64 << (2 * k)) - 1
    }
}

/// Fast bitmask for a k-mer of length `k` (1..=63) stored in `u128`.
#[inline(always)]
pub const fn kmer_mask_u128(k: usize) -> u128 {
    if k >= 64 {
        u128::MAX
    } else {
        (1u128 << (2 * k)) - 1
    }
}

/// Reverse-complement a 2-bit encoded `u64` k-mer of length `k` (1..=32) using byte LUT.
#[inline(always)]
pub fn revcomp_u64(code: u64, k: usize) -> u64 {
    let bytes = code.to_le_bytes();
    let rev = u64::from_be_bytes([
        REVCOMP_BYTE_LUT[bytes[0] as usize],
        REVCOMP_BYTE_LUT[bytes[1] as usize],
        REVCOMP_BYTE_LUT[bytes[2] as usize],
        REVCOMP_BYTE_LUT[bytes[3] as usize],
        REVCOMP_BYTE_LUT[bytes[4] as usize],
        REVCOMP_BYTE_LUT[bytes[5] as usize],
        REVCOMP_BYTE_LUT[bytes[6] as usize],
        REVCOMP_BYTE_LUT[bytes[7] as usize],
    ]);
    rev >> (64 - 2 * k)
}

/// Reverse-complement a 2-bit encoded `u128` k-mer of length `k` (1..=63) using byte LUT.
#[inline(always)]
pub fn revcomp_u128(code: u128, k: usize) -> u128 {
    let bytes = code.to_le_bytes();
    let mut rev_bytes = [0u8; 16];
    let mut i = 0;
    while i < 16 {
        rev_bytes[i] = REVCOMP_BYTE_LUT[bytes[i] as usize];
        i += 1;
    }
    let rev = u128::from_be_bytes(rev_bytes);
    rev >> (128 - 2 * k)
}

#[inline(always)]
pub fn canonical_u64(code: u64, k: usize) -> u64 {
    let rc = revcomp_u64(code, k);
    if code <= rc { code } else { rc }
}

#[inline(always)]
pub fn canonical_u128(code: u128, k: usize) -> u128 {
    let rc = revcomp_u128(code, k);
    if code <= rc { code } else { rc }
}

/// Encode an exact-length DNA slice into a forward 2-bit `u128` integer. Returns `None` on non-ACGT.
#[inline]
pub fn encode_dna_u128(seq: &[u8]) -> Option<u128> {
    if seq.is_empty() || seq.len() > 63 {
        return None;
    }
    let mut code = 0u128;
    for &b in seq {
        let v = BASE_TO_2BIT[b as usize];
        if v == 0xFF {
            return None;
        }
        code = (code << 2) | (v as u128);
    }
    Some(code)
}

/// Encode an exact-length DNA slice into a canonical 2-bit `u128` integer.
#[inline]
pub fn encode_canonical_u128(seq: &[u8]) -> Option<u128> {
    let fwd = encode_dna_u128(seq)?;
    Some(canonical_u128(fwd, seq.len()))
}

/// Decode a 2-bit `u128` k-mer of length `k` into `buf` (must have length >= `k`).
#[inline]
pub fn decode_kmer_into(code: u128, k: usize, buf: &mut [u8]) {
    let mut v = code;
    for i in (0..k).rev() {
        buf[i] = BIT2_TO_BASE[(v & 3) as usize];
        v >>= 2;
    }
}

/// Decode a 2-bit `u128` k-mer into a newly allocated ASCII String.
pub fn decode_kmer_string(code: u128, k: usize) -> String {
    let mut buf = vec![0u8; k];
    decode_kmer_into(code, k, &mut buf);
    // Safety: BIT2_TO_BASE contains only valid ASCII bytes A/C/G/T.
    unsafe { String::from_utf8_unchecked(buf) }
}

/// Trigger-sequence prefix filter for canonical k-mers (single bitmask + equality check!).
#[derive(Clone, Debug)]
pub struct TriggerFilter {
    pub seq: String,
    pub len: usize,
    shift_u64: usize,
    shift_u128: usize,
    target_u64: u64,
    target_u128: u128,
}

impl TriggerFilter {
    pub fn new(raw: &str, k: usize) -> Result<Self, String> {
        let upper = raw.trim().to_ascii_uppercase();
        if upper.is_empty() {
            return Err("Trigger sequence cannot be empty".to_string());
        }
        if upper.len() > k {
            return Err(format!(
                "Trigger sequence '{}' (len {}) cannot be longer than k ({})",
                upper,
                upper.len(),
                k
            ));
        }
        if upper.len() > 16 {
            return Err(format!(
                "Trigger sequence '{}' exceeds maximum supported length of 16 bp",
                upper
            ));
        }
        let encoded = encode_dna_u128(upper.as_bytes()).ok_or_else(|| {
            format!(
                "Trigger sequence must contain only A/C/G/T characters. Got: '{}'",
                raw
            )
        })?;
        let len = upper.len();
        let shift = 2 * (k - len);
        Ok(Self {
            seq: upper,
            len,
            shift_u64: shift,
            shift_u128: shift,
            target_u64: encoded as u64,
            target_u128: encoded,
        })
    }

    #[inline(always)]
    pub fn matches_u64(&self, canonical_kmer: u64) -> bool {
        (canonical_kmer >> self.shift_u64) == self.target_u64
    }

    #[inline(always)]
    pub fn matches_u128(&self, canonical_kmer: u128) -> bool {
        (canonical_kmer >> self.shift_u128) == self.target_u128
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_encode_decode_revcomp_u64_and_u128() {
        let s = b"AGAAAAAAAAAAATCCCTTAT";
        let c = encode_dna_u128(s).unwrap();
        assert_eq!(decode_kmer_string(c, s.len()), "AGAAAAAAAAAAATCCCTTAT");
        let rc_u64 = revcomp_u64(c as u64, s.len());
        let rc_u128 = revcomp_u128(c, s.len());
        assert_eq!(rc_u64 as u128, rc_u128);
        assert_eq!(decode_kmer_string(rc_u128, s.len()), "ATAAGGGATTTTTTTTTTTCT");
        assert_eq!(canonical_u64(c as u64, s.len()), c as u64);
        assert_eq!(canonical_u64(rc_u64, s.len()), c as u64);
    }

    #[test]
    fn test_k45_u128() {
        let s = b"ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTA";
        assert_eq!(s.len(), 45);
        let c = encode_dna_u128(s).unwrap();
        assert_eq!(decode_kmer_string(c, 45).as_bytes(), s);
        let rc = revcomp_u128(c, 45);
        assert_eq!(revcomp_u128(rc, 45), c);
    }

    #[test]
    fn test_trigger_filter() {
        let tf = TriggerFilter::new("ag", 21).unwrap();
        let c1 = encode_canonical_u128(b"AGAAAAAAAAAAATCCCTTAT").unwrap();
        let c2 = encode_canonical_u128(b"ACAAAAAAAAAAATCCCTTAT").unwrap();
        assert!(tf.matches_u64(c1 as u64));
        assert!(tf.matches_u128(c1));
        assert!(!tf.matches_u64(c2 as u64));
        assert!(!tf.matches_u128(c2));
    }

    #[test]
    fn test_lex_order_matches_u64_order() {
        let seqs = [
            b"AAAAAAAAAAAAAAAAAAAAA",
            b"AAAAAAAAAAAAAAAAAAAAC",
            b"AAAAAAAAAAAAAAAAAAAAG",
            b"AAAAAAAAAAAAAAAAAAAAT",
            b"AGAAAAAAAAAAATCCCTTAT",
            b"CAAAAAAAAAAAAAAAAAAAA",
        ];
        let mut prev = 0u128;
        for (i, s) in seqs.iter().enumerate() {
            let v = encode_dna_u128(*s).unwrap();
            if i > 0 {
                assert!(v > prev);
            }
            prev = v;
        }
    }
}
