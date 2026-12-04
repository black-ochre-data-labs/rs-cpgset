//! Karyotypic chromosome order using GNU `filevercmp` (as in `sort -V`).

use std::cmp::Ordering;

/// Primary sort rank: 1..=22 for `chr`+digits, then X, Y, M; trailing otherwise.
const RANK_X: u32 = 23;
const RANK_Y: u32 = 24;
const RANK_M: u32 = 25;
const RANK_TRAILING: u32 = 26;

/// Primary rank for karyotypic ordering (lower sorts first).
pub fn primary_rank(name: &[u8]) -> u32 {
    if name.len() < 3 {
        return RANK_TRAILING;
    }
    let c0 = name[0].to_ascii_lowercase();
    let c1 = name[1].to_ascii_lowercase();
    let c2 = name[2].to_ascii_lowercase();
    if c0 != b'c' || c1 != b'h' || c2 != b'r' {
        return RANK_TRAILING;
    }
    let suffix = &name[3..];
    if suffix.is_empty() {
        return RANK_TRAILING;
    }
    if suffix.iter().all(u8::is_ascii_digit) {
        let mut n: u32 = 0;
        for &b in suffix {
            n = n.saturating_mul(10).saturating_add(u32::from(b - b'0'));
            if n > 22 {
                return RANK_TRAILING;
            }
        }
        if (1..=22).contains(&n) {
            return n;
        }
        return RANK_TRAILING;
    }
    if suffix.len() == 1 {
        match suffix[0].to_ascii_uppercase() {
            b'X' => return RANK_X,
            b'Y' => return RANK_Y,
            b'M' => return RANK_M,
            _ => {}
        }
    }
    RANK_TRAILING
}

/// Compare chromosome names: primary rank, then GNU version order, then raw bytes.
pub fn chrom_cmp(a: &[u8], b: &[u8]) -> Ordering {
    match primary_rank(a).cmp(&primary_rank(b)) {
        Ordering::Equal => {}
        other => return other,
    }
    let v = filevercmp(a, b);
    if v < 0 {
        Ordering::Less
    } else if v > 0 {
        Ordering::Greater
    } else {
        a.cmp(b)
    }
}

/// True when `a` sorts before `b` under karyotypic chromosome order.
pub fn chrom_less(a: &[u8], b: &[u8]) -> bool {
    chrom_cmp(a, b) == Ordering::Less
}

/// Compare sites: chromosome order, then ascending `start`.
pub fn site_cmp(chrom_a: &[u8], start_a: i32, chrom_b: &[u8], start_b: i32) -> Ordering {
    match chrom_cmp(chrom_a, chrom_b) {
        Ordering::Equal => start_a.cmp(&start_b),
        other => other,
    }
}

/// Precompute dense karyotypic order indices for chrom ids `0..n`.
///
/// `order[chrom_id]` is the sort rank among the `n` known names (primary_rank
/// + filevercmp). Site sorts can then use integer `(order_index, start)` only.
pub fn chrom_order_indices<'a>(n: usize, name: impl Fn(u32) -> &'a [u8]) -> Vec<u32> {
    let mut ids: Vec<u32> = (0..n as u32).collect();
    ids.sort_by(|&a, &b| chrom_cmp(name(a), name(b)));
    let mut order = vec![0u32; n];
    for (rank, id) in ids.into_iter().enumerate() {
        order[id as usize] = rank as u32;
    }
    order
}

// --- gnulib filevercmp (C locale) -------------------------------------------

#[inline]
fn c_isdigit(c: u8) -> bool {
    c.is_ascii_digit()
}

#[inline]
fn c_isalpha(c: u8) -> bool {
    c.is_ascii_alphabetic()
}

#[inline]
fn c_isalnum(c: u8) -> bool {
    c.is_ascii_alphanumeric()
}

/// Length of the prefix before a gnulib file-suffix match; also returns `s.len()`.
fn file_prefixlen(s: &[u8]) -> (usize, usize) {
    let n = s.len();
    let mut prefixlen = 0usize;
    let mut i = 0usize;
    loop {
        if i == n {
            return (prefixlen, n);
        }
        i += 1;
        prefixlen = i;
        while i + 1 < n && s[i] == b'.' && (c_isalpha(s[i + 1]) || s[i + 1] == b'~') {
            i += 2;
            while i < n && (c_isalnum(s[i]) || s[i] == b'~') {
                i += 1;
            }
        }
    }
}

fn order(s: &[u8], pos: usize) -> i32 {
    let len = s.len();
    if pos == len {
        return -1;
    }
    let c = s[pos];
    if c_isdigit(c) {
        0
    } else if c_isalpha(c) {
        i32::from(c)
    } else if c == b'~' {
        -2
    } else {
        i32::from(c) + i32::from(u8::MAX) + 1
    }
}

fn verrevcmp(s1: &[u8], s2: &[u8]) -> i32 {
    let s1_len = s1.len();
    let s2_len = s2.len();
    let mut s1_pos = 0usize;
    let mut s2_pos = 0usize;
    while s1_pos < s1_len || s2_pos < s2_len {
        let mut first_diff = 0i32;
        while (s1_pos < s1_len && !c_isdigit(s1[s1_pos]))
            || (s2_pos < s2_len && !c_isdigit(s2[s2_pos]))
        {
            let s1_c = order(s1, s1_pos);
            let s2_c = order(s2, s2_pos);
            if s1_c != s2_c {
                return s1_c - s2_c;
            }
            s1_pos += 1;
            s2_pos += 1;
        }
        while s1_pos < s1_len && s1[s1_pos] == b'0' {
            s1_pos += 1;
        }
        while s2_pos < s2_len && s2[s2_pos] == b'0' {
            s2_pos += 1;
        }
        while s1_pos < s1_len
            && s2_pos < s2_len
            && c_isdigit(s1[s1_pos])
            && c_isdigit(s2[s2_pos])
        {
            if first_diff == 0 {
                first_diff = i32::from(s1[s1_pos]) - i32::from(s2[s2_pos]);
            }
            s1_pos += 1;
            s2_pos += 1;
        }
        if s1_pos < s1_len && c_isdigit(s1[s1_pos]) {
            return 1;
        }
        if s2_pos < s2_len && c_isdigit(s2[s2_pos]) {
            return -1;
        }
        if first_diff != 0 {
            return first_diff;
        }
    }
    0
}

/// GNU / gnulib `filevercmp` on byte slices (length-aware `filenvercmp`).
pub fn filevercmp(a: &[u8], b: &[u8]) -> i32 {
    filenvercmp(a, b)
}

fn filenvercmp(a: &[u8], b: &[u8]) -> i32 {
    let aempty = a.is_empty();
    let bempty = b.is_empty();
    if aempty {
        return if bempty { 0 } else { -1 };
    }
    if bempty {
        return 1;
    }

    if a[0] == b'.' {
        if b[0] != b'.' {
            return -1;
        }
        let adot = a.len() == 1;
        let bdot = b.len() == 1;
        if adot {
            return if bdot { 0 } else { -1 };
        }
        if bdot {
            return 1;
        }
        let adotdot = a.len() == 2 && a[1] == b'.';
        let bdotdot = b.len() == 2 && b[1] == b'.';
        if adotdot {
            return if bdotdot { 0 } else { -1 };
        }
        if bdotdot {
            return 1;
        }
    } else if b[0] == b'.' {
        return 1;
    }

    let (aprefixlen, alen) = file_prefixlen(a);
    let (bprefixlen, blen) = file_prefixlen(b);
    debug_assert_eq!(alen, a.len());
    debug_assert_eq!(blen, b.len());

    let one_pass_only = aprefixlen == alen && bprefixlen == blen;
    let result = verrevcmp(&a[..aprefixlen], &b[..bprefixlen]);
    if result != 0 || one_pass_only {
        result
    } else {
        verrevcmp(a, b)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Primary karyotypic names in required order, then trailing-group names.
    /// Trailing golden matches GNU coreutils 9.12 `sort -V`.
    const GOLDEN_FULL: &[&str] = &[
        "chr1",
        "chr2",
        "chr10",
        "chr22",
        "chrX",
        "chrY",
        "chrM",
        // trailing group (printf ... | sort -V):
        "1",
        "2",
        "10",
        "chr1_KI270706v1_random",
        "chr2_KI270716v1_random",
        "chr10_KI270719v1_random",
        "chrEBV",
        "chrMT",
        "chrUn_GL000220v1",
    ];

    const GOLDEN_TRAILING: &[&str] = &[
        "1",
        "2",
        "10",
        "chr1_KI270706v1_random",
        "chr2_KI270716v1_random",
        "chr10_KI270719v1_random",
        "chrEBV",
        "chrMT",
        "chrUn_GL000220v1",
    ];

    fn sort_names(names: &[&str]) -> Vec<String> {
        let mut v: Vec<String> = names.iter().map(|s| (*s).to_string()).collect();
        v.sort_by(|a, b| chrom_cmp(a.as_bytes(), b.as_bytes()));
        v
    }

    #[test]
    fn primary_order_before_trailing() {
        let primary = &GOLDEN_FULL[..7];
        let sorted = sort_names(primary);
        assert_eq!(sorted, primary);
        for p in primary {
            assert!(primary_rank(p.as_bytes()) < RANK_TRAILING, "{p}");
        }
        for t in GOLDEN_TRAILING {
            assert_eq!(primary_rank(t.as_bytes()), RANK_TRAILING, "{t}");
        }
    }

    #[test]
    fn trailing_group_matches_gnu_sort_v() {
        let mut shuffled = GOLDEN_TRAILING.to_vec();
        shuffled.reverse();
        let sorted = sort_names(&shuffled);
        assert_eq!(sorted, GOLDEN_TRAILING);
    }

    #[test]
    fn full_karyotypic_golden() {
        let mut shuffled = GOLDEN_FULL.to_vec();
        shuffled.reverse();
        // Mix further
        let n = shuffled.len();
        shuffled.swap(0, n / 2);
        shuffled.swap(1, n - 2);
        let sorted = sort_names(&shuffled);
        assert_eq!(sorted, GOLDEN_FULL);
    }

    #[test]
    fn chr01_groups_with_chr1() {
        assert_eq!(primary_rank(b"chr01"), 1);
        assert_eq!(primary_rank(b"chr1"), 1);
        assert_eq!(primary_rank(b"CHR1"), 1);
        assert!(chrom_less(b"chr1", b"chr2"));
        assert!(chrom_less(b"chr01", b"chr2"));
    }

    #[test]
    fn chr_mt_is_trailing_not_m() {
        assert_eq!(primary_rank(b"chrM"), RANK_M);
        assert_eq!(primary_rank(b"chrMT"), RANK_TRAILING);
        assert!(chrom_less(b"chrM", b"chrMT"));
        assert!(chrom_less(b"chrY", b"chrM"));
    }

    #[test]
    fn chr23_and_plus_are_trailing() {
        assert_eq!(primary_rank(b"chr23"), RANK_TRAILING);
        assert_eq!(primary_rank(b"chr+2"), RANK_TRAILING);
    }

    #[test]
    fn start_tiebreak_within_chrom() {
        assert_eq!(
            site_cmp(b"chr1", 10, b"chr1", 20),
            Ordering::Less
        );
        assert_eq!(
            site_cmp(b"chr1", 20, b"chr2", 1),
            Ordering::Less
        );
    }

    #[test]
    fn filevercmp_simple_versions() {
        assert!(filevercmp(b"a2", b"a10") < 0);
        assert!(filevercmp(b"chr1", b"chr10") < 0);
        assert!(filevercmp(b"chr2", b"chr10") < 0);
    }
}
