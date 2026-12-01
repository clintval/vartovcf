//! What VarDict counted at each position, in VarDict's own coordinates, so a record can carry the
//! depth at its POS and a position without a reference-only record can be filled. Each row's
//! counts go into the sort under the position VarDict counted it at, and the writer walks them in
//! position order.
//!
//! VarDict counts each row's reads at one position: the first deleted base of a deletion it writes
//! with the base before, the anchor of an insertion followed by matched bases, which it writes from
//! the base after, and the first base of every other row. A deletion or MNV also covers each base
//! after that one its REF spans, where its reads have no base VarDict counts.

use std::cmp::Reverse;
use std::collections::BinaryHeap;

use crate::fill::Fill;
use crate::record::{TumorOnlyVariant, variant_class};

/// The most samples a row holds.
pub const SAMPLES: usize = 2;

/// One value per sample, the tumor (or only) sample first.
pub type PerSample = [i32; SAMPLES];

/// A row's insertion or deletion as VarDict's genotype column spells it after the slash: `-` and a
/// deletion's length, `+` and the length of an insertion's description, or `None` for any other
/// allele or a column not in VarDict's notation.
fn vardict_indel<'a>(call: &TumorOnlyVariant<'a>) -> Option<&'a str> {
    let (_, allele) = call.gt.split_once('/')?;
    (allele.starts_with('-') || allele.starts_with('+')).then_some(allele)
}

/// The position VarDict counted a row's reads at. VarDict writes a plain deletion, spelled `-` and a
/// length, from the base before its first deleted base, where it counted it, and an insertion
/// followed by matched bases, spelled `+` and its description's length, which is ALT's plus one,
/// from the base after its anchor; every other row starts where it was counted. A row whose genotype
/// column is not in VarDict's notation is read by its alleles' shape.
pub fn vardict_position(call: &TumorOnlyVariant) -> u64 {
    let digits = |length: &str| length.parse::<usize>().ok();
    match vardict_indel(call) {
        Some(deletion) if deletion.starts_with('-') && digits(&deletion[1..]).is_some() => {
            call.start + 1
        }
        Some(insertion)
            if insertion.starts_with('+')
                && !call.alt_allele.starts_with('<')
                && digits(&insertion[1..]) == Some(call.alt_allele.len() + 1) =>
        {
            call.start - 1
        }
        Some(_) => call.start,
        None => {
            let (ref_allele, alt_allele) = (call.ref_allele.as_bytes(), call.alt_allele.as_bytes());
            let anchored = ref_allele.len() > alt_allele.len()
                && alt_allele.len() == 1
                && ref_allele[0].eq_ignore_ascii_case(&alt_allele[0]);
            if anchored { call.start + 1 } else { call.start }
        }
    }
}

/// Whether VarDict took a row's reads from the REF reads of the base it counted the row at, as it
/// does for an insertion's.
fn inserts(call: &TumorOnlyVariant) -> bool {
    match vardict_indel(call) {
        Some(allele) => allele.starts_with('+') && !call.alt_allele.starts_with('<'),
        None => variant_class(call.ref_allele, call.alt_allele) == Some("Insertion"),
    }
}

/// What VarDict counted in one row, at the position it counted the row at, kept in the sort until
/// the writer reaches that position.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Counts {
    /// Whether VarDict labels the row Complex, as it overcounts such a row's REF reads.
    pub complex: bool,
    /// Whether the row's counts leave the depth at its position unaccounted for: an insertion, a
    /// call VarDict labels Complex whose REF and ALT differ in length, or a symbolic allele, whose
    /// reads VarDict counts apart from DP. An MNV, which VarDict also labels Complex, does not.
    pub unclosed: bool,
    /// The last base past the position that a deletion's or MNV's REF covers, or 0 for any other
    /// row. A `<DEL>` VarDict found in the reads' alignments, without split or discordant reads,
    /// spans to its END, as its reads cover its bases; one found by that evidence, and any other
    /// symbolic allele, spans nothing.
    pub span_to: u64,
    /// The forward REF reads.
    pub ref_forward: PerSample,
    /// The reverse REF reads.
    pub ref_reverse: PerSample,
    /// The depth.
    pub depth: PerSample,
    /// The ALT reads.
    pub alt_reads: PerSample,
    /// The forward ALT reads of an insertion, which VarDict takes from REF's, or 0 for any other row.
    pub inserted_forward: PerSample,
    /// The reverse ALT reads of an insertion, or 0 for any other row.
    pub inserted_reverse: PerSample,
}

impl Counts {
    /// The position VarDict counted a row at, and what it counted there, from the row's calls, one
    /// per sample with the tumor (or only) sample's first.
    pub fn of(row: &[TumorOnlyVariant]) -> (u64, Counts) {
        let call = &row[0];
        let position = vardict_position(call);
        let each = |value: fn(&TumorOnlyVariant) -> i32| -> PerSample {
            let mut values = [0; SAMPLES];
            for (slot, call) in values.iter_mut().zip(row.iter()) {
                *slot = value(call);
            }
            values
        };
        let span_to = match call.alt_allele {
            "<DEL>" if call.sv_read_counts() == Some((0, 0)) => call.end,
            alt if alt.starts_with('<') => 0,
            _ => call.start + call.ref_allele.len() as u64 - 1,
        };
        let inserted = inserts(call);
        let zero = [0; SAMPLES];
        let counts = Counts {
            complex: call.variant_type == "Complex",
            unclosed: inserted
                || (call.variant_type == "Complex"
                    && call.ref_allele.len() != call.alt_allele.len())
                || call.alt_allele.starts_with('<'),
            span_to: if span_to > position { span_to } else { 0 },
            ref_forward: each(|call| call.ref_forward),
            ref_reverse: each(|call| call.ref_reverse),
            depth: each(|call| call.depth),
            alt_reads: each(|call| call.alt_depth),
            inserted_forward: if inserted {
                each(|call| call.alt_forward)
            } else {
                zero
            },
            inserted_reverse: if inserted {
                each(|call| call.alt_reverse)
            } else {
                zero
            },
        };
        (position, counts)
    }

    /// Appends the counts as bytes, which [`Counts::decode`] reads back.
    pub fn encode(&self, out: &mut Vec<u8>) {
        out.push(u8::from(self.complex));
        out.push(u8::from(self.unclosed));
        out.extend_from_slice(&self.span_to.to_le_bytes());
        for values in self.values() {
            for value in values {
                out.extend_from_slice(&value.to_le_bytes());
            }
        }
    }

    /// Reads back counts that [`Counts::encode`] wrote.
    pub fn decode(bytes: &[u8]) -> Counts {
        let mut counts = Counts {
            complex: bytes[0] == 1,
            unclosed: bytes[1] == 1,
            span_to: u64::from_le_bytes(bytes[2..10].try_into().unwrap()),
            ..Counts::default()
        };
        let (words, _) = bytes[10..].as_chunks::<4>();
        let mut words = words.iter().map(|word| i32::from_le_bytes(*word));
        for values in counts.values_mut() {
            for value in values.iter_mut() {
                *value = words.next().expect("Counts are encoded whole!");
            }
        }
        counts
    }

    fn values(&self) -> [PerSample; 6] {
        [
            self.ref_forward,
            self.ref_reverse,
            self.depth,
            self.alt_reads,
            self.inserted_forward,
            self.inserted_reverse,
        ]
    }

    fn values_mut(&mut self) -> [&mut PerSample; 6] {
        [
            &mut self.ref_forward,
            &mut self.ref_reverse,
            &mut self.depth,
            &mut self.alt_reads,
            &mut self.inserted_forward,
            &mut self.inserted_reverse,
        ]
    }
}

/// The rows VarDict counted at one position, combined.
#[derive(Clone, Copy)]
struct Counted {
    /// Whether the row whose REF reads stand for the position's is labeled Complex.
    complex: bool,
    /// Whether any row here is labeled Complex, whose REF reads VarDict can count again as its
    /// allele's.
    any_complex: bool,
    /// Whether any row here leaves the position's depth unaccounted for.
    unclosed: bool,
    /// That row's forward REF reads.
    ref_forward: PerSample,
    /// That row's reverse REF reads.
    ref_reverse: PerSample,
    /// That row's depth.
    depth: PerSample,
    /// The most depth of any row here.
    max_depth: PerSample,
    /// The ALT reads of every row here.
    alt_reads: PerSample,
    /// The forward ALT reads of the insertions here.
    inserted_forward: PerSample,
    /// The reverse ALT reads of the insertions here.
    inserted_reverse: PerSample,
}

impl Counted {
    fn new(counts: &Counts) -> Self {
        Counted {
            complex: counts.complex,
            any_complex: counts.complex,
            unclosed: counts.unclosed,
            ref_forward: counts.ref_forward,
            ref_reverse: counts.ref_reverse,
            depth: counts.depth,
            max_depth: counts.depth,
            alt_reads: counts.alt_reads,
            inserted_forward: counts.inserted_forward,
            inserted_reverse: counts.inserted_reverse,
        }
    }

    /// Adds another row counted at the same position: its reads join the position's, and its REF
    /// reads stand for the position's when it is not Complex and the chosen row is, or when it has
    /// more depth in the tumor (or only) sample with neither or both Complex, then more REF reads
    /// there, then more depth, forward REF reads and reverse REF reads in sample order, so the
    /// choice never depends on row order.
    fn add(&mut self, other: &Counts) {
        let rank = |complex: bool, depth: PerSample, forward: PerSample, reverse: PerSample| {
            (
                !complex,
                depth[0],
                forward[0] + reverse[0],
                depth,
                forward,
                reverse,
            )
        };
        if rank(
            other.complex,
            other.depth,
            other.ref_forward,
            other.ref_reverse,
        ) > rank(self.complex, self.depth, self.ref_forward, self.ref_reverse)
        {
            self.complex = other.complex;
            self.ref_forward = other.ref_forward;
            self.ref_reverse = other.ref_reverse;
            self.depth = other.depth;
        }
        self.any_complex |= other.complex;
        self.unclosed |= other.unclosed;
        for sample in 0..SAMPLES {
            self.max_depth[sample] = self.max_depth[sample].max(other.depth[sample]);
            self.alt_reads[sample] += other.alt_reads[sample];
            self.inserted_forward[sample] += other.inserted_forward[sample];
            self.inserted_reverse[sample] += other.inserted_reverse[sample];
        }
    }
}

/// What is known at one position.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Site {
    /// How a reference-only record there is filled.
    pub fill: Fill,
    /// The forward REF reads of the row VarDict counted there whose REF reads stand for the
    /// position's, with those of each insertion there, or 0 without a row.
    pub ref_forward: PerSample,
    /// The reverse REF reads, counted as the forward ones are.
    pub ref_reverse: PerSample,
    /// The depth of that row, or without one the reads of the deletions and MNVs spanning the
    /// position, as only they cover it, or 0 without either.
    pub depth: PerSample,
    /// The reads VarDict counted at the position as REF or as any allele, an insertion's once, with
    /// the reads of each deletion or MNV spanning it; where a row labeled Complex was counted, no
    /// more than the most depth of a row counted there.
    pub site_dp: PerSample,
    /// Whether, without a row labeled Complex, the reads add up to more than the most depth of a
    /// row counted there in some sample, which VarDict's counts should not do.
    pub exceeds_depth: bool,
    /// The most depth of a row counted there beyond the reads of `site_dp`: the N bases VarDict's
    /// `-K` adds to DP, which no allele's reads count, or 0 without a row.
    pub no_calls: PerSample,
    /// Whether `no_calls` is measured: VarDict's rows there account for its depth, as no insertion,
    /// Complex call other than an MNV or symbolic allele is counted there and no call spans it, or
    /// no read covers it.
    pub no_calls_measured: bool,
}

impl Site {
    /// What is known at a position VarDict counted no row at and no deletion or MNV spans.
    pub const NO_READS: Site = Site {
        fill: Fill::NoReads,
        ref_forward: [0; SAMPLES],
        ref_reverse: [0; SAMPLES],
        depth: [0; SAMPLES],
        site_dp: [0; SAMPLES],
        exceeds_depth: false,
        no_calls: [0; SAMPLES],
        no_calls_measured: true,
    };
}

/// A walk over one contig's positions in increasing order, fed what VarDict counted at each, which
/// holds only the rows of the position it is at and the deletions and MNVs spanning it.
#[derive(Default)]
pub struct Walk {
    position: u64,
    counted: Option<Counted>,
    pending: Vec<(u64, PerSample)>,
    by_end: BinaryHeap<Reverse<(u64, PerSample)>>,
    reads: PerSample,
}

impl Walk {
    /// Moves to a position, never below the one it is at; the deletions and MNVs counted at the
    /// position it leaves then span the bases after it.
    pub fn at(&mut self, position: u64) {
        if position <= self.position {
            return;
        }
        for (to, reads) in self.pending.drain(..) {
            if to >= position {
                self.by_end.push(Reverse((to, reads)));
                for (total, reads) in self.reads.iter_mut().zip(reads) {
                    *total += reads;
                }
            }
        }
        self.counted = None;
        self.position = position;
        while let Some(&Reverse((to, reads))) = self.by_end.peek() {
            if to >= position {
                break;
            }
            self.by_end.pop();
            for (total, reads) in self.reads.iter_mut().zip(reads) {
                *total -= reads;
            }
        }
    }

    /// Adds a row VarDict counted at the position the walk is at.
    pub fn add(&mut self, counts: &Counts) {
        match &mut self.counted {
            Some(counted) => counted.add(counts),
            None => self.counted = Some(Counted::new(counts)),
        }
        if counts.span_to > self.position {
            self.pending.push((counts.span_to, counts.alt_reads));
        }
    }

    /// Whether the position's reads are only a reference-only row's REF reads, with nothing spanning
    /// it, and the row's depth exceeds them in some sample: only the N calls VarDict's `-K` adds to
    /// DP make up the difference there.
    pub fn has_n_calls(&self) -> bool {
        let Some(row) = &self.counted else {
            return false;
        };
        !row.any_complex
            && self.by_end.is_empty()
            && (0..SAMPLES).all(|sample| row.alt_reads[sample] == 0)
            && (0..SAMPLES)
                .any(|sample| row.depth[sample] > row.ref_forward[sample] + row.ref_reverse[sample])
    }

    /// What is known at the position the walk is at.
    pub fn site(&self) -> Site {
        match (&self.counted, self.by_end.is_empty()) {
            (Some(row), _) => {
                let mut site = Site {
                    fill: Fill::Rows,
                    ref_forward: row.ref_forward,
                    ref_reverse: row.ref_reverse,
                    depth: row.depth,
                    site_dp: [0; SAMPLES],
                    exceeds_depth: false,
                    no_calls: [0; SAMPLES],
                    no_calls_measured: !row.unclosed && self.by_end.is_empty(),
                };
                for sample in 0..SAMPLES {
                    let reads = row.ref_forward[sample]
                        + row.ref_reverse[sample]
                        + row.alt_reads[sample]
                        + self.reads[sample];
                    site.site_dp[sample] = if row.any_complex {
                        reads.min(row.max_depth[sample])
                    } else {
                        site.exceeds_depth |= reads > row.max_depth[sample];
                        reads
                    };
                    site.no_calls[sample] = (row.max_depth[sample] - site.site_dp[sample]).max(0);
                    site.ref_forward[sample] += row.inserted_forward[sample];
                    site.ref_reverse[sample] += row.inserted_reverse[sample];
                }
                site
            }
            (None, false) => Site {
                fill: Fill::Spanned,
                ref_forward: [0; SAMPLES],
                ref_reverse: [0; SAMPLES],
                depth: self.reads,
                site_dp: self.reads,
                exceeds_depth: false,
                no_calls: [0; SAMPLES],
                no_calls_measured: false,
            },
            (None, true) => Site::NO_READS,
        }
    }
}

#[cfg(test)]
mod tests {
    use pretty_assertions::assert_eq;
    use rstest::rstest;

    use super::*;
    use crate::record::SvInfo;

    /// A tumor-only row's call with these alleles, depths and REF and ALT reads, each split evenly
    /// across strands.
    fn call(
        start: u64,
        ref_allele: &'static str,
        alt_allele: &'static str,
        gt: &'static str,
        depth: i32,
        ref_reads: i32,
        alt_reads: i32,
    ) -> TumorOnlyVariant<'static> {
        TumorOnlyVariant {
            contig: "chr1",
            start,
            end: start + ref_allele.len() as u64 - 1,
            ref_allele,
            alt_allele,
            gt,
            depth,
            ref_forward: ref_reads / 2,
            ref_reverse: ref_reads - ref_reads / 2,
            alt_depth: alt_reads,
            alt_forward: alt_reads / 2,
            alt_reverse: alt_reads - alt_reads / 2,
            variant_type: match variant_class(ref_allele, alt_allele) {
                Some("SNV") => "SNV",
                Some("Insertion") => "Insertion",
                Some("Deletion") => "Deletion",
                Some(_) if alt_allele.starts_with('<') => "DEL",
                Some(_) => "Complex",
                None => "",
            },
            ..TumorOnlyVariant::default()
        }
    }

    /// What is known at each of these positions, walking from the first row's counted position,
    /// or the first of these positions when it is lower.
    fn walk(rows: &[&[TumorOnlyVariant]], positions: std::ops::RangeInclusive<u64>) -> Vec<Site> {
        let mut counts: Vec<(u64, Counts)> = rows.iter().map(|row| Counts::of(row)).collect();
        counts.sort_by_key(|&(position, _)| position);
        let first = counts
            .first()
            .map_or(*positions.start(), |&(position, _)| position);
        let mut walk = Walk::default();
        (first.min(*positions.start())..=*positions.end())
            .map(|position| {
                walk.at(position);
                for (_, row) in counts.iter().filter(|(at, _)| *at == position) {
                    walk.add(row);
                }
                (position, walk.site())
            })
            .filter(|(position, _)| positions.contains(position))
            .map(|(_, site)| site)
            .collect()
    }

    /// The SITE_DP of the tumor (or only) sample of tumor-only rows at each position.
    fn site_dps(rows: &[TumorOnlyVariant], positions: std::ops::RangeInclusive<u64>) -> Vec<i32> {
        let rows: Vec<&[TumorOnlyVariant]> = rows.iter().map(std::slice::from_ref).collect();
        walk(&rows, positions)
            .into_iter()
            .map(|site| site.site_dp[0])
            .collect()
    }

    #[test]
    fn test_counts_read_back_as_they_were_written() {
        let tumor = TumorOnlyVariant {
            alt_forward: 7,
            alt_reverse: 3,
            ..call(5, "C", "CA", "C/+1", 100, 60, 10)
        };
        let normal = call(5, "C", "CA", "C/+1", -1, i32::MAX, 0);
        let (position, counts) = Counts::of(&[tumor, normal]);
        assert_eq!(position, 5);
        assert_eq!(counts.inserted_forward, [7, 0]);
        let mut bytes = Vec::new();
        counts.encode(&mut bytes);
        assert_eq!(Counts::decode(&bytes), counts);
    }

    #[test]
    fn test_vardict_position_is_the_first_deleted_base_of_an_anchored_deletion() {
        assert_eq!(vardict_position(&call(10, "CA", "C", "", 9, 0, 0)), 11);
        assert_eq!(vardict_position(&call(10, "C", "CA", "", 9, 0, 0)), 10);
        assert_eq!(vardict_position(&call(10, "C", "T", "", 9, 0, 0)), 10);
        assert_eq!(vardict_position(&call(10, "CA", "TG", "", 9, 0, 0)), 10);
        assert_eq!(vardict_position(&call(10, "CAG", "T", "", 9, 0, 0)), 10);
        assert_eq!(vardict_position(&call(10, "C", "C", "", 9, 9, 0)), 10);
        assert_eq!(vardict_position(&call(10, "C", "<DEL>", "", 9, 0, 0)), 10);
    }

    #[rstest]
    #[case("CA", "C", "A/-1", 11)]
    #[case("C", "<DEL>", "C/-1000", 11)]
    #[case("TCG", "T", "T/-2T", 10)]
    #[case("TCG", "T", "T/-2mT", 10)]
    #[case("TCG", "T", "-2T/-2T", 10)]
    #[case("C", "CA", "C/+1", 10)]
    #[case("G", "AT", "C/+3", 9)]
    #[case("CC", "AATG", "C/+5", 9)]
    #[case("C", "<DUP>", "C/+160", 10)]
    fn test_vardict_position_reads_an_indel_from_vardicts_allele_notation(
        #[case] ref_allele: &'static str,
        #[case] alt_allele: &'static str,
        #[case] gt: &'static str,
        #[case] expected: u64,
    ) {
        let row = call(10, ref_allele, alt_allele, gt, 9, 0, 0);
        assert_eq!(vardict_position(&row), expected);
    }

    #[test]
    fn test_site_dp_counts_ref_and_every_allele_at_a_position() {
        let rows = [
            call(5, "C", "A", "C/A", 100, 70, 20),
            call(5, "C", "T", "C/T", 100, 70, 10),
        ];
        assert_eq!(site_dps(&rows, 4..=6), vec![0, 100, 0]);
    }

    #[test]
    fn test_site_dp_counts_an_insertions_reads_once() {
        let rows = [
            call(5, "C", "CA", "C/+1", 100, 60, 40),
            call(5, "C", "T", "C/T", 100, 60, 0),
        ];
        assert_eq!(site_dps(&rows, 5..=5), vec![100]);
    }

    #[test]
    fn test_site_dp_counts_the_reads_of_an_mnv_or_deletion_at_each_base_it_spans() {
        let rows = [
            call(5, "G", "G", "G/G", 300, 300, 0),
            call(5, "GCAT", "G", "G/-3", 300, 200, 100),
            call(9, "AC", "GT", "AC/GT", 300, 150, 150),
            call(10, "C", "C", "C/C", 300, 150, 0),
        ];
        assert_eq!(
            site_dps(&rows, 5..=11),
            vec![300, 300, 100, 100, 300, 300, 0]
        );
    }

    #[test]
    fn test_no_calls_are_the_depth_beyond_the_reads_counted_at_a_position() {
        let rows = [
            call(5, "C", "A", "C/A", 104, 70, 20),
            call(5, "C", "T", "C/T", 104, 70, 10),
            call(6, "CA", "C", "-1", 50, 40, 6),
            call(7, "A", "A", "A/A", 49, 40, 0),
        ];
        let rows: Vec<&[TumorOnlyVariant]> = rows.iter().map(std::slice::from_ref).collect();
        let no_calls: Vec<i32> = walk(&rows, 4..=8)
            .iter()
            .map(|site| site.no_calls[0])
            .collect();
        assert_eq!(no_calls, vec![0, 4, 0, 4, 0]);
    }

    #[test]
    fn test_n_calls_are_seen_only_at_a_lone_reference_only_row_with_depth_beyond_its_reads() {
        let rows = [
            call(5, "C", "C", "C/C", 52, 50, 0),
            call(6, "C", "A", "C/A", 60, 50, 6),
            call(7, "CA", "C", "-1", 40, 30, 5),
            call(8, "A", "A", "A/A", 45, 40, 0),
            call(10, "T", "T", "T/T", 30, 30, 0),
        ];
        let rows: Vec<&[TumorOnlyVariant]> = rows.iter().map(std::slice::from_ref).collect();
        let mut walk = Walk::default();
        let mut seen = Vec::new();
        for position in 4..=10 {
            walk.at(position);
            for row in rows.iter().filter(|row| Counts::of(row).0 == position) {
                walk.add(&Counts::of(row).1);
            }
            seen.push(walk.has_n_calls());
        }
        assert_eq!(seen, vec![false, true, false, false, false, false, false]);
    }

    #[test]
    fn test_no_calls_are_measured_only_where_the_rows_account_for_the_depth() {
        let rows = [
            call(5, "C", "A", "C/A", 104, 70, 20),
            call(6, "C", "CTT", "C/+2", 90, 70, 10),
            call(7, "CAG", "C", "-2", 60, 50, 6),
            call(9, "G", "G", "G/G", 60, 54, 0),
            call(10, "T", "T", "T/T", 58, 57, 0),
            call(11, "GA", "TT", "GA/TT", 50, 40, 8),
            call(13, "AC", "GTT", "AC/GTT", 50, 40, 8),
        ];
        let rows: Vec<&[TumorOnlyVariant]> = rows.iter().map(std::slice::from_ref).collect();
        let measured: Vec<bool> = walk(&rows, 5..=13)
            .iter()
            .map(|site| site.no_calls_measured)
            .collect();
        assert_eq!(
            measured,
            vec![true, false, true, true, false, true, true, false, false]
        );
    }

    #[test]
    fn test_site_dp_is_no_more_than_the_most_depth_counted_at_the_position() {
        let rows = [call(5, "CG", "AT", "CG/AT", 90, 80, 30)];
        assert_eq!(site_dps(&rows, 5..=6), vec![90, 30]);
    }

    #[test]
    fn test_a_symbolic_deletion_spans_its_bases_only_without_sv_evidence() {
        let deletion = TumorOnlyVariant {
            end: 15,
            ..call(10, "C", "<DEL>", "C/-5", 200, 0, 200)
        };
        assert_eq!(
            site_dps(std::slice::from_ref(&deletion), 10..=16),
            vec![0, 200, 200, 200, 200, 200, 0]
        );
        let evidence = TumorOnlyVariant {
            sv_info: Some(SvInfo {
                supporting_split_reads: 2,
                supporting_pairs: 3,
                supporting_clusters: 1,
            }),
            ..deletion.clone()
        };
        assert_eq!(site_dps(&[evidence], 10..=13), vec![0, 200, 0, 0]);
        for alt in ["<DUP>", "<INV>"] {
            let rows = [TumorOnlyVariant {
                alt_allele: alt,
                ..deletion.clone()
            }];
            assert_eq!(site_dps(&rows, 12..=13), vec![0, 0]);
        }
    }

    #[test]
    fn test_rows_tied_on_depth_give_one_site_in_either_order() {
        let rows = [
            call(11, "G", "A", "G/A", 400, 300, 20),
            call(10, "GG", "G", "G/-1", 400, 200, 20),
        ];
        let reversed = [rows[1].clone(), rows[0].clone()];
        let site = |rows: &[TumorOnlyVariant]| {
            let rows: Vec<&[TumorOnlyVariant]> = rows.iter().map(std::slice::from_ref).collect();
            walk(&rows, 11..=11)[0]
        };
        assert_eq!(site(&rows).site_dp[0], 340);
        assert_eq!(site(&rows), site(&reversed));
    }

    #[test]
    fn test_site_dp_keeps_a_sum_above_dp_without_a_complex_row() {
        let rows = [
            call(5, "C", "A", "C/A", 100, 90, 20),
            call(5, "C", "T", "C/T", 100, 90, 10),
        ];
        let rows: Vec<&[TumorOnlyVariant]> = rows.iter().map(std::slice::from_ref).collect();
        let site = walk(&rows, 5..=5)[0];
        assert_eq!((site.site_dp[0], site.exceeds_depth), (120, true));
        let complex = [
            call(5, "CG", "AT", "CG/AT", 100, 90, 20),
            call(5, "C", "T", "C/T", 100, 90, 10),
        ];
        let complex: Vec<&[TumorOnlyVariant]> = complex.iter().map(std::slice::from_ref).collect();
        let site = walk(&complex, 5..=5)[0];
        assert_eq!((site.site_dp[0], site.exceeds_depth), (100, false));
    }

    #[test]
    fn test_a_walk_that_jumps_drops_the_spans_it_passed() {
        let (_, short) = Counts::of(&[call(5, "GCA", "G", "G/-2", 100, 0, 100)]);
        let (_, long) = Counts::of(&[call(5, "GCATTTA", "G", "G/-6", 100, 0, 5)]);
        let mut walk = Walk::default();
        walk.at(6);
        walk.add(&short);
        walk.add(&long);
        walk.at(7);
        assert_eq!(walk.site().site_dp[0], 105);
        walk.at(10);
        assert_eq!(
            (walk.site().fill, walk.site().site_dp[0]),
            (Fill::Spanned, 5)
        );
        walk.at(12);
        assert_eq!(walk.site(), Site::NO_READS);
        let mut walk = Walk::default();
        walk.at(6);
        walk.add(&short);
        walk.at(8);
        assert_eq!(walk.site(), Site::NO_READS);
    }

    #[test]
    fn test_site_dp_is_kept_for_each_sample() {
        let tumor = call(5, "C", "A", "C/A", 100, 70, 30);
        let normal = call(5, "C", "A", "C/A", 80, 79, 1);
        let rows = [[tumor, normal]];
        let rows: Vec<&[TumorOnlyVariant]> = rows.iter().map(|row| &row[..]).collect();
        assert_eq!(walk(&rows, 5..=5)[0].site_dp, [100, 80]);
    }

    /// What is known at each position, swept in order, as the tumor (or only) sample's fill, REF
    /// reads, depth and SITE_DP.
    fn sites_at(
        rows: &[TumorOnlyVariant],
        positions: std::ops::RangeInclusive<u64>,
    ) -> Vec<(Fill, i32, i32, i32)> {
        let rows: Vec<&[TumorOnlyVariant]> = rows.iter().map(std::slice::from_ref).collect();
        walk(&rows, positions)
            .into_iter()
            .map(|site| {
                let ref_reads = site.ref_forward[0] + site.ref_reverse[0];
                (site.fill, ref_reads, site.depth[0], site.site_dp[0])
            })
            .collect()
    }

    #[test]
    fn test_a_sites_ref_reads_are_a_row_not_labeled_complex_with_the_most_depth() {
        let rows = [
            call(5, "CG", "AT", "CG/AT", 90, 80, 10),
            call(5, "C", "A", "C/A", 60, 58, 1),
            call(5, "C", "T", "C/T", 61, 59, 1),
        ];
        assert_eq!(sites_at(&rows, 5..=5), vec![(Fill::Rows, 59, 61, 71)]);
        let complex = [call(5, "CG", "AT", "CG/AT", 90, 80, 10)];
        assert_eq!(
            sites_at(&complex, 5..=6),
            vec![(Fill::Rows, 80, 90, 90), (Fill::Spanned, 0, 10, 10)]
        );
    }

    #[test]
    fn test_a_sites_ref_reads_count_the_reads_of_each_insertion_there() {
        let rows = [
            call(5, "G", "GG", "G/+1", 105, 80, 20),
            call(5, "G", "GGG", "G/+2", 105, 80, 5),
        ];
        assert_eq!(sites_at(&rows, 5..=5), vec![(Fill::Rows, 105, 105, 105)]);
    }

    #[test]
    fn test_an_insertion_before_matched_bases_is_counted_at_its_anchor() {
        let rows = [call(6, "G", "AT", "C/+3", 50, 40, 10)];
        assert_eq!(
            sites_at(&rows, 5..=7),
            vec![
                (Fill::Rows, 50, 50, 50),
                (Fill::Spanned, 0, 10, 10),
                (Fill::NoReads, 0, 0, 0),
            ]
        );
    }

    #[test]
    fn test_a_spanned_sites_depth_is_the_reads_spanning_it() {
        let rows = [
            call(10, "CGGAT", "C", "C/-4", 100, 70, 30),
            call(11, "GGAT", "G", "G/-3", 130, 80, 20),
        ];
        assert_eq!(
            sites_at(&rows, 11..=15),
            vec![
                (Fill::Rows, 70, 100, 100),
                (Fill::Rows, 80, 130, 130),
                (Fill::Spanned, 0, 50, 50),
                (Fill::Spanned, 0, 50, 50),
                (Fill::NoReads, 0, 0, 0),
            ]
        );
    }

    #[test]
    fn test_a_site_is_filled_by_what_vardict_counted_there() {
        let rows = [
            call(5, "GCAT", "G", "G/-3", 300, 200, 100),
            call(6, "C", "T", "C/T", 301, 280, 20),
        ];
        let fills: Vec<(Fill, i32, i32)> = sites_at(&rows, 5..=9)
            .into_iter()
            .map(|(fill, ref_reads, depth, _)| (fill, ref_reads, depth))
            .collect();
        assert_eq!(
            fills,
            vec![
                (Fill::NoReads, 0, 0),
                (Fill::Rows, 280, 301),
                (Fill::Spanned, 0, 100),
                (Fill::Spanned, 0, 100),
                (Fill::NoReads, 0, 0),
            ]
        );
    }
}
