//! A record's FORMAT DP_N and AF, finished once the sort reaches the position VarDict counted the
//! record's row at and the N calls VarDict's `-K` added to DP there are known.
//!
//! A record is built with AF over all of DP and carries a [`Finish`] through the sort. When VarDict
//! ran with `-K`, AF becomes the ALT reads over DP less the N calls there, never below the ALT
//! reads, and GT and the FILTER labels that hold only below an AF follow. The AF can only rise, so
//! a label can only be cleared. Only VarDict's pileup output, which it writes for a lone sample,
//! tells `-K` apart, so TUMOR_NORMAL_FISHER_P is never finished.

use crate::record::{MIN_HOM_ALT_AF, allele_frequency};
use crate::vcf::Numeric;

/// What a record needs to finish its AF.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Finish {
    /// The position VarDict counted the record's row at, in VarDict's coordinates.
    pub counted_at: u64,
    /// The ALT reads and DP of each sample, the tumor (or only) sample first.
    pub samples: Vec<(i32, i32)>,
    /// The FILTER labels the record carries only because its AF is below each one's limit.
    pub gates: Vec<(&'static str, f32)>,
}

impl Finish {
    /// Appends the finish as bytes, which [`Finish::decode`] reads back.
    pub fn encode(&self, out: &mut Vec<u8>) {
        out.extend_from_slice(&self.counted_at.to_le_bytes());
        out.push(self.samples.len() as u8);
        for (alt, depth) in &self.samples {
            out.extend_from_slice(&alt.to_le_bytes());
            out.extend_from_slice(&depth.to_le_bytes());
        }
        out.push(self.gates.len() as u8);
        for (label, max_af) in &self.gates {
            out.extend_from_slice(&max_af.to_le_bytes());
            out.push(label.len() as u8);
            out.extend_from_slice(label.as_bytes());
        }
    }

    /// Reads back a finish [`Finish::encode`] wrote, its labels found among `labels`.
    pub fn decode(bytes: &[u8], labels: &[&'static str]) -> Finish {
        let word = |at: usize| <[u8; 4]>::try_from(&bytes[at..at + 4]).unwrap();
        let counted_at = u64::from_le_bytes(bytes[..8].try_into().unwrap());
        let mut at = 9;
        let samples = (0..bytes[8])
            .map(|_| {
                let sample = (
                    i32::from_le_bytes(word(at)),
                    i32::from_le_bytes(word(at + 4)),
                );
                at += 8;
                sample
            })
            .collect();
        let count = bytes[at];
        at += 1;
        let gates = (0..count)
            .filter_map(|_| {
                let max_af = f32::from_le_bytes(word(at));
                let length = bytes[at + 4] as usize;
                let label = &bytes[at + 5..at + 5 + length];
                at += 5 + length;
                labels
                    .iter()
                    .find(|known| known.as_bytes() == label)
                    .map(|&label| (label, max_af))
            })
            .collect();
        Finish {
            counted_at,
            samples,
            gates,
        }
    }

    /// The depth of each sample without the N bases counted at `counted_at`, never below its ALT
    /// reads, or `None` when no sample with ALT reads had any.
    pub fn depths(&self, no_calls: &[i32]) -> Option<Vec<i32>> {
        let mut changed = false;
        let depths = self
            .samples
            .iter()
            .zip(no_calls.iter().chain(std::iter::repeat(&0)))
            .map(|(&(alt, depth), &no_calls)| {
                if alt <= 0 || depth <= 0 || no_calls <= 0 {
                    return depth;
                }
                let without = (depth - no_calls).max(alt);
                changed |= without != depth;
                without
            })
            .collect();
        changed.then_some(depths)
    }

    /// Copies a record's VCF line into `out` with AF, GT and the FILTER labels gated by AF finished
    /// over these depths, one per sample.
    pub fn apply(&self, line: &[u8], depths: &[i32], out: &mut Vec<u8>) {
        out.clear();
        let afs: Vec<f32> = self
            .samples
            .iter()
            .zip(depths)
            .map(|(&(alt, _), &depth)| allele_frequency(alt, depth))
            .collect();
        let tumor_af = afs.first().copied().unwrap_or_else(f32::missing);
        let body = line.strip_suffix(b"\n").unwrap_or(line);
        let mut keys: Vec<&[u8]> = Vec::new();
        for (column, field) in body.split(|&byte| byte == b'\t').enumerate() {
            if column > 0 {
                out.push(b'\t');
            }
            match column {
                6 => self.filter(field, tumor_af, out),
                8 => {
                    keys = field.split(|&byte| byte == b':').collect();
                    out.extend_from_slice(field);
                }
                9.. => {
                    let sample = column - 9;
                    let (af, alt) = (afs.get(sample), self.samples.get(sample));
                    for (place, value) in field.split(|&byte| byte == b':').enumerate() {
                        if place > 0 {
                            out.push(b':');
                        }
                        match (keys.get(place).copied(), af, alt) {
                            (Some(b"AF"), Some(af), _) if !af.is_missing() => {
                                out.extend_from_slice(af.to_string().as_bytes());
                            }
                            (Some(b"GT"), Some(af), Some(&(alt, _)))
                                if alt > 0 && *af >= MIN_HOM_ALT_AF =>
                            {
                                out.extend_from_slice(b"1/1");
                            }
                            _ => out.extend_from_slice(value),
                        }
                    }
                }
                _ => out.extend_from_slice(field),
            }
        }
        out.push(b'\n');
    }

    /// Writes the FILTER column without each gated label the tumor's AF is no longer below, and
    /// PASS when none is left.
    fn filter(&self, field: &[u8], af: f32, out: &mut Vec<u8>) {
        if self.gates.is_empty() || field == b"." || field == b"PASS" {
            out.extend_from_slice(field);
            return;
        }
        let cleared = |label: &[u8]| {
            self.gates
                .iter()
                .any(|(gated, max_af)| gated.as_bytes() == label && af >= *max_af)
        };
        let start = out.len();
        for label in field.split(|&byte| byte == b';') {
            if cleared(label) {
                continue;
            }
            if out.len() > start {
                out.push(b';');
            }
            out.extend_from_slice(label);
        }
        if out.len() == start {
            out.extend_from_slice(b"PASS");
        }
    }
}

#[cfg(test)]
mod tests {
    use pretty_assertions::assert_eq;

    use super::*;
    use crate::filter::{LOW_AF, LOW_DP, STRAND_BIAS};

    const LABELS: &[&str] = &[LOW_AF, LOW_DP, STRAND_BIAS];

    fn apply(finish: &Finish, line: &str, no_calls: &[i32]) -> String {
        let mut out = Vec::new();
        match finish.depths(no_calls) {
            Some(depths) => finish.apply(line.as_bytes(), &depths, &mut out),
            None => out.extend_from_slice(line.as_bytes()),
        }
        String::from_utf8(out).unwrap()
    }

    #[test]
    fn test_a_finish_reads_back_as_it_was_written() {
        let finish = Finish {
            counted_at: 1_234_567,
            samples: vec![(3, 40), (0, 25)],
            gates: vec![(LOW_AF, 0.25), (STRAND_BIAS, 0.5)],
        };
        let mut bytes = Vec::new();
        finish.encode(&mut bytes);
        assert_eq!(Finish::decode(&bytes, LABELS), finish);
    }

    #[test]
    fn test_af_leaves_out_the_n_bases_counted_at_the_position() {
        let finish = Finish {
            counted_at: 5,
            samples: vec![(5, 20)],
            gates: vec![],
        };
        let line = "c\t5\t.\tA\tC\t.\t.\t.\tGT:AD:DP:AF:SITE_DP\t0/1:15,5:20:0.25:15\n";
        let expected = "c\t5\t.\tA\tC\t.\t.\t.\tGT:AD:DP:AF:SITE_DP\t0/1:15,5:20:0.3125:15\n";
        assert_eq!(apply(&finish, line, &[4]), expected);
    }

    #[test]
    fn test_a_line_without_n_bases_is_left_as_it_was() {
        let finish = Finish {
            counted_at: 5,
            samples: vec![(5, 20)],
            gates: vec![(LOW_AF, 0.5)],
        };
        let line = "c\t5\t.\tA\tC\t.\tLOW_AF\t.\tGT:AD:DP:AF\t0/1:15,5:20:0.25\n";
        assert_eq!(apply(&finish, line, &[0]), line);
    }

    #[test]
    fn test_depth_without_n_bases_is_never_below_the_alt_reads() {
        let finish = Finish {
            counted_at: 5,
            samples: vec![(8, 10)],
            gates: vec![],
        };
        assert_eq!(finish.depths(&[5]), Some(vec![8]));
    }

    #[test]
    fn test_gt_becomes_homozygous_once_af_reaches_its_floor() {
        let finish = Finish {
            counted_at: 5,
            samples: vec![(8, 12)],
            gates: vec![],
        };
        let line = "c\t5\t.\tA\tC\t.\t.\t.\tGT:AD:DP:AF\t0/1:2,8:12:0.666667\n";
        let expected = "c\t5\t.\tA\tC\t.\t.\t.\tGT:AD:DP:AF\t1/1:2,8:12:0.8\n";
        assert_eq!(apply(&finish, line, &[2]), expected);
    }

    #[test]
    fn test_a_gated_label_clears_once_af_reaches_its_limit_and_others_stay() {
        let finish = Finish {
            counted_at: 5,
            samples: vec![(5, 20)],
            gates: vec![(LOW_AF, 0.3), (STRAND_BIAS, 0.5)],
        };
        let line =
            "c\t5\t.\tA\tC\t.\tSTRAND_BIAS;LOW_AF;LOW_DP\t.\tGT:AD:DP:AF\t0/1:15,5:20:0.25\n";
        let expected = "c\t5\t.\tA\tC\t.\tSTRAND_BIAS;LOW_DP\t.\tGT:AD:DP:AF\t0/1:15,5:20:0.3125\n";
        assert_eq!(apply(&finish, line, &[4]), expected);
    }

    #[test]
    fn test_filter_becomes_pass_once_every_label_clears() {
        let finish = Finish {
            counted_at: 5,
            samples: vec![(5, 20)],
            gates: vec![(LOW_AF, 0.3)],
        };
        let line = "c\t5\t.\tA\tC\t.\tLOW_AF\t.\tGT:AD:DP:AF\t0/1:15,5:20:0.25\n";
        let expected = "c\t5\t.\tA\tC\t.\tPASS\t.\tGT:AD:DP:AF\t0/1:15,5:20:0.3125\n";
        assert_eq!(apply(&finish, line, &[4]), expected);
    }
}
