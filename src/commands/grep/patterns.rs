use anyhow::{bail, Result};
use log::debug;

/// Returns true if the pattern is a fixed DNA string (only ACGT).
pub(crate) fn is_fixed(pattern: &[u8]) -> bool {
    !pattern.is_empty()
        && pattern
            .iter()
            .all(|b| matches!(b, b'A' | b'C' | b'G' | b'T'))
}

/// A pattern with an optional name (from FASTA headers).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Pattern {
    pub name: Option<String>,
    pub sequence: Vec<u8>,
}
impl Pattern {
    /// An unnamed pattern.
    pub fn new(sequence: impl AsRef<[u8]>) -> Self {
        Self {
            name: None,
            sequence: sequence.as_ref().to_vec(),
        }
    }

    /// Compile the sequence into a regex.
    pub fn to_regex(&self) -> Result<regex::bytes::Regex> {
        let seq_str = std::str::from_utf8(&self.sequence)?;
        Ok(regex::bytes::Regex::new(seq_str)?)
    }

    /// Reverse complement the pattern's sequence in place.
    ///
    /// Errors if the sequence is not a fixed literal ACGT string, since
    /// reverse-complementing a regex (or an IUPAC-ambiguous pattern) is undefined.
    pub fn reverse_complement(&mut self) -> Result<()> {
        if !is_fixed(&self.sequence) {
            anyhow::bail!(
                "Cannot reverse complement pattern '{}': --rc only supports fixed ACGT patterns, not regex",
                String::from_utf8_lossy(&self.sequence)
            );
        }
        self.sequence.reverse();
        self.sequence.iter_mut().for_each(|b| {
            *b = match b {
                b'A' => b'T',
                b'T' => b'A',
                b'C' => b'G',
                b'G' => b'C',
                _ => unreachable!("is_fixed guarantees only ACGT bytes"),
            }
        });
        Ok(())
    }
}

/// A collection of patterns with convenience methods for type conversions.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct PatternCollection(pub Vec<Pattern>);
impl PatternCollection {
    pub fn bytes(&self) -> Vec<Vec<u8>> {
        self.0.iter().map(|p| p.sequence.clone()).collect()
    }

    pub fn regexes(&self) -> Result<Vec<regex::bytes::Regex>> {
        self.0.iter().map(Pattern::to_regex).collect()
    }

    /// Reverse complement every pattern in the collection, in place.
    ///
    /// Errors if any pattern is not a fixed literal ACGT string.
    pub fn reverse_complement(&mut self) -> Result<()> {
        for pattern in &mut self.0 {
            pattern.reverse_complement()?;
        }
        Ok(())
    }

    pub fn names(&self) -> Vec<String> {
        self.0
            .iter()
            .map(|p| {
                p.name.clone().unwrap_or_else(|| {
                    std::str::from_utf8(&p.sequence)
                        .expect("Non-UTF8 sequence in pattern")
                        .to_string()
                })
            })
            .collect()
    }

    pub fn len(&self) -> usize {
        self.0.len()
    }

    pub fn is_empty(&self) -> bool {
        self.0.is_empty()
    }

    pub fn iter(&self) -> std::slice::Iter<'_, Pattern> {
        self.0.iter()
    }

    /// Takes all patterns from `other` and moves them into this collection.
    pub fn ingest(&mut self, other: &mut Self) {
        self.0.append(&mut other.0);
    }

    /// Clears all patterns from this collection.
    pub fn clear(&mut self) {
        self.0.clear();
    }
}
/// The segments a pattern set is searched in.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Target {
    /// Every segment
    Any,
    /// These segments (0-based, sorted, no repeats)
    Segments(Vec<usize>),
}
impl Target {
    pub fn contains(&self, segment: usize) -> bool {
        match self {
            Self::Any => true,
            Self::Segments(segments) => segments.contains(&segment),
        }
    }

    /// The segments of this target among those selected by `mask`.
    fn restrict(&self, mask: &[bool]) -> Vec<usize> {
        (0..mask.len())
            .filter(|&i| mask[i] && self.contains(i))
            .collect()
    }
}

/// Patterns searched in the same segments.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct PatternSet {
    pub target: Target,
    pub patterns: PatternCollection,
}

/// Pattern sets, each searched in its target segments. Patterns are numbered
/// consecutively across the sets, in order.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct PatternSets(pub Vec<PatternSet>);
impl PatternSets {
    /// Adds `patterns` to the set searched in `target`, creating it if needed.
    pub fn add(&mut self, target: Target, patterns: impl IntoIterator<Item = Pattern>) {
        let mut patterns = patterns.into_iter().peekable();
        if patterns.peek().is_none() {
            return;
        }
        if let Some(set) = self.0.iter_mut().find(|s| s.target == target) {
            set.patterns.0.extend(patterns);
        } else {
            self.0.push(PatternSet {
                target,
                patterns: PatternCollection(patterns.collect()),
            });
        }
    }

    /// Primary-only, extended-only and any-segment sets (the pre-0.7 layout).
    #[cfg(test)]
    pub fn mates(
        primary: PatternCollection,
        extended: PatternCollection,
        any: PatternCollection,
    ) -> Self {
        let mut sets = Self::default();
        sets.add(Target::Segments(vec![0]), primary);
        sets.add(Target::Segments(vec![1]), extended);
        sets.add(Target::Any, any);
        sets
    }

    /// The pattern collections in numbering order.
    pub fn each(&self) -> impl Iterator<Item = &PatternCollection> {
        self.0.iter().map(|s| &s.patterns)
    }

    /// Pattern names in numbering order (see [`Self::each`]).
    pub fn names(&self) -> Vec<String> {
        self.each().flat_map(PatternCollection::names).collect()
    }

    /// The same patterns as regexes that match them literally.
    pub fn escaped(&self) -> Result<Self> {
        let escape = |set: &PatternCollection| -> Result<PatternCollection> {
            set.iter()
                .map(|p| {
                    Ok(Pattern {
                        name: p.name.clone(),
                        sequence: regex::escape(std::str::from_utf8(&p.sequence)?).into_bytes(),
                    })
                })
                .collect::<Result<_>>()
                .map(PatternCollection)
        };
        self.0
            .iter()
            .map(|s| {
                Ok(PatternSet {
                    target: s.target.clone(),
                    patterns: escape(&s.patterns)?,
                })
            })
            .collect::<Result<_>>()
            .map(Self)
    }

    /// Total number of patterns across all sets.
    pub fn len(&self) -> usize {
        self.each().map(PatternCollection::len).sum()
    }

    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    /// Reverse complement every pattern; errors on any non-ACGT pattern.
    pub fn reverse_complement(&mut self) -> Result<()> {
        self.0
            .iter_mut()
            .try_for_each(|s| s.patterns.reverse_complement())
    }

    /// Fixed-string (Aho-Corasick) matching applies when forced, or when every
    /// pattern is a plain uppercase ACGT string.
    pub fn use_fixed(&self, forced: bool) -> bool {
        let fixed = forced
            || self
                .each()
                .flat_map(PatternCollection::iter)
                .all(|p| is_fixed(&p.sequence));
        if fixed && !forced {
            debug!("All patterns are fixed strings — auto-selecting Aho-Corasick");
        }
        fixed
    }

    /// Applies `--mate`: restricts every pattern to the segments selected by
    /// `mask`, dropping patterns whose segments are all unselected, so no match
    /// can occur on an ignored segment.
    pub fn restrict(&mut self, mask: &[bool]) -> Result<()> {
        if mask.iter().all(|&m| m) {
            return Ok(());
        }
        let mut restricted = Self::default();
        for set in std::mem::take(&mut self.0) {
            let segments = set.target.restrict(mask);
            if !segments.is_empty() {
                restricted.add(Target::Segments(segments), set.patterns);
            }
        }
        if restricted.is_empty() {
            bail!("No patterns search the segments selected by `--mate`");
        }
        *self = restricted;
        Ok(())
    }
}

impl IntoIterator for PatternCollection {
    type Item = Pattern;
    type IntoIter = std::vec::IntoIter<Pattern>;
    fn into_iter(self) -> Self::IntoIter {
        self.0.into_iter()
    }
}

#[cfg(test)]
mod reverse_complement_tests {
    use super::Pattern;

    fn pattern(seq: &[u8]) -> Pattern {
        Pattern {
            name: None,
            sequence: seq.to_vec(),
        }
    }

    #[test]
    fn test_reverse_complement_basic() {
        let mut p = pattern(b"ACGT");
        p.reverse_complement().unwrap();
        assert_eq!(p.sequence, b"ACGT");

        let mut p = pattern(b"AACCGGTT");
        p.reverse_complement().unwrap();
        assert_eq!(p.sequence, b"AACCGGTT");

        let mut p = pattern(b"AAAA");
        p.reverse_complement().unwrap();
        assert_eq!(p.sequence, b"TTTT");

        let mut p = pattern(b"ACGTACGT");
        p.reverse_complement().unwrap();
        assert_eq!(p.sequence, b"ACGTACGT");

        let mut p = pattern(b"AGGT");
        p.reverse_complement().unwrap();
        assert_eq!(p.sequence, b"ACCT");
    }

    #[test]
    fn test_reverse_complement_preserves_name() {
        let mut p = Pattern {
            name: Some("my_pattern".to_string()),
            sequence: b"AGGT".to_vec(),
        };
        p.reverse_complement().unwrap();
        assert_eq!(p.name, Some("my_pattern".to_string()));
        assert_eq!(p.sequence, b"ACCT");
    }

    #[test]
    fn test_reverse_complement_rejects_regex() {
        assert!(pattern(b"AC.GT").reverse_complement().is_err());
        assert!(pattern(b"AC[GT]").reverse_complement().is_err());
        assert!(pattern(b"A{3}").reverse_complement().is_err());
        assert!(pattern(b"^ACGT").reverse_complement().is_err());
    }

    #[test]
    fn test_reverse_complement_rejects_iupac_ambiguity() {
        assert!(pattern(b"ACGN").reverse_complement().is_err());
    }

    #[test]
    fn test_reverse_complement_rejects_empty() {
        assert!(pattern(b"").reverse_complement().is_err());
    }
}

#[cfg(test)]
mod pattern_sets_tests {
    use super::{is_fixed, Pattern, PatternCollection, PatternSets, Target};

    fn pc(patterns: &[&[u8]]) -> PatternCollection {
        PatternCollection(
            patterns
                .iter()
                .map(|p| Pattern {
                    name: None,
                    sequence: p.to_vec(),
                })
                .collect(),
        )
    }

    fn sets(pat1: &[&[u8]], pat2: &[&[u8]], pat: &[&[u8]]) -> PatternSets {
        PatternSets::mates(pc(pat1), pc(pat2), pc(pat))
    }

    #[test]
    fn test_is_fixed() {
        for p in [&b"ACGTACGT"[..], b"AAAAAAAAAA", b"ACGT"] {
            assert!(is_fixed(p));
        }
        // empty, IUPAC, lowercase and regex syntax are not fixed
        for p in [
            &b""[..],
            b"ACGTNRYW",
            b"ACGN",
            b"acgt",
            b"AC.GT",
            b"AC[GT]",
            b"A{3}",
            b"^ACGT",
            b"ACG|TGA",
            b"(ACG)",
            b"AC\\dGT",
        ] {
            assert!(!is_fixed(p), "{}", String::from_utf8_lossy(p));
        }
    }

    #[test]
    fn test_use_fixed() {
        assert!(sets(&[b"ACGT", b"TTTT"], &[b"GGGG"], &[]).use_fixed(false));
        assert!(!sets(&[b"ACGT", b"AC.GT"], &[b"GGGG"], &[]).use_fixed(false));
        assert!(sets(&[], &[], &[]).use_fixed(false));
        // forcing wins over autodetection
        assert!(sets(&[b"AC.GT"], &[], &[]).use_fixed(true));
    }

    #[test]
    fn test_escaped_matches_literally() {
        let s = sets(&[b"A.GT"], &[b"A+"], &[b"ACGT"]).escaped().unwrap();
        assert_eq!(s, sets(&[b"A\\.GT"], &[b"A\\+"], &[b"ACGT"]));
        assert!(sets(&[&[0xff]], &[], &[]).escaped().is_err());
    }

    #[test]
    fn test_redistribution_noop() {
        let mut s = sets(&[b"ACGT", b"TTTT"], &[b"GGGG"], &[b"AC.GT"]);
        let before = s.clone();
        s.restrict(&[true, true]).unwrap();
        assert_eq!(s, before);
    }

    #[test]
    fn test_redistribution_m1() {
        let mut s = sets(&[b"ACGT", b"TTTT"], &[b"GGGG"], &[b"AC.GT"]);
        s.restrict(&[true, false]).unwrap();
        assert_eq!(s, sets(&[b"ACGT", b"TTTT", b"AC.GT"], &[], &[]));
    }

    #[test]
    fn test_redistribution_m2() {
        let mut s = sets(&[b"ACGT", b"TTTT"], &[b"GGGG"], &[b"AC.GT"]);
        s.restrict(&[false, true]).unwrap();
        assert_eq!(s, sets(&[], &[b"GGGG", b"AC.GT"], &[]));
    }

    #[test]
    fn test_redistribution_errors_without_patterns() {
        assert!(sets(&[], &[b"GGGG"], &[]).restrict(&[true, false]).is_err());
        assert!(sets(&[b"GGGG"], &[], &[]).restrict(&[false, true]).is_err());
    }

    #[test]
    fn test_restrict_keeps_selected_segments_of_each_target() {
        let mut s = PatternSets::default();
        s.add(Target::Any, pc(&[b"AAAA"]));
        s.add(Target::Segments(vec![0, 2]), pc(&[b"CCCC"]));
        s.add(Target::Segments(vec![1]), pc(&[b"GGGG"]));
        s.restrict(&[false, true, true]).unwrap();
        let mut want = PatternSets::default();
        want.add(Target::Segments(vec![1, 2]), pc(&[b"AAAA"]));
        want.add(Target::Segments(vec![2]), pc(&[b"CCCC"]));
        want.add(Target::Segments(vec![1]), pc(&[b"GGGG"]));
        assert_eq!(s, want);
    }

    #[test]
    fn test_add_merges_equal_targets() {
        let mut s = PatternSets::default();
        s.add(Target::Segments(vec![0]), pc(&[b"AAAA"]));
        s.add(Target::Any, pc(&[b"CCCC"]));
        s.add(Target::Segments(vec![0]), pc(&[b"GGGG"]));
        s.add(Target::Any, pc(&[]));
        assert_eq!(s.0.len(), 2);
        assert_eq!(s.names(), ["AAAA", "GGGG", "CCCC"]);
    }
}
