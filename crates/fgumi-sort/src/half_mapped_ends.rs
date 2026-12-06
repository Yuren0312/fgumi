//! The ends of a sort's half-mapped templates, and what a template-coordinate sort or merge writes
//! about them on the pairs across contigs.
//!
//! `fgumi group` joins a half-mapped template to a pair with an end where its mapped read is. A pair
//! across contigs is keyed at its lower end, so the template at its far end comes later in the file,
//! and `group` would have to hold every such pair until then. The sort reads the whole file before
//! it writes any of it, so it can say which pairs have no half-mapped template at their far end: it
//! collects the mapped end of every template it keys in the "first" form of `tc`, and sets
//! [`TemplateCoordinateTag::NO_HALF_MAPPED_FAR`] on the pairs whose far end is not among them. Only
//! the reference, position and strand count, so the bit holds whatever makes two reads copies.

use std::sync::{Arc, OnceLock};

use ahash::AHashSet;
use fgumi_raw_bam::{RawRecordView, TemplateCoordinateTag, flags, mark_half_mapped_far_end};
use parking_lot::Mutex;

/// A mapped end: its reference ID, 1-based unclipped 5' position and strand, in one word.
fn pack((tid, pos, reverse): (i32, i32, bool)) -> u64 {
    (u64::from(tid.cast_unsigned()) << 33)
        | (u64::from(pos.cast_unsigned()) << 1)
        | u64::from(reverse)
}

/// The mapped end of the template `body` is a primary of, when it is half-mapped and stamped with
/// the "first" form of `tc`; see [`HalfMappedEnds`].
#[inline]
pub(crate) fn half_mapped_end(body: &[u8]) -> Option<u64> {
    let flag = RawRecordView::new(body).flags();
    let one_mapped = (flag & flags::UNMAPPED != 0) != (flag & flags::MATE_UNMAPPED != 0);
    if flag & flags::PAIRED == 0 || !one_mapped || !flags::is_primary(flag) {
        return None;
    }
    TemplateCoordinateTag::from_aux_data(fgumi_raw_bam::aux_data_slice(body))
        .filter(TemplateCoordinateTag::is_first)
        .map(|tc| pack((tc.tid1, tc.pos1, tc.neg1)))
}

/// The distinct mapped ends of one sort's stamped half-mapped templates: collected while its
/// records are keyed, then read while they are written.
///
/// Its memory grows with the input and is not part of the sort's `--max-memory`: one word per distinct
/// end, tens of MB for millions of them.
#[derive(Debug, Default)]
pub struct HalfMappedEnds {
    collecting: Mutex<AHashSet<u64>>,
    /// The whole set, moved here by the first lookup.
    collected: OnceLock<AHashSet<u64>>,
}

impl HalfMappedEnds {
    /// Adds `ends`.
    ///
    /// # Panics
    ///
    /// Panics after the first lookup: a record written before then could carry a wrong bit.
    pub(crate) fn extend(&self, ends: impl IntoIterator<Item = u64>) {
        let mut collecting = self.collecting.lock();
        assert!(self.collected.get().is_none(), "a record was keyed after the sort began writing");
        collecting.extend(ends);
    }

    fn contains(&self, end: (i32, i32, bool)) -> bool {
        self.collected
            .get_or_init(|| std::mem::take(&mut *self.collecting.lock()))
            .contains(&pack(end))
    }
}

/// What a writer of sorted records does with [`TemplateCoordinateTag::NO_HALF_MAPPED_FAR`].
#[derive(Clone, Debug, Default)]
pub enum FarEndMark {
    /// Leave records as they are.
    #[default]
    Keep,
    /// Clear the bit: the inputs were sorted apart, so each one's bit says nothing of the others.
    Clear,
    /// Set the bit on the pairs whose far end is not in the set, and clear it on the others.
    From(Arc<HalfMappedEnds>),
}

impl FarEndMark {
    /// Whether [`Self::apply`] may change a record.
    #[must_use]
    pub fn rewrites(&self) -> bool {
        !matches!(self, Self::Keep)
    }

    /// Applies this to `record`, a whole BAM record without its `block_size`.
    #[inline]
    pub fn apply(&self, record: &mut [u8]) {
        match self {
            Self::Keep => {}
            Self::Clear => mark_half_mapped_far_end(record, |_| false),
            Self::From(ends) => {
                mark_half_mapped_far_end(record, |tc| !ends.contains((tc.tid2, tc.pos2, tc.neg2)));
            }
        }
    }
}
