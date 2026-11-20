//! Compact held form of a locus's harvested reads (#56): every read waits for genotyping as one
//! allocation with its sequence 4-bit packed, and is decoded back to a [`RawReadRecord`] per use.

use super::LocusHarvestInput;
use super::types::RawReadRecord;
use crate::catalog::LocusSpec;
use crate::genotype::LocusRefContext;

/// `BAM` 4-bit base codes.
const NT16: &[u8; 16] = b"=ACMGRSVTWYHKDBN";

/// `NT16` code of each byte, `16` for a byte outside it.
const CODE: [u8; 256] = {
    let mut t = [16_u8; 256];
    let mut i: u8 = 0;
    while i < 16 {
        t[NT16[i as usize] as usize] = i;
        i += 1;
    }
    t
};

/// One held read: [`RawReadRecord`] scalars plus one blob of `qname | seq | qual | CIGAR`.
#[derive(Debug, Clone, PartialEq)]
pub struct HeldRead {
    blob: Box<[u8]>,
    qname_len: usize,
    seq_len: usize,
    qual_len: usize,
    /// `seq` is held as `NT16` nibbles (else verbatim: a byte outside the alphabet).
    packed: bool,
    has_sa: bool,
    off_target: bool,
    flag: u16,
    mapq: u8,
    hp: Option<u8>,
    ref_id: i32,
    next_ref_id: i32,
    tlen: i32,
    lead_soft_clip: u32,
    trail_soft_clip: u32,
    rq: Option<f32>,
    cpg_meth: Option<f32>,
    pos0: i64,
    end0: i64,
    next_pos0: i64,
}

fn pack_seq(seq: &[u8], blob: &mut Vec<u8>) {
    for pair in seq.chunks(2) {
        let code = |i: usize| pair.get(i).map_or(0, |&b| CODE[usize::from(b)]);
        blob.push((code(0) << 4) | code(1));
    }
}

fn unpack_seq(nibbles: &[u8], len: usize) -> Vec<u8> {
    let base = |n: u8| NT16[usize::from(n & 0xF)];
    let mut seq: Vec<u8> = nibbles
        .iter()
        .flat_map(|&b| [base(b >> 4), base(b)])
        .collect();
    seq.truncate(len);
    seq
}

impl HeldRead {
    /// Packs `r`; [`Self::decode`] gives it back exactly.
    #[must_use]
    pub fn new(r: RawReadRecord) -> Self {
        let RawReadRecord {
            qname,
            seq,
            qual,
            ref_id,
            pos0,
            end0,
            mapq,
            flag,
            next_ref_id,
            next_pos0,
            tlen,
            hp,
            rq,
            cpg_meth,
            has_sa,
            lead_soft_clip,
            trail_soft_clip,
            cigar_ops,
            off_target,
        } = r;
        let packed = seq.iter().all(|&b| CODE[usize::from(b)] < 16);
        let seq_bytes = if packed {
            seq.len().div_ceil(2)
        } else {
            seq.len()
        };
        let mut blob =
            Vec::with_capacity(qname.len() + seq_bytes + qual.len() + 4 * cigar_ops.len());
        blob.extend_from_slice(&qname);
        if packed {
            pack_seq(&seq, &mut blob);
        } else {
            blob.extend_from_slice(&seq);
        }
        blob.extend_from_slice(&qual);
        blob.extend(cigar_ops.iter().flat_map(|op| op.to_le_bytes()));
        Self {
            blob: blob.into_boxed_slice(),
            qname_len: qname.len(),
            seq_len: seq.len(),
            qual_len: qual.len(),
            packed,
            has_sa,
            off_target,
            flag,
            mapq,
            hp,
            ref_id,
            next_ref_id,
            tlen,
            lead_soft_clip,
            trail_soft_clip,
            rq,
            cpg_meth,
            pos0,
            end0,
            next_pos0,
        }
    }

    /// `self` with its `cpg_meth` replaced.
    #[must_use]
    pub const fn with_cpg_meth(mut self, cpg_meth: Option<f32>) -> Self {
        self.cpg_meth = cpg_meth;
        self
    }

    /// The read as pushed.
    #[must_use]
    pub fn decode(&self) -> RawReadRecord {
        let rest = &self.blob[self.qname_len..];
        let seq_bytes = if self.packed {
            self.seq_len.div_ceil(2)
        } else {
            self.seq_len
        };
        let (seq, rest) = rest.split_at(seq_bytes);
        let (qual, cigar) = rest.split_at(self.qual_len);
        RawReadRecord {
            seq: if self.packed {
                unpack_seq(seq, self.seq_len)
            } else {
                seq.to_vec()
            },
            qual: qual.to_vec(),
            cigar_ops: cigar
                .as_chunks::<4>()
                .0
                .iter()
                .map(|&c| u32::from_le_bytes(c))
                .collect(),
            ..self.head()
        }
    }

    /// The read without its sequence, qualities and `CIGAR` (left empty): name, flags, placement.
    #[must_use]
    pub fn head(&self) -> RawReadRecord {
        RawReadRecord {
            qname: self.blob[..self.qname_len].to_vec(),
            seq: Vec::new(),
            qual: Vec::new(),
            ref_id: self.ref_id,
            pos0: self.pos0,
            end0: self.end0,
            mapq: self.mapq,
            flag: self.flag,
            next_ref_id: self.next_ref_id,
            next_pos0: self.next_pos0,
            tlen: self.tlen,
            hp: self.hp,
            rq: self.rq,
            cpg_meth: self.cpg_meth,
            has_sa: self.has_sa,
            lead_soft_clip: self.lead_soft_clip,
            trail_soft_clip: self.trail_soft_clip,
            cigar_ops: Vec::new(),
            off_target: self.off_target,
        }
    }
}

/// A locus's harvested reads, held compactly until genotyping (in push order).
#[derive(Debug, Clone, Default, PartialEq)]
pub struct ReadBag(Vec<HeldRead>);

impl ReadBag {
    /// Holds `r` after the reads already in the bag.
    pub fn push(&mut self, r: RawReadRecord) {
        self.0.push(HeldRead::new(r));
    }

    /// Holds an already packed read after the reads already in the bag.
    pub fn push_held(&mut self, r: HeldRead) {
        self.0.push(r);
    }

    /// Number of held reads.
    #[must_use]
    pub fn len(&self) -> usize {
        self.0.len()
    }

    /// `true` when no read is held.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.0.is_empty()
    }

    /// The held reads decoded, in push order, exactly as pushed.
    #[must_use]
    pub fn to_records(&self) -> Vec<RawReadRecord> {
        self.0.iter().map(HeldRead::decode).collect()
    }

    /// `(SAM flag, sequence length, TLEN)` of every held read, in push order: nothing is unpacked.
    pub fn shapes(&self) -> impl Iterator<Item = (u16, usize, i32)> + '_ {
        self.0.iter().map(|r| (r.flag, r.seq_len, r.tlen))
    }

    /// Every held read's [`HeldRead::head`], in push order: no sequence is unpacked.
    #[must_use]
    pub fn heads(&self) -> Vec<RawReadRecord> {
        self.0.iter().map(HeldRead::head).collect()
    }
}

impl From<Vec<RawReadRecord>> for ReadBag {
    fn from(reads: Vec<RawReadRecord>) -> Self {
        Self(reads.into_iter().map(HeldRead::new).collect())
    }
}

/// A locus input the batch genotyper visits once per pass; a held locus decodes per visit.
pub trait LocusSource: Sync {
    /// The locus genotyped.
    fn locus(&self) -> &LocusSpec;
    /// Runs `f` on the locus's [`LocusHarvestInput`].
    fn with_input<R>(&self, f: impl FnOnce(LocusHarvestInput<'_>) -> R) -> R;
}

impl LocusSource for LocusHarvestInput<'_> {
    fn locus(&self) -> &LocusSpec {
        self.locus
    }

    fn with_input<R>(&self, f: impl FnOnce(LocusHarvestInput<'_>) -> R) -> R {
        f(*self)
    }
}

/// A locus whose reads are held in a [`ReadBag`].
#[derive(Debug, Clone, Copy)]
pub struct HeldLocusInput<'a> {
    /// Target locus specification.
    pub locus: &'a LocusSpec,
    /// Reference window and unpatched `VCF` `REF` context.
    pub ref_ctx: &'a LocusRefContext,
    /// Harvested locus + paralog reads.
    pub reads: &'a ReadBag,
}

impl LocusSource for HeldLocusInput<'_> {
    fn locus(&self) -> &LocusSpec {
        self.locus
    }

    fn with_input<R>(&self, f: impl FnOnce(LocusHarvestInput<'_>) -> R) -> R {
        let reads = self.reads.to_records();
        f(LocusHarvestInput {
            locus: self.locus,
            ref_ctx: self.ref_ctx,
            reads: &reads,
        })
    }
}

#[cfg(test)]
#[path = "read_bag_tests.rs"]
mod tests;
