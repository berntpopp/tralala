//! Light decode of a `CRAM` container for the sink sweep (`CRAM` 3.0/3.1 specification §10):
//! each record's contig, position, flags, mapping quality, name, `CIGAR`, bases and `dx` tag,
//! without its quality scores or other tags, whose blocks are never decompressed. Every field
//! equals what the `noodles` decode gives once re-encoded as `BAM` and parsed
//! ([`crate::bam::BamRecord`]). What it does not handle (a multi-reference slice, no external
//! reference, an unknown encoding or block codec) is an error, and the caller decodes that
//! container with `noodles` instead.

use std::borrow::Cow;
use std::io::Result;
use std::sync::Arc;

use md5::{Digest, Md5};
use rustc_hash::{FxHashMap, FxHashSet};

use crate::cram_blocks::{decode_block, read_block, slice_parts};
use crate::cram_map::{CompressionMap, Enc, SliceHeader, Streams, skippable};
use crate::rans_nx16::{Src, bad};

#[path = "cram_lite_out.rs"]
mod out;
#[cfg(test)]
#[path = "cram_lite_tests.rs"]
mod tests;
pub(crate) use out::LiteRecords;
use out::{Pending, SliceRef, resolve_mates};

/// The data series the light decode reads, in [`SERIES`] order.
const SERIES: [&[u8; 2]; 27] = [
    b"BF", b"CF", b"RL", b"AP", b"RG", b"RN", b"MF", b"NS", b"NP", b"TS", b"NF", b"TL", b"FN",
    b"FC", b"FP", b"BA", b"QS", b"BS", b"IN", b"DL", b"RS", b"SC", b"PD", b"HC", b"BB", b"QQ",
    b"MQ",
];
const BF: usize = 0;
const CF: usize = 1;
const RL: usize = 2;
const AP: usize = 3;
const RG: usize = 4;
const RN: usize = 5;
const MF: usize = 6;
const NS: usize = 7;
const NP: usize = 8;
const TS: usize = 9;
const NF: usize = 10;
const TL: usize = 11;
const FN: usize = 12;
const FC: usize = 13;
const FP: usize = 14;
const BA: usize = 15;
const QS: usize = 16;
const BS: usize = 17;
const IN: usize = 18;
const DL: usize = 19;
const RS: usize = 20;
const SC: usize = 21;
const PD: usize = 22;
const HC: usize = 23;
const BB: usize = 24;
const QQ: usize = 25;
const MQ: usize = 26;

/// `dx` tag keys (`dx` with any `BAM` type) start with these two bytes.
const DX: [u8; 2] = *b"dx";

/// What reading a tag does: keep its value (`dx`), leave it out, or read and drop it.
#[derive(Clone, Copy, PartialEq)]
enum TagUse {
    Keep,
    Skip,
    Drop,
}

fn tag_key(k: [u8; 3]) -> i32 {
    (i32::from(k[0]) << 16) | (i32::from(k[1]) << 8) | i32::from(k[2])
}

/// The compression header and which series and tags a light decode can leave unread.
pub(crate) struct Plan {
    map: CompressionMap,
    skip_scores: bool,
    skip_score_runs: bool,
    tags: FxHashMap<i32, TagUse>,
}

impl Plan {
    fn new(map: CompressionMap) -> Self {
        let is_dx = |k: i32| (k >> 8) == tag_key([DX[0], DX[1], 0]) >> 8;
        let used = map.used_blocks(&[*b"QS", *b"QQ"], is_dx);
        let skip = |key: &[u8; 2]| map.series.get(key).is_none_or(|e| skippable(e, &used));
        let skip_scores = skip(b"QS");
        let skip_score_runs = skip(b"QQ");
        let tags = map
            .tags
            .iter()
            .map(|(&k, e)| {
                let u = if is_dx(k) {
                    TagUse::Keep
                } else if skippable(e, &used) {
                    TagUse::Skip
                } else {
                    TagUse::Drop
                };
                (k, u)
            })
            .collect();
        Self {
            map,
            skip_scores,
            skip_score_runs,
            tags,
        }
    }
}

/// One read feature (§10.6) as the sequence and `CIGAR` builders need it.
struct Feat<'b> {
    code: u8,
    /// 1-based read position.
    pos: usize,
    len: usize,
    base: u8,
    bases: Cow<'b, [u8]>,
}

/// Decoder state of one slice.
struct Dec<'p, 'b> {
    plan: &'p Plan,
    ser: Vec<Enc<usize>>,
    tags: FxHashMap<i32, (Enc<usize>, TagUse)>,
    st: Streams<'b>,
    feats: Vec<Feat<'b>>,
}

fn to_usize(v: i32) -> Result<usize> {
    usize::try_from(v).map_err(|_| bad("negative value"))
}

impl<'b> Dec<'_, 'b> {
    fn int(&mut self, s: usize) -> Result<i32> {
        self.st.int(&self.ser[s])
    }

    fn quals(&mut self, n: usize) -> Result<()> {
        if !self.plan.skip_scores {
            self.st.bytes_n(&self.ser[QS], n)?;
        }
        Ok(())
    }

    fn feature(&mut self, prev: usize) -> Result<Feat<'b>> {
        let code = self.st.byte(&self.ser[FC])?;
        let pos = prev + to_usize(self.int(FP)?)?;
        let mut f = Feat {
            code,
            pos,
            len: 0,
            base: 0,
            bases: Cow::Borrowed(&[]),
        };
        match code {
            b'B' => {
                f.base = self.st.byte(&self.ser[BA])?;
                self.quals(1)?;
            }
            b'X' => f.base = self.st.byte(&self.ser[BS])?,
            b'i' => f.base = self.st.byte(&self.ser[BA])?,
            b'Q' => self.quals(1)?,
            b'D' => f.len = to_usize(self.int(DL)?)?,
            b'N' => f.len = to_usize(self.int(RS)?)?,
            b'P' => f.len = to_usize(self.int(PD)?)?,
            b'H' => f.len = to_usize(self.int(HC)?)?,
            b'I' => f.bases = self.st.array(&self.ser[IN])?,
            b'S' => f.bases = self.st.array(&self.ser[SC])?,
            b'b' => f.bases = self.st.array(&self.ser[BB])?,
            b'q' if !self.plan.skip_score_runs => drop(self.st.array(&self.ser[QQ])?),
            b'q' => {}
            _ => return Err(bad("read feature code")),
        }
        f.len = f.len.max(f.bases.len());
        Ok(f)
    }

    /// The `dx` value of the record's tag line, reading or leaving out the other tags.
    fn tags(&mut self) -> Result<Option<i32>> {
        let line = to_usize(self.int(TL)?)?;
        let keys = self
            .plan
            .map
            .tag_lines
            .get(line)
            .ok_or_else(|| bad("tag line"))?;
        let mut dx = None;
        for &k in keys {
            let (enc, u) = self
                .tags
                .get(&tag_key(k))
                .ok_or_else(|| bad("tag encoding"))?;
            match u {
                TagUse::Skip => {}
                TagUse::Drop => drop(self.st.array(enc)?),
                TagUse::Keep => dx = out::dx_value(k, &self.st.array(enc)?)?,
            }
        }
        Ok(dx)
    }

    /// One record's fields up to its read data (§10.2-10.5).
    fn head(&mut self, pending: &mut Pending, prev_start: &mut i64) -> Result<()> {
        pending.bf = u16::try_from(self.int(BF)?).map_err(|_| bad("BAM flags"))?;
        pending.cf = self.int(CF)?;
        pending.rl = to_usize(self.int(RL)?)?;
        let ap = i64::from(self.int(AP)?);
        let start = if self.plan.map.ap_delta {
            *prev_start + ap
        } else {
            ap
        };
        *prev_start = start;
        let start = u64::try_from(start).map_err(|_| bad("alignment start"))?;
        pending.start = Some(start).filter(|&s| s > 0);
        self.int(RG)?;
        pending.name = None;
        if self.plan.map.names_stored {
            pending.name = Some(self.st.array(&self.ser[RN])?.into_owned());
        }
        pending.nf = None;
        if pending.cf & 0x2 != 0 {
            let mf = self.int(MF)?;
            let reverse = if mf & 0x1 != 0 { 0x20 } else { 0 };
            let unmapped = if mf & 0x2 != 0 { 0x8 } else { 0 };
            pending.bf |= reverse | unmapped;
            if !self.plan.map.names_stored {
                pending.name = Some(self.st.array(&self.ser[RN])?.into_owned());
            }
            for s in [NS, NP, TS] {
                self.int(s)?;
            }
        } else if pending.cf & 0x4 != 0 {
            pending.nf = Some(to_usize(self.int(NF)?)?);
        }
        pending.name = pending.name.take().filter(|n| n.as_slice() != b"*");
        pending.dx = self.tags()?;
        Ok(())
    }

    /// The record's read data: features, mapping quality, bases of an unmapped read.
    fn body(&mut self, pending: &mut Pending) -> Result<()> {
        self.feats.clear();
        if pending.bf & 0x4 == 0 {
            let mut prev = 0;
            for _ in 0..to_usize(self.int(FN)?)? {
                let f = self.feature(prev)?;
                prev = f.pos;
                self.feats.push(f);
            }
            pending.mapq = u8::try_from(self.int(MQ)?).map_err(|_| bad("mapping quality"))?;
            pending.bases = None;
        } else {
            pending.mapq = 255;
            pending.bases = Some(self.st.bytes_n(&self.ser[BA], pending.rl)?.into_owned());
        }
        if pending.cf & 0x1 != 0 {
            self.quals(pending.rl)?;
        }
        Ok(())
    }
}

/// The block ids a light decode never reads (left compressed).
fn unread_blocks(plan: &Plan) -> FxHashSet<i32> {
    let mut ids = Vec::new();
    let qs = plan
        .skip_scores
        .then(|| plan.map.series.get(b"QS"))
        .flatten();
    let qq = plan
        .skip_score_runs
        .then(|| plan.map.series.get(b"QQ"))
        .flatten();
    let tags = plan.tags.iter().filter(|(_, u)| **u == TagUse::Skip);
    for e in qs
        .into_iter()
        .chain(qq)
        .chain(tags.filter_map(|(k, _)| plan.map.tags.get(k)))
    {
        e.blocks(&mut ids);
    }
    ids.into_iter().copied().collect()
}

/// External blocks with their content ids.
type ExtBlocks<'c> = Vec<(i32, Cow<'c, [u8]>)>;

/// The slice header, core block and the external blocks a light decode reads, decompressed.
fn slice_blocks<'c>(
    plan: &Plan,
    src: &'c [u8],
) -> Result<(SliceHeader, Cow<'c, [u8]>, ExtBlocks<'c>)> {
    let unread = unread_blocks(plan);
    let parts = slice_parts(src, |id| !unread.contains(&id))?;
    let (header, (core, ext)) = parts.ok_or_else(|| bad("block codec"))?;
    Ok((SliceHeader::parse(header)?, core, ext))
}

/// `MD5` of `bases` with lowercase letters made uppercase and bytes outside `!`..=`~` left out
/// (`SAM` specification §1.3.2).
fn normalized_md5(bases: &[u8]) -> [u8; 16] {
    let buf: Vec<u8> = bases
        .iter()
        .filter(|b| b.is_ascii_graphic())
        .map(u8::to_ascii_uppercase)
        .collect();
    Md5::digest(&buf).into()
}

/// The reference bases a slice's reads are rebuilt against and the 1-based position of the
/// first: the contig bases from `contig`'s first (`MD5` checked when the header has one), the
/// embedded reference block, or none (reads then carry every base).
fn slice_reference<'r>(
    h: &SliceHeader,
    contig: Option<(&'r [u8], u64)>,
    ext: &'r ExtBlocks<'_>,
    required: bool,
) -> Result<SliceRef<'r>> {
    if h.ref_id < 0 {
        return Ok((None, 1));
    }
    if !required {
        let embedded = ext
            .iter()
            .find(|(id, _)| *id == h.embedded_ref && h.embedded_ref >= 0);
        let first = u64::try_from(h.start).map_err(|_| bad("slice start"))?;
        return Ok((embedded.map(|(_, b)| b.as_ref()), first));
    }
    let (bases, first) = contig.ok_or_else(|| bad("no reference for the slice"))?;
    if h.md5 != [0; 16] {
        let first = usize::try_from(first).map_err(|_| bad("slice span"))?;
        let start = to_usize(h.start)?
            .checked_sub(first)
            .ok_or_else(|| bad("slice span"))?;
        let end = start + to_usize(h.span)?;
        let span = bases.get(start..end).ok_or_else(|| bad("slice span"))?;
        if normalized_md5(span) != h.md5 {
            return Err(bad("reference sequence checksum mismatch"));
        }
    }
    Ok((Some(bases), first))
}

/// Series encodings in [`SERIES`] order and tag encodings, by tag key.
type Resolved = (Vec<Enc<usize>>, FxHashMap<i32, (Enc<usize>, TagUse)>);

/// Resolves every series and tag encoding to the slice's block indices.
fn resolve(plan: &Plan, ext: &ExtBlocks<'_>) -> Resolved {
    let at: FxHashMap<i32, usize> = ext
        .iter()
        .enumerate()
        .map(|(i, (id, _))| (*id, i))
        .collect();
    let f = |id: &i32| at.get(id).copied().unwrap_or(usize::MAX);
    let ser = SERIES
        .iter()
        .map(|k| {
            plan.map
                .series
                .get(*k)
                .map_or(Enc::Unknown, |e| e.map_ids(&f))
        })
        .collect();
    let tags = plan
        .tags
        .iter()
        .filter_map(|(k, u)| Some((*k, (plan.map.tags.get(k)?.map_ids(&f), *u))))
        .collect();
    (ser, tags)
}

/// Reference bases of contig `ref_id` covering the 1-based closed `(start, span)` of a slice
/// (the reference it is decoded against) and the 1-based position of their first base.
pub(crate) type Contig<'a> =
    &'a dyn Fn(usize, (u64, u64)) -> Result<(Arc<noodles_fasta::record::Sequence>, u64)>;

/// Light-decodes slice `src`, appending its records to `out`.
fn decode_slice(plan: &Plan, src: &[u8], contig: Contig<'_>, out: &mut LiteRecords) -> Result<()> {
    let (header, core, ext) = slice_blocks(plan, src)?;
    if header.ref_id < -1 {
        return Err(bad("multi-reference slice"));
    }
    let ref_id = usize::try_from(header.ref_id).ok();
    let required = plan.map.ref_required;
    let window = (u64::try_from(header.start), u64::try_from(header.span));
    let window = window.0.ok().zip(window.1.ok()).unwrap_or_default();
    let seq = ref_id.filter(|_| required);
    let seq = seq.map(|id| contig(id, window)).transpose()?;
    let contig_bases = seq.as_ref().map(|(s, first)| (s.as_ref().as_ref(), *first));
    let reference = slice_reference(&header, contig_bases, &ext, required)?;
    let (ser, tags) = resolve(plan, &ext);
    let mut dec = Dec {
        plan,
        ser,
        tags,
        st: Streams::new(&core, ext.iter().map(|(_, c)| c.as_ref()).collect()),
        feats: Vec::new(),
    };
    // The count is untrusted: a huge one fails on its first missing record, not in `alloc`.
    let mut pending = Vec::with_capacity(header.records.min(1 << 12));
    let ap0 = if plan.map.ap_delta && ref_id.is_some() {
        header.start
    } else {
        0
    };
    let mut prev_start = i64::from(ap0);
    for _ in 0..header.records {
        let mut p = Pending::default();
        dec.head(&mut p, &mut prev_start)?;
        dec.body(&mut p)?;
        p.store(&dec.feats, (reference, &plan.map.subst), out)?;
        pending.push(p);
    }
    dec.st.core_consumed()?;
    resolve_mates(&mut pending, header.counter, ref_id, out)
}

/// Light-decodes every slice of a container (`body`: its bytes after the container header).
pub(crate) fn decode_container(
    body: &[u8],
    landmarks: &[usize],
    contig: Contig<'_>,
) -> Result<LiteRecords> {
    let first = landmarks.first().copied().unwrap_or(body.len());
    let mut src = Src(body.get(..first).ok_or_else(|| bad("landmark"))?);
    let block = read_block(&mut src)?;
    let data = decode_block(&block)?.ok_or_else(|| bad("compression header codec"))?;

    let plan = Plan::new(CompressionMap::parse(&data)?);
    let mut out = LiteRecords::default();
    for (i, &start) in landmarks.iter().enumerate() {
        let end = landmarks.get(i + 1).copied().unwrap_or(body.len());
        let src = body.get(start..end).ok_or_else(|| bad("landmark"))?;
        decode_slice(&plan, src, contig, &mut out)?;
    }
    Ok(out)
}
