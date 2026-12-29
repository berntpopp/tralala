//! Direct `CRAM` 3.0/3.1 container decoder (`CRAM` specification §10): supports header-only,
//! light (`dx` + bases/CIGAR, skipping quality/other tag blocks), and full modes, including
//! multi-reference slices (`ref_id == -2`). Every decoded field matches `noodles` re-encoded as
//! `BAM` ([`crate::bam::BamRecord`]). The error says what the caller does next: `Unsupported` (a
//! codec or encoding we lack) decodes with `noodles`, `NotFound` (bases past the reference
//! window) retries with the whole contig, any other (corrupt data, wrong reference) is final.

use std::borrow::Cow;
use std::io::Result;
use std::sync::Arc;

use rustc_hash::{FxHashMap, FxHashSet};

use crate::cram_blocks::{decode_block, read_block, slice_bytes, slice_parts};
use crate::cram_map::{CompressionMap, Enc, SliceHeader, Streams, TagKey, skippable};
use crate::rans_nx16::{Src, bad, unsupported};

#[path = "cram_lite_out.rs"]
mod out;
#[cfg(test)]
#[path = "cram_lite_tests.rs"]
mod tests;
pub(crate) use out::LiteRecords;
use out::{Pending, RefCache, SliceRef, bad_ref, resolve_mates};

/// The data series the light decode reads, in [`SERIES`] order.
const SERIES: [&[u8; 2]; 28] = [
    b"BF", b"CF", b"RL", b"AP", b"RG", b"RN", b"MF", b"NS", b"NP", b"TS", b"NF", b"TL", b"FN",
    b"FC", b"FP", b"BA", b"QS", b"BS", b"IN", b"DL", b"RS", b"SC", b"PD", b"HC", b"BB", b"QQ",
    b"MQ", b"RI",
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
const RI: usize = 27;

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

/// Which fields [`decode_container`] populates: `Headers` skips bases, `CIGAR` arrays,
/// qualities, tags and all `FASTA` reads; `Light` adds bases, `CIGAR` and `dx`; `Full` adds
/// qualities, mate fields and all `tralala`-used aux tags.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum DecodeLevel {
    Headers,
    Light,
    Full,
}

/// Tag names (`2` bytes) [`crate::bam::BamRecord::decode_aux`] reads in full mode.
fn keep_tag(k: i32, level: DecodeLevel) -> bool {
    let b0 = u8::try_from((k >> 16) & 0xff).unwrap_or(0);
    let b1 = u8::try_from((k >> 8) & 0xff).unwrap_or(0);
    let name = [b0, b1];
    match level {
        DecodeLevel::Headers => false,
        DecodeLevel::Light => name == DX,
        DecodeLevel::Full => crate::bam::USED_AUX_TAGS.contains(&name),
    }
}

/// Series left unread in light mode (qualities, read group, mate coordinates).
const LIGHT_SKIP: &[[u8; 2]] = &[*b"QS", *b"QQ", *b"RG", *b"NS", *b"NP"];
/// Series left unread in header-only mode (also read names, bases, substitutions, pads, hard clips).
const HEADERS_SKIP: &[[u8; 2]] = &[
    *b"QS", *b"QQ", *b"RN", *b"BA", *b"BS", *b"BB", *b"PD", *b"HC", *b"RG", *b"NS", *b"NP",
];

/// The compression header and which series and tags the decoder can leave unread.
pub(crate) struct Plan {
    map: CompressionMap,
    level: DecodeLevel,
    skip_mask: u32,
    tags: FxHashMap<i32, TagUse>,
}

impl Plan {
    fn new(map: CompressionMap, level: DecodeLevel) -> Self {
        let skip_series: &[[u8; 2]] = match level {
            DecodeLevel::Full => &[],
            DecodeLevel::Light => LIGHT_SKIP,
            DecodeLevel::Headers => HEADERS_SKIP,
        };
        let used = map.used_blocks(skip_series, |k| keep_tag(k, level));
        let mut skip_mask = 0_u32;
        for (idx, &key) in SERIES.iter().enumerate() {
            if skip_series.contains(key) && map.series.get(key).is_none_or(|e| skippable(e, &used))
            {
                skip_mask |= 1_u32 << idx;
            }
        }
        let tags = map
            .tags
            .iter()
            .map(|(&k, e)| {
                let u = if keep_tag(k, level) {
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
            level,
            skip_mask,
            tags,
        }
    }

    #[inline]
    fn skips(&self, series: usize) -> bool {
        (self.skip_mask >> series) & 1 != 0
    }
}

/// One read feature (§10.6) as the sequence, quality and `CIGAR` builders need it.
struct Feat<'b> {
    code: u8,
    /// 1-based read position.
    pos: usize,
    len: usize,
    base: u8,
    qual: u8,
    bases: Cow<'b, [u8]>,
}

/// Pre-resolved non-`Skip` tag lines (`None` = line contains an unknown tag encoding).
type ResolvedTagLines = Vec<Option<Vec<(TagKey, Enc<usize>, TagUse)>>>;

/// Decoder state of one slice.
struct Dec<'p, 'b> {
    plan: &'p Plan,
    ser: Vec<Enc<usize>>,
    tag_lines: ResolvedTagLines,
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
        if !self.plan.skips(QS) {
            self.st.bytes_n(&self.ser[QS], n)?;
        }
        Ok(())
    }

    fn read_name(&mut self, pending: &mut Pending, names_out: &mut Vec<u8>) -> Result<()> {
        if self.plan.level == DecodeLevel::Headers {
            if !self.plan.skips(RN) {
                drop(self.st.array(&self.ser[RN])?);
            }
        } else {
            let rn = self.st.array(&self.ser[RN])?;
            if rn.as_ref() != b"*" {
                let s = names_out.len();
                names_out.extend_from_slice(&rn);
                pending.name = Some(s..names_out.len());
            }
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
            qual: 0xff,
            bases: Cow::Borrowed(&[]),
        };
        let full = self.plan.level == DecodeLevel::Full;
        match code {
            b'B' => {
                if !self.plan.skips(BA) {
                    f.base = self.st.byte(&self.ser[BA])?;
                }
                if full {
                    f.qual = self.st.byte(&self.ser[QS])?;
                } else {
                    self.quals(1)?;
                }
            }
            b'X' if !self.plan.skips(BS) => f.base = self.st.byte(&self.ser[BS])?,
            b'i' if !self.plan.skips(BA) => f.base = self.st.byte(&self.ser[BA])?,
            b'Q' if full => f.qual = self.st.byte(&self.ser[QS])?,
            b'Q' => self.quals(1)?,
            b'D' => f.len = to_usize(self.int(DL)?)?,
            b'N' => f.len = to_usize(self.int(RS)?)?,
            b'P' if !self.plan.skips(PD) => f.len = to_usize(self.int(PD)?)?,
            b'H' if !self.plan.skips(HC) => f.len = to_usize(self.int(HC)?)?,
            b'I' => f.bases = self.st.array(&self.ser[IN])?,
            b'S' => f.bases = self.st.array(&self.ser[SC])?,
            b'b' if self.plan.level != DecodeLevel::Headers => {
                f.bases = self.st.array(&self.ser[BB])?;
            }
            b'b' if !self.plan.skips(BB) => drop(self.st.array(&self.ser[BB])?),
            b'q' if full => f.bases = self.st.array(&self.ser[QQ])?,
            b'q' if !self.plan.skips(QQ) => drop(self.st.array(&self.ser[QQ])?),
            b'X' | b'i' | b'P' | b'H' | b'b' | b'q' => {}
            _ => return Err(bad("read feature code")),
        }
        f.len = f.len.max(f.bases.len());
        Ok(f)
    }

    /// Reads the record's tag line, keeping `dx` (light) or all `tralala` aux tags (full).
    fn tags(&mut self, pending: &mut Pending, aux_out: &mut Vec<u8>, keep_rec: bool) -> Result<()> {
        let line_idx = to_usize(self.int(TL)?)?;
        let line = self
            .tag_lines
            .get(line_idx)
            .ok_or_else(|| bad("tag line"))?
            .as_ref()
            .ok_or_else(|| bad("tag encoding"))?;
        let aux_start = aux_out.len();
        let mut dx = None;
        for &(k, ref enc, u) in line {
            match u {
                TagUse::Skip => {}
                TagUse::Drop => drop(self.st.array(enc)?),
                TagUse::Keep if !keep_rec => drop(self.st.array(enc)?),
                TagUse::Keep if self.plan.level == DecodeLevel::Full => {
                    let v = self.st.array(enc)?;
                    aux_out.extend_from_slice(&k);
                    aux_out.extend_from_slice(&v);
                    if matches!(k[2], b'Z' | b'H') && v.last() != Some(&0) {
                        aux_out.push(0);
                    }
                }
                TagUse::Keep => dx = out::dx_value(k, &self.st.array(enc)?)?,
            }
        }
        pending.dx = dx;
        pending.aux = aux_start..aux_out.len();
        Ok(())
    }

    /// One record's fields up to its read data (§10.2-10.5).
    fn head(
        &mut self,
        pending: &mut Pending,
        (slice_ref_id, keep_rec): (i32, bool),
        prev_start: &mut i64,
        out: &mut LiteRecords,
    ) -> Result<()> {
        pending.bf = u16::try_from(self.int(BF)?).map_err(|_| bad("BAM flags"))?;
        pending.cf = self.int(CF)?;
        let multi_ref = slice_ref_id == -2;
        pending.ref_id = if multi_ref {
            usize::try_from(self.int(RI)?).ok()
        } else {
            usize::try_from(slice_ref_id).ok()
        };
        pending.rl = to_usize(self.int(RL)?)?;
        if pending.rl > crate::bam::MAX_BAM_BLOCK_SIZE as usize {
            return Err(bad("read length"));
        }
        let ap = i64::from(self.int(AP)?);
        let start = if self.plan.map.ap_delta {
            *prev_start + ap
        } else {
            ap
        };
        *prev_start = start;
        let start = u64::try_from(start).map_err(|_| bad("alignment start"))?;
        pending.start = Some(start).filter(|&s| s > 0);
        if !self.plan.skips(RG) {
            self.int(RG)?;
        }
        pending.name = None;
        if self.plan.map.names_stored {
            self.read_name(pending, &mut out.names)?;
        }
        pending.nf = None;
        pending.next_ref_id = -1;
        pending.next_pos0 = -1;
        if pending.cf & 0x2 != 0 {
            let mf = self.int(MF)?;
            let reverse = if mf & 0x1 != 0 { 0x20 } else { 0 };
            let unmapped = if mf & 0x2 != 0 { 0x8 } else { 0 };
            pending.bf |= reverse | unmapped;
            if !self.plan.map.names_stored {
                self.read_name(pending, &mut out.names)?;
            }
            if !self.plan.skips(NS) {
                pending.next_ref_id = self.int(NS)?;
            }
            if !self.plan.skips(NP) {
                let np = self.int(NP)?;
                pending.next_pos0 = if np > 0 { np - 1 } else { -1 };
            }
            pending.tlen = self.int(TS)?;
        } else if pending.cf & 0x4 != 0 {
            pending.nf = Some(to_usize(self.int(NF)?)?);
        }
        self.tags(pending, &mut out.aux, keep_rec)
    }

    /// The record's read data: features, mapping quality, bases of an unmapped read, qualities.
    fn body(
        &mut self,
        pending: &mut Pending,
        qual_out: &mut Vec<u8>,
        keep_rec: bool,
    ) -> Result<()> {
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
            // `CRAM` stores none; 0 as `samtools` decodes it and aligners write it, not 255
            // (unavailable).
            pending.mapq = 0;
            if self.plan.level == DecodeLevel::Headers || !keep_rec {
                if !self.plan.skips(BA) {
                    self.st.bytes_n(&self.ser[BA], pending.rl)?;
                }
                pending.bases = None;
            } else {
                pending.bases = Some(self.st.bytes_n(&self.ser[BA], pending.rl)?.into_owned());
            }
        }
        if pending.cf & 0x1 != 0 {
            if self.plan.level == DecodeLevel::Full && keep_rec {
                let qs = self.st.bytes_n(&self.ser[QS], pending.rl)?;
                let q0 = qual_out.len();
                qual_out.extend_from_slice(&qs);
                pending.qual = q0..qual_out.len();
            } else {
                self.quals(pending.rl)?;
            }
        }
        Ok(())
    }
}

/// The block ids a light/header decode never reads (left compressed).
fn unread_blocks(plan: &Plan) -> FxHashSet<i32> {
    let mut ids = Vec::new();
    for (idx, &key) in SERIES.iter().enumerate() {
        if plan.skips(idx)
            && let Some(e) = plan.map.series.get(key)
        {
            e.blocks(&mut ids);
        }
    }
    for (k, u) in &plan.tags {
        if *u == TagUse::Skip
            && let Some(e) = plan.map.tags.get(k)
        {
            e.blocks(&mut ids);
        }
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
    let (header, (core, ext)) = parts.ok_or_else(|| unsupported("block codec"))?;
    if crate::io_stats::dbg_enabled() {
        crate::io_stats::count_cram_rans4x8(src, &unread);
    }
    Ok((SliceHeader::parse(header)?, core, ext))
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
    let (bases, first) = contig.ok_or_else(|| bad_ref("no reference for the slice"))?;
    if h.md5 != [0; 16] {
        let first = usize::try_from(first).map_err(|_| bad_ref("slice span"))?;
        let start = to_usize(h.start)?
            .checked_sub(first)
            .ok_or_else(|| bad_ref("slice span"))?;
        // A slice's span may run past the contig with its last reads: `MD5` of what there is.
        let end = (start + to_usize(h.span)?).min(bases.len());
        let span = bases.get(start..end).ok_or_else(|| bad_ref("slice span"))?;
        if crate::cram::normalized_md5(span) != h.md5 {
            return Err(std::io::Error::new(
                std::io::ErrorKind::InvalidData,
                "reference sequence checksum mismatch: the -f FASTA is not the reference the CRAM was written with",
            ));
        }
    }
    Ok((Some(bases), first))
}

/// Series encodings in [`SERIES`] order and pre-resolved non-`Skip` tag lines.
type Resolved = (Vec<Enc<usize>>, ResolvedTagLines);

/// Resolves every series and tag line to the slice's block indices (omitting `TagUse::Skip`).
fn resolve(plan: &Plan, ext: &ExtBlocks<'_>) -> Resolved {
    let at: FxHashMap<i32, usize> = ext
        .iter()
        .enumerate()
        .map(|(i, (id, _))| (*id, i))
        .collect();
    let f = |id: &i32| at.get(id).copied().unwrap_or(usize::MAX);
    let ser = SERIES
        .iter()
        .map(|k| plan.map.series.get(*k).map_or(Enc::Null, |e| e.map_ids(&f)))
        .collect();
    let tags: FxHashMap<i32, (Enc<usize>, TagUse)> = plan
        .tags
        .iter()
        .filter_map(|(k, u)| Some((*k, (plan.map.tags.get(k)?.map_ids(&f), *u))))
        .collect();
    let tag_lines = plan
        .map
        .tag_lines
        .iter()
        .map(|keys| {
            let mut line = Vec::new();
            for &k in keys {
                let (enc, u) = tags.get(&tag_key(k))?;
                if *u != TagUse::Skip {
                    line.push((k, enc.clone(), *u));
                }
            }
            Some(line)
        })
        .collect();
    (ser, tag_lines)
}

/// Owned reference bases and the 1-based position of their first base.
type ContigSeq = (Arc<noodles_fasta::record::Sequence>, u64);

/// Reference bases of contig `ref_id` covering the 1-based closed `(start, span)` of a slice
/// (the reference it is decoded against) and the 1-based position of their first base.
pub(crate) type Contig<'a> = &'a dyn Fn(usize, (u64, u64)) -> Result<ContigSeq>;

/// Optional per-record body-skip predicate (`(ref_id, pos0, flag, qname) -> skip_body`).
pub(crate) type RecordSkip<'a> = &'a (dyn Fn(usize, u64, u16, &[u8]) -> bool + Sync);

/// Non-edge interval filter: `(want_ref_id, sorted_disjoint_0based_intervals, optional skip)`.
pub(crate) type WantFilter<'a> = (usize, &'a [(u64, u64)], Option<RecordSkip<'a>>);

/// Slice/record filter during [`decode_container_filtered`].
#[derive(Clone, Copy)]
pub(crate) enum DecodeFilter<'a> {
    Intervals(usize, &'a [(u64, u64)], Option<RecordSkip<'a>>),
    Indices(&'a FxHashSet<usize>),
}

/// Checks only the raw slice header block; returns `Some(records)` when the slice has no wanted
/// interval overlap or container-wide record index, skipping all block decoding.
fn try_skip_slice(
    src: &[u8],
    rec_base: usize,
    want: Option<DecodeFilter<'_>>,
) -> Result<Option<usize>> {
    let Some(filter) = want else {
        return Ok(None);
    };
    let mut s = Src(src);
    let blk = read_block(&mut s)?;
    let Some(raw_hdr) = decode_block(&blk)? else {
        return Ok(None);
    };
    let h = SliceHeader::parse(&raw_hdr)?;
    if h.records > 262_144 {
        return Ok(None);
    }
    let skip = match filter {
        DecodeFilter::Intervals(want_rid, exact, _) => {
            let start = u64::try_from(h.start).unwrap_or(0);
            let end = start + u64::try_from(h.span).unwrap_or(0).saturating_sub(1);
            h.ref_id >= 0
                && h.start > 0
                && h.span > 0
                && !(usize::try_from(h.ref_id) == Ok(want_rid)
                    && crate::cram::overlaps_any((start, end), exact))
        }
        DecodeFilter::Indices(keep) => !keep
            .iter()
            .any(|&k| k >= rec_base && k < rec_base.saturating_add(h.records)),
    };
    Ok(skip.then_some(h.records))
}

/// Preloads the fixed reference window for a single-ref slice (`None` when header-only or on-demand).
fn load_slice_seq(
    h: &SliceHeader,
    plan: &Plan,
    contig: Contig<'_>,
) -> Result<(bool, Option<ContigSeq>)> {
    let headers_only = plan.level == DecodeLevel::Headers;
    let required = plan.map.ref_required && !headers_only;
    let win = u64::try_from(h.start)
        .ok()
        .zip(u64::try_from(h.span).ok())
        .unwrap_or_default();
    let sparse = h.ref_id != -2 && h.embedded_ref < 0 && h.md5 == [0; 16] && win.1 > 262_144;
    let on_demand = !headers_only && (h.ref_id == -2 || sparse);
    let seq = (!headers_only && !on_demand && required)
        .then(|| usize::try_from(h.ref_id).ok().map(|id| contig(id, win)))
        .flatten()
        .transpose()?;
    Ok((on_demand, seq))
}

#[cfg(test)]
fn decode_slice(
    plan: &Plan,
    src: &[u8],
    contig: Contig<'_>,
    want: Option<WantFilter<'_>>,
    out: &mut LiteRecords,
) -> Result<()> {
    let filt = want.map(|(rid, ivs, sk)| DecodeFilter::Intervals(rid, ivs, sk));
    decode_slice_filtered(plan, src, contig, filt, out)
}

/// Decodes slice `src`, appending its records to `out`.
fn decode_slice_filtered(
    plan: &Plan,
    src: &[u8],
    contig: Contig<'_>,
    want: Option<DecodeFilter<'_>>,
    out: &mut LiteRecords,
) -> Result<()> {
    let rec_base = out.recs.len();
    if let Some(skipped) = try_skip_slice(src, rec_base, want)? {
        out.push_skipped(skipped);
        return Ok(());
    }
    let (header, core, ext) = slice_blocks(plan, src)?;
    if header.ref_id < -2 {
        return Err(bad("invalid slice reference id"));
    }
    let headers_only = plan.level == DecodeLevel::Headers;
    let required = plan.map.ref_required && !headers_only;
    let (on_demand, seq) = load_slice_seq(&header, plan, contig)?;
    let mut refs = if headers_only {
        RefCache::Fixed((None, 1), false)
    } else if on_demand {
        RefCache::Multi {
            contig,
            required,
            cached: None,
        }
    } else {
        let cb = seq.as_ref().map(|(s, first)| (s.as_ref().as_ref(), *first));
        RefCache::Fixed(slice_reference(&header, cb, &ext, required)?, required)
    };
    let (ser, tag_lines) = resolve(plan, &ext);
    let mut dec = Dec {
        plan,
        ser,
        tag_lines,
        st: Streams::new(&core, ext.iter().map(|(_, c)| c.as_ref()).collect()),
        feats: Vec::new(),
    };
    let mut pending = Vec::with_capacity(header.records.min(1 << 12));
    let mut prev_start = i64::from(if plan.map.ap_delta && header.ref_id >= 0 {
        header.start
    } else {
        0
    });
    for local_idx in 0..header.records {
        let rec_idx = rec_base + local_idx;
        let keep_rec = !matches!(want, Some(DecodeFilter::Indices(k)) if !k.contains(&rec_idx));
        let mut p = Pending::default();
        dec.head(&mut p, (header.ref_id, keep_rec), &mut prev_start, out)?;
        dec.body(&mut p, &mut out.qual, keep_rec)?;
        p.store(
            &dec.feats,
            (&mut refs, &plan.map.subst, plan.level),
            (want, rec_idx),
            out,
        )?;
        pending.push(p);
    }
    dec.st.core_consumed()?;
    resolve_mates(&mut pending, header.counter, headers_only, out)
}

/// Decodes every slice of a container (`body`: its bytes after the container header) at `level`.
pub(crate) fn decode_container(
    body: &[u8],
    landmarks: &[usize],
    contig: Contig<'_>,
    level: DecodeLevel,
    want: Option<WantFilter<'_>>,
) -> Result<LiteRecords> {
    let f = want.map(|(r, ivs, s)| DecodeFilter::Intervals(r, ivs, s));
    decode_container_filtered(body, landmarks, contig, level, f)
}

/// [`decode_container`] with a [`DecodeFilter`] (interval overlap or explicit record indices).
pub(crate) fn decode_container_filtered(
    body: &[u8],
    landmarks: &[usize],
    contig: Contig<'_>,
    level: DecodeLevel,
    want: Option<DecodeFilter<'_>>,
) -> Result<LiteRecords> {
    let first = landmarks.first().copied().unwrap_or(body.len());
    let mut src = Src(body.get(..first).ok_or_else(|| bad("landmark"))?);
    let block = read_block(&mut src)?;
    let data = decode_block(&block)?.ok_or_else(|| unsupported("compression header codec"))?;

    let plan = Plan::new(CompressionMap::parse(&data)?, level);
    let mut out = LiteRecords::default();
    for i in 0..landmarks.len() {
        let src = slice_bytes(body, landmarks, i)?;
        decode_slice_filtered(&plan, src, contig, want, &mut out)?;
    }
    Ok(out)
}
