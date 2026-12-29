//! Writes simulated records as a coordinate-sorted, `BAI`-indexed multi-contig BAM.

use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::path::Path;

use tralala_io::IoError;
use tralala_io::bai::{BAI_DEPTH, BAI_MIN_SHIFT, BAI_PSEUDO_BIN, reg2bin};
use tralala_io::bam::{BamContig, BamRecord, encode_bam_header, encode_bam_record};
use tralala_io::bgzf::{BGZF_EOF_BLOCK, VirtualOffset, write_bgzf_block};

const BLOCK: usize = 0xff00;

/// One contig's `BAI` entry while its records are written.
#[derive(Default)]
struct RefIndex {
    bins: BTreeMap<u32, Vec<(u64, u64)>>,
    tiles: Vec<u64>,
    span: Option<(u64, u64)>,
    mapped: u64,
    unmapped: u64,
}

impl RefIndex {
    fn add(&mut self, rec: &BamRecord, (beg, end): (u64, u64)) {
        let start = u64::try_from(rec.pos0).unwrap_or(0);
        let stop = rec.reference_end0().max(start + 1);
        let bin = reg2bin(start, stop, BAI_MIN_SHIFT, BAI_DEPTH);
        let chunks = self.bins.entry(bin).or_default();
        match chunks.last_mut() {
            Some(last) if last.1 == beg => last.1 = end,
            _ => chunks.push((beg, end)),
        }
        let last_tile = usize::try_from((stop - 1) >> BAI_MIN_SHIFT).unwrap_or(0);
        while self.tiles.len() <= last_tile {
            self.tiles.push(beg);
        }
        self.span = Some((self.span.map_or(beg, |s| s.0), end));
        if rec.is_unmapped() {
            self.unmapped += 1;
        } else {
            self.mapped += 1;
        }
    }

    fn write(&self, out: &mut Vec<u8>) {
        let Some((beg, end)) = self.span else {
            out.extend([0; 8]);
            return;
        };
        put_u32(out, self.bins.len() + 1);
        for (bin, chunks) in &self.bins {
            out.extend(bin.to_le_bytes());
            put_u32(out, chunks.len());
            for (b, e) in chunks {
                out.extend(b.to_le_bytes());
                out.extend(e.to_le_bytes());
            }
        }
        out.extend(BAI_PSEUDO_BIN.to_le_bytes());
        put_u32(out, 2);
        for v in [beg, end, self.mapped, self.unmapped] {
            out.extend(v.to_le_bytes());
        }
        put_u32(out, self.tiles.len());
        for t in &self.tiles {
            out.extend(t.to_le_bytes());
        }
    }
}

fn put_u32(out: &mut Vec<u8>, n: usize) {
    out.extend(u32::try_from(n).unwrap_or(u32::MAX).to_le_bytes());
}

/// Sorts `records` as `samtools sort` does and writes `path` and `path.bai`.
pub(crate) fn write_indexed_bam(
    path: &Path,
    contigs: &[(String, usize)],
    mut records: Vec<BamRecord>,
) -> Result<(), IoError> {
    records.sort_by_key(|r| (r.ref_id.cast_unsigned(), r.pos0));
    let mut text = "@HD\tVN:1.6\tSO:coordinate\n@RG\tID:1\tSM:GOLDEN\n".to_owned();
    let mut table = Vec::new();
    for (name, len) in contigs {
        let _ = writeln!(text, "@SQ\tSN:{name}\tLN:{len}");
        table.push(BamContig {
            name: name.clone(),
            len: *len as u64,
        });
    }
    // Uncompressed offsets first: a record's virtual offset is known once its block is written.
    let mut bytes = Vec::new();
    encode_bam_header(&mut bytes, &text, &table)?;
    let mut offsets = vec![bytes.len()];
    for rec in &records {
        let aux = rec.hp.map_or_else(Vec::new, |h| vec![b'H', b'P', b'C', h]);
        encode_bam_record(&mut bytes, rec, &aux)?;
        offsets.push(bytes.len());
    }
    let (mut raw, mut blocks) = (Vec::new(), Vec::new());
    for block in bytes.chunks(BLOCK) {
        blocks.push(raw.len() as u64);
        write_bgzf_block(&mut raw, block)?;
    }
    blocks.push(raw.len() as u64);
    raw.extend_from_slice(&BGZF_EOF_BLOCK);
    std::fs::write(path, &raw)?;

    let voff = |at: usize| {
        let within = u16::try_from(at % BLOCK).unwrap_or(0);
        VirtualOffset::new(blocks[at.div_euclid(BLOCK)], within).raw()
    };
    let mut refs: Vec<RefIndex> = contigs.iter().map(|_| RefIndex::default()).collect();
    let mut unplaced = 0_u64;
    for (rec, at) in records.iter().zip(offsets.windows(2)) {
        match usize::try_from(rec.ref_id) {
            Ok(i) => refs[i].add(rec, (voff(at[0]), voff(at[1]))),
            Err(_) => unplaced += 1,
        }
    }
    let mut bai = b"BAI\x01".to_vec();
    put_u32(&mut bai, refs.len());
    for r in &refs {
        r.write(&mut bai);
    }
    bai.extend(unplaced.to_le_bytes());
    std::fs::write(path.with_added_extension("bai"), bai)?;
    Ok(())
}
